"""Buoc 0 dot HBC: thu thap bo kiem dinh ngoai XUYEN BO (Cross-Order) cho tac nhan WHO Priority-1
Acinetobacter baumannii (taxon 470, bo Moraxellales — ngoai han bo Enterobacterales!) tu BV-BRC + NCBI
va trich xuat khong giam sat ESM-2 150M cho cac protein RefSeq moi chua co trong 362 protein cu.

Khong khop hay danh gia bat ky mo hinh nao o buoc nay!
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hag_dem as HDEM                                   # noqa: E402
import hag_lay as L                                      # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hau_bpe as HB                                     # noqa: E402
import hax_lay_du_lieu as HAX_D                          # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAX = ROOT / "results/mic_cross_genus_20270227"
OUT = ROOT / "results/mic_q1_reviewer_proof_20270304"
OUT.mkdir(parents=True, exist_ok=True)

# CLSI M100 breakpoints for Acinetobacter spp.
CLSI_AB = {
    "gentamicin": (4.0, 16.0),
    "ciprofloxacin": (1.0, 4.0),
}
AB_DRUGS = ["gentamicin", "ciprofloxacin"]
MAX_AB_GENOMES = 500


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    torch.set_num_threads(min(4, torch.get_num_threads()))

    f_raw = OUT / "hbc_abau_amr_raw.csv"
    if f_raw.exists():
        A = pd.read_csv(f_raw, dtype=str)
        print(f"Cached {f_raw.name}: {len(A):,} rows", flush=True)
    else:
        print("=== Fetching Acinetobacter baumannii (taxon 470) dilution MICs ===", flush=True)
        A = HAX_D.fetch_amr_for_taxon(470, AB_DRUGS)
        A.to_csv(f_raw, index=False)
        print(f"Saved {f_raw.name}: {len(A):,} rows", flush=True)

    # Filter out Disk diffusion BEFORE selecting genomes
    A = A[A.laboratory_typing_method.fillna("") != "Disk diffusion"].copy()
    M, info = HDEM.lam_sach(A, AB_DRUGS)
    print(f"Cleaned A. baumannii: {info}", flush=True)

    # Deterministic selection of up to 500 unique-BioSample genomes (preferring genomes with both drugs)
    g_cnt = M.groupby("genome_id").antibiotic.nunique().reset_index(name="n_drugs")
    cand = g_cnt.sort_values(["n_drugs", "genome_id"], ascending=[False, True])
    pool_gids = cand.head(800).genome_id.astype(str).tolist()
    G, _ = L.lay_genome(pool_gids)
    G["genome_id"] = G.genome_id.astype(str)
    G = G.merge(cand, on="genome_id", how="inner").sort_values(["n_drugs", "genome_id"], ascending=[False, True])
    G["dup_bs"] = G.biosample_accession.notna() & (G.biosample_accession != "") & G.duplicated("biosample_accession")
    G = G[~G.dup_bs].head(MAX_AB_GENOMES).copy()
    chosen = set(G.genome_id)

    M_sub = M[M.genome_id.isin(chosen)].copy()
    M_sub = M_sub.merge(
        G[["genome_id", "species", "mlst", "biosample_accession", "isolation_country", "collection_year", "host_name"]],
        on="genome_id", how="left",
    )
    M_sub["kind"] = np.where(M_sub.sign.isin(["<=", "<"]), 1, np.where(M_sub.sign.isin([">", ">="]), 2, 0))
    M_sub["khang"] = [
        int(HH.nhan_khang(np.array([t]), np.array([k]), CLSI_AB[ab][1], "kiem_duyet")[0])
        for t, k, ab in zip(M_sub.t.values, M_sub.kind.values, M_sub.antibiotic.values)
    ]
    M_sub["log2_S"] = M_sub.antibiotic.map(lambda ab: float(np.log2(CLSI_AB[ab][0])))
    M_sub.to_csv(OUT / "hbc_abau_mic_sach.csv", index=False)
    G.to_csv(OUT / "hbc_abau_genome_meta.csv", index=False)

    print(f"Selected A. baumannii: {len(G)} unique-BioSample genomes, {len(M_sub):,} MIC obs, "
          f"{int((M_sub.kind==0).sum()):,} exact, {int(M_sub.khang.sum()):,} R", flush=True)
    for ab in AB_DRUGS:
        s = M_sub[M_sub.antibiotic == ab]
        print(f"  {ab:15s}: n={len(s):3d}, exact={int((s.kind==0).sum()):3d}, R={int(s.khang.sum()):3d}, "
              f"non-US={float((s.isolation_country!='USA').mean())*100:.1f}%", flush=True)

    # Fetch NDARO sp_gene
    f_sp = OUT / "hbc_abau_sp_gene_ndaro.csv"
    if f_sp.exists():
        S_ab = pd.read_csv(f_sp, dtype=str)
        print(f"Cached {f_sp.name}: {len(S_ab):,} hits", flush=True)
    else:
        print(f"\n=== Fetching NDARO sp_gene for {len(chosen)} A. baumannii genomes ===", flush=True)
        S_ab = HAX_D.fetch_sp_gene_batched(sorted(chosen))
        S_ab.to_csv(f_sp, index=False)
        print(f"Saved {f_sp.name}: {len(S_ab):,} hits across {S_ab.genome_id.nunique()} genomes", flush=True)

    # Identify brand-new proteins unseen in existing 362 (Salmonella 179 + E. coli/K. pneumo 183)
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    hax_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")
    known_set = set(sal_meta.source_id.tolist() + hax_meta.source_id.tolist())

    ab_accs = sorted(S_ab.source_id.dropna().unique().tolist())
    new_accs = [a for a in ab_accs if a not in known_set]
    print(f"\nA. baumannii NDARO proteins: total={len(ab_accs)}, shared_with_Enterobacterales={len(ab_accs)-len(new_accs)}, "
          f"BRAND-NEW={len(new_accs)}", flush=True)

    f_fa = OUT / "hbc_abau_new_proteins.fasta"
    if f_fa.exists():
        new_seqs = {}
        cur, buf = None, []
        for ln in f_fa.read_text(encoding="utf-8").splitlines():
            if ln.startswith(">"):
                if cur is not None:
                    new_seqs[cur] = "".join(buf)
                cur, buf = ln[1:].split()[0], []
            elif ln.strip():
                buf.append(ln.strip())
        if cur is not None:
            new_seqs[cur] = "".join(buf)
    else:
        new_seqs = HAX_D.fetch_ncbi_proteins_safe(new_accs)
        with open(f_fa, "w", encoding="utf-8") as fh:
            for a in new_accs:
                if a in new_seqs and len(new_seqs[a]) > 0:
                    fh.write(f">{a}\n{new_seqs[a]}\n")

    valid_new = [a for a in new_accs if a in new_seqs and len(HB.tokenize_protein_base(new_seqs[a])) > 0]
    print(f"Valid new RefSeq sequences: {len(valid_new)}/{len(new_accs)}", flush=True)

    meta_rows = []
    for a in valid_new:
        sub = S_ab[S_ab.source_id == a]
        kh = sub.gene.dropna().mode()
        pr = sub["product"].dropna().mode()
        meta_rows.append(dict(
            source_id=a,
            ky_hieu=kh.iloc[0] if len(kh) else "",
            aa_len=len(new_seqs[a]),
            n_abau=int(sub.genome_id.nunique()),
            product=pr.iloc[0] if len(pr) else "",
        ))
    pd.DataFrame(meta_rows).to_csv(OUT / "hbc_abau_new_proteins_meta.csv", index=False)

    f_emb = OUT / "hbc_abau_new_esm2_150m_real.npy"
    if not f_emb.exists():
        if len(valid_new) > 0:
            emb150, _ = HAX_D.encode_esm2_subset(valid_new, new_seqs, "facebook/esm2_t30_150M_UR50D", batch_size=8, need_res=False)
        else:
            emb150 = np.zeros((0, 640), dtype=np.float32)
        np.save(f_emb, emb150)
    print(f"HOAN TAT hbc_lay_du_lieu.py trong {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
