"""Buoc 0 dot HBE: Thu thap du lieu HOAN TOAN MU VOI MO HINH (0% khop mo hinh) cho 3 nang cap Q1:
  Phan A (Diem yeu 2): Trich xuat khong giam sat dot bien diem QRDR (gyrA S83/D87, parC S80/E84)
                       va dut gay/mat porin (OmpF/OmpK35, OmpC/OmpK36) cho 600 E. coli + 600 K. pneumoniae
                       qua 4 ma ho PGFam pho quat (PGF_03272313, PGF_00057270, PGF_00027887, PGF_05544637).
  Phan B (Diem yeu 3): Mo rong Acinetobacter baumannii (taxon 470, WHO Priority-1 CRAB) len 6 khang sinh
                       chu luc (imipenem, meropenem, ceftazidime, tobramycin, amikacin, gentamicin),
                       toi da 600 bo gen BioSample duy nhat (tang gap ~10x so doc chinh xac '='!).
  Phan C (Diem yeu 1): Bo sung BO VI KHUAN THU 3 — Pseudomonas aeruginosa (taxon 287, bo Pseudomonadales)
                       tren 6 khang sinh chong truc khuan mu xanh (meropenem, imipenem, ceftazidime,
                       cefepime, amikacin, ciprofloxacin), toi da 500 bo gen BioSample duy nhat.
  Phan D             : Lay NDARO sp_gene + NCBI RefSeq + trich nhung dong bang ESM-2 150M cho toan bo
                       protein moi ngoai vu tru 492 protein cu (khong dung vao ket qua HAV..HBD).
"""
import re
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
HBC = ROOT / "results/mic_q1_reviewer_proof_20270304"
OUT = ROOT / "results/mic_q1_hbe_extensions_20270306"
OUT.mkdir(parents=True, exist_ok=True)

# CLSI M100 breakpoints (S_max, R_min) in mg/L
CLSI_AB6 = {
    "imipenem": (2.0, 8.0),
    "meropenem": (2.0, 8.0),
    "ceftazidime": (8.0, 32.0),
    "tobramycin": (4.0, 16.0),
    "amikacin": (16.0, 64.0),
    "gentamicin": (4.0, 16.0),
}
AB6_DRUGS = list(CLSI_AB6.keys())

CLSI_PA6 = {
    "meropenem": (2.0, 8.0),
    "imipenem": (2.0, 8.0),
    "ceftazidime": (8.0, 32.0),
    "cefepime": (8.0, 32.0),
    "amikacin": (16.0, 64.0),
    "ciprofloxacin": (0.5, 2.0),
}
PA6_DRUGS = list(CLSI_PA6.keys())

PGF_MAP = {
    "PGF_03272313": "gyrA",
    "PGF_00057270": "parC",
    "PGF_00027887": "ompF",
    "PGF_05544637": "ompC",
}


def fetch_qrdr_porin_features():
    f_out = OUT / "hbe_cg_qrdr_porin_features.csv"
    if f_out.exists():
        df = pd.read_csv(f_out, dtype={"genome_id": str})
        print(f"Cached {f_out.name}: {len(df)} genomes", flush=True)
        return df

    print("=== Part A: Fetching QRDR (gyrA/parC) & Porin (OmpF/OmpC) for 1,200 E. coli + K. pneumoniae ===", flush=True)
    meta = pd.read_csv(HAX / "hax_genome_meta.csv", dtype={"genome_id": str})
    gids = sorted(meta.genome_id.unique().tolist())
    sp_map = dict(zip(meta.genome_id, meta.species))

    pgfs = ",".join(PGF_MAP.keys())
    all_rows = []
    bsz = 80
    for off in range(0, len(gids), bsz):
        batch = gids[off:off + bsz]
        q = (
            f"and(in(genome_id,({','.join(batch)})),in(pgfam_id,({pgfs})),eq(annotation,PATRIC))"
            f"&select(genome_id,pgfam_id,aa_length,aa_sequence_md5)&limit(5000,0)"
        )
        rows = L.post("genome_feature", q)
        all_rows.extend(rows)
        if (off // bsz) % 5 == 0:
            print(f"  genome_feature batch {off}/{len(gids)} -> {len(all_rows)} hits", flush=True)

    F = pd.DataFrame(all_rows)
    F["genome_id"] = F.genome_id.astype(str)
    F["locus"] = F.pgfam_id.map(PGF_MAP)
    F["aa_length"] = pd.to_numeric(F.aa_length, errors="coerce").fillna(0).astype(int)
    F["species"] = F.genome_id.map(sp_map)
    F.to_csv(OUT / "hbe_cg_pgf_raw.csv", index=False)

    # Fetch unique protein sequences for gyrA & parC via feature_sequence
    qp_md5 = sorted(F[F.locus.isin(["gyrA", "parC"])].aa_sequence_md5.dropna().unique().tolist())
    print(f"  Fetching {len(qp_md5)} unique gyrA/parC AA sequences via feature_sequence...", flush=True)
    seq_map = {}
    for off in range(0, len(qp_md5), 100):
        batch = qp_md5[off:off + 100]
        rows = L.post("feature_sequence", f"in(md5,({','.join(batch)}))&select(md5,sequence)&limit(200,0)")
        for r in rows:
            if r.get("md5") and r.get("sequence"):
                seq_map[r["md5"]] = r["sequence"]
    print(f"  Retrieved {len(seq_map)}/{len(qp_md5)} unique gyrA/parC sequences", flush=True)

    # Unsupervised species median lengths for full-length porins (OmpF/OmpK35 & OmpC/OmpK36)
    med_len = {}
    for sp in meta.species.dropna().unique():
        for loc in ["ompF", "ompC"]:
            s_len = F[(F.species == sp) & (F.locus == loc) & (F.aa_length > 100)].aa_length
            med_len[(sp, loc)] = float(s_len.median()) if len(s_len) else 360.0
    print(f"  Species median porin lengths (unlabeled): {med_len}", flush=True)

    # Extract canonical QRDR residues directly from conserved motif HPHGD[X]...[Y]
    # GyrA: HPHGD[S83][A/V][V/I]Y[D87] (offset +5 and +9 from 'HPHGD')
    # ParC: HPHGD[S80][A][C/S]Y[E84]   (offset +5 and +9 from 'HPHGD')
    def parse_qrdr(seq: str, wt1: str, wt2: str):
        if not seq:
            return 0, 0, 0
        m = re.search(r"HPHGD([A-Z])[A-Z]{2}[YF]([A-Z])", seq)
        if not m:
            return 0, 0, 0
        r1, r2 = m.group(1), m.group(2)
        m1 = int(r1 != wt1)
        m2 = int(r2 != wt2)
        return m1, m2, int(m1 and m2)

    # Group per genome
    by_g = {g: sub for g, sub in F.groupby("genome_id")}
    feat_rows = []
    for g in gids:
        sp = sp_map.get(g, "")
        sub = by_g.get(g, pd.DataFrame(columns=F.columns))

        # GyrA: take longest copy
        ga = sub[sub.locus == "gyrA"].sort_values("aa_length", ascending=False)
        ga_seq = seq_map.get(ga.aa_sequence_md5.iloc[0], "") if len(ga) else ""
        g83, g87, gdbl = parse_qrdr(ga_seq, "S", "D")

        # ParC: take longest copy
        pc = sub[sub.locus == "parC"].sort_values("aa_length", ascending=False)
        pc_seq = seq_map.get(pc.aa_sequence_md5.iloc[0], "") if len(pc) else ""
        p80, p84, _ = parse_qrdr(pc_seq, "S", "E")

        # Porins: truncated (<85% species median) or absent
        of_len = int(sub[sub.locus == "ompF"].aa_length.max()) if (sub.locus == "ompF").any() else 0
        oc_len = int(sub[sub.locus == "ompC"].aa_length.max()) if (sub.locus == "ompC").any() else 0
        of_trunc = int(of_len < 0.85 * med_len.get((sp, "ompF"), 350.0))
        oc_trunc = int(oc_len < 0.85 * med_len.get((sp, "ompC"), 360.0))

        feat_rows.append(dict(
            genome_id=g, species=sp,
            gyrA_S83=g83, gyrA_D87=g87, gyrA_dbl=gdbl,
            parC_S80=p80, parC_E84=p84,
            qrdr_count=g83 + g87 + p80 + p84,
            ompF_len=of_len, ompC_len=oc_len,
            ompF_loss=of_trunc, ompC_loss=oc_trunc,
            porin_dual_loss=int(of_trunc and oc_trunc),
        ))

    DF = pd.DataFrame(feat_rows)
    DF.to_csv(f_out, index=False)
    for sp, s in DF.groupby("species"):
        print(f"  [{sp}] n={len(s)} | gyrA_S83={s.gyrA_S83.sum()} ({s.gyrA_S83.mean()*100:.1f}%), "
              f"gyrA_D87={s.gyrA_D87.sum()}, parC_S80={s.parC_S80.sum()}, "
              f"ompF_loss={s.ompF_loss.sum()} ({s.ompF_loss.mean()*100:.1f}%), "
              f"ompC_loss={s.ompC_loss.sum()} ({s.ompC_loss.mean()*100:.1f}%)", flush=True)
    return DF


def fetch_taxon_cohort(tag: str, taxon_id: int, drugs: list, clsi: dict, max_genomes: int):
    f_mic = OUT / f"hbe_{tag}_mic_sach.csv"
    f_meta = OUT / f"hbe_{tag}_genome_meta.csv"
    f_sp = OUT / f"hbe_{tag}_sp_gene_ndaro.csv"

    if f_mic.exists() and f_meta.exists() and f_sp.exists():
        M_sub = pd.read_csv(f_mic, dtype={"genome_id": str})
        S_df = pd.read_csv(f_sp, dtype=str)
        print(f"Cached {tag}: {M_sub.genome_id.nunique()} genomes, {len(M_sub):,} MICs, {int((M_sub.kind==0).sum()):,} exact", flush=True)
        return M_sub, S_df

    f_raw = OUT / f"hbe_{tag}_amr_raw.csv"
    if f_raw.exists():
        A = pd.read_csv(f_raw, dtype=str)
    else:
        print(f"\n=== Fetching {tag} (taxon {taxon_id}) across {len(drugs)} drugs ===", flush=True)
        A = HAX_D.fetch_amr_for_taxon(taxon_id, drugs)
        A.to_csv(f_raw, index=False)

    A = A[A.laboratory_typing_method.fillna("") != "Disk diffusion"].copy()
    M, info = HDEM.lam_sach(A, drugs)
    print(f"  Cleaned {tag}: {info}", flush=True)

    # Strictly blind selection: sort(-n_drugs, genome_id) with BioSample deduplication
    g_cnt = M.groupby("genome_id").antibiotic.nunique().reset_index(name="n_drugs")
    cand = g_cnt.sort_values(["n_drugs", "genome_id"], ascending=[False, True])
    pool_gids = cand.head(int(max_genomes * 1.8)).genome_id.astype(str).tolist()
    G, _ = L.lay_genome(pool_gids)
    G["genome_id"] = G.genome_id.astype(str)
    G = G.merge(cand, on="genome_id", how="inner").sort_values(["n_drugs", "genome_id"], ascending=[False, True])
    G["dup_bs"] = G.biosample_accession.notna() & (G.biosample_accession != "") & G.duplicated("biosample_accession")
    G = G[~G.dup_bs].head(max_genomes).copy()
    chosen = set(G.genome_id)

    M_sub = M[M.genome_id.isin(chosen)].copy()
    M_sub = M_sub.merge(
        G[["genome_id", "species", "mlst", "biosample_accession", "isolation_country", "collection_year", "host_name"]],
        on="genome_id", how="left",
    )
    M_sub["kind"] = np.where(M_sub.sign.isin(["<=", "<"]), 1, np.where(M_sub.sign.isin([">", ">="]), 2, 0))
    M_sub["khang"] = [
        int(HH.nhan_khang(np.array([t]), np.array([k]), clsi[ab][1], "kiem_duyet")[0])
        for t, k, ab in zip(M_sub.t.values, M_sub.kind.values, M_sub.antibiotic.values)
    ]
    M_sub["log2_S"] = M_sub.antibiotic.map(lambda ab: float(np.log2(clsi[ab][0])))
    M_sub.to_csv(f_mic, index=False)
    G.to_csv(f_meta, index=False)

    print(f"  Selected {tag}: {len(G)} unique-BioSample genomes, {len(M_sub):,} MIC obs, "
          f"{int((M_sub.kind==0).sum()):,} exact ({(M_sub.kind==0).mean()*100:.1f}%), "
          f"{int(M_sub.khang.sum()):,} R ({M_sub.khang.mean()*100:.1f}%)", flush=True)
    for ab in drugs:
        s = M_sub[M_sub.antibiotic == ab]
        if len(s):
            print(f"    {ab:15s}: n={len(s):3d}, exact={int((s.kind==0).sum()):3d}, R={int(s.khang.sum()):3d} ({s.khang.mean()*100:4.1f}%), "
                  f"non-US={float((s.isolation_country.fillna('Unknown')!='USA').mean())*100:.1f}%", flush=True)

    print(f"  Fetching NDARO sp_gene for {len(chosen)} {tag} genomes...", flush=True)
    S_df = HAX_D.fetch_sp_gene_batched(sorted(chosen))
    S_df.to_csv(f_sp, index=False)
    print(f"  Saved {f_sp.name}: {len(S_df):,} hits across {S_df.genome_id.nunique()} genomes", flush=True)
    return M_sub, S_df


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    torch.set_num_threads(min(4, torch.get_num_threads()))

    # Part A: QRDR + Porin features for E. coli & K. pneumoniae
    fetch_qrdr_porin_features()

    # Part B: Expanded 6-drug CRAB A. baumannii (600 unique BioSamples)
    _, S_ab6 = fetch_taxon_cohort("abau6", 470, AB6_DRUGS, CLSI_AB6, max_genomes=600)

    # Part C: 3rd bacterial order — Pseudomonas aeruginosa (500 unique BioSamples)
    _, S_pa6 = fetch_taxon_cohort("paer6", 287, PA6_DRUGS, CLSI_PA6, max_genomes=500)

    # Part D: Embed brand-new RefSeq proteins unseen in our existing 492-protein universe
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    hax_meta = pd.read_csv(HAX / "hax_new_proteins_meta.csv")
    hbc_meta = pd.read_csv(HBC / "hbc_abau_new_proteins_meta.csv")
    known_492 = set(sal_meta.source_id.tolist() + hax_meta.source_id.tolist() + hbc_meta.source_id.tolist())

    S_all = pd.concat([S_ab6, S_pa6], ignore_index=True)
    accs_hbe = sorted(S_all.source_id.dropna().unique().tolist())
    new_accs = [a for a in accs_hbe if a not in known_492]
    print(f"\n=== Part D: Brand-new RefSeq proteins beyond 492 universe: {len(new_accs)} (from {len(accs_hbe)} total in Abau6+Paer6) ===", flush=True)

    f_fa = OUT / "hbe_new_proteins.fasta"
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
        new_seqs = HAX_D.fetch_ncbi_proteins_safe(new_accs) if new_accs else {}
        with open(f_fa, "w", encoding="utf-8") as fh:
            for a in new_accs:
                if a in new_seqs and len(new_seqs[a]) > 0:
                    fh.write(f">{a}\n{new_seqs[a]}\n")

    valid_new = [a for a in new_accs if a in new_seqs and len(HB.tokenize_protein_base(new_seqs[a])) > 0]
    print(f"  Valid new RefSeq sequences: {len(valid_new)}/{len(new_accs)}", flush=True)

    meta_rows = []
    for a in valid_new:
        sub = S_all[S_all.source_id == a]
        kh = sub.gene.dropna().mode()
        pr = sub["product"].dropna().mode()
        meta_rows.append(dict(
            source_id=a,
            ky_hieu=kh.iloc[0] if len(kh) else "",
            aa_len=len(new_seqs[a]),
            n_genomes=int(sub.genome_id.nunique()),
            product=pr.iloc[0] if len(pr) else "",
        ))
    pd.DataFrame(meta_rows).to_csv(OUT / "hbe_new_proteins_meta.csv", index=False)

    f_emb = OUT / "hbe_new_esm2_150m_real.npy"
    if not f_emb.exists():
        if valid_new:
            emb150, _ = HAX_D.encode_esm2_subset(valid_new, new_seqs, "facebook/esm2_t30_150M_UR50D", batch_size=8, need_res=False)
        else:
            emb150 = np.zeros((0, 640), dtype=np.float32)
        np.save(f_emb, emb150)

    print(f"HOAN TAT hbe_lay_du_lieu.py trong {time.time() - t0:.1f}s (total protein universe = {len(known_492) + len(valid_new)})", flush=True)


if __name__ == "__main__":
    main()
