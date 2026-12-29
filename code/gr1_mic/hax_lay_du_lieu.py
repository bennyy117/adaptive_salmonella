"""Buoc 0 dot HAX: thu thap bo du lieu kiem dinh ngoai XUYEN CHI (Cross-Genus) va XUYEN PHONG THI NGHIEM
tu BV-BRC API + NCBI RefSeq + trich xuat khong giam sat ESM-2 (35M & 150M):
  - Escherichia coli (taxon 562)
  - Klebsiella pneumoniae (taxon 573)

Ky luat nghiem ngat (giong HAG/HAL/HAV/HAW):
  1. Chi lay `evidence = "Laboratory Method"` va `measurement_unit = "mg/L"` (loai 100% du doan XGBoost).
  2. Lam sach theo dung quy tac `hag_dem.lam_sach` (bo cap mau thuan, loai trung biosample).
  3. Chon toi da 600 bo gen moi loai uu tien bo gen co nhieu thuoc CLSI nhat (`sort(-n_drugs, genome_id)`),
     HOAN TOAN MU voi nhan khang hay danh sach gene!
  4. Lay `sp_gene` (NDARO, doi chieu `numFound`), dung lai `P1a` (30 ho) va `alB` (danh muc allele) bang
     DUNG ham cua HAG/HAL, tai toan bo trinh tu protein RefSeq moi tu NCBI E-utilities, va trich xuat
     khong giam sat ESM-2 35M (mean + per-residue) & ESM-2 150M (mean) cho ca chuoi that lan chuoi xao AA.

Khong khop hay danh gia bat ky mo hinh nao o buoc nay!
"""
import concurrent.futures as cf
import hashlib
import json
import sys
import time
import urllib.parse
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from transformers import AutoModel, AutoTokenizer

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import hag_dac_trung as HDT                              # noqa: E402
import hag_dem as HDEM                                   # noqa: E402
import hag_lay as L                                      # noqa: E402
import hag_lay_gene as LG                                # noqa: E402
import hah_kha_thi as HH                                 # noqa: E402
import hal_allele as HA                                  # noqa: E402
import hal_dem as HD                                     # noqa: E402
import hau_bpe as HB                                     # noqa: E402
import hau_tai_du_lieu as HTD                            # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
HAV = ROOT / "results/mic_esm2_homgraph_20270225"
HAW = ROOT / "results/mic_prog_scale_20270226"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
OUT = ROOT / "results/mic_cross_genus_20270227"
OUT.mkdir(parents=True, exist_ok=True)

DRUGS = list(HD.BAY)
MAX_GENOMES_PER_SPECIES = 600


def fetch_amr_for_taxon(tid: int, drugs):
    sel = "select(" + ",".join(L.F_AMR) + ")"
    rows = []
    for ab in drugs:
        ab_q = urllib.parse.quote('"' + ab + '"', safe="")
        q = (
            f"and(eq(taxon_id,{tid}),eq(evidence,%22Laboratory%20Method%22),"
            f"eq(measurement_unit,mg%2FL),eq(antibiotic,{ab_q}))"
        )
        n = L.dem("genome_amr", q)
        print(f"  taxon {tid} | {ab:30s}: numFound={n:,}", flush=True)
        if n == 0:
            continue
        offs = list(range(0, n, L.TRANG))
        for off in offs:
            js = L.post("genome_amr", f"{q}&{sel}&sort(+id)&limit({L.TRANG},{off})")
            ky = min(L.TRANG, n - off)
            if len(js) != ky:
                raise RuntimeError(f"taxon {tid} {ab} off {off}: got {len(js)} expected {ky}")
            rows.extend(js)
    A = pd.DataFrame(rows)
    for c in L.F_AMR:
        if c not in A.columns:
            A[c] = None
    A["pmid"] = A["pmid"].map(lambda v: ";".join(map(str, v)) if isinstance(v, list) else v)
    A = A[L.F_AMR].drop_duplicates("id")
    sai = A[A.evidence != "Laboratory Method"]
    assert len(sai) == 0, f"Non-lab records leaked: {len(sai)}"
    return A


def fetch_sp_gene_batched(gids):
    lo = [gids[i:i + 40] for i in range(0, len(gids), 40)]
    rows = []
    t0 = time.time()
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        for k, js in enumerate(ex.map(LG.mot_lo, lo)):
            rows.extend(js)
            if k % 10 == 0 or k == len(lo) - 1:
                print(f"  sp_gene batch {k+1}/{len(lo)}: {len(rows):,} hits ({time.time()-t0:.1f}s)", flush=True)
    S = pd.DataFrame(rows)
    for c in LG.F:
        if c not in S.columns:
            S[c] = None
    S = S[LG.F].drop_duplicates("id")
    return S


def fetch_ncbi_proteins_safe(accs):
    """Tai trinh tu protein RefSeq tu NCBI E-utilities theo lo 50, bo qua an toan neu co ID bi xoa."""
    seqs = {}
    for i in range(0, len(accs), 50):
        chunk = accs[i:i + 50]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=protein&id={','.join(chunk)}&rettype=fasta&retmode=text"
        )
        txt = HTD.http_get(url)
        cur_id, buf = None, []
        for line in txt.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(buf)
                cur_id = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if cur_id is not None:
            seqs[cur_id] = "".join(buf)
        time.sleep(0.35)
    return seqs


@torch.no_grad()
def encode_esm2_subset(accs, seq_dict, model_name, batch_size, need_res=False):
    print(f"Encoding {len(accs)} new proteins with {model_name} (need_res={need_res})...", flush=True)
    tok = AutoTokenizer.from_pretrained(model_name)
    mod = AutoModel.from_pretrained(model_name)
    mod.eval()
    d = mod.config.hidden_size
    means = np.zeros((len(accs), d), dtype=np.float32)
    res_dict = {} if need_res else None
    t0 = time.time()
    for start in range(0, len(accs), batch_size):
        chunk_ids = accs[start:start + batch_size]
        chunk_seqs = ["".join(HB.tokenize_protein_base(seq_dict[a])) for a in chunk_ids]
        # Guard against ultra-long (>2000aa) hypothetical fusions if any by windowing
        non_empty = [s if len(s) > 0 else "M" for s in chunk_seqs]
        enc = tok(non_empty, return_tensors="pt", padding=True, truncation=True, max_length=1500)
        out = mod(**enc).last_hidden_state.cpu().numpy()
        for bi, (acc, sq) in enumerate(zip(chunk_ids, non_empty)):
            L_eff = min(len(sq), 1498)
            r = out[bi, 1:1 + L_eff, :]
            means[start + bi] = r.mean(axis=0)
            if need_res:
                res_dict[acc] = r.astype(np.float16)
        if (start // batch_size) % 10 == 0 or start + batch_size >= len(accs):
            print(f"  {model_name.split('/')[-1]} {min(start + batch_size, len(accs))}/{len(accs)} ({time.time()-t0:.1f}s)", flush=True)
    return means, res_dict


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()
    torch.set_num_threads(min(4, torch.get_num_threads()))

    # 1. Fetch & clean AMR MICs for E. coli (562) and K. pneumoniae (573)
    raw_all, clean_all, meta_all = [], [], []
    selected_gids = []
    for sp_tag, tid, min_drugs in [("E_coli", 562, 4), ("K_pneumoniae", 573, 3)]:
        print(f"\n=== Fetching {sp_tag} (taxon {tid}) ===", flush=True)
        f_raw = OUT / f"hax_{sp_tag}_amr_raw.csv"
        if f_raw.exists():
            A = pd.read_csv(f_raw, dtype=str)
            print(f"  Cached {f_raw.name}: {len(A):,} rows", flush=True)
        else:
            A = fetch_amr_for_taxon(tid, DRUGS)
            A.to_csv(f_raw, index=False)
            print(f"  Saved {f_raw.name}: {len(A):,} rows", flush=True)

        M, info = HDEM.lam_sach(A, DRUGS)
        print(f"  Cleaned {sp_tag}: {info}", flush=True)

        # Deterministic selection of up to 600 multi-drug genomes BEFORE fetching genome meta/genes
        g_cnt = M.groupby("genome_id").antibiotic.nunique().reset_index(name="n_drugs")
        cand = g_cnt[g_cnt.n_drugs >= min_drugs].sort_values(["n_drugs", "genome_id"], ascending=[False, True])
        # Fetch metadata for top 900 candidates so after deduplicating BioSamples we get clean <= 600 unique BioSamples
        pool_gids = cand.head(900).genome_id.astype(str).tolist()
        G, thieu = L.lay_genome(pool_gids)
        G["genome_id"] = G.genome_id.astype(str)
        G = G.merge(cand, on="genome_id", how="inner")
        G = G.sort_values(["n_drugs", "genome_id"], ascending=[False, True])
        G["dup_bs"] = G.biosample_accession.notna() & (G.biosample_accession != "") & G.duplicated("biosample_accession")
        G = G[~G.dup_bs].head(MAX_GENOMES_PER_SPECIES).copy()
        G["species_tag"] = sp_tag
        chosen = set(G.genome_id)
        M_sub = M[M.genome_id.isin(chosen)].copy()
        M_sub["species_tag"] = sp_tag
        M_sub = M_sub.merge(
            G[["genome_id", "species", "mlst", "biosample_accession", "isolation_country", "collection_year", "host_name"]],
            on="genome_id", how="left",
        )
        M_sub["kind"] = np.where(M_sub.sign.isin(["<=", "<"]), 1, np.where(M_sub.sign.isin([">", ">="]), 2, 0))
        M_sub["khang"] = [
            int(HH.nhan_khang(np.array([t]), np.array([k]), H.CLSI[ab][1], "kiem_duyet")[0])
            for t, k, ab in zip(M_sub.t.values, M_sub.kind.values, M_sub.antibiotic.values)
        ]
        M_sub["log2_S"] = M_sub.antibiotic.map(lambda ab: float(np.log2(H.CLSI[ab][0])))
        clean_all.append(M_sub)
        meta_all.append(G)
        selected_gids.extend(sorted(chosen))
        print(f"  Selected {sp_tag}: {len(G)} unique-BioSample genomes, {len(M_sub):,} MIC obs, "
              f"{int((M_sub.kind==0).sum()):,} exact, {int(M_sub.khang.sum()):,} R", flush=True)

    M_cg = pd.concat(clean_all, ignore_index=True)
    G_cg = pd.concat(meta_all, ignore_index=True)
    M_cg.to_csv(OUT / "hax_mic_sach.csv", index=False)
    G_cg.to_csv(OUT / "hax_genome_meta.csv", index=False)

    # 2. Fetch NDARO sp_gene for all selected cross-genus genomes
    print(f"\n=== Fetching NDARO sp_gene for {len(selected_gids)} cross-genus genomes ===", flush=True)
    f_sp = OUT / "hax_sp_gene_ndaro.csv"
    if f_sp.exists():
        S_cg = pd.read_csv(f_sp, dtype=str)
        print(f"  Cached {f_sp.name}: {len(S_cg):,} hits", flush=True)
    else:
        S_cg = fetch_sp_gene_batched(sorted(set(selected_gids)))
        S_cg.to_csv(f_sp, index=False)
        print(f"  Saved {f_sp.name}: {len(S_cg):,} hits across {S_cg.genome_id.nunique()} genomes", flush=True)

    # 3. Rebuild 30-family P1a matrix (exact HAG ho_P1) and alB allele indicators (exact HAL)
    p1a_sal = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")
    cols_30 = list(p1a_sal.columns)
    assert len(cols_30) == 30
    P1a_cg = HDT.ma_tran(S_cg, HDT.ho_P1, cols_30, sorted(set(selected_gids)))
    P1a_cg.to_csv(OUT / "hax_dac_trung_P1a.csv")

    # Build allele catalog alB_cg using exact HAL variant B rules!
    S_cg_copy = S_cg.copy()
    S_cg_copy["kh"] = HA.ky_hieu(S_cg_copy)
    rB = [HA.gan_B(s if isinstance(s, str) else "", p)
          for s, p in zip(S_cg_copy.kh, S_cg_copy["product"])]
    S_cg_copy["thuoc_B"] = [x[0] for x in rB]
    alB_cg = HA.ma_tran(S_cg_copy, sorted(set(selected_gids)), "thuoc_B")
    alB_cg.to_csv(OUT / "hax_allele_bo_gen_B.csv")

    # 4. Identify ALL unique RefSeq proteins (Salmonella 179 + NEW cross-genus accessions) & fetch FASTA
    sal_meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    sal_accs = sal_meta.source_id.tolist()
    sal_set = set(sal_accs)

    cg_accs_all = sorted(S_cg.source_id.dropna().unique().tolist())
    new_accs = [a for a in cg_accs_all if a not in sal_set]
    print(f"\n=== Protein inventory: Salmonella={len(sal_accs)}, Cross-genus total={len(cg_accs_all)}, "
          f"BRAND-NEW unseen in ALL Salmonella={len(new_accs)} ===", flush=True)

    f_new_fa = OUT / "hax_new_proteins.fasta"
    if f_new_fa.exists():
        new_seqs = {}
        cur, buf = None, []
        for ln in f_new_fa.read_text(encoding="utf-8").splitlines():
            if ln.startswith(">"):
                if cur is not None:
                    new_seqs[cur] = "".join(buf)
                cur, buf = ln[1:].split()[0], []
            elif ln.strip():
                buf.append(ln.strip())
        if cur is not None:
            new_seqs[cur] = "".join(buf)
        print(f"  Cached {f_new_fa.name}: {len(new_seqs)}/{len(new_accs)} sequences", flush=True)
    else:
        print(f"  Fetching {len(new_accs)} brand-new RefSeq proteins from NCBI E-utilities...", flush=True)
        new_seqs = fetch_ncbi_proteins_safe(new_accs)
        with open(f_new_fa, "w", encoding="utf-8") as fh:
            for a in new_accs:
                if a in new_seqs and len(new_seqs[a]) > 0:
                    fh.write(f">{a}\n{new_seqs[a]}\n")
        print(f"  Fetched {len(new_seqs)}/{len(new_accs)} sequences", flush=True)

    valid_new_accs = [a for a in new_accs if a in new_seqs and len(HB.tokenize_protein_base(new_seqs[a])) > 0]
    missing_new = [a for a in new_accs if a not in set(valid_new_accs)]
    print(f"  Valid new sequences: {len(valid_new_accs)} (missing/empty: {len(missing_new)})", flush=True)

    # Save metadata for new proteins
    ec_gids = set(G_cg[G_cg.species_tag == "E_coli"].genome_id)
    kp_gids = set(G_cg[G_cg.species_tag == "K_pneumoniae"].genome_id)
    new_meta_rows = []
    for a in valid_new_accs:
        sub = S_cg_copy[S_cg_copy.source_id == a]
        kh = sub.kh.dropna().mode()
        kh_s = kh.iloc[0] if len(kh) else ""
        prod = sub["product"].dropna().iloc[0] if sub["product"].notna().any() else ""
        new_meta_rows.append(dict(
            source_id=a, ky_hieu=kh_s, aa_len=len(new_seqs[a]),
            n_ecoli=len(set(sub.genome_id) & ec_gids),
            n_kpneumo=len(set(sub.genome_id) & kp_gids),
            product=prod,
        ))
    pd.DataFrame(new_meta_rows).to_csv(OUT / "hax_new_proteins_meta.csv", index=False)

    # 5. Unsupervised ESM-2 (35M mean+res, 150M mean) encoding for ALL valid new proteins (real + MD5 AA-shuffled)
    shuf_new_seqs = {}
    for a in valid_new_accs:
        sd = int(hashlib.md5(a.encode()).hexdigest()[:8], 16)
        shuf_new_seqs[a] = HB.shuffle_sequence(new_seqs[a], sd)

    if len(valid_new_accs) > 0:
        m35_r, r35_r = encode_esm2_subset(valid_new_accs, new_seqs, "facebook/esm2_t12_35M_UR50D", 8, need_res=True)
        m35_s, _ = encode_esm2_subset(valid_new_accs, shuf_new_seqs, "facebook/esm2_t12_35M_UR50D", 8, need_res=False)
        m150_r, _ = encode_esm2_subset(valid_new_accs, new_seqs, "facebook/esm2_t30_150M_UR50D", 4, need_res=False)
        m150_s, _ = encode_esm2_subset(valid_new_accs, shuf_new_seqs, "facebook/esm2_t30_150M_UR50D", 4, need_res=False)
        np.save(OUT / "hax_new_esm2_35m_real.npy", m35_r)
        np.save(OUT / "hax_new_esm2_35m_shuf.npy", m35_s)
        np.save(OUT / "hax_new_esm2_150m_real.npy", m150_r)
        np.save(OUT / "hax_new_esm2_150m_shuf.npy", m150_s)
        np.savez_compressed(OUT / "hax_new_esm2_35m_res_real.npz", **r35_r)

    # 6. Print clean feasibility & provenance summary (ZERO model evaluations!)
    print("\n=== FEASIBILITY SUMMARY (CROSS-GENUS & CROSS-LAB) ===")
    for sp_tag, sub in M_cg.groupby("species_tag"):
        print(f"\n--- {sp_tag}: {sub.genome_id.nunique()} genomes, {len(sub):,} obs, "
              f"{int((sub.kind==0).sum()):,} exact, {int(sub.khang.sum()):,} R ---")
        tab = sub.groupby("antibiotic").agg(
            n=("t", "size"),
            n_exact=("kind", lambda v: int((v == 0).sum())),
            n_R=("khang", "sum"),
            R_rate=("khang", "mean"),
        )
        print(tab.round(4).to_string())
        print("  Top platforms:", sub.laboratory_typing_platform.fillna("(missing)").value_counts().head(5).to_dict())
        print("  Top methods  :", sub.laboratory_typing_method.fillna("(missing)").value_counts().head(5).to_dict())
        print("  Top countries:", sub.isolation_country.fillna("(missing)").value_counts().head(6).to_dict())
        print("  Standards    :", sub.testing_standard.fillna("(missing)").value_counts().head(4).to_dict())

    prov = dict(
        timestamp=time.strftime("%Y-%m-%d %H:%M:%S %z"),
        n_genomes_total=int(G_cg.genome_id.nunique()),
        n_ecoli=int((G_cg.species_tag == "E_coli").sum()),
        n_kpneumo=int((G_cg.species_tag == "K_pneumoniae").sum()),
        n_mic_obs=int(len(M_cg)),
        n_new_proteins_valid=len(valid_new_accs),
        n_new_proteins_missing=len(missing_new),
        elapsed_sec=round(time.time() - t_all, 1),
    )
    (OUT / "provenance_hax.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print(f"\nHOAN TAT buoc 0 HAX trong {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
