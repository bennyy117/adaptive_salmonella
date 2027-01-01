from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H

OUT = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
TAM = ["Heidelberg", "Saintpaul", "Enteritidis", "Kentucky", "Anatum", "Infantis", "Montevideo",
       "Newport"]
GOP = {"Typhimurium var. 5-": "Typhimurium", "Typhimurium var. Copenhagen": "Typhimurium",
       "I 4,5,12:i:-": "I 4,[5],12:i:-", "I 4,12:i:-": "I 4,[5],12:i:-"}


# thực hiện xử lý cho hàm thuoc nghien cuu
def thuoc_nghien_cuu():
    return list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                            index_col=0).index)


# nhu chayhc.load(): laboratory method, so doc duoc, mg/l, quy ve day nhan doi
def lam_sach(A, thuoc):
    A = A.copy()
    A["v"] = pd.to_numeric(A.measurement_value, errors="coerce")
    n0 = len(A)
    A = A[(A.evidence == "Laboratory Method") & A.v.notna() & (A.measurement_unit == "mg/L")
          & A.antibiotic.isin(thuoc)].copy()
    A["sign"] = A.measurement_sign.fillna("=").replace("", "=")
    A["t"] = A.v.map(H.snap)
    g = A.groupby(["genome_id", "antibiotic"])
    k = g.agg(n=("t", "size"), nt=("t", "nunique"), ns=("sign", "nunique")).reset_index()
    xung = k[(k.nt > 1) | (k.ns > 1)][["genome_id", "antibiotic"]]
    A = A.merge(xung.assign(_x=1), on=["genome_id", "antibiotic"], how="left")
    bo_xung = int(A._x.notna().sum())
    A = A[A._x.isna()].drop(columns="_x")
    A = A.sort_values("id").drop_duplicates(["genome_id", "antibiotic"])
    info = dict(ban_ghi_vao=n0, cap_mau_thuan=int(len(xung)), ban_ghi_bo_vi_mau_thuan=bo_xung,
                cap_giu=int(len(A)))
    return A, info


# chạy quy trình chính của kịch bản
def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    thuoc = thuoc_nghien_cuu()
    A = pd.read_csv(OUT / "hag_amr_lab_raw.csv", dtype=str)
    G = pd.read_csv(OUT / "hag_genome_meta.csv", dtype=str)
    raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str,
                      usecols=["genome_id"])
    da_co = set(raw.genome_id.astype(str))
    print(f"ban ghi: {len(A)}; evidence: {A.evidence.value_counts().to_dict()}; "
          f"don vi: {A.measurement_unit.value_counts().to_dict()}")
    M, info = lam_sach(A, thuoc)
    print("lam sach:", info)
    G["nhom"] = G.serovar.map(lambda s: GOP.get(s, s))
    G["trong_cohort_raw"] = G.genome_id.isin(da_co)
    G["serovar_tam"] = G.nhom.isin(TAM)
    G = G.sort_values("genome_id")
    G["trung_biosample"] = G.biosample_accession.notna() & G.duplicated("biosample_accession")
    print(f"bo gen: {len(G)}; trong cohort raw: {int(G.trong_cohort_raw.sum())}; "
          f"serovar tam: {int(G.serovar_tam.sum())}; trung biosample: {int(G.trung_biosample.sum())}")
    M = M.merge(G[["genome_id", "nhom", "serovar", "trong_cohort_raw", "serovar_tam",
                   "trung_biosample", "biosample_accession", "collection_year",
                   "isolation_country"]], on="genome_id", how="left")
    M["kind"] = np.where(M.sign.isin(["<=", "<"]), 1, np.where(M.sign.isin([">", ">="]), 2, 0))
    rmin = M.antibiotic.map(lambda a: H.CLSI.get(a, (np.nan, np.nan))[1])
    M["khang"] = np.where(rmin.notna(), (M.t >= np.log2(rmin.astype(float))).astype(float), np.nan)
    M.to_csv(OUT / "hag_mic_sach.csv", index=False)

    N = M[~M.serovar_tam & ~M.trong_cohort_raw & ~M.trung_biosample].copy()
    C = M[M.serovar_tam & ~M.trong_cohort_raw & ~M.trung_biosample].copy()
    rows = []
    for ten, D in [("moi", N), ("doi_chung_serovar_cu", C)]:
        for (nh, ab), d in D.groupby(["nhom", "antibiotic"]):
            rows.append(dict(tap=ten, nhom=nh, thuoc=ab, n_tat=len(d), n_chinh_xac=int((d.kind == 0).sum()),
                             n_trai=int((d.kind == 1).sum()), n_phai=int((d.kind == 2).sum()),
                             n_khang=(int(d.khang.sum()) if d.khang.notna().any() else np.nan),
                             co_clsi=ab in H.CLSI))
    K = pd.DataFrame(rows)
    K.to_csv(OUT / "hag_kha_thi.csv", index=False)
    for ten in ["moi", "doi_chung_serovar_cu"]:
        k = K[K.tap == ten]
        s = k.groupby("nhom").agg(
            bo_gen=("n_tat", "max"),
            thuoc_ge20_chinh_xac=("n_chinh_xac", lambda v: int((v >= 20).sum())),
            thuoc_ge60_tat=("n_tat", lambda v: int((v >= 60).sum())))
        D = N if ten == "moi" else C
        s["bo_gen_co_mic"] = D.groupby("nhom").genome_id.nunique()
        s["bo_gen_ge5_thuoc"] = D.groupby(["nhom", "genome_id"]).size().ge(5).groupby("nhom").sum()
        s = s.sort_values("bo_gen_co_mic", ascending=False)
        print(f"\n=== {ten}: theo nhom ===")
        print(s.head(40).to_string())
    print("\n=== moi: so do chinh xac theo nhom x thuoc (nhom >= 40 bo gen) ===")
    k = K[K.tap == "moi"]
    lon = N.groupby("nhom").genome_id.nunique()
    lon = lon[lon >= 40].index
    print(k[k.nhom.isin(lon)].pivot(index="nhom", columns="thuoc", values="n_chinh_xac")
          .fillna(0).astype(int).to_string())
    print("\n=== moi: so bo gen co MIC (moi loai) theo nhom x thuoc ===")
    print(k[k.nhom.isin(lon)].pivot(index="nhom", columns="thuoc", values="n_tat")
          .fillna(0).astype(int).to_string())
    print("\n=== moi: so ca khang CLSI theo nhom x thuoc ===")
    kk = k[k.nhom.isin(lon) & k.co_clsi]
    print(kk.pivot(index="nhom", columns="thuoc", values="n_khang").fillna(0).astype(int).to_string())


if __name__ == "__main__":
    main()
