"""Dot AS: ciprofloxacin ba lop, va dua 157 bo gen bi rot tro lai (dem thu sau).

  python code/gr1_catalog/part_as.py > results/gr1_catalog_20261208/part_as_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AS.md.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40)


def keyed(path):
    f = pd.read_csv(path, dtype=str)
    return f.set_index(f.columns[0])


lab = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
keys = lab.index
meta = keyed(ROOT / "results/seqgraph_data/external_meta.csv").reindex(keys)
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni = uni[uni.cohort == "external"].set_index("key").drop(columns="cohort").astype(int)
det = keyed(ROOT / "results/seqgraph_data/external_determ.csv").reindex(keys)
qr = keyed(ROOT / "results/seqgraph_data/external_qrdr_residues.csv").reindex(keys)
in_coh = keys.isin(uni.index)
print(f"bang nhan {len(keys)} bo gen | trong cohort {int(in_coh.sum())} | bi rot {int((~in_coh).sum())}")

# ------------------------------------------------------------------ dot bien QRDR
WT = {"gyrA_83": "S", "gyrA_87": "D", "parC_80": "S", "parC_84": "E"}
du = qr[list(WT)].notna().all(axis=1)
n_dot = sum((qr[c].notna() & (qr[c] != w)).astype(int) for c, w in WT.items())
n_dot = n_dot.where(du)
print(f"co du bon vi tri QRDR: {int(du.sum())} | thieu mot phan: {int((qr[list(WT)].notna().any(axis=1) & ~du).sum())}")

# ------------------------------------------------------------------ PMQR
pm = pd.Series(0, index=keys, dtype=float)
u = uni.reindex(keys)
pm[in_coh] = (u.loc[in_coh, ["qnr", "aac6Ib-cr", "oqx"]] > 0).sum(axis=1)
qs = pd.to_numeric(det["qnrS"], errors="coerce").fillna(0)
pm[~in_coh] = (qs[~in_coh] > 0).astype(int)
n_qd = n_dot + pm
print(f"PMQR trong cohort tu ma tran thong nhat; o bo gen bi rot chi co qnrS: {int((pm[~in_coh] > 0).sum())} bo mang")

# ------------------------------------------------------------------ lop MIC
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)


def lop_mic(ab, s_max, r_min, gt_r):
    r = raw[(raw.antibiotic == ab) & (raw.evidence == "Laboratory Method") & (raw.measurement_unit == "mg/L")].copy()
    r["v"] = pd.to_numeric(r.measurement_value, errors="coerce")
    r = r[r.v.notna() & r.genome_id.isin(keys)]

    def one(row):
        sg = row.measurement_sign.strip() if isinstance(row.measurement_sign, str) else ""
        v = row.v
        if sg in ("<=", "<"):
            return "S" if v <= s_max else "?"
        if sg in (">", ">="):
            return "R" if v >= gt_r else "?"
        if sg in ("", "=", "=="):
            return "S" if v <= s_max else ("R" if v >= r_min else "I")
        return "?"
    r["lop"] = r.apply(one, axis=1)
    r = r[r.lop != "?"]
    g = r.groupby("genome_id").lop.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung_dot")
    print(f"{ab}: {r.genome_id.nunique()} bo gen xep lop duoc | xung dot {int((g == 'xung_dot').sum())}")
    return g[g != "xung_dot"].reindex(keys)


cip = lop_mic("ciprofloxacin", 0.06, 1, 0.5)
nal = lop_mic("nalidixic acid", 16, 32, 16)
nal = nal.replace({"I": np.nan})   # NAL: CLSI khong co muc trung gian; o giua 16 va 32 khong co gia tri nao

# ------------------------------------------------------------------ nhan chu cho bo gen khong co MIC
rc = raw[(raw.antibiotic == "ciprofloxacin") & (raw.evidence != "Computational Method")
         & raw.resistant_phenotype.isin(["Susceptible", "Intermediate", "Resistant"]) & raw.genome_id.isin(keys)]
chu = rc.groupby("genome_id").resistant_phenotype.agg(lambda x: x.iloc[0][0] if x.nunique() == 1 else "xung_dot")
chu = chu[chu != "xung_dot"].reindex(keys)

T = pd.DataFrame({"trong_cohort": in_coh, "serovar": meta.serovar, "st": meta.mlst.str.extract(r"(\d+)$")[0],
                  "n_dot": n_dot, "n_pmqr": pm, "n_qd": n_qd, "cip": cip, "nal": nal, "chu_cip": chu})
T["luat"] = np.select([T.n_qd == 0, T.n_qd == 1, T.n_qd >= 2], ["S", "I", "R"], default="?")
T.loc[T.n_qd.isna(), "luat"] = "?"
T.to_csv(OUT / "as_bo_gen.csv")


def cat_qd(x):
    return np.where(x.isna(), "khong co", np.where(x >= 3, "tu 3", x.astype("Int64").astype(str)))


# ------------------------------------------------------------------ tap cham chinh
M = T[T.cip.notna() & T.n_qd.notna()].copy()
print(f"\ntap cham chinh (co lop MIC va bang QRDR): {len(M)} bo gen | trong cohort {int(M.trong_cohort.sum())} "
      f"| bi rot {int((~M.trong_cohort).sum())}")
print("\n" + "=" * 30, "bang 1, n_qd so voi lop MIC CIP")
for ten, sub in (("ca tap", M), ("trong cohort", M[M.trong_cohort]), ("bi rot", M[~M.trong_cohort])):
    print(f"--- {ten}")
    print(pd.crosstab(pd.Series(cat_qd(sub.n_qd), index=sub.index, name="n_qd"), sub.cip.rename("lop_MIC"))
          .reindex(columns=["S", "I", "R"], fill_value=0).to_string())

print("\n" + "=" * 30, "bang 2, theo to hop")
to_hop = np.select([(M.n_dot == 0) & (M.n_pmqr == 0), (M.n_dot > 0) & (M.n_pmqr == 0),
                    (M.n_dot == 0) & (M.n_pmqr > 0)], ["khong co gi", "chi dot bien", "chi PMQR"], default="ca hai")
M["to_hop"] = to_hop
M["to_hop_chi_tiet"] = M.to_hop + np.where(M.to_hop == "chi dot bien", " " + M.n_dot.astype(int).astype(str), "")
print(pd.crosstab(M.to_hop_chi_tiet, M.cip).reindex(columns=["S", "I", "R"], fill_value=0).to_string())

# ------------------------------------------------------------------ du doan
acc = float((M.luat == M.cip).mean())
print(f"\nAS1 du doan: luat ba lop trung lop MIC tu 0,97 -> {acc:.4f} ({int((M.luat == M.cip).sum())} tren {len(M)}) -> "
      f"{'dat' if acc >= 0.97 else 'TRUOT'}")
ns = M.cip.isin(["I", "R"]); call = M.n_qd >= 1
sen = float((ns & call).sum() / ns.sum()); spe = float((~ns & ~call).sum() / (~ns).sum())
print(f"AS2 du doan: khong nhay, do nhay tu 0,90 va do dac hieu tu 0,99 -> do nhay {sen:.4f} "
      f"({int((ns & call).sum())}/{int(ns.sum())}), do dac hieu {spe:.4f} ({int((~ns & ~call).sum())}/{int((~ns).sum())}) -> "
      f"{'dat' if sen >= 0.90 and spe >= 0.99 else 'TRUOT'}")
R_ = M.cip == "R"
k3 = int((R_ & (M.n_qd >= 2)).sum())
print(f"AS3 du doan: trong bo gen khang, tu 80 phan tram co n_qd tu 2 -> {k3} tren {int(R_.sum())} = "
      f"{k3 / max(int(R_.sum()), 1):.4f} -> {'dat' if int(R_.sum()) and k3 / R_.sum() >= 0.80 else 'TRUOT'}")
one = M.n_qd == 1
k4 = int((one & R_).sum())
print(f"AS4 du doan: trong bo gen co dung mot yeu to, khong qua 10 phan tram khang -> {k4} tren {int(one.sum())} = "
      f"{k4 / max(int(one.sum()), 1):.4f} -> {'dat' if int(one.sum()) and k4 / one.sum() <= 0.10 else 'TRUOT'}")
d1 = (M.n_dot == 1) & (M.n_pmqr == 0)
k5 = int((d1 & ns).sum())
print(f"AS5 du doan: mot dot bien QRDR khong PMQR, tu 85 phan tram khong nhay -> {k5} tren {int(d1.sum())} = "
      f"{k5 / max(int(d1.sum()), 1):.4f} -> {'dat' if int(d1.sum()) and k5 / d1.sum() >= 0.85 else 'TRUOT'}")
N = T[T.nal.notna() & T.n_qd.notna()]
a1 = N[(N.n_dot == 1) & (N.n_pmqr == 0)]; a2 = N[(N.n_dot == 0) & (N.n_pmqr >= 1)]
f1 = float((a1.nal == "R").mean()) if len(a1) else np.nan
f2 = float((a2.nal == "R").mean()) if len(a2) else np.nan
print(f"AS6 du doan: NAL, mot dot bien tu 90 phan tram khang; chi PMQR khong qua mot nua khang -> "
      f"{int((a1.nal == 'R').sum())}/{len(a1)} = {f1:.4f}; {int((a2.nal == 'R').sum())}/{len(a2)} = {f2:.4f} -> "
      f"{'dat' if (f1 >= 0.90 and f2 <= 0.5) else 'TRUOT'}")

# ------------------------------------------------------------------ phai bao
print("\n" + "=" * 30, "bang 3, nhan chu (lab ghi S I R) cho bo gen KHONG co lop MIC, bao rieng")
L = T[T.cip.isna() & T.chu_cip.notna() & T.n_qd.notna()]
print(f"{len(L)} bo gen | trong cohort {int(L.trong_cohort.sum())} | bi rot {int((~L.trong_cohort).sum())}")
for ten, sub in (("ca tap", L), ("bi rot", L[~L.trong_cohort])):
    print(f"--- {ten}")
    print(pd.crosstab(pd.Series(cat_qd(sub.n_qd), index=sub.index, name="n_qd"), sub.chu_cip.rename("chu"))
          .reindex(columns=["S", "I", "R"], fill_value=0).to_string())

print("\n" + "=" * 30, "serovar va ST cua bo gen khang")
for ten, mk in (("khang theo MIC", T.cip == "R"), ("khang theo chu, khong co MIC", T.cip.isna() & (T.chu_cip == "R"))):
    sub = T[mk]
    print(f"--- {ten}: {len(sub)} bo gen")
    print(sub.groupby(["serovar", "st"]).size().sort_values(ascending=False).head(12).to_string())
    print("    n_qd:", sub.n_qd.value_counts(dropna=False).sort_index().to_dict())

print("\n" + "=" * 30, "bang cua dem thu nam, theo ho gene cua ma tran thong nhat, de so")
coh = T[T.trong_cohort & T.cip.notna()]
uu = uni.reindex(coh.index)
lst = ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"]
grp = np.where((uu.gyrA > 0) & (uu[["qnr", "parC", "aac6Ib-cr", "oqx"]].sum(axis=1) == 0), "chi gyrA",
      np.where((uu.qnr > 0) & (uu[["gyrA", "parC", "aac6Ib-cr", "oqx"]].sum(axis=1) == 0), "chi qnr",
      np.where(uu[lst].sum(axis=1) == 0, "khong ho nao", "ho khac hoac to hop")))
print(pd.crosstab(pd.Series(grp, index=coh.index, name="nhom"), coh.cip).reindex(columns=["S", "I", "R"], fill_value=0).to_string())
print("doi chieu ho gyrA cua AMRFinderPlus voi residue QRDR (bo gen trong cohort co bang QRDR):")
cq = T[T.trong_cohort & T.n_dot.notna()]
print(pd.crosstab((uni.reindex(cq.index).gyrA > 0).rename("ho_gyrA"), cq.n_dot.rename("n_dot")).to_string())

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham: nhom khang bi thieu du lieu")
R_chu = T.index[T.cip.isna() & (T.chu_cip == "R")]
print(f"bo gen khang theo chu: {len(R_chu)} | trong cohort {int(T.loc[R_chu, 'trong_cohort'].sum())}")
print("  vi tri QRDR co gia tri (so bo gen):", qr.loc[R_chu, list(WT)].notna().sum().to_dict())
print("  residue gyrA 83 / 87, parC 80 / 84 o cac bo gen ay:")
print(qr.loc[R_chu, list(WT)].fillna("-").value_counts().head(8).to_string())
dg = det.reindex(T.index)[["gyrA", "parC", "qnrS"]].apply(pd.to_numeric, errors="coerce").fillna(0)
T["n_cu"] = (dg > 0).sum(axis=1)
print("  bang gene cu (external_determ): so gene quinolone mang (gyrA, parC, qnrS) o nhom khang theo chu:",
      T.loc[R_chu, "n_cu"].value_counts().sort_index().to_dict())
print("--- n_cu so voi lop, moi bo gen co lop MIC")
print(pd.crosstab(T.n_cu[T.cip.notna()], T.cip[T.cip.notna()]).reindex(columns=["S", "I", "R"], fill_value=0).to_string())
print("--- n_cu so voi chu, bo gen KHONG co lop MIC")
mk = T.cip.isna() & T.chu_cip.notna()
print(pd.crosstab(T.n_cu[mk], T.chu_cip[mk]).reindex(columns=["S", "I", "R"], fill_value=0).to_string())
print("\n--- cac bo gen lech o tap cham chinh")
for ten, q in (("khong nhay ma n_qd bang 0", (M.n_qd == 0) & M.cip.isin(["I", "R"])),
               ("nhay ma n_qd bang 1", (M.n_qd == 1) & (M.cip == "S")),
               ("khang", M.cip == "R")):
    print(f"  {ten}:")
    for g in M.index[q]:
        rr = raw[(raw.antibiotic == "ciprofloxacin") & (raw.genome_id == g) & (raw.evidence == "Laboratory Method")]
        print(f"    {g} {M.at[g, 'serovar']} ST{M.at[g, 'st']} | n_dot {M.at[g, 'n_dot']:.0f} n_pmqr {M.at[g, 'n_pmqr']:.0f} | "
              f"MIC CIP {list(zip(rr.measurement_sign.fillna(''), rr.measurement_value))} | NAL {M.at[g, 'nal']} | "
              f"residue {qr.loc[g, list(WT)].tolist()}")
