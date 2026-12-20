"""Dem thu nam muoi chin: cham GT1 toi GT4 theo PREREGISTRATION_GT.md. Chi dung tep da co cua dem 51.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gt.py > results/co_them_gi_20270116/part_gt_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2, fisher_exact

ROOT = Path(__file__).resolve().parents[2]
G = ROOT / "results/csdl_sai_goi_20270108"
OUT = ROOT / "results/co_them_gi_20270116"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}

R = pd.read_csv(G / "gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
D = R[R.du == True].copy()  # noqa: E712
for c in ("co_o_sai",):
    D[c] = D[c].astype(bool)
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((G / "gl_gene_tung").glob("*.csv"))])
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
so_ho = Gn.groupby("bo_gen").ho.nunique()
D["so_ho"] = D.genome_id.map(so_ho).fillna(0).astype(int)
A = pd.concat([pd.read_csv(G / "gl_bvbrc_amr.csv", dtype=str), pd.read_csv(G / "gl_bvbrc_amr_them.csv", dtype=str)])
for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
    if c not in A.columns:
        A[c] = None
A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()].copy()


def goi(r):
    ph = str(r.resistant_phenotype).lower()
    if ph in ("resistant", "intermediate"):
        return 1
    if ph == "susceptible":
        return 0
    try:
        v = float(r.measurement_value)
    except (TypeError, ValueError):
        return None
    if str(r.measurement_sign) in ("<=", "<"):
        return 0
    return int(v * (2 if str(r.measurement_sign) == ">" else 1) >= NG[r.thuoc])


A["goi"] = [goi(r) for r in A.itertuples()]
kh = {}
for (g, d), x in A.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        kh.setdefault(str(g), {})[d] = v.pop()
D["so_khang"] = D.genome_id.map(lambda g: sum(kh.get(g, {}).values())).astype(int)
D["trai"] = (D.nhom == "trai").astype(int)
D["muc_gene"] = D.so_ho.clip(upper=4)
D["muc_khang"] = D.so_khang.clip(upper=3)
D["y"] = D.co_o_sai.astype(int)
print(f"ban ghi: {len(D)} | trai {int(D.trai.sum())} | doi chung {int((1 - D.trai).sum())}")
print("\nphan bo luong gene theo nhom (muc 0 toi 4 tro len):")
print(pd.crosstab(D.nhom, D.muc_gene).to_string())
print("\nphan bo luong khang theo nhom (muc 0 toi 3 tro len):")
print(pd.crosstab(D.nhom, D.muc_khang).to_string())


def thiet_ke(cot_gene=True, cot_khang=False, cot_trai=True):
    X = pd.DataFrame(index=D.index)
    if cot_trai:
        X["trai"] = D.trai
    if cot_gene:
        for m in (1, 2, 3, 4):
            X[f"gene_{m}"] = (D.muc_gene == m).astype(int)
    if cot_khang:
        for m in (1, 2, 3):
            X[f"khang_{m}"] = (D.muc_khang == m).astype(int)
    return sm.add_constant(X.astype(float))


kq = {}
du = int(D.trai.sum()) >= 100 and int((1 - D.trai).sum()) >= 400
m1 = sm.Logit(D.y, thiet_ke()).fit(disp=0)
or1, p1 = float(np.exp(m1.params["trai"])), float(m1.pvalues["trai"])
ci1 = np.exp(m1.conf_int().loc["trai"].values)
print(f"\nGT1, mo hinh chinh (co trai va luong gene): ti so chenh hieu chinh {or1:.2f} (khoang 95 phan tram {ci1[0]:.2f} toi {ci1[1]:.2f}) | p hai phia {p1:.4f}")
print(m1.summary2().tables[1][["Coef.", "Std.Err.", "P>|z|"]].round(4).to_string())
kq["GT1"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if (or1 > 1 and p1 < 0.05) else "TRUOT")
m2 = sm.Logit(D.y, thiet_ke(cot_khang=True)).fit(disp=0)
or2, p2 = float(np.exp(m2.params["trai"])), float(m2.pvalues["trai"])
ci2 = np.exp(m2.conf_int().loc["trai"].values)
print(f"\nGT2, mo hinh phu (them luong khang): ti so chenh hieu chinh {or2:.2f} (khoang 95 phan tram {ci2[0]:.2f} toi {ci2[1]:.2f}) | p hai phia {p2:.4f}")
kq["GT2"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if (or2 > 1 and p2 < 0.05) else "TRUOT")
m_khong_trai = sm.Logit(D.y, thiet_ke(cot_trai=False)).fit(disp=0)
m_khong_gene = sm.Logit(D.y, thiet_ke(cot_gene=False)).fit(disp=0)
lr_trai = 2 * (m1.llf - m_khong_trai.llf); lr_gene = 2 * (m1.llf - m_khong_gene.llf)
print(f"\nGT3: chi binh phuong ti so hop ly, co trai {lr_trai:.2f} (1 bac tu do, p {chi2.sf(lr_trai, 1):.4f}) | "
      f"khoi luong gene {lr_gene:.2f} (4 bac tu do, p {chi2.sf(lr_gene, 4):.3g})")
kq["GT3"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if lr_gene > lr_trai else "TRUOT")
T = D[D.so_ho == 0]
tt, tc = T[T.trai == 1], T[T.trai == 0]


def co_bo_sot(g):
    return any(v == 1 for v in kh.get(g, {}).values())


a = sum(co_bo_sot(g) for g in tt.genome_id); c = sum(co_bo_sot(g) for g in tc.genome_id)
print(f"\nGT4: bo gen trong gene: trai {len(tt)} | doi chung {len(tc)}")
if len(tt) >= 30 and len(tc) >= 100:
    o4, p4 = fisher_exact([[a, len(tt) - a], [c, len(tc) - c]], alternative="greater")
    print(f"     co it nhat mot o bo sot: trai {a}/{len(tt)} ({a / len(tt):.3f}) | doi chung {c}/{len(tc)} ({c / len(tc):.3f}) | ti so chenh {o4:.2f} | p mot phia {p4:.4g}")
    kq["GT4"] = "DAT" if p4 < 0.05 else "TRUOT"
else:
    print("     khong du theo quy tac rong"); kq["GT4"] = "KHONG PHAI PHEP THU"
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gt_ket_qua.csv", header=["ket_qua"])
D[["genome_id", "nhom", "trai", "y", "so_ho", "muc_gene", "so_khang", "muc_khang"]].to_csv(OUT / "gt_du_lieu.csv", index=False)
