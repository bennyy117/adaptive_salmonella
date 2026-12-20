"""Kiem toan doc lap, ho ai_aj: cac con so ke ben (AI3, AI4, AI5, AJ4) khong nam trong sau menh de
chinh, kiem nhanh de biet co gi sai ro rang khong.

  python code/gr1_audit/audit_ai_aj_extras.py > results/gr1_audit_20261208/ai_aj_extras_console.txt

Doc cac tep da tinh lai doc lap: ai_aj_ai_rows_0_10.csv va ai_aj_aj_cells.csv.
"""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import audit_ai_aj_common as A  # noqa: E402

A.utf8()
T = pd.read_csv(A.OUT / "ai_aj_ai_rows_0_10.csv")
C = pd.read_csv(A.OUT / "ai_aj_aj_cells.csv")
NH = ["du_co", "cat_co", "vuot"]

print("AI4. hai thuoc nang nhat ganh bao nhieu khoang cach AP cua L2 (ban goc: AXO va FOX, 42,3%)")
G = pd.read_csv(A.ERA / "ai_by_drug.csv")
for pen in ("L2", "L1"):
    m = T[T.phat == pen].groupby("thuoc")[[f"ap_{b}" for b in NH]].mean()
    kc = (m.ap_cat_co - m.ap_vuot)
    g = G[G.phat == pen].set_index("thuoc")
    print(f"  [{pen}] lech lon nhat so voi ai_by_drug.csv: kc {np.abs(kc.round(4) - g.kc_thoi_ky).max():.5f} | "
          f"AP {np.abs(m.round(4).to_numpy() - g[[f'ap_{b}' for b in NH]].to_numpy()).max():.5f}")
    if pen == "L2":
        s_ = kc.sort_values(ascending=False)
        print(f"  [{pen}] {list(s_.index[:2])} ganh {s_.iloc[:2].sum():.4f} tren {s_.clip(lower=0).sum():.4f} = "
              f"{s_.iloc[:2].sum() / s_.clip(lower=0).sum():.1%}")
        print("  theo thuoc: " + " | ".join(f"{d} {v:+.4f}" for d, v in kc.items()))

print("\nAI5. L1 o ngan sach bang luat: vuot tru cat co khong qua 3 o")
g = T[T.phat == "L1"].groupby("hat")[["FN_khop_vuot", "FN_khop_cat_co"]].sum()
print(f"  {float((g.FN_khop_vuot - g.FN_khop_cat_co).mean()):+.1f} o -> {'dat' if (g.FN_khop_vuot - g.FN_khop_cat_co).mean() <= 3 else 'truot'}")

print("\nAJ4. hoi quy ti le bo sot (L2) theo n_duong va phan_nam_lon da chuan hoa (ban goc: +0,1807 [+0,0426; +0,2471])")
L2 = C[C.phat == "L2"].reset_index(drop=True)
yv = (L2.FN_mh / L2.R).round(4).to_numpy()


def hq(df, y):
    Z = df[["n_duong", "phan_nam_lon"]].round(4).to_numpy(float)
    Z = (Z - Z.mean(0)) / Z.std(0)
    Zd = np.column_stack([np.ones(len(Z)), Z])
    return Zd, np.linalg.lstsq(Zd, y, rcond=None)[0]


Zd, beta = hq(L2, yv)
print(f"  he so: hang so {beta[0]:+.4f} | n_duong {beta[1]:+.4f} | phan_nam_lon {beta[2]:+.4f}")
# chep dong chay bo sinh so: 4 vong Spearman (moi vong 2.000 lan integers(0,24,24)) roi moi toi AJ4
rng = np.random.default_rng(20261208)
for _ in range(4):
    for _ in range(2000):
        rng.integers(0, 24, 24)
bs = []
for _ in range(2000):
    i = rng.integers(0, 24, 24)
    bs.append(np.linalg.lstsq(Zd[i], yv[i], rcond=None)[0])
B = np.array(bs)
print(f"  bootstrap nhu ban goc: phan_nam_lon [{np.percentile(B[:, 2], 2.5):+.4f}; {np.percentile(B[:, 2], 97.5):+.4f}] | "
      f"n_duong [{np.percentile(B[:, 1], 2.5):+.4f}; {np.percentile(B[:, 1], 97.5):+.4f}]")
m = (L2.serovar != "Anatum").to_numpy()
Zd2, b2 = hq(L2[m], yv[m])
g2 = np.random.default_rng(3)
B2 = np.array([np.linalg.lstsq(Zd2[i], yv[m][i], rcond=None)[0] for i in g2.integers(0, m.sum(), (5000, m.sum()))])
print(f"  KHONG co hai o Anatum (22 o, chuan hoa lai): phan_nam_lon {b2[2]:+.4f} "
      f"[{np.percentile(B2[:, 2], 2.5):+.4f}; {np.percentile(B2[:, 2], 97.5):+.4f}] | n_duong {b2[1]:+.4f}")
# bootstrap theo cum (serovar, chieu)
nhom = (L2.serovar + "|" + L2.chieu).to_numpy(); ten = pd.unique(nhom)
vt = [np.where(nhom == t_)[0] for t_ in ten]
g3 = np.random.default_rng(4); B3 = []
for _ in range(5000):
    i = np.concatenate([vt[c] for c in g3.integers(0, len(ten), len(ten))])
    try:
        B3.append(np.linalg.lstsq(Zd[i], yv[i], rcond=None)[0])
    except np.linalg.LinAlgError:
        pass
B3 = np.array(B3)
print(f"  bootstrap theo 8 cum (serovar, chieu): phan_nam_lon [{np.percentile(B3[:, 2], 2.5):+.4f}; "
      f"{np.percentile(B3[:, 2], 97.5):+.4f}]")
print(f"  phan_nam_lon cua hai o Anatum: {L2[~m].phan_nam_lon.round(4).tolist()} ; lon nhat trong 22 o con lai: "
      f"{L2[m].phan_nam_lon.max():.4f}")

print("\nC5 phu. Spearman tinh thang tu aj_dau_hieu.csv CUA BAN GOC (khong qua ban tinh lai cua toi):")
from scipy.stats import spearmanr  # noqa: E402  (chi de doi chieu voi ham viet tay)
GJ = pd.read_csv(A.ERA / "aj_dau_hieu.csv")
for pen in ("L2", "L1"):
    g = GJ[GJ.phat == pen]
    sp = spearmanr(g.n_duong, g.bo_sot_mh)
    print(f"  [{pen}] viet tay {A.spearman_tay(g.n_duong, g.bo_sot_mh):+.4f} | scipy {float(sp.statistic):+.4f} (p = {float(sp.pvalue):.2g})")

print("\nC2 phu. Phan khoang cach AP cua L2 nam TREN tung moc recall (10 hat chot truoc):")
DAI = [(0, 50), (50, 70), (70, 80), (80, 90), (90, 100)]
s2 = T[T.phat == "L2"]
mm = s2.groupby("hat")[[f"apdai_{lo}_{hi}_{b}" for lo, hi in DAI for b in ("cat_co", "vuot")]].mean().mean()
kc = np.array([mm[f"apdai_{lo}_{hi}_cat_co"] - mm[f"apdai_{lo}_{hi}_vuot"] for lo, hi in DAI])
print("  tren 0,5: {:.1%} | tren 0,7: {:.1%} | tren 0,8: {:.1%} | tren 0,9: {:.1%}".format(
    kc[1:].sum() / kc.sum(), kc[2:].sum() / kc.sum(), kc[3:].sum() / kc.sum(), kc[4:].sum() / kc.sum()))

print("\nGhi chu ve chot truoc. 70 gia tri AP cua L1 ma AI1 dung da nam san trong ac_branches.csv (dot AC, truoc ban chot truoc AI):")
AC = pd.read_csv(A.ERA / "ac_branches.csv")
a = AC[(AC.nhan == "chot truoc") & (AC.phat == "L1, C=1")]
jj = a.merge(T[T.phat == "L1"], on=["thuoc", "hat"], suffixes=("_ac", "_toi"))
print(f"  {len(jj)} dong ghep | lech lon nhat ap_cat_co {np.abs(jj.ap_cat_co_ac - jj.ap_cat_co_toi.round(4)).max():.4f} | "
      f"ap_vuot {np.abs(jj.ap_vuot_ac - jj.ap_vuot_toi.round(4)).max():.4f} | tb khoang cach tu ac_branches.csv "
      f"{(a.ap_cat_co - a.ap_vuot).mean():+.4f}")
print("  (tac gia van doan sai AI1 va AI4, nen khong co dau hieu la da xem truoc; ghi chu nay chi noi rang cac du doan")
print("   ay, cung nhu AJ1, AJ2, AJ3, AJ6 dung lai duoc tu ag_external_era.csv, khong phai phep kiem tren du lieu moi.)")
