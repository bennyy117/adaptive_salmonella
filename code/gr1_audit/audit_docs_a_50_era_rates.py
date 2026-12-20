# -*- coding: utf-8 -*-
"""audit docs_a, buoc 50: slide 'undercall' (slide 5) va 'failed' (slide 2) cua deck 60.

Slide noi: mo hinh vuot thoi ky goi khang o 'khoang 0,103 theo ca hai chieu, vi do la ti le no duoc huan
luyen', va 'gia thuyet muc nen quay ve' vi ba thuoc chenh ti le chiem 70 phan tram o khang.
Kiem doc lap: huan luyen lai L2 (C=1, lbfgs, max_iter=3000) tren 4.073 cot accessory, ca hai chieu, bay thuoc,
doc thang cac tep tho (khong qua common.py / cat.py). 14 lan khop, n_jobs=1.
Voi moi (thuoc, chieu): ti le khang cua tap HUAN LUYEN, ti le khang that cua tap KIEM, ti le mo hinh GOI khang.
Neu mo hinh 'mang theo muc nen huan luyen' thi ti le goi phai bam ti le huan luyen, khong bam ti le kiem.
Phan nhanh ngau nhien (10 hat) doc tu ac_branches.csv cua chinh du an de chia so o bo sot THEM theo thuoc.
"""
import sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
ERA = ROOT / "results/gr1_era_20261208"; OUT = ROOT / "results/gr1_audit_20261208"
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
s["gid"] = s["NCBI Accession Number"].map(m)
assert s.gid.notna().all() and s.gid.is_unique
s = s.set_index("gid")
z = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
genomes = [str(g) for g in z["genomes"]]
assert set(genomes) == set(s.index) and len(genomes) == len(set(genomes))
s = s.loc[genomes]                                   # dung thu tu hang cua ma tran
Xall = z["X"]
freq = Xall.mean(axis=0)
band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
M = Xall[:, band].astype(np.float64)
year = s["Data Year"].str.rstrip("*").astype(int).to_numpy()
old = year <= 2016
print(f"{len(s)} bo gen | ma tran {Xall.shape} | dai 1 toi 99 phan tram: {len(band)} cot | cu {int(old.sum())} | moi {int((~old).sum())}")

rows = []
t0 = time.time()
for d in PRIMARY:
    c = s[f"{d} Concl"].to_numpy()
    ok = np.isin(c, ["R", "S"]); y = (c == "R").astype(int)          # I bi bo
    for e, te_m in (("cu", old), ("moi", ~old)):
        te = np.where(ok & te_m)[0]; tr = np.where(ok & ~te_m)[0]
        p = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        t = y[te] == 1; call = p >= 0.5
        rows.append(dict(thuoc=d, kiem=e, n_train=len(tr), n_kiem=len(te), R=int(t.sum()),
                         ti_le_train=y[tr].mean(), ti_le_kiem=t.mean(), ti_le_goi=call.mean(),
                         FN=int((t & ~call).sum()), FP=int((~t & call).sum()), TP=int((t & call).sum())))
print(f"14 lan khop xong sau {time.time() - t0:.0f} giay")
T = pd.DataFrame(rows)
T["goi_tru_kiem"] = T.ti_le_goi - T.ti_le_kiem; T["goi_tru_train"] = T.ti_le_goi - T.ti_le_train
T["gan_hon"] = np.where((T.ti_le_goi - T.ti_le_kiem).abs() < (T.ti_le_goi - T.ti_le_train).abs(), "ti le KIEM", "ti le TRAIN")
print(T.round(4).to_string(index=False))
T.round(5).to_csv(OUT / "docs_a_50_era_rates.csv", index=False)

print("\n--- so voi y_threshold.csv cua du an (FN, FP, ti le goi):")
yt = pd.read_csv(ERA / "y_threshold.csv")
cmp_ = T.merge(yt, left_on=["thuoc", "kiem"], right_on=["thuoc", "thoi_ky"])
print("  FN trung:", bool((cmp_.FN == cmp_.FN_khac).all()), "| FP trung:", bool((cmp_.FP == cmp_.FP_khac).all()),
      "| ti le goi lech lon nhat:", float((cmp_.ti_le_goi - cmp_.duong_khac).abs().max().round(5)))

print("\n--- gop va trung binh theo thuoc (so cua slide 5: goi 0,1024 / that 0,1312 / 19 o; goi 0,1029 / that 0,1023 / 87 o):")
for e in ("cu", "moi"):
    g = T[T.kiem == e]
    n_call = int((g.TP + g.FP).sum()); n_te = int(g.n_kiem.sum()); n_tr = int(g.n_train.sum())
    print(f"  kiem {e}: trung binh theo thuoc: goi {g.ti_le_goi.mean():.4f} | that (kiem) {g.ti_le_kiem.mean():.4f} | HUAN LUYEN {g.ti_le_train.mean():.4f}"
          f" || gop o: goi {n_call}/{n_te} = {n_call / n_te:.4f} | that {int(g.R.sum())}/{n_te} = {g.R.sum() / n_te:.4f}"
          f" | FN {int(g.FN.sum())} FP {int(g.FP.sum())} | so thuoc goi gan ti le KIEM hon: {int((g.gan_hon == 'ti le KIEM').sum())}/7"
          f" | so thuoc goi THIEU so voi ti le kiem: {int((g.goi_tru_kiem < 0).sum())}/7")
g = T[T.kiem == "moi"]
print(f"  chieu kiem moi: neu mang theo ti le huan luyen (trung binh {g.ti_le_train.mean():.4f}) thi phai goi thua khoang "
      f"{(g.ti_le_train * g.n_kiem).sum() - g.R.sum():.0f} o; thuc te goi thua {int((g.TP + g.FP).sum() - g.R.sum())} o tren {int(g.n_kiem.sum())}")

print("\n--- chieu kiem cu: goi thieu co di theo chenh muc nen khong")
g = T[T.kiem == "cu"].copy()
g["chenh_nen"] = g.ti_le_kiem - g.ti_le_train                  # duong = thoi ky kiem khang nhieu hon thoi ky huan luyen
g["goi_tren_that"] = g.ti_le_goi / g.ti_le_kiem
g["bo_sot"] = g.FN / g.R
print(g[["thuoc", "R", "ti_le_train", "ti_le_kiem", "chenh_nen", "ti_le_goi", "goi_tren_that", "FN", "bo_sot"]].round(4).to_string(index=False))
shift = g.thuoc.isin(["AMP", "FIS", "TET"])
print(f"  ba thuoc CO chenh nen (AMP, FIS, TET): bo sot gop {g[shift].FN.sum()}/{g[shift].R.sum()} = {g[shift].FN.sum() / g[shift].R.sum():.4f} | goi/that trung binh {g[shift].goi_tren_that.mean():.3f}")
print(f"  bon thuoc KHONG chenh nen (AUG, AXO, CHL, FOX): bo sot gop {g[~shift].FN.sum()}/{g[~shift].R.sum()} = {g[~shift].FN.sum() / g[~shift].R.sum():.4f} | goi/that trung binh {g[~shift].goi_tren_that.mean():.3f}")
from scipy.stats import spearmanr
rho, pv = spearmanr(g.chenh_nen, g.bo_sot)
print(f"  Spearman (chenh nen, ti le bo sot) tren 7 thuoc: {rho:+.3f} (p {pv:.3f}) | neu muc nen la co che thi phai DUONG")

print("\n--- so o bo sot THEM (vuot thoi ky tru ngau nhien du co), theo thuoc, 10 hat cua ac_branches.csv (L2, nhan 'chot truoc')")
ac = pd.read_csv(ERA / "ac_branches.csv")
a = ac[(ac.phat == "L2, C=1") & (ac.nhan == "chot truoc")]
print("  so hat:", a.hat.nunique(), "| so dong:", len(a))
pa = a.groupby("thuoc").agg(R=("R", "first"), FN05_vuot=("FN05_vuot", "mean"), FN05_du_co=("FN05_du_co", "mean"), FN05_cat_co=("FN05_cat_co", "mean"),
                            FN_than_vuot=("FN_than_vuot", "mean"), FN_than_cat_co=("FN_than_cat_co", "mean")).reindex(PRIMARY)
pa["them_so_du_co"] = pa.FN05_vuot - pa.FN05_du_co; pa["them_so_cat_co"] = pa.FN05_vuot - pa.FN05_cat_co
pa["them_tren_R"] = pa.them_so_cat_co / pa.R
print(pa.round(3).to_string())
sh = pa.index.isin(["AMP", "FIS", "TET"])
for col, lab in (("them_so_du_co", "so voi nhanh du co (cach cua deck 60)"), ("them_so_cat_co", "so voi nhanh cat co (cach ma dot AC goi la dung)")):
    tot = pa[col].sum(); a3 = pa.loc[sh, col].sum()
    print(f"  {lab}: tong {tot:.1f} o them | ba thuoc chenh nen ganh {a3:.1f} = {100 * a3 / tot:.1f} phan tram (chung chiem {100 * pa.loc[sh, 'R'].sum() / pa.R.sum():.1f} phan tram o khang)"
          f" | bo sot them tren moi o khang: chenh nen {a3 / pa.loc[sh, 'R'].sum():.4f}, khong chenh {pa.loc[~sh, col].sum() / pa.loc[~sh, 'R'].sum():.4f}")
print("\n--- AP va AUC cua slide 3 deck 60 la trung binh KHONG trong so cua 7 thuoc hay la gop:")
c = yt[yt.thoi_ky == "cu"]
print(f"  trung binh khong trong so 7 thuoc: AP {c.ap_ngau_nhien.mean():.4f} -> {c.ap_khac.mean():.4f} | AUC {c.auc_ngau_nhien.mean():.4f} -> {c.auc_khac.mean():.4f}  (slide: 0,9328 -> 0,8910; 0,9743 -> 0,9566, duoi tieu de 'Gop 7 thuoc')")
print(f"  bo sot cung bang: gop theo o {c.FN_ngau_nhien.sum() / c.R.sum():.4f} -> {c.FN_khac.sum() / c.R.sum():.4f} (+{(c.FN_khac.sum() - c.FN_ngau_nhien.sum()) / c.R.sum():.4f})"
      f" | trung binh khong trong so {(c.FN_ngau_nhien / c.R).mean():.4f} -> {(c.FN_khac / c.R).mean():.4f} (+{((c.FN_khac - c.FN_ngau_nhien) / c.R).mean():.4f})")
