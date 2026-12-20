# -*- coding: utf-8 -*-
"""audit docs_a, buoc 30: slide 'gcn' cua deck 60 (slide 6).

Xac suat cao nhat va dien tich ROC cua GCN KHONG co trong console nao cua dot Q, chi co trong SUMMARY
va verify.py. O day doc thang cac tep du doan da luu (KHONG huan luyen lai mang nao):
  results/gr1_gcn/classification_<thuoc>_test_predictions.csv                 (ban da cong bo, chia ngau nhien)
  results/gr1_era_20261208/gcn_train_moi_kiem_cu|gcn_train_cu_kiem_moi/...    (dot Q, khac thoi ky)
ROC tinh bang cong thuc Mann Whitney tu viet (dem cap, hoa tinh mot nua), khong goi sklearn.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
ERA = ROOT / "results/gr1_era_20261208"
pd.set_option("display.width", 220)
DRUGS = ["AXO", "FOX", "CHL", "AMP", "AUG"]
SLIDE = {"AXO": ("0.067", 0, "0.669"), "FOX": ("0.152", 0, "0.649"), "CHL": ("0.434", 0, "0.848"),
         "AMP": ("0.523", 12, "0.789"), "AUG": ("0.501", 4, "0.835")}


def auc_mw(y, p):
    y = np.asarray(y) > 0.5; p = np.asarray(p, float)
    pos, neg = p[y], p[~y]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    gt = (pos[:, None] > neg[None, :]).sum(); eq = (pos[:, None] == neg[None, :]).sum()
    return (gt + 0.5 * eq) / (len(pos) * len(neg))


def read(f):
    d = pd.read_csv(f, dtype={"genome_id": str})
    assert {"y", "probability"} <= set(d.columns), d.columns
    assert d.genome_id.is_unique
    return d


print("=" * 30, "GCN da cong bo (results/gr1_gcn), chia ngau nhien")
rows = []
for d in DRUGS:
    f = ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv"
    g = read(f)
    mx = float(g.probability.max()); nc = int((g.probability >= 0.5).sum()); a = auc_mw(g.y, g.probability)
    s = SLIDE[d]
    rows.append(dict(thuoc=d, n=len(g), R=int((g.y > 0.5).sum()), xs_cao_nhat=round(mx, 4), slide_xs=s[0], khop_xs=abs(round(mx, 3) - float(s[0])) < 1e-9,
                     goi_khang=nc, slide_goi=s[1], khop_goi=nc == s[1], roc=round(a, 4), slide_roc=s[2], khop_roc=abs(round(a, 3) - float(s[2])) < 1e-9,
                     nan_y=int(g.y.isna().sum())))
P = pd.DataFrame(rows); print(P.to_string(index=False))
pub_mean = float(P.roc.mean())
print(f"ROC trung binh 5 thuoc, da cong bo: {pub_mean:.4f} (slide: 0.76)")
print("so bo gen tap kiem moi thuoc:", P.n.tolist(), "| slide: 234")
ids = [set(read(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv").genome_id) for d in DRUGS]
print("nam thuoc dung chung mot tap kiem:", all(i == ids[0] for i in ids))

print("=" * 30, "GCN huan luyen lai khac thoi ky (dot Q), doc tep du doan da luu")
out = {}
for dirn, lab in (("gcn_train_moi_kiem_cu", "huan moi kiem cu"), ("gcn_train_cu_kiem_moi", "huan cu kiem moi")):
    rr = []
    for d in DRUGS:
        g = read(ERA / dirn / f"classification_{d}_test_predictions.csv")
        rr.append(dict(huong=lab, thuoc=d, n=len(g), R=int((g.y > 0.5).sum()), xs_cao_nhat=round(float(g.probability.max()), 4),
                       goi_khang=int((g.probability >= 0.5).sum()), roc=round(auc_mw(g.y, g.probability), 4)))
    Q = pd.DataFrame(rr); print(Q.to_string(index=False))
    out[lab] = (float(Q.roc.mean()), int(Q.goi_khang.sum()), float(Q.roc.min()), float(Q.roc.max()))
    print(f"  {lab}: ROC trung binh {Q.roc.mean():.4f} | tong so lan goi khang {int(Q.goi_khang.sum())} | ROC tu {Q.roc.min():.3f} toi {Q.roc.max():.3f}")

a, b = out["huan moi kiem cu"][0], out["huan cu kiem moi"][0]
print("\nSO VOI SLIDE 6 CUA DECK 60:")
print(f"  'ROC trung binh 0.73 va 0.71 so voi 0.76 da cong bo' -> {a:.3f} va {b:.3f} so voi {pub_mean:.3f}")
print(f"  'chia theo thoi ky lay cua no 0.03 toi 0.05' -> {pub_mean - a:.3f} va {pub_mean - b:.3f}")
print(f"  'goi khang 0 lan o chieu nay va 20 lan o chieu kia' -> {out['huan moi kiem cu'][1]} va {out['huan cu kiem moi'][1]}")
print(f"  'ROC 0.65 toi 0.85' (da cong bo) -> {P.roc.min():.3f} toi {P.roc.max():.3f}")
print("  CHU Y 1: ban da cong bo cham tren 234 bo gen, ban khac thoi ky cham tren ca mot thoi ky (454 hoac 713);")
print("           console Q ghi ro khong duoc tru hai con so cho nhau, ma slide van tru (0.76 tru 0.73 va 0.71).")
print("  CHU Y 2: 'co bang hoi quy logistic': LR mat 0.0177 (kiem cu) va 0.0116 (kiem moi) AUC theo part_y_console;")
print(f"           GCN mat {pub_mean - a:.3f} va {pub_mean - b:.3f}, tuc gap {(pub_mean - a) / 0.0177:.1f} va {(pub_mean - b) / 0.0116:.1f} lan.")
# theo thuoc: co thuoc nao ROC TANG khi doi sang chia thoi ky khong
print("\nROC theo thuoc: da cong bo | huan moi kiem cu | huan cu kiem moi")
for d in DRUGS:
    r0 = float(P[P.thuoc == d].roc.iloc[0])
    r1 = auc_mw(*[read(ERA / "gcn_train_moi_kiem_cu" / f"classification_{d}_test_predictions.csv")[c] for c in ("y", "probability")])
    r2 = auc_mw(*[read(ERA / "gcn_train_cu_kiem_moi" / f"classification_{d}_test_predictions.csv")[c] for c in ("y", "probability")])
    print(f"  {d}: {r0:.3f} | {r1:.3f} ({r1 - r0:+.3f}) | {r2:.3f} ({r2 - r0:+.3f})")
