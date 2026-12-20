"""Dot AD, phan cham: gop ket qua G3 va G2 cua ba nhanh, tinh nguong than va luat tra gene.

  python code/gr1_era/part_ad2.py > results/gr1_era_20261208/part_ad2_console.txt

Doc cac tep ad_probs_*.csv va ad_metrics_*.csv ma geneset_era.py da ghi. Nhan la cua
data/gr1_gcn/graphs.npz, bang nay gop lop trung gian vao khang o AUG, CHL, FOX (biet tu dot Q),
nen luat tra gene cung phai cham tren dung bang ay moi so duoc.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
NHANH = {"ngau_nhien": "chia ngau nhien (ban cong bo), tap kiem 234",
         "train_moi_kiem_cu": "huan thoi ky moi, kiem thoi ky cu",
         "train_cu_kiem_moi": "huan thoi ky cu, kiem thoi ky moi"}


def oracle_fn(y, p):
    o = np.argsort(-p); yy = y[o]
    tp = np.cumsum(yy); fp = np.cumsum(1 - yy); fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    return int(fn[int(np.argmax(f1))])


z = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
ids = np.asarray(z["genomes"]); ydru = list(z["drugs"]); Ygcn = z["y"]
s, _, _ = C.load()
Xfam, _, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
Xf = Xfam.reindex(ids)
RULE = {d: K.rule_pred(Xf, cat_sua, d) for d in DRUGS}
YG = {d: Ygcn[:, ydru.index(d)].astype(int) for d in DRUGS}
pos = {g: i for i, g in enumerate(ids)}
print(f"{len(ids)} bo gen | nhan tu graphs.npz | ti le khang: "
      f"{ {d: round(float(YG[d].mean()), 4) for d in DRUGS} }")

rows = []
for key, lab in NHANH.items():
    f = OUT / f"ad_probs_{key}.csv"
    if not f.exists():
        print("thieu", f.name); continue
    P = pd.read_csv(f)
    for thang in sorted(P.thang.unique()):
        for d in DRUGS:
            sub = P[(P.thang == thang) & (P.thuoc == d)]
            if sub.empty:
                continue
            ix = np.array([pos[g] for g in sub.genome])
            y = YG[d][ix]; p = sub.p.to_numpy(); r = RULE[d][ix]
            t = y == 1
            rows.append(dict(nhanh=lab, thang=thang, thuoc=d, n=len(y), R=int(t.sum()),
                             goi_05=int((p >= .5).sum()),
                             FN_05=int((t & (p < .5)).sum()), FP_05=int(((~t) & (p >= .5)).sum()),
                             FN_than=oracle_fn(y, p),
                             FN_luat=int((t & ~r).sum()), FP_luat=int(((~t) & r).sum()),
                             goi_luat=int(r.sum())))
A = pd.DataFrame(rows)
A.to_csv(OUT / "ad_pooled_by_drug.csv", index=False)
COLS = ["goi_05", "FN_05", "FP_05", "FN_than", "FN_luat", "FP_luat", "goi_luat"]
g = A.groupby(["nhanh", "thang"]).agg(n=("n", "sum"), R=("R", "sum"),
                                      **{c: (c, "sum") for c in COLS})
g["bo_sot_05"] = (g.FN_05 / g.R).round(4)
g["bo_sot_than"] = (g.FN_than / g.R).round(4)
g["bo_sot_luat"] = (g.FN_luat / g.R).round(4)
g["ti_le_goi"] = (g.goi_05 / g.n).round(4)
g["ti_le_khang"] = (g.R / g.n).round(4)
print("\ngop nam thuoc:")
print(g[["n", "R", "ti_le_khang", "ti_le_goi", "bo_sot_05", "bo_sot_than", "bo_sot_luat",
         "FP_05", "FP_luat"]].to_string())
g.round(4).to_csv(OUT / "ad_pooled.csv")

M = pd.concat([pd.read_csv(OUT / f"ad_metrics_{k}.csv") for k in NHANH
               if (OUT / f"ad_metrics_{k}.csv").exists()], ignore_index=True)
# geneset_era.py ghi nhanh cua ban cong bo la 'ngau nhien (ban cong bo)'; doi ve nhan cua tep nay
M["nhanh"] = M.nhanh.map(lambda v: NHANH.get(v, NHANH["ngau_nhien"] if v.startswith("ngau nhien") else v))
ap = M[M.tap == "test"].groupby(["nhanh", "thang"])[["ap", "auc"]].mean().round(4)
print("\nAP va dien tich ROC trung binh theo thuoc, tren tap kiem:")
print(ap.to_string())

R0 = "chia ngau nhien (ban cong bo), tap kiem 234"

G3 = "G3_wide_attn"
ap0 = float(ap.at[(R0, G3), "ap"])
print("\n" + "=" * 30, "cham du doan")
for lab in (NHANH["train_moi_kiem_cu"], NHANH["train_cu_kiem_moi"]):
    print(f"  {lab}: AP {ap.at[(lab, G3), 'ap']:.4f}, tut {ap0 - float(ap.at[(lab, G3), 'ap']):+.4f}")
tut = max(ap0 - float(ap.at[(lab, G3), "ap"]) for lab in
          (NHANH["train_moi_kiem_cu"], NHANH["train_cu_kiem_moi"]))
print(f"AD1 du doan: AP tut tu 0,042 -> tut nhieu nhat {tut:.4f} -> {'dat' if tut >= 0.042 else 'TRUOT'}")

cu = NHANH["train_moi_kiem_cu"]
goi, that = float(g.at[(cu, G3), "ti_le_goi"]), float(g.at[(cu, G3), "ti_le_khang"])
print(f"AD2 du doan: goi khang hut o thoi ky cu -> goi {goi:.4f} so voi khang that {that:.4f} -> "
      f"{'dat' if goi < that else 'TRUOT'}")
moi = NHANH["train_cu_kiem_moi"]
print(f"   (chieu kia, de doc: goi {g.at[(moi, G3), 'ti_le_goi']:.4f} so voi khang that "
      f"{g.at[(moi, G3), 'ti_le_khang']:.4f}; thoi ky HUAN LUYEN cua no la thoi ky cu, "
      f"ti le {that:.4f})")

kc05 = float(g.at[(cu, G3), "bo_sot_05"] - g.at[(R0, G3), "bo_sot_05"])
kct = float(g.at[(cu, G3), "bo_sot_than"] - g.at[(R0, G3), "bo_sot_than"])
print(f"AD3 du doan: nguong than xoa tu mot nua khoang cach -> 0,5 {kc05:+.4f} | than {kct:+.4f} | "
      f"xoa {1 - kct / kc05:.1%} -> {'dat' if kct <= 0.5 * kc05 else 'TRUOT'}")

ok4 = all(g.at[(lab, G3), "FN_luat"] < g.at[(lab, G3), "FN_05"]
          for lab in (cu, moi))
print(f"AD4 du doan: luat bo sot it hon G3 o ngưỡng 0,5 o ca hai chieu -> "
      f"cu {int(g.at[(cu, G3), 'FN_luat'])} so voi {int(g.at[(cu, G3), 'FN_05'])}, "
      f"moi {int(g.at[(moi, G3), 'FN_luat'])} so voi {int(g.at[(moi, G3), 'FN_05'])} -> "
      f"{'dat' if ok4 else 'TRUOT'}")

d5 = [float(ap.at[(lab, G3), "ap"] - ap.at[(lab, "G2_wide"), "ap"]) for lab in (cu, moi)]
print(f"AD5 du doan: G3 hon G2 duoi 0,02 AP o tap kiem vuot thoi ky -> {d5[0]:+.4f} va {d5[1]:+.4f} -> "
      f"{'dat' if max(d5) <= 0.02 else 'TRUOT'}")
print("\nde so: GCN da cong bo cham tren cung 234 bo gen co dien tich ROC trung binh 0,758 va "
      "F1 bang 0 o ba thuoc; G3 o day co F1 tu 0,81 tro len.")
