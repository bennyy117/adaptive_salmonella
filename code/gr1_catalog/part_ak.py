"""Dot AK: ket qua AH co lap lai o cohort thu hai khong.

  python code/gr1_catalog/part_ak.py > results/gr1_catalog_20261208/part_ak_console.txt

Chi chay tren cac o co nguon nhan la MIC do that; nhom kieu_hinh co 75,9 phan tram la du doan cua
mot mo hinh XGBoost (dinh chinh 29/11). Moi dinh nghia chep tu PREREGISTRATION_AK.md.

DINH CHINH dem thu nam (08/12/2026): cau tren SAI. Nhom kieu_hinh la kieu hinh phong thi nghiem ghi
(part_d.py dong 152), khong co nhan may nao; 75,9 phan tram la cua bang nhan cu. Ma duoi day khong
doi: no van chay dung tren nua MIC nhu da chot. Dot AM (part_am.py) chay ca hai nua.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402

K.utf8()
DRUGS = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]      # AUG khong co o MIC nao
X, Y, sv = K.load_external()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                  dtype=str, index_col=0).reindex(X.index)
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
year = pd.to_numeric(meta.year, errors="coerce").reindex(X.index)
nho = X.sum(axis=1).to_numpy() == 0                      # bo gen trong ho gene
print(f"{len(X)} bo gen ngoai | {X.shape[1]} cot ho gene | {int(nho.sum())} bo gen mang 0 ho "
      f"({nho.mean():.1%} ca cohort)")

MIC = {d: ((src[d] == "MIC") & Y[d].notna()).to_numpy() for d in DRUGS}
RULE = {d: K.rule_pred(X, cat_sua, d) for d in DRUGS}
YB = {d: (Y[d].fillna(0).to_numpy() > 0) for d in DRUGS}
rows = []
for d in DRUGS:
    m, y, r = MIC[d], YB[d], RULE[d]
    rows.append(dict(thuoc=d, o=int(m.sum()), R=int((m & y).sum()),
                     R_trong=int((m & y & nho).sum()),
                     FN=int((m & y & ~r).sum()), FN_trong=int((m & y & ~r & nho).sum()),
                     FP=int((m & ~y & r).sum())))
A = pd.DataFrame(rows)
A.to_csv(OUT / "ak_by_drug.csv", index=False)
print("\ntheo thuoc, chi o co nhan MIC do that:")
print(A.to_string(index=False))

# ---------------------------------------------------------------- AK1 AK6
print("\n" + "=" * 30, "AK1 AK6 bao nhieu bo gen co khang ma trong ho gene")
co_khang = np.zeros(len(X), bool)
co_nhan = np.zeros(len(X), bool)
for d in DRUGS:
    co_khang |= MIC[d] & YB[d]
    co_nhan |= MIC[d]
a = int((co_khang & nho).sum()); b = int(co_khang.sum())
print(f"bo gen co nhan MIC: {int(co_nhan.sum())}; trong so ay co khang it nhat mot thuoc: {b}")
print(f"trong {b} bo gen co khang, mang 0 ho gene: {a} ({a / b:.1%})")
c = int((co_nhan & ~co_khang & nho).sum()); e = int((co_nhan & ~co_khang).sum())
print(f"trong {e} bo gen khong khang gi, mang 0 ho gene: {c} ({c / e:.1%})")
ft = fisher_exact([[a, b - a], [c, e - c]], alternative="less")[1]
print(f"Fisher mot phia (khang it trong hon khong khang): p = {ft:.3g}")
print(f"AK1 du doan: duoi 15 phan tram -> {a / b:.1%} -> {'dat' if a / b < 0.15 else 'TRUOT'}")
print(f"AK6 du doan: cao hon muc noi bo 6,5 phan tram -> {a / b:.1%} -> "
      f"{'dat' if a / b > 0.065 else 'TRUOT'}")

# ---------------------------------------------------------------- AK2 AK3
print("\n" + "=" * 30, "AK2 AK3 o ma luat bo sot thuoc ve dau")
FN = int(A.FN.sum()); FNt = int(A.FN_trong.sum()); R = int(A.R.sum()); Rt = int(A.R_trong.sum())
lo0, hi0 = K.wilson(FN, R); lo1, hi1 = K.wilson(FN - FNt, R - Rt)
print(f"luat bo sot {FN} tren {R} o kháng = {FN / R:.4f} [{lo0:.4f}; {hi0:.4f}]")
print(f"trong so ay {FNt} o ({FNt / FN:.1%}) thuoc bo gen trong ho gene")
print(f"dat sang mot ben: {FN - FNt} tren {R - Rt} o = {(FN - FNt) / (R - Rt):.4f} "
      f"[{lo1:.4f}; {hi1:.4f}]")
print(f"AK2 du doan: tu mot nua so o bo sot thuoc bo gen trong ho gene -> {FNt / FN:.1%} -> "
      f"{'dat' if FNt / FN >= 0.5 else 'TRUOT'}")
giam = 1 - ((FN - FNt) / (R - Rt)) / (FN / R)
print(f"AK3 du doan: ti le bo sot giam it nhat mot nua -> giam {giam:.1%} -> "
      f"{'dat' if giam >= 0.5 else 'TRUOT'}")

# ---------------------------------------------------------------- AK4
print("\n" + "=" * 30, "AK4 serovar cua cac o ay khang nhieu hay it")
rows = []
for d in DRUGS:
    m, y, r = MIC[d], YB[d], RULE[d]
    for i in np.where(m & y)[0]:
        g = X.index[i]; s_ = sv.loc[g]
        anh = (sv == s_).to_numpy() & (X.index != g) & m
        if anh.sum() < 10:
            continue
        rows.append(dict(thuoc=d, genome=g, serovar=s_, n_anh=int(anh.sum()),
                         ti_le=float(YB[d][anh].mean()),
                         loai="khong_gene" if (nho[i] and not r[i]) else
                              ("co_gene" if r[i] else "khac")))
L = pd.DataFrame(rows)
L.to_csv(OUT / "ak_serovar_rate.csv", index=False)
print(L.groupby("loai").ti_le.agg(n="size", trung_vi="median",
                                  q25=lambda v: v.quantile(.25),
                                  q75=lambda v: v.quantile(.75)).round(4).to_string())
kg = L[L.loai == "khong_gene"].ti_le.to_numpy(); cg = L[L.loai == "co_gene"].ti_le.to_numpy()
p4 = float(mannwhitneyu(kg, cg, alternative="less").pvalue) if len(kg) and len(cg) else np.nan
print(f"\nMann Whitney mot phia: p = {p4:.3g} (n {len(kg)} so voi {len(cg)})")
print(f"AK4 du doan: p duoi 0,01 -> {p4:.3g} -> {'dat' if p4 < 0.01 else 'TRUOT'}")
print("\ntheo thuoc, trung vi ti le khang cua serovar:")
print(L.pivot_table(index="thuoc", columns="loai", values="ti_le", aggfunc="median").round(4).to_string())

# ---------------------------------------------------------------- AK5
print("\n" + "=" * 30, "AK5 nam thu mau cua cac bo gen ay")
gset = sorted(set(L[L.loai == "khong_gene"].genome))
yy = year.reindex(gset).dropna()
print(f"{len(gset)} bo gen co o khong gene; {len(yy)} bo gen co nam")
if len(yy):
    vc = yy.value_counts().sort_index()
    print("phan bo nam:", {int(k): int(v) for k, v in vc.items()})
    lon = float(vc.max() / vc.sum())
    print(f"nam dong nhat chiem {lon:.1%}")
    print(f"AK5 du doan: khong nam nao qua mot nua -> {lon:.1%} -> "
          f"{'dat' if lon <= 0.5 else 'TRUOT'}")
print("\nserovar cua cac bo gen ay:", sv.reindex(gset).value_counts().to_dict())
pd.DataFrame(dict(genome=gset, serovar=sv.reindex(gset).values,
                  year=year.reindex(gset).values,
                  n_ho=X.sum(axis=1).reindex(gset).values)).to_csv(
    OUT / "ak_genomes.csv", index=False)
