"""Doi chieu dem thu ba muoi bon: in moi con so kham pha va tong ket ma deck 94 trich, de bo soat so truy nguoc duoc."""
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
D = ROOT / "results/doc_tho_20261222"
C = pd.read_csv(D / "fk_hieu_voi_sinh_doi.csv", dtype={"bo_gen": str})
C["khong_allele"] = C.khong_allele.astype(str) == "True"
print("FK, phan kham pha ngoai:")
for kh in (True, False):
    q = C[C.khong_allele == kh].hieu_do_dai
    print(f"  khong allele {kh}: n {len(q)}, trung vi {q.median():.0f} bp, ngan hon {int((q < 0).sum())}, "
          f"p mot phia {wilcoxon(q, alternative='less').pvalue:.4f}")
print(f"  Mann Whitney hai phia p {mannwhitneyu(C[C.khong_allele].hieu_do_dai, C[~C.khong_allele].hieu_do_dai).pvalue:.4f}")
E = pd.read_csv(ROOT / "results/gr1_era_20261213/ea_sinh_doi_lap_rap.csv", dtype={"bo_gen": str}).dropna(subset=["asm_stats_length_bp_hieu"])
E["khong_allele"] = E.tap_allele.isna() | (E.tap_allele.astype(str).str.strip() == "")
q = E[E.khong_allele].asm_stats_length_bp_hieu
print(f"FK, phan kham pha noi bo (du lieu dem 26): khong allele n {len(q)}, trung vi {q.median():.0f} bp, ngan hon {int((q < 0).sum())}, "
      f"p mot phia {wilcoxon(q, alternative='less').pvalue:.4f}")
lop = {"AMP": "BL", "AUG": "BL", "AXO": "BL", "FOX": "BL", "CHL": "PH", "FIS": "SU", "TET": "TE"}
for ten, f in (("noi bo", "fg_moi_o.csv"), ("ngoai", "fl_moi_o.csv")):
    O = pd.read_csv(D / f)
    bs = O[(O.nhom == "bo_sot") & (O.trang_thai == "vang")]
    g = bs.assign(lop=bs.thuoc.map(lop)).groupby("bo_gen").agg(so_thuoc=("thuoc", "nunique"), so_lop=("lop", "nunique"))
    top = g.sort_values(["so_thuoc", "so_lop"], ascending=False).iloc[0]
    print(f"nhieu lop, {ten}: {len(g)} bo gen, tu 2 lop {int((g.so_lop >= 2).sum())}, tu 3 lop {int((g.so_lop >= 3).sum())}, "
          f"lon nhat {int(top.so_thuoc)} thuoc {int(top.so_lop)} lop")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 34.0]; gg = q[q.outcome.isin(["dat", "truot"])]
print(f"dem 34: {len(q)} du doan, {len(gg)} phep thu that, {int((gg.outcome == 'truot').sum())} truot, "
      f"tin tb {gg.confidence.mean():.1f}, truot ky vong {(1 - gg.confidence / 100).sum():.1f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 34: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot")
print(f"do phu ho trong luat o doi chung duong noi bo: thap nhat 0.83, cao nhat 2.61 (xem part_fg_fh_fj_console.txt)")
