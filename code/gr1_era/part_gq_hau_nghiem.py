"""Mo ta hau nghiem dem 56 (KHONG phai phep thu): chin ung vien co bao nhieu gene, va tieu chi "hop hang xom o moi o phan biet"
co bi bo gen trong gene lam cho de dat khong.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gq_hau_nghiem.py > results/ung_vien_moi_20270113/part_gq_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ung_vien_moi_20270113"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
UNG = ["590.12216", "590.12690", "590.13762", "590.15405", "590.15759", "590.16236", "590.16351", "590.16407", "590.17313"]
G = pd.concat([pd.read_csv(f, dtype=str) for d in ("results/du_an_moi_20270112/gp_gene_tung", "results/csdl_sai_goi_20270108/gl_gene_tung")
               for f in sorted((ROOT / d).glob("*.csv"))]).drop_duplicates(["bo_gen", "ho"])
Gg = G[~G.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
D = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print("chin ung vien: gene cua bo gen, va huong cua cac o phan biet\n")
rows = []
for g in UNG:
    ho = sorted(set(Gg[Gg.bo_gen == g].ho))
    d = D[(D.bo_gen == g) & (D.hop_lg == 1)]
    o = len(d)
    # o phan biet ma kieu hinh hang xom la NHAY (0): bo gen chi can khong co gene la hop
    nhay = int((d.kieu_hinh_lg == 0).sum())
    rows.append(dict(bo_gen=g, so_ho_gene=len(ho), gene=", ".join(ho) or "(khong co)", o_hop=o, o_hop_hang_xom_nhay=nhay,
                     o_hop_hang_xom_khang=o - nhay))
R = pd.DataFrame(rows)
print(R.to_string(index=False))
print("\nDoc hieu: mot o ma hang xom NHAY thi bo gen khong mang gene nao cung 'hop' hang xom, nen o ay khong rieng cho mot bo gen cu the.")
print(f"Tong: {int(R.o_hop.sum())} o hop, trong do {int(R.o_hop_hang_xom_nhay.sum())} o co hang xom nhay "
      f"({R.o_hop_hang_xom_nhay.sum() / max(R.o_hop.sum(), 1):.3f}) va {int(R.o_hop_hang_xom_khang.sum())} o co hang xom khang.")
manh = R[R.o_hop_hang_xom_khang > 0]
print(f"\nUng vien co it nhat mot o ma hang xom KHANG (nen phai co gene dung): {len(manh)} tren 9")
if len(manh):
    print(manh[["bo_gen", "so_ho_gene", "o_hop", "o_hop_hang_xom_khang"]].to_string(index=False))
print("\nDoc tho hai ung vien manh nhat:")
for f in sorted(OUT.glob("gq_doc_tho_*.csv")):
    d = pd.read_csv(f)
    g = str(d.bo_gen.iloc[0])
    ho = sorted(set(Gg[Gg.bo_gen == g].ho))
    print(f"  {g} luot {d.luot.iloc[0]}: ban lap rap goi {len(ho)} ho gene {ho}; neo mdsAB {int(d[d.ho.isin(['mdsA', 'mdsB'])].doc_ung_ho.sum())} doc")
    co = d[(d.doc_ung_ho >= 15) & (~d.ho.isin(["mdsA", "mdsB"]))]
    print(f"     doc tho thay {len(co)} ho khang thuoc tu 15 doc tro len: {sorted(co.ho)[:12]}")
