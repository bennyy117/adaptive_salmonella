"""Mo ta hau nghiem thu hai cho dem 51 (KHONG phai phep thu), tra loi phep soat doc lap:
ti so ti le thay cho ti so chenh, phan dong gop tinh lai dung quan the, phep thu muc ban ghi cho bao nham,
phep thu cho co ban lap rap, va bo tung du an khoi GL2.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gl_hau_nghiem2.py > results/csdl_sai_goi_20270108/part_gl_hau_nghiem2_console.txt
"""
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/csdl_sai_goi_20270108"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
R = pd.read_csv(OUT / "gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
D = R[R.du == True].copy()  # noqa: E712
for c in ("co_o_sai", "du_an_su_co"):
    D[c] = D[c].astype(bool)
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((OUT / "gl_gene_tung").glob("*.csv"))])
km = Gn[Gn.ho == "_DA_TIM"].set_index("bo_gen").ti_le.astype(float)
D["so_kmer"] = D.genome_id.map(km)
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
t, c = D[D.nhom == "trai"], D[D.nhom == "doi_chung"]
pt, pc = t.co_o_sai.mean(), c.co_o_sai.mean()
print(f"1. TI SO TI LE (khong phai ti so chenh): {pt:.4f} chia {pc:.4f} = {pt / pc:.3f}; ti so chenh de so sanh = "
      f"{(pt / (1 - pt)) / (pc / (1 - pc)):.3f}")
print("\n2. PHAN DONG GOP, tinh lai voi ti le trai cua dung quan the cua phep so nay")
for ten, pr in (("quan the ngoai cohort, phan giai duoc (407/13.080)", 407 / 13080),
                ("ca co so du lieu, phan giai duoc (426/14.933)", 426 / 14933),
                ("co trong so theo kha nang co bang thuoc (180/407 so voi 756/2.400)", (407 * 180 / 407) / (407 * 180 / 407 + 12673 * 756 / 2400))):
    pa = pr * (pt - pc) / (pr * pt + (1 - pr) * pc)
    print(f"   ti le trai {pr:.4f} ({ten}) -> phan dong gop {pa:.4f}")
print("   ba con so tren deu la uoc luong tho, khong phai phep thu, va khong co khoang tin cay.")
print("\n3. BAO NHAM O MUC BAN GHI (o sai trong cung mot ban ghi khong doc lap nhau)")
for ten, d in (("trai", t), ("doi chung", c)):
    print(f"   {ten}: ban ghi co it nhat mot o bao nham {int((d.bao_nham > 0).sum())}/{len(d)} | "
          f"it nhat mot o bo sot {int((d.bo_sot > 0).sum())}/{len(d)}")
a = int((t.bao_nham > 0).sum()); b = len(t) - a; cc = int((c.bao_nham > 0).sum()); dd = len(c) - cc
o, p = fisher_exact([[a, b], [cc, dd]], alternative="greater")
print(f"   Fisher muc ban ghi cho bao nham: {a}/{len(t)} so voi {cc}/{len(c)} | ti so chenh {o:.2f} | p mot phia {p:.2e}")
print(f"   so o sai: nhom trai bao nham {int(t.bao_nham.sum())} so voi bo sot {int(t.bo_sot.sum())} "
      f"(bo sot van la phan lon: {t.bo_sot.sum() / (t.bo_sot.sum() + t.bao_nham.sum()):.3f})")
print("\n4. CO BAN LAP RAP, co phep thu chu khong chi trung vi")
u, pm = mannwhitneyu(t.so_kmer.dropna(), c.so_kmer.dropna(), alternative="two-sided")
print(f"   trung vi trai {t.so_kmer.median():,.0f} | doi chung {c.so_kmer.median():,.0f} | Mann-Whitney p {pm:.3f}")
print(f"   lon nhat trai {t.so_kmer.max():,.0f} | doi chung {c.so_kmer.max():,.0f} | tren 5,5 trieu: trai "
      f"{int((t.so_kmer > 5.5e6).sum())}, doi chung {int((c.so_kmer > 5.5e6).sum())}")
print("\n5. GL2 SAU KHI BO TUNG DU AN (de xem lien he co dua vao mot hai du an khong)")
D2 = D[~D.du_an_su_co].copy(); D2["bp"] = D2.bioproject.fillna("(trong)")
for bo in ["(khong bo)"] + list(D2[D2.nhom == "trai"].bp.value_counts().head(6).index):
    d = D2 if bo == "(khong bo)" else D2[D2.bp != bo]
    tt, cc2 = d[d.nhom == "trai"], d[d.nhom == "doi_chung"]
    if len(tt) < 20 or len(cc2) < 20:
        continue
    a2 = int(tt.co_o_sai.sum()); b2 = len(tt) - a2; c2 = int(cc2.co_o_sai.sum()); d2 = len(cc2) - c2
    o2, p2 = fisher_exact([[a2, b2], [c2, d2]], alternative="greater")
    print(f"   bo {bo:<14} | trai {a2}/{len(tt)} ({a2 / len(tt):.3f}) | doi chung {c2}/{len(cc2)} ({c2 / len(cc2):.3f}) | "
          f"ti so chenh {o2:.2f} | p {p2:.4f}")
