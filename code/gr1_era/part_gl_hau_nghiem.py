"""Mo ta hau nghiem cho dem 51 (KHONG phai phep thu): chat luong ban lap rap theo nhom, phan dong gop cua ban ghi trai vao tong o sai, va
phan tach theo tung thuoc.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gl_hau_nghiem.py > results/csdl_sai_goi_20270108/part_gl_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/csdl_sai_goi_20270108"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
R = pd.read_csv(OUT / "gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})  # khoa phai doc dang chuoi, neu khong so 590.12900 thanh 590.129
D = R[R.du].copy()
for _c in ("co_o_sai", "du_an_su_co"):
    D[_c] = D[_c].astype(bool)
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((OUT / "gl_gene_tung").glob("*.csv"))])
km = Gn[Gn.ho == "_DA_TIM"].set_index("bo_gen").ti_le.astype(float)
D = D.assign(so_kmer=D.genome_id.astype(str).map(km))
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print("chat luong ban lap rap theo nhom (so k-mer 31 doc nhat cua ban lap rap):")
print(D.groupby("nhom").so_kmer.describe()[["count", "mean", "50%", "min", "max"]].to_string())
for _n, _d in D.groupby("nhom"):
    print(f"  trung vi cua nhom {_n}, trieu k-mer: {_d.so_kmer.median() / 1e6:.2f}")
print("\nso o kiem duoc va o sai theo nhom:")
print(D.groupby("nhom").agg(ban_ghi=("genome_id", "size"), co_o_sai=("co_o_sai", "sum"), o_sai=("o_sai", "sum"),
                            bao_nham=("bao_nham", "sum"), bo_sot=("bo_sot", "sum")).to_string())
a = int(((D.nhom == "trai") & D.co_o_sai).sum()); nt = int((D.nhom == "trai").sum())
c = int(((D.nhom == "doi_chung") & D.co_o_sai).sum()); nd = int((D.nhom == "doi_chung").sum())
if nt and nd:
    p_trai, p_dc = a / nt, c / nd
    print(f"\nti le ban ghi co o sai: trai {p_trai:.4f} | doi chung {p_dc:.4f} | hieu {p_trai - p_dc:+.4f}")
    ty_le_trai = 0.0285  # ti le ban ghi trai trong ban ghi phan giai duoc, dem 46
    pa = ty_le_trai * (p_trai - p_dc) / (ty_le_trai * p_trai + (1 - ty_le_trai) * p_dc) if (p_trai > p_dc) else 0.0
    print(f"phan dong gop uoc luong cua ban ghi trai vao ban ghi co o sai trong quan the (ti le trai 2,85 phan tram): {pa:.4f}")
    print("cach tinh: (ti le trai) nhan (hieu hai ti le) chia (ti le co o sai chung). Chi la uoc luong tho, khong phai phep thu.")
print("\ntheo du an co su co hay khong (nhom trai):")
T = D[D.nhom == "trai"]
print(T.groupby("du_an_su_co").agg(ban_ghi=("genome_id", "size"), co_o_sai=("co_o_sai", "sum")).to_string())
