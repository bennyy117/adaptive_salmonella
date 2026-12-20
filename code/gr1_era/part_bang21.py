"""Dem thu ba muoi lam, mo ta: ghep moi bang chung da co tren cung 21 bo gen noi bo bi luat bo sot.

  /c/Python313/python.exe -P code/gr1_era/part_bang21.py > results/gr1_era_20261223/part_bang21_console.txt

Khong co du doan nao o day. Nguon: hoi_lab_bo_gen.csv (dem thu sau: lo, chuoi so mau, mau dung canh trung kieu gene),
fg_moi_o.csv (dem thu ba muoi bon: doc tho). Muc dich: mot bang cho ban thao.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261223"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
H = pd.read_csv(ROOT / "results/gr1_catalog_20261208/hoi_lab_bo_gen.csv", dtype=str).fillna("")
O = pd.read_csv(ROOT / "results/doc_tho_20261222/fg_moi_o.csv", dtype=str).fillna("")
bs = O[O.nhom == "bo_sot"]
g = bs.groupby("bo_gen").agg(o_doc_tho=("thuoc", "size"), o_co_gene=("trang_thai", lambda x: int((x == "co mat").sum())),
                              ho_doc_tho=("ho_tim_thay", lambda x: "/".join(sorted({v for v in x if v}))))
H = H.merge(g, left_on="genome", right_index=True, how="left")
print(f"bo gen trong bang lab: {len(H)} | co ket qua doc tho: {int(H.o_doc_tho.notna().sum())}")
H["hoi_cuu"] = pd.to_numeric(H.do_tre) >= 2
H["trong_chuoi"] = H.chuoi.str.match(r"^C[0-9]")
H["mau_canh_trung"] = H.mau_cho_trong_2_so != ""
H["nhom_ngan"] = H.nhom.str[0]
cols = ["nhom_ngan", "specimen_id", "nam", "do_tre", "chuoi", "thuoc_bo_sot", "kieu_hinh", "so_ho", "mau_cho_trong_2_so",
        "o_doc_tho", "o_co_gene", "ho_doc_tho"]
print(H.sort_values(["nhom_ngan", "specimen_id"])[cols].to_string(index=False))
for n, q in H.groupby("nhom_ngan"):
    print(f"\nnhom {n}: {len(q)} bo gen | nam 2015 hoac 2016: {int(q.nam.isin(['2015', '2016']).sum())} | hoi cuu (do tre tu 2): "
          f"{int(q.hoi_cuu.sum())} | trong chuoi so mau: {int(q.trong_chuoi.sum())} | co mau dung canh trung kieu gene trong 2 so: "
          f"{int(q.mau_canh_trung.sum())} | o co gene trong doc tho: {int(pd.to_numeric(q.o_co_gene).sum())} tren "
          f"{int(pd.to_numeric(q.o_doc_tho).sum())}")
H[cols + ["genome", "wgs_id", "vung"]].to_csv(OUT / "bang_21_bo_gen.csv", index=False)
