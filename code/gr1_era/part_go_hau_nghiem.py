"""Mo ta hau nghiem dem 54 (KHONG phai phep thu): 97 o hop lang gieng nam o dau, va co ban ghi nao hop lang gieng tren moi o phan biet khong.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_go_hau_nghiem.py > results/lang_gieng_csdl_20270111/part_go_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lang_gieng_csdl_20270111"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
D = pd.read_csv(OUT / "go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})
R = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
du_an = R.set_index("genome_id").bioproject.to_dict()
su_co = R.set_index("genome_id").du_an_su_co.to_dict()
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print("theo khoang cach lech (nhom trai):")
T = D[D.nhom == "trai"]
print(T.groupby("lech").agg(o=("thuoc", "size"), hop_lang_gieng=("hop_lg", "sum"), ti_le=("hop_lg", "mean")).to_string())
print("\ntheo thuoc (nhom trai):")
print(T.groupby("thuoc").agg(o=("hop_lg", "size"), hop_lang_gieng=("hop_lg", "sum"), ti_le=("hop_lg", "mean")).to_string())
print("\nban ghi hop lang gieng tren MOI o phan biet cua no (ung vien lech bo gen), nhom trai:")
g = T.groupby("bo_gen").agg(o=("hop_lg", "size"), hop=("hop_lg", "sum"))
ung = g[(g.o >= 2) & (g.hop == g.o)]
print(f"  co {len(ung)} ban ghi tren {len(g)} ban ghi trai co o phan biet, voi it nhat hai o va hop lang gieng tat ca")
for b in ung.index:
    print(f"    {b} | du an {du_an.get(b)} | o phan biet {int(ung.loc[b, 'o'])} | du an co su co: {su_co.get(b)}")
gc = D[D.nhom == "doi_chung"].groupby("bo_gen").agg(o=("hop_lg", "size"), hop=("hop_lg", "sum"))
ungc = gc[(gc.o >= 2) & (gc.hop == gc.o)]
print(f"  doi chung de so sanh: {len(ungc)} tren {len(gc)} ban ghi doi chung co o phan biet")
print(f"  ti le ung vien: trai {len(ung) / max(len(g), 1):.4f} | doi chung {len(ungc) / max(len(gc), 1):.4f}")
print("\nnam du an nhieu o hop lang gieng nhat (nhom trai):")
T2 = T.assign(du_an=T.bo_gen.map(du_an).fillna("(trong)"))
print(T2.groupby("du_an").agg(o=("hop_lg", "size"), hop=("hop_lg", "sum")).sort_values("hop", ascending=False).head(5).to_string())
print("\nbo ba du an da biet co su co, nhom trai:")
T3 = T.assign(su_co=T.bo_gen.map(su_co).fillna(False).astype(bool))
print(T3.groupby("su_co").agg(o=("hop_lg", "size"), hop=("hop_lg", "sum"), ti_le=("hop_lg", "mean")).to_string())
