"""Dem 46, HAU NGHIEM, mo ta (chay lai sau khi sua loi doc ST): du an PRJNA817369 va chuoi SRR3330386 toi 388.

  /c/Python313/python.exe -P code/gr1_era/part_gg_lo_mo_ta.py > results/quet_csdl_20270103/part_gg_lo_mo_ta_console.txt
"""
import sys
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230); pd.set_option("display.max_colwidth", 30)
E = pd.read_csv("results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
L = E[E.bioproject_accession == "PRJNA817369"]
pg = L[L.ss.notna()]
print(f"PRJNA817369: danh gia duoc {len(L)} | phan giai duoc {len(pg)} | trai MLST {int((L.trai == 'True').sum())} | nam thu: {L.collection_year.value_counts().sort_index().to_dict()}")
for g in ("590.12643", "590.17313", "590.12690", "590.12691", "590.12692"):
    x = E[E.genome_id == g]
    print(g, x[["luot", "sv", "st", "ss", "bioproject_accession", "collection_year"]].to_dict("records"))
