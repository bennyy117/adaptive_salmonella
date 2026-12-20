"""Dot FU, HAU NGHIEM, mo ta: cac ban ghi lech serovar (quy tac da so) co dồn theo lo nop (BioProject), so hieu BV-BRC, nam khong.

  /c/Python313/python.exe -P code/gr1_era/part_fu_lo.py > results/lech_ban_ghi_20261228/part_fu_lo_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_ban_ghi_20261228"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
G = pd.read_csv(OUT / "fu_da_so.csv", dtype={"bo_gen": str})
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
G["bioproject"] = G.bo_gen.map(BV.bioproject_accession).fillna("")
G["nam"] = G.bo_gen.map(BV.collection_year).fillna("")
G["tien_to"] = G.bo_gen.str.split(".").str[0]; G["so"] = pd.to_numeric(G.bo_gen.str.split(".").str[1], errors="coerce")
L = G[G.lech_da_so].sort_values(["tien_to", "so"])
print(f"ban ghi lech (quy tac da so): {len(L)}")
print(L[["bo_gen", "serovar", "da_so", "o_sai", "bioproject", "nam"]].to_string(index=False))
print("\nban ghi lech theo BioProject (so lech / tong so bo gen cua BioProject):")
bp = G.groupby("bioproject").agg(tong=("bo_gen", "size"), lech=("lech_da_so", "sum"))
print(bp[bp.lech > 0].sort_values("lech", ascending=False).to_string())
# cap ban ghi lech co so hieu BV-BRC cach nhau khong qua 10 trong cung tien to
cap = []
for t, g in L.groupby("tien_to"):
    v = g.sort_values("so")
    for a in range(len(v)):
        for b in range(a + 1, len(v)):
            if v.so.iloc[b] - v.so.iloc[a] <= 10:
                cap.append((v.bo_gen.iloc[a], v.bo_gen.iloc[b]))
print(f"\ncap ban ghi lech cach nhau khong qua 10 so hieu: {len(cap)} | {cap}")
rng = np.random.default_rng(2026); allk = G[["tien_to", "so"]].dropna()
dem = []
for _ in range(2000):
    s = allk.sample(len(L), random_state=int(rng.integers(1e9))).sort_values(["tien_to", "so"])
    c = 0
    for t, g in s.groupby("tien_to"):
        v = g.so.to_numpy()
        c += int(sum(1 for a in range(len(v)) for b in range(a + 1, len(v)) if v[b] - v[a] <= 10))
    dem.append(c)
print(f"rong (2.000 lan boc ngau nhien cung so ban ghi): trung binh {np.mean(dem):.2f}, phan vi 97,5 {np.percentile(dem, 97.5):.0f}, "
      f"ti le lan rong tu {len(cap)} cap tro len {np.mean(np.array(dem) >= len(cap)):.4f}")
