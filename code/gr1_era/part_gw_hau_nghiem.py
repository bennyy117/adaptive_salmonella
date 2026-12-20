"""Dem 65 (GW), HAU NGHIEM, khong phai phep thu: SNP vung dieu hoa marO o ca hai nhom.
Viet SAU khi cham GW4. Hai bo gen bo sot mang SNP o 1597970 ma khong sinh doi nao mang dung SNP ay (GW4 dat theo dinh nghia chot truoc),
nhung hai bo sinh doi chay sau cung lai mang SNP cach do vai base. Tep nay dem chuyen ay ra cho ro.

  C:\\Python313\\python.exe -P code/gr1_era/part_gw_hau_nghiem.py > results/nhiem_sac_the_20270119/part_gw_hau_nghiem_console.txt
"""
import sys
from math import comb
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/nhiem_sac_the_20270119"
sys.stdout.reconfigure(encoding="utf-8")


def fisher_mot_phia(a, b, c, d):
    n = a + b + c + d; r1 = a + b; c1 = a + c
    return sum(comb(r1, k) * comb(n - r1, c1 - k) / comb(n, c1) for k in range(max(0, c1 - (n - r1)), min(r1, c1) + 1) if k >= a)


H = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((OUT / "ket_qua").glob("*_dieu_hoa.csv"))], ignore_index=True)
H["snp"] = H.snp.fillna("")
nhom = H.drop_duplicates("bo_gen").nhom.value_counts()
print("bo gen theo nhom:", dict(nhom))

print("\nmoi SNP vung dieu hoa, ca ba nhom:")
S = []
for r in H[H.snp != ""].itertuples():
    for s in r.snp.split(";"):
        if s:
            S.append((r.bo_gen, r.nhom, r.vung, s, int(s.split(">")[0][:-1])))
S = pd.DataFrame(S, columns=["bo_gen", "nhom", "vung", "snp", "vi_tri"]).sort_values(["vung", "vi_tri"])
print(S.to_string(index=False))

M = S[S.vung == "marO"]
print(f"\nvung marO: cac vi tri co SNP tu {M.vi_tri.min()} toi {M.vi_tri.max()}, trai {M.vi_tri.max() - M.vi_tri.min() + 1} base")
bs = M[M.nhom == "bo_sot"].bo_gen.nunique(); sd = M[M.nhom == "sinh_doi_khong_khang"].bo_gen.nunique()
nbs, nsd = int(nhom["bo_sot"]), int(nhom["sinh_doi_khong_khang"])
p = fisher_mot_phia(bs, nbs - bs, sd, nsd - sd)
print(f"bo gen co SNP o marO: bo sot {bs}/{nbs} | sinh doi {sd}/{nsd} | dung khang {M[M.nhom == 'dung_khang'].bo_gen.nunique()}/{int(nhom['dung_khang'])}")
print(f"Fisher mot phia (bo sot nhieu hon sinh doi): p {p:.4f}")
for r in M[M.nhom == "bo_sot"].itertuples():
    kc = (M[M.nhom == "sinh_doi_khong_khang"].vi_tri - r.vi_tri).abs().min()
    print(f"  {r.bo_gen} {r.snp}: SNP sinh doi gan nhat cach {kc} base")

F = pd.read_csv(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", dtype=str).set_index("genome_id")
print("\ncum dong loi (cluster_L150, core SNP) cua cac bo gen co SNP o marO:")
for r in M.drop_duplicates("bo_gen").itertuples():
    print(f"  {r.bo_gen} ({r.nhom}): cum {F.cluster_L150.get(r.bo_gen, 'khong co')}")
