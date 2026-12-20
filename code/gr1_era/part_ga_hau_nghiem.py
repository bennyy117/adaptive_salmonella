"""Dem thu bon muoi hai, HAU NGHIEM: cham lai GA khi tinh chuoi 18:z4,z23 (cong thuc khang nguyen cua phan loai IIIa) la IIIa, va khi dung hai lang gieng
moi phia. Khong thay ket qua da cham theo tien dang ky.

  /c/Python313/python.exe -P code/gr1_era/part_ga_hau_nghiem.py > results/xoay_20261230/part_ga_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import part_ga_gb as P  # noqa: E402  (chay lai phan cham da chot, roi dung lai cac ham)

sys.stdout = sys.__stdout__
OUT = ROOT / "results/xoay_20261230"
goc = P.chuan


def chuan2(s):
    v = goc(s)
    return "IIIa" if (v.startswith("khac:") and "18:z4,z23" in v) else v


A = pd.read_csv(OUT / "ga_lang_gieng.tsv", sep="\t", dtype=str)
A["sv"] = [chuan2(a) if chuan2(a) else chuan2(b) for a, b in zip(A.serovar, A.serotype)]
A["so"] = pd.to_numeric(A.run_accession.str.extract(r"(\d+)$")[0], errors="coerce")
for buoc in (1, 2):
    for vai in ("lech", "doi_chung"):
        rows = []
        for (g, v), d in A.groupby(["bo_gen", "vai_tro"], sort=False):
            if v != vai:
                continue
            me = d[d.run_accession == d.luot_goc.iloc[0]]
            if me.empty:
                continue
            s = d[d.study_accession == me.study_accession.iloc[0]].drop_duplicates("run_accession").sort_values("so").reset_index(drop=True)
            i = int(s.index[s.run_accession == d.luot_goc.iloc[0]][0])
            T = P.kieu(g, v)
            lg = [s.iloc[j] for j in range(i - buoc, i + buoc + 1) if j != i and 0 <= j < len(s) and s.iloc[j].sv != ""]
            cs = s.drop(index=i); cs = cs[cs.sv != ""]
            if T is None or not lg or not len(cs):
                continue
            f = float((cs.sv == T).mean())
            rows.append(dict(bo_gen=g, khop=any(x.sv == T for x in lg), p=1 - (1 - f) ** len(lg)))
        R = pd.DataFrame(rows)
        k, E = int(R.khop.sum()), float(R.p.sum())
        print(f"buoc {buoc} moi phia, {vai}: {len(R)} ban ghi, khop {k}, ky vong {E:.2f}, ti so {k / E:.2f}, p mot phia {P.duoi_tren(R.p.values, k):.4f}")
