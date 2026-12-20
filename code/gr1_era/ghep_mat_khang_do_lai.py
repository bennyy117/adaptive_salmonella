"""Ghep cot "Is Lost Resistance On Retest" (hoac lost_resistance_on_retest) cua NARMS Now vao cohort noi bo.

  /c/Python313/python.exe code/gr1_era/ghep_mat_khang_do_lai.py

Can mot tep tai tay dat trong data/narms_now_cho_tai/, vi du narms_metadata_2022.csv cua bo du lieu Dryad
doi:10.5061/dryad.vx0k6djzn (giay phep CC0, can dang nhap Dryad mien phi de tai), hoac ban tai NARMS Now cua CDC.
Script tu tim cot ma chung loai, cot ma bo gen (NCBI Accession Number / SAMN) va cot mat khang.

In ra: bao nhieu bo gen noi bo ghep duoc, bao nhieu bi danh dau mat khang khi do lai, va co danh dau ay o 21 bo gen bi
luat bo sot, o 7 bo gen bi bao nham, va o phan con lai khong. Day la phep doi chieu ngoai doc lap ma dem thu ba muoi bon
khong lam duoc vi khong tai duoc tep.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
tep = sorted((ROOT / "data/narms_now_cho_tai").glob("*.csv")) + sorted((ROOT / "data/narms_now_cho_tai").glob("*.tsv"))
if not tep:
    print("Chua co tep. Hay dat tep CSV cua NARMS Now hoac Dryad vao data/narms_now_cho_tai/ roi chay lai.")
    sys.exit(0)
noi = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
samn_noi = set(noi["NCBI Accession Number"].dropna())
spec_noi = set(noi["Specimen ID"].dropna())
ds = pd.read_csv(ROOT / "results/doc_tho_20261222/danh_sach_bo_gen.csv", dtype=str)
for f in tep:
    sep = "\t" if f.suffix == ".tsv" else ","
    m = pd.read_csv(f, dtype=str, sep=sep)
    cot_mat = [c for c in m.columns if "lost" in c.lower() and "retest" in c.lower()]
    cot_samn = [c for c in m.columns if "accession" in c.lower() or c.lower() in ("samn", "biosample")]
    cot_spec = [c for c in m.columns if "specimen" in c.lower()]
    print(f"== {f.name}: {len(m)} dong | cot mat khang: {cot_mat} | cot ma: {cot_samn + cot_spec}")
    if not cot_mat:
        print("   khong co cot mat khang khi do lai trong tep nay"); continue
    m["_samn"] = m[cot_samn[0]] if cot_samn else None
    m["_spec"] = m[cot_spec[0]] if cot_spec else None
    q = m[m._samn.isin(samn_noi) | m._spec.isin(spec_noi)].copy()
    q["_mat"] = q[cot_mat[0]].astype(str).str.strip().str.lower().isin(["yes", "true", "1", "y"])
    print(f"   ghep duoc {len(q)} bo gen noi bo | danh dau mat khang: {int(q._mat.sum())}")
    samn2 = dict(zip(noi["NCBI Accession Number"], noi["Specimen ID"]))
    for nh in ("bo_sot", "sinh_doi_khong_khang", "dung_khang"):
        s_nh = set(ds[ds.nhom == nh].samn)
        qq = q[q._samn.isin(s_nh) | q._spec.isin({samn2.get(x) for x in s_nh})]
        print(f"   nhom {nh}: {len(qq)} ghep duoc, {int(qq._mat.sum())} bi danh dau")
    print("   phan con lai cua cohort:", int(q[~q._samn.isin(set(ds.samn))]._mat.sum()), "bi danh dau")
