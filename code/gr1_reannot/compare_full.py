"""Doi chung bang proteome day du: lay ung vien theo ten product bo lot bao nhieu,
va AMRFinderPlus che do protein tren PATRIC CDS khop NCBI den dau o MOI ho.

  .venv-string/bin/python code/gr1_reannot/compare_full.py
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import build_unified as B
import run_unified as U
CO, C, OUT = E.CO, E.C, E.OUT
ACCEPT = {"EXACTP", "ALLELEP", "BLASTP", "PARTIALP"}


def main():
    calls = pd.read_csv(OUT / "amrfinder_full_calls.tsv", sep="\t")
    calls = calls.rename(columns={calls.columns[0]: "md5", "Element symbol": "symbol"})
    print(f"{len(calls)} protein duoc goi; theo Type:")
    print(calls.groupby(["Type", "Method"]).size().unstack(fill_value=0).to_string())
    good = calls[calls.Method.isin(ACCEPT)]
    fam_of = {m: B.family(s) for m, s in zip(good.md5, good.symbol)}
    fam_of = {m: f for m, f in fam_of.items() if f}
    ext_ids = set(CO.read_keyed(CO.SEQ / "external_meta.csv", numeric=False).index)
    recs, failed = {}, []
    for line in open(OUT / "cache_full/genome_md5.jsonl"):
        row = json.loads(line)
        if row["key"] not in ext_ids:
            continue
        if row.get("error") or not row.get("n"):
            failed.append(row["key"])
            continue
        recs[row["key"]] = {fam_of[m] for m in row["md5"] if m in fam_of}
    vocab = sorted(set().union(*recs.values()))
    F = pd.DataFrame(0, index=list(recs), columns=vocab, dtype=np.uint8)
    for k, fams in recs.items():
        F.loc[k, list(fams)] = 1
    F.index.name = "genome_id"
    F.to_csv(OUT / "full_proteome_family.csv")
    print(f"\n{len(F)} bo gen co proteome, {len(failed)} bo gen tai hong hoac rong")

    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    ext_a, _ = U.load_unified("amr")
    ext_s, _ = U.load_unified("amr_stress")
    rows = []
    for fam in vocab:
        r = dict(family=fam, full=float(F[fam].mean()))
        if fam in R.columns:
            a, b = F[fam], R.loc[F.index, fam]
            r.update(product_candidates=float(b.mean()),
                     leaked=float(((a == 1) & (b == 0)).mean()),
                     product_only=float(((a == 0) & (b == 1)).mean()))
        both = F.index.intersection(ext_s.index)
        if fam in ext_s.columns:
            a, b = F.loc[both, fam], ext_s.loc[both, fam]
            r.update(ncbi=float(b.mean()), agree_ncbi=float((a == b).mean()),
                     full_only=float(((a == 1) & (b == 0)).mean()),
                     ncbi_only=float(((a == 0) & (b == 1)).mean()))
        if fam in X.columns:
            r["ndaro_old"] = float(X.loc[F.index, fam].mean())
        rows.append(r)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "full_proteome_compare.csv", index=False)
    pd.set_option("display.width", 220)
    print(table.round(4).to_string(index=False))
    five = table.dropna(subset=["leaked"])
    worst = five.loc[five.leaked.idxmax()]
    print(f"\nbo lot nhieu nhat trong nam nhom: {worst.family} {worst.leaked:.4f}")
    pd.DataFrame([dict(code="A5_doi_chung_bo_lot", value=float(worst.leaked),
                       passed=bool(worst.leaked <= 0.01), rule="<= 0.01")]
                 ).to_csv(OUT / "verdicts_A5_control.csv", index=False)
    print("dat" if worst.leaked <= 0.01 else "KHONG dat", "nguong 0,01")


if __name__ == "__main__":
    main()
