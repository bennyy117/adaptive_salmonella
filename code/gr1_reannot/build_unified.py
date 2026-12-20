"""Dung dac trung thong nhat cho ca hai cohort tu bang AMRFinderPlus cua NCBI.

Khong doc nhan khang thuoc cua du an.

  .venv-string/bin/python code/gr1_reannot/build_unified.py <duong dan amr.metadata.tsv>
"""
from pathlib import Path
import csv
import json
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_scaling"))
import cohort as CO
import canon as C

OUT = CO.ROOT / "results/gr1_reannot_20261120"
DROP_SUFFIX = {"MISTRANSLATION", "HMM"}          # chot o Bo sung A5


def parse(cell):
    """'a,b=PARTIAL,c=HMM' -> ['a', 'b'] theo quy tac A5."""
    if not cell or cell == "NULL":
        return []
    out = []
    for tok in cell.strip('"').split(","):
        tok = tok.strip()
        if not tok:
            continue
        name, _, suffix = tok.partition("=")
        if suffix in DROP_SUFFIX:
            continue
        out.append(name)
    return out


def family(sym):
    low = sym.lower()
    if low.startswith("folp"):
        return None                 # dot bien diem folP khong phai sul thu nhan
    if low.startswith("blapse"):
        return "blaCARB"
    return C.canon(sym)


def main(path):
    csv.field_size_limit(10 ** 9)
    internal = list(CO.read_keyed(CO.SEQ / "labels.csv").index)
    pdt = {k.split("_")[2].split(".")[0]: k for k in internal}
    meta = json.load(open(OUT / "cache/external_genome_meta.json"))
    bios = {}
    for row in meta:
        if row.get("biosample_accession"):
            bios.setdefault(row["biosample_accession"], []).append(row["genome_id"])
    hits = {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        head = next(reader)
        col = {name: i for i, name in enumerate(head)}
        need = ["target_acc", "biosample_acc", "AMR_genotypes", "stress_genotypes",
                "amrfinder_version", "refgene_db_version", "amrfinder_analysis_type",
                "asm_acc"]
        for row in reader:
            if len(row) <= col["amrfinder_applied"] - 1:
                continue
            base = row[col["target_acc"]].split(".")[0]
            keys = []
            if base in pdt:
                keys.append(("internal", pdt[base]))
            for gid in bios.get(row[col["biosample_acc"]], []):
                keys.append(("external", gid))
            for cohort, key in keys:
                rec = {n: row[col[n]] for n in need}
                # mot biosample co the co nhieu target: giu ban co nhieu gene AMR hon
                old = hits.get((cohort, key))
                if old is None or len(rec["AMR_genotypes"]) > len(old["AMR_genotypes"]):
                    hits[(cohort, key)] = rec
    rows = []
    for (cohort, key), rec in hits.items():
        rows.append(dict(cohort=cohort, key=key, **rec))
    raw = pd.DataFrame(rows)
    raw.to_csv(OUT / "unified_raw_calls.csv", index=False)
    print(f"noi duoc: noi bo {(raw.cohort == 'internal').sum()}/{len(internal)}, "
          f"ngoai {(raw.cohort == 'external').sum()}/{len(meta)}")
    print(raw.groupby("cohort").amrfinder_version.value_counts().to_string())
    print(raw.groupby("cohort").amrfinder_analysis_type.value_counts().to_string())

    for tag, cols in (("amr", ["AMR_genotypes"]),
                      ("amr_stress", ["AMR_genotypes", "stress_genotypes"])):
        recs, unknown = {}, {}
        for r in raw.itertuples():
            fams = set()
            for c in cols:
                for sym in parse(getattr(r, c)):
                    f = family(sym)
                    if f:
                        fams.add(f)
                    elif c == "AMR_genotypes":
                        unknown[sym] = unknown.get(sym, 0) + 1
            recs[(r.cohort, r.key)] = fams
        vocab = sorted(set().union(*recs.values()))
        M = pd.DataFrame(0, index=pd.MultiIndex.from_tuples(recs, names=["cohort", "key"]),
                         columns=vocab, dtype=np.uint8)
        for k, fams in recs.items():
            M.loc[k, list(fams)] = 1
        M.to_csv(OUT / f"unified_family_{tag}.csv")
        print(f"\n[{tag}] {M.shape[1]} ho; ti le mang theo cohort:")
        print(M.groupby(level="cohort").mean().T.round(4).to_string())
        if unknown:
            top = sorted(unknown.items(), key=lambda kv: -kv[1])[:25]
            print("ky hieu AMR khong quy ve ho nao (25 pho bien nhat):", top)


if __name__ == "__main__":
    main(sys.argv[1])
