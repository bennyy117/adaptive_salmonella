"""Loi khoa trung: no da anh huong con so DA CONG BO den muc nao.

`external_check.py` doc ba bang bang `index_col=0`, nen khoa genome_id bi phan
tich thanh float64 va `149539.349` sap vao cung khoa voi `149539.3490`. Co 13 lan
sap nhu vay, 26 dong. Script nay tinh lai muc 7b bang khoa chuoi roi doi chieu.

  .venv-string/bin/python code/gr1_scaling/audit_dup_ids.py
"""
from pathlib import Path
import sys
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO

SEQ = CO.SEQ
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def score(truth, predicted):
    tp = int((predicted & (truth == 1)).sum())
    fp = int((predicted & (truth == 0)).sum())
    fn = int((~predicted & (truth == 1)).sum())
    return dict(n=len(truth), n_pos=int((truth == 1).sum()), tp=tp, fp=fp, fn=fn,
                precision=tp / max(tp + fp, 1), recall=tp / max(tp + fn, 1))


def tables(string_keys):
    if string_keys:
        determ = CO.read_keyed(SEQ / "external_determ.csv")
        labels = CO.read_keyed(SEQ / "external_labels.csv")
        meta = CO.read_keyed(SEQ / "external_meta.csv", numeric=False)
    else:
        determ = pd.read_csv(SEQ / "external_determ.csv", index_col=0)
        labels = pd.read_csv(SEQ / "external_labels.csv", index_col=0)
        meta = pd.read_csv(SEQ / "external_meta.csv", index_col=0)
    common = determ.index.intersection(labels.index).intersection(meta.index)
    return determ.loc[common], labels.loc[common], meta.loc[common]


def run(string_keys):
    determ, labels, meta = tables(string_keys)
    rows = []
    for name in ("CMY", "FloR", "CTX-M"):
        flag = determ[name].fillna(0).astype(bool).to_numpy()
        for drug in DRUGS:
            y = labels[drug]
            keep = y.notna().to_numpy()
            rows.append(dict(determinant=name, drug=drug,
                             **score(y[keep].to_numpy().astype(int), flag[keep])))
    return len(determ), pd.DataFrame(rows)


def main():
    n_old, old = run(False)
    n_new, new = run(True)
    print(f"khoa float, nhu script da cong bo: {n_old} dong")
    print(f"khoa chuoi, sau khi sua:           {n_new} dong")
    merged = old.merge(new, on=["determinant", "drug"], suffixes=("_cu", "_moi"))
    merged["d_precision"] = merged.precision_moi - merged.precision_cu
    merged["d_recall"] = merged.recall_moi - merged.recall_cu
    cols = ["determinant", "drug", "n_cu", "n_moi", "precision_cu", "precision_moi",
            "d_precision", "recall_cu", "recall_moi", "d_recall"]
    print()
    print(merged[cols].round(4).to_string(index=False))
    worst = merged.reindex(merged.d_precision.abs().sort_values().index).iloc[-1]
    print(f"\nchenh lech lon nhat ve precision: {worst.determinant} tren {worst.drug}, "
          f"{worst.d_precision:+.4f}")
    print(f"chenh lech lon nhat ve recall:    "
          f"{merged.d_recall.abs().max():.4f}")
    merged.to_csv(CO.OUT / "audit_dup_ids.csv", index=False)


if __name__ == "__main__":
    main()
