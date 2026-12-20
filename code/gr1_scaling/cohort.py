"""Cohort cho luot chay 18/11: 8 serovar ngoai Typhimurium, mot pipeline chu giai.

Khong doc nhan o day ngoai viec loc o du luc, dung quy tac chot truoc o
`results/gr1_scaling_20261118/PREREGISTRATION.md` muc 2.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SEQ = ROOT / "results/seqgraph_data"
OUT = ROOT / "results/gr1_scaling_20261118"
sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon as C  # noqa: E402  (tu vung ho dong bang tu thang 9)

PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
SECONDARY = ["CIP", "NAL", "GEN"]
MIN_POS = MIN_NEG = 10


def read_keyed(path, numeric=True):
    """Doc bang co khoa genome_id, GIU khoa la chuoi.

    `pd.read_csv(..., index_col=0)` phan tich khoa thanh float64, nen
    `149539.349` va `149539.3490` sap vao cung mot khoa. Trong ba bang ngoai co
    13 lan sap nhu vay, 26 dong, va moi `.loc` sau do bi nhan ban dong cong lech
    hang giua hai bang. Doc bang dtype=str roi moi doi so la cach chan goc.
    """
    frame = pd.read_csv(path, dtype=str)
    frame = frame.set_index(frame.columns[0])
    frame.index.name = "genome_id"
    if numeric:
        frame = frame.apply(pd.to_numeric, errors="coerce")
    return frame


def load(space="family"):
    """Tra ve (X, y_frame, serovar). `space` la 'family' hoac 'raw'."""
    determ = read_keyed(SEQ / "external_determ.csv").fillna(0)
    labels = read_keyed(SEQ / "external_labels.csv")
    meta = read_keyed(SEQ / "external_meta.csv", numeric=False)
    for name, frame in (("determ", determ), ("labels", labels), ("meta", meta)):
        assert not frame.index.duplicated().any(), f"{name} con khoa trung"
    idx = determ.index.intersection(labels.index).intersection(meta.index)
    determ, labels, meta = determ.loc[idx], labels.loc[idx], meta.loc[idx]
    if space == "family":
        X = C.to_family_matrix(determ)
    elif space == "raw":
        X = determ.astype(np.uint8)
    else:
        raise ValueError(space)
    return X, labels, meta.serovar


def load_internal():
    """1.167 bo gen Typhimurium noi bo, dua ve cung khong gian ho (muc 6)."""
    determ = read_keyed(SEQ / "determ_allele.csv").fillna(0)
    labels = read_keyed(SEQ / "labels.csv")
    idx = determ.index.intersection(labels.index)
    return determ.loc[idx], labels.loc[idx]


def eligible_cells(labels, serovar, drugs):
    """Cac o (thuoc, serovar giu lai) du 10 ca khang va 10 ca nhay."""
    cells = []
    for drug in drugs:
        if drug not in labels:
            continue
        for s in sorted(serovar.unique()):
            y = labels.loc[serovar == s, drug].dropna()
            pos, neg = int((y == 1).sum()), int((y == 0).sum())
            if pos >= MIN_POS and neg >= MIN_NEG:
                cells.append(dict(drug=drug, serovar=s, n_test=len(y),
                                  n_pos=pos, n_neg=neg))
    return pd.DataFrame(cells)


if __name__ == "__main__":
    X, labels, serovar = load("family")
    Xr, _, _ = load("raw")
    print(f"cohort {len(X)} bo gen, {serovar.nunique()} serovar")
    print(f"khong gian ho: {X.shape[1]} cot; khong gian tho: {Xr.shape[1]} cot")
    cov_ext = sum(C.canon(c) is not None for c in Xr.columns)
    determ_int, lab_int = load_internal()
    cov_int = sum(C.canon(c) is not None for c in determ_int.columns)
    print(f"canon phu {cov_ext}/{Xr.shape[1]} lop ngoai, "
          f"{cov_int}/{determ_int.shape[1]} allele noi bo")
    print(f"ho dung chung: {sorted(X.columns)}")
    cells = eligible_cells(labels, serovar, PRIMARY)
    print(f"\no du luc, 7 thuoc chinh: {len(cells)}")
    print(cells.to_string(index=False))
    cells2 = eligible_cells(labels, serovar, SECONDARY)
    print(f"\no du luc, 3 thuoc phu: {len(cells2)}")
    print(cells2.to_string(index=False))
