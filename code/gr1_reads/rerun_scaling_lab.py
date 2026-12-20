"""Chay lai run_scaling + summarise cua 18/11 voi nhan Laboratory Method. Khong sua ma goc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
import cohort as CO
NEW = ROOT / "results/gr1_scaling_lab_20261129"
LAB = CO.read_keyed(ROOT / "results/gr1_evidence_20261129/external_labels_lab.csv")
_load = CO.load
def load(space="family"):
    X, labels, serovar = _load(space)
    return X, LAB.reindex(index=labels.index, columns=labels.columns), serovar
CO.load = load; CO.OUT = NEW
import run_scaling as RS, summarise as SM
RS.OUT = NEW; SM.OUT = NEW
if __name__ == "__main__":
    for space in ("family", "raw"):
        RS.run(space)
    SM.main() if hasattr(SM, "main") else None
