"""D4: chay lai run_scaling + summarise cua 18/11 voi nhan do that mo rong (lab kieu hinh + lab MIC, CLSI).

  python code/gr1_residual/rerun_scaling_lab_mic.py ndaro
  python code/gr1_residual/rerun_scaling_lab_mic.py unified

Khong sua ma goc o code/gr1_scaling/. Cung cach lam voi code/gr1_reads/rerun_scaling_lab.py.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
import cohort as CO

mode = sys.argv[1] if len(sys.argv) > 1 else "ndaro"
NEW = ROOT / "results/gr1_scaling_labmic_20261206" / mode
NEW.mkdir(parents=True, exist_ok=True)
LAB = CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
_load = CO.load


def load(space="family"):
    X, labels, serovar = _load(space)
    if mode == "unified":
        assert space == "family"
        u = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
        u = u[u.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric).astype(np.uint8)
        idx = u.index.intersection(labels.index)
        X, labels, serovar = u.loc[idx], labels.loc[idx], serovar.loc[idx]
    return X, LAB.reindex(index=labels.index, columns=labels.columns), serovar


CO.load = load; CO.OUT = NEW
import run_scaling as RS, summarise as SM
RS.OUT = NEW; SM.OUT = NEW

if __name__ == "__main__":
    X, labels, serovar = CO.load("family")
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    print(f"[{mode}] {len(X)} bo gen | o du luc 7 thuoc chinh: {len(cells)} | theo thuoc: {cells.drug.value_counts().to_dict()}")
    print("so bo gen co nhan theo thuoc:", labels[CO.PRIMARY].notna().sum().to_dict())
    cells.to_csv(NEW / "eligible_cells.csv", index=False)
    spaces = ("family", "raw") if mode == "ndaro" else ("family",)
    for space in spaces:
        RS.run(space)
    if mode == "ndaro":
        SM.main()
    else:
        lines = []
        t, v, p = SM.report("family", lines)
        t.to_csv(NEW / "curve_summary.csv", index=False); v.to_csv(NEW / "verdicts.csv", index=False)
        p.to_csv(NEW / "per_drug_rule.csv", index=False)
        text = "\n".join(lines); (NEW / "summary_console.txt").write_text(text + "\n", encoding="utf-8"); print(text)
