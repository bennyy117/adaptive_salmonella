"""Dot HAH: ghi cac dong so cai tu hah_cham.csv, dung cot cua results/du_doan_tat_ca.csv.

KHONG ghi vao so cai chung; phien dieu phoi gop tay.

  /c/Python313/python.exe code/gr1_mic/hah_so_cai.py
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_kiem_soat_rui_ro_20270221"
REL = "results/mic_kiem_soat_rui_ro_20270221"


def main():
    C = pd.read_csv(OUT / "hah_cham.csv")
    L = pd.DataFrame(dict(round="HAH", pred_id=C.pred_id, night=91, confidence=C.confidence,
                          outcome=C.outcome, prereg_file=f"{REL}/PREREGISTRATION_HAH.md",
                          outcome_source=f"{REL}/cham_hah.txt",
                          note=C.note.str.replace(".", ",", regex=False).str.slice(0, 300)))
    L.to_csv(OUT / "ledger_rows.csv", index=False)
    print(L[["pred_id", "confidence", "outcome"]].to_string(index=False))


if __name__ == "__main__":
    main()
