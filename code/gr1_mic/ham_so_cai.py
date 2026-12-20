"""Dot HAM: ghi cac dong so cai tu ham_cham.csv, dung cot cua results/du_doan_tat_ca.csv.

KHONG ghi vao so cai chung; phien dieu phoi gop tay.

  /c/Python313/python.exe code/gr1_mic/ham_so_cai.py
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_nhan_dung_20270222"
REL = "results/mic_nhan_dung_20270222"


def main():
    C = pd.read_csv(OUT / "ham_cham.csv")
    L = pd.DataFrame(dict(round="HAM", pred_id=C.pred_id, night=91, confidence=C.confidence,
                          outcome=C.outcome, prereg_file=f"{REL}/PREREGISTRATION_HAM.md",
                          outcome_source=f"{REL}/cham_ham.txt",
                          note=C.note.str.replace(".", ",", regex=False).str.slice(0, 300)))
    L.to_csv(OUT / "ledger_rows.csv", index=False)
    print(L[["pred_id", "confidence", "outcome"]].to_string(index=False))


if __name__ == "__main__":
    main()
