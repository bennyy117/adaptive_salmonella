"""Gop ket qua cua cac phien song song vao tep chung, KHONG ghi de, chay lai bao nhieu lan cung duoc.

  /c/Python313/python.exe code/gr1_mic/gop_phien.py            # chi xem se gop gi
  /c/Python313/python.exe code/gr1_mic/gop_phien.py --ghi      # gop that vao so cai

Moi phien ghi ledger_rows.csv trong thu muc rieng. Tep nay kiem cot, kiem gia tri outcome, bo dong da
co (theo round va pred_id), roi moi noi vao results/du_doan_tat_ca.csv.
"""
from pathlib import Path
import argparse
import subprocess
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SO_CAI = ROOT / "results/du_doan_tat_ca.csv"
PHIEN = {"HAG": "results/mic_kiem_dinh_ngoai_20270221",
         "HAH": "results/mic_kiem_soat_rui_ro_20270221",
         "HAI": "results/mic_gcn_thu_tu_20270221",
         "HAL": "results/mic_ghep_ngoai_20270222",
         "HAN": "results/mic_nhan_dung_mo_hinh_20270222",
         "HAM": "results/mic_nhan_dung_20270222"}
COT = ["round", "pred_id", "night", "confidence", "outcome", "prereg_file", "outcome_source", "note"]
HOP_LE = {"dat", "truot", "khong_phai_phep_thu"}


def main(a):
    sys.stdout.reconfigure(encoding="utf-8")
    S = pd.read_csv(SO_CAI)
    co = set(zip(S["round"], S.pred_id))
    moi = []
    for r, d in PHIEN.items():
        f = ROOT / d / "ledger_rows.csv"
        if not f.exists():
            print(f"  {r}: chua co ledger_rows.csv")
            continue
        L = pd.read_csv(f)
        loi = [c for c in COT if c not in L.columns]
        if loi:
            print(f"  {r}: THIEU COT {loi}, bo qua")
            continue
        L = L[COT]
        xau = L[~L.outcome.isin(HOP_LE)]
        if len(xau):
            print(f"  {r}: {len(xau)} dong co outcome la {sorted(set(xau.outcome))}, bo qua ca tep")
            continue
        sai_dot = L[L["round"] != r]
        if len(sai_dot):
            print(f"  {r}: {len(sai_dot)} dong ghi round khac {sorted(set(sai_dot['round']))}, bo qua")
            continue
        L = L[[(x, y) not in co for x, y in zip(L["round"], L.pred_id)]]
        that = L[L.outcome.isin(["dat", "truot"])]
        print(f"  {r}: {len(L)} dong moi, {len(that)} phep thu that, "
              f"{int((that.outcome == 'truot').sum())} truot, "
              f"du bao sai {float((100 - that.confidence).sum() / 100):.2f}")
        vf = ROOT / d / f"verify_{r.lower()}.py"
        if vf.exists():
            p = subprocess.run([sys.executable, str(vf)], capture_output=True, text=True,
                               encoding="utf-8", errors="replace", cwd=ROOT, timeout=1800)
            print(f"     {vf.name}: {'TAT CA KHOP' if 'TAT CA KHOP' in p.stdout else 'KHONG KHOP HOAC LOI'}")
        moi.append(L)
    if not moi:
        return
    M = pd.concat(moi)
    if a.ghi and len(M):
        M.to_csv(SO_CAI, mode="a", header=False, index=False)
        print(f"\nDA GHI {len(M)} dong vao {SO_CAI}")
    R = pd.read_csv(SO_CAI)
    R = R[R.outcome.isin(["dat", "truot"])]
    print(f"so cai: {len(R)} phep thu that, {int((R.outcome == 'truot').sum())} sai")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ghi", action="store_true")
    main(ap.parse_args())
