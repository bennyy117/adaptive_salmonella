"""Dot HAN: ghi ledger_rows.csv tu han_so_bao_cao.json va do tin trong chot truoc.

  /c/Python313/python.exe code/gr1_mic/han_so_cai.py
"""
from pathlib import Path
import json
import re

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_nhan_dung_mo_hinh_20270222"
PRE = "results/mic_nhan_dung_mo_hinh_20270222/PREREGISTRATION_HAN.md"
SRC = "results/mic_nhan_dung_mo_hinh_20270222/cham_han.txt"


def f(x, d=4):
    return "khong xac dinh" if x is None else f"{x:.{d}f}".replace(".", ",")


def main():
    S = json.loads((OUT / "han_so_bao_cao.json").read_text(encoding="utf-8"))
    kq = S["ket_qua"]
    pre = (OUT / "PREREGISTRATION_HAN.md").read_text(encoding="utf-8")
    tin = {m.group(1): m.group(2) for m in re.finditer(r"\*\*(HAN\d+)\*\* \(tin (\d+)\)", pre)}
    g = S.get
    w = [g(f"hinh5.dung.ti_so.{i}") for i in range(4)]
    c = [g(f"hinh5.dung.gia.{i}") for i in range(4)]
    ghi = {
        "HAN1": f"tang cuong, bo sot nhan dung {f(g('tc.bo_sot_dung'))} so voi nen {f(g('lin.bo_sot_dung'))}",
        "HAN2": f"gia tang cuong nhan dung {f(g('tc.gia_hab_dung'), 3)} so voi 0,053",
        "HAN3": f"bo ti le odds, bo sot nhan dung {f(g('npo.bo_sot_dung'))} so voi nen {f(g('lin.bo_sot_dung'))}",
        "HAN4": f"gia bo ti le odds nhan dung {f(g('npo.gia_hab_dung'), 3)} so voi 0,677",
        "HAN5": "ti so be rong nhan dung " + " / ".join(f(x, 3) for x in w),
        "HAN6": "gia nhan dung " + " / ".join(f(x, 3) for x in c),
        "HAN7": f"Pearson nhan dung {f(g('hinh5.r'), 3)} (cu {f(g('hinh5.r_cu'), 3)})",
        "HAN8": f"gia trong so can bang nhan dung {f(g('hy_dung.gia_lop'), 3)}, tang cuong {f(g('tc.gia_hab_dung'), 3)}",
        "HAN9": f"gia trong so can bang {f(g('hy_cu.gia_lop'), 5)} -> {f(g('hy_dung.gia_lop'), 5)}; nguong 0,027 "
                "la so cu lam tron nen theo quy tac dem 32 cham truot (theo chu thi dat)",
        "HAN10": f"gia gop cheo dong cong trong so nhan dung {f(g('hy_dung.gia_dong'), 3)} so voi 0,237",
    }
    rows = [dict(round="HAN", pred_id=k, night=91, confidence=tin[k], outcome=kq[k], prereg_file=PRE,
                 outcome_source=SRC, note=ghi[k]) for k in sorted(kq, key=lambda s: int(s[3:]))]
    pd.DataFrame(rows).to_csv(OUT / "ledger_rows.csv", index=False)
    print(pd.DataFrame(rows)[["pred_id", "confidence", "outcome", "note"]].to_string())


if __name__ == "__main__":
    main()
