"""Dot HAI: ghi ledger_rows.csv tu ket qua cham (hai_so_bao_cao.json) va do tin trong chot truoc.

  /c/Python313/python.exe code/gr1_mic/hai_so_cai.py
"""
from pathlib import Path
import json
import re

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_gcn_thu_tu_20270221"
PRE = "results/mic_gcn_thu_tu_20270221/PREREGISTRATION_HAI.md"
SRC = "results/mic_gcn_thu_tu_20270221/cham_hai.txt"


def f(x, d=4):
    return f"{x:.{d}f}".replace(".", ",") if x is not None else "khong xac dinh"


def main():
    S = json.loads((OUT / "hai_so_bao_cao.json").read_text(encoding="utf-8"))
    kq = S["ket_qua"]
    pre = (OUT / "PREREGISTRATION_HAI.md").read_text(encoding="utf-8")
    tin = {m.group(1): m.group(2) for m in re.finditer(r"\*\*(HAI\d+)\*\* \(tin (\d+)\)", pre)}
    g = lambda k: S.get(k)                                          # noqa: E731
    ghi = {
        "HAI1": f"gcn nang log hop ly giu lai tren {g('gcn.dem_ll')} / {g('gcn.so_thuoc')} thuoc "
                f"(can 6 de la manh hon); trung binh {f(g('gcn.ll_tb_lin'))} -> {f(g('gcn.ll_tb'))}",
        "HAI2": f"mlp nang log hop ly giu lai tren {g('mlp.dem_ll')} / {g('mlp.so_thuoc')} thuoc; "
                f"trung binh {f(g('mlp.ll_tb_lin'))} -> {f(g('mlp.ll_tb'))}",
        "HAI3": f"gcn hon do thi xao giu bac tren {g('gcn_xao.dem')} / {g('gcn_xao.so_thuoc')} thuoc, "
                f"chenh trung binh {f(g('gcn_xao.chenh_tb'))}",
        "HAI4": f"do thi rong hon gcn tren {g('gcn_don.so_thuoc') - g('gcn_don.dem')} / "
                f"{g('gcn_don.so_thuoc')} thuoc, chenh gcn tru don {f(g('gcn_don.chenh_tb'))}",
        "HAI5": f"do dong thuan gop gcn {f(g('gcn.ea_gop'))} so voi tuyen tinh {f(g('gcn.ea_gop_lin'))}",
        "HAI6": f"ti so be rong P1 cua gcn {f(g('gcn.ti_so_rong'), 3)}",
        "HAI7": f"do phu P2 cua gcn cach tuyen tinh khong qua 0,03 tren {g('HAI7_sat')} / "
                f"{g('HAI7_so_thuoc')} thuoc",
        "HAI8": f"bo sot gop P1 doi {f(g('gcn.d_bo_sot'))}; gia moi don vi {f(g('gcn.gia'), 3)}, "
                f"duong Hinh 5 du bao {f(g('gcn.hinh5_du_bao'), 3)}",
        "HAI9": f"bo sot gop P1 {f(g('gcn.bo_sot_lin'))} -> {f(g('gcn.bo_sot'))}",
        "HAI10": f"tuong quan hang loi theo o gcn voi tang cuong {f(g('gcn.so_B.rho_loi'), 3)}",
    }
    rows = [dict(round="HAI", pred_id=k, night=91, confidence=tin[k], outcome=kq[k], prereg_file=PRE,
                 outcome_source=SRC, note=ghi[k]) for k in sorted(kq, key=lambda s: int(s[3:]))]
    pd.DataFrame(rows).to_csv(OUT / "ledger_rows.csv", index=False)
    print(pd.DataFrame(rows)[["pred_id", "confidence", "outcome", "note"]].to_string())


if __name__ == "__main__":
    main()
