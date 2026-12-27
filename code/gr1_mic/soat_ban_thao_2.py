"""Kiem toan nhat quan toan bo Ban thao 2 (so lieu, bang, hinh, tu vung cam, so cai, gioi han tu).

Chay sau khi ghep ban nop:
  /usr/local/bin/python3.13 code/gr1_mic/soat_ban_thao_2.py
"""
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
B2 = ROOT / "results/ban_thao_2_mic"

ok_n = 0
fail_n = 0


def check(name, cond, detail=""):
    global ok_n, fail_n
    if cond:
        ok_n += 1
    else:
        fail_n += 1
        print(f"LECH {name}: {detail}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")

    # 1. Word limits on Abstract & Importance
    tt = (B2 / "TOM_TAT_BAI_EN.md").read_text(encoding="utf-8")
    ab = tt.split("## Abstract (limit 250 words)")[1].split("## Importance")[0].strip()
    im = tt.split("## Importance paragraph (150 words, limit 150)")[1].split("## Data statement")[0].strip()
    check("Abstract <= 250 words", len(ab.split()) <= 250, f"{len(ab.split())} words")
    check("Importance <= 150 words", len(im.split()) <= 150, f"{len(im.split())} words")

    # 2. Check stale / contradictory strings across submission files
    sub_files = [
        "TOM_TAT_BAI_EN.md", "KET_QUA_GON_EN.md", "BAN_LUAN_EN.md",
        "PHUONG_PHAP_EN.md", "HINH_BANG_EN.md", "THU_GUI_TOA_SOAN_EN.md",
        "BAN_NOP_GHEP_EN.md",
    ]
    # Hard banned strings (should NEVER appear in submission text under unified CLSI interval labels)
    hard_banned = [
        r"\b0\.323\b", r"\b32\.3\b", r"\b0\.331\b", r"\b0\.993\b",
        r"8\.7 times", r"\b0\.677\b", r"875 scored", r"after three attempts",
        r"The five drugs shown", r"five qualifying drugs", r"twelvefold",
        r"0\.712 times the width", r"0\.942 and 0\.999", r"0\.032 to 0\.140",
        r"all five drugs, to the last digit", r"identical on all five drugs",
        r"\b0\.128\b", r"\b0\.159\b", r"\b0\.780\b", r"\b2\.067\b",
        r"107 cells", r"\b0\.0401\b", r"\b0\.0285\b", r"factor of 16\.1",
        r"4\.103 against 0\.712", r"at the level of alleles, k-mers or sequence, remain untested",
    ]
    for fn in sub_files:
        txt = (B2 / fn).read_text(encoding="utf-8")
        for pat in hard_banned:
            m = re.findall(pat, txt)
            check(f"No stale '{pat}' in {fn}", len(m) == 0, f"found {m}")

    # 3. Verify BAN_NOP_GHEP_EN.md cites every Figure & Table and has all 9 sections in order
    ghep = (B2 / "BAN_NOP_GHEP_EN.md").read_text(encoding="utf-8")
    for ref in [f"Figure {i}" for i in range(1, 9)] + [f"Table {i}" for i in range(1, 4)]:
        check(f"BAN_NOP_GHEP cites {ref}", ref in ghep, "missing")
    secs = ["## Abstract", "## Importance", "## Introduction", "## Results", "## Discussion",
            "## Limitations", "## Materials and Methods", "## Data availability",
            "## Figure and table legends"]
    idxs = [ghep.find(s) for s in secs]
    check("BAN_NOP_GHEP 9 sections in order",
          all(i >= 0 for i in idxs) and idxs == sorted(idxs), f"idxs={idxs}")

    # 4. Verify Table 1 (bang_1.csv) matches HAM (CLSI interval label)
    B1 = pd.read_csv(B2 / "bang_1.csv").set_index("drug")
    HS = pd.read_csv(ROOT / "results/mic_nhan_dung_20270222/hs_theo_thuoc.csv", index_col=0)
    check("Table 1 sulfisoxazole resistant ~ 0.1451",
          abs(float(B1.loc["sulfisoxazole", "resistant"]) - 0.145140665) < 1e-5,
          B1.loc["sulfisoxazole", "resistant"])
    check("Table 1 sulfisoxazole missed_baseline matches HAM",
          abs(float(B1.loc["sulfisoxazole", "missed_baseline"]) - float(HS.loc["sulfisoxazole", "bo_sot_A"])) < 1e-9,
          "mismatch")
    check("Table 1 cefoxitin resistant ~ 0.0847",
          abs(float(B1.loc["cefoxitin", "resistant"]) - 0.084725537) < 1e-5,
          B1.loc["cefoxitin", "resistant"])
    check("Table 1 cefoxitin missed_baseline matches HAM",
          abs(float(B1.loc["cefoxitin", "missed_baseline"]) - float(HS.loc["cefoxitin", "bo_sot_A"])) < 1e-9,
          "mismatch")

    # 5. Verify Figure 1, 2, 4, 5A data CSVs match HAM & HAN
    F1 = pd.read_csv(B2 / "hinh_1_data.csv", index_col=0)
    check("Figure 1 has 6 drugs", len(F1) == 6, len(F1))
    check("Figure 1 includes sulfisoxazole", "sulfisoxazole" in F1.index, list(F1.index))
    F2 = pd.read_csv(B2 / "hinh_2_data.csv").set_index("nhanh")
    check("Figure 2 no fix == 0.2712", abs(float(F2.loc["no fix", "bo_sot"]) - 0.27117973) < 1e-5,
          F2.loc["no fix", "bo_sot"])
    F4 = pd.read_csv(B2 / "hinh_4_data.csv").set_index("nhanh")
    check("Figure 4 both == (0.9181, 0.0250)",
          abs(float(F4.loc["both", "do_phu"]) - 0.9181178) < 1e-5
          and abs(float(F4.loc["both", "bo_sot"]) - 0.02500517) < 1e-5,
          dict(F4.loc["both"]))
    F5 = pd.read_csv(B2 / "hinh_5_data.csv")
    F5A = F5[F5.bang == "A"].set_index("nhan")
    check("Figure 5A boosting cost == 0.2289",
          abs(float(F5A.loc["gradient boosting", "gia_moi_don_vi"]) - 0.22893359) < 1e-5,
          F5A.loc["gradient boosting", "gia_moi_don_vi"])

    # 6. Verify Ledger integrity
    SC = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
    dups = SC.duplicated(["round", "pred_id"]).sum()
    check("Ledger no duplicate (round, pred_id)", dups == 0, f"dups={dups}")
    T = SC[SC.outcome.isin(["dat", "truot"])].copy()
    T["conf"] = pd.to_numeric(T.confidence)
    T["ok"] = (T.outcome == "dat").astype(int)
    for lo, hi in [(0, 50), (50, 60), (60, 70), (70, 80), (80, 101)]:
        b = T[(T.conf >= lo) & (T.conf < hi)]
        if len(b):
            check(f"Ledger band [{lo},{hi}) calibrated (realised > stated)",
                  b.ok.mean() * 100 > b.conf.mean(),
                  f"realised={b.ok.mean()*100:.1f} vs stated={b.conf.mean():.1f}")
    n_real = len(T)
    n_fail = int((T.outcome == "truot").sum())
    check(f"PHUONG_PHAP mentions current ledger count ({n_real})",
          f"{n_real:,}" in (B2 / "PHUONG_PHAP_EN.md").read_text(encoding="utf-8")
          or str(n_real) in (B2 / "PHUONG_PHAP_EN.md").read_text(encoding="utf-8"),
          f"expected {n_real} in PHUONG_PHAP_EN.md")
    check(f"TOM_TAT_BAI mentions current ledger count ({n_real})",
          f"{n_real:,}" in tt or str(n_real) in tt,
          f"expected {n_real} in TOM_TAT_BAI_EN.md")

    # 7. Verify HAS and HAT key results are present and consistent in BAN_NOP_GHEP_EN.md
    import json
    has_j = json.loads((ROOT / "results/mic_nhan_dung_con_lai_20270223/has_so_bao_cao.json").read_text())
    hat_j = json.loads((ROOT / "results/mic_dac_trung_mo_rong_20270223/hat_so_bao_cao.json").read_text())
    check("HAS json n=135 cells", has_j["had"]["n"] == 135, has_j["had"]["n"])
    check("BAN_NOP_GHEP reports HAS 135 cells & 0.146/0.182/0.945/2.488",
          all(x in ghep for x in ["135 cells", "0.146", "0.182", "0.945", "2.488", "0.0357", "0.0276"]),
          "missing HAS number")
    check("BAN_NOP_GHEP reports HAS 6-drug Mondrian & sulfisoxazole censoring",
          "all six qualifying drugs" in ghep and "zero exact-reading resistant calibration points" in ghep,
          "missing HAS Mondrian detail")
    check("HAT gate G0 == 0 diffs",
          all(v == 0 for v in hat_j["g0"].values()), hat_j["g0"])
    check("BAN_NOP_GHEP reports HAT Section 13 key numbers",
          all(x in ghep for x in ["0.4603", "4.043", "0.075", "0.7108", "2.730", "0.6510", "B_w30"]),
          "missing HAT number")

    print(f"so phep kiem ban thao 2: {ok_n + fail_n} (dat {ok_n}, lech {fail_n})")
    print(f"so cai hien tai: {n_real} phep thu that, {n_fail} sai")
    print("TAT CA KHOP" if fail_n == 0 else "CO LECH")
    if fail_n:
        sys.exit(1)


if __name__ == "__main__":
    main()
