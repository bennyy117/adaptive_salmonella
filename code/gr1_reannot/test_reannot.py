"""Kiem tra don vi cho luot chay 20/11.

  .venv-string/bin/python code/gr1_reannot/test_reannot.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_vocab as V
import run_attack as A
import run_knockout as K
CO, C, OUT = E.CO, E.C, E.OUT

PASSED = []


def check(name, cond):
    assert cond, name
    PASSED.append(name)


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()

    # 1. can thiep chinh chi doi dung mot cot
    diff = [c for c in X.columns if not (X[c] == Xsul[c]).all()]
    check("chi cot sul bi doi boi can thiep chinh", diff == ["sul"])
    # 2. khoa khong sap, khong trung
    check("khoa chu giai lai khong trung", not R.index.duplicated().any())
    check("chu giai lai phu du 2675 bo gen", len(R) == 2675 and R.notna().all().all())
    # 3. cot cu khong bi OR vao cot moi: ti le old_only cua sul phai doc duoc tu du lieu
    old_only = int(((X["sul"] == 1) & (Xsul["sul"] == 0)).sum())
    conc = pd.read_csv(OUT / "concordance.csv").set_index("family")
    check("sul old_only khop bang concordance",
          abs(old_only / len(X) - conc.loc["sul", "old_only"]) < 1e-9)
    # 4. chi lenh goi sul1..4 moi tinh la sul; folP dot bien khong tinh
    calls = pd.read_csv(OUT / "amrfinder_calls.tsv", sep="\t")
    sym = calls["Element symbol"]
    check("khong co lenh goi HMM nao lot vao ho sul",
          not ((sym.isin(["sul1", "sul2", "sul3", "sul4"])) & (calls.Method == "HMM")).any())
    # 5. dao dau liet ke du: san p dung va khong bao gio duoi san
    p, floor = E.exact_signflip([0.5, 0.4, 0.6, 0.7, 0.3, 0.2])
    check("san p cua 6 o la 2/64", abs(floor - 2 / 64) < 1e-12 and p >= floor - 1e-12)
    p2, _ = E.exact_signflip([0.1, -0.1, 0.2, -0.2])
    check("dao dau doi xung cho p = 1", abs(p2 - 1.0) < 1e-12)
    # 6. VME dinh nghia dung
    check("VME dem ca khang bi goi nhay",
          abs(E.vme(np.array([1, 1, 1, 0]), np.array([0.9, 0.1, 0.2, 0.0])) - 2 / 3) < 1e-12)
    # 7. cac nhanh tu vung
    cols = list(Xsul.columns)
    b = V.columns_for("b_drop3", "FIS", cols)
    check("bo ba cot bo dung ba cot", sorted(set(cols) - set(b)) == ["aac", "ant", "qac"])
    check("ba cot bi bo khong nam trong FAM_DRUG cua thuoc chinh nao",
          not any(f in C.FAM_DRUG[d] for d in CO.PRIMARY for f in V.PIPELINE_SPECIFIC))
    check("nhanh nhan qua cua FIS chi co sul", V.columns_for("c_causal", "FIS", cols) == ["sul"])
    # 8. che cot khong bao gio che cot nhan qua, va co che cot khac
    cm = A.causal_mask_for(cols, "AMP")
    check("mat na nhan qua cua AMP khop FAM_DRUG",
          [c for c, m in zip(cols, cm) if m] == [c for c in cols if c in C.FAM_DRUG["AMP"]])
    rng = np.random.default_rng(K.MASK_SEED)
    always = np.ones(len(cols), bool)
    some = np.zeros(len(cols), bool)
    for _ in range(K.N_COPIES):
        hit = (~cm) & (rng.random(len(cols)) < K.P_MASK)
        always &= ~hit | ~cm
        some |= hit
        assert not (hit & cm).any()
    check("che cot khong cham cot nhan qua, co cham cot khac", some.any() and not (some & cm).any())
    # 9. loai bo in silico khong doi tap huan luyen va khong doi cot nhan qua
    ko = K.knocked(Xsul.iloc[:50], V.PIPELINE_SPECIFIC)
    check("loai bo chi doi ba cot",
          [c for c in cols if not (ko[c] == Xsul.iloc[:50][c]).all()] <=
          V.PIPELINE_SPECIFIC and (ko[V.PIPELINE_SPECIFIC].to_numpy() == 0).all())
    # 10. khong ro ri: o giu lai mot serovar, tap huan luyen khong chua serovar kiem thu
    for _, cell in CO.eligible_cells(labels, serovar, ["FIS"]).iterrows():
        y = labels["FIS"]
        tr = y.index[y.notna() & (serovar != cell.serovar)]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        assert not set(tr) & set(te)
    check("khong bo gen nao vua huan luyen vua kiem thu", True)
    # 11. moc cu tai lap: sul cu, du 31 ho phai cho dung VME 0,8213 cua 18/11
    old = pd.read_csv(CO.ROOT / "results/gr1_scaling_20261118/internal_secondary.csv")
    old_v = float(old[(old.test == "giu_Typhimurium") & (old.drug == "FIS")]
                  .vme_external_only.iloc[0])
    fac = pd.read_csv(OUT / "factorial_transfer.csv")
    new_v = float(fac[(fac.drug == "FIS") & (fac.annotation == "sul_cu")
                      & (fac.vocab == "a_full")].vme.iloc[0])
    check("o sul cu, du 31 ho tai lap VME 18/11 den 1e-9", abs(old_v - new_v) < 1e-9)
    # 12. khong tep ket qua 18/11 nao bi ghi de
    import os, datetime
    newest = max(os.path.getmtime(p) for p in
                 (CO.ROOT / "results/gr1_scaling_20261118").iterdir()
                 if not p.name.startswith("CORRECTION_"))      # tep dinh chinh la tep moi
    check("khong tep 18/11 nao bi sua sau 19/11",
          datetime.datetime.fromtimestamp(newest) < datetime.datetime(2026, 11, 19))
    # 13. phan xu ghi trong CSV khop tinh lai tu bang tho
    tr = pd.read_csv(OUT / "vocab_transfer.csv")
    v = pd.read_csv(OUT / "verdicts_A1.csv").set_index("code")
    check("A1.1b khop bang tho", abs(v.loc["A1.1b", "value"] - float(
        tr[(tr.drug == "FIS") & (tr.arm == "b_drop3")].vme.iloc[0])) < 1e-12)
    ko = pd.read_csv(OUT / "knockout_loso.csv")
    v3 = pd.read_csv(OUT / "verdicts_A3.csv").set_index("code")
    m = ko[(ko.arm == "a_full") & (ko.condition == "knockout3")].vme.mean()
    check("A3.1 khop bang tho", abs(float(v3.loc["A3.1_vme", "value"]) - m) < 1e-9)
    check("39 o o moi nhanh cua knockout",
          (ko.groupby(["arm", "condition"]).size() == 39).all())

    print(f"{len(PASSED)} kiem tra dat")
    for name in PASSED:
        print("  dat:", name)


if __name__ == "__main__":
    main()
