"""Mo hai cho con hong sau A9 (tham do, khong chot truoc): Infantis va AMP nhan sach.

  .venv-string/bin/python code/gr1_reannot/diagnose_a9.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_attack as A
import run_unified as U
CO, C, OUT = E.CO, E.C, E.OUT


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    ext, inn = U.load_unified("amr")
    cols = sorted(set(ext.columns) | set(inn.columns))
    Xu = pd.concat([ext.reindex(columns=cols, fill_value=0),
                    inn.reindex(columns=cols, fill_value=0)])
    lab = pd.concat([labels.loc[ext.index, CO.PRIMARY], lab_int.loc[inn.index, CO.PRIMARY]])
    ser = pd.concat([serovar.loc[ext.index], pd.Series("Typhimurium", index=inn.index)])
    clean = pd.concat([broth.reindex(ext.index)[CO.PRIMARY], lab_int.loc[inn.index, CO.PRIMARY]])
    raw = pd.read_csv(OUT / "unified_raw_calls.csv", dtype=str, keep_default_na=False)
    geno = raw.set_index("key").AMR_genotypes
    prof = lambda ids: Xu.loc[ids].apply(lambda r: "+".join(c for c in cols if r[c]) or "(rong)",
                                         axis=1)
    rows = []
    print("===== Infantis, moi nhan: luat va LR du ho, theo thuoc =====")
    for drug in CO.PRIMARY:
        y = lab[drug]
        te = y.index[y.notna() & (ser == "Infantis")]
        tr = y.index[y.notna() & (ser != "Infantis")]
        truth = y.loc[te].to_numpy().astype(int)
        if truth.sum() < 10:
            continue
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        rule = Xu.loc[te].to_numpy()[:, cm].max(axis=1)
        model, sel = A.fit("full", Xu.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int), cm)
        prob = A.proba(model, sel, Xu.loc[te].to_numpy())
        R_ids = te[truth == 1]
        miss_rule = te[(truth == 1) & (rule == 0)]
        miss_model = te[(truth == 1) & (prob < 0.5)]
        cb = clean.loc[R_ids, drug]
        rows.append(dict(drug=drug, n_R=len(R_ids), miss_rule=len(miss_rule),
                         miss_model=len(miss_model), model_only=len(set(miss_model) - set(miss_rule)),
                         n_R_broth=int((cb == 1).sum()),
                         miss_rule_broth=int((clean.loc[miss_rule, drug] == 1).sum()),
                         miss_rule_not_broth=int(clean.loc[miss_rule, drug].isna().sum())))
        only = sorted(set(miss_model) - set(miss_rule))
        if len(only) >= 5:
            w = pd.Series(model.coef_[0], index=cols)
            print(f"{drug}: {len(only)} ca chi mo hinh bo sot; ho so:",
                  prof(only).value_counts().head(3).to_dict())
            print("   chan", round(float(model.intercept_[0]), 2),
                  {c: round(float(w[c]), 2) for c in cols if abs(w[c]) > 1.0})
        if len(miss_rule) >= 5:
            print(f"{drug}: {len(miss_rule)} ca luat bo sot; ho so:",
                  prof(miss_rule).value_counts().head(3).to_dict())
    inf = pd.DataFrame(rows)
    inf.to_csv(OUT / "a9_diag_infantis.csv", index=False)
    print(inf.to_string(index=False))

    print("\n===== AMP nhan sach: ca khang ma luat bo sot =====")
    y = clean["AMP"]
    Rids = y.index[y == 1]
    cm = np.array([c in C.FAM_DRUG["AMP"] for c in cols])
    carrier = Xu.loc[Rids].to_numpy()[:, cm].max(axis=1)
    miss = Rids[carrier == 0]
    print(f"{len(miss)}/{len(Rids)}; theo serovar {ser.loc[miss].value_counts().to_dict()}")
    print(prof(miss).value_counts().head(6).to_dict())
    print("kieu gen tho cua NCBI:", geno.reindex(miss).value_counts().head(6).to_dict())
    hit = Rids[carrier == 1]
    alone = {}
    for fam in [c for c in cols if c in C.FAM_DRUG["AMP"]]:
        ids = Xu.index[(Xu[fam] == 1) & (Xu.loc[:, cm].sum(axis=1) == 1)]
        yy = clean.loc[ids, "AMP"].dropna()
        if len(yy) >= 5:
            alone[fam] = (len(yy), round(float(yy.mean()), 3))
    print("ho nhan qua AMP dung mot minh -> (n nhan sach, ti le khang):", alone)
    pd.DataFrame(dict(key=miss, serovar=ser.loc[miss].to_numpy(),
                      genotype=geno.reindex(miss).to_numpy())).to_csv(
        OUT / "a9_diag_amp_missed.csv", index=False)


if __name__ == "__main__":
    main()
