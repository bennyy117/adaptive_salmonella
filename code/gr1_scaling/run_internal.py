"""Muc 6 cua ke hoach: cohort noi bo lam serovar thu 9, va chieu nguoc lai.

Moi con so o day di kem canh bao: Typhimurium noi bo dung pipeline chu giai NARMS
con 8 serovar ngoai dung NDARO, nen "them Typhimurium" lan voi "them mot pipeline
khac". Day khong phai phep do ve serovar.

  .venv-string/bin/python code/gr1_scaling/run_internal.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
import canon as C
from run_scaling import fit_predict, score

OUT = CO.OUT
DRUGS = CO.PRIMARY


def main():
    X, labels, serovar = CO.load("family")
    determ_int, lab_int = CO.load_internal()
    XI = C.to_family_matrix(determ_int, vocab=list(X.columns))
    print(f"noi bo {len(XI)} bo gen, {int(XI.to_numpy().sum())} o duong, "
          f"trung binh {XI.to_numpy().sum(axis=1).mean():.2f} ho moi bo gen")
    print(f"ngoai {len(X)} bo gen, trung binh "
          f"{X.to_numpy().sum(axis=1).mean():.2f} ho moi bo gen")

    rows = []
    # ---- (a) them Typhimurium vao tap cho, giu lai tung serovar ngoai ----
    for _, cell in CO.eligible_cells(labels, serovar, DRUGS).iterrows():
        drug, held = cell.drug, cell.serovar
        y = labels[drug]
        te = y.index[y.notna() & (serovar == held)]
        tr = y.index[y.notna() & (serovar != held)]
        yte = y.loc[te].to_numpy().astype(int)
        Xte = X.loc[te].to_numpy()
        yi = lab_int[drug].dropna()
        base = score(yte, fit_predict(X.loc[tr].to_numpy(),
                                      y.loc[tr].to_numpy().astype(int), Xte))
        Xplus = np.vstack([X.loc[tr].to_numpy(), XI.loc[yi.index].to_numpy()])
        yplus = np.concatenate([y.loc[tr].to_numpy().astype(int),
                                yi.to_numpy().astype(int)])
        plus = score(yte, fit_predict(Xplus, yplus, Xte))
        rows.append(dict(test="them_Typhimurium", drug=drug, held=held, n_test=len(yte),
                         n_pos=int(yte.sum()), n_train=len(tr), n_train_plus=len(yplus),
                         ap_external_only=base["ap"], ap_plus_typh=plus["ap"],
                         delta=plus["ap"] - base["ap"],
                         vme_external_only=base["vme"], vme_plus_typh=plus["vme"]))

    # ---- (b) chieu nguoc: giu lai Typhimurium, huan luyen tren 8 serovar ngoai ----
    for drug in DRUGS:
        yi = lab_int[drug].dropna()
        if (yi == 1).sum() < CO.MIN_POS or (yi == 0).sum() < CO.MIN_NEG:
            continue
        y = labels[drug]
        tr = y.index[y.notna()]
        yte = yi.to_numpy().astype(int)
        Xte = XI.loc[yi.index].to_numpy()
        out = score(yte, fit_predict(X.loc[tr].to_numpy(),
                                     y.loc[tr].to_numpy().astype(int), Xte))
        fams = [f for f in C.FAM_DRUG.get(drug, []) if f in XI.columns]
        rule = score(yte, XI.loc[yi.index, fams].to_numpy().max(axis=1).astype(float))
        prob = np.zeros(len(yte))
        for a, b in StratifiedKFold(5, shuffle=True, random_state=0).split(Xte, yte):
            prob[b] = fit_predict(Xte[a], yte[a], Xte[b])
        ceil = score(yte, prob)
        rows.append(dict(test="giu_Typhimurium", drug=drug, held="Typhimurium",
                         n_test=len(yte), n_pos=int(yte.sum()), n_train=len(tr),
                         n_train_plus=len(tr), ap_external_only=out["ap"],
                         ap_plus_typh=np.nan, delta=np.nan,
                         vme_external_only=out["vme"], vme_plus_typh=np.nan,
                         ap_rule=rule["ap"], ap_ceiling=ceil["ap"],
                         f1_transfer=out["f1"], f1_rule=rule["f1"], f1_ceiling=ceil["f1"],
                         vme_rule=rule["vme"], vme_ceiling=ceil["vme"]))

    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "internal_secondary.csv", index=False)
    add = frame[frame.test == "them_Typhimurium"]
    rev = frame[frame.test == "giu_Typhimurium"]
    print(f"\n===== (a) them Typhimurium vao tap cho, {len(add)} o =====")
    print(f"AP chi serovar ngoai      {add.ap_external_only.mean():.4f}")
    print(f"AP co them Typhimurium    {add.ap_plus_typh.mean():.4f}")
    print(f"chenh trung binh          {add.delta.mean():+.4f}  "
          f"(am o {int((add.delta < 0).sum())}/{len(add)} o)")
    print(f"\nchenh theo thuoc:\n"
          f"{add.groupby('drug').delta.agg(['mean', 'min', 'max']).round(4).to_string()}")
    print(f"\n===== (b) giu lai Typhimurium, huan luyen tren 8 serovar ngoai =====")
    print(rev[["drug", "n_test", "n_pos", "ap_external_only", "ap_rule", "ap_ceiling",
               "f1_transfer", "f1_rule", "f1_ceiling", "vme_external_only",
               "vme_rule"]].round(4).to_string(index=False))
    print(f"\ntrung binh: chuyen vao {rev.ap_external_only.mean():.4f}, "
          f"luat {rev.ap_rule.mean():.4f}, tran trong cohort {rev.ap_ceiling.mean():.4f}")


if __name__ == "__main__":
    main()
