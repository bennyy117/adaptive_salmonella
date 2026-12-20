"""Bo sung A9: giu lai tung serovar trong 9 serovar, mot nguon chu giai.

  .venv-string/bin/python code/gr1_reannot/run_a9.py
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
ARMS = {"full": dict(kind="full"), "masked": dict(kind="masked", p=0.5, copies=20),
        "masked_p75_c50": dict(kind="masked", p=0.75, copies=50)}


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    ext, inn = U.load_unified("amr")
    cols = sorted(set(ext.columns) | set(inn.columns))
    Xu = pd.concat([ext.reindex(columns=cols, fill_value=0),
                    inn.reindex(columns=cols, fill_value=0)])
    assert not Xu.index.duplicated().any()
    lab = pd.concat([labels.loc[ext.index, CO.PRIMARY], lab_int.loc[inn.index, CO.PRIMARY]])
    ser = pd.concat([serovar.loc[ext.index],
                     pd.Series("Typhimurium", index=inn.index)])
    clean = pd.concat([broth.reindex(ext.index)[CO.PRIMARY],
                       lab_int.loc[inn.index, CO.PRIMARY]])
    cells = CO.eligible_cells(lab, ser, CO.PRIMARY)
    print(f"{len(Xu)} bo gen, {ser.nunique()} serovar, {len(cells)} o du luc")
    rows, pooled = [], []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = lab[drug]
        te = y.index[y.notna() & (ser == cell.serovar)]
        tr = y.index[y.notna() & (ser != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        Xtr, ytr, Xte = Xu.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int), \
            Xu.loc[te].to_numpy()
        scores = {"rule": Xte[:, cm].max(axis=1).astype(float)}
        for name, kw in ARMS.items():
            model, sel = A.fit(Xtr=Xtr, ytr=ytr, causal_mask=cm, **kw)
            scores[name] = A.proba(model, sel, Xte)
        for name, sc in scores.items():
            rows.append(dict(drug=drug, serovar=cell.serovar, arm=name, n_pos=int(truth.sum()),
                             **A.rates(truth, sc)))
            pooled.append(pd.DataFrame(dict(key=te, drug=drug, arm=name, score=sc)))
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "a9_nine_serovar.csv", index=False)
    mean = res.groupby("arm")[["ap", "vme", "me"]].mean()
    print("\n===== moi nhan, trung binh cac o =====")
    print(mean.round(4).to_string())
    print(res.pivot_table(index="drug", columns="arm", values="vme").round(4).to_string())
    print(res.pivot_table(index="serovar", columns="arm", values="vme").round(4).to_string())
    pooled = pd.concat(pooled)
    rows = []
    for (drug, arm), sub in pooled.groupby(["drug", "arm"]):
        t = clean.loc[sub.key, drug]
        keep = t.notna().to_numpy()
        truth = t.to_numpy()[keep].astype(int)
        rows.append(dict(drug=drug, arm=arm, n=int(keep.sum()), n_pos=int(truth.sum()),
                         **A.rates(truth, sub.score.to_numpy()[keep])))
    cl = pd.DataFrame(rows)
    cl.to_csv(OUT / "a9_clean_labels.csv", index=False)
    cmn = cl.groupby("arm")[["ap", "vme", "me"]].mean()
    print("\n===== nhan sach, gom theo thuoc =====")
    print(cmn.round(4).to_string())
    for m in ("vme", "me", "ap"):
        print(m)
        print(cl.pivot(index="drug", columns="arm", values=m).round(4).to_string())
    print(cl[cl.arm == "rule"][["drug", "n", "n_pos"]].to_string(index=False))

    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))
    d1 = mean.loc["full", "vme"] - mean.loc["masked", "vme"]
    judge("A9.1", d1, d1 >= 0.02, ">= 0.02")
    d2 = mean.loc["masked", "vme"] - mean.loc["rule", "vme"]
    judge("A9.2", d2, abs(d2) <= 0.015, "|x| <= 0.015")
    d3a = mean.loc["masked", "ap"] - mean.loc["rule", "ap"]
    d3b = mean.loc["full", "ap"] - mean.loc["masked", "ap"]
    judge("A9.3_hon_luat", d3a, d3a >= 0.02, ">= 0.02")
    judge("A9.3_kem_du_ho", d3b, d3b <= 0.01, "<= 0.01")
    judge("A9.4_luat", cmn.loc["rule", "vme"], cmn.loc["rule", "vme"] <= 0.05, "<= 0.05")
    judge("A9.4_che", cmn.loc["masked", "vme"], cmn.loc["masked", "vme"] <= 0.06, "<= 0.06")
    w = cl.pivot(index="drug", columns="arm", values="vme")
    gain = (w["rule"] - w["masked"]).max()
    judge("A9.5", gain, gain <= 0.02, "khong thuoc nao che cot thap hon luat qua 0.02")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A9.csv", index=False)
    print("\n===== phan xu A9 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
