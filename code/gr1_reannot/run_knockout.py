"""Bo sung A3: loai bo in silico, ban do do gion, che cot khi huan luyen, duong cong VME.

  .venv-string/bin/python code/gr1_reannot/run_knockout.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
import run_vocab as V
CO, C, OUT = E.CO, E.C, E.OUT
from run_scaling import fit_predict, score, draw, ARM_B_N, SEEDS

N_COPIES, P_MASK, MASK_SEED = 20, 0.5, 20261120


def fit_masked(Xtr, ytr, cols, drug, seed=MASK_SEED):
    """LR tren ban goc cong N_COPIES ban sao, moi ban sao che ngau nhien cot khong nhan qua."""
    rng = np.random.default_rng(seed)
    causal = set(C.FAM_DRUG[drug])
    free = np.array([c not in causal for c in cols])
    blocks, ys = [Xtr], [ytr]
    for _ in range(N_COPIES):
        keep = np.ones(len(cols), dtype=Xtr.dtype)
        keep[free & (rng.random(len(cols)) < P_MASK)] = 0
        blocks.append(Xtr * keep)
        ys.append(ytr)
    model = LogisticRegression(C=1.0, max_iter=3000)
    model.fit(np.vstack(blocks), np.concatenate(ys))
    return model


def predict(arm, Xtr_frame, ytr, Xte_frame, drug):
    """Tra ve (prob, cols). arm thuoc a_full, c_causal, d_masked."""
    cols = V.columns_for("c_causal" if arm == "c_causal" else "a_full", drug,
                         Xtr_frame.columns)
    Xtr, Xte = Xtr_frame[cols].to_numpy(), Xte_frame[cols].to_numpy()
    if arm == "d_masked":
        model = fit_masked(Xtr, ytr, cols, drug)
        return model.predict_proba(Xte)[:, 1], cols
    return fit_predict(Xtr, ytr, Xte), cols


def knocked(frame, fams):
    out = frame.copy()
    for f in fams:
        if f in out.columns:
            out[f] = 0
    return out


def main():
    rng = np.random.default_rng(20261122)
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    arms = ["a_full", "c_causal", "d_masked"]
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    verdict = []

    def judge(code, value, ok, rule):
        verdict.append(dict(code=code, value=value, passed=bool(ok), rule=rule))

    # ---- A3.1, A3.3a/b/d: ben trong cohort ngoai ----
    rows, frag = [], []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = labels[drug]
        te = y.index[y.notna() & (serovar == cell.serovar)]
        tr = y.index[y.notna() & (serovar != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        ytr = y.loc[tr].to_numpy().astype(int)
        Xte_ko = knocked(Xsul.loc[te], V.PIPELINE_SPECIFIC)
        for arm in arms:
            cols = V.columns_for("c_causal" if arm == "c_causal" else "a_full", drug,
                                 Xsul.columns)
            if arm == "d_masked":
                model = fit_masked(Xsul.loc[tr, cols].to_numpy(), ytr, cols, drug)
            else:
                model = LogisticRegression(C=1.0, max_iter=2000).fit(
                    Xsul.loc[tr, cols].to_numpy(), ytr)
            for cond, frame in (("clean", Xsul.loc[te]), ("knockout3", Xte_ko)):
                prob = model.predict_proba(frame[cols].to_numpy())[:, 1]
                rows.append(dict(drug=drug, serovar=cell.serovar, arm=arm, condition=cond,
                                 **score(truth, prob)))
            if arm in ("a_full", "d_masked"):
                base = E.vme(truth, model.predict_proba(Xsul.loc[te, cols].to_numpy())[:, 1])
                for fam in cols:
                    if fam in C.FAM_DRUG[drug]:
                        continue
                    prob = model.predict_proba(
                        knocked(Xsul.loc[te], [fam])[cols].to_numpy())[:, 1]
                    frag.append(dict(drug=drug, serovar=cell.serovar, arm=arm, family=fam,
                                     d_vme=E.vme(truth, prob) - base))
    ko = pd.DataFrame(rows)
    ko.to_csv(OUT / "knockout_loso.csv", index=False)
    mean = ko.groupby(["arm", "condition"])[["ap", "f1", "vme"]].mean()
    print("===== A3.1 / A3.3 ben trong cohort ngoai, 39 o =====")
    print(mean.round(4).to_string())
    print(ko[ko.arm == "a_full"].groupby(["drug", "condition"]).vme.mean().unstack().round(4))
    g = lambda a, c, m: float(mean.loc[(a, c), m])
    judge("A3.1_vme", g("a_full", "knockout3", "vme"), g("a_full", "knockout3", "vme") >= 0.25,
          ">= 0.25")
    dap = abs(g("a_full", "knockout3", "ap") - g("a_full", "clean", "ap"))
    judge("A3.1_ap", dap, dap < 0.03, "< 0.03")
    wide = ko[ko.condition == "clean"].pivot(index=["drug", "serovar"], columns="arm",
                                              values="ap")
    da = float((wide.a_full - wide.d_masked).mean())
    judge("A3.3a", da, da < 0.015, "< 0.015")
    judge("A3.3b", g("d_masked", "knockout3", "vme"), g("d_masked", "knockout3", "vme") <= 0.16,
          "<= 0.16")
    dd = float((wide.d_masked - wide.c_causal).mean())
    judge("A3.3d", dd, dd >= 0.03, ">= 0.03")
    for name, d in (("a_full - d_masked", wide.a_full - wide.d_masked),
                    ("d_masked - c_causal", wide.d_masked - wide.c_causal)):
        d = d.to_numpy()
        sign = rng.choice([1, -1], size=(20000, len(d)))
        p = float((np.abs((sign * d).mean(axis=1)) >= abs(d.mean()) - 1e-12).mean())
        print(f"AP {name} = {d.mean():+.4f}, dao dau p {p:.4f}")

    frag = pd.DataFrame(frag)
    fm = frag.groupby(["arm", "drug", "family"]).d_vme.mean().reset_index()
    fm.to_csv(OUT / "fragility_map.csv", index=False)
    print("\n===== A3.2 ban do do gion, du 31 ho: ba ho lam VME tang nhieu nhat =====")
    top_is_ant = 0
    for drug in CO.PRIMARY:
        sub = fm[(fm.arm == "a_full") & (fm.drug == drug)].sort_values("d_vme",
                                                                       ascending=False)
        top_is_ant += int(sub.family.iloc[0] == "ant")
        print(drug, "; ".join(f"{r.family} {r.d_vme:+.4f}" for r in sub.head(3).itertuples()))
    judge("A3.2", top_is_ant, top_is_ant >= 4, ">= 4 thuoc co ant dung dau")
    print("che cot, cung ban do, gia tri lon nhat moi thuoc:")
    print(fm[fm.arm == "d_masked"].groupby("drug").d_vme.max().round(4).to_string())

    # ---- A3.3c: chuyen that vao Typhimurium ----
    tr_rows = []
    for drug in CO.PRIMARY:
        y, yi = labels[drug].dropna(), lab_int[drug].dropna()
        truth = yi.to_numpy().astype(int)
        for arm in arms:
            prob, cols = predict(arm, Xsul.loc[y.index], y.to_numpy().astype(int),
                                 XI.loc[yi.index], drug)
            lo, hi = E.boot_ci(truth, prob, E.vme, rng)
            tr_rows.append(dict(drug=drug, arm=arm, **score(truth, prob), vme_lo=lo,
                                vme_hi=hi))
    tr = pd.DataFrame(tr_rows)
    tr.to_csv(OUT / "masked_transfer.csv", index=False)
    print("\n===== A3.3c chuyen vao Typhimurium =====")
    print(tr.pivot(index="drug", columns="arm", values="vme").round(4).to_string())
    print(tr.pivot(index="drug", columns="arm", values="ap").round(4).to_string())
    tm = tr.groupby("arm")[["ap", "f1", "vme"]].mean()
    print(tm.round(4))
    judge("A3.3c", float(tm.loc["d_masked", "vme"]), tm.loc["d_masked", "vme"] <= 0.08,
          "<= 0.08")

    # ---- A3.4: duong cong VME theo so bo gen, nhanh B ----
    curve = []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y_all = labels[drug]
        keep = y_all.notna()
        te = y_all.index[keep & (serovar == cell.serovar)]
        pool = y_all.index[keep & (serovar != cell.serovar)]
        truth = y_all.loc[te].to_numpy().astype(int)
        pool_ser = serovar.loc[pool]
        donors = sorted(pool_ser.unique())
        for seed in SEEDS:
            r = np.random.default_rng(seed)
            for N in ARM_B_N:
                quota = len(pool) if N is None else max(N // len(donors), 1)
                ids = draw(r, pool_ser, donors, quota)
                ytr = y_all.loc[ids].to_numpy().astype(int)
                for arm in arms:
                    base = dict(drug=drug, serovar=cell.serovar, seed=seed,
                                budget=("all" if N is None else N), arm=arm,
                                n_train=len(ids))
                    if len(np.unique(ytr)) < 2:
                        curve.append(dict(base, ap=np.nan, f1=np.nan, vme=np.nan))
                        continue
                    prob, _ = predict(arm, Xsul.loc[ids], ytr, Xsul.loc[te], drug)
                    curve.append(dict(base, **score(truth, prob)))
    curve = pd.DataFrame(curve)
    curve.to_csv(OUT / "vme_curve_arms.csv", index=False)
    cell_mean = curve.groupby(["arm", "budget", "drug", "serovar"])[["ap", "f1", "vme"]].mean()
    cm = cell_mean.groupby(["arm", "budget"]).mean()
    order = [175, 350, 700, 1400, "all"]
    print("\n===== A3.4 duong cong nhanh B, sul va =====")
    for metric in ("vme", "ap", "f1"):
        print(metric)
        print(cm[metric].unstack().reindex(columns=order).round(4).to_string())
    v175 = float(cm.loc[("c_causal", 175), "vme"])
    drop = v175 - float(cm.loc[("c_causal", "all"), "vme"])
    judge("A3.4_vme175", v175, v175 <= 0.20, "<= 0.20")
    judge("A3.4_giam", drop, drop <= 0.06, "<= 0.06")
    full_drop = float(cm.loc[("a_full", 175), "vme"] - cm.loc[("a_full", "all"), "vme"])
    print(f"muc giam VME 175 -> tat ca: du 31 ho {full_drop:.4f}, chi nhan qua {drop:.4f}")

    v = pd.DataFrame(verdict)
    v.to_csv(OUT / "verdicts_A3.csv", index=False)
    print("\n===== phan xu A3 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
