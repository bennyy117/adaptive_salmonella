"""Bo sung A16 (bu ca duong cho nhan sach) va A17 (loi ich xep hang cua cm tu dau).

  .venv-string/bin/python code/gr1_reannot/run_a16.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_attack as A
import run_a10 as T
import run_a12 as W
import run_a13 as S
CO, C, OUT = T.CO, T.C, T.OUT


def main():
    Xu, cols, lab, ser, clean = T.load()
    pools = {k: [] for k in ("cm_sach", "bal_sach", "cm", "rule", "luat_dem")}
    for drug, sv, tr, trc, te, cm in S.folds(lab, ser, clean, cols):
        Xte = Xu.loc[te].to_numpy()
        Xc, yc = Xu.loc[trc].to_numpy(), clean.loc[trc, drug].to_numpy().astype(int)
        m = W.fit_cm(Xc, yc, cm)
        pools["cm_sach"].append((drug, te, m.predict_proba(T.collapsed(Xte, cm))[:, 1]))
        m, sel = A.fit("balanced", Xc, yc, cm)
        pools["bal_sach"].append((drug, te, A.proba(m, sel, Xte)))
        m = W.fit_cm(Xu.loc[tr].to_numpy(), lab.loc[tr, drug].to_numpy().astype(int), cm)
        pools["cm"].append((drug, te, m.predict_proba(T.collapsed(Xte, cm))[:, 1]))
        rule = Xte[:, cm].max(axis=1).astype(float)
        pools["rule"].append((drug, te, rule))
        pools["luat_dem"].append((drug, te, rule + 0.001 * Xte[:, ~cm].sum(axis=1)))
    tabs = {k: S.clean_table(p, clean) for k, p in pools.items()}
    out = pd.concat({k: t for k, t in tabs.items()}, names=["arm"]).reset_index()
    out.to_csv(OUT / "a16_clean.csv", index=False)
    mean = out.groupby("arm")[["vme", "me", "ap"]].mean()
    print(mean.round(4).to_string())
    for m_ in ("vme", "ap"):
        print(m_)
        print(out.pivot(index="drug", columns="arm", values=m_).round(4).to_string())

    pc = {k: S.pooled_clean(p, clean) for k, p in pools.items()}
    rows = []
    for drug in pc["cm"]:
        truth, s = pc["cm"][drug]
        _, r = pc["rule"][drug]
        for name, sel in (("luat_am", r == 0), ("luat_duong", r == 1)):
            t = truth[sel]
            ok = t.sum() >= 5 and (1 - t).sum() >= 5
            rows.append(dict(drug=drug, stratum=name, n=int(sel.sum()), n_R=int(t.sum()),
                             auc=roc_auc_score(t, s[sel]) if ok else np.nan))
    st = pd.DataFrame(rows)
    st.to_csv(OUT / "a17_strata.csv", index=False)
    print(st.round(4).to_string(index=False))
    sm = st.groupby("stratum").auc.mean()

    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))
    judge("A16.1", mean.loc["cm_sach", "vme"], mean.loc["cm_sach", "vme"] <= 0.060, "<= 0.060")
    judge("A16.2", mean.loc["bal_sach", "vme"], mean.loc["bal_sach", "vme"] <= 0.090, "<= 0.090")
    judge("A16.2_me_du_doan", mean.loc["bal_sach", "me"], mean.loc["bal_sach", "me"] >= 0.0042,
          ">= 0.0042 (du doan)")
    judge("A17.1", sm["luat_am"], sm["luat_am"] >= 0.65, ">= 0.65")
    judge("A17.2", sm["luat_duong"], sm["luat_duong"] >= 0.60, ">= 0.60")
    d = mean.loc["luat_dem", "ap"] - mean.loc["cm", "ap"]
    judge("A17.3", d, d >= -0.003, "luat_dem - cm >= -0.003 (<-0.006: hoc co gia tri)")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A16_A17.csv", index=False)
    print("\n===== phan xu A16, A17 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
