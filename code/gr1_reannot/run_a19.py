"""Bo sung A19: loi ich xep hang so voi luat pha hoa ngau nhien.

  .venv-string/bin/python code/gr1_reannot/run_a19.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_attack as A
import run_a10 as T
import run_a12 as W
import run_a13 as S
CO, C, OUT = T.CO, T.C, T.OUT
N_RND = 20


def ap_nn(truth, rule, rng, n=N_RND):
    return float(np.mean([A.rates(truth, rule + 0.001 * rng.random(len(rule)))["ap"]
                          for _ in range(n)]))


def main():
    Xu, cols, lab, ser, clean = T.load()
    rng = np.random.default_rng(20261121)
    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))

    # LOSO: mot lan huan luyen, dung cho ca moi nhan va nhan sach
    rows, pools = [], {"cm": [], "full": [], "rule": []}
    for drug, sv, tr, trc, te, cm in S.folds(lab, ser, clean, cols):
        Xtr, ytr = Xu.loc[tr].to_numpy(), lab.loc[tr, drug].to_numpy().astype(int)
        Xte, truth = Xu.loc[te].to_numpy(), lab.loc[te, drug].to_numpy().astype(int)
        m = W.fit_cm(Xtr, ytr, cm)
        f, sel = A.fit("full", Xtr, ytr, cm)
        sc = {"cm": m.predict_proba(T.collapsed(Xte, cm))[:, 1], "full": A.proba(f, sel, Xte),
              "rule": Xte[:, cm].max(axis=1).astype(float)}
        rows.append(dict(drug=drug, serovar=sv, cm=A.rates(truth, sc["cm"])["ap"],
                         full=A.rates(truth, sc["full"])["ap"],
                         rule=A.rates(truth, sc["rule"])["ap"],
                         luat_nn=ap_nn(truth, sc["rule"], rng)))
        for k in pools:
            pools[k].append((drug, te, sc[k]))
    lo = pd.DataFrame(rows)
    lo.to_csv(OUT / "a19_loso_all.csv", index=False)
    lm = lo[["cm", "full", "rule", "luat_nn"]].mean()
    print("LOSO moi nhan:", lm.round(4).to_dict())
    print(lo.groupby("drug")[["cm", "full", "rule", "luat_nn"]].mean().round(4).to_string())

    pc = {k: S.pooled_clean(p, clean) for k, p in pools.items()}
    base = {k: np.mean([A.rates(*pc[k][d])["ap"] for d in pc[k]]) for k in ("cm", "full")}
    base["luat_nn"] = np.mean([ap_nn(pc["rule"][d][0], pc["rule"][d][1], rng) for d in pc["rule"]])
    print("nhan sach:", {k: round(float(x), 4) for k, x in base.items()})
    dc, df = [], []
    for _ in range(2000):
        a, b = [], []
        for d in pc["cm"]:
            truth = pc["cm"][d][0]
            idx = rng.integers(0, len(truth), len(truth))
            if truth[idx].sum() == 0:
                continue
            nn = A.rates(truth[idx], pc["rule"][d][1][idx] + 0.001 * rng.random(len(idx)))["ap"]
            a.append(A.rates(truth[idx], pc["cm"][d][1][idx])["ap"] - nn)
            b.append(A.rates(truth[idx], pc["full"][d][1][idx])["ap"] - nn)
        dc.append(np.mean(a))
        df.append(np.mean(b))
    ci_c, ci_f = np.percentile(dc, [2.5, 97.5]), np.percentile(df, [2.5, 97.5])
    pd.DataFrame(dict(quantity=["ap_cm_minus_luat_nn", "ap_full_minus_luat_nn"],
                      point=[base["cm"] - base["luat_nn"], base["full"] - base["luat_nn"]],
                      lo=[ci_c[0], ci_f[0]], hi=[ci_c[1], ci_f[1]])
                 ).to_csv(OUT / "a19_bootstrap.csv", index=False)
    print("cm - luat_nn:", np.round(ci_c, 4), " full - luat_nn:", np.round(ci_f, 4))
    judge("A19.1_lo", ci_c[0], ci_c[0] <= 0 <= ci_c[1], "khoang chua 0")

    # chuyen cohort
    old = pd.read_csv(OUT / "a13_transfer.csv")
    ext, inn = ser.index[ser != "Typhimurium"], ser.index[ser == "Typhimurium"]
    rows = []
    for drug in CO.PRIMARY:
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        for name, y in (("vao", lab.loc[inn, drug].dropna()), ("ra", clean.loc[ext, drug].dropna())):
            rule = Xu.loc[y.index].to_numpy()[:, cm].max(axis=1).astype(float)
            rows.append(dict(direction=name, drug=drug,
                             luat_nn=ap_nn(y.to_numpy().astype(int), rule, rng)))
    tn = pd.DataFrame(rows)
    piv = old.pivot_table(index=["direction", "drug"], columns="arm", values="ap").reset_index()
    tn = tn.merge(piv, on=["direction", "drug"])
    tn.to_csv(OUT / "a19_transfer.csv", index=False)
    tm = tn.groupby("direction")[["luat_nn", "rule", "cm", "full"]].mean()
    print(tm.round(4).to_string())
    print(tn.round(4).to_string(index=False))
    d = tm.loc["vao", "cm"] - tm.loc["vao", "luat_nn"]
    judge("A19.2", d, d <= 0.008, "<= 0.008")
    d = tm.loc["ra", "cm"] - tm.loc["ra", "luat_nn"]
    judge("A19.3", d, d >= 0.015, ">= 0.015")
    d = lm["cm"] - lm["luat_nn"]
    judge("A19.4_cm", d, d >= 0.020, ">= 0.020")
    d = lm["full"] - lm["luat_nn"]
    judge("A19.4_full", d, d >= 0.025, ">= 0.025")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A19.csv", index=False)
    print("\n===== phan xu A19 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
