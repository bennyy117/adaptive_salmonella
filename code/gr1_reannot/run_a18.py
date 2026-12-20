"""Bo sung A18: tan cong 'luat cong phep dem'.

  .venv-string/bin/python code/gr1_reannot/run_a18.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_attack as A
import run_a10 as T
import run_a13 as S
CO, C, OUT = T.CO, T.C, T.OUT


def scores(X, cm, rng=None):
    rule = X[:, cm].max(axis=1).astype(float)
    cnt = X[:, ~cm].sum(axis=1)
    out = {"rule": rule, "luat_dem": rule + 0.001 * cnt,
           "dem_tang_am": rule + 0.001 * cnt * (rule == 0),
           "dem_tang_duong": rule + 0.001 * cnt * (rule == 1)}
    return out


def main():
    Xu, cols, lab, ser, clean = T.load()
    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))

    # A18.1: hai tap thu cua phep chuyen cohort
    old = pd.read_csv(OUT / "a13_transfer.csv")
    cm_ap = old[old.arm == "cm"].groupby("direction").ap.mean()
    ext, inn = ser.index[ser != "Typhimurium"], ser.index[ser == "Typhimurium"]
    rows = []
    for drug in CO.PRIMARY:
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        for name, y in (("vao", lab.loc[inn, drug].dropna()), ("ra", clean.loc[ext, drug].dropna())):
            for arm, sc in scores(Xu.loc[y.index].to_numpy(), cm).items():
                rows.append(dict(direction=name, drug=drug, arm=arm,
                                 **A.rates(y.to_numpy().astype(int), sc)))
    tr = pd.DataFrame(rows)
    tr.to_csv(OUT / "a18_transfer.csv", index=False)
    tm = tr.groupby(["direction", "arm"]).ap.mean()
    print(tm.round(4).to_string())
    print("cm:", cm_ap.round(4).to_dict())
    d = min(tm[(k, "luat_dem")] - cm_ap[k] for k in ("vao", "ra"))
    judge("A18.1_vao", tm[("vao", "luat_dem")] - cm_ap["vao"],
          tm[("vao", "luat_dem")] - cm_ap["vao"] >= -0.005, ">= -0.005")
    judge("A18.1_ra", tm[("ra", "luat_dem")] - cm_ap["ra"],
          tm[("ra", "luat_dem")] - cm_ap["ra"] >= -0.005, ">= -0.005")

    # A18.2: LOSO moi nhan; A18.3/4 nhan sach
    rows = []
    pools = {}
    rng = np.random.default_rng(20261121)
    for drug, sv, trn, trc, te, cm in S.folds(lab, ser, clean, cols):
        Xte = Xu.loc[te].to_numpy()
        truth = lab.loc[te, drug].to_numpy().astype(int)
        sc = scores(Xte, cm)
        for i in range(20):
            sc[f"ngau_nhien_{i}"] = sc["rule"] + 0.001 * rng.random(len(te))
        for arm, s in sc.items():
            if not arm.startswith("ngau"):
                rows.append(dict(drug=drug, serovar=sv, arm=arm, **A.rates(truth, s)))
            pools.setdefault(arm, []).append((drug, te, s))
    lo = pd.DataFrame(rows)
    lo.to_csv(OUT / "a18_loso.csv", index=False)
    lm = lo.groupby("arm").ap.mean()
    print(lm.round(4).to_string())
    judge("A18.2", lm["luat_dem"], lm["luat_dem"] >= 0.9309, ">= 0.9309")
    cl = {k: S.clean_table(p, clean).ap.mean() for k, p in pools.items()}
    rnd = np.array([cl[f"ngau_nhien_{i}"] for i in range(20)])
    out = pd.DataFrame([dict(arm=k, ap_clean=x) for k, x in cl.items()
                        if not k.startswith("ngau")]
                       + [dict(arm="ngau_nhien_tb", ap_clean=rnd.mean()),
                          dict(arm="ngau_nhien_min", ap_clean=rnd.min()),
                          dict(arm="ngau_nhien_max", ap_clean=rnd.max())])
    out.to_csv(OUT / "a18_tiebreak.csv", index=False)
    print(out.round(4).to_string(index=False))
    d = rnd.mean() - cl["rule"]
    judge("A18.3", d, d <= 0.003, "ngau nhien - luat <= 0.003")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A18.csv", index=False)
    print("\n===== phan xu A18 =====")
    print(v.round(4).to_string(index=False))
    w = lo.pivot_table(index="drug", columns="arm", values="ap")
    print(w.round(4).to_string())


if __name__ == "__main__":
    main()
