"""Bootstrap SAU KHI thay A17 (khong chot truoc): luat_dem so voi cm va voi luat.

  .venv-string/bin/python code/gr1_reannot/boot_a17.py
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


def main():
    Xu, cols, lab, ser, clean = T.load()
    pools = {k: [] for k in ("cm", "rule", "luat_dem")}
    for drug, sv, tr, trc, te, cm in S.folds(lab, ser, clean, cols):
        Xte = Xu.loc[te].to_numpy()
        m = W.fit_cm(Xu.loc[tr].to_numpy(), lab.loc[tr, drug].to_numpy().astype(int), cm)
        rule = Xte[:, cm].max(axis=1).astype(float)
        pools["cm"].append((drug, te, m.predict_proba(T.collapsed(Xte, cm))[:, 1]))
        pools["rule"].append((drug, te, rule))
        pools["luat_dem"].append((drug, te, rule + 0.001 * Xte[:, ~cm].sum(axis=1)))
    pc = {k: S.pooled_clean(p, clean) for k, p in pools.items()}
    rng = np.random.default_rng(20261121)
    d1, d2 = [], []
    for _ in range(2000):
        a, b = [], []
        for drug in pc["cm"]:
            truth = pc["cm"][drug][0]
            idx = rng.integers(0, len(truth), len(truth))
            if truth[idx].sum() == 0:
                continue
            ap = {k: A.rates(truth[idx], pc[k][drug][1][idx])["ap"] for k in pc}
            a.append(ap["luat_dem"] - ap["cm"])
            b.append(ap["luat_dem"] - ap["rule"])
        d1.append(np.mean(a))
        d2.append(np.mean(b))
    out = pd.DataFrame(dict(quantity=["ap_luat_dem_minus_cm", "ap_luat_dem_minus_rule"],
                            mean=[np.mean(d1), np.mean(d2)],
                            lo=[np.percentile(d1, 2.5), np.percentile(d2, 2.5)],
                            hi=[np.percentile(d1, 97.5), np.percentile(d2, 97.5)]))
    out.to_csv(OUT / "a17_bootstrap.csv", index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
