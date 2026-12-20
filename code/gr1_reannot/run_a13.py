"""Bo sung A13: tan cong nhanh cm; tach vi sao huan luyen nhan sach hong.

  .venv-string/bin/python code/gr1_reannot/run_a13.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_attack as A
import run_a10 as T
import run_a12 as W
CO, C, OUT = T.CO, T.C, T.OUT
SEEDS = [20261120 + k for k in range(5)]
PS = [0.25, 0.5, 0.75]


def folds(lab, ser, clean, cols):
    cells = CO.eligible_cells(lab, ser, CO.PRIMARY)
    for _, cell in cells.iterrows():
        y, yc = lab[cell.drug], clean[cell.drug]
        te = y.index[y.notna() & (ser == cell.serovar)]
        tr = y.index[y.notna() & (ser != cell.serovar)]
        trc = yc.index[yc.notna() & (ser != cell.serovar)]
        cm = np.array([c in C.FAM_DRUG[cell.drug] for c in cols])
        yield cell.drug, cell.serovar, tr, trc, te, cm


def clean_table(pooled, clean):
    """pooled: list (drug, keys, score) -> bang theo thuoc tren nhan sach."""
    by = {}
    for drug, keys, score in pooled:
        by.setdefault(drug, []).append(pd.Series(score, index=keys))
    rows = []
    for drug, parts in by.items():
        s = pd.concat(parts)
        t = clean.loc[s.index, drug]
        keep = t.notna().to_numpy()
        rows.append(dict(drug=drug, **A.rates(t.to_numpy()[keep].astype(int),
                                              s.to_numpy()[keep])))
    return pd.DataFrame(rows).set_index("drug")


def pooled_clean(pooled, clean):
    out = {}
    by = {}
    for drug, keys, score in pooled:
        by.setdefault(drug, []).append(pd.Series(score, index=keys))
    for drug, parts in by.items():
        s = pd.concat(parts)
        t = clean.loc[s.index, drug]
        keep = t.notna().to_numpy()
        out[drug] = (t.to_numpy()[keep].astype(int), s.to_numpy()[keep])
    return out


def main():
    Xu, cols, lab, ser, clean = T.load()
    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))

    # ---- A13.1: hat giong x p
    rows, base, rule_pool, chl = [], None, [], []
    for seed in SEEDS:
        for p in PS:
            pooled = []
            for drug, sv, tr, trc, te, cm in folds(lab, ser, clean, cols):
                m = W.fit_cm(Xu.loc[tr].to_numpy(), lab.loc[tr, drug].to_numpy().astype(int),
                             cm, seed=seed, p=p)
                Xte = Xu.loc[te].to_numpy()
                sc = m.predict_proba(T.collapsed(Xte, cm))[:, 1]
                pooled.append((drug, te, sc))
                if seed == SEEDS[0] and p == 0.5:
                    rl = Xte[:, cm].max(axis=1).astype(float)
                    rule_pool.append((drug, te, rl))
                    if drug == "CHL":
                        truth = lab.loc[te, drug].to_numpy().astype(int)
                        for arm, s in (("cm", sc), ("rule", rl)):
                            chl.append(dict(serovar=sv, arm=arm, n_pos=int(truth.sum()),
                                            **A.rates(truth, s)))
            tab = clean_table(pooled, clean)
            rows.append(dict(seed=seed, p=p, vme=tab.vme.mean(), ap=tab.ap.mean(),
                             me=tab.me.mean()))
            if seed == SEEDS[0] and p == 0.5:
                base = pooled
            print(rows[-1], flush=True)
    sweep = pd.DataFrame(rows)
    sweep.to_csv(OUT / "a13_sweep.csv", index=False)
    print(sweep.groupby("p")[["vme", "ap", "me"]].agg(["min", "max"]).round(4).to_string())
    ok = ((sweep.vme <= 0.045) & (sweep.ap >= 0.9611)).sum()
    judge("A13.1_so_cau_hinh_dat", ok, ok == len(sweep), "15/15")
    judge("A13.1_vme_xau_nhat", sweep.vme.max(), sweep.vme.max() <= 0.045, "<= 0.045")
    judge("A13.1_ap_xau_nhat", sweep.ap.min(), sweep.ap.min() >= 0.9611, ">= 0.9611")

    # ---- A13.2: bootstrap
    pc, pr = pooled_clean(base, clean), pooled_clean(rule_pool, clean)
    rng = np.random.default_rng(20261121)
    dap, dv = [], []
    for _ in range(2000):
        a, b = [], []
        for drug in pc:
            truth, s = pc[drug]
            _, r = pr[drug]
            idx = rng.integers(0, len(truth), len(truth))
            if truth[idx].sum() == 0:
                continue
            x, y = A.rates(truth[idx], s[idx]), A.rates(truth[idx], r[idx])
            a.append(x["ap"] - y["ap"])
            b.append(x["vme"] - y["vme"])
        dap.append(np.mean(a))
        dv.append(np.mean(b))
    ci_ap, ci_v = np.percentile(dap, [2.5, 97.5]), np.percentile(dv, [2.5, 97.5])
    pd.DataFrame(dict(quantity=["ap_cm_minus_rule", "vme_cm_minus_rule"],
                      mean=[np.mean(dap), np.mean(dv)], lo=[ci_ap[0], ci_v[0]],
                      hi=[ci_ap[1], ci_v[1]])).to_csv(OUT / "a13_bootstrap.csv", index=False)
    print("bootstrap AP cm - luat:", np.round(ci_ap, 4), " VME cm - luat:", np.round(ci_v, 4))
    judge("A13.2_ap_lo", ci_ap[0], ci_ap[0] > 0, "can duoi khoang AP > 0")
    judge("A13.2_vme_chua_0", ci_v[0], ci_v[0] <= 0 <= ci_v[1], "khoang VME chua 0")

    # ---- A13.3: chuyen cohort
    ext = ser.index[ser != "Typhimurium"]
    inn = ser.index[ser == "Typhimurium"]
    trans = []
    for drug in CO.PRIMARY:
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        ye, yi = lab.loc[ext, drug].dropna(), lab.loc[inn, drug].dropna()
        yb = clean.loc[ext, drug].dropna()
        for name, ytr, yte in (("vao", ye, yi), ("ra", yi, yb)):
            Xtr, Xte = Xu.loc[ytr.index].to_numpy(), Xu.loc[yte.index].to_numpy()
            truth = yte.to_numpy().astype(int)
            m = W.fit_cm(Xtr, ytr.to_numpy().astype(int), cm)
            f, s = A.fit("full", Xtr, ytr.to_numpy().astype(int), cm)
            for arm, sc in (("cm", m.predict_proba(T.collapsed(Xte, cm))[:, 1]),
                            ("full", A.proba(f, s, Xte)),
                            ("rule", Xte[:, cm].max(axis=1).astype(float))):
                trans.append(dict(direction=name, drug=drug, arm=arm, **A.rates(truth, sc)))
    trans = pd.DataFrame(trans)
    trans.to_csv(OUT / "a13_transfer.csv", index=False)
    tm = trans.groupby(["direction", "arm"])[["vme", "me", "ap"]].mean()
    print(tm.round(4).to_string())
    print(trans.pivot_table(index=["direction", "drug"], columns="arm", values="vme").round(4)
          .to_string())
    d = tm.loc[("vao", "cm"), "vme"] - tm.loc[("vao", "rule"), "vme"]
    judge("A13.3_vao", d, d <= 0.010, "cm - luat <= 0.010")
    d = tm.loc[("ra", "cm"), "vme"] - tm.loc[("ra", "rule"), "vme"]
    judge("A13.3_ra", d, d <= 0.015, "cm - luat <= 0.015")

    # ---- A13.4: CHL mo ta
    chl = pd.DataFrame(chl)
    chl.to_csv(OUT / "a13_chl.csv", index=False)
    print(chl.pivot(index="serovar", columns="arm", values=["ap", "me", "vme"]).round(4)
          .to_string())

    # ---- A13.5/6: doi chung lay mau con
    ctl = []
    for kind in ("full_co", "full_tp"):
        for s in range(3):
            rng = np.random.default_rng(1000 + s)
            pooled = []
            for drug, sv, tr, trc, te, cm in folds(lab, ser, clean, cols):
                if kind == "full_co":
                    pick = rng.choice(np.asarray(tr), size=len(trc), replace=False)
                else:
                    pick = []
                    need = ser.loc[trc].value_counts()
                    for name, n in need.items():
                        pool = np.asarray(tr[(ser.loc[tr] == name).to_numpy()])
                        pick.extend(rng.choice(pool, size=n, replace=False))
                    pick = np.asarray(pick)
                ytr = lab.loc[pick, drug].to_numpy().astype(int)
                m, sel = A.fit("full", Xu.loc[pick].to_numpy(), ytr, cm)
                pooled.append((drug, te, A.proba(m, sel, Xu.loc[te].to_numpy())))
            tab = clean_table(pooled, clean)
            ctl.append(dict(arm=kind, sample_seed=s, vme=tab.vme.mean(), ap=tab.ap.mean(),
                            me=tab.me.mean(), **{f"vme_{d}": tab.vme[d] for d in tab.index}))
            print(ctl[-1], flush=True)
    ctl = pd.DataFrame(ctl)
    ctl.to_csv(OUT / "a13_controls.csv", index=False)
    cmean = ctl.groupby("arm").mean(numeric_only=True)
    print(cmean.round(4).to_string())
    judge("A13.5", cmean.loc["full_co", "vme"], cmean.loc["full_co", "vme"] <= 0.080, "<= 0.080")
    judge("A13.6", cmean.loc["full_tp", "vme"], cmean.loc["full_tp", "vme"] >= 0.120, ">= 0.120")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A13.csv", index=False)
    print("\n===== phan xu A13 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
