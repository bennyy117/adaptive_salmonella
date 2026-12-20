"""Kiem toan AE, phep thu phu: con so 62 phan tram co phu thuoc do hoi tu cua lbfgs khong.

  /c/Python313/python.exe code/gr1_audit/audit_ae_af_1b_ae_solver.py > results/gr1_audit_20261208/ae_af_1b_ae_solver_console.txt

lbfgs mac dinh dung o tol=1e-4. Giai lai cung bai toan L2 C=1 bang newton-cg tol=1e-10 va lbfgs tol=1e-10,
roi tinh lai cho hon va ti le dong cua thang sul_roi_khac (quy uoc hon hop cua ban goc, luat = ky vong chinh xac
va luat = MC 200 lan hat 20261208).
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
import audit_ae_af_common as A

A.utf8()
CAT = A.catalog_revised()
X, Y, SRC, serovar, meta = A.load_external()
raw = pd.read_csv(A.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
rr = raw[raw.cohort == "external"].set_index("key").AMR_genotypes


def n_sul(cell):
    if not isinstance(cell, str):
        return 0
    names = set()
    for tok in cell.strip().strip('"').split(","):
        name, _, suf = tok.strip().partition("=")
        if suf not in ("HMM", "MISTRANSLATION"):
            names.add(name)
    return len(names & {"sul1", "sul2", "sul3"})


NS = pd.Series({k: n_sul(rr.get(k)) for k in X.index})
yall = Y["FIS"].dropna().astype(int)
sv = serovar.loc[yall.index].to_numpy()
other = [c for c in X.columns if c != "sul"]


def mc(y, r, reps=200, seed=20261208):
    g = np.random.default_rng(seed)
    return float(np.mean([A.ap_grouped(y, r + 1e-3 * g.random(len(y))) for _ in range(reps)]))


for nm, kw in (("lbfgs mac dinh (ban goc)", dict(solver="lbfgs")),
               ("lbfgs tol=1e-10", dict(solver="lbfgs", tol=1e-10, max_iter=100000)),
               ("newton-cg tol=1e-10", dict(solver="newton-cg", tol=1e-10, max_iter=100000))):
    rows = []
    for held in sorted(set(sv)):
        te = yall.index[sv == held]; tr = yall.index[sv != held]
        yte = yall.loc[te].to_numpy()
        if yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        p = LogisticRegression(C=1.0, random_state=0, **{"max_iter": 3000, **kw}).fit(
            X.loc[tr].to_numpy(float), yall.loc[tr].to_numpy()).predict_proba(X.loc[te].to_numpy(float))[:, 1]
        r = (X.loc[te, "sul"].to_numpy() > 0).astype(float)
        no = X.loc[te, other].to_numpy().sum(axis=1).astype(float)
        sc = r + 0.3 * NS.loc[te].to_numpy() / 3.0 + 0.2 * no / (no.max() + 1.0)
        rows.append(dict(serovar=held, LR=A.ap_grouped(yte, p), LR_e=A.ap_expected(yte, p), luat_mc=mc(yte, r),
                         luat_e=A.ap_expected(yte, r), luat_g=A.ap_grouped(yte, r),
                         thang=A.ap_grouped(yte, sc), thang_e=A.ap_expected(yte, sc)))
    V = pd.DataFrame(rows).set_index("serovar")
    b_mc = (V.LR - V.luat_mc).mean(); b_e = (V.LR - V.luat_e).mean(); d = (V.LR - V.thang).mean()
    bB = (V.LR_e - V.luat_e).mean(); dB = (V.LR_e - V.thang_e).mean()
    bA = (V.LR - V.luat_g).mean()
    print(f"{nm:<26} AP mo hinh tung o {np.round(V.LR.to_numpy(), 4).tolist()}")
    print(f"{'':<26} hon hop: cho hon {b_mc:+.4f}, tru thang {d:+.4f}, dong duoc {1 - d / b_mc:.3f} "
          f"(luat ky vong chinh xac: {b_e:+.4f}, {1 - d / b_e:.3f}) | nhat quan A: {bA:+.4f}, {1 - d / bA:.3f} "
          f"| nhat quan B: {bB:+.4f}, tru thang {dB:+.4f}, dong duoc {1 - dB / bB:.3f}")
