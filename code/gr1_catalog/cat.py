"""Dung chung cho nhanh gr1_catalog (08/12/2026): soat danh muc (ho gene -> thuoc).

Moi dinh nghia o day chep dung tu results/gr1_catalog_20261208/PREREGISTRATION.md.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
RES = ROOT / "results/gr1_residual_20261206"
sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import cohort as CO   # noqa: E402
import canon as CN    # noqa: E402

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
# nguong chot truoc, khong doi
N_MIN, P_SAI, P_THIEU, P_NEN = 10, 0.25, 0.75, 0.25
CLSI_R = {"AMP": 32, "AUG": 32, "AXO": 4, "CHL": 32, "FIS": 512, "FOX": 32,
          "TET": 16, "CIP": 1, "NAL": 32, "GEN": 16}


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    pd.set_option("display.max_rows", 400)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


def load_external():
    """Ma tran ho (2.518 bo gen ngoai), nhan do mo rong CLSI, serovar."""
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    X = (uni[uni.cohort == "external"].drop(columns="cohort").set_index("key")
         .apply(pd.to_numeric).astype(np.uint8))
    Y = CO.read_keyed(RES / "external_labels_lab_plus_mic_clsi.csv")
    meta = CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
    idx = X.index.intersection(Y.index).intersection(meta.index)
    return X.loc[idx], Y.reindex(index=idx, columns=DRUGS), meta.serovar.reindex(idx)


def load_internal():
    """Ma tran ho (1.167 bo gen Typhimurium) va kieu hinh noi bo cho 10 thuoc.

    AMP, AUG, AXO, CHL, FIS, FOX, TET: cot Concl (MIC da xep lop san trong bang NARMS).
    CIP, NAL, GEN: tu cot Resistance Pattern (token). Mot cot GEN cua NARMS khong co, nen
    token 'Gen' la nguon duy nhat; 'Cip(I/R)' gop I vao R nen doc rieng, xem ghi chu duoi.
    """
    sys.path.insert(0, str(ROOT / "code/gr1_residual"))
    import common as C   # noqa: E402
    s, _, _ = C.load()
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    X = (uni[uni.cohort == "internal"].drop(columns="cohort").set_index("key")
         .apply(pd.to_numeric).astype(np.uint8))
    idx = X.index.intersection(s.index)
    s = s.loc[idx]
    Y = pd.DataFrame(index=idx, columns=DRUGS, dtype=float)
    for d in C.MIC_DRUGS:
        c = s[f"{d}_c"]
        Y[d] = np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))   # I bo, nhu cohort ngoai
    for d, tok in (("GEN", "Gen"), ("NAL", "Nal"), ("CIP", "Cip")):
        Y[d] = s.pat.map(lambda p, t=tok: float(t in p)).values
    nodet = s.nodet.values
    # token rong ('No resistance detected') nghia la nhay voi moi thuoc trong bang do
    return X.loc[idx], Y, s, nodet


def audit(X, Y, catalog, rows_keep=None):
    """Quet moi cap (ho, thuoc). Tra bang mot dong moi cap co n_don >= 1."""
    Xs = X if rows_keep is None else X.loc[rows_keep]
    Ys = Y if rows_keep is None else Y.loc[rows_keep]
    out = []
    for d in DRUGS:
        y = Ys[d].dropna()
        if len(y) == 0:
            continue
        Xd = Xs.loc[y.index]
        listed = [f for f in catalog[d] if f in Xd.columns]
        any_listed = (Xd[listed].to_numpy().max(axis=1) > 0) if listed else np.zeros(len(y), bool)
        nen = y[~any_listed]
        p_nen = float(nen.mean()) if len(nen) else np.nan
        for f in Xd.columns:
            others = [g for g in listed if g != f]
            other_hit = (Xd[others].to_numpy().max(axis=1) > 0) if others else np.zeros(len(y), bool)
            solo = (Xd[f].to_numpy() > 0) & ~other_hit
            n = int(solo.sum())
            if n == 0:
                continue
            k = int(y.to_numpy()[solo].sum())
            lo, hi = wilson(k, n)
            out.append(dict(thuoc=d, ho=f, trong_danh_muc=f in catalog[d], n_don=n, R_don=k,
                            p_don=k / n, lo=lo, hi=hi, n_nen=len(nen), p_nen=p_nen))
    a = pd.DataFrame(out)
    a["liet_sai"] = a.trong_danh_muc & (a.n_don >= N_MIN) & (a.p_don <= P_SAI)
    a["thieu"] = (~a.trong_danh_muc) & (a.n_don >= N_MIN) & (a.p_don >= P_THIEU) & (a.p_nen < P_NEN)
    return a


def revise(a, catalog):
    """Danh muc sua: bo cac cap liet sai, them cac cap thieu."""
    new = {d: list(v) for d, v in catalog.items()}
    for _, r in a[a.liet_sai].iterrows():
        if r.ho in new[r.thuoc]:
            new[r.thuoc].remove(r.ho)
    for _, r in a[a.thieu].iterrows():
        if r.ho not in new[r.thuoc]:
            new[r.thuoc].append(r.ho)
    return new


def rule_pred(X, catalog, d):
    f = [g for g in catalog[d] if g in X.columns]
    if not f:
        return np.zeros(len(X), bool)
    return X[f].to_numpy().max(axis=1) > 0


def score(X, Y, catalog, rows_keep=None, drugs=None):
    Xs = X if rows_keep is None else X.loc[rows_keep]
    Ys = Y if rows_keep is None else Y.loc[rows_keep]
    out = []
    for d in (drugs or DRUGS):
        y = Ys[d].dropna()
        if len(y) == 0:
            continue
        p = rule_pred(Xs.loc[y.index], catalog, d)
        yb = y.to_numpy() > 0
        tp = int((yb & p).sum()); fn = int((yb & ~p).sum())
        fp = int((~yb & p).sum()); tn = int((~yb & ~p).sum())
        out.append(dict(thuoc=d, n=len(y), R=int(yb.sum()), TP=tp, FN=fn, FP=fp, TN=tn,
                        bo_sot=fn / max(tp + fn, 1), bao_nham=fp / max(fp + tn, 1),
                        f1=2 * tp / max(2 * tp + fn + fp, 1)))
    return pd.DataFrame(out)


def pooled(t):
    return dict(R=int(t.R.sum()), S=int(t.TN.sum() + t.FP.sum()), FN=int(t.FN.sum()), FP=int(t.FP.sum()),
                bo_sot=round(t.FN.sum() / max(t.R.sum(), 1), 4),
                bao_nham=round(t.FP.sum() / max(t.FP.sum() + t.TN.sum(), 1), 4),
                f1=round(2 * t.TP.sum() / max(2 * t.TP.sum() + t.FN.sum() + t.FP.sum(), 1), 4))


def fmt_cat_diff(old, new):
    lines = []
    for d in DRUGS:
        go = set(old[d]); gn = set(new[d])
        if go != gn:
            bo = sorted(go - gn); th = sorted(gn - go)
            lines.append(f"  {d}: bo {bo if bo else 'khong'} | them {th if th else 'khong'}")
    return "\n".join(lines) if lines else "  (khong doi)"


def ap_tiebreak(y, r, reps=200, seed=20261208):
    """AP cua diem nhi phan, pha hoa ngau nhien (ket luan 8q, 21/11).

    reps=200 chu khong phai 20: voi 20 lan, sai so lay mau cua trung binh con toi 0,02 AP o o
    nho, du de hai lan chay cung mot phep do lech nhau. Sinh so rieng, hat co dinh.
    """
    from sklearn.metrics import average_precision_score
    g = np.random.default_rng(seed)
    return float(np.mean([average_precision_score(y, r + 1e-3 * g.random(len(y))) for _ in range(reps)]))
