"""Dem thu nam: chay lai DUNG phep chia cua dot AG sau khi bo cac bo gen geo == Oceania.

Ban sao cua code/gr1_era/part_ag.py, chi doi hai cho: bo bo gen Oceania truoc khi chon serovar,
va KHONG ghi tep nao vao thu muc ket qua (chi in ra console). Kiem phat hien X3 cua kiem toan dot AG.

Goc: Dot AG: loi giai thich ve cho cat co dung ngoai cohort noi bo khong.

  python code/gr1_era/part_ag.py > results/gr1_era_20261208/part_ag_console.txt

Cohort ngoai co cot nam (2.463 tren 2.518 bo gen). Chia theo moc 2016 co dinh thi thoi ky gan nhu
trung voi serovar (Anatum 343 cu so voi 6 moi), nen chia TRONG tung serovar o trung vi nam cua
chinh serovar ay. Moc 2016 chay them lam nhanh phu, co ghi ro la bi serovar tron vao.

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_AG.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
N_MIN_NUA, N_MIN_R = 80, 10
PENS = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}

X, Y, serovar = K.load_external()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
year = pd.to_numeric(meta.year, errors="coerce").reindex(X.index)
oce = meta.geo.reindex(X.index) == "Oceania"
print(f"bo bo gen Oceania: {int(oce.sum())}")
X, Y, serovar, year = X.loc[~oce], Y.loc[~oce], serovar.loc[~oce], year.loc[~oce]
print(f"{len(X)} bo gen ngoai | co nam {int(year.notna().sum())} | "
      f"nam {int(year.min())} toi {int(year.max())}")


def oracle(y, p):
    o = np.argsort(-p); yy = y[o]
    tp = np.cumsum(yy); fp = np.cumsum(1 - yy); fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    return int(fn[int(np.argmax(f1))])


def top_k(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


# serovar du dieu kien: o trung vi nam cua chinh no, moi nua co tu 80 bo gen
chon = []
for sv in sorted(serovar.dropna().unique()):
    ix = serovar.index[(serovar == sv) & year.notna()]
    if len(ix) < 2 * N_MIN_NUA:
        continue
    med = float(np.median(year[ix]))
    som = ix[year[ix] <= med]; muon = ix[year[ix] > med]
    if min(len(som), len(muon)) >= N_MIN_NUA:
        chon.append(dict(serovar=sv, moc=med, n_som=len(som), n_muon=len(muon)))
S = pd.DataFrame(chon)
print(f"\n{len(S)} serovar du dieu kien, chia o trung vi nam cua chinh no:")
print(S.to_string(index=False))



def run(nhan, halves):
    """halves: dict serovar -> (mat na nua som, mat na nua muon) tren chi so cua X."""
    rows = []
    for pen, kw in PENS.items():
        for sv, (som, muon) in halves.items():
            for dirn, (tr_ix, te_ix) in (("huan muon kiem som", (muon, som)),
                                         ("huan som kiem muon", (som, muon))):
                for d in K.PRIMARY:
                    y_all = Y[d].dropna()
                    te = y_all.index.intersection(te_ix); tr = y_all.index.intersection(tr_ix)
                    yte = y_all.loc[te].astype(int).to_numpy()
                    ytr = y_all.loc[tr].astype(int).to_numpy()
                    if yte.sum() < N_MIN_R or (1 - yte).sum() < N_MIN_R:
                        continue
                    if len(np.unique(ytr)) < 2 or len(tr) < 50:
                        continue
                    p = LogisticRegression(**kw).fit(X.loc[tr], ytr).predict_proba(X.loc[te])[:, 1]
                    # nhanh ngau nhien: 5 lop trong chinh serovar ay, khong nhin nam
                    ins = y_all.index.intersection(te_ix.union(tr_ix))
                    yin = y_all.loc[ins].astype(int).to_numpy()
                    pr = np.full(len(ins), np.nan)
                    perm = np.random.default_rng(20261208).permutation(len(ins))
                    for f in range(5):
                        tf = perm[f::5]; rf = np.setdiff1d(np.arange(len(ins)), tf)
                        if len(np.unique(yin[rf])) < 2:
                            pr[tf] = yin[rf].mean(); continue
                        pr[tf] = LogisticRegression(**kw).fit(X.loc[ins[rf]], yin[rf]) \
                            .predict_proba(X.loc[ins[tf]])[:, 1]
                    pos = pd.Series(pr, index=ins).reindex(te).to_numpy()
                    r = K.rule_pred(X.loc[te], cat_sua, d)
                    t = yte == 1
                    khop = top_k(p, int(r.sum()))
                    pv = top_k(p, int(round(t.mean() * len(te))))
                    rows.append(dict(nhan=nhan, phat=pen, serovar=sv, chieu=dirn, thuoc=d,
                                     n=len(te), R=int(t.sum()), n_tr=len(tr),
                                     p_khang_kiem=float(t.mean()), p_khang_huan=float(ytr.mean()),
                                     p_goi_vuot=float((p >= .5).mean()),
                                     FN_vuot=int((t & (p < .5)).sum()),
                                     FP_vuot=int(((~t) & (p >= .5)).sum()),
                                     FN_nn=int((t & (pos < .5)).sum()),
                                     FP_nn=int(((~t) & (pos >= .5)).sum()),
                                     FN_than_vuot=oracle(yte, p), FN_than_nn=oracle(yte, pos),
                                     FN_luat=int((t & ~r).sum()), FP_luat=int(((~t) & r).sum()),
                                     FN_khop=int((t & ~khop).sum()), FP_khop=int(((~t) & khop).sum()),
                                     FN_pv=int((t & ~pv).sum()),
                                     ap_vuot=average_precision_score(t, p),
                                     ap_nn=average_precision_score(t, pos),
                                     auc_vuot=roc_auc_score(t, p), auc_nn=roc_auc_score(t, pos)))
    return pd.DataFrame(rows)


halves_sv = {}
for _, r in S.iterrows():
    ix = serovar.index[(serovar == r.serovar) & year.notna()]
    halves_sv[r.serovar] = (ix[year[ix] <= r.moc], ix[year[ix] > r.moc])
A = run("trong serovar, trung vi nam", halves_sv)
for pen in PENS:
    sub = A[A.phat == pen]
    g = sub.groupby("chieu")[["R", "FN_vuot", "FN_nn", "FN_than_vuot", "FN_than_nn", "FN_luat", "FN_khop"]].sum()
    g.loc["gop"] = g.sum()
    g["phat_05"] = ((g.FN_vuot - g.FN_nn) / g.R).round(4)
    g["phat_than"] = ((g.FN_than_vuot - g.FN_than_nn) / g.R).round(4)
    print(f"--- {pen}, {len(sub)} o")
    print(g.to_string())
q = A[A.phat == "L2"].groupby("serovar")[["R", "FN_vuot", "FN_nn"]].sum()
q["du"] = q.FN_vuot - q.FN_nn
print(q.to_string())
