"""Dot AG: loi giai thich ve cho cat co dung ngoai cohort noi bo khong.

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
S.to_csv(OUT / "ag_serovars.csv", index=False)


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
# nhanh phu: moc 2016 co dinh, gop moi serovar lai mot cuc
ix_all = X.index[year.notna()]
B = run("moc 2016, moi serovar gop (bi serovar tron vao)",
        {"tat ca": (ix_all[year[ix_all] <= 2016], ix_all[year[ix_all] > 2016])})
V = pd.concat([A, B], ignore_index=True)
V.round(4).to_csv(OUT / "ag_external_era.csv", index=False)

COLS = ["FN_vuot", "FP_vuot", "FN_nn", "FP_nn", "FN_than_vuot", "FN_than_nn",
        "FN_luat", "FP_luat", "FN_khop", "FP_khop", "FN_pv"]
for nhan in V.nhan.unique():
    print("\n" + "=" * 30, nhan)
    sub = V[V.nhan == nhan]
    print(f"{len(sub) // len(PENS)} o moi hinh phat")
    g = sub.groupby(["phat", "chieu"]).agg(R=("R", "sum"), **{c: (c, "sum") for c in COLS})
    for n in ("vuot", "nn", "than_vuot", "than_nn", "luat", "khop", "pv"):
        g[f"bo_sot_{n}"] = (g[f"FN_{n}"] / g.R).round(4)
    print(g[["R", "bo_sot_nn", "bo_sot_vuot", "bo_sot_than_nn", "bo_sot_than_vuot",
             "bo_sot_luat", "bo_sot_khop", "bo_sot_pv"]].to_string())
    ap = sub.groupby(["phat", "chieu"])[["ap_nn", "ap_vuot", "auc_nn", "auc_vuot"]].mean().round(4)
    print(ap.to_string())
    if nhan.startswith("trong serovar"):
        G, AP = g, ap

print("\n" + "=" * 30, "AG1 mo hinh mang theo ti le nao")
a = V[(V.nhan.str.startswith("trong serovar")) & (V.phat == "L2")].copy()
a["cach_huan"] = (a.p_goi_vuot - a.p_khang_huan).abs()
a["cach_kiem"] = (a.p_goi_vuot - a.p_khang_kiem).abs()
a["gan_huan_hon"] = a.cach_huan < a.cach_kiem
print(a[["serovar", "chieu", "thuoc", "R", "p_khang_huan", "p_khang_kiem", "p_goi_vuot",
         "gan_huan_hon"]].round(4).to_string(index=False))
k = int(a.gan_huan_hon.sum())
print(f"AG1 du doan: hon mot nua so o gan ti le cua thoi ky HUAN LUYEN hon -> {k} tren {len(a)} -> "
      f"{'dat' if k > len(a) / 2 else 'TRUOT'}")

print("=" * 30, "AG2 va AG3 khoang cach va ngưỡng thần")
for chieu in G.loc["L2"].index:
    r = G.loc[("L2", chieu)]
    kc05 = r.bo_sot_vuot - r.bo_sot_nn
    kct = r.bo_sot_than_vuot - r.bo_sot_than_nn
    print(f"  {chieu}: nguong 0,5 {kc05:+.4f} | nguong than {kct:+.4f} | "
          f"xoa duoc {1 - kct / kc05:.1%}" if abs(kc05) > 1e-9 else f"  {chieu}: khoang cach 0")
g2 = V[(V.nhan.str.startswith("trong serovar")) & (V.phat == "L2")].agg(
    {"R": "sum", "FN_vuot": "sum", "FN_nn": "sum", "FN_than_vuot": "sum", "FN_than_nn": "sum",
     "FN_luat": "sum", "FN_khop": "sum", "FN_pv": "sum"})
kc05 = float((g2.FN_vuot - g2.FN_nn) / g2.R); kct = float((g2.FN_than_vuot - g2.FN_than_nn) / g2.R)
print(f"gop ca hai chieu: nguong 0,5 {kc05:+.4f} | nguong than {kct:+.4f}")
print(f"AG2 du doan: vuot te hon o 0,5 va nguong than xoa tu mot nua -> "
      f"{'dat' if kc05 > 0 and kct <= 0.5 * kc05 else 'TRUOT'}")
print(f"AG3 du doan: khoang cach gop o 0,5 duoi 0,05 -> {kc05:+.4f} -> "
      f"{'dat' if kc05 < 0.05 else 'TRUOT'}")

print("=" * 30, "AG4 luat so voi mo hinh khop ngan sach")
h = V[V.nhan.str.startswith("trong serovar")].groupby(["phat", "chieu"]).agg(
    R=("R", "sum"), FN_luat=("FN_luat", "sum"), FN_khop=("FN_khop", "sum"),
    FP_luat=("FP_luat", "sum"), FP_khop=("FP_khop", "sum"))
print(h.to_string())
ok4 = all(h.at[("L2", c), "FN_khop"] > h.at[("L2", c), "FN_luat"] for c in h.loc["L2"].index)
print(f"AG4 du doan: luat bo sot it hon mo hinh khop ngan sach o ca hai chieu -> "
      f"{'dat' if ok4 else 'TRUOT'}")

print("=" * 30, "AG5 serovar nao lech nhieu nhat")
q = V[(V.nhan.str.startswith("trong serovar")) & (V.phat == "L2")].groupby("serovar").agg(
    R=("R", "sum"), FN_vuot=("FN_vuot", "sum"), FN_nn=("FN_nn", "sum"))
q["kc"] = ((q.FN_vuot - q.FN_nn) / q.R).round(4)
w = V[(V.nhan.str.startswith("trong serovar")) & (V.phat == "L2")].copy()
w["chenh_nen"] = (w.p_khang_huan - w.p_khang_kiem).abs()
q["chenh_nen_tb"] = w.groupby("serovar").chenh_nen.mean().round(4)
print(q.sort_values("kc", ascending=False).to_string())
ok5 = q.kc.idxmax() == q.chenh_nen_tb.idxmax()
print(f"AG5 du doan: serovar lech nhieu nhat cung la serovar chenh muc nen nhieu nhat -> "
      f"{q.kc.idxmax()} so voi {q.chenh_nen_tb.idxmax()} -> {'dat' if ok5 else 'TRUOT'}")
