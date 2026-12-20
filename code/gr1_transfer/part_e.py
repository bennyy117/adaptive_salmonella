"""Dot E: chuyen serovar tren nhan do mo rong (PREREGISTRATION.md, 07/12/2026).

  python code/gr1_transfer/part_e.py > results/gr1_transfer_20261207/part_e_console.txt

Giao thuc giu nguyen cua code/gr1_scaling: giu lai mot serovar, LR C=1, o du luc >=10/10.
Dac trung: ma tran ho thong nhat cua 20/11. Nhan: bang do mo rong CLSI cua 06/12.
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 200)
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_transfer_20261207"; OUT.mkdir(exist_ok=True)
RES = ROOT / "results/gr1_residual_20261206"
sys.path.insert(0, str(ROOT / "code/gr1_scaling")); sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import cohort as CO   # noqa: E402
import canon as CN    # noqa: E402

rng = np.random.default_rng(20261207)
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
EXPANDED = [d for d in DRUGS if d != "AUG"]   # AUG khong co nhan mo rong

uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni = uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric).astype(np.uint8)
new = CO.read_keyed(RES / "external_labels_lab_plus_mic_clsi.csv")
old = CO.read_keyed(ROOT / "results/gr1_evidence_20261129/external_labels_lab.csv")
meta = CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
idx = uni.index.intersection(new.index).intersection(meta.index)
X = uni.loc[idx]; Ynew = new.reindex(index=idx, columns=DRUGS); Yold = old.reindex(index=idx, columns=DRUGS)
serovar = meta.serovar.reindex(idx)
print(f"{len(X)} bo gen, {serovar.nunique()} serovar | nhan moi theo thuoc: {Ynew.notna().sum().to_dict()}")
print(f"nhan 29/11 theo thuoc: {Yold.notna().sum().to_dict()}")


def rule_vec(d, index):
    fams = [f for f in CN.FAM_DRUG[d] if f in X.columns]
    return X.loc[index, fams].to_numpy().max(axis=1).astype(float)


def ap_tiebreak(y, r, reps=20):
    return float(np.mean([average_precision_score(y, r + 1e-3 * rng.random(len(y))) for _ in range(reps)]))


def metrics(y, prob, thr=0.5):
    pred = prob >= thr
    tp = int((pred & (y == 1)).sum()); fn = int((~pred & (y == 1)).sum())
    fp = int((pred & (y == 0)).sum()); tn = int((~pred & (y == 0)).sum())
    return dict(n=len(y), R=int(y.sum()), TP=tp, FN=fn, FP=fp,
                vme=fn / max(tp + fn, 1), me=fp / max(fp + tn, 1),
                f1=2 * tp / max(2 * tp + fn + fp, 1), ap=float(average_precision_score(y, prob)))


def loso(Y, drugs, label, drop_serovar=None, min_n=10):
    rows = []
    for d in drugs:
        y_all = Y[d].dropna()
        for held in sorted(serovar.dropna().unique()):
            te = y_all.index[serovar.reindex(y_all.index) == held]
            if len(te) == 0:
                continue
            yte = y_all.loc[te].astype(int).to_numpy()
            if yte.sum() < min_n or (1 - yte).sum() < min_n:
                continue
            tr = y_all.index[(serovar.reindex(y_all.index) != held)]
            if drop_serovar is not None:
                tr = tr[serovar.reindex(tr) != drop_serovar]
            ytr = y_all.loc[tr].astype(int).to_numpy()
            if len(np.unique(ytr)) < 2:
                continue
            p = LogisticRegression(C=1.0, max_iter=3000).fit(X.loc[tr], ytr).predict_proba(X.loc[te])[:, 1]
            r = rule_vec(d, te)
            m_lr = metrics(yte, p); m_ru = metrics(yte, r)
            rows.append(dict(nhan=label, thuoc=d, serovar=held, n_train=len(tr),
                             **{f"LR_{k}": v for k, v in m_lr.items()},
                             **{f"luat_{k}": v for k, v in m_ru.items()},
                             luat_nn_ap=ap_tiebreak(yte, r)))
    return pd.DataFrame(rows)


def boot_ci(v, n=2000):
    v = np.asarray(v, float)
    d = rng.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


print("=" * 30, "E1 o du luc")
E = loso(Ynew, EXPANDED, "do mo rong")
E.to_csv(OUT / "e_loso_expanded.csv", index=False)
cells = E.groupby("serovar").size()
print("o du luc theo serovar:", cells.to_dict(), "| tong", len(E))
print("o du luc theo thuoc:", E.groupby("thuoc").size().to_dict())
print("Saintpaul du luc o", int((E.serovar == "Saintpaul").sum()), "thuoc:", sorted(E.thuoc[E.serovar == "Saintpaul"]))

print("=" * 30, "E2 bo sot: luat so voi mo hinh hoc")
per = E.groupby("thuoc").agg(o=("serovar", "size"), R=("LR_R", "sum"), FN_LR=("LR_FN", "sum"), FN_luat=("luat_FN", "sum"),
                             FP_LR=("LR_FP", "sum"), FP_luat=("luat_FP", "sum"),
                             vme_LR=("LR_vme", "mean"), vme_luat=("luat_vme", "mean"),
                             ap_LR=("LR_ap", "mean"), ap_luat=("luat_ap", "mean"), ap_luat_nn=("luat_nn_ap", "mean"))
per["vme_gop_LR"] = (per.FN_LR / per.R).round(4); per["vme_gop_luat"] = (per.FN_luat / per.R).round(4)
per["hoc_tot_hon"] = (per.vme_luat - per.vme_LR).round(4)
print(per.round(4).to_string()); per.round(4).to_csv(OUT / "e2_per_drug.csv")
win = per.index[per.hoc_tot_hon > 0.01]
print(f"E2: thuoc ma mo hinh hoc bo sot it hon luat qua 0,01: {list(win)} -> {'dat' if len(win) == 0 else 'TRUOT'}")
print("gop moi o: bo sot luat", round(E.luat_FN.sum() / E.luat_R.sum(), 4), "| mo hinh", round(E.LR_FN.sum() / E.LR_R.sum(), 4),
      "| bao nham luat", round(E.luat_FP.sum() / (E.luat_n.sum() - E.luat_R.sum()), 4),
      "| mo hinh", round(E.LR_FP.sum() / (E.LR_n.sum() - E.LR_R.sum()), 4))

print("=" * 30, "E3 xep hang: LR so voi luat pha hoa ngau nhien")
for name, a, b in (("LR tru luat_nn", E.LR_ap, E.luat_nn_ap), ("LR tru luat tran", E.LR_ap, E.luat_ap),
                   ("luat_nn tru luat tran", E.luat_nn_ap, E.luat_ap)):
    m, lo, hi = boot_ci((a - b).to_numpy())
    print(f"{name}: {m:+.4f} [{lo:+.4f}; {hi:+.4f}] | chua 0: {lo <= 0 <= hi}")
pd_rows = []
for d in EXPANDED:
    sub = E[E.thuoc == d]
    m, lo, hi = boot_ci((sub.LR_ap - sub.luat_nn_ap).to_numpy())
    pd_rows.append(dict(thuoc=d, o=len(sub), delta_ap=round(m, 4), lo=round(lo, 4), hi=round(hi, 4)))
print(pd.DataFrame(pd_rows).to_string(index=False)); pd.DataFrame(pd_rows).to_csv(OUT / "e3_ap_vs_rule.csv", index=False)

print("=" * 30, "E4 Saintpaul co phai ngoai le")
sv = E.groupby("serovar").agg(o=("thuoc", "size"), R=("luat_R", "sum"), FN_luat=("luat_FN", "sum"), FN_LR=("LR_FN", "sum"),
                              vme_luat=("luat_vme", "mean"), vme_LR=("LR_vme", "mean"), ap_LR=("LR_ap", "mean"))
sv["vme_gop_luat"] = (sv.FN_luat / sv.R).round(4); sv["vme_gop_LR"] = (sv.FN_LR / sv.R).round(4)
print(sv.round(4).to_string()); sv.round(4).to_csv(OUT / "e4_by_serovar.csv")
others = sv.drop(index="Saintpaul", errors="ignore")
if "Saintpaul" in sv.index:
    v = sv.loc["Saintpaul", "vme_gop_luat"]
    print(f"Saintpaul bo sot gop {v:.4f}; bay serovar kia tu {others.vme_gop_luat.min():.4f} toi {others.vme_gop_luat.max():.4f}"
          f" -> {'trong khoang' if others.vme_gop_luat.min() <= v <= others.vme_gop_luat.max() else 'NGOAI khoang'}")

print("=" * 30, "E5 them Saintpaul vao tap huan luyen dang gia bao nhieu")
E_noSP = loso(Ynew, EXPANDED, "bo Saintpaul khoi train", drop_serovar="Saintpaul")
key = ["thuoc", "serovar"]
j = E.set_index(key)[["LR_ap", "LR_vme", "LR_FN", "LR_R"]].join(
    E_noSP.set_index(key)[["LR_ap", "LR_vme", "LR_FN"]], rsuffix="_noSP", how="inner")
j = j.drop(index="Saintpaul", level="serovar", errors="ignore")
m, lo, hi = boot_ci((j.LR_ap - j.LR_ap_noSP).to_numpy())
print(f"{len(j)} o cua bay serovar kia | AP co Saintpaul tru khong: {m:+.4f} [{lo:+.4f}; {hi:+.4f}]")
m2, lo2, hi2 = boot_ci((j.LR_vme_noSP - j.LR_vme).to_numpy())
print(f"bo sot giam khi them Saintpaul: {m2:+.4f} [{lo2:+.4f}; {hi2:+.4f}] | FN {int(j.LR_FN_noSP.sum())} xuong {int(j.LR_FN.sum())} tren {int(j.LR_R.sum())} ca khang")
j.round(4).to_csv(OUT / "e5_saintpaul_value.csv")
print(j.groupby("thuoc").agg(o=("LR_ap", "size"), ap=("LR_ap", "mean"), ap_noSP=("LR_ap_noSP", "mean"),
                             vme=("LR_vme", "mean"), vme_noSP=("LR_vme_noSP", "mean")).round(4).to_string())

print("=" * 30, "doi chieu: cung giao thuc tren nhan 29/11")
E_old = loso(Yold, EXPANDED, "nhan 29/11")
E_old.to_csv(OUT / "e_loso_old_labels.csv", index=False)
print("o du luc:", len(E_old), "| theo serovar:", E_old.groupby("serovar").size().to_dict())
for name, F in (("nhan 29/11", E_old), ("nhan do mo rong", E)):
    print(f"{name}: {len(F)} o | bo sot gop luat {F.luat_FN.sum() / F.luat_R.sum():.4f} | mo hinh {F.LR_FN.sum() / F.LR_R.sum():.4f}"
          f" | AP luat_nn {F.luat_nn_ap.mean():.4f} | AP mo hinh {F.LR_ap.mean():.4f}")
