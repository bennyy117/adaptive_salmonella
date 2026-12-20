"""I1 va I2 cua ADDENDUM_posthoc.md (hau nghiem)."""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

warnings.filterwarnings("ignore"); sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_transfer_20261207"
sys.path.insert(0, str(ROOT / "code/gr1_scaling")); sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cohort as CO, canon as CN, common as C   # noqa: E402

rng = np.random.default_rng(20261207)
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni = uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric).astype(np.uint8)
lab = CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
meta = CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
idx = uni.index.intersection(lab.index).intersection(meta.index)
X = uni.loc[idx]; Y = lab.reindex(index=idx); serovar = meta.serovar.reindex(idx)
E = pd.read_csv(OUT / "e_loso_expanded.csv")


def ap_nn(y, r, reps=20):
    return float(np.mean([average_precision_score(y, r + 1e-3 * rng.random(len(y))) for _ in range(reps)]))


def boot(v, n=2000):
    v = np.asarray(v, float); d = rng.choice(v, (n, len(v)), replace=True).mean(axis=1)
    return v.mean(), np.quantile(d, .025), np.quantile(d, .975)


print("=" * 30, "I1 luat AXO bo blaHERA")
rows = []
for d in ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]:
    fams = [f for f in CN.FAM_DRUG[d] if f in X.columns]
    fixed = [f for f in fams if not (d == "AXO" and f == "blaHERA")]
    y_all = Y[d].dropna()
    for held in sorted(serovar.dropna().unique()):
        te = y_all.index[serovar.reindex(y_all.index) == held]
        yte = y_all.loc[te].astype(int).to_numpy()
        if len(te) == 0 or yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        r_old = X.loc[te, fams].to_numpy().max(axis=1).astype(float)
        r_new = X.loc[te, fixed].to_numpy().max(axis=1).astype(float)
        row = E[(E.thuoc == d) & (E.serovar == held)]
        rows.append(dict(thuoc=d, serovar=held, LR_ap=float(row.LR_ap.iloc[0]),
                         luat_nn_cu=ap_nn(yte, r_old), luat_nn_moi=ap_nn(yte, r_new),
                         FP_cu=int(((r_old == 1) & (yte == 0)).sum()), FP_moi=int(((r_new == 1) & (yte == 0)).sum()),
                         FN_cu=int(((r_old == 0) & (yte == 1)).sum()), FN_moi=int(((r_new == 0) & (yte == 1)).sum())))
I = pd.DataFrame(rows); I.to_csv(OUT / "i1_axo_fixed_rule.csv", index=False)
for name, col in (("luat cu", "luat_nn_cu"), ("luat sua", "luat_nn_moi")):
    m, lo, hi = boot((I.LR_ap - I[col]).to_numpy())
    print(f"LR tru {name}, moi o ({len(I)}): {m:+.4f} [{lo:+.4f}; {hi:+.4f}] | chua 0: {lo <= 0 <= hi}")
for d in ["AXO", "AMP"]:
    sub = I[I.thuoc == d]
    for name, col in (("cu", "luat_nn_cu"), ("sua", "luat_nn_moi")):
        m, lo, hi = boot((sub.LR_ap - sub[col]).to_numpy())
        fpcol = "FP_cu" if name == "cu" else "FP_moi"
        print(f"  {d}, luat {name}: LR tru luat {m:+.4f} [{lo:+.4f}; {hi:+.4f}] | FP {int(sub[fpcol].sum())}")
print(I[I.thuoc == "AXO"].round(4).to_string(index=False))

print("=" * 30, "I2 cot du doan chinh thuc cua NARMS la gi")
s, Xi, genes = C.load()
pp = s["Predictive Resistance Pattern"].map(C.pattern_tokens)
TOK = {"AMP": "A", "AUG": "Au", "AXO": "Cx", "CHL": "C", "FIS": "Su", "FOX": "Fox", "TET": "T", "STR": "S", "Gen": "Gen", "Cot": "Cot"}
RULE = {"AMP": r"^bla", "AUG": r"^blaCMY|^blaCARB", "AXO": C.GENE["AXO"], "CHL": C.GENE["C"], "FIS": C.GENE["Su"],
        "FOX": r"^blaCMY|^blaFOX", "TET": C.GENE["T"], "STR": C.GENE["STR"], "Gen": C.GENE["Gen"], "Cot": C.GENE["Cot"]}
rows = []
for d, tok in TOK.items():
    pred = pp.map(lambda p: tok in p).values
    g = s.det.map(lambda x: C.has(x, RULE[d])).values
    rows.append(dict(thuoc=d, NARMS_duong=int(pred.sum()), luat_duong=int(g.sum()),
                     trung=round(float((pred == g).mean()), 4), lech=int((pred != g).sum())))
J = pd.DataFrame(rows); print(J.to_string(index=False)); J.to_csv(OUT / "i2_narms_prediction_column.csv", index=False)
print("tong o lech tren 10 thuoc:", int(J.lech.sum()), "tren", 10 * len(s))
