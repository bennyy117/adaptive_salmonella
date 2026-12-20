"""Shared evaluation harness: CV regimes (random / lineage-blocked) + clinical metrics.
Reusable across stages 1-3."""
import numpy as np, pandas as pd
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold

BASE = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
FEAT = f"{BASE}/features"

def load():
    d = np.load(f"{FEAT}/accessory.npz", allow_pickle=True)
    acc = pd.DataFrame(d["X"], index=d["genomes"], columns=d["genes"])
    labels = pd.read_csv(f"{FEAT}/labels.csv", index_col=0)
    da = pd.read_csv(f"{FEAT}/determ_allele.csv", index_col=0)
    dg = pd.read_csv(f"{FEAT}/determ_gene.csv", index_col=0)
    try:
        clu = pd.read_csv(f"{BASE}/lineage_clusters.csv").set_index("genome_id")
    except FileNotFoundError:
        clu = None
    return acc, labels, da, dg, clu

def clin_metrics(y, p, proba=None):
    """VME=called S when truly R (FN/actualR); ME=called R when truly S (FP/actualS)."""
    y = np.asarray(y); p = np.asarray(p)
    R = y == 1; S = y == 0
    fn = int(((p == 0) & R).sum()); fp = int(((p == 1) & S).sum())
    vme = fn / max(int(R.sum()), 1)
    me = fp / max(int(S.sum()), 1)
    out = dict(f1=f1_score(y, p, zero_division=0),
               bacc=balanced_accuracy_score(y, p),
               vme=vme, me=me, n_R=int(R.sum()))
    if proba is not None and len(np.unique(y)) > 1:
        out["auc"] = roc_auc_score(y, proba)
    return out

def _fit_predict(Xtr, ytr, Xte, featkind):
    """Return test-set hard preds + proba, with train-tuned threshold."""
    if featkind == "presence":
        k = min(200, Xtr.shape[1])
        sel = SelectKBest(chi2, k=k).fit(Xtr, ytr)
        Xtr, Xte = sel.transform(Xtr), sel.transform(Xte)
    sc = StandardScaler(with_mean=False).fit(Xtr)
    Xtr, Xte = sc.transform(Xtr), sc.transform(Xte)
    clf = LogisticRegression(class_weight="balanced", max_iter=2000, C=1.0)
    clf.fit(Xtr, ytr)
    ptr = clf.predict_proba(Xtr)[:, 1]; pte = clf.predict_proba(Xte)[:, 1]
    # tune threshold on train for F1
    ts = np.unique(np.quantile(ptr, np.linspace(0.05, 0.95, 40)))
    best_t, best_f = 0.5, -1
    for t in ts:
        f = f1_score(ytr, (ptr >= t).astype(int), zero_division=0)
        if f > best_f: best_f, best_t = f, t
    return (pte >= best_t).astype(int), pte

def eval_random(X, y, featkind, repeats=5, folds=5, seed=0):
    """RepeatedStratifiedKFold; pool OOF per repeat -> mean/std of metrics."""
    y = np.asarray(y); res = []
    for rep in range(repeats):
        skf = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed + rep)
        oof_p = np.zeros(len(y), int); oof_pr = np.zeros(len(y))
        for tr, te in skf.split(X, y):
            hp, pr = _fit_predict(X[tr], y[tr], X[te], featkind)
            oof_p[te] = hp; oof_pr[te] = pr
        res.append(clin_metrics(y, oof_p, oof_pr))
    df = pd.DataFrame(res)
    return {c: (df[c].mean(), df[c].std()) for c in df.columns}

def eval_blocked(X, y, groups, featkind, folds=5, reps=5, seed=0):
    """Assign whole lineage clusters to folds (hold out clades); repeat with shuffles."""
    y = np.asarray(y); groups = np.asarray(groups); res = []
    uniq = np.unique(groups)
    for rep in range(reps):
        rng = np.random.RandomState(seed + rep); gg = uniq.copy(); rng.shuffle(gg)
        fold_of = {g: i % folds for i, g in enumerate(gg)}
        fa = np.array([fold_of[g] for g in groups])
        oof_p = np.zeros(len(y), int); oof_pr = np.zeros(len(y))
        ok = True
        for f in range(folds):
            te = fa == f; tr = ~te
            if len(np.unique(y[tr])) < 2: ok = False; break
            hp, pr = _fit_predict(X[tr], y[tr], X[te], featkind)
            oof_p[te] = hp; oof_pr[te] = pr
        if ok: res.append(clin_metrics(y, oof_p, oof_pr))
    if not res: return None
    df = pd.DataFrame(res)
    return {c: (df[c].mean(), df[c].std()) for c in df.columns}

# hand rule map (gene-collapsed prefixes -> drug), for the rule-based comparator
RULES = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaPSE", "blaCMY", "blaCTX-M", "blaDHA", "blaACC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaDHA", "blaACC"],
    "FOX": ["blaCMY", "blaDHA", "blaACC"],
    "CHL": ["floR", "cat", "cmlA", "catA", "catB"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
def rule_predict(dg_row_cols, dg, drug):
    cols = [c for c in dg.columns if any(c.startswith(p) for p in RULES.get(drug, []))]
    if not cols: return np.zeros(len(dg), int)
    return (dg[cols].sum(axis=1) > 0).astype(int).to_numpy()
