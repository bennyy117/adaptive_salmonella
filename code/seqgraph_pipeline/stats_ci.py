"""C4 — Bootstrap confidence intervals + paired significance tests for the
cross-serovar transfer / robustness results. All runs on the frozen data.

Outputs (results/):
  seqgraph_transfer_ci.csv        per-drug transfer metrics + 95% bootstrap CI
  seqgraph_paired_reps.csv        paired-bootstrap Δ (family vs seq-graph, vs rule)
  seqgraph_qrdr_association_ci.csv QRDR->CIP/NAL rates, Wilson CI, Fisher p, OR
  seqgraph_stage1_paired.csv      allele vs presence/absence under blocked-CV (paired)
"""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.manifold import SpectralEmbedding
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (f1_score, balanced_accuracy_score, accuracy_score,
                             roc_auc_score)
from scipy.stats import fisher_exact, wilcoxon, ttest_rel
from collections import defaultdict

OLD = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0, OLD)
import canon as C, harness as H
BASE = H.BASE
RESULTS = "/Users/nloan/Downloads/salmonella/results"
RNG = np.random.RandomState(12345)
NBOOT = 2000

# ------------------------------------------------------------------ load
typh_det = pd.read_csv(f"{BASE}/features/determ_allele.csv", index_col=0)
ext_det  = pd.read_csv(f"{BASE}/external/external_determ.csv", index_col=0)
typh_lab = pd.read_csv(f"{BASE}/features/labels.csv", index_col=0)
ext_lab  = pd.read_csv(f"{BASE}/external/external_labels.csv", index_col=0)
ext_meta = pd.read_csv(f"{BASE}/external/external_meta.csv", index_col=0)
fam_vocab = sorted({f for c in list(typh_det.columns)+list(ext_det.columns)
                    for f in [C.canon(c)] if f})
Ftr = C.to_family_matrix(typh_det, fam_vocab)
Fte = C.to_family_matrix(ext_det,  fam_vocab)
print(f"family vocab: {len(fam_vocab)}  Typh {Ftr.shape}  ext {Fte.shape}", flush=True)

# ------------------------------------------------------------------ seq-graph embedding (as in cross_serovar_eval.py)
def parse_amrprot():
    a2s = {}; cur = None; buf = []
    for line in open(f"{BASE}/amrfinder_ref/AMRProt"):
        if line.startswith(">"):
            if cur and buf: a2s[cur] = "".join(buf)
            p = line[1:].strip().split("|"); cur = p[4] if len(p) >= 6 else p[-1]; buf = []
        else: buf.append(line.strip())
    if cur and buf: a2s[cur] = "".join(buf)
    f2s = defaultdict(list)
    for al, s in a2s.items():
        f = C.canon(al)
        if f: f2s[f].append(s)
    return f2s
f2s = parse_amrprot()
kmers = lambda s, k=3: " ".join(s[i:i+k] for i in range(len(s)-k+1))
rep_fams = [f for f in fam_vocab if f in f2s]
docs = [kmers(max(f2s[f], key=len)) for f in rep_fams]
Kmat = TfidfVectorizer(token_pattern=r"[^ ]+").fit_transform(docs)
Sim = cosine_similarity(Kmat); np.fill_diagonal(Sim, 0)
A = np.zeros_like(Sim)
for i in range(len(rep_fams)):
    nn = np.argsort(-Sim[i])[:6]; A[i, nn] = Sim[i, nn]
A = np.maximum(A, A.T)
d = min(24, len(rep_fams)-2)
emb = SpectralEmbedding(n_components=d, affinity="precomputed", random_state=0).fit_transform(A + 1e-9)
fam_emb = {f: emb[i] for i, f in enumerate(rep_fams)}
noseq = [f for f in fam_vocab if f not in fam_emb]
def embed_matrix(Fmat):
    X = np.zeros((len(Fmat), d + len(noseq)), np.float32)
    Fv = Fmat[fam_vocab].to_numpy()
    for r in range(len(Fmat)):
        es = [fam_emb[fam_vocab[j]] for j in np.where(Fv[r] > 0)[0] if fam_vocab[j] in fam_emb]
        if es: X[r, :d] = np.mean(es, axis=0)
        for j, f in enumerate(noseq):
            if Fmat.iloc[r][f] > 0: X[r, d+j] = 1
    return X
Xtr_emb, Xte_emb = embed_matrix(Ftr), embed_matrix(Fte)

# ------------------------------------------------------------------ train Typh->ext, return per-genome (y, proba, pred)
def train_transfer(Xtr, ytr, Xte):
    sc = StandardScaler(with_mean=False).fit(Xtr)
    Xtr2, Xte2 = sc.transform(Xtr), sc.transform(Xte)
    skf = StratifiedKFold(5, shuffle=True, random_state=0); oof = np.zeros(len(ytr))
    for tr, va in skf.split(Xtr2, ytr):
        m = LogisticRegression(class_weight="balanced", max_iter=2000).fit(Xtr2[tr], ytr[tr])
        oof[va] = m.predict_proba(Xtr2[va])[:, 1]
    ts = np.unique(np.quantile(oof, np.linspace(.05, .95, 40)))
    bt = max(ts, key=lambda t: f1_score(ytr, (oof >= t).astype(int), zero_division=0))
    clf = LogisticRegression(class_weight="balanced", max_iter=2000).fit(Xtr2, ytr)
    pr = clf.predict_proba(Xte2)[:, 1]
    return pr, (pr >= bt).astype(int)

def rule_pred(Fsub, drug):
    cols = [f for f in C.FAM_DRUG.get(drug, []) if f in Fsub.columns]
    if not cols: return np.zeros(len(Fsub), int)
    return (Fsub[cols].sum(axis=1) > 0).astype(int).to_numpy()

# ------------------------------------------------------------------ metric helpers on an index subset
def metrics_on(y, pred, proba, idx):
    yy, pp, prb = y[idx], pred[idx], proba[idx]
    R = yy == 1; S = yy == 0
    out = dict(
        acc=accuracy_score(yy, pp),
        f1=f1_score(yy, pp, zero_division=0),
        bacc=balanced_accuracy_score(yy, pp) if (R.any() and S.any()) else np.nan,
        vme=(((pp == 0) & R).sum() / max(R.sum(), 1)) if R.any() else np.nan,
        me=(((pp == 1) & S).sum() / max(S.sum(), 1)) if S.any() else np.nan,
        auc=roc_auc_score(yy, prb) if (R.any() and S.any()) else np.nan)
    return out

def boot_ci(y, pred, proba, n=NBOOT):
    N = len(y); keys = ["acc", "f1", "bacc", "vme", "me", "auc"]
    acc = {k: [] for k in keys}
    for _ in range(n):
        idx = RNG.randint(0, N, N)
        m = metrics_on(y, pred, proba, idx)
        for k in keys: acc[k].append(m[k])
    ci = {}
    for k in keys:
        arr = np.array(acc[k], float); arr = arr[~np.isnan(arr)]
        ci[k] = (np.percentile(arr, 2.5), np.percentile(arr, 97.5)) if len(arr) else (np.nan, np.nan)
    return ci

def paired_boot(y, predA, probaA, predB, probaB, metric, n=NBOOT):
    """Δ = metricA - metricB on identical resamples; return point Δ, CI, two-sided p."""
    N = len(y); deltas = []
    pt = metrics_on(y, predA, probaA, np.arange(N))[metric] - \
         metrics_on(y, predB, probaB, np.arange(N))[metric]
    for _ in range(n):
        idx = RNG.randint(0, N, N)
        a = metrics_on(y, predA, probaA, idx)[metric]
        b = metrics_on(y, predB, probaB, idx)[metric]
        deltas.append(a - b)
    d = np.array(deltas, float); d = d[~np.isnan(d)]
    lo, hi = np.percentile(d, 2.5), np.percentile(d, 97.5)
    p = 2 * min((d <= 0).mean(), (d >= 0).mean()); p = min(p, 1.0)
    return pt, lo, hi, p

# ================================================================== BLOCK 1+2: transfer CI + paired reps
DRUGS7 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
Xtr_fam = Ftr[fam_vocab].to_numpy().astype(float)
Xte_fam = Fte[fam_vocab].to_numpy().astype(float)

ci_rows, paired_rows = [], []
for drug in DRUGS7:
    ytr = typh_lab[drug]; mtr = ytr.notna().to_numpy(); yv = ytr[mtr].astype(int).to_numpy()
    yte = ext_lab[drug]; mte = yte.notna().to_numpy(); yy = yte[mte].astype(int).to_numpy()
    # family_multihot (headline)
    pr_f, pd_f = train_transfer(Xtr_fam[mtr], yv, Xte_fam[mte])
    # seq_graph_embed
    pr_g, pd_g = train_transfer(Xtr_emb[mtr], yv, Xte_emb[mte])
    # rule lookup
    pd_r = rule_pred(Fte.iloc[np.where(mte)[0]], drug); pr_r = pd_r.astype(float)
    pt = metrics_on(yy, pd_f, pr_f, np.arange(len(yy)))
    ci = boot_ci(yy, pd_f, pr_f)
    for k in ["acc", "f1", "bacc", "auc", "vme", "me"]:
        ci_rows.append(dict(drug=drug, n=len(yy), n_R=int(yy.sum()), metric=k,
                            point=round(pt[k], 4), lo=round(ci[k][0], 4), hi=round(ci[k][1], 4)))
    for met in ["f1", "auc"]:
        for cmp_name, pdB, prB in [("family_vs_seqgraph", pd_g, pr_g),
                                   ("family_vs_rule", pd_r, pr_r)]:
            dpt, lo, hi, p = paired_boot(yy, pd_f, pr_f, pdB, prB, met)
            paired_rows.append(dict(drug=drug, comparison=cmp_name, metric=met,
                                    delta=round(dpt, 4), lo=round(lo, 4), hi=round(hi, 4),
                                    p_boot=round(p, 4),
                                    sig=("yes" if (lo > 0 or hi < 0) else "no")))
    print(f"[transfer] {drug}: acc {pt['acc']:.3f} [{ci['acc'][0]:.3f},{ci['acc'][1]:.3f}]  "
          f"auc {pt['auc']:.3f} [{ci['auc'][0]:.3f},{ci['auc'][1]:.3f}]", flush=True)

pd.DataFrame(ci_rows).to_csv(f"{RESULTS}/seqgraph_transfer_ci.csv", index=False)
pd.DataFrame(paired_rows).to_csv(f"{RESULTS}/seqgraph_paired_reps.csv", index=False)

# ================================================================== BLOCK 3: QRDR association
qres = pd.read_csv(f"{BASE}/external/external_qrdr_residues.csv", index_col=0)
WT = {"gyrA_83": "S", "gyrA_87": "D", "parC_80": "S", "parC_84": "E"}
def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    ph = k / n; den = 1 + z*z/n
    c = (ph + z*z/(2*n)) / den
    hw = z*np.sqrt(ph*(1-ph)/n + z*z/(4*n*n)) / den
    return (max(0, c-hw), min(1, c+hw))
qrows = []
for drug in ["CIP", "NAL"]:
    lab = ext_lab[drug]
    df = qres.join(lab.rename("y")).dropna(subset=["y"])
    mut = np.zeros(len(df), bool)
    for col, wt in WT.items():
        v = df[col].astype(str)
        mut |= ((v != wt) & (v != "nan") & (v != "?") & (v != "")).to_numpy()
    y = df["y"].astype(int).to_numpy()
    a = int(((mut) & (y == 1)).sum()); b = int(((mut) & (y == 0)).sum())
    c = int(((~mut) & (y == 1)).sum()); dd = int(((~mut) & (y == 0)).sum())
    rate_mut, rate_wt = a/max(a+b, 1), c/max(c+dd, 1)
    ci_m, ci_w = wilson(a, a+b), wilson(c, c+dd)
    OR, p = fisher_exact([[a, b], [c, dd]])
    rd = rate_mut - rate_wt
    # bootstrap CI for risk difference
    N = len(df); rds = []
    for _ in range(NBOOT):
        idx = RNG.randint(0, N, N); mm = mut[idx]; yyy = y[idx]
        rm = (yyy[mm] == 1).mean() if mm.any() else np.nan
        rw = (yyy[~mm] == 1).mean() if (~mm).any() else np.nan
        rds.append(rm - rw)
    rds = np.array(rds); rds = rds[~np.isnan(rds)]
    qrows.append(dict(drug=drug, n=N, n_mut=int(mut.sum()), n_wt=int((~mut).sum()),
                      rate_mut=round(rate_mut, 4), mut_lo=round(ci_m[0], 4), mut_hi=round(ci_m[1], 4),
                      rate_wt=round(rate_wt, 4), wt_lo=round(ci_w[0], 4), wt_hi=round(ci_w[1], 4),
                      risk_diff=round(rd, 4), rd_lo=round(np.percentile(rds, 2.5), 4),
                      rd_hi=round(np.percentile(rds, 97.5), 4),
                      odds_ratio=round(OR, 3) if np.isfinite(OR) else np.inf,
                      fisher_p=f"{p:.2e}"))
    print(f"[qrdr] {drug}: R|mut={rate_mut:.3f} vs R|wt={rate_wt:.3f}  RD={rd:.3f}  fisher p={p:.1e}", flush=True)
pd.DataFrame(qrows).to_csv(f"{RESULTS}/seqgraph_qrdr_association_ci.csv", index=False)

# ================================================================== BLOCK 4: Stage-1 blocked-CV paired allele vs presence
d = np.load(f"{BASE}/features/accessory.npz", allow_pickle=True)
acc = pd.DataFrame(d["X"], index=d["genomes"], columns=d["genes"])
clu = pd.read_csv(f"{BASE}/lineage_clusters.csv").set_index("genome_id")
# align genomes present in all
common = [g for g in typh_lab.index if g in acc.index and g in clu.index]
acc = acc.loc[common]; lab7 = typh_lab.loc[common]
alle = typh_det.loc[common]  # allele-level determinants (0/1)
groups = clu.loc[common]["cluster_K150"].to_numpy()  # match eval_baselines.py (§2 table)
Xpres = acc.to_numpy().astype(float)
Xalle = alle.to_numpy().astype(float)
uniq = np.unique(groups)
REPS, FOLDS = 20, 5

def blocked_perrep(X, y, kind, grp, seed_reps=REPS):
    """Return list of pooled-OOF (f1, vme) per repeat; fold assignment depends only on rep seed
    (identical across feature sets -> paired). grp = lineage group per row of X (same mask as X/y)."""
    y = np.asarray(y); grp = np.asarray(grp); ug = np.unique(grp); out = []
    for rep in range(seed_reps):
        rng = np.random.RandomState(1000 + rep); gg = ug.copy(); rng.shuffle(gg)
        fold_of = {g: i % FOLDS for i, g in enumerate(gg)}
        fa = np.array([fold_of[g] for g in grp])
        oof_p = np.zeros(len(y), int); oof_pr = np.zeros(len(y)); ok = True
        for f in range(FOLDS):
            te = fa == f; tr = ~te
            if len(np.unique(y[tr])) < 2: ok = False; break
            hp, pr = H._fit_predict(X[tr], y[tr], X[te], kind)
            oof_p[te] = hp; oof_pr[te] = pr
        if not ok: out.append((np.nan, np.nan)); continue
        R = y == 1
        f1 = f1_score(y, oof_p, zero_division=0)
        vme = ((oof_p == 0) & R).sum() / max(R.sum(), 1)
        out.append((f1, vme))
    return np.array(out)

s1_rows = []
for drug in DRUGS7:
    yv = lab7[drug]; m = yv.notna().to_numpy(); yy = yv[m].astype(int).to_numpy()
    grp_m = groups[m]
    pres = blocked_perrep(Xpres[m], yy, "presence", grp_m)
    alll = blocked_perrep(Xalle[m], yy, "sparse", grp_m)
    for mi, mname in [(0, "f1"), (1, "vme")]:
        a = alll[:, mi]; p = pres[:, mi]
        ok = ~np.isnan(a) & ~np.isnan(p)
        a, p = a[ok], p[ok]
        if len(a) < 3:
            s1_rows.append(dict(drug=drug, metric=mname, allele=np.nan, presence=np.nan,
                                delta=np.nan, wilcoxon_p=np.nan, n_reps=len(a))); continue
        delta = a.mean() - p.mean()
        try: wp = wilcoxon(a, p).pvalue
        except Exception: wp = np.nan
        s1_rows.append(dict(drug=drug, metric=mname,
                            allele=round(a.mean(), 4), presence=round(p.mean(), 4),
                            delta=round(delta, 4), wilcoxon_p=round(wp, 4) if wp==wp else np.nan,
                            n_reps=len(a)))
    print(f"[stage1] {drug}: allele F1 {alll[:,0].mean():.3f} vs presence {pres[:,0].mean():.3f}", flush=True)

# aggregate paired across drugs (mean per drug already), and an overall pooled test on F1 and VME
s1 = pd.DataFrame(s1_rows)
for mname in ["f1", "vme"]:
    sub = s1[(s1.metric == mname)].dropna(subset=["allele", "presence"])
    if len(sub) >= 3:
        wp = wilcoxon(sub.allele, sub.presence).pvalue
        tp = ttest_rel(sub.allele, sub.presence).pvalue
        s1_rows.append(dict(drug="ALL(mean-over-drugs)", metric=mname,
                            allele=round(sub.allele.mean(), 4), presence=round(sub.presence.mean(), 4),
                            delta=round(sub.allele.mean()-sub.presence.mean(), 4),
                            wilcoxon_p=round(wp, 4), n_reps=len(sub)))
        print(f"[stage1 ALL] {mname}: allele {sub.allele.mean():.3f} vs presence {sub.presence.mean():.3f}  wilcoxon p={wp:.4f}")
pd.DataFrame(s1_rows).to_csv(f"{RESULTS}/seqgraph_stage1_paired.csv", index=False)

print("\n=== DONE. wrote 4 CSVs to results/ ===", flush=True)
