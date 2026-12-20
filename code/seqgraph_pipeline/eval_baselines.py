"""Stage 1 honest baselines: gene-presence vs allele-resolved vs gene-collapsed
determinants vs rule-based lookup, under random CV and lineage-blocked CV, with
clinical metrics.  Output: results table CSV."""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad")
import harness as H

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
acc, labels, da, dg, clu = H.load()
assert clu is not None, "lineage_clusters.csv not ready yet"
groups_all = clu["cluster_K150"].reindex(acc.index).to_numpy()  # sub-lineage blocking

FSETS = {"presence": (acc, "presence"),
         "determ_allele": (da, "sparse"),
         "determ_gene": (dg, "sparse")}

rows = []
t0 = time.time()
for drug in DRUGS:
    y = labels[drug]
    mask = y.notna().to_numpy()
    yv = y[mask].astype(int).to_numpy()
    groups = groups_all[mask]
    for fname, (Xdf, kind) in FSETS.items():
        X = Xdf.reindex(acc.index).to_numpy().astype(float)[mask]
        rnd = H.eval_random(X, yv, kind)
        blk = H.eval_blocked(X, yv, groups, kind)
        def g(dct, k): return dct[k][0] if dct and k in dct else np.nan
        rows.append(dict(drug=drug, features=fname, n_R=int(yv.sum()), n=len(yv),
            rnd_f1=g(rnd,"f1"), rnd_bacc=g(rnd,"bacc"), rnd_auc=g(rnd,"auc"),
            rnd_vme=g(rnd,"vme"), rnd_me=g(rnd,"me"),
            blk_f1=g(blk,"f1"), blk_bacc=g(blk,"bacc"), blk_auc=g(blk,"auc"),
            blk_vme=g(blk,"vme"), blk_me=g(blk,"me"),
            f1_drop=g(rnd,"f1")-g(blk,"f1")))
        print(f"{drug:4s} {fname:14s} rndF1={g(rnd,'f1'):.3f} blkF1={g(blk,'f1'):.3f} "
              f"drop={g(rnd,'f1')-g(blk,'f1'):+.3f}  ({time.time()-t0:.0f}s)", flush=True)
    # rule-based lookup (deterministic, lineage-independent)
    dg_sub = dg.reindex(acc.index).iloc[np.where(mask)[0]]
    rp = H.rule_predict(None, dg_sub, drug)
    m = H.clin_metrics(yv, rp)
    rows.append(dict(drug=drug, features="rule_lookup", n_R=int(yv.sum()), n=len(yv),
        rnd_f1=m["f1"], rnd_bacc=m["bacc"], rnd_vme=m["vme"], rnd_me=m["me"],
        blk_f1=m["f1"], blk_bacc=m["bacc"], blk_vme=m["vme"], blk_me=m["me"], f1_drop=0.0))
    print(f"{drug:4s} rule_lookup    F1={m['f1']:.3f} bacc={m['bacc']:.3f} VME={m['vme']:.3f} ME={m['me']:.3f}", flush=True)

out = pd.DataFrame(rows)
out.to_csv(f"{H.BASE}/stage1_baselines.csv", index=False)
print("\n=== summary (mean over 7 drugs) ===")
print(out.groupby("features")[["rnd_f1","blk_f1","f1_drop","blk_vme","blk_me"]].mean().round(3))
print("\nwrote stage1_baselines.csv  %.0fs" % (time.time()-t0))
