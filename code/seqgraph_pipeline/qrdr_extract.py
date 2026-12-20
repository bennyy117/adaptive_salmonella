"""Stage 3b: extract REAL QRDR point mutations (gyrA S83/D87, parC S80/E84) from the
actual gyrA/parC protein sequences of the external genomes (targeted sequence download),
via a conserved-anchor method. Output external_qrdr.csv (genome x QRDR-residue features)."""
import requests, urllib.parse, time, json, collections
import numpy as np, pandas as pd
API = "https://www.bv-brc.org/api"; H = {"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded"}
BASE = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"

PRODUCTS = {"gyrA": "DNA gyrase subunit A",            # phrase w/o EC (parens break RQL)
            "parC": "DNA topoisomerase IV subunit A"}
# wild-type residue + 1-based QRDR positions
QRDR = {"gyrA": {83: "S", 87: "D"}, "parC": {80: "S", 84: "E"}}

def post(ep, body, tries=4):
    for t in range(tries):
        try:
            r = requests.post(f"{API}/{ep}/", data=body, headers=H, timeout=180)
            if r.status_code == 200: return r.json()
        except Exception: pass
        time.sleep(2 + 3 * t)
    return []
def batches(l, n):
    for i in range(0, len(l), n): yield l[i:i+n]

ext_lab = pd.read_csv(f"{BASE}/external/external_labels.csv", index_col=0)
ext_lab.index = ext_lab.index.astype(str)
ext_lab = ext_lab[~ext_lab.index.duplicated()]
gids = list(ext_lab.index[ext_lab[["CIP", "NAL"]].notna().any(axis=1)])
print("genomes needing QRDR:", len(gids), flush=True)

# ---- 1. genome_feature: genome_id -> md5 for gyrA/parC ----
g2md5 = {gene: {} for gene in PRODUCTS}
md5set = set()
for gene, prod in PRODUCTS.items():
    pe = urllib.parse.quote('"%s"' % prod)
    for bt in batches(gids, 40):
        idl = ",".join(bt)
        js = post("genome_feature",
                  "and(in(genome_id,(%s)),eq(product,%s))&select(genome_id,aa_sequence_md5)&limit(20000)" % (idl, pe))
        for x in js:
            m = x.get("aa_sequence_md5");
            if m: g2md5[gene][x["genome_id"]] = m; md5set.add(m)
    print(f"{gene}: {len(g2md5[gene])} genomes mapped", flush=True)

# ---- 2. fetch unique sequences ----
md5seq = {}
md5list = list(md5set)
for bt in batches(md5list, 50):
    js = post("feature_sequence", "in(md5,(%s))&select(md5,sequence)&limit(5000)" % ",".join(bt))
    for x in js: md5seq[x["md5"]] = x["sequence"]
print("unique sequences fetched:", len(md5seq), "/", len(md5list), flush=True)

# ---- 3. reference + anchors (from modal wild-type sequence) ----
def build_anchor(gene):
    seqs = [md5seq[m] for m in g2md5[gene].values() if m in md5seq]
    ref = collections.Counter(seqs).most_common(1)[0][0]     # consensus wild-type
    anchors = {}
    for pos in QRDR[gene]:
        i = pos - 1
        anchors[pos] = (ref[max(0, i-8):i], ref[i])           # (8-residue N-flank, ref residue)
    return ref, anchors
def read_res(seq, anchor):
    flank, refres = anchor
    j = seq.find(flank)
    if j < 0: return None
    k = j + len(flank)
    return seq[k] if k < len(seq) else None

feat = {}
for gene in PRODUCTS:
    ref, anchors = build_anchor(gene)
    ok_wt = all(anchors[p][1] == QRDR[gene][p] for p in QRDR[gene])
    print(f"{gene} consensus QRDR residues match wild-type: {ok_wt} ; positions {[(p,anchors[p][1]) for p in QRDR[gene]]}", flush=True)
    for g in gids:
        m = g2md5[gene].get(g); s = md5seq.get(m) if m else None
        for pos, wt in QRDR[gene].items():
            col = f"{gene}_{pos}"
            res = read_res(s, anchors[pos]) if s else None
            feat.setdefault(g, {})[col] = res

Q = pd.DataFrame.from_dict(feat, orient="index").reindex(gids)
# encode: mutant (1) vs wild-type (0); unknown -> NaN
enc = pd.DataFrame(index=gids)
for gene in PRODUCTS:
    for pos, wt in QRDR[gene].items():
        col = f"{gene}_{pos}"
        enc[col + "_mut"] = (Q[col].notna() & (Q[col] != wt)).astype(float)
        enc.loc[Q[col].isna(), col + "_mut"] = np.nan
enc["any_QRDR_mut"] = enc.filter(like="_mut").max(axis=1)
Q.to_csv(f"{BASE}/external/external_qrdr_residues.csv")
enc.to_csv(f"{BASE}/external/external_qrdr.csv")
print("\nQRDR mutation prevalence (mutant fraction):", flush=True)
for c in enc.columns:
    print(f"   {c}: {np.nanmean(enc[c].to_numpy()):.3f}  (n_obs={int(enc[c].notna().sum())})", flush=True)
# association with CIP/NAL resistance
for drug in ["CIP", "NAL"]:
    y = ext_lab[drug].reindex(gids)
    d = pd.DataFrame({"y": y, "mut": enc["any_QRDR_mut"]}).dropna()
    if len(d):
        r_mut = d[d.mut == 1]["y"].mean(); r_wt = d[d.mut == 0]["y"].mean()
        print(f"{drug}: R-rate | QRDR-mut={r_mut:.2f}  wild-type={r_wt:.2f}  (n={len(d)})", flush=True)
print("saved external_qrdr.csv", flush=True)
