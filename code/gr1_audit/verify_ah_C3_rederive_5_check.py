# -*- coding: utf-8 -*-
# verify_ah_C3_rederive_5_check.py
# Kiem lai hai cau em dinh viet: (1) 10 o lech khoi mode nhom nhay trong 17 bo gen co phai deu la AUG khong,
# (2) hoan vi voi hat khac va dem theo LOP thuoc (BL, C, Su, T) thay vi theo thuoc, de 4 thuoc beta lactam khong bi dem lap.
import sys, csv, math, random
from collections import Counter, defaultdict
sys.stdout.reconfigure(encoding="utf-8")
ROOT = sys.argv[1] if len(sys.argv) > 1 else "C:/Users/naryl/Downloads/salmonella/salmonella"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
sys.path.insert(0, ROOT + "/code/seqgraph_pipeline")
import canon as CN
REV = {d: list(CN.FAM_DRUG[d]) for d in DRUGS}
REV["AXO"] = [f for f in REV["AXO"] if f != "blaHERA"]
with open(ROOT + "/data/gr1_gcn/source_samples.csv", newline="", encoding="utf-8-sig") as f:
    rows = list(csv.DictReader(f))
m = {}
with open(ROOT + "/data/gr1_gcn/SAMN2GCA.txt", newline="", encoding="utf-8-sig") as f:
    rd = csv.reader(f, delimiter="\t"); next(rd)
    for r in rd:
        if len(r) >= 2: m[r[0].strip()] = r[1].strip()
fam = {}
with open(ROOT + "/results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    famcols = [c for c in rd.fieldnames if c not in ("cohort", "key")]
    for r in rd:
        if r["cohort"] == "internal": fam[r["key"]] = {c: int(float(r[c])) for c in famcols}
BLA = [c for c in famcols if c.startswith("bla")]
LOP = {"AMP": BLA, "AUG": BLA, "AXO": BLA, "FOX": BLA, "CHL": ["floR", "cat", "cmlA"], "FIS": ["sul"], "TET": ["tet"]}
TEN = {"AMP": "BL", "AUG": "BL", "AXO": "BL", "FOX": "BL", "CHL": "C", "FIS": "Su", "TET": "T"}
for r in rows:
    g = m[r["NCBI Accession Number"].strip()]; r["_g"] = g
    r["_call"] = {d: any(fam[g].get(x, 0) > 0 for x in REV[d]) for d in DRUGS}
    r["_free"] = {d: not any(fam[g][x] > 0 for x in LOP[d]) for d in DRUGS}
    r["_mic"] = {d: float(r[d + " Rslt"]) for d in DRUGS}
    r["_kg"] = {d: r[d + " Concl"] == "R" and not r["_call"][d] and r["_free"][d] for d in DRUGS}
mode = {d: Counter(r["_mic"][d] for r in rows if r[d + " Concl"] == "S" and not r["_call"][d]).most_common(1)[0][0] for d in DRUGS}
G17 = [r for r in rows if any(r["_kg"].values())]
lech = Counter(); tot = Counter()
for r in G17:
    for d in DRUGS:
        if not r["_kg"][d] and not r["_call"][d]:
            tot[d] += 1
            if abs(math.log2(r["_mic"][d] / mode[d])) > 1: lech[(d, r["_mic"][d], r["_kg"]["AMP"])] += 1
print("(1) o cua thuoc khong bi goi khang trong 17 bo gen, theo thuoc:", dict(tot), "| tong", sum(tot.values()))
print("    o lech qua 1 nac khoi mode nhom nhay (thuoc, MIC, bo gen co o AMP khong gene khong):", dict(lech))
print("    tat ca o lech deu la AUG cua bo gen co o AMP khong gene:", all(k[0] == "AUG" and k[2] for k in lech), "| so o lech:", sum(lech.values()))

# (2) dem theo lop
print("\n(2) don ve cung bo gen, dem theo LOP thuoc")
evt = defaultdict(set); elig = defaultdict(set)
for r in rows:
    for d in DRUGS:
        if r[d + " Concl"] in ("S", "R") and not r["_call"][d] and r["_free"][d]:
            elig[TEN[d]].add(r["_g"])
            if r["_kg"][d]: evt[TEN[d]].add(r["_g"])
for L in ["BL", "C", "Su", "T"]:
    print(f"    {L}: {len(evt[L])} bo gen co o khong gene tren {len(elig[L])} bo gen khong mang ho nao cua lop")
cnt = Counter()
for L in evt:
    for g in evt[L]: cnt[g] += 1
obs = sum(1 for v in cnt.values() if v >= 2)
print("    so lop co o khong gene moi bo gen:", dict(sorted(Counter(cnt.values()).items())), "| bo gen co tu 2 lop:", obs)
for seed in (1, 20261208, 777):
    rng = random.Random(seed); B = 20000; ge = 0; mx = 0; tong = 0
    pools = {L: sorted(elig[L]) for L in evt}
    for _ in range(B):
        c = Counter()
        for L in evt:
            for g in rng.sample(pools[L], len(evt[L])): c[g] += 1
        k = sum(1 for v in c.values() if v >= 2); tong += k; mx = max(mx, k); ge += (k >= obs)
    print(f"    hat {seed}: trung binh {tong / B:.3f} bo gen co tu 2 lop, lon nhat {mx}, so lan >= {obs}: {ge} -> p <= {(ge + 1) / (B + 1):.1e}")
