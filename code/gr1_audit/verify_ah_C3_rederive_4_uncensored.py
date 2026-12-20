# -*- coding: utf-8 -*-
# verify_ah_C3_rederive_4_uncensored.py
# Cau hoi: ket luan "(a) do sat nguong bi bac" co song duoc KHONG CAN con so 33 tren 34 khong.
# Ba phep do khong bi tran chan (mo ta, khong chot truoc, em goi dung ten no):
#  (A) ho so 7 thuoc cua 17 bo gen: thuoc khong bi goi khang nam o dau
#  (B) AUG lam thuoc do phu cho AMP: chung co beta lactamase that thi AUG nhich len (bang AUG con cho 1..16 duoi nguong)
#  (C) o khong gene co don ve cung bo gen khong (nhieu doc lap tung o thi khong don)
# Chi doc du lieu tho bang csv. Khong dung ham nap cua tac gia hay nguoi kiem toan.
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
samn2gca = {}
with open(ROOT + "/data/gr1_gcn/SAMN2GCA.txt", newline="", encoding="utf-8-sig") as f:
    rd = csv.reader(f, delimiter="\t"); next(rd)
    for r in rd:
        if len(r) >= 2: samn2gca[r[0].strip()] = r[1].strip()
fam = {}
with open(ROOT + "/results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    famcols = [c for c in rd.fieldnames if c not in ("cohort", "key")]
    for r in rd:
        if r["cohort"] == "internal":
            fam[r["key"]] = {c: int(float(r[c])) for c in famcols}
BLA = [c for c in famcols if c.startswith("bla")]
LOP = {"AMP": BLA, "AUG": BLA, "AXO": BLA, "FOX": BLA, "CHL": ["floR", "cat", "cmlA"], "FIS": ["sul"], "TET": ["tet"]}
for r in rows:
    g = samn2gca[r["NCBI Accession Number"].strip()]
    r["_g"] = g
    r["_call"] = {d: any(fam[g].get(x, 0) > 0 for x in REV[d]) for d in DRUGS}
    r["_mic"] = {d: float(r[d + " Rslt"]) for d in DRUGS}
    r["_c"] = {d: r[d + " Concl"] for d in DRUGS}
    # o khong gene: khang, luat sua noi khong, va bo gen khong mang ho nao cua lop thuoc ay (cho ra dung 34 o, da doi chieu)
    r["_kg"] = {d: (r["_c"][d] == "R" and not r["_call"][d] and not any(fam[g][x] > 0 for x in LOP[d])) for d in DRUGS}
n_kg = sum(sum(r["_kg"].values()) for r in rows)
G17 = [r for r in rows if any(r["_kg"].values())]
print("so o khong gene:", n_kg, "| so bo gen:", len(G17))
assert n_kg == 34 and len(G17) == 17

# ------------------------------------------------------------------ (A)
print("\n=== (A) Ho so 7 thuoc cua 17 bo gen (dau * = o khong gene; con lai la thuoc KHONG bi goi khang) ===")
mode = {}
for d in DRUGS:
    S = [r["_mic"][d] for r in rows if r["_c"][d] == "S" and not r["_call"][d]]
    mode[d] = Counter(S).most_common(1)[0][0]
print("mode cua o nhay khong gene:", {d: f"{mode[d]:g}" for d in DRUGS})
print("{:<12s} {:<5s} {:<16s} ".format("mau", "nam", "kieu hinh") + " ".join(f"{d:>7s}" for d in DRUGS))
n_other = 0; n_other_mode1 = 0; other_concl = Counter()
for r in sorted(G17, key=lambda r: r["Specimen ID"]):
    cells = []
    for d in DRUGS:
        v = f"{r['_mic'][d]:g}" + ("*" if r["_kg"][d] else "")
        cells.append(f"{v:>7s}")
        if not r["_kg"][d] and not r["_call"][d]:
            n_other += 1
            other_concl[r["_c"][d]] += 1
            if abs(math.log2(r["_mic"][d] / mode[d])) <= 1: n_other_mode1 += 1
    print("{:<12s} {:<5s} {:<16s} ".format(r["Specimen ID"], r["Data Year"], r["Resistance Pattern"]) + " ".join(cells))
print(f"trong 17 bo gen ay, o cua thuoc khong bi goi khang va khong co gene: {n_other}; ket luan: {dict(other_concl)}; "
      f"nam trong 1 nac quanh mode nhom nhay: {n_other_mode1}/{n_other}")
print("  -> neu ca khay bi day len (cay qua day chang han) thi cac thuoc con lai cung phai nhich; o day chung nam o mode.")

# ------------------------------------------------------------------ (B)
print("\n=== (B) AUG lam thuoc do phu cho o AMP khang (AUG co bang 1..32, S <= 8, I = 16, R >= 32) ===")
def blaset(g):
    return tuple(x for x in BLA if fam[g][x] > 0)
grp = defaultdict(list)
for r in rows:
    g = r["_g"]; bs = blaset(g)
    if r["_c"]["AMP"] == "S" and not bs:
        grp["AMP nhay, khong bla (nen)"].append(r["_mic"]["AUG"])
    elif r["_c"]["AMP"] == "R" and r["_kg"]["AMP"]:
        grp["AMP khang, KHONG GENE (12 o)"].append(r["_mic"]["AUG"])
    elif r["_c"]["AMP"] == "R":
        grp["AMP khang, mang " + "+".join(bs)].append(r["_mic"]["AUG"])
    else:
        grp["khac: AMP " + r["_c"]["AMP"] + ", bla " + "+".join(bs)].append(r["_mic"]["AUG"])
vals = [1, 2, 4, 8, 16, 32]
print("{:<44s} {:>5s}  ".format("nhom", "n") + " ".join(f"{'AUG=' + str(v):>7s}" for v in vals) + "   ti le AUG >= 4")
for k in sorted(grp, key=lambda k: -len(grp[k])):
    c = Counter(grp[k]); n = len(grp[k])
    print("{:<44s} {:>5d}  ".format(k, n) + " ".join(f"{c.get(float(v), 0):>7d}" for v in vals) + f"   {sum(1 for v in grp[k] if v >= 4) / n:.3f}")
a = grp["AMP khang, KHONG GENE (12 o)"]; b = grp["AMP nhay, khong bla (nen)"]
cg = [v for k, vs in grp.items() if k.startswith("AMP khang, mang") for v in vs]
try:
    from scipy.stats import mannwhitneyu, fisher_exact
    print(f"o AMP khong gene so voi nen nhay: Mann Whitney hai phia p = {mannwhitneyu(a, b, alternative='two-sided').pvalue:.3g}")
    print(f"o AMP khong gene so voi o AMP co gene: Mann Whitney hai phia p = {mannwhitneyu(a, cg, alternative='two-sided').pvalue:.3g}")
    t = [[sum(1 for v in a if v >= 4), sum(1 for v in a if v < 4)], [sum(1 for v in b if v >= 4), sum(1 for v in b if v < 4)]]
    print(f"AUG >= 4: khong gene {t[0][0]}/{len(a)}, nen nhay {t[1][0]}/{len(b)}; Fisher hai phia p = {fisher_exact(t)[1]:.3g}")
    # rieng nhom chi mang blaTEM hoac chi blaCARB (khong ampC): AUG nam o dau
except Exception as e:
    print("khong tinh duoc:", e)
print("  doc: beta lactamase lop A (TEM, CARB) day AUG tu 1 len 4..16; chung nhay that bi doc nham AMP thi AUG van o 1..2.")

# ------------------------------------------------------------------ (C)
print("\n=== (C) O khong gene co don ve cung bo gen khong ===")
# xac suat nen: voi tung thuoc, trong cac o ma luat noi khong va bo gen khong mang ho nao cua lop (S hoac R), ti le o R
p = {}; elig = defaultdict(list)
for d in DRUGS:
    el = [r for r in rows if r["_c"][d] in ("S", "R") and not r["_call"][d] and not any(fam[r["_g"]][x] > 0 for x in LOP[d])]
    k = sum(1 for r in el if r["_kg"][d])
    p[d] = k / len(el)
    for r in el: elig[r["_g"]].append(d)
    print(f"  {d}: {k} o khang trong {len(el)} o khong co ho gene nao cua lop -> p = {p[d]:.5f}")
obs = Counter(sum(r["_kg"].values()) for r in rows)
obs2 = sum(n for k, n in obs.items() if k >= 2)
print("so o khong gene moi bo gen (quan sat):", dict(sorted(obs.items())), "| bo gen co tu 2 o:", obs2)
# ky vong chinh xac so bo gen co tu 2 o neu tung o doc lap
exp2 = 0.0
for g, ds in elig.items():
    p0 = 1.0
    for d in ds: p0 *= (1 - p[d])
    p1 = sum(p[d] * p0 / (1 - p[d]) for d in ds)
    exp2 += 1 - p0 - p1
print(f"ky vong so bo gen co tu 2 o neu moi o la mot su kien doc lap (dung dung p tung thuoc): {exp2:.3f}")
# hoan vi: xao nhan R trong tung thuoc giua cac o du dieu kien, giu nguyen so o R moi thuoc
rng = random.Random(20261208)
el_by_d = {d: [g for g, ds in elig.items() if d in ds] for d in DRUGS}
k_by_d = {d: sum(1 for r in rows if r["_kg"][d]) for d in DRUGS}
B = 20000; ge = 0; mx = 0
for _ in range(B):
    cnt = Counter()
    for d in DRUGS:
        for g in rng.sample(el_by_d[d], k_by_d[d]): cnt[g] += 1
    m = sum(1 for v in cnt.values() if v >= 2)
    mx = max(mx, m)
    if m >= obs2: ge += 1
print(f"hoan vi {B} lan (giu so o khang moi thuoc, rai ngau nhien len cac bo gen khong gene): so bo gen co tu 2 o lon nhat thay duoc = {mx}; "
      f"so lan >= {obs2}: {ge} -> p <= {(ge + 1) / (B + 1):.2e}")
print("  doc: nhieu phep do roi tung o thi 34 o phai rai tren khoang 33 den 34 bo gen; that te chung don ve 17 bo gen, 9 bo gen mang tu 2 o.")
