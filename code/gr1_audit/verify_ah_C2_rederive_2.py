# -*- coding: utf-8 -*-
# verify_ah_C2_rederive_2.py
# Phan hai cua viec tinh lai C2 (dot AH). Cau hoi: phep Fisher 16/20 so voi 0/228 mang thong tin gi.
#   A. Do trung nhau theo TUNG LOP giua cot determinant NARMS va ma tran ho gene NCBI trong 228 bo gen 'con lai'
#   B. p cua Fisher la ham cua so bo gen khang-ma-trong (k) va co nhom, khong phu thuoc nguyen nhan
#   C. Doi chung gia: bien 16 bo gen NHAY, TRONG GENE thanh 'khang' bang cach lat nhan (sai so AST thuan tuy)
#      roi chay lai dung quy trinh cua ban goc -> p co khac khong
#   D. Mot phep so KHONG vong tron tren cung du lieu: ti le bo gen khang ma 0 ho, theo thoi ky
#   E. Duong chu giai thu ba (ten cot accessory) cho 16 bo gen 0 ho
#   F. Hai tap '17 bo gen' khac nhau: 17 cot NARMS trong va 17 bo gen mang 34 o
# Chi doc tep tho bang csv / numpy. Khong import ma cua du an hay cua kiem toan vien.
import sys, csv, re, math, random
from fractions import Fraction
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8")
ROOT = "C:/Users/naryl/Downloads/salmonella/salmonella"
DRUG7 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
CLASSES = ["BL", "C", "Su", "T", "Gen", "Cot"]
RX = {
    "AMP": re.compile(r"^bla"), "AXO": re.compile(r"^blaCMY|^blaCTX|^blaSHV|^blaFOX"),
    "C": re.compile(r"^floR|^cmlA|^catA"), "Su": re.compile(r"^sul"), "T": re.compile(r"^tet\("),
    "Gen": re.compile(r"^aac\(3\)|^ant\(2''\)"), "Cot": re.compile(r"^dfrA"),
}
# ho gene NCBI tuong ung voi tung lop (de so tung lop)
FAM_OF = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaFOX"],
    "AXO": ["blaCMY", "blaCTX-M", "blaSHV", "blaFOX"],
    "C": ["floR", "cmlA", "cat"], "Su": ["sul"], "T": ["tet"], "Gen": ["aac", "ant"], "Cot": ["dfrA"],
}
TOK = re.compile(r"[A-Z][a-z]*")


def hr(t):
    print()
    print("=" * 100)
    print(t)
    print("=" * 100)


def tokens(p):
    p = p.strip()
    if p.startswith("No "):
        return []
    return TOK.findall(p.replace("(I/R)", ""))


def fisher_ge(a, b, c, d):
    r1, r2, c1 = a + b, c + d, a + c
    den = math.comb(r1 + r2, c1)
    return float(sum(Fraction(math.comb(r1, x) * math.comb(r2, c1 - x), den)
                     for x in range(a, min(r1, c1) + 1)))


# ---------------------------------------------------------------- nap
with open(ROOT + "/data/gr1_gcn/source_samples.csv", newline="", encoding="utf-8-sig") as f:
    src = list(csv.DictReader(f))
m = {}
with open(ROOT + "/data/gr1_gcn/SAMN2GCA.txt", newline="", encoding="utf-8-sig") as f:
    rd = csv.reader(f, delimiter="\t")
    next(rd)
    for r in rd:
        if len(r) >= 2:
            m[r[0].strip()] = r[1].strip()
fam = {}
with open(ROOT + "/results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    FAMS = [c for c in rd.fieldnames if c not in ("cohort", "key")]
    for r in rd:
        if r["cohort"] == "internal":
            fam[r["key"]] = {c: int(float(r[c])) for c in FAMS}

G = []
for r in src:
    g = {}
    g["sid"] = r["Specimen ID"].strip()
    g["gca"] = m[r["NCBI Accession Number"].strip()]
    g["year"] = int(r["Data Year"].strip().rstrip("*"))
    g["pat"] = r["Resistance Pattern"].strip()
    g["ptok"] = tokens(r["Resistance Pattern"])
    dr = r["Resistance Determinants"].strip()
    g["det"] = [] if dr.startswith("No ") else dr.split()
    g["det_raw"] = dr
    g["concl"] = {d: r[d + " Concl"].strip() for d in DRUG7}
    g["fam"] = fam[g["gca"]]
    g["nfam"] = sum(g["fam"].values())
    G.append(g)
assert len(G) == 1167


def classify(g, concl=None, ptok=None):
    """Tra ve (R theo lop, FN theo lop) theo dinh nghia 06/12; cho phep thay kieu hinh (de lam doi chung gia)."""
    concl = g["concl"] if concl is None else concl
    ptok = g["ptok"] if ptok is None else ptok
    h = lambda k: any(RX[k].search(t) for t in g["det"])  # noqa: E731
    ampR, axoR = concl["AMP"] == "R", concl["AXO"] == "R"
    R = {"BL": ampR or axoR, "C": concl["CHL"] == "R", "Su": concl["FIS"] == "R", "T": concl["TET"] == "R",
         "Gen": "Gen" in ptok, "Cot": "Cot" in ptok}
    FN = {"BL": (ampR and not h("AMP")) or (axoR and not h("AXO")), "C": R["C"] and not h("C"),
          "Su": R["Su"] and not h("Su"), "T": R["T"] and not h("T"), "Gen": R["Gen"] and not h("Gen"),
          "Cot": R["Cot"] and not h("Cot")}
    return R, FN


for g in G:
    g["R6"], g["FN6"] = classify(g)
    g["res"] = any(g["R6"].values())
    g["d1"] = any(g["FN6"].values())
    g["Z"] = g["nfam"] == 0
    g["E"] = len(g["det"]) == 0
RES = [g for g in G if g["res"]]
D1 = [g for g in G if g["d1"]]
REST = [g for g in RES if not g["d1"]]
print("kiem lai: khang %d | D1 %d | con lai %d | 0 ho trong D1 %d | 0 ho trong con lai %d"
      % (len(RES), len(D1), len(REST), sum(g["Z"] for g in D1), sum(g["Z"] for g in REST)))
assert (len(RES), len(D1), len(REST)) == (248, 20, 228)

# ---------------------------------------------------------------- A
hr("A. TRONG 228 BO GEN 'CON LAI': moi lop khang deu co determinant NARMS. NCBI co ho tuong ung khong (tung lop)")
tot = Counter()
agree = Counter()
bad = []
for g in REST:
    ampR, axoR = g["concl"]["AMP"] == "R", g["concl"]["AXO"] == "R"
    items = []
    if ampR:
        items.append(("AMP", "AMP"))
    if axoR:
        items.append(("AXO", "AXO"))
    for c in ("C", "Su", "T", "Gen", "Cot"):
        if g["R6"][c]:
            items.append((c, c))
    for lab, key in items:
        assert any(RX[key].search(t) for t in g["det"])      # bang dinh nghia cua nhom
        tot[lab] += 1
        ok = any(g["fam"].get(f, 0) for f in FAM_OF[key])
        agree[lab] += int(ok)
        if not ok:
            bad.append((g["sid"], lab, g["det_raw"], ",".join(c for c in FAMS if g["fam"][c])))
for k in ("AMP", "AXO", "C", "Su", "T", "Gen", "Cot"):
    print("  lop %-4s: o khang co determinant NARMS = %3d | NCBI cung co ho tuong ung = %3d" % (k, tot[k], agree[k]))
print("  tong: %d / %d o trung nhau" % (sum(agree.values()), sum(tot.values())))
print("  o lech:", bad)
print("  so ho NCBI it nhat trong 228 bo gen: %d ; so determinant NARMS it nhat: %d"
      % (min(g["nfam"] for g in REST), min(len(g["det"]) for g in REST)))
print("  => trong 228 bo gen nay, 'mang 0 ho NCBI' doi hoi NCBI bo sot MOI gene ma NARMS da thay. Khong xay ra lan nao.")

# ---------------------------------------------------------------- B
hr("B. p CUA FISHER LA HAM CUA k (so bo gen khang ma 0 ho), KHONG PHU THUOC VI SAO CHUNG TRONG")
n_part = sum(1 for g in D1 if not g["Z"])        # bo gen D1 con mang ho gene
n_gene = sum(1 for g in RES if not g["Z"])       # bo gen khang co ho gene
print("  bo gen D1 con mang ho gene: %d | bo gen khang co it nhat mot ho: %d" % (n_part, n_gene))
print("  bang luon co dang [[k, %d], [0, %d]] vi bo gen khang ma 0 ho thi lop khang nao cung khong co gene:" % (n_part, n_gene - n_part))
for k in (1, 2, 3, 5, 8, 16):
    print("     k = %2d -> Fisher mot phia p = %.3e" % (k, fisher_ge(k, n_part, 0, n_gene - n_part)))
print("  => chi can 2 bo gen khang ma trong gene la p da duoi 0,001; con so 8,12e-22 chi phan anh k = 16.")

# ---------------------------------------------------------------- C
hr("C. DOI CHUNG GIA: lat nhan cua 16 bo gen NHAY va TRONG GENE (sai so AST thuan tuy), bo 16 bo gen that ra")
pure = [g for g in G if (not g["res"]) and g["Z"] and g["E"] and g["pat"] == "No resistance detected"]
print("  bo gen nhay hoan toan, 0 ho NCBI, cot NARMS trong:", len(pure))
real16 = set(g["sid"] for g in D1 if g["Z"])
rng = random.Random(20261208)
ps = []
for rep in range(200):
    pick = rng.sample(pure, 16)
    pk = set(g["sid"] for g in pick)
    flip = {}
    for g in pick:
        d = rng.choice(["AMP", "CHL", "FIS", "TET"])
        c2 = dict(g["concl"])
        c2[d] = "R"
        flip[g["sid"]] = c2
    a = b = c = d_ = 0
    for g in G:
        if g["sid"] in real16:
            continue                                  # bo 16 bo gen that ra khoi cohort gia
        R, FN = classify(g, concl=flip.get(g["sid"]))
        if not any(R.values()):
            continue
        ingrp = any(FN.values())
        if ingrp and g["Z"]:
            a += 1
        elif ingrp:
            b += 1
        elif g["Z"]:
            c += 1
        else:
            d_ += 1
    ps.append(((a, b, c, d_), fisher_ge(a, b, c, d_)))
tabs = Counter(t for t, p in ps)
print("  200 lan lap, bang 2x2 thu duoc:", dict(tabs))
print("  p nho nhat %.3e | p lon nhat %.3e" % (min(p for t, p in ps), max(p for t, p in ps)))
print("  => mot cohort ma 16 o khang-trong-gene la SAI SO DO NGAU NHIEN (khong co ghep nham mau nao) cho dung bang")
print("     [[16, 4], [0, 228]] va dung p = 8,12e-22. Phep Fisher nay khong phan biet duoc cac loi giai thich.")

# ---------------------------------------------------------------- D
hr("D. PHEP SO KHONG VONG TRON TREN CUNG DU LIEU: bo gen khang ma 0 ho, theo thoi ky (nhom khong dinh nghia bang gene)")
old = [g for g in RES if g["year"] <= 2016]
new = [g for g in RES if g["year"] >= 2017]
a, b = sum(g["Z"] for g in old), len(old)
c, d = sum(g["Z"] for g in new), len(new)
print("  2015-2016: %d / %d bo gen khang mang 0 ho = %.4f" % (a, b, a / b))
print("  2017-2022: %d / %d bo gen khang mang 0 ho = %.4f" % (c, d, c / d))
print("  Fisher mot phia (cu > moi): p = %.3e" % fisher_ge(a, b - a, c, d - c))
print("  ca hai thoi ky: %d / %d = %.4f" % (a + c, b + d, (a + c) / (b + d)))
print("  theo nam:", {y: "%d/%d" % (sum(g["Z"] for g in RES if g["year"] == y), sum(1 for g in RES if g["year"] == y))
                     for y in sorted(set(g["year"] for g in G))})

# ---------------------------------------------------------------- E
hr("E. DUONG CHU GIAI THU BA: cot accessory co TEN gene khang (ten do pipeline lap pan-genome dat)")
import numpy as np  # noqa: E402
z = np.load(ROOT + "/data/gr1_gcn/accessory_original.npz", allow_pickle=True)
genomes = [str(x) for x in z["genomes"]]
genes = [str(x) for x in z["genes"]]
X = z["X"]
pos = {k: i for i, k in enumerate(genomes)}
assert set(genomes) == set(g["gca"] for g in G)
AMRNAME = re.compile(r"^(tet\(|tetR\(|sul[123]$|bla|floR$|aadA|aadB$|aph\(|aac\(3\)|dfrA|cmlA|mph\(|aph\(4\))")
cols_all = [j for j, n in enumerate(genes) if AMRNAME.search(n)]
print("  cot accessory co ten gene khang:", len(cols_all))
print("  ", [(genes[j], int(X[:, j].sum())) for j in cols_all])
# cot co mat o hon mot nua cohort la gene nhiem sac the (vi du 'aadA' co o 1165/1167 bo gen), khong phai gene thu nhan
cols = [j for j in cols_all if X[:, j].mean() <= 0.5]
print("  bo cot co tan suat tren 50%% (gene nhiem sac the): %s -> con %d cot"
      % ([genes[j] for j in cols_all if X[:, j].mean() > 0.5], len(cols)))
rows = np.array([pos[g["gca"]] for g in G])
cnt = X[rows][:, cols].sum(axis=1)
for g, v in zip(G, cnt):
    g["nacc_amr"] = int(v)
Z16 = [g for g in D1 if g["Z"]]
print("  16 bo gen 0 ho NCBI: so cot accessory ten gene khang =", sorted(g["nacc_amr"] for g in Z16))
print("  4 bo gen D1 con mang ho :", [(g["sid"], g["nacc_amr"]) for g in D1 if not g["Z"]])
v228 = sorted(g["nacc_amr"] for g in REST)
print("  228 bo gen con lai      : nho nhat %d | trung vi %d | lon nhat %d | so bo gen bang 0: %d"
      % (v228[0], v228[len(v228) // 2], v228[-1], sum(1 for x in v228 if x == 0)))
sus = [g["nacc_amr"] for g in G if not g["res"]]
print("  919 bo gen khong khang  : so bo gen co it nhat mot cot nhu vay: %d / %d" % (sum(1 for x in sus if x > 0), len(sus)))
zero228 = [g for g in REST if g["nacc_amr"] == 0]
print("  bo gen con lai ma 0 cot ten gene khang: %d ; determinant NARMS cua chung (dem):" % len(zero228))
print("    ", dict(Counter(g["det_raw"] for g in zero228).most_common(12)))
print("  (duong nay CHI thay gene co ten trong pan-genome: tet, sul, floR, aph, aadA1, dfrA, blaTEM...; blaCMY va blaCARB")
print("   khong co cot mang ten, nen no la doi chieu mot chieu: 16 bo gen 0 ho NCBI cung khong co cot ten gene khang nao.)")

# ---------------------------------------------------------------- F
hr("F. HAI TAP '17 BO GEN' KHONG TRUNG NHAU")
REV = {"AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA"],
       "AUG": ["blaCMY"], "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX"], "FOX": ["blaCMY", "blaFOX"],
       "CHL": ["floR", "cat", "cmlA"], "FIS": ["sul"], "TET": ["tet"]}   # danh muc sua, chi giu ho co cot trong ma tran
for g in G:
    g["miss"] = [d for d in DRUG7 if g["concl"][d] == "R" and not any(g["fam"].get(f, 0) for f in REV[d])]
allmiss = sum(len(g["miss"]) for g in G)
S_E = set(g["sid"] for g in D1 if g["E"])
S_M = set(g["sid"] for g in D1 if g["miss"])
print("  tong o bo sot (luat sua, 7 thuoc): %d | so bo gen co o bo sot: %d" % (allmiss, sum(1 for g in G if g["miss"])))
print("  17 bo gen D1 co cot NARMS trong      :", len(S_E))
print("  17 bo gen D1 mang o bo sot (34 o)    :", len(S_M), "| so o:", sum(len(g["miss"]) for g in D1))
print("  giao:", len(S_E & S_M), "| chi 'cot trong':", sorted(S_E - S_M), "| chi 'mang o bo sot':", sorted(S_M - S_E))
for g in D1:
    if g["sid"] in (S_E ^ S_M):
        print("     %s nam %d | kieu hinh %s | NARMS: %s | NCBI: %s | o bo sot: %s"
              % (g["sid"], g["year"], g["pat"], g["det_raw"], ",".join(c for c in FAMS if g["fam"][c]), g["miss"]))
m17 = [g for g in D1 if g["miss"]]
print("  trong 17 bo gen mang 34 o: mang 0 ho NCBI %d | cot NARMS trong %d | thuoc 2015-2016 %d | so o cua 16 bo gen 0 ho: %d"
      % (sum(g["Z"] for g in m17), sum(g["E"] for g in m17), sum(g["year"] <= 2016 for g in m17),
         sum(len(g["miss"]) for g in m17 if g["Z"])))
