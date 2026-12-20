# -*- coding: utf-8 -*-
# verify_ah_C2_rederive_1.py
# Tinh lai menh de C2 cua dot AH bang mot duong thu ba.
# Chi doc tep tho bang module csv cua Python. KHONG dung cat.py, common.py, cohort.py,
# part_ah*.py hay audit_ah_*.py. Fisher tinh bang so nguyen chinh xac (math.comb + Fraction),
# khong goi scipy o buoc chinh (scipy chi dung de doi chieu o cuoi).
#
# Ba cach dung nhom "20 bo gen":
#   D1 = dinh nghia sau lop cua dot 06/12 (bang regex trong PREREGISTRATION.md cua gr1_residual_20261206)
#   D2 = duong thu ba that su: dung cot 'Predictive Resistance Pattern' do chinh NARMS suy tu determinant,
#        so voi 'Resistance Pattern' (khong dung bang regex nao cua du an)
#   D3 = luat tra gene da sua tren ma tran ho gene NCBI, 7 thuoc chinh (o bo sot)
import sys, csv, re, math, ast, os
from fractions import Fraction
from collections import Counter, OrderedDict

sys.stdout.reconfigure(encoding="utf-8")

ROOT = "C:/Users/naryl/Downloads/salmonella/salmonella"
F_SRC = ROOT + "/data/gr1_gcn/source_samples.csv"
F_MAP = ROOT + "/data/gr1_gcn/SAMN2GCA.txt"
F_FAM = ROOT + "/results/gr1_reannot_20261120/unified_family_amr.csv"
F_RAW = ROOT + "/results/gr1_reannot_20261120/unified_raw_calls.csv"
F_CANON = ROOT + "/code/seqgraph_pipeline/canon.py"
OUT = ROOT + "/results/gr1_audit_20261208"

DRUG7 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]


def hr(t):
    print()
    print("=" * 100)
    print(t)
    print("=" * 100)


# ----------------------------------------------------------------------------------------------
# 1. Doc tep tho
# ----------------------------------------------------------------------------------------------
hr("1. DOC TEP THO")
with open(F_SRC, newline="", encoding="utf-8-sig") as f:
    src = list(csv.DictReader(f))
print("source_samples.csv: so dong =", len(src))
assert len(src) == 1167

samn2gca = {}
with open(F_MAP, newline="", encoding="utf-8-sig") as f:
    rd = csv.reader(f, delimiter="\t")
    head = next(rd)
    for r in rd:
        if len(r) >= 2 and r[0].strip():
            assert r[0].strip() not in samn2gca
            samn2gca[r[0].strip()] = r[1].strip()
print("SAMN2GCA.txt: so cap =", len(samn2gca), "| tieu de =", head)

fam_int = {}
with open(F_FAM, newline="", encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    FAMS = [c for c in rd.fieldnames if c not in ("cohort", "key")]
    n_ext = 0
    for r in rd:
        if r["cohort"] == "internal":
            assert r["key"] not in fam_int
            fam_int[r["key"]] = {c: int(float(r[c])) for c in FAMS}
        else:
            n_ext += 1
print("unified_family_amr.csv: so cot ho gene =", len(FAMS), "| noi bo =", len(fam_int), "| ngoai =", n_ext)
assert len(FAMS) == 30 and len(fam_int) == 1167
vals = Counter(v for d in fam_int.values() for v in d.values())
print("gia tri trong ma tran ho gene noi bo:", dict(vals))

# danh muc goc doc tu canon.py bang ast (khong import, khong chay ma cua du an)
with open(F_CANON, encoding="utf-8") as f:
    tree = ast.parse(f.read())
FAM_DRUG = None
for node in tree.body:
    if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "FAM_DRUG" for t in node.targets):
        FAM_DRUG = ast.literal_eval(node.value)
assert FAM_DRUG is not None
REV = {d: list(v) for d, v in FAM_DRUG.items()}
REV["AXO"].remove("blaHERA")
REV["CIP"].remove("gyrA")
REV["GEN"].remove("aph")
REV["GEN"].append("ant")
print("danh muc goc  (7 thuoc):", {d: FAM_DRUG[d] for d in DRUG7})
print("danh muc sua  (7 thuoc):", {d: REV[d] for d in DRUG7})
print("khac nhau goc/sua tren 7 thuoc chinh:", {d: (FAM_DRUG[d], REV[d]) for d in DRUG7 if FAM_DRUG[d] != REV[d]})

# ----------------------------------------------------------------------------------------------
# 2. Dung bang bo gen
# ----------------------------------------------------------------------------------------------
hr("2. BANG BO GEN (noi tu Specimen ID -> BioSample -> GenBank -> ma tran ho gene)")
TOK = re.compile(r"[A-Z][a-z]*")


def tokens(pat):
    p = pat.strip()
    if p in ("No resistance detected", "No determinants detected", ""):
        return []
    p = p.replace("(I/R)", "")
    return TOK.findall(p)


G = []
n_nojoin = 0
for r in src:
    sid = r["Specimen ID"].strip()
    samn = r["NCBI Accession Number"].strip()
    gca = samn2gca.get(samn)
    fam = fam_int.get(gca) if gca else None
    if fam is None:
        n_nojoin += 1
    det_raw = r["Resistance Determinants"].strip()
    det = [] if det_raw == "No determinants detected" else det_raw.split()
    g = OrderedDict()
    g["sid"] = sid
    g["samn"] = samn
    g["gca"] = gca
    g["year"] = int(r["Data Year"].strip().rstrip("*"))
    g["pat"] = r["Resistance Pattern"].strip()
    g["ptok"] = tokens(r["Resistance Pattern"])
    g["pred"] = r["Predictive Resistance Pattern"].strip()
    g["predtok"] = tokens(r["Predictive Resistance Pattern"])
    g["det_raw"] = det_raw
    g["det"] = det
    g["concl"] = {d: r[d + " Concl"].strip() for d in DRUG7}
    g["mic"] = {d: r[d + " Rslt"].strip() for d in DRUG7}
    g["fam"] = fam
    g["nfam"] = sum(fam.values()) if fam is not None else None
    g["famlist"] = [c for c in FAMS if fam[c]] if fam is not None else None
    G.append(g)
print("bo gen khong noi duoc voi ma tran ho gene:", n_nojoin)
assert n_nojoin == 0
print("so GenBank id khac nhau:", len(set(g["gca"] for g in G)))
assert len(set(g["gca"] for g in G)) == 1167

# kiem: token kieu hinh trung voi cot Concl
T2D = {"A": "AMP", "Au": "AUG", "Cx": "AXO", "C": "CHL", "Su": "FIS", "Fox": "FOX", "T": "TET"}
mism = 0
for g in G:
    for t, d in T2D.items():
        if (t in g["ptok"]) != (g["concl"][d] == "R"):
            mism += 1
print("so cho token cua 'Resistance Pattern' KHONG trung voi Concl == R tren 7 thuoc:", mism)
nR = {d: sum(g["concl"][d] == "R" for g in G) for d in DRUG7}
print("so o khang (Concl == R) theo thuoc:", nR, "| tong =", sum(nR.values()))
print("nam:", dict(sorted(Counter(g["year"] for g in G).items())))
print("thoi ky cu 2015-2016:", sum(g["year"] <= 2016 for g in G), "| thoi ky moi 2017-2022:", sum(g["year"] >= 2017 for g in G))

# ----------------------------------------------------------------------------------------------
# 3. Dinh nghia D1: sau lop cua dot 06/12, tren cot determinant cua NARMS
# ----------------------------------------------------------------------------------------------
hr("3. D1 = DINH NGHIA SAU LOP 06/12 TREN COT DETERMINANT CUA NARMS")
RX = {
    "AMP": re.compile(r"^bla"),
    "AXO": re.compile(r"^blaCMY|^blaCTX|^blaSHV|^blaFOX"),
    "C": re.compile(r"^floR|^cmlA|^catA"),
    "Su": re.compile(r"^sul"),
    "T": re.compile(r"^tet\("),
    "Gen": re.compile(r"^aac\(3\)|^ant\(2''\)"),
    "Cot": re.compile(r"^dfrA"),
}


def has(g, key):
    return any(RX[key].search(t) for t in g["det"])


CLASSES = ["BL", "C", "Su", "T", "Gen", "Cot"]
for g in G:
    R = {}
    FN = {}
    ampR = g["concl"]["AMP"] == "R"
    axoR = g["concl"]["AXO"] == "R"
    R["BL"] = ampR or axoR
    FN["BL"] = (ampR and not has(g, "AMP")) or (axoR and not has(g, "AXO"))
    R["C"] = g["concl"]["CHL"] == "R"
    FN["C"] = R["C"] and not has(g, "C")
    R["Su"] = g["concl"]["FIS"] == "R"
    FN["Su"] = R["Su"] and not has(g, "Su")
    R["T"] = g["concl"]["TET"] == "R"
    FN["T"] = R["T"] and not has(g, "T")
    R["Gen"] = "Gen" in g["ptok"]
    FN["Gen"] = R["Gen"] and not has(g, "Gen")
    R["Cot"] = "Cot" in g["ptok"]
    FN["Cot"] = R["Cot"] and not has(g, "Cot")
    g["R6"] = R
    g["FN6"] = FN
    g["nR6"] = sum(R.values())
    g["nFN6"] = sum(FN.values())
    g["d1"] = g["nFN6"] >= 1
    g["res6"] = g["nR6"] >= 1
    g["E"] = len(g["det"]) == 0           # cot determinant cua NARMS trong
    g["Z"] = g["nfam"] == 0               # 0 ho gene trong ma tran NCBI

D1 = [g for g in G if g["d1"]]
print("so bo gen co it nhat mot lop khang ma cot determinant khong giai thich (D1):", len(D1))
print("phan bo so lop hut:", dict(sorted(Counter(g["nFN6"] for g in D1).items())))
print("o FN theo lop:", {c: sum(g["FN6"][c] for g in G) for c in CLASSES})
print("o khang theo lop:", {c: sum(g["R6"][c] for g in G) for c in CLASSES})
RES6 = [g for g in G if g["res6"]]
print("so bo gen khang it nhat mot trong sau lop:", len(RES6))
print()
print("%-13s %-5s %-22s %-4s %-5s %-48s %s" % ("sid", "nam", "kieu hinh", "nFN", "nfam", "determinant NARMS", "ho gene NCBI"))
for g in sorted(D1, key=lambda x: x["sid"]):
    print("%-13s %-5d %-22s %-4d %-5d %-48s %s" % (
        g["sid"], g["year"], g["pat"], g["nFN6"], g["nfam"],
        (g["det_raw"] if g["det"] else "(trong)")[:48], ",".join(g["famlist"]) or "(0 ho)"))
print()
print("lop hut cua tung bo gen D1:")
for g in sorted(D1, key=lambda x: x["sid"]):
    print("  %-13s hut: %-14s | khang: %s" % (g["sid"], ",".join(c for c in CLASSES if g["FN6"][c]),
                                             ",".join(c for c in CLASSES if g["R6"][c])))

# ----------------------------------------------------------------------------------------------
# 4. D2: duong thu ba, dung du doan cua chinh NARMS
# ----------------------------------------------------------------------------------------------
hr("4. D2 = DUONG THU BA: token kieu hinh KHONG nam trong 'Predictive Resistance Pattern' cua NARMS")
# token cua sau lop: BL = A hoac Cx ; C ; Su ; T ; Gen ; Cot
SIX_TOK = ["A", "Cx", "C", "Su", "T", "Gen", "Cot"]
for g in G:
    un = [t for t in SIX_TOK if t in g["ptok"] and t not in g["predtok"]]
    g["d2_un"] = un
    g["d2"] = len(un) >= 1
    g["res_tok6"] = any(t in g["ptok"] for t in SIX_TOK)
D2 = [g for g in G if g["d2"]]
s1 = set(g["sid"] for g in D1)
s2 = set(g["sid"] for g in D2)
print("so bo gen D2:", len(D2), "| giao voi D1:", len(s1 & s2), "| chi D1:", sorted(s1 - s2), "| chi D2:", sorted(s2 - s1))
print("so bo gen khang it nhat mot token trong 7 token cua sau lop:", sum(g["res_tok6"] for g in G),
      "| trung voi res6:", sum(g["res_tok6"] == g["res6"] for g in G), "/ 1167")
for g in G:
    if g["sid"] in (s1 ^ s2):
        print("  LECH:", g["sid"], "| kieu hinh", g["pat"], "| du doan NARMS", g["pred"], "| determinant", g["det_raw"],
              "| D1 hut", [c for c in CLASSES if g["FN6"][c]], "| D2 thieu", g["d2_un"])

# ----------------------------------------------------------------------------------------------
# 5. D3: luat tra gene tren ma tran NCBI, 7 thuoc chinh
# ----------------------------------------------------------------------------------------------
hr("5. D3 = LUAT TRA GENE (ma tran ho gene NCBI), 7 THUOC CHINH, NHAN R=1 S=0 I=bo")


def rule(g, d, cat):
    return any(g["fam"].get(f, 0) for f in cat[d])


for name, cat in (("goc", FAM_DRUG), ("sua", REV)):
    miss = [(g, d) for g in G for d in DRUG7 if g["concl"][d] == "R" and not rule(g, d, cat)]
    fa = [(g, d) for g in G for d in DRUG7 if g["concl"][d] == "S" and rule(g, d, cat)]
    nres = sum(g["concl"][d] == "R" for g in G for d in DRUG7)
    gm = sorted(set(g["sid"] for g, d in miss))
    print("danh muc %s: o khang = %d | bo sot = %d (%.4f) | bao nham = %d | so bo gen co it nhat mot o bo sot = %d"
          % (name, nres, len(miss), len(miss) / nres, len(fa), len(gm)))
    print("   bo sot theo thuoc:", dict(Counter(d for g, d in miss)))
    if name == "sua":
        MISS = miss
for g in G:
    g["miss7"] = [d for d in DRUG7 if g["concl"][d] == "R" and not rule(g, d, REV)]
    g["d3"] = len(g["miss7"]) >= 1
    g["res7"] = any(g["concl"][d] == "R" for d in DRUG7)
D3 = [g for g in G if g["d3"]]
s3 = set(g["sid"] for g in D3)
print()
print("so bo gen co it nhat mot o bo sot theo luat sua, 7 thuoc (D3):", len(D3))
print("D3 giao D1:", len(s3 & s1), "| D1 khong co o bo sot nao (D1 tru D3):", sorted(s1 - s3), "| D3 ngoai D1:", sorted(s3 - s1))
in_d1 = [(g, d) for g, d in MISS if g["sid"] in s1]
print("o bo sot nam trong 20 bo gen D1: %d / %d | so bo gen D1 mang cac o ay: %d"
      % (len(in_d1), len(MISS), len(set(g["sid"] for g, d in in_d1))))
print("o bo sot ngoai D1:", [(g["sid"], d, g["mic"][d], ",".join(g["famlist"])) for g, d in MISS if g["sid"] not in s1])
for g in G:
    if g["sid"] in (s1 - s3):
        print("  D1 nhung khong co o bo sot:", g["sid"], g["year"], "| kieu hinh", g["pat"], "| NARMS:", g["det_raw"],
              "| NCBI:", ",".join(g["famlist"]), "| nfam", g["nfam"], "| lop hut theo NARMS:", [c for c in CLASSES if g["FN6"][c]])
print("so bo gen khang it nhat mot trong 7 thuoc chinh (res7):", sum(g["res7"] for g in G),
      "| res7 va res6 khac nhau o:", [(g["sid"], g["pat"]) for g in G if g["res7"] != g["res6"]])

# ----------------------------------------------------------------------------------------------
# 6. Dem cho C2
# ----------------------------------------------------------------------------------------------
hr("6. DEM CHO C2")


def hyper_p(a, b, c, d):
    """Bang 2x2 [[a,b],[c,d]]. Tra ve (p mot phia 'lon hon', p hai phia, p mot phia 'nho hon') bang phan so chinh xac."""
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    den = math.comb(n, c1)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    pm = {x: Fraction(math.comb(r1, x) * math.comb(r2, c1 - x), den) for x in range(lo, hi + 1)}
    assert sum(pm.values()) == 1
    p_obs = pm[a]
    p_ge = sum(v for x, v in pm.items() if x >= a)
    p_le = sum(v for x, v in pm.items() if x <= a)
    p_two = sum(v for v in pm.values() if v <= p_obs)
    return float(p_ge), float(p_two), float(p_le)


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (mid - half, mid + half)


def table(grp, bg, lab):
    """grp = tap 'nhom', bg = tap nen (bo gen khang). In bang nhom x (0 ho gene)."""
    gs = set(g["sid"] for g in grp)
    inn = [g for g in bg if g["sid"] in gs]
    out = [g for g in bg if g["sid"] not in gs]
    a = sum(g["Z"] for g in inn)
    b = len(inn) - a
    c = sum(g["Z"] for g in out)
    d = len(out) - c
    p1, p2, p3 = hyper_p(a, b, c, d)
    print("%-62s nen=%d | nhom: %d/%d mang 0 ho | con lai: %d/%d | Fisher 1 phia = %.3e | 2 phia = %.3e"
          % (lab, len(bg), a, len(inn), c, len(out), p1, p2))
    return a, b, c, d, p1, p2


print("so bo gen mang 0 ho gene trong ma tran NCBI, ca cohort: %d / %d = %.4f"
      % (sum(g["Z"] for g in G), len(G), sum(g["Z"] for g in G) / len(G)))
print("so bo gen co cot determinant NARMS trong, ca cohort: %d / %d" % (sum(g["E"] for g in G), len(G)))
print()
print("--- cach doc cua du an: nhom = 20 bo gen D1, nen = bo gen khang it nhat mot trong sau lop ---")
a, b, c, d, p1, p2 = table(D1, RES6, "D1 (sau lop NARMS) | nen res6")
print("   bang 2x2: [[%d, %d], [%d, %d]] ; C(20,16)/C(248,16) = %.4e"
      % (a, b, c, d, math.comb(20, 16) / math.comb(248, 16)))
k = sum(g["Z"] for g in RES6)
lo, hi = wilson(k, len(RES6))
print("   mo ta (AH8): %d / %d bo gen khang mang 0 ho = %.4f [Wilson %.4f; %.4f]" % (k, len(RES6), k / len(RES6), lo, hi))
print("   cot determinant NARMS trong, trong 20 bo gen D1: %d / %d" % (sum(g["E"] for g in D1), len(D1)))
print("   cot determinant NARMS trong, trong phan con lai cua nen: %d / %d"
      % (sum(g["E"] for g in RES6 if not g["d1"]), sum(1 for g in RES6 if not g["d1"])))
print("   thoi ky 2015-2016 trong 20 bo gen D1: %d / %d" % (sum(g["year"] <= 2016 for g in D1), len(D1)))
print()
print("--- cac cach dung nhom / nen khac (do nhay) ---")
RES7 = [g for g in G if g["res7"]]
RESANY = [g for g in G if g["pat"] != "No resistance detected"]
table(D2, RES6, "D2 (du doan cua NARMS) | nen res6")
table(D3, RES7, "D3 (o bo sot, luat sua, 7 thuoc) | nen res7")
table(D3, RES6, "D3 (o bo sot, luat sua, 7 thuoc) | nen res6")
table(D1, RES7, "D1 | nen res7")
table(D1, RESANY, "D1 | nen = moi kieu hinh khac 'No resistance detected'")
print("   co nen:", {"res6": len(RES6), "res7": len(RES7), "moi kieu hinh": len(RESANY)})
print("   bo gen mang 0 ho trong nen 'moi kieu hinh':", sum(g["Z"] for g in RESANY),
      "| trong do ngoai D1:", sorted((g["sid"], g["pat"]) for g in RESANY if g["Z"] and not g["d1"]))

# ----------------------------------------------------------------------------------------------
# 7. Phep Fisher co vong tron khong
# ----------------------------------------------------------------------------------------------
hr("7. PHEP FISHER 16/20 so voi 0/228 CO DO CACH CHIA NHOM BAO DAM KHONG")
REST = [g for g in RES6 if not g["d1"]]
print("(i) 228 bo gen 'con lai' = khang it nhat mot lop VA moi lop khang deu co determinant NARMS cua lop ay.")
print("    so bo gen trong 228 co cot determinant NARMS KHAC trong: %d / %d  (bang dinh nghia phai la tat ca)"
      % (sum(not g["E"] for g in REST), len(REST)))
print("    so determinant NARMS it nhat trong 228: %d" % min(len(g["det"]) for g in REST))
print()
print("(ii) hai chu giai tren cung ban lap rap: cot determinant NARMS (E = trong) va ma tran NCBI (Z = 0 ho).")
for lab, S in (("ca cohort 1167", G), ("nen 248 bo gen khang", RES6), ("20 bo gen D1", D1), ("228 con lai", REST)):
    ee = sum(g["E"] and g["Z"] for g in S)
    en = sum(g["E"] and not g["Z"] for g in S)
    ne = sum((not g["E"]) and g["Z"] for g in S)
    nn = sum((not g["E"]) and not g["Z"] for g in S)
    print("    %-22s E&Z=%4d | E&khongZ=%3d | khongE&Z=%3d | khongE&khongZ=%4d | trung nhau %d/%d"
          % (lab, ee, en, ne, nn, ee + nn, len(S)))
print("    bo gen E khac Z, ca cohort:")
for g in G:
    if g["E"] != g["Z"]:
        print("      %-13s nam %d | kieu hinh %-24s | NARMS: %-30s | NCBI (%d ho): %s | khang sau lop: %s | D1: %s"
              % (g["sid"], g["year"], g["pat"], (g["det_raw"] if g["det"] else "(trong)")[:30], g["nfam"],
                 ",".join(g["famlist"]) or "(0)", g["res6"], g["d1"]))
print()
print("(iii) tach 16/20: theo cot NARMS trong hay khong, ben trong 20 bo gen D1:")
for e in (True, False):
    S = [g for g in D1 if g["E"] == e]
    print("    cot NARMS %-10s: %d bo gen, mang 0 ho NCBI: %d" % ("trong" if e else "khong trong", len(S), sum(g["Z"] for g in S)))
print()
print("(iv) lap luan: bo gen khang co E (cot trong) thi BAT BUOC thuoc D1 (lop khang nao cung khong co determinant).")
print("     so bo gen khang co E: %d | trong do thuoc D1: %d" % (sum(g["E"] for g in RES6), sum(g["E"] and g["d1"] for g in RES6)))
print("     vay 'Z o ngoai D1' chi xay ra khi NARMS thay determinant giai thich MOI lop khang ma NCBI khong thay ho nao.")
print("     tan suat cua su kien 'NARMS co determinant, NCBI 0 ho' tren ca cohort: %d / %d bo gen co determinant"
      % (sum((not g["E"]) and g["Z"] for g in G), sum(not g["E"] for g in G)))
print("     trong cac bo gen khang (nen 248): %d / %d"
      % (sum((not g["E"]) and g["Z"] for g in RES6), sum(not g["E"] for g in RES6)))
# gia su hai chu giai trung nhau hoan toan (Z := E): bang se la gi
a2 = sum(g["E"] for g in D1)
c2 = sum(g["E"] for g in REST)
print("     neu thay Z bang E (cung mot nguon voi cach chia nhom): %d/%d so voi %d/%d, Fisher 1 phia = %.3e"
      % (a2, len(D1), c2, len(REST), hyper_p(a2, len(D1) - a2, c2, len(REST) - c2)[0]))
print("     => o '0 tren 228' la he qua cua cach chia nhom cong voi viec hai chu giai trung nhau, khong phai mot quan sat rieng.")

# ----------------------------------------------------------------------------------------------
# 8. 0 ho gene co phai loi noi bang khong: doc lai ban ghi tho cua NCBI
# ----------------------------------------------------------------------------------------------
hr("8. KIEM '0 HO GENE' KHONG PHAI LOI NOI BANG: unified_raw_calls.csv")
raw = {}
with open(F_RAW, newline="", encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        if r["cohort"] == "internal":
            raw.setdefault(r["key"], []).append(r)
print("so khoa noi bo trong unified_raw_calls.csv:", len(raw), "| so khoa co hon mot dong:", sum(len(v) > 1 for v in raw.values()))
Z16 = [g for g in D1 if g["Z"]]
ok = 0
for g in sorted(Z16, key=lambda x: x["sid"]):
    rr = raw.get(g["gca"], [])
    for r in rr:
        asm_ok = g["gca"].startswith(r["asm_acc"])
        pdt_ok = r["target_acc"].split(".")[0] in g["gca"]
        bs_ok = r["biosample_acc"] == g["samn"]
        genes = r["AMR_genotypes"].strip('"')
        ok += int(asm_ok and bs_ok)
        print("  %-13s %-32s biosample khop=%s | asm khop=%s | PDT khop=%s | AMR_genotypes=%s | amrfinder %s"
              % (g["sid"], g["gca"], bs_ok, asm_ok, pdt_ok, genes, r["amrfinder_version"]))
    if not rr:
        print("  %-13s KHONG CO BAN GHI THO" % g["sid"])
print("so bo gen 0 ho co ban ghi tho khop BioSample va assembly: %d / %d" % (ok, len(Z16)))
# dem lai tu ban ghi tho: bo gen noi bo ma AMR_genotypes chi gom mdsA/mdsB (hoac trong)
only_mds = 0
for g in G:
    rr = raw.get(g["gca"], [])
    syms = set()
    for r in rr:
        for s in r["AMR_genotypes"].strip('"').split(","):
            s = s.strip()
            if s:
                syms.add(s.split("=")[0])
    g["rawsyms"] = syms
    if syms <= {"mdsA", "mdsB"}:
        only_mds += 1
print("bo gen noi bo ma ban ghi tho NCBI chi co mdsA/mdsB (hoac trong): %d | so bo gen Z (0 ho trong ma tran): %d"
      % (only_mds, sum(g["Z"] for g in G)))
print("bo gen Z nhung ban ghi tho co ky hieu khac mdsA/mdsB:",
      [(g["sid"], sorted(g["rawsyms"] - {"mdsA", "mdsB"})) for g in G if g["Z"] and not (g["rawsyms"] <= {"mdsA", "mdsB"})][:20])

# ----------------------------------------------------------------------------------------------
# 9. Doi chieu scipy (neu co)
# ----------------------------------------------------------------------------------------------
hr("9. DOI CHIEU SCIPY")
try:
    from scipy.stats import fisher_exact
    print("scipy fisher_exact [[16,4],[0,228]] greater  :", "%.6e" % fisher_exact([[16, 4], [0, 228]], alternative="greater")[1])
    print("scipy fisher_exact [[16,4],[0,228]] two-sided:", "%.6e" % fisher_exact([[16, 4], [0, 228]], alternative="two-sided")[1])
except Exception as e:  # noqa
    print("khong goi duoc scipy:", e)

# ----------------------------------------------------------------------------------------------
# 10. Ghi bang 20 bo gen
# ----------------------------------------------------------------------------------------------
os.makedirs(OUT, exist_ok=True)
fo = OUT + "/verify_ah_C2_rederive_1_genomes.csv"
with open(fo, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["sid", "biosample", "genbank", "nam", "kieu_hinh", "du_doan_NARMS", "determinant_NARMS", "cot_NARMS_trong",
                "lop_hut_D1", "n_lop_hut", "thuoc_D2", "o_bo_sot_luat_sua_7_thuoc", "n_ho_NCBI", "ho_NCBI", "mang_0_ho"])
    for g in sorted(D1, key=lambda x: x["sid"]):
        w.writerow([g["sid"], g["samn"], g["gca"], g["year"], g["pat"], g["pred"], g["det_raw"], int(g["E"]),
                    "+".join(c for c in CLASSES if g["FN6"][c]), g["nFN6"], int(g["d2"]), "+".join(g["miss7"]),
                    g["nfam"], "+".join(g["famlist"]), int(g["Z"])])
print()
print("da ghi:", fo)
