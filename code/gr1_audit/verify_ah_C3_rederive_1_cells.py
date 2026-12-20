# -*- coding: utf-8 -*-
# verify_ah_C3_rederive_1_cells.py
# Tinh lai C3 (dot AH) theo duong thu ba: chi dung thu vien chuan (csv), khong dung
# cat.py / common.py cua tac gia, khong dung audit_ah_load.py cua nguoi kiem toan.
# Khong sua tep nao da co. Chi doc.
import sys, csv, os, math
from collections import Counter, defaultdict
sys.stdout.reconfigure(encoding="utf-8")

ROOT = sys.argv[1] if len(sys.argv) > 1 else "C:/Users/naryl/Downloads/salmonella/salmonella"
OUT = ROOT + "/results/gr1_audit_20261208"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# ---------------------------------------------------------------- danh muc
# Chep tay tu canon.py (FAM_DRUG), roi doi chieu voi ban import de chac khong go nham.
ORIG = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM",
            "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
sys.path.insert(0, ROOT + "/code/seqgraph_pipeline")
import canon as _canon
for d in DRUGS:
    assert ORIG[d] == _canon.FAM_DRUG[d], d
REV = {d: list(v) for d, v in ORIG.items()}
REV["AXO"] = [f for f in REV["AXO"] if f != "blaHERA"]   # danh muc sua: bo blaHERA khoi AXO
print("Danh muc sua cho 7 thuoc chinh:")
for d in DRUGS:
    print("  ", d, REV[d])

# ---------------------------------------------------------------- doc du lieu tho
with open(ROOT + "/data/gr1_gcn/source_samples.csv", newline="", encoding="utf-8-sig") as f:
    rows = list(csv.DictReader(f))
print("\nSo dong source_samples.csv:", len(rows))

samn2gca = {}
with open(ROOT + "/data/gr1_gcn/SAMN2GCA.txt", newline="", encoding="utf-8-sig") as f:
    rd = csv.reader(f, delimiter="\t")
    head = next(rd)
    for r in rd:
        if len(r) >= 2 and r[0].strip():
            assert r[0] not in samn2gca
            samn2gca[r[0].strip()] = r[1].strip()
print("So dong SAMN2GCA:", len(samn2gca), "| tieu de:", head)

fam = {}
with open(ROOT + "/results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    famcols = [c for c in rd.fieldnames if c not in ("cohort", "key")]
    for r in rd:
        if r["cohort"] == "internal":
            assert r["key"] not in fam
            fam[r["key"]] = {c: int(float(r[c])) for c in famcols}
print("So bo gen noi bo trong ma tran ho gene:", len(fam), "| so cot ho gene:", len(famcols))
for d in DRUGS:
    thieu = [x for x in REV[d] if x not in famcols]
    print("   ", d, "ho trong danh muc ma khong co cot trong ma tran:", thieu)

# doi chieu khoa
n_ok = 0
for r in rows:
    g = samn2gca.get(r["NCBI Accession Number"].strip())
    assert g is not None, r["NCBI Accession Number"]
    assert g in fam, g
    r["_g"] = g
    n_ok += 1
assert len({r["_g"] for r in rows}) == len(rows) == 1167
print("Ghep duoc", n_ok, "bo gen (BioSample -> GenBank -> ma tran ho gene), khong trung khoa.")

# doi chieu phu: mic.csv (tep rieng, khoa GenBank) phai khop voi cot Rslt cho 5 thuoc
mic2 = {}
with open(ROOT + "/data/gr1_gcn/mic.csv", newline="", encoding="utf-8-sig") as f:
    rd = csv.reader(f)
    h = next(rd)
    for r in rd:
        mic2[r[0]] = dict(zip(h[1:], r[1:]))
lech = 0; so = 0
for r in rows:
    for d in h[1:]:
        so += 1
        if float(mic2[r["_g"]][d]) != float(r[d + " Rslt"]):
            lech += 1
print("Doi chieu mic.csv voi source_samples (5 thuoc):", so, "o, lech:", lech)

def num(s):
    return float(s)

# ---------------------------------------------------------------- bang nong do
print("\n=== BANG NONG DO TUNG THUOC, ca 1.167 bo gen (gia tri x ket luan) ===")
tran = {}; thap_nhat_R = {}; cao_nhat_khongR = {}
tongR = 0
for d in DRUGS:
    ct = Counter((num(r[d + " Rslt"]), r[d + " Concl"]) for r in rows)
    vals = sorted({v for v, _ in ct})
    tran[d] = max(vals)
    Rvals = sorted(v for (v, c), n in ct.items() if c == "R" and n > 0)
    nonR = sorted(v for (v, c), n in ct.items() if c != "R" and n > 0)
    thap_nhat_R[d] = min(Rvals); cao_nhat_khongR[d] = max(nonR)
    nR = sum(n for (v, c), n in ct.items() if c == "R")
    nR_tran = ct.get((tran[d], "R"), 0)
    tongR += nR
    print(f"{d}: gia tri = {vals}")
    for v in vals:
        print("     {:>6g}:  S={:<5d} I={:<4d} R={:<4d}".format(v, ct.get((v, 'S'), 0), ct.get((v, 'I'), 0), ct.get((v, 'R'), 0)))
    print(f"     tran (gia tri lon nhat tung thu) = {tran[d]:g} | gia tri thap nhat con R = {thap_nhat_R[d]:g} | "
          f"gia tri cao nhat khong R = {cao_nhat_khongR[d]:g} | R = {nR}, R o tran = {nR_tran} ({nR_tran/nR:.4f})")
print("Tong o khang 7 thuoc:", tongR)

# nguong CLSI M100 (Enterobacterales) ma NARMS dung, ghi tay de so voi tran cua bang
CLSI_R = {"AMP": 32, "AUG": 32, "AXO": 4, "CHL": 32, "FIS": 512, "FOX": 32, "TET": 16}
print("\n=== TRAN CUA BANG so voi NGUONG KHANG CLSI ===")
for d in DRUGS:
    quan_he = "tran = nguong" if tran[d] == CLSI_R[d] else ("tran < nguong" if tran[d] < CLSI_R[d] else "tran > nguong")
    buoc = math.log2(tran[d] / CLSI_R[d])
    print(f"{d}: tran {tran[d]:g} | nguong R >= {CLSI_R[d]} | {quan_he} | so nac log2 tu nguong den tran = {buoc:+.0f} | "
          f"thap nhat con R trong du lieu = {thap_nhat_R[d]:g}")

# ---------------------------------------------------------------- luat va o bo sot
cells = []   # moi o khang
for r in rows:
    g = r["_g"]
    for d in DRUGS:
        if r[d + " Concl"] == "R":
            call = any(fam[g].get(x, 0) > 0 for x in REV[d])
            call_orig = any(fam[g].get(x, 0) > 0 for x in ORIG[d])
            cells.append(dict(g=g, sid=r["Specimen ID"], year=r["Data Year"], drug=d, mic=num(r[d + " Rslt"]),
                              call=call, call_orig=call_orig))
nR = len(cells)
miss = [c for c in cells if not c["call"]]
miss_orig = [c for c in cells if not c["call_orig"]]
print(f"\n=== LUAT SUA tren 7 thuoc: bo sot {len(miss)} / {nR} = {len(miss)/nR:.4f}  (luat goc: {len(miss_orig)} / {nR}) ===")
print("Bo sot theo thuoc:", dict(sorted(Counter(c["drug"] for c in miss).items())))
gm = defaultdict(list)
for c in miss:
    gm[c["g"]].append(c)
print("So bo gen co it nhat mot o bo sot:", len(gm))

byg = {r["_g"]: r for r in rows}
def nfam(g):
    return sum(1 for c in famcols if fam[g][c] > 0)
def famlist(g):
    return [c for c in famcols if fam[g][c] > 0]

print("\n--- tung bo gen co o bo sot ---")
print("{:<34s} {:<12s} {:<5s} {:>4s}  {:<28s} {:<26s} {}".format("bo gen", "mau", "nam", "nho", "ho gene (ma tran chu giai lai)", "o bo sot (thuoc:MIC)", "NARMS determinant | kieu hinh"))
order = sorted(gm, key=lambda g: (-len(gm[g]), g))
for g in order:
    r = byg[g]
    print("{:<34s} {:<12s} {:<5s} {:>4d}  {:<28s} {:<26s} {} | {}".format(
        g, r["Specimen ID"], r["Data Year"], nfam(g), ",".join(famlist(g)) or "-",
        " ".join(f"{c['drug']}:{c['mic']:g}" for c in gm[g]), r["Resistance Determinants"], r["Resistance Pattern"]))

# ---------------------------------------------------------------- tach 34 / 4
# Ba cach dinh nghia "o khong gene", de xem cach nao ra 34 va C3 co doi khong.
defs = {}
# (i) bo gen mang 0 ho gene cua CA LOP thuoc ay trong ma tran (beta lactam: bat ky bla nao)
BLA = [c for c in famcols if c.startswith("bla")]
LOP = {"AMP": BLA, "AUG": BLA, "AXO": BLA, "FOX": BLA, "CHL": ["floR", "cat", "cmlA"], "FIS": ["sul"], "TET": ["tet"]}
defs["(i) khong ho gene nao cua lop thuoc ay"] = [c for c in miss if not any(fam[c["g"]][x] > 0 for x in LOP[c["drug"]])]
# (ii) bo gen co cot determinant NARMS trong
defs["(ii) cot determinant NARMS trong"] = [c for c in miss if byg[c["g"]]["Resistance Determinants"].strip() == "No determinants detected"]
# (iii) bo gen mang 0 ho gene AMR trong ma tran
defs["(iii) bo gen mang 0 ho gene trong ma tran"] = [c for c in miss if nfam(c["g"]) == 0]
# (iv) moi o bo sot
defs["(iv) moi o bo sot cua luat sua"] = list(miss)

print("\n=== C3 theo tung cach dinh nghia tap o ===")
for name, cs in defs.items():
    at = [c for c in cs if c["mic"] == tran[c["drug"]]]
    per = {}
    for d in DRUGS:
        a = sum(1 for c in cs if c["drug"] == d and c["mic"] == tran[d]); n = sum(1 for c in cs if c["drug"] == d)
        if n: per[d] = f"{a}/{n}"
    print(f"{name}: {len(cs)} o tren {len({c['g'] for c in cs})} bo gen | o tran: {len(at)}/{len(cs)} | {per}")
    for c in cs:
        if c["mic"] != tran[c["drug"]]:
            print(f"      khong o tran: {c['g']} {c['drug']} MIC {c['mic']:g} (tran {tran[c['drug']]:g}, nguong {CLSI_R[c['drug']]}, "
                  f"cach nguong {math.log2(c['mic']/CLSI_R[c['drug']]):+.0f} nac)")

# ghi tep o bo sot
with open(OUT + "/verify_ah_C3_rederive_1_cells.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["bo_gen", "mau", "nam", "thuoc", "mic", "tran", "o_tran", "nguong_clsi", "thap_nhat_con_R", "n_ho_gene", "ho_gene",
                "narms_determinant", "kieu_hinh", "khong_ho_cua_lop", "narms_trong"])
    for c in sorted(miss, key=lambda c: (c["g"], c["drug"])):
        r = byg[c["g"]]
        w.writerow([c["g"], c["sid"], c["year"], c["drug"], f"{c['mic']:g}", f"{tran[c['drug']]:g}", int(c["mic"] == tran[c["drug"]]),
                    CLSI_R[c["drug"]], f"{thap_nhat_R[c['drug']]:g}", nfam(c["g"]), ";".join(famlist(c["g"])),
                    r["Resistance Determinants"], r["Resistance Pattern"],
                    int(not any(fam[c["g"]][x] > 0 for x in LOP[c["drug"]])),
                    int(r["Resistance Determinants"].strip() == "No determinants detected")])
print("\nDa ghi", OUT + "/verify_ah_C3_rederive_1_cells.csv")
