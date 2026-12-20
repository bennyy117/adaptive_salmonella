# -*- coding: utf-8 -*-
# verify_ah_C3_rederive_2_caveat.py
# Phan 2 cua viec tinh lai C3: (1) tap 20 bo gen theo dinh nghia chot truoc (cot determinant NARMS khong
# giai thich duoc it nhat mot lop khang), (2) con so ma nguoi kiem toan dua ra de noi "chi 10 tren 34 o co
# thong tin", (3) mot phep do khac cho gia thuyet (a): khoang cach tu dinh nhay, khong bi chan boi tran.
# Chi doc du lieu tho. Khong dung ham nap cua tac gia hay cua nguoi kiem toan.
import sys, csv, math, itertools
from collections import Counter, defaultdict
sys.stdout.reconfigure(encoding="utf-8")
ROOT = sys.argv[1] if len(sys.argv) > 1 else "C:/Users/naryl/Downloads/salmonella/salmonella"
OUT = ROOT + "/results/gr1_audit_20261208"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
sys.path.insert(0, ROOT + "/code/seqgraph_pipeline")
import canon as CN
REV = {d: list(CN.FAM_DRUG[d]) for d in DRUGS}
REV["AXO"] = [f for f in REV["AXO"] if f != "blaHERA"]
CLSI_R = {"AMP": 32, "AUG": 32, "AXO": 4, "CHL": 32, "FIS": 512, "FOX": 32, "TET": 16}
LOPCUA = {"AMP": "BL", "AUG": "BL", "AXO": "BL", "FOX": "BL", "CHL": "C", "FIS": "Su", "TET": "T"}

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
for r in rows:
    r["_g"] = samn2gca[r["NCBI Accession Number"].strip()]
    r["_y"] = int(r["Data Year"].strip().rstrip("*"))
byg = {r["_g"]: r for r in rows}
tran = {d: max(float(r[d + " Rslt"]) for r in rows) for d in DRUGS}

# ------------------------------------------------------------ (0) tran co doi theo nam khong
print("=== (0) Gia tri lon nhat tung thu theo tung nam (tran co giong nhau moi nam khong) ===")
years = sorted({r["_y"] for r in rows})
print("nam   " + "  ".join(f"{d:>5s}" for d in DRUGS) + "    n")
for y in years:
    sub = [r for r in rows if r["_y"] == y]
    print(f"{y}  " + "  ".join(f"{max(float(r[d + ' Rslt']) for r in sub):>5g}" for d in DRUGS) + f"  {len(sub):>4d}")
print("gia tri nho nhat theo nam:")
for y in years:
    sub = [r for r in rows if r["_y"] == y]
    print(f"{y}  " + "  ".join(f"{min(float(r[d + ' Rslt']) for r in sub):>5g}" for d in DRUGS))

# ------------------------------------------------------------ (1) 20 bo gen theo cot determinant NARMS
def narms_fams(r):
    s = r["Resistance Determinants"].strip()
    if s == "No determinants detected" or not s:
        return set()
    out = set()
    for tok in s.replace(",", " ").replace(";", " ").split():
        fm = CN.canon(tok)
        if fm: out.add(fm)
    return out
LOPS = ["BL", "C", "Su", "T"]
hut = {}
for r in rows:
    nf = narms_fams(r)
    ph = {L: False for L in LOPS}; ex = {L: False for L in LOPS}
    for d in DRUGS:
        if r[d + " Concl"] == "R": ph[LOPCUA[d]] = True
        if any(x in nf for x in REV[d]): ex[LOPCUA[d]] = True
    miss = [L for L in LOPS if ph[L] and not ex[L]]
    if miss: hut[r["_g"]] = miss
print("\n=== (1) Bo gen co it nhat mot lop khang (BL, C, Su, T) ma cot determinant NARMS khong giai thich ===")
print("so bo gen:", len(hut), "| phan bo so lop hut:", dict(sorted(Counter(len(v) for v in hut.values()).items())))
print("cot determinant NARMS trong hoan toan:", sum(1 for g in hut if not narms_fams(byg[g]) and byg[g]["Resistance Determinants"].strip() == "No determinants detected"), "tren", len(hut))
print("mang 0 ho gene trong ma tran chu giai lai:", sum(1 for g in hut if sum(fam[g].values()) == 0), "tren", len(hut))
print("thoi ky 2015-2016:", sum(1 for g in hut if byg[g]["_y"] <= 2016), "tren", len(hut))

# o khong gene theo dinh nghia chot truoc: khang, luat sua noi khong, bo gen thuoc tap tren
cells = []
for r in rows:
    g = r["_g"]
    for d in DRUGS:
        if r[d + " Concl"] == "R":
            cells.append(dict(g=g, drug=d, mic=float(r[d + " Rslt"]), y=r["_y"],
                              call=any(fam[g].get(x, 0) > 0 for x in REV[d])))
miss_all = [c for c in cells if not c["call"]]
kg = [c for c in miss_all if c["g"] in hut]
cg = [c for c in cells if c["call"]]
print(f"\no bo sot cua luat sua: {len(miss_all)} | trong do thuoc tap bo gen tren (o khong gene theo chot truoc): {len(kg)} "
      f"tren {len({c['g'] for c in kg})} bo gen | o co gene: {len(cg)}")
print("o bo sot KHONG thuoc tap:", [(c["g"][:15], c["drug"], [k for k, v in fam[c['g']].items() if v]) for c in miss_all if c["g"] not in hut])
print("bo gen thuoc tap ma KHONG co o bo sot nao (ma tran chu giai lai da giai thich):")
for g in hut:
    if not any(c["g"] == g for c in miss_all):
        r = byg[g]
        print("   ", g, r["Data Year"], "| NARMS:", r["Resistance Determinants"], "| kieu hinh:", r["Resistance Pattern"],
              "| lop hut theo NARMS:", hut[g], "| ma tran:", [k for k, v in fam[g].items() if v])
at = [c for c in kg if c["mic"] == tran[c["drug"]]]
print(f"C3: o khong gene nam o tran = {len(at)}/{len(kg)}")
per = {d: (sum(1 for c in kg if c['drug'] == d and c['mic'] == tran[d]), sum(1 for c in kg if c['drug'] == d)) for d in DRUGS}
print("    theo thuoc:", {d: f"{a}/{n}" for d, (a, n) in per.items()})

# ------------------------------------------------------------ (2) bao nhieu o co thong tin
print("\n=== (2) O tran co phai cung la nong do thap nhat con khang khong ===")
CHAN = [d for d in DRUGS if min(c["mic"] for c in cells if c["drug"] == d) == tran[d]]
print("thuoc ma MOI o khang deu o tran (tran = thap nhat con R):", CHAN)
tot = sum(1 for c in cells if c["drug"] in CHAN); att = sum(1 for c in cells if c["drug"] in CHAN and c["mic"] == tran[c["drug"]])
print(f"o khang bat ky cua cac thuoc ay nam o tran: {att}/{tot}")
n_chan = sum(1 for c in kg if c["drug"] in CHAN)
print(f"o khong gene thuoc cac thuoc bi chan: {n_chan}/{len(kg)} | o khong gene thuoc thuoc con cho phia tren nguong: {len(kg) - n_chan}/{len(kg)}")
at_chan = sum(1 for c in kg if c["drug"] in CHAN and c["mic"] == tran[c["drug"]])
print(f"   trong 33 o o tran: {at_chan} o thuoc thuoc bi chan (o tran = o thap nhat con khang, cung mot quan sat), "
      f"{len(at) - at_chan} o thuoc TET")
for d in ["TET", "AXO"]:
    a = sorted(c["mic"] for c in kg if c["drug"] == d); b = sorted(c["mic"] for c in cg if c["drug"] == d)
    print(f"{d}: o khong gene {dict(sorted(Counter(a).items()))} | o co gene {dict(sorted(Counter(b).items()))}")
    lo = CLSI_R[d]
    print(f"     o nong do thap nhat con khang ({lo}): khong gene {sum(1 for v in a if v == lo)}/{len(a)}, co gene {sum(1 for v in b if v == lo)}/{len(b)}")
    print(f"     o tran ({tran[d]:g}): khong gene {sum(1 for v in a if v == tran[d])}/{len(a)}, co gene {sum(1 for v in b if v == tran[d])}/{len(b)}"
          f" = {sum(1 for v in b if v == tran[d])/len(b):.4f}; ky vong cho {len(a)} o = {len(a) * sum(1 for v in b if v == tran[d])/len(b):.2f}")
    try:
        from scipy.stats import mannwhitneyu
        u = mannwhitneyu(a, b, alternative="two-sided")
        ul = mannwhitneyu(a, b, alternative="less")
        print(f"     Mann Whitney hai phia p = {u.pvalue:.4f} (U = {u.statistic:g}); mot phia 'khong gene thap hon' p = {ul.pvalue:.4f}")
    except Exception as e:
        print("     khong tinh duoc Mann Whitney:", e)
# kiem chinh xac cho TET: xac suat 0 o nam o 16 trong 9 o rut tu 195 o co 4 o o 16
from math import comb
kgT = [c for c in kg if c["drug"] == "TET"]; allT = [c for c in cells if c["drug"] == "TET"]
n16 = sum(1 for c in allT if c["mic"] == 16)
p0 = comb(len(allT) - n16, len(kgT)) / comb(len(allT), len(kgT))
print(f"TET, sieu boi: P(0 trong {len(kgT)} o roi vao 16 | {n16} o o 16 tren {len(allT)}) = {p0:.4f}  -> 9/9 o 32 la dieu MOI nhom o khang TET deu cho")
# AH1 chot truoc: tu 60% o khong gene TET o 16. Xac suat thay 0/9 neu ti le that la 0,6
print(f"AH1 (tu 60% o 16): thay 0/{len(kgT)}; neu ti le that 0,60 thi P(0/{len(kgT)}) = {0.4 ** len(kgT):.2e}")
# khoang Wilson cho 0/9
def wilson(k, n, z=1.959963984540054):
    p = k / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0, c - h), min(1, c + h)
print("     Wilson 95% cho 0/9 o 16: [{:.3f}; {:.3f}]".format(*wilson(0, len(kgT))))

# ------------------------------------------------------------ (3) khoang cach tu dinh nhay
print("\n=== (3) Phep do khong bi tran chan: o khong gene cach DINH NHAY bao nhieu nac ===")
print("Gia thuyet (a) noi 'nhieu phep do': mot chung khong gene, MIC that o vung nhay, bi doc lech len vung khang.")
print("Sai so thuong chap nhan cua vi pha loang la +-1 nac. Dem so nac tu gia tri nhay cao nhat co trong du lieu den gia tri R.")
for d in DRUGS:
    S = [float(r[d + " Rslt"]) for r in rows if r[d + " Concl"] == "S" and not any(fam[r["_g"]].get(x, 0) > 0 for x in REV[d])]
    cS = Counter(S); mode = cS.most_common(1)[0][0]
    med = sorted(S)[len(S) // 2]
    kgd = [c["mic"] for c in kg if c["drug"] == d]
    nI = sum(1 for r in rows if r[d + " Concl"] == "I")
    if not kgd: continue
    lowR = min(kgd)
    gap_mode = math.log2(lowR / mode)
    q99 = sorted(S)[int(0.99 * (len(S) - 1))]
    gap_q99 = math.log2(lowR / q99)
    within1 = sum(1 for v in S if math.log2(lowR / v) <= 1)
    within2 = sum(1 for v in S if math.log2(lowR / v) <= 2)
    print(f"{d}: {len(kgd)} o khong gene, gia tri ghi {sorted(set(kgd))} | o nhay khong gene: n = {len(S)}, mode = {mode:g}, trung vi = {med:g}, "
          f"phan vi 99 = {q99:g} | tu mode den gia tri R ghi nhan thap nhat: >= {gap_mode:.0f} nac; tu phan vi 99: >= {gap_q99:.0f} nac | "
          f"o nhay khong gene nam trong 1 nac duoi gia tri R: {within1}/{len(S)}; trong 2 nac: {within2}/{len(S)} | so o I ca cohort: {nI}")
print("Luu y: voi thuoc bi chan, gia tri R ghi nhan la CAN DUOI cua MIC that (32 nghia la >= 32, FIS 256 nghia la > 256), nen so nac tren la toi thieu.")
