"""Phan xu C2 cua dot AH (lang kinh ADJUDICATE).

  /c/Python313/python.exe code/gr1_audit/verify_ah_C2_adjudicate.py \
      > results/gr1_audit_20261208/verify_ah_C2_adjudicate_console.txt

Cau duoc phan xu:
  "20 bo gen co it nhat mot o bo sot; 16 tren 20 mang 0 ho gene AMR trong ma tran chu giai lai, so voi
   0 tren 228 bo gen khang con lai (Fisher p = 8,12e-22). Cot determinant NARMS trong o 17 tren 20."
Kiem toan vien noi: so dem dung, nhung (1) phep Fisher co vong lap, (2) "20 bo gen co o bo sot" tron
hai dinh nghia.

Duong rieng cua tep nay: doc tep tho bang module csv, tu viet bo tach token va bang 6 lop theo van ban
results/gr1_residual_20261206/PREREGISTRATION.md, tu tinh Fisher bang to hop chinh xac (math.comb,
phan so). KHONG import cat.py, common.py, cohort.py, verify.py, audit_ah_load.py. Danh muc goc duoc
doc tu van ban cua canon.py bang ast.literal_eval (chi la mot tu dien chu).
"""
import ast
import csv
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "gr1_gcn"
REAN = ROOT / "results" / "gr1_reannot_20261120"
OUT = ROOT / "results" / "gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)
BAY_THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
SAU_LOP = ["BL", "C", "Su", "T", "Gen", "Cot"]


def gach(t):
    print("\n" + "=" * 110)
    print(t)


# ----------------------------------------------------------------------------------------------- nap
with open(DATA / "source_samples.csv", newline="", encoding="utf-8-sig") as fh:
    SRC = list(csv.DictReader(fh))
samn2gca = {}
with open(DATA / "SAMN2GCA.txt", encoding="utf-8-sig") as fh:
    dau = fh.readline().rstrip("\r\n").split("\t")
    assert dau == ["BioSample", "GenBank"], dau
    for dong in fh:
        dong = dong.rstrip("\r\n")
        if not dong:
            continue
        a, b = dong.split("\t")
        assert a not in samn2gca
        samn2gca[a] = b


def tach_kieu_hinh(x):
    """Token cua Resistance Pattern: chu hoa + cac chu thuong; rieng 'Cip(I/R)' la mot token."""
    if x.startswith("No "):
        return []
    tk = re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)
    assert "".join(tk) == x, x          # khong mat ky tu nao
    return tk


def co(tokens, bieu_thuc):
    return any(re.search(bieu_thuc, t) for t in tokens)


G = {}                                   # genome_id -> ban ghi
for r in SRC:
    k = samn2gca[r["NCBI Accession Number"]]
    assert k not in G
    det_tho = r["Resistance Determinants"]
    nodet = det_tho.startswith("No ")
    det = [] if nodet else det_tho.split()
    pat = tach_kieu_hinh(r["Resistance Pattern"])
    R = {d: r[f"{d} Concl"] == "R" for d in BAY_THUOC}
    for d in BAY_THUOC:
        assert r[f"{d} Concl"] in ("S", "I", "R"), r[f"{d} Concl"]
    # bang 6 lop, chep tu van ban PREREGISTRATION 06/12 muc "Dinh nghia dung chung"
    gAMP = co(det, r"^bla")
    gAXO = co(det, r"^blaCMY|^blaCTX|^blaSHV|^blaFOX")
    lop_R = {"BL": R["AMP"] or R["AXO"], "C": R["CHL"], "Su": R["FIS"], "T": R["TET"],
             "Gen": "Gen" in pat, "Cot": "Cot" in pat}
    lop_FN = {"BL": (R["AMP"] and not gAMP) or (R["AXO"] and not gAXO),
              "C": R["CHL"] and not co(det, r"^floR|^cmlA|^catA"),
              "Su": R["FIS"] and not co(det, r"^sul"),
              "T": R["TET"] and not co(det, r"^tet\("),
              "Gen": ("Gen" in pat) and not co(det, r"^aac\(3\)|^ant\(2''\)"),
              "Cot": ("Cot" in pat) and not co(det, r"^dfrA")}
    co_gene_6lop = co(det, r"^bla|^floR|^cmlA|^catA|^sul|^tet\(|^aac\(3\)|^ant\(2''\)|^dfrA")
    G[k] = dict(specimen=r["Specimen ID"], samn=r["NCBI Accession Number"],
                year=int(r["Data Year"][:4]), pattern=r["Resistance Pattern"], pat=pat,
                determ=det_tho.strip(), det=det, nodet=nodet, R=R,
                Concl={d: r[f"{d} Concl"] for d in BAY_THUOC},
                nR=sum(lop_R.values()), nFN=sum(lop_FN.values()),
                FNset=" ".join(c for c in SAU_LOP if lop_FN[c]),
                co_gene_6lop=co_gene_6lop)
assert len(G) == 1167

FAM = {}
with open(REAN / "unified_family_amr.csv", newline="", encoding="utf-8-sig") as fh:
    rd = csv.DictReader(fh)
    COT_HO = [c for c in rd.fieldnames if c not in ("cohort", "key")]
    for r in rd:
        if r["cohort"] == "internal":
            assert r["key"] not in FAM
            FAM[r["key"]] = {c: int(r[c]) for c in COT_HO}
assert set(FAM) == set(G) and len(COT_HO) == 30
for k in G:
    assert set(FAM[k].values()) <= {0, 1}
    G[k]["nho"] = sum(FAM[k].values())
    G[k]["ho"] = " ".join(c for c in COT_HO if FAM[k][c])
KEYS = list(G)


# Fisher chinh xac tu viet (sieu boi, phan so), bang [[a, b], [c, d]]
def sieu_boi(a, b, c, d):
    N, K, n = a + b + c + d, a + c, a + b
    mau = math.comb(N, n)
    lo, hi = max(0, n - (N - K)), min(K, n)
    return {x: Fraction(math.comb(K, x) * math.comb(N - K, n - x), mau) for x in range(lo, hi + 1)}


def fisher_lon_hon(a, b, c, d):
    return float(sum(p for x, p in sieu_boi(a, b, c, d).items() if x >= a))


def fisher_hai_phia(a, b, c, d):
    pm = sieu_boi(a, b, c, d)
    return float(sum(p for p in pm.values() if p <= pm[a]))


def wilson(k, n, z=1.959963984540054):
    p = k / n
    tam = (p + z * z / (2 * n)) / (1 + z * z / n)
    nua = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, tam - nua), min(1.0, tam + nua)


def dem(tap, dk):
    return sum(1 for k in tap if dk(G[k]))


# ----------------------------------------------------------------------------------------------- 0
gach("0. DAU VAO")
cu = [k for k in KEYS if G[k]["year"] <= 2016]
print(f"bo gen: {len(KEYS)} | 2015-2016: {len(cu)} | 2017-2022: {len(KEYS) - len(cu)} | cot ho gene: {len(COT_HO)}")
print("cot ho gene:", " ".join(COT_HO))
# token kieu hinh trung voi Concl == R (kiem bo tach token cua toi)
TOK = {"AMP": "A", "AUG": "Au", "AXO": "Cx", "CHL": "C", "FIS": "Su", "FOX": "Fox", "TET": "T"}
print("lech giua token kieu hinh va Concl == R:",
      {d: sum(1 for k in KEYS if (TOK[d] in G[k]["pat"]) != G[k]["R"][d]) for d in BAY_THUOC})

# ----------------------------------------------------------------------------------------------- 1
gach("1. HAI MUOI BO GEN: DINH NGHIA NAO?  (chot truoc AH: 'co it nhat mot LOP khang ma cot determinant NARMS"
     " khong giai thich duoc', 6 lop cua dot 06/12)")
N20 = [k for k in KEYS if G[k]["nFN"] > 0]
KHANG = [k for k in KEYS if G[k]["nR"] > 0]
KHAC = [k for k in KHANG if G[k]["nFN"] == 0]
pb = {}
for k in N20:
    pb[G[k]["nFN"]] = pb.get(G[k]["nFN"], 0) + 1
print(f"bo gen co nFN > 0 (6 lop, cot determinant NARMS): {len(N20)}  | so lop hut: {dict(sorted(pb.items()))}"
      f"  (chot truoc ghi 9, 7, 2, 2)")
print(f"bo gen khang it nhat mot trong 6 lop: {len(KHANG)} | con lai (khang, moi lop khang deu co gene NARMS): {len(KHAC)}")
print(f"\n{'specimen':12s} {'nam':4s} {'nFN':>3s} {'nR':>2s} {'FNset':10s} {'nodet':5s} {'so_ho':>5s}  kieu hinh | determinant NARMS | ho NCBI")
for k in sorted(N20, key=lambda k: (G[k]["nho"], G[k]["year"], G[k]["specimen"])):
    g = G[k]
    print(f"{g['specimen']:12s} {g['year']:4d} {g['nFN']:3d} {g['nR']:2d} {g['FNset']:10s} {str(g['nodet']):5s} {g['nho']:5d}  "
          f"{g['pattern']} | {g['determ']} | {g['ho']}")

# ----------------------------------------------------------------------------------------------- 2
gach("2. CAC SO CUA C2, TINH LAI")
a = dem(N20, lambda g: g["nho"] == 0)
c = dem(KHAC, lambda g: g["nho"] == 0)
z_khang = dem(KHANG, lambda g: g["nho"] == 0)
lo, hi = wilson(z_khang, len(KHANG))
print(f"bo gen khang: {len(KHANG)}; mang 0 ho gene: {z_khang} = {z_khang / len(KHANG):.4f}  Wilson [{lo:.4f}; {hi:.4f}]"
      f"   (ban goc 248, 16, 6,5%; AH8 chot truoc: duoi 15% -> {'dat' if z_khang / len(KHANG) < 0.15 else 'TRUOT'})")
print(f"20 bo gen: {a} mang 0 ho ({a}/{len(N20)}); {len(KHAC)} bo gen khang con lai: {c} mang 0 ho")
p1 = fisher_lon_hon(a, len(N20) - a, c, len(KHAC) - c)
p2 = fisher_hai_phia(a, len(N20) - a, c, len(KHAC) - c)
print(f"Fisher chinh xac tu tinh (to hop, phan so): mot phia p = {p1:.4g}; hai phia p = {p2:.4g}   (ban goc 8,12e-22)")
try:
    from scipy.stats import fisher_exact
    print(f"  scipy (chi de doi chieu): mot phia {fisher_exact([[a, len(N20) - a], [c, len(KHAC) - c]], alternative='greater')[1]:.4g}; "
          f"hai phia {fisher_exact([[a, len(N20) - a], [c, len(KHAC) - c]])[1]:.4g}")
except Exception as e:  # noqa: BLE001
    print("  khong goi duoc scipy:", e)
n_nodet = dem(N20, lambda g: g["nodet"])
print(f"cot determinant NARMS trong ('No determinants detected'): {n_nodet} tren {len(N20)}   (ban goc 17 tren 20)")
print(f"  trong 17 bo gen ay: {dem([k for k in N20 if G[k]['nodet']], lambda g: g['nho'] == 0)} mang 0 ho NCBI; "
      f"bo gen con lai: {[(G[k]['specimen'], G[k]['nho'], G[k]['ho']) for k in N20 if G[k]['nodet'] and G[k]['nho'] > 0]}")

# ----------------------------------------------------------------------------------------------- 3
gach("3. PHEP FISHER CO VONG LAP KHONG")
print("3a. Theo dinh nghia: nhom 'con lai' = nR > 0 va nFN == 0, tuc MOI lop khang deu co gene trong cot determinant")
print("    NARMS, nen cot ay khong the trong. Dem de chac:")
print(f"    {len(KHAC)} bo gen con lai: cot determinant KHONG trong o {dem(KHAC, lambda g: not g['nodet'])}; "
      f"co it nhat mot gene thuoc 6 lop o {dem(KHAC, lambda g: g['co_gene_6lop'])}")
print("3b. Hai nguon chu giai (cot determinant NARMS, ma tran ho NCBI) tren ca 1.167 bo gen:")
bang = {(x, y): 0 for x in (False, True) for y in (False, True)}
for k in KEYS:
    bang[(G[k]["nodet"], G[k]["nho"] == 0)] += 1
print(f"    NARMS co gene  & NCBI co ho: {bang[(False, False)]:5d} | NARMS co gene  & NCBI 0 ho: {bang[(False, True)]:5d}")
print(f"    NARMS trong    & NCBI co ho: {bang[(True, False)]:5d} | NARMS trong    & NCBI 0 ho: {bang[(True, True)]:5d}")
print(f"    khop {bang[(False, False)] + bang[(True, True)]} tren {len(KEYS)} = "
      f"{(bang[(False, False)] + bang[(True, True)]) / len(KEYS):.4f}")
print("    cac bo gen lech:")
for k in KEYS:
    g = G[k]
    if g["nodet"] != (g["nho"] == 0):
        print(f"      {g['specimen']} nam {g['year']} kieu hinh [{g['pattern']}] NARMS [{g['determ']}] NCBI [{g['ho']}] "
              f"khang_6lop={g['nR'] > 0} trong_20={g['nFN'] > 0}")
co6 = [k for k in KEYS if G[k]["co_gene_6lop"]]
print(f"    bo gen ma cot NARMS co it nhat mot gene thuoc 6 lop: {len(co6)}; trong do NCBI 0 ho: "
      f"{dem(co6, lambda g: g['nho'] == 0)}  -> o 'con lai & 0 ho' chi co the khac 0 khi hai nguon chu giai lech nhau")
print("3c. Trong 248 bo gen khang, bang cheo 'NARMS trong' x 'NCBI 0 ho':")
t = {(x, y): dem(KHANG, lambda g, x=x, y=y: g["nodet"] == x and (g["nho"] == 0) == y) for x in (False, True) for y in (False, True)}
print(f"    NARMS trong: {t[(True, True)]} mang 0 ho, {t[(True, False)]} co ho | NARMS co gene: {t[(False, True)]} mang 0 ho, {t[(False, False)]} co ho")
print(f"    moi bo gen khang ma NARMS trong deu nam trong 20 bo gen (bat buoc theo dinh nghia): "
      f"{dem([k for k in KHANG if G[k]['nodet']], lambda g: g['nFN'] > 0)} tren {dem(KHANG, lambda g: g['nodet'])}")
print("3d. Cung phep Fisher, thay ket cuc bang chinh bien da dung de chia nhom (lap lai thuan tuy):")
a_t = dem(N20, lambda g: g["nodet"]); c_t = dem(KHAC, lambda g: g["nodet"])
print(f"    'cot NARMS trong': {a_t}/{len(N20)} so voi {c_t}/{len(KHAC)} -> Fisher mot phia p = "
      f"{fisher_lon_hon(a_t, len(N20) - a_t, c_t, len(KHAC) - c_t):.4g}")
print(f"    'ma tran NCBI 0 ho' (ban goc): {a}/{len(N20)} so voi {c}/{len(KHAC)} -> p = {p1:.4g}")
print("    -> p cua ban goc chi kem ban lap lai thuan tuy mot bo gen (2019AM-1167).")
print("3e. Vi hang 'con lai' bi khoa o 0, p chi con la ham cua so bo gen khang rong gene (k tren 20 so voi 0 tren 228):")
print("    " + " | ".join(f"k={k_}: {fisher_lon_hon(k_, 20 - k_, 0, 228):.3g}" for k_ in (1, 2, 3, 5, 8, 12, 16, 20)))
print("    -> tu k = 2 da 'co y nghia' o muc 0,05, bat ke vi sao bo gen ay rong gene: do sat nguong (a), ghep nham (b),")
print("       co che ngoai danh muc (c) hay mat khi lap rap (d) deu cho cung mot bang. Phep kiem khong tach duoc chung.")
print("3f. Doi chung: chay DUNG phep Fisher ay rieng tung thoi ky. Dot AK cua chinh du an noi 2017-2022 'khop muc nen'")
print("    (1 bo gen khang rong gene tren 128). Neu phep Fisher do duoc 'bat thuong' thi o thoi ky ay no phai im lang.")
for ten, chon in (("2015-2016", lambda g: g["year"] <= 2016), ("2017-2022", lambda g: g["year"] > 2016)):
    n20 = [k for k in N20 if chon(G[k])]; kh = [k for k in KHAC if chon(G[k])]
    a_e = dem(n20, lambda g: g["nho"] == 0); c_e = dem(kh, lambda g: g["nho"] == 0)
    print(f"    {ten}: {a_e}/{len(n20)} so voi {c_e}/{len(kh)} -> Fisher mot phia p = "
          f"{fisher_lon_hon(a_e, len(n20) - a_e, c_e, len(kh) - c_e):.4g}")
print("    -> o thoi ky 'sach' phep kiem van bao p < 0,05 chi voi MOT bo gen rong gene: no do su ton tai cua bo gen")
print("       khang ma rong gene, khong do muc bat thuong.")

# ----------------------------------------------------------------------------------------------- 4
gach("4. CON SO KHONG VONG LAP: BANG CHUNG CUA KET LUAN CO CON KHONG")
kc = [k for k in KHANG if G[k]["year"] <= 2016]; km = [k for k in KHANG if G[k]["year"] > 2016]
zc = dem(kc, lambda g: g["nho"] == 0); zm = dem(km, lambda g: g["nho"] == 0)
print(f"chia theo THOI KY (bien chia nhom khong dung chu giai gene): bo gen khang mang 0 ho gene")
print(f"  2015-2016: {zc} tren {len(kc)} = {zc / len(kc):.4f} [{wilson(zc, len(kc))[0]:.4f}; {wilson(zc, len(kc))[1]:.4f}]")
print(f"  2017-2022: {zm} tren {len(km)} = {zm / len(km):.4f} [{wilson(zm, len(km))[0]:.4f}; {wilson(zm, len(km))[1]:.4f}]")
print(f"  Fisher hai phia p = {fisher_hai_phia(zc, len(kc) - zc, zm, len(km) - zm):.4g}; mot phia p = "
      f"{fisher_lon_hon(zc, len(kc) - zc, zm, len(km) - zm):.4g}")
# muc nen ngoai cohort (dot AK): tinh lai tu tep nhan va nguon nhan, chi o co nguon 'MIC'
try:
    RES = ROOT / "results" / "gr1_residual_20261206"
    def doc(p):
        with open(p, newline="", encoding="utf-8-sig") as fh:
            rd_ = csv.reader(fh); hd = next(rd_)
            return hd[1:], {r_[0]: r_[1:] for r_ in rd_}
    hy, Yx = doc(RES / "external_labels_lab_plus_mic_clsi.csv")
    hs, Sx = doc(RES / "external_labels_lab_plus_mic_clsi_source.csv")
    with open(ROOT / "results" / "seqgraph_data" / "external_meta.csv", newline="", encoding="utf-8-sig") as fh:
        rd_ = csv.reader(fh); next(rd_); meta_keys = {r_[0] for r_ in rd_}
    EXT = {}
    with open(REAN / "unified_family_amr.csv", newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if r["cohort"] == "external":
                EXT[r["key"]] = sum(int(r[c_]) for c_ in COT_HO)
    idx = [k for k in EXT if k in Yx and k in Sx and k in meta_keys]
    sau = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
    co_nhan = co_khang = z_ext = 0
    for k in idx:
        mic_R = mic_any = False
        for d in sau:
            y = Yx[k][hy.index(d)]; s_ = Sx[k][hs.index(d)]
            if s_ == "MIC" and y != "":
                mic_any = True
                if float(y) > 0:
                    mic_R = True
        co_nhan += mic_any; co_khang += mic_R; z_ext += mic_R and EXT[k] == 0
    print(f"muc nen NGOAI cohort (o co nguon nhan 'MIC', 6 thuoc): bo gen co nhan {co_nhan}; co khang {co_khang}; "
          f"mang 0 ho {z_ext} = {z_ext / co_khang:.4f}   (ban goc dot AK: 9 tren 805 = 0,0112)")
    print(f"  noi bo {z_khang}/{len(KHANG)} so voi ngoai {z_ext}/{co_khang}: Fisher mot phia p = "
          f"{fisher_lon_hon(z_khang, len(KHANG) - z_khang, z_ext, co_khang - z_ext):.4g}   (ban goc dot AK: 1,49e-05)")
except Exception as e:  # noqa: BLE001
    print("khong tinh duoc muc nen ngoai cohort:", repr(e))

# ----------------------------------------------------------------------------------------------- 5
gach("5. '20 BO GEN CO IT NHAT MOT O BO SOT': O BO SOT THEO LUAT NAO")
txt = (ROOT / "code" / "seqgraph_pipeline" / "canon.py").read_text(encoding="utf-8")
i0 = txt.index("FAM_DRUG = {") + len("FAM_DRUG = ")
CAT_GOC = ast.literal_eval(txt[i0:txt.index("}", i0) + 1])
CAT_SUA = {d: list(v) for d, v in CAT_GOC.items()}
CAT_SUA["AXO"].remove("blaHERA"); CAT_SUA["CIP"].remove("gyrA"); CAT_SUA["GEN"].remove("aph"); CAT_SUA["GEN"].append("ant")


def luat(k, d, cat):
    return any(FAM[k].get(f, 0) for f in cat[d])


o_R = [(k, d) for d in BAY_THUOC for k in KEYS if G[k]["R"][d]]
o_sot = [(k, d) for k, d in o_R if not luat(k, d, CAT_SUA)]
g_sot = sorted({k for k, _ in o_sot})
print(f"luat SUA tren 7 thuoc chinh: {len(o_sot)} o bo sot tren {len(o_R)} o khang; thuoc {len(g_sot)} bo gen")
s20 = set(N20)
trong = [x for x in o_sot if x[0] in s20]
print(f"  trong 20 bo gen (dinh nghia NARMS): {len(trong)} o thuoc {len({k for k, _ in trong})} bo gen; "
      f"ngoai 20: {len(o_sot) - len(trong)} o thuoc {len({k for k, _ in o_sot if k not in s20})} bo gen")
print("  bo gen trong 20 ma KHONG co o nao bi luat sua bo sot tren 7 thuoc:")
for k in N20:
    if k not in set(g_sot):
        g = G[k]
        print(f"     {g['specimen']} nam {g['year']} FNset [{g['FNset']}] nodet {g['nodet']} so ho {g['nho']} [{g['ho']}] kieu hinh {g['pattern']}")
print("  bo gen NGOAI 20 ma co o bi luat sua bo sot:")
for k in g_sot:
    if k not in s20:
        g = G[k]
        print(f"     {g['specimen']} nam {g['year']} o bo sot {[d for kk, d in o_sot if kk == k]} so ho {g['nho']} [{g['ho']}] NARMS [{g['determ']}]")
g17 = sorted({k for k, _ in trong})
print(f"  17 bo gen mang 34 o: {dem(g17, lambda g: g['nho'] == 0)} mang 0 ho, {dem(g17, lambda g: g['nodet'])} co cot NARMS trong, "
      f"{dem(g17, lambda g: g['year'] <= 2016)} thuoc 2015-2016; o thuoc bo gen 0 ho: "
      f"{sum(1 for k, _ in trong if G[k]['nho'] == 0)} tren {len(trong)}")
print(f"     bo gen thu 17: {[(G[k]['specimen'], G[k]['nho'], G[k]['ho'], G[k]['determ']) for k in g17 if G[k]['nho'] > 0]}")
tap17_nodet = {k for k in N20 if G[k]["nodet"]}
print(f"  '17 bo gen mang 34 o' va '17 tren 20 co cot NARMS trong' co phai cung mot tap khong: {set(g17) == tap17_nodet}; "
      f"chung {len(set(g17) & tap17_nodet)}; chi ben mang o: {[G[k]['specimen'] for k in set(g17) - tap17_nodet]}; "
      f"chi ben NARMS trong: {[G[k]['specimen'] for k in tap17_nodet - set(g17)]}")
# cung phep dem neu '20' duoc thay bang dinh nghia theo luat
for ten, tap in (("21 bo gen co o luat sua bo sot (7 thuoc)", g_sot), ("17 bo gen (giao voi 20)", g17)):
    kh7 = sorted({k for k, _ in o_R})
    con = [k for k in kh7 if k not in set(tap)]
    a_, c_ = dem(tap, lambda g: g["nho"] == 0), dem(con, lambda g: g["nho"] == 0)
    print(f"  neu dung {ten}: {a_}/{len(tap)} mang 0 ho so voi {c_}/{len(con)} bo gen co o khang con lai; "
          f"Fisher mot phia p = {fisher_lon_hon(a_, len(tap) - a_, c_, len(con) - c_):.3g}")

# ----------------------------------------------------------------------------------------------- 6
gach("6. '0 HO GENE' CO PHAI LOI NOI BANG KHONG: BAN GHI THO CUA NCBI CHO 16 BO GEN")
RAW = {}
with open(REAN / "unified_raw_calls.csv", newline="", encoding="utf-8-sig") as fh:
    for r in csv.DictReader(fh):
        if r["cohort"] == "internal":
            RAW[r["key"]] = r
print(f"ban ghi tho noi bo: {len(RAW)}; khoa trung voi 1.167 bo gen: {set(RAW) == set(G)}")
z16 = [k for k in N20 if G[k]["nho"] == 0]
ok_asm = ok_samn = 0
for k in sorted(z16, key=lambda k: G[k]["specimen"]):
    r = RAW[k]
    asm_khop = k.startswith(r["asm_acc"] + "_"); samn_khop = r["biosample_acc"] == G[k]["samn"]
    pdt_khop = k.endswith("_" + r["target_acc"])
    ok_asm += asm_khop and pdt_khop; ok_samn += samn_khop
    print(f"  {G[k]['specimen']} {k} | asm {r['asm_acc']} khop={asm_khop} PDT khop={pdt_khop} BioSample khop={samn_khop} | "
          f"AMR_genotypes {r['AMR_genotypes']} | loai phan tich {r['amrfinder_analysis_type']} v{r['amrfinder_version']}")
print(f"  -> {ok_asm} tren {len(z16)} khop ma lap rap va PDT; {ok_samn} tren {len(z16)} khop BioSample; "
      f"genotype dung bang 'mdsA,mdsB' o {sum(1 for k in z16 if RAW[k]['AMR_genotypes'].strip('\"') == 'mdsA,mdsB')} bo gen")
print("  ca cohort: phan bo AMR_genotypes cua 916 bo gen 0 ho (10 gia tri pho bien nhat):")
dd = {}
for k in KEYS:
    if G[k]["nho"] == 0:
        v = RAW[k]["AMR_genotypes"].strip('"')
        dd[v] = dd.get(v, 0) + 1
for v, n in sorted(dd.items(), key=lambda x: -x[1])[:10]:
    print(f"     {n:4d}  {v}")

# ----------------------------------------------------------------------------------------------- 7
gach("7. DO NHAY VOI DINH NGHIA 'BO GEN CO KHANG' (mau so 248)")
kh7 = sorted({k for k, _ in o_R})
print(f"khang it nhat mot trong 7 thuoc chinh (Concl == R): {len(kh7)}; mang 0 ho {dem(kh7, lambda g: g['nho'] == 0)}; "
      f"trung voi tap 6 lop: {set(kh7) == set(KHANG)}; chi 6 lop: {[G[k]['specimen'] for k in set(KHANG) - set(kh7)]}; "
      f"chi 7 thuoc: {[G[k]['specimen'] for k in set(kh7) - set(KHANG)]}")
rong = [k for k in KEYS if G[k]["pat"]]
z_rong = [k for k in rong if G[k]["nho"] == 0]
print(f"co BAT KY token khang nao trong Resistance Pattern (ke ca S, Nal, Cip, Azm...): {len(rong)}; mang 0 ho {len(z_rong)} "
      f"= {len(z_rong) / len(rong):.4f}")
kp = {}
for k in z_rong:
    if G[k]["nR"] == 0:
        kp[G[k]["pattern"]] = kp.get(G[k]["pattern"], 0) + 1
print(f"  {len(z_rong) - z_khang} bo gen 0 ho co token khang nhung nam ngoai 6 lop, theo kieu hinh: {dict(sorted(kp.items(), key=lambda x: -x[1]))}")

# ----------------------------------------------------------------------------------------------- xuat
with open(OUT / "verify_ah_C2_adjudicate_20_genomes.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["genome", "specimen", "year", "nFN_6lop", "nR_6lop", "FNset", "nodet_NARMS", "so_ho_NCBI", "ho_NCBI",
                "co_o_luat_sua_bo_sot_7thuoc", "pattern", "determinant_NARMS"])
    for k in sorted(N20, key=lambda k: (G[k]["nho"], G[k]["specimen"])):
        g = G[k]
        w.writerow([k, g["specimen"], g["year"], g["nFN"], g["nR"], g["FNset"], g["nodet"], g["nho"], g["ho"],
                    k in set(g_sot), g["pattern"], g["determ"]])
print("\nda ghi results/gr1_audit_20261208/verify_ah_C2_adjudicate_20_genomes.csv")
