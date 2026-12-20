# -*- coding: utf-8 -*-
"""audit docs_a, buoc 20: moi con so tren slide cua deck 57, 58, 60 -> nguon (console hoac CSV) -> so.

Moi dong cua bang: (deck, slide, ham, mo ta, gia tri tren slide, tep nguon, gia tri nguon).
Gia tri nguon KHONG go tay: script doc tu tep nguon bang regex (dong + vi tri so trong dong) hoac tu CSV.
'khop' = gia tri nguon lam tron ve dung so chu so cua slide thi bang gia tri slide.
Ghi: results/gr1_audit_20261208/docs_a_number_sources.csv
"""
import sys, re
from pathlib import Path
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
CAT = ROOT / "results/gr1_catalog_20261208"; ERA = ROOT / "results/gr1_era_20261208"
OUT = ROOT / "results/gr1_audit_20261208"
NUM = re.compile(r"[-+]?\d+\.\d+(?:e[-+]?\d+)?|[-+]?\d+")
_cache = {}


def lines(f):
    f = str(f)
    if f not in _cache:
        _cache[f] = Path(f).read_text(encoding="utf-8", errors="replace").splitlines()
    return _cache[f]


def g(f, pat, idx, nth=0):
    """so thu idx tren dong thu nth khop regex pat trong tep f."""
    hit = [ln for ln in lines(f) if re.search(pat, ln)]
    if len(hit) <= nth:
        raise KeyError(f"khong thay dong /{pat}/ (lan {nth}) trong {Path(f).name}")
    xs = NUM.findall(hit[nth])
    try:
        return float(xs[idx])
    except IndexError:
        print(f"!!! chi so {idx} ngoai dong: {hit[nth]!r} -> {xs}")
        return float("nan")


def dec(s):
    s = str(s)
    return len(s.split(".")[1]) if "." in s else 0


rows = []


def chk(deck, slide, fn, what, shown, src_file, src_val, note=""):
    """shown: chuoi so tren slide (EN). src_val: so doc tu nguon."""
    d = dec(shown)
    sv = float(src_val)
    ok = abs(round(sv, d) - float(shown)) < 1e-9
    near = abs(sv - float(shown)) <= 0.5 * 10 ** (-d) + 1e-12
    rows.append(dict(deck=deck, slide=slide, ham=fn, mo_ta=what, tren_slide=shown, nguon=Path(src_file).name,
                     gia_tri_nguon=round(sv, 6), khop=bool(ok), trong_nua_don_vi=bool(near), ghi_chu=note))


J = CAT / "part_j_console.txt"; K = CAT / "part_k_console.txt"; L = CAT / "part_l_console.txt"
M = CAT / "part_m_console.txt"; N = CAT / "part_n_console.txt"; O = CAT / "part_o_console.txt"
O5 = CAT / "part_o5_console.txt"; V = CAT / "part_v_console.txt"; AB = CAT / "part_ab_console.txt"

# ============================================================ DECK 57
D = "57"
# --- slide 2 method
for fam, drug, lab, vals in (("blaHERA", "AXO", "blaHERA cho AXO", ("23", "0", "0.000", "0.000", "0.143")),
                             ("gyrA", "CIP", "gyrA cho CIP", ("93", "0", "0.000", "0.000", "0.040")),
                             ("aph", "GEN", "aph cho GEN", ("317", "16", "0.051", "0.031", "0.080"))):
    pat = rf"^\s*{drug}\s+{fam}\s+\d+\s+\d+\s+\d\.\d+\s+\d\.\d+\s+\d\.\d+\s+\d\.\d+\s+True"
    for i, (nm, v) in enumerate(zip(("n_don", "R_don", "p_don", "Wilson lo", "Wilson hi"), vals)):
        note = ""
        if fam == "aph" and nm == "p_don":
            note = "console in 0.0505 (4 chu so) roi slide lam tron lan hai thanh 0.051; 16/317 = 0.05047 -> 0.050"
        chk(D, 2, "method", f"{lab}: {nm}", v, J, g(J, pat, i), note)
chk(D, 2, "method", "aph cho GEN: p_don tinh thang 16/317", "0.051", J, 16 / 317, "lam tron dung la 0.050")
pat = r"^\s*GEN ant\s+24\s+21\s+0\.875 0\.69 0\.9566 0\.0189\s+True"
for i, (nm, v) in enumerate(zip(("n_don", "R_don", "p_don", "Wilson lo", "Wilson hi"), ("24", "21", "0.875", "0.690", "0.957"))):
    chk(D, 2, "method", f"ant thieu o GEN: {nm}", v, J, g(J, pat, i))
nen_line = [ln for ln in lines(J) if ln.startswith("ti le khang cua nen theo thuoc")][0]
nen = {k: float(v) for k, v in re.findall(r"'(\w+)': ([\d.]+)", nen_line)}
chk(D, 2, "method", "nen khang it nhat (phan tram) trong 10 thuoc", "0.1", J, 100 * min(nen.values()),
    f"thuoc thap nhat: {min(nen, key=nen.get)} = {min(nen.values())}; thap nhi: {sorted(nen.values())[1]}; ba thuoc cua ba cap: AXO {nen['AXO']}, CIP {nen['CIP']}, GEN {nen['GEN']}")
chk(D, 2, "method", "nen khang nhieu nhat (phan tram)", "1.9", J, 100 * max(nen.values()))
cat_py = (ROOT / "code/gr1_catalog/cat.py").read_text(encoding="utf-8")
mm = re.search(r"N_MIN, P_SAI, P_THIEU, P_NEN = (\d+), ([\d.]+), ([\d.]+), ([\d.]+)", cat_py)
chk(D, 2, "method", "nguong liet sai", "0.25", ROOT / "code/gr1_catalog/cat.py", mm.group(2))
chk(D, 2, "method", "nguong thieu", "0.75", ROOT / "code/gr1_catalog/cat.py", mm.group(3))
# --- slide 3 aph
TAIL = re.compile(r"\s(\d+)\s+(\d+)\s+\d\.\d+ \d\.\d+ \d\.\d+\s+(True|False)\s+(True|False)\s*$")


def combo(patt):
    ln = [x for x in lines(O) if re.search(patt, x)][0]
    return TAIL.findall(ln)[0]


C1 = r"^\s+aph\(3''\)-Ib \+ aph\(6\)-Id\s+229"
C2 = r"^\s+aph\(3''\)-Ib \+ aph\(3'\)-IIa \+ aph\(6\)-Ic \+ aph\(6\)-Id\s+34"
C3 = r"^\s+aph\(3''\)-Ib\s+11\s"
C4 = r"^\s+aadA2 \+ ant\(2''\)-Ia\s+24"
C5 = r"^\s+aac\(3\)-VIa \+ aadA1\s+80"
for patt, lab, vals in ((C1, "strA strB", ("229", "0")), (C2, "strA strB cong aph(3')IIa aph(6)Ic", ("34", "0")),
                        (C3, "aph(3'')Ib mot minh", ("11", "0")), (C4, "aadA2 va ant(2'')Ia", ("24", "21")),
                        (C5, "aac(3)VIa va aadA1", ("80", "77"))):
    tail = combo(patt)
    chk(D, 3, "aph", f"{lab}: so bo gen", vals[0], O, tail[0])
    chk(D, 3, "aph", f"{lab}: so khang", vals[1], O, tail[1], f"luat goc goi khang={tail[2]}, luat sua={tail[3]}")
chk(D, 3, "aph", "274 bo gen = 229 + 34 + 11", "274", O, int(combo(C1)[0]) + int(combo(C2)[0]) + int(combo(C3)[0]))
gen0 = r"^\s*GEN 2056 266 238\s+28 337"
chk(D, 3, "aph", "575 lan luat cu goi khang GEN = TP + FP", "575", J, g(J, gen0, 2) + g(J, gen0, 4))
chk(D, 3, "aph", "337 lan sai (FP)", "337", J, g(J, gen0, 4))
# --- slide 4 two_more
pg = r"^\s*gyrA\s+CIP\s+17\s+1652"; pb = r"^\s*blaHERA\s+AXO\s+23\s+1498"
for nm, v, i in (("so bo gen", "17", 0), ("trung vi MIC", "0.125", 2), ("nen", "0.0075", 3), ("nguong R", "1", 6)):
    chk(D, 4, "two_more", f"gyrA CIP: {nm}", v, M, g(M, pg, i))
for nm, v, i in (("so bo gen", "23", 0), ("trung vi MIC", "0.125", 2), ("nen", "0.125", 3), ("nguong R", "4", 6)):
    chk(D, 4, "two_more", f"blaHERA AXO: {nm}", v, M, g(M, pb, i))
chk(D, 4, "two_more", "gyrA: boi so trung vi (slide ghi 'khoang muoi sau lan')", "17", M, g(M, pg, 2) / g(M, pg, 3),
    "0,125 / 0,0075 = 16,7; 0,0075 la gia tri bi chan trai '<=0,015' DA CHIA DOI, khong phai MIC do duoc")
chk(D, 4, "two_more", "gyrA: MIC cao nhat dung bang nguong", "1", M, g(M, pg, 5), "max_don = 1.0 va nguong R = 1 (khang TU 1): bo gen do DA khang theo chinh cot 'Khang tu' cua slide")
chk(D, 4, "two_more", "gyrA: p sau Holm duoi 0.000001", "0.000000", M, g(M, pg, 8))
ln = [x for x in lines(M) if x.startswith("-- blaHERA mot minh")][0]
chk(D, 4, "two_more", "blaHERA: 22 bo gen o 0,125", "22", M, re.search(r"0\.125: (\d+)", ln).group(1))
chk(D, 4, "two_more", "blaHERA: tren 23", "23", M, g(M, pb, 0))
chk(D, 4, "two_more", "blaHERA: p sau Holm", "0.054", M, g(M, pb, 8))
# --- slide 5 loso
kg = [x for x in lines(K) if x.startswith("gop ngoai mau, danh muc goc")][0]
ks = [x for x in lines(K) if x.startswith("gop ngoai mau, danh muc sua")][0]


def kv(ln, key):
    return float(re.search(rf"'{key}': (?:np\.float64\()?([\d.]+)", ln).group(1))


for lab, ln, vals in (("goc", kg, ("87", "0.0353", "511", "0.0360", "0.8883")), ("sua ngoai mau", ks, ("89", "0.0361", "95", "0.0067", "0.9627"))):
    for key, v in zip(("FN", "bo_sot", "FP", "bao_nham", "f1"), vals):
        chk(D, 5, "loso", f"danh muc {lab}: {key}", v, K, kv(ln, key))
chk(D, 5, "loso", "8 serovar giu lai", "8", K, g(K, r"^\d+ bo gen, \d+ serovar", 1))
chk(D, 5, "loso", "10 thuoc", "10", J, len(nen))
for fam, drug, v in (("blaHERA", "AXO", "8"), ("gyrA", "CIP", "8"), ("aph", "GEN", "8"), ("ant", "GEN", "7")):
    chk(D, 5, "loso", f"({fam}, {drug}) tim ra o may lan", v, K, g(K, rf"^\s+\({fam}, {drug}\)", 0))
chk(D, 5, "loso", "them hai ca bo sot = 89 - 87", "2", K, kv(ks, "FN") - kv(kg, "FN"))
chk(D, 5, "loso", "bot 416 o bao nham = 511 - 95", "416", K, kv(kg, "FP") - kv(ks, "FP"))
# --- slide 6 internal
lg = [x for x in lines(L) if x.startswith("gop danh muc goc")][0]; ls = [x for x in lines(L) if x.startswith("gop danh muc sua")][0]
chk(D, 6, "internal", "noi bo: so bo gen", "1167", L, g(L, r"^\d+ bo gen noi bo", 0))
chk(D, 6, "internal", "goc: bo sot", "46", L, kv(lg, "FN")); chk(D, 6, "internal", "goc: bao nham", "162", L, kv(lg, "FP"))
chk(D, 6, "internal", "sua: bo sot", "46", L, kv(ls, "FN")); chk(D, 6, "internal", "sua: bao nham", "66", L, kv(ls, "FP"))
pgen = r"^\s*GEN 1167\s+13"
chk(D, 6, "internal", "F1 gentamicin, goc", "0.200", L, g(L, pgen, 10)); chk(D, 6, "internal", "F1 gentamicin, sua", "0.774", L, g(L, pgen, 11))
chk(D, 6, "internal", "96 bao nham bien mat = 162 - 66", "96", L, kv(lg, "FP") - kv(ls, "FP"),
    "con so RONG: L3 ghi GEN 92 o tot len va 3 o xau di, AXO 1, CIP 6 -> 99 o het bao nham va 3 o bao nham MOI")
# --- slide 7 gap
for lab, pat, vals in (("LR tru luat goc", r"^LR tru luat goc:", ("0.0597", "0.0169", "0.1197")),
                       ("luat sua tru luat goc", r"^luat sua tru luat goc:", ("0.0500", "0.0120", "0.1016"))):
    for i, v in enumerate(vals):
        chk(D, 7, "gap", f"{lab} [{i}]", v, K, g(K, pat, i))
chk(D, 7, "gap", "LR tru luat sua", "0.0097", K, g(K, r"^LR tru luat sua:", 0),
    f"khoang [{g(K, r'^LR tru luat sua:', 1)}; {g(K, r'^LR tru luat sua:', 2)}] cat qua 0; console O3 va V cho cung dai luong voi danh muc sua trong mau: {g(O, r'^LR ho tru luat sua:', 0)}")
chk(D, 7, "gap", "41 o", "41", K, g(K, r"^\d+ o du luc", 0))
ln = [x for x in lines(K) if re.search(r"^\d+ o du luc", x)][0]
chk(D, 7, "gap", "9 thuoc", "9", K, len(re.findall(r"'[A-Z]+': \d+", ln)))
chk(D, 7, "gap", "84 phan tram = 0,0500 / 0,0597", "84", K, 100 * g(K, r"^luat sua tru luat goc:", 0) / g(K, r"^LR tru luat goc:", 0))
# --- slide 8 allele
pk = r"^\s+GEN: o 6 \|"
for i, v in enumerate(("0.0645", "0.0140", "0.1181")):
    chk(D, 8, "allele", f"GEN, mo hinh tru ho da sua [{i}] (so cua K3, danh muc LOSO)", v, K, g(K, pk, i + 1))
po = r"^\s+GEN: o 6 \| LR ho tru luat ho sua"
chk(D, 8, "allele", "GEN, mo hinh allele tru luat allele", "0.0406", O, g(O, po, 4), f"khoang [{g(O, po, 5)}; {g(O, po, 6)}]")
chk(D, 8, "allele", "O3 cung giao thuc: GEN, LR ho tru luat ho sua (KHONG co tren slide; slide dung 0.0645 cua K3)", "0.0645", O, g(O, po, 1),
    f"dong tuong ung cua chinh console O3 la {g(O, po, 1)} [{g(O, po, 2)}; {g(O, po, 3)}], KHONG cat qua 0: len muc allele thi uoc luong diem gan nhu khong doi (0.0410 -> 0.0406), chi khoang rong ra")
chk(D, 8, "allele", "ca 41 o, luat hon", "0.0039", O, -g(O, r"^LR allele tru luat tot nhat:", 0))
chk(D, 8, "allele", "75 cot allele", "75", O, g(O, r"^ma tran allele", 1))
o3 = pd.read_csv(CAT / "o3_allele_lr.csv"); gg = o3[o3.thuoc == "GEN"].copy(); gg["d"] = gg.ap_LR_allele - gg.ap_luat_tot
chk(D, 8, "allele", "so o gentamicin duong", "4", CAT / "o3_allele_lr.csv", int((gg.d > 0).sum()), f"tren {len(gg)} o")
chk(D, 8, "allele", "Infantis gop", "0.205", CAT / "o3_allele_lr.csv", float(gg[gg.serovar == "Infantis"].d.iloc[0]),
    f"trung binh 6 o {gg.d.mean():.4f}; bo Infantis thi con {gg[gg.serovar != 'Infantis'].d.mean():.4f}")
chk(D, 8, "allele", "F1 luat allele", "0.9270", O, g(O, r"^\s*ngoai luat allele", 6)); chk(D, 8, "allele", "F1 bon dong sua", "0.9165", O, g(O, r"^\s*ngoai luat ho sua", 6))
# --- slide 9 nothing_left
nb = pd.read_csv(CAT / "n_by_drug.csv")
chk(D, 9, "nothing_left", "loi ngoai mau lon nhat, 9 thuoc", "0.0000", CAT / "n_by_drug.csv", float(nb.loi.max()),
    f"o {int((nb.ho_hay_chon == 'khong').sum())} trong 9 thuoc khong ho nao duoc chon ca (CHL, FIS, GEN, TET), nen cot 'trong kha hon' khong dung cho chung")
chk(D, 9, "nothing_left", "9 thuoc du o", "9", CAT / "n_by_drug.csv", len(nb))
n2 = pd.read_csv(CAT / "n_one_more_family_from_original.csv")
g2 = n2[n2.thuoc == "GEN"]
chk(D, 9, "nothing_left", "0,0156 o gentamicin", "0.0156", CAT / "n_one_more_family_from_original.csv", float(g2.loi.mean()),
    f"SAI NHAN: day la loi NGOAI MAU (chon tren 7, do tren serovar thu 8) khi bat dau tu danh muc GOC; ho duoc chon: {g2.ho_them.value_counts().to_dict()}; loi theo serovar: {dict(zip(g2.giu_lai, g2.loi))}")
# --- slide 10 fis
pf = r"^\s+FIS: o 6 \| LR ho tru luat ho sua"
for i, v in enumerate(("0.0191", "0.0027", "0.0378")):
    chk(D, 10, "fis", f"FIS, mo hinh allele tru luat tot nhat [{i}]", v, O, g(O, pf, i + 4))
ff = o3[o3.thuoc == "FIS"].copy(); ff["d"] = ff.ap_LR_allele - ff.ap_luat_tot
chk(D, 10, "fis", "so o FIS duong", "4", CAT / "o3_allele_lr.csv", int((ff.d.round(4) > 0).sum()), f"tren {len(ff)} o")
chk(D, 10, "fis", "1.709 nhan", "1709", O5, g(O5, r"^FIS:", 0)); chk(D, 10, "fis", "khang ma khong mang sul", "11", O5, g(O5, r"^khang ma khong mang sul", 0))
chk(D, 10, "fis", "mang sul ma khong khang", "12", O5, g(O5, r"^mang sul ma khong khang", 0))
p1 = pd.read_csv(CAT / "o5_fis_plus_one.csv")
chk(D, 10, "fis", "trong 11 ca, them mot ho cuu duoc (ho cuu duoc nhieu nhat)", "0", CAT / "o5_fis_plus_one.csv", 11 - int(p1.FN.min()),
    "SAI: " + "; ".join(f"{r.them} cuu {11 - r.FN} ca, bao nham {r.FP}, F1 {r.f1}" for r in p1[p1.FN < 11].sort_values("FN").itertuples())
    + f" | F1 khong con 0.955 o {int((p1.f1 < 0.955).sum())} trong {len(p1) - 1} ho; dieu dung la KHONG ho nao lam F1 tang")
chk(D, 10, "fis", "AUC trong nhom mang sul", "0.559", O5, g(O5, r"^trong nhom MANG sul", 2))
chk(D, 10, "fis", "luat co dem dong duoc (phan tram)", "51", V, g(V, r"^V1 du doan", 1), "dot AE sau do: 62,3 phan tram, phan con lai la bon bo gen Montevideo")
chk(D, 10, "fis", "nua con lai", "0.018", V, g(V, r"^\s+FIS\s+6", 4),
    f"day la phan con lai cua {g(V, r'^\s+FIS\s+6', 1)} (LR HO tru luat ho), khong phai mot nua cua 0,0191 ghi o dau slide")
ln = [x for x in lines(O5) if "12 ca mang sul ma khong khang" in x][0]
chk(D, 10, "fis", "12 ca nam trong 15 phan tram diem cao nhat: thu hang thap nhat", "0.85", O5, min(map(float, re.findall(r"0\.\d+", ln))))
# --- slide 11 conclusion
chk(D, 11, "conclusion", "511 o", "511", K, kv(kg, "FP")); chk(D, 11, "conclusion", "95 o", "95", K, kv(ks, "FP"))
chk(D, 11, "conclusion", "gia hai ca", "2", K, kv(ks, "FN") - kv(kg, "FN"))
chk(D, 11, "conclusion", "84 phan tram", "84", K, 100 * g(K, r"^luat sua tru luat goc:", 0) / g(K, r"^LR tru luat goc:", 0))
summ = (CAT / "SUMMARY_VI.md").read_text(encoding="utf-8")
chk(D, 11, "conclusion", "12 tren 12 du doan dat", "12", CAT / "SUMMARY_VI.md", len(re.findall(r"^\| [JKLMN]\d \|.*\*\*đạt\*\* \|$", summ, flags=re.M)))
chk(D, 1, "title", "muoi hai du doan chot truoc (J1-4, K1-3, L1-2, M1-2, N1)", "12", CAT / "PREREGISTRATION.md",
    len(re.findall(r"^- \*\*[JKLMN]\d\.\*\*", (CAT / "PREREGISTRATION.md").read_text(encoding="utf-8"), flags=re.M)))

# ============================================================ DECK 58
D = "58"; P = ERA / "part_p_console.txt"; S = ERA / "part_s_console.txt"; R = ERA / "part_r_console.txt"
P6 = ERA / "part_p6_console.txt"; X = ERA / "part_x_console.txt"
F4 = ROOT / "results/gr1_transfer_20261207/part_fgh_console.txt"
chk(D, 1, "title", "AUC doc thoi ky", "0.959", F4, g(F4, r"^AUC du doan 'phan lap 2015 hoac 2016'", 3))
pre_p = (ERA / "PREREGISTRATION.md").read_text(encoding="utf-8"); pre_r = (ERA / "PREREGISTRATION_R.md").read_text(encoding="utf-8")
chk(D, 1, "title", "tam du doan chot truoc (P1-5, R1-3)", "8", ERA / "PREREGISTRATION.md",
    len(re.findall(r"^- \*\*P\d\.\*\*", pre_p, flags=re.M)) + len(re.findall(r"^- \*\*R\d\.\*\*", pre_r, flags=re.M)))
truot = sum(1 for x in lines(P) + lines(R) if re.match(r"^(P|R)\d .*TRUOT", x))
chk(D, 1, "title", "bon du doan sai (dong TRUOT trong console P va R)", "4", P, truot)
ln = [x for x in lines(P) if x.startswith("so bo gen moi thoi ky")][0]
chk(D, 2, "setup", "1.167 bo gen", "1167", P, g(P, r"^\d+ bo gen \|", 0)); chk(D, 2, "setup", "454", "454", P, re.findall(r": (\d+)", ln)[0]); chk(D, 2, "setup", "713", "713", P, re.findall(r": (\d+)", ln)[1])
sa_c = r"^accessory 4\.073 cot cu"; sa_m = r"^\s+moi\s+0\.1596"; sf_c = r"^ho gene 30 cot\s+cu"; sf_m = r"^\s+moi\s+0\.0392"
# vi tri so tren dong S 'cu': [4.073 | 30] ngau_nhien_tb min max khac_thoi_ky kc_tb kc_min kc_max tb_thuoc_nn tb_thuoc_khac kc_tb_thuoc min max
chk(D, 3, "main", "accessory ngau nhien, cu", "0.1489", S, g(S, sa_c, 1)); chk(D, 3, "main", "accessory ngau nhien, moi", "0.1596", S, g(S, sa_m, 0))
chk(D, 3, "main", "accessory khac thoi ky, cu", "0.2639", S, g(S, sa_c, 4)); chk(D, 3, "main", "accessory khac thoi ky, moi", "0.1654", S, g(S, sa_m, 3))
chk(D, 3, "main", "ho gene ngau nhien, cu", "0.0809", S, g(S, sf_c, 1)); chk(D, 3, "main", "ho gene ngau nhien, moi", "0.0392", S, g(S, sf_m, 0))
chk(D, 3, "main", "ho gene khac thoi ky, cu", "0.0944", S, g(S, sf_c, 4)); chk(D, 3, "main", "ho gene khac thoi ky, moi", "0.0630", S, g(S, sf_m, 3))
chk(D, 3, "main", "luat, cu", "0.0702", P, g(P, r"^luat\s+2015 toi 2016\s+413\s+29", 6)); chk(D, 3, "main", "luat, moi", "0.0177", P, g(P, r"^\s+2017 toi 2022\s+508\s+9\s+7", 6))
chk(D, 3, "main", "nhanh cat co, cu", "0.1792", P, g(P, r"^ngau nhien cat co 2015 toi 2016\s+413\s+74", 6),
    "tieu de bang ghi '10 lan chia phan'; so nay tu MOT lan chia cua part_p (cung lan do nhanh ngau nhien la 0.1356, khong phai 0.1489)")
chk(D, 3, "main", "nhanh cat co, moi", "0.2008", P, g(P, r"^\s+2017 toi 2022\s+508\s+102", 6), "mot lan chia")
chk(D, 3, "main", "0.149", "0.149", S, g(S, sa_c, 1)); chk(D, 3, "main", "0.264", "0.264", S, g(S, sa_c, 4))
chk(D, 4, "stability", "accessory ve cu: gop", "0.1150", S, g(S, sa_c, 5)); chk(D, 4, "stability", "accessory ve cu: min", "0.0969", S, g(S, sa_c, 6)); chk(D, 4, "stability", "accessory ve cu: max", "0.1259", S, g(S, sa_c, 7))
chk(D, 4, "stability", "accessory toi moi: gop", "0.0057", S, g(S, sa_m, 4), f"10 hat tu {g(S, sa_m, 5)} toi {g(S, sa_m, 6)}: cat qua 0")
chk(D, 4, "stability", "ho gene ve cu: gop", "0.0136", S, g(S, sf_c, 5)); chk(D, 4, "stability", "ho gene ve cu: min", "0.0121", S, g(S, sf_c, 6)); chk(D, 4, "stability", "ho gene ve cu: max", "0.0145", S, g(S, sf_c, 7))
chk(D, 4, "stability", "ho gene toi moi: gop", "0.0238", S, g(S, sf_m, 4))
chk(D, 4, "stability", "ho gene toi moi: min", "0.0217", S, g(S, sf_m, 5),
    "CAU TREN SLIDE 'chieu do khong bi phat gi, voi ca hai mo hinh' SAI voi ho gene: 10 hat tu +0.0217 toi +0.0276, KHONG cat qua 0")
chk(D, 4, "stability", "ho gene toi moi: max", "0.0276", S, g(S, sf_m, 6))
chk(D, 4, "stability", "con so dau tien bao nham 0.1732", "0.1732", P, g(P, r"^P1 du doan", 5))
chk(D, 4, "stability", "gop theo ca khang", "0.115", S, g(S, sa_c, 5)); chk(D, 4, "stability", "khong trong so", "0.161", S, g(S, sa_c, 10))
chk(D, 4, "stability", "muoi lan chay", "10", S, g(S, r"^bo sot gop 7 thuoc chinh", 1))
chk(D, 5, "lookup", "F1 luat, cu", "0.9588", P, g(P, r"^luat\s+2015 toi 2016\s+413\s+29", 7)); chk(D, 5, "lookup", "F1 luat, moi", "0.9842", P, g(P, r"^\s+2017 toi 2022\s+508\s+9\s+7", 7))
chk(D, 5, "lookup", "F1 ho gene khac thoi ky, cu", "0.9433", P, g(P, r"^khac thoi ky\s+2015 toi 2016\s+413\s+39", 7)); chk(D, 5, "lookup", "F1 ho gene khac thoi ky, moi", "0.9597", P, g(P, r"^\s+2017 toi 2022\s+508\s+32", 7))
chk(D, 5, "lookup", "F1 accessory khac thoi ky, cu", "0.8261", P, g(P, r"^khac thoi ky\s+2015 toi 2016\s+413\s+109", 7)); chk(D, 5, "lookup", "F1 accessory khac thoi ky, moi", "0.8322", P, g(P, r"^\s+2017 toi 2022\s+508\s+84", 7))
xa_c = r"tat ca 1\.167 bo gen\s+cu"; xa_m = r"tat ca 1\.167 bo gen\s+moi"; xb_c = r"da bo 20 bo gen khang trong\s+cu"; xb_m = r"da bo 20 bo gen khang trong\s+moi"
# vi tri so tren dong X 'tat ca 1.167 bo gen cu 413 29 0.0702': [1.167] R FN bo_sot ; dong 'da bo 20 ...': [20] R FN bo_sot
chk(D, 5, "lookup", "29", "29", X, g(X, xa_c, 2)); chk(D, 5, "lookup", "413", "413", X, g(X, xa_c, 1))
chk(D, 5, "lookup", "9", "9", X, g(X, xa_m, 2)); chk(D, 5, "lookup", "508", "508", X, g(X, xa_m, 1))
chk(D, 5, "lookup", "0.0702", "0.0702", X, g(X, xa_c, 2) / g(X, xa_c, 1)); chk(D, 5, "lookup", "0.0177", "0.0177", X, g(X, xa_m, 2) / g(X, xa_m, 1))
chk(D, 5, "lookup", "gap bon lan", "4", X, (g(X, xa_c, 2) / g(X, xa_c, 1)) / (g(X, xa_m, 2) / g(X, xa_m, 1)))
chk(D, 5, "lookup", "0.1489", "0.1489", S, g(S, sa_c, 1)); chk(D, 5, "lookup", "0.2639", "0.2639", S, g(S, sa_c, 4))
chk(D, 6, "not_twenty", "18 trong 20", "18", X, g(X, r"^bo gen co o khang ma trong gene", 1)); chk(D, 6, "not_twenty", "20 bo gen", "20", X, g(X, r"^bo gen co o khang ma trong gene", 0))
chk(D, 6, "not_twenty", "khoang cach, ca 1.167", "0.1732", P, g(P, r"^P4 khoang cach", 3)); chk(D, 6, "not_twenty", "khoang cach, da bo 20", "0.1411", P, g(P, r"^P4 khoang cach", 4))
chk(D, 6, "not_twenty", "nguong mot nua: duoi 0.0870", "0.0870", P, g(P, r"^P4 khoang cach", 3) / 2, "mot nua cua 0.1732 la 0.0866; slide ghi 0.0870 (lam tron 3 chu so roi them so 0)")
chk(D, 6, "not_twenty", "18 phan tram", "18", P, g(P, r"^P4 khoang cach", 5))
chk(D, 6, "not_twenty", "mot lan chia xe dich khoang 0.05", "0.05", S, g(S, sa_c, 12) - g(S, sa_c, 11), "khoang cach trung binh theo thuoc qua 10 hat: max tru min")
for lab, patt, vals in (("ca 1.167, cu", xa_c, ("0.0702", "29", "413")), ("ca 1.167, moi", xa_m, ("0.0177", "9", "508")),
                        ("bo 20, cu", xb_c, ("0.0054", "2", "371")), ("bo 20, moi", xb_m, ("0.0040", "2", "499"))):
    chk(D, 7, "labels", f"luat bo sot, {lab}: ti le", vals[0], X, g(X, patt, 3)); chk(D, 7, "labels", f"luat bo sot, {lab}: FN", vals[1], X, g(X, patt, 2)); chk(D, 7, "labels", f"luat bo sot, {lab}: R", vals[2], X, g(X, patt, 1))
chk(D, 7, "labels", "ti so, ca 1.167", "4.0", X, (g(X, xa_c, 2) / g(X, xa_c, 1)) / (g(X, xa_m, 2) / g(X, xa_m, 1)))
chk(D, 7, "labels", "ti so, da bo 20", "1.4", X, (g(X, xb_c, 2) / g(X, xb_c, 1)) / (g(X, xb_m, 2) / g(X, xb_m, 1)),
    "console tinh tu hai so DA LAM TRON 0.0054 / 0.0040 = 1.35 roi in 1.4; ti so dung la (2/371)/(2/499) = 499/371 = 1.345 -> 1.3")
chk(D, 7, "labels", "18.5 phan tram", "18.5", P, g(P, r"^P4 khoang cach", 5), "slide ngay truoc vua viet con so 18 phan tram KHONG phan giai duoc voi nhieu chia phan")
p6g = r"^\s+gop 413"
chk(D, 8, "who", "109 o", "109", P6, g(P6, p6g, 1)); chk(D, 8, "who", "413", "413", P6, g(P6, p6g, 0)); chk(D, 8, "who", "luat goi dung 80", "80", P6, g(P6, p6g, 2))
ln = [x for x in lines(P6) if x.startswith("so ho gene ma cac bo gen do mang")][0]
chk(D, 8, "who", "khong mang ho nao: 26", "26", P6, re.search(r"\{0: (\d+)", ln).group(1))
chk(D, 8, "who", "chia ngau nhien: 61", "61", P6, g(P6, r"\| gop \d+ tren 413", -2))
chk(D, 8, "who", "ba phan tu = 80/109 (phan tram)", "73", P6, 100 * g(P6, p6g, 2) / g(P6, p6g, 1))
mg = pd.read_csv(ERA / "p6_missed_genomes.csv")
chk(D, 8, "who", "trung vi diem 0.047", "0.047", ERA / "p6_missed_genomes.csv", float(mg.diem.median()),
    f"0.047 la trung vi tren CA 109 o; slide gan no cho cac ca co gene. Rieng {int(mg.luat_goi_khang.sum())} o luat bat duoc: trung vi {mg[mg.luat_goi_khang].diem.median():.3f}; {int((~mg.luat_goi_khang).sum())} o con lai: {mg[~mg.luat_goi_khang].diem.median():.3f}")
chk(D, 9, "lineage", "accessory ngau nhien, cu", "0.1477", R, g(R, r"^\s+ngau nhien\s+cu\s+413\s+61", 4)); chk(D, 9, "lineage", "accessory ngau nhien, moi", "0.1634", R, g(R, r"^\s+moi\s+508\s+83\s+47", 4))
chk(D, 9, "lineage", "K150 ngau nhien, cu", "0.4431", R, g(R, r"^\s+ngau nhien\s+cu\s+413\s+183", 4), "slide viet 'bo sot HON mot nua': 0.4431 va 0.4961 (gop) deu DUOI mot nua; chi K300 va trung binh theo thuoc 0.53 moi tren")
chk(D, 9, "lineage", "K150 ngau nhien, moi", "0.4961", R, g(R, r"^\s+moi\s+508\s+252", 4))
chk(D, 9, "lineage", "K300 ngau nhien, cu", "0.5036", R, g(R, r"^\s+ngau nhien\s+cu\s+413\s+208", 4)); chk(D, 9, "lineage", "K300 ngau nhien, moi", "0.5197", R, g(R, r"^\s+moi\s+508\s+264", 4))
chk(D, 9, "lineage", "150 cum", "150", R, g(R, r"^\d+ bo gen \| 150 cum", 1)); chk(D, 9, "lineage", "300 cum", "300", R, g(R, r"^\d+ bo gen \| 150 cum", 3))
chk(D, 9, "lineage", "12.8 phan tram", "12.8", R, 100 * g(R, r"^R3 bon thuoc", 2))
chk(D, 10, "wrong", "ba thuoc chenh", "3", P, g(P, r"^P5 du doan", 5)); chk(D, 10, "wrong", "0.53", "0.53", R, g(R, r"^R1 bo sot", 3)); chk(D, 10, "wrong", "0.17", "0.17", R, g(R, r"^R1 bo sot", 1))
chk(D, 10, "wrong", "0.128", "0.128", R, g(R, r"^R3 bon thuoc", 2)); chk(D, 10, "wrong", "0.296 o 300 cum", "0.296", R, g(R, r"doi chieu K300", 1))
chk(D, 10, "wrong", "mo hinh chi dung dong 'tot len' (khoang cach K150 ve thoi ky cu)", "-0.1327", R, g(R, r"^R2 khoang cach", 2),
    "chi dung cho K150 ve thoi ky cu; toi thoi ky moi K150 TE di (0.5425 -> 0.7109 trung binh thuoc), va K300 te di o ca hai chieu (0.5633 -> 0.6573, 0.5214 -> 0.6620)")
chk(D, 11, "conclusion", "0.149", "0.149", S, g(S, sa_c, 1)); chk(D, 11, "conclusion", "0.264", "0.264", S, g(S, sa_c, 4))
chk(D, 11, "conclusion", "ho gene: muc phat duoi 0.024 ca hai chieu", "0.024", S, max(g(S, sf_c, 5), g(S, sf_m, 4)),
    f"hai trung binh 0.0136 va 0.0238 deu duoi 0.024; hat lon nhat {g(S, sf_m, 6)}")

# ============================================================ DECK 60
D = "60"; Y = ERA / "part_y_console.txt"; Z = ERA / "part_z_console.txt"; AA = ERA / "part_aa_console.txt"
U = ERA / "part_u_console.txt"; W = ERA / "part_w_console.txt"; T = ERA / "part_t_console.txt"; AC = ERA / "part_ac_console.txt"
yc = r"^cu\s+413\s+0\.1477"
chk(D, 1, "title", "deck 58: do nhay truoc (1 - 0.1489)", "0.85", S, 1 - g(S, sa_c, 1), "slide viet 'mat NUA do nhay'")
chk(D, 1, "title", "deck 58: do nhay sau (1 - 0.2639)", "0.74", S, 1 - g(S, sa_c, 4), "do nhay 0.851 -> 0.736: mat 0.115, tuc 13.5 phan tram cua no, khong phai mot nua")
chk(D, 2, "failed", "3 tren 7 thuoc", "3", P, g(P, r"^P5 du doan", 5)); chk(D, 2, "failed", "0.53", "0.53", R, g(R, r"^R1 bo sot", 3)); chk(D, 2, "failed", "0.17", "0.17", R, g(R, r"^R1 bo sot", 1))
chk(D, 2, "failed", "gan hon 26 phan tram (ti so cat co 0.7448)", "26", W, 100 * (1 - g(W, r"^accessory 4\.073 cot\s+jaccard", 5)), "ti so khong cat co 0.6852 -> 31 phan tram")
chk(D, 2, "failed", "dau accessory giu lai (da chuan)", "0.82", T, g(T, r"^accessory: giu lai trung binh", 2)); chk(D, 2, "failed", "dau ho gene giu lai (da chuan)", "0.83", T, g(T, r"^ho gene: giu lai trung binh", 2))
yt = pd.read_csv(ERA / "y_threshold.csv")
r3 = int(yt[(yt.thoi_ky == "cu") & yt.thuoc.isin(["AMP", "FIS", "TET"])].R.sum()); rall = int(yt[yt.thoi_ky == "cu"].R.sum())
chk(D, 2, "failed", "290 o khang cua ba thuoc chenh", "290", ERA / "y_threshold.csv", r3); chk(D, 2, "failed", "tren 413", "413", ERA / "y_threshold.csv", rall)
chk(D, 2, "failed", "70 phan tram", "70", ERA / "y_threshold.csv", 100 * r3 / rall)
names = (("bo sot 0,5 ngau nhien", "0.1477", 3, "ranking"), ("bo sot 0,5 khac thoi ky", "0.2639", 3, "ranking"), ("khoang cach 0,5", "0.1162", 3, "ranking"),
         ("bo sot nguong than ngau nhien", "0.1259", 4, "oracle"), ("bo sot nguong than khac thoi ky", "0.1550", 4, "oracle"), ("khoang cach nguong than", "0.0291", 4, "oracle"),
         ("AP ngau nhien", "0.9328", 3, "ranking"), ("AP khac thoi ky", "0.8910", 3, "ranking"), ("AUC ngau nhien", "0.9743", 3, "ranking"), ("AUC khac thoi ky", "0.9566", 3, "ranking"))
for i, (nm, v, sl, fn) in enumerate(names):
    chk(D, sl, fn, nm, v, Y, g(Y, yc, i + 1))
chk(D, 3, "ranking", "AP giam", "0.0418", Y, g(Y, yc, 7) - g(Y, yc, 8)); chk(D, 3, "ranking", "AUC giam", "0.0177", Y, g(Y, yc, 9) - g(Y, yc, 10))
chk(D, 3, "ranking", "0.042", "0.042", Y, g(Y, yc, 7) - g(Y, yc, 8)); chk(D, 3, "ranking", "0.018", "0.018", Y, g(Y, yc, 9) - g(Y, yc, 10)); chk(D, 3, "ranking", "0.116", "0.116", Y, g(Y, yc, 3))
seeds = pd.Series([float(NUM.findall(x)[1]) for x in lines(AC)[5:15]])
chk(D, 3, "ranking", "nhanh ngau nhien xe dich khoang 0.01 giua cac lan chia (do lech chuan 10 hat cua AC)", "0.01", AC, seeds.std(), f"10 hat L2: {seeds.min()} toi {seeds.max()}")
chk(D, 3, "ranking", "deck 58 ghi 0.1489", "0.1489", S, g(S, sa_c, 1))
chk(D, 4, "oracle", "0.5: ngau nhien", "0.1477", Y, g(Y, yc, 1)); chk(D, 4, "oracle", "0.5: khac thoi ky", "0.2639", Y, g(Y, yc, 2)); chk(D, 4, "oracle", "0.5: khoang cach", "0.1162", Y, g(Y, yc, 3))
chk(D, 4, "oracle", "0.116", "0.116", Y, g(Y, yc, 3)); chk(D, 4, "oracle", "0.029", "0.029", Y, g(Y, yc, 6))
chk(D, 4, "oracle", "75 phan tram", "75", Y, 100 * (g(Y, yc, 3) - g(Y, yc, 6)) / g(Y, yc, 3))
chk(D, 4, "oracle", "AC: so voi nhanh cat co", "0.0099", AC, g(AC, r"khoang cach voi nhanh CAT CO", 0), f"khoang [{g(AC, r'khoang cach voi nhanh CAT CO', 1)}; {g(AC, r'khoang cach voi nhanh CAT CO', 2)}]")
chk(D, 4, "oracle", "AC: L1", "-0.0010", AC, g(AC, r"khoang cach voi nhanh CAT CO", 0, nth=1))
chk(D, 4, "oracle", "713 bo gen huan luyen", "713", AC, g(AC, r"^\d+ bo gen \| \d+ cot", 3)); chk(D, 4, "oracle", "khoang 933 = 1167 x 4/5 (slide ghi 'khoang 933')", "933", AC, int(g(AC, r"^\d+ bo gen \| \d+ cot", 0) * 0.8), "1167 x 0,8 = 933,6")
acd = {k: float(v) for k, v in re.findall(r"'(\w+)': ([\d.]+)", [x for x in lines(AC) if x.startswith("trung binh 10 hat")][0])}
gap05 = acd["bo_sot05_vuot"] - acd["bo_sot05_cat_co"]
chk(D, 4, "oracle", "AC, phep so dung: khoang cach o 0,5 voi nhanh CAT CO (10 hat) (KHONG co tren slide; slide van ghi 0.116 va 75 phan tram)", "0.116", AC, gap05,
    f"voi phep so ma chinh dot AC goi la dung, muc phat o 0,5 la {gap05:.4f} va phan nguong la ({gap05:.4f} - 0.0099)/{gap05:.4f} = {100 * (gap05 - 0.0099) / gap05:.0f} phan tram, khong phai 75")
chk(D, 5, "undercall", "goi khang, kiem cu", "0.1024", Y, g(Y, r"^cu\s+0\.1024", 0)); chk(D, 5, "undercall", "khang that, cu", "0.1312", Y, g(Y, r"^cu\s+0\.1024", 1))
chk(D, 5, "undercall", "goi khang, kiem moi", "0.1029", Y, g(Y, r"^moi\s+0\.1029", 0)); chk(D, 5, "undercall", "khang that, moi", "0.1023", Y, g(Y, r"^moi\s+0\.1029", 1))
ln = [x for x in lines(Y) if x.startswith("bao nham cua nhanh vuot thoi ky")][0]
chk(D, 5, "undercall", "bao nham 19", "19", Y, re.search(r"'cu': (\d+)", ln).group(1)); chk(D, 5, "undercall", "bao nham 87", "87", Y, re.search(r"'moi': (\d+)", ln).group(1))
chk(D, 5, "undercall", "0.131", "0.131", Y, g(Y, r"^cu\s+0\.1024", 1))
chk(D, 5, "undercall", "'khoang 0.103, vi do la ti le no duoc huan luyen': ti le huan luyen cua mo hinh KIEM TREN THOI KY MOI (= ti le that cua thoi ky cu)", "0.103", Y, g(Y, r"^cu\s+0\.1024", 1),
    "SAI cho dong thu hai cua bang: mo hinh kiem tren thoi ky moi duoc huan luyen o thoi ky cu, ti le 0.1312, ma no goi 0.1029 (ti le that 0.1023)")
qp = pd.read_csv(ERA / "q_gcn_published_by_era.csv")
for drug, v in (("AXO", "0"), ("FOX", "0"), ("CHL", "0"), ("AMP", "12"), ("AUG", "4")):
    sub = qp[qp.thuoc == drug]
    chk(D, 6, "gcn", f"GCN da cong bo, {drug}: so lan goi khang", v, ERA / "q_gcn_published_by_era.csv", int(sub.FP.sum() + sub.TP.sum()), f"n = {int(sub.n.sum())}")
    chk(D, 6, "gcn", f"GCN da cong bo, {drug}: tren 234", "234", ERA / "q_gcn_published_by_era.csv", int(sub.n.sum()))
qq = pd.read_csv(ERA / "q_gcn_pooled.csv")
chk(D, 6, "gcn", "GCN khac thoi ky: goi khang 0 lan (kiem cu)", "0", ERA / "q_gcn_pooled.csv", float(qq[(qq.nhanh == "GCN khac thoi ky") & (qq.thoi_ky == "cu")][["FP", "TP"]].sum(axis=1).iloc[0]))
chk(D, 6, "gcn", "GCN khac thoi ky: goi khang 20 lan (kiem moi)", "20", ERA / "q_gcn_pooled.csv", float(qq[(qq.nhanh == "GCN khac thoi ky") & (qq.thoi_ky == "moi")][["FP", "TP"]].sum(axis=1).iloc[0]))
chk(D, 6, "gcn", "slide: GCN mat 0.03 toi 0.05 AUC, 'co bang' hoi quy logistic. LR mat (kiem cu)", "0.03", Y, g(Y, yc, 9) - g(Y, yc, 10),
    "LR mat 0.0177 (cu) va 0.0116 (moi): 0.03 toi 0.05 cua GCN la gap 1.7 toi 4.3 lan, va console Q ghi ro KHONG duoc tru hai so vi tap kiem khac nhau (234 so voi 454/713 bo gen)")
zc1 = r"^L1, C=1 cu\s+413"; zc2 = r"^L2, C=1 cu\s+413"
# vi tri so tren dong Z 'L1, C=1 cu 413 0.1259 0.1017 0.0242 8 0.9537 0.9742': [1, 1] R bs05 bs_than gia FP05 ap auc
for nm, v2, v1, i in (("bo sot o 0,5", "0.2639", "0.1259", 3), ("bo sot nguong than", "0.1550", "0.1017", 4), ("AP", "0.8910", "0.9537", 7)):
    chk(D, 7, "sparse", f"L2 {nm}", v2, Z, g(Z, zc2, i)); chk(D, 7, "sparse", f"L1 {nm}", v1, Z, g(Z, zc1, i))
chk(D, 7, "sparse", "L2 bao nham", "19", Z, g(Z, zc2, 6)); chk(D, 7, "sparse", "L1 bao nham", "8", Z, g(Z, zc1, 6), "DEM_20261208_VI.md dong 36 va SUMMARY muc 11 van ghi 7 o")
chk(D, 7, "sparse", "L2 so cot khac 0", "4066", U, g(U, r"^L2, C=1 \(hien nay\) cu", 10)); chk(D, 7, "sparse", "L1 so cot khac 0", "60", U, g(U, r"^L1, C=1\s+cu", 10))
chk(D, 7, "sparse", "0.126", "0.126", Z, g(Z, zc1, 3)); chk(D, 7, "sparse", "0.155", "0.155", Z, g(Z, zc2, 4))
chk(D, 7, "sparse", "AP cao hon", "0.063", Z, g(Z, zc1, 7) - g(Z, zc2, 7))
chk(D, 7, "sparse", "chia ngau nhien: L1", "0.1041", U, g(U, r"^L1, C=1\s+cu", 3)); chk(D, 7, "sparse", "chia ngau nhien: L2", "0.1477", U, g(U, r"^L2, C=1 \(hien nay\) cu", 3))
ac = r"^cu\s+413\s+0\.1477\s+0\.2639\s+0\.2615"; a4 = r"^cu\s+413\s+0\.2639\s+0\.2470"
chk(D, 8, "fixit", "nguong 0,5", "0.2639", AA, g(AA, ac, 2)); chk(D, 8, "fixit", "bao nham 0,5", "19", AA, g(AA, ac, 6))
chk(D, 8, "fixit", "EM", "0.2615", AA, g(AA, ac, 3)); chk(D, 8, "fixit", "EM bao nham", "17", AA, g(AA, ac, 7))
chk(D, 8, "fixit", "chinh theo ti le that", "0.2470", AA, g(AA, a4, 2)); chk(D, 8, "fixit", "bao nham", "22", AA, g(AA, a4, 5))
chk(D, 8, "fixit", "cat o phan vi ti le that", "0.1453", AA, g(AA, a4, 3)); chk(D, 8, "fixit", "bao nham", "60", AA, g(AA, a4, 6))
chk(D, 8, "fixit", "chia ngau nhien o 0,5", "0.1477", AA, g(AA, ac, 1))
chk(D, 8, "fixit", "EM lay lai", "0.002", AA, g(AA, ac, 2) - g(AA, ac, 3))
chk(D, 8, "fixit", "tren 0.119 co the lay (= 0.2639 - 0.1453)", "0.119", AA, g(AA, a4, 1) - g(AA, a4, 3), "SUMMARY muc 15 dung mau so khac cho cung cau: 0,0024 tren 0,0871; khoang cach voi chia ngau nhien la 0.1162")
chk(D, 8, "fixit", "ti le that lay lai", "0.017", AA, g(AA, a4, 1) - g(AA, a4, 2))
ln = [x for x in lines(AA) if x.startswith("nguong phan vi trung binh theo thuoc")][0]
chk(D, 8, "fixit", "nguong tuong ung", "0.093", AA, re.search(r"'cu': ([\d.]+)", ln).group(1))
chk(D, 8, "fixit", "41 o bao nham them", "41", AA, g(AA, a4, 6) - g(AA, a4, 4))
chk(D, 8, "fixit", "49 ca khang bat lai", "49", AA, round((g(AA, a4, 1) - g(AA, a4, 3)) * 413))
chk(D, 8, "fixit", "tren 454 bo gen", "454", AC, g(AC, r"^\d+ bo gen \| \d+ cot", 2))
chk(D, 8, "fixit", "EM gan su that hon (cu): |pi_em - pi_that|", "0.0254", AA, g(AA, r"^\s+cu: \|pi_em tru pi_that\|", 0))
chk(D, 9, "still", "luat, cu", "0.0702", AB, g(AB, r"^cu\s+413", 1)); chk(D, 9, "still", "luat, moi", "0.0177", AB, g(AB, r"^moi\s+508", 1))
chk(D, 9, "still", "L1 khac thoi ky, cu", "0.1259", U, g(U, r"^L1, C=1\s+cu", 4)); chk(D, 9, "still", "L1 khac thoi ky, moi", "0.1634", U, g(U, r"^\s+moi\s+508\s+0\.1102", 2))
chk(D, 9, "still", "L2 khac thoi ky, cu", "0.2639", U, g(U, r"^L2, C=1 \(hien nay\) cu", 4)); chk(D, 9, "still", "L2 khac thoi ky, moi", "0.1654", U, g(U, r"^\s+moi\s+508\s+0\.1634\s+0\.1654", 2))
chk(D, 9, "still", "60 o", "60", AB, g(AB, r"mo hinh, khop so o cua luat", 1))
chk(D, 9, "still", "50 o", "50", AB, g(AB, r"^\s+luat sua", 1),
    f"danh muc sua o part_ab suy tu TOAN BO cohort ngoai (trong mau cho tung serovar giu lai); danh muc LOSO cua K3 cho luat bo sot {g(K, r'^gop o du luc', 2)} tren cung 41 o")
chk(D, 9, "still", "0.162", "0.162", AB, g(AB, r"^cu\s+413", 3)); chk(D, 9, "still", "0.070", "0.070", AB, g(AB, r"^cu\s+413", 1))
d05 = g(AB, r"mo hinh o nguong 0,5", 3) - g(AB, r"^\s+luat sua", 1); dk = g(AB, r"mo hinh, khop so o cua luat", 1) - g(AB, r"^\s+luat sua", 1)
chk(D, 9, "still", "76 o = 126 - 50", "76", AB, d05); chk(D, 9, "still", "10 o = 60 - 50", "10", AB, dk); chk(D, 9, "still", "87 phan tram", "87", AB, 100 * (1 - dk / d05))
chk(D, 9, "still", "2 tren 371", "371", X, g(X, xb_c, 1)); chk(D, 9, "still", "2 tren 499", "499", X, g(X, xb_m, 1)); chk(D, 9, "still", "20 bo gen", "20", X, g(X, r"^bo gen co o khang ma trong gene", 0))
chk(D, 10, "conclusion", "AP giam", "0.042", Y, g(Y, yc, 7) - g(Y, yc, 8))
chk(D, 10, "conclusion", "AC: 0.0191 trong 0.029", "0.0191", AC, g(AC, r"gia cua co tap huan luyen o nguong than", 0)); chk(D, 10, "conclusion", "0.029", "0.029", Y, g(Y, yc, 6))

T_ = pd.DataFrame(rows)
T_.to_csv(OUT / "docs_a_number_sources.csv", index=False)
pd.set_option("display.width", 320); pd.set_option("display.max_colwidth", 140); pd.set_option("display.max_rows", 600)
print(f"tong so con so da doi chieu: {len(T_)} | khop {int(T_.khop.sum())} | KHONG khop {int((~T_.khop).sum())}")
print(T_.groupby("deck").khop.agg(n="size", khop="sum").to_string())
print("\n--- cac dong KHONG khop sau khi lam tron ve so chu so cua slide:")
print(T_[~T_.khop][["deck", "slide", "ham", "mo_ta", "tren_slide", "nguon", "gia_tri_nguon", "ghi_chu"]].to_string(index=False))
print("\n--- cac dong khop nhung co ghi chu:")
print(T_[T_.khop & (T_.ghi_chu != "")][["deck", "slide", "ham", "mo_ta", "tren_slide", "gia_tri_nguon", "ghi_chu"]].to_string(index=False))
