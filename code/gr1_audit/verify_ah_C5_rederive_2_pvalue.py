# -*- coding: utf-8 -*-
# verify_ah_C5_rederive_2_pvalue.py
# C5 (dot AH): "18 tren 20 bo gen thuoc 2015 toi 2016, p nhi thuc mot phia 3,16e-06".
# Duong thu ba, viet truoc khi mo part_ah2.py va audit_ah_1_counts.py.
#
# Tap bo gen "hut gene" duoc dung lai tu du lieu tho theo NHIEU dinh nghia, de biet con so 18/20
# phu thuoc dinh nghia toi dau:
#   S18  : 4 lop BL, C, Su, T; cot 'Resistance Determinants' cua NARMS; bang gene -> lop tu dat
#   S20  : 6 lop (them Gen, Cot); Gen <- aac(3)*, ant(2'')* ; Cot <- dfrA*
#   S19  : nhu S20 nhung Gen <- them aac(6')-IIc (chinh NARMS du doan Gen cho bo gen mang no)
#   S21n : 6 lop, khong dung bang gene -> lop nao: so 'Resistance Pattern' voi
#          'Predictive Resistance Pattern' (kieu hinh ma NARMS tu du doan tu genome)
#   A21  : bo gen co it nhat mot o bo sot theo luat sua tren ma tran ho gene chu giai lai (buoc 1)
#   S17  : bo gen giu cac o bo sot ma khong co gene cua lop ay = A21 giao S18
# Sau do tinh p theo nhieu khung tham chieu, va kiem cong thuc bang mo phong.
import sys, re, math
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
import pandas as pd
from scipy import stats

ROOT = "C:/Users/naryl/Downloads/salmonella/salmonella"
OUT = ROOT + "/results/gr1_audit_20261208"

s = pd.read_csv(ROOT + "/data/gr1_gcn/source_samples.csv", dtype=str, keep_default_na=False)
assert len(s) == 1167
s["nam"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
s["cu"] = s["nam"].isin([2015, 2016])
N = len(s); K = int(s["cu"].sum())
print(f"cohort: N = {N}, cu (2015-2016) = {K}, muc nen = {K / N:.6f}")

# ---------------------------------------------------------------- 1. kieu hinh theo lop
TOK = re.compile(r"[A-Z][a-z]*(?:\(I/R\))?")
def toks(x):
    x = x.strip()
    if x.lower().startswith("no "):
        return set()
    return set(TOK.findall(x))

LOP = {"BL": {"A", "Au", "Cx", "Tio", "Fox"}, "C": {"C"}, "Su": {"Su"}, "T": {"T"}, "Gen": {"Gen"}, "Cot": {"Cot"}}
L6 = ["BL", "C", "Su", "T", "Gen", "Cot"]; L4 = ["BL", "C", "Su", "T"]
s["kh"] = s["Resistance Pattern"].map(toks)
s["dd"] = s["Predictive Resistance Pattern"].map(toks)
print("token kieu hinh:", sorted(set().union(*s["kh"])))
print("token du doan cua NARMS:", sorted(set().union(*s["dd"])))
for k, T in LOP.items():
    s["p_" + k] = s["kh"].map(lambda z, T=T: len(z & T) > 0)
    s["q_" + k] = s["dd"].map(lambda z, T=T: len(z & T) > 0)

# gene theo lop tu cot determinant (chuoi tho cua NARMS)
def dtok(x):
    x = x.strip()
    if x == "" or x.lower().startswith("no determinants"):
        return []
    return [t for t in x.split() if t]
s["det"] = s["Resistance Determinants"].map(dtok)
def co(L, pred):
    return any(pred(t.lower()) for t in L)
GENE = {
    "BL": lambda t: t.startswith("bla"),
    "C": lambda t: t.startswith("flor") or t.startswith("cat") or t.startswith("cml"),
    "Su": lambda t: t.startswith("sul"),
    "T": lambda t: t.startswith("tet"),
    "Gen": lambda t: t.startswith("aac(3)") or t.startswith("ant(2'')"),
    "Cot": lambda t: t.startswith("dfr"),
}
for k in L6:
    s["g_" + k] = s["det"].map(lambda L, k=k: co(L, GENE[k]))
s["g_Gen_rong"] = s["det"].map(lambda L: co(L, lambda t: t.startswith("aac(3)") or t.startswith("ant(2'')") or t.startswith("aac(6')-iic")))

print()
print("theo lop: khang kieu hinh | co gene (cot determinant) | hut | thua || NARMS du doan khang | hut | thua")
for k in L6:
    p = s["p_" + k]; g = s["g_" + k]; q = s["q_" + k]
    print(f"  {k}: {int(p.sum())} | {int(g.sum())} | {int((p & ~g).sum())} | {int((~p & g).sum())} || {int(q.sum())} | {int((p & ~q).sum())} | {int((~p & q).sum())}")

def tap(lops, nguon="g", gen_rong=False):
    m = np.zeros(len(s), dtype=int)
    for k in lops:
        col = "g_Gen_rong" if (k == "Gen" and gen_rong and nguon == "g") else nguon + "_" + k
        m += (s["p_" + k] & ~s[col]).to_numpy().astype(int)
    return m

s["n18"] = tap(L4); s["n20"] = tap(L6); s["n19"] = tap(L6, gen_rong=True); s["n21n"] = tap(L6, nguon="q")
g1 = pd.read_csv(OUT + "/verify_ah_C5_rederive_1_genomes.csv", dtype=str, keep_default_na=False)
setA = set(g1.loc[g1["trong_A"] == "True", "Specimen ID"])
S = {
    "S20 (6 lop, cot determinant)": set(s.loc[s["n20"] > 0, "Specimen ID"]),
    "S19 (6 lop, Gen tinh ca aac(6')-IIc)": set(s.loc[s["n19"] > 0, "Specimen ID"]),
    "S21n (6 lop, theo du doan cua NARMS)": set(s.loc[s["n21n"] > 0, "Specimen ID"]),
    "S18 (4 lop, cot determinant)": set(s.loc[s["n18"] > 0, "Specimen ID"]),
    "A21 (co o bo sot theo luat sua, 7 thuoc)": setA,
}
S["S17 (giu 34 o khong gene = A21 giao S18)"] = S["A21 (co o bo sot theo luat sua, 7 thuoc)"] & S["S18 (4 lop, cot determinant)"]

set20 = S["S20 (6 lop, cot determinant)"]
G = s[s["Specimen ID"].isin(set20)].copy()
G["lop_hut"] = G.apply(lambda r: " ".join([k for k in L6 if r["p_" + k] and not r["g_" + k]]), axis=1)
print()
print("=== S20: bo gen co it nhat mot lop khang (6 lop) ma cot determinant cua NARMS khong giai thich ===")
print(G.sort_values("Specimen ID")[["Specimen ID", "nam", "Region Name", "Resistance Pattern", "lop_hut", "Resistance Determinants"]].to_string())
print("so bo gen:", len(G), "| phan bo so lop hut:", G["n20"].value_counts().sort_index().to_dict())
print("theo nam:", G["nam"].value_counts().sort_index().to_dict(), "| cu:", int(G["cu"].sum()), "tren", len(G))
print("cot determinant trong:", int((G["det"].map(len) == 0).sum()), "tren", len(G))
print("theo vung:", G["Region Name"].value_counts().to_dict())

print()
print("=== so sanh cac dinh nghia ===")
for ten, st in S.items():
    sub = s[s["Specimen ID"].isin(st)]
    print(f"{ten}: {len(sub)} bo gen, cu {int(sub['cu'].sum())}, theo nam {sub['nam'].value_counts().sort_index().to_dict()}")
    if ten != "S20 (6 lop, cot determinant)":
        print("     chi S20:", sorted(set20 - st), "| chi tap nay:", sorted(st - set20))

# ---------------------------------------------------------------- 2. p theo tung khung
def binom_ge(x, n, p):
    return float(sum(math.comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(x, n + 1)))
def hyper_pmf(k, n, Kk, Nn):
    if k < 0 or k > Kk or n - k < 0 or n - k > Nn - Kk:
        return 0.0
    return math.comb(Kk, k) * math.comb(Nn - Kk, n - k) / math.comb(Nn, n)
def hyper_ge(x, n, Kk, Nn):
    return float(sum(hyper_pmf(k, n, Kk, Nn) for k in range(x, n + 1)))
def binom_2s(x, n, p):
    pm = [math.comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(n + 1)]
    return float(sum(v for v in pm if v <= pm[x] * (1 + 1e-9)))
def hyper_2s(x, n, Kk, Nn):
    pm = [hyper_pmf(k, n, Kk, Nn) for k in range(n + 1)]
    return float(sum(v for v in pm if v <= pm[x] * (1 + 1e-9)))

s["R7"] = (s[[d + " Concl" for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]]] == "R").any(axis=1)
s["R4"] = s[["p_" + k for k in L4]].any(axis=1)
s["R6"] = s[["p_" + k for k in L6]].any(axis=1)
s["Rbk"] = s["kh"].map(len) > 0
KHUNG = [("ca cohort", None), ("khang >=1 trong 7 thuoc chinh (Concl)", "R7"), ("khang >=1 trong 4 lop (pattern)", "R4"),
         ("khang >=1 trong 6 lop (pattern)", "R6"), ("Resistance Pattern khac rong", "Rbk")]
rows = []
print()
print("=== p theo tung khung tham chieu ===")
for ten, st in S.items():
    sub = s[s["Specimen ID"].isin(st)]
    x = int(sub["cu"].sum()); n = len(sub)
    print(f"--- {ten}: {x}/{n}")
    for kten, col in KHUNG:
        ref = s if col is None else s[s[col]]
        if not st <= set(ref["Specimen ID"]):
            print(f"   [{kten}] bo qua: tap khong nam tron trong khung")
            continue
        Kk = int(ref["cu"].sum()); Nn = len(ref); p0 = Kk / Nn
        r = dict(tap=ten, khung=kten, x=x, n=n, K_cu=Kk, N=Nn, muc_nen=round(p0, 4),
                 nhi_thuc_1p=binom_ge(x, n, p0), nhi_thuc_2p=binom_2s(x, n, p0),
                 sieu_boi_1p=hyper_ge(x, n, Kk, Nn), sieu_boi_2p=hyper_2s(x, n, Kk, Nn))
        rows.append(r)
        print(f"   [{kten}] nen {Kk}/{Nn} = {p0:.4f} | nhi thuc 1 phia {r['nhi_thuc_1p']:.3e}, 2 phia {r['nhi_thuc_2p']:.3e}"
              f" | sieu boi (= Fisher) 1 phia {r['sieu_boi_1p']:.3e}, 2 phia {r['sieu_boi_2p']:.3e}")

# scipy de doi chieu cong thuc tu viet, tap S20
x20 = int(G["cu"].sum()); n20 = len(G)
print()
print(f"doi chieu scipy tren S20 ({x20}/{n20}): binomtest 1 phia {stats.binomtest(x20, n20, K / N, alternative='greater').pvalue:.4e}"
      f" | 2 phia {stats.binomtest(x20, n20, K / N).pvalue:.4e} | hypergeom.sf {stats.hypergeom.sf(x20 - 1, N, K, n20):.4e}")
R = s[s["R7"]]; Kr = int(R["cu"].sum()); Nr = len(R)
a = x20; b = n20 - x20; c = Kr - a; d = (Nr - Kr) - b
print(f"Fisher 2x2 trong {Nr} bo gen khang 7 thuoc: [[{a},{b}],[{c},{d}]] 1 phia {stats.fisher_exact([[a, b], [c, d]], alternative='greater')[1]:.4e}"
      f" | 2 phia {stats.fisher_exact([[a, b], [c, d]])[1]:.4e}")
a2 = x20; b2 = n20 - x20; c2 = K - a2; d2 = (N - K) - b2
print(f"Fisher 2x2 ca cohort: [[{a2},{b2}],[{c2},{d2}]] 1 phia {stats.fisher_exact([[a2, b2], [c2, d2]], alternative='greater')[1]:.4e}"
      f" | 2 phia {stats.fisher_exact([[a2, b2], [c2, d2]])[1]:.4e}")

# ---------------------------------------------------------------- 3. mo phong de kiem cong thuc
rng = np.random.default_rng(20261208)
M = 80_000_000
dem = 0
for _ in range(16):
    dem += int((rng.hypergeometric(K, N - K, n20, size=M // 16) >= x20).sum())
print()
print(f"mo phong rut {n20} bo gen khong hoan lai tu ca cohort, {M:,} lan: {dem} lan >= {x20} -> p = {dem / M:.3e}")
demb = 0
for _ in range(16):
    demb += int((rng.binomial(n20, K / N, size=M // 16) >= x20).sum())
print(f"mo phong nhi thuc n = {n20}, p = {K / N:.4f}, {M:,} lan: {demb} lan >= {x20} -> p = {demb / M:.3e}")
dem2 = int((rng.hypergeometric(Kr, Nr - Kr, n20, size=20_000_000) >= x20).sum())
print(f"mo phong rut {n20} tu {Nr} bo gen khang (cu {Kr}), 20,000,000 lan: {dem2} lan -> p = {dem2 / 20_000_000:.3e}")

# ---------------------------------------------------------------- 4. theo nam
print()
print("=== theo nam: S20 va S17 tren bo gen khang 7 thuoc va tren ca cohort ===")
set17 = S["S17 (giu 34 o khong gene = A21 giao S18)"]
t = pd.DataFrame({"n": s.groupby("nam").size(), "khang7": s.groupby("nam")["R7"].sum(),
                  "S20": s.assign(h=s["Specimen ID"].isin(set20)).groupby("nam")["h"].sum(),
                  "S17": s.assign(h=s["Specimen ID"].isin(set17)).groupby("nam")["h"].sum()})
t["ti_le_khang"] = (t["khang7"] / t["n"]).round(4)
t["S20_tren_khang"] = (t["S20"] / t["khang7"]).round(4)
t["S20_tren_n"] = (t["S20"] / t["n"]).round(4)
print(t.to_string())
print("ti le khang: cu", f"{Kr}/{K} = {Kr / K:.4f}", "| moi", f"{Nr - Kr}/{N - K} = {(Nr - Kr) / (N - K):.4f}")
print(f"ti le bo gen S20 tren bo gen khang: cu {x20}/{Kr} = {x20 / Kr:.4f} | moi {n20 - x20}/{Nr - Kr} = {(n20 - x20) / (Nr - Kr):.4f}")
print(f"ti le bo gen S20 tren ca cohort: cu {x20}/{K} = {x20 / K:.4f} | moi {n20 - x20}/{N - K} = {(n20 - x20) / (N - K):.4f}")

pd.DataFrame(rows).to_csv(OUT + "/verify_ah_C5_rederive_2_pvalues.csv", index=False, encoding="utf-8")
G.sort_values("Specimen ID")[["Specimen ID", "WGS ID", "NCBI Accession Number", "Data Year", "nam", "cu", "Region Name",
                              "Resistance Pattern", "Predictive Resistance Pattern", "Resistance Determinants", "lop_hut"]].assign(
    co_o_bo_sot_luat_sua=lambda z: z["Specimen ID"].isin(setA),
    trong_S17=lambda z: z["Specimen ID"].isin(set17)).to_csv(OUT + "/verify_ah_C5_rederive_2_20_genomes.csv", index=False, encoding="utf-8")
m = s[["Specimen ID", "nam", "cu", "Region Name", "R7", "R6"]].copy()
for ten, st in S.items():
    m[ten.split(" ")[0]] = s["Specimen ID"].isin(st).to_numpy()
m.to_csv(OUT + "/verify_ah_C5_rederive_2_membership.csv", index=False, encoding="utf-8")
print()
print("da luu verify_ah_C5_rederive_2_pvalues.csv, verify_ah_C5_rederive_2_20_genomes.csv, verify_ah_C5_rederive_2_membership.csv")
