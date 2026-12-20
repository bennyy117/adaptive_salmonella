"""Kiem toan doc lap, ho claim cat_jo, phan 5: do nhay cua C6 va nguon goc nhan CIP.

  /c/Python313/python.exe code/gr1_audit/audit_cat_jo_5.py > results/gr1_audit_20261208/cat_jo_5_console.txt

Can chay audit_cat_jo_2.py truoc (doc cat_jo_c6_cells.csv).
(5) '84 phan tram' khi bo tung o / tung thuoc / tung serovar; (6) nhan kieu hinh CIP so voi MIC do duoc, theo
tung chung (biosample); (7) MIC CIP cua nen bi chan trai, nen 'trung vi 0,0075' va 'tang 16 lan' la do chia doi.
"""
import sys
import numpy as np
import pandas as pd

import audit_cat_jo_lib as L

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)

C = pd.read_csv(L.OUT / "cat_jo_c6_cells.csv")
dg = (C.ap_LR_nhom - C.ap_goc_nn).to_numpy()
dl = (C.ap_LR_nhom - C.ap_lo_nn).to_numpy()
print("(5) C6: do nhay cua '84 phan tram' khi bo tung o / tung thuoc / tung serovar")
print(f"tat ca 41 o: {dg.mean():+.4f} -> {dl.mean():+.4f} | mat {1 - dl.mean() / dg.mean():.1%}")
res = []
for i in range(len(C)):
    m = np.ones(len(C), bool)
    m[i] = False
    res.append((float(1 - dl[m].mean() / dg[m].mean()), C.thuoc[i], C.serovar[i], float(dg[m].mean()), float(dl[m].mean())))
res.sort()
print("bo mot o: phan mat di nho nhat", [(round(r[0], 3), r[1], r[2], round(r[3], 4), round(r[4], 4)) for r in res[:2]],
      "| lon nhat", [(round(r[0], 3), r[1], r[2]) for r in res[-2:]])
for d in sorted(C.thuoc.unique()):
    m = (C.thuoc != d).to_numpy()
    lo = L.boot_mean(dl[m], n=20000, seed=1)
    print(f"  bo thuoc {d}: LR tru goc {dg[m].mean():+.4f} | LR tru sua {dl[m].mean():+.4f} [{lo[1]:+.4f}; {lo[2]:+.4f}] | mat {1 - dl[m].mean() / dg[m].mean():.1%}")
for s in sorted(C.serovar.unique()):
    m = (C.serovar != s).to_numpy()
    lo = L.boot_mean(dl[m], n=20000, seed=1)
    print(f"  bo serovar {s}: LR tru goc {dg[m].mean():+.4f} | LR tru sua {dl[m].mean():+.4f} [{lo[1]:+.4f}; {lo[2]:+.4f}] | mat {1 - dl[m].mean() / dg[m].mean():.1%}")
only = (C.thuoc.isin(["GEN", "AXO"])).to_numpy()
print(f"chi 11 o GEN va AXO (noi danh muc doi): LR tru goc {dg[only].mean():+.4f} | LR tru sua {dl[only].mean():+.4f} | 30 o con lai: {dg[~only].mean():+.4f} | {dl[~only].mean():+.4f}")
print("so o ma luat sua LOSO khac luat goc:", int(((C.ap_lo_nn - C.ap_goc_nn).abs() > 1e-12).sum()), "tren", len(C))

# ----------------------------------------------------------------------------- (6)
print("\n(6) Nhan kieu hinh CIP so voi MIC CIP do duoc, gop theo chung (biosample)")
E = L.Ext()
calls = pd.read_csv(L.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
bs = calls[calls.cohort == "external"].set_index("key").loc[E.keys].biosample_acc
raw = pd.read_csv(L.ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
rc = raw[(raw.antibiotic == "ciprofloxacin") & (raw.evidence == "Laboratory Method")].copy()
rc["mic"] = pd.to_numeric(rc.measurement_value, errors="coerce")
rcm = rc[(rc.measurement_unit == "mg/L") & rc.mic.notna()].copy()
rcm["sign"] = rcm.measurement_sign.fillna("=")


def cls(m, s):
    lo = m * 2 if s == ">" else (0.0 if s in ("<", "<=") else m)
    hi = np.inf if s in (">", ">=") else (m / 2 if s == "<" else m)
    return "R" if lo >= 1 else ("S" if hi <= 0.06 else ("I" if (lo > 0.06 and hi < 1) else "?"))


rcm["cls"] = [cls(m, s) for m, s in zip(rcm.mic, rcm.sign)]
per = rcm.groupby("genome_id").cls.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
permic = rcm.groupby("genome_id").mic.median()
y = E.Y["CIP"]
gy = E.carries("gyrA")
oth = np.zeros(len(E.XA), bool)
for g in L.ORIG["CIP"]:
    if g != "gyrA" and g in E.fidx:
        oth |= E.carries(g)
solo = pd.Series(gy & ~oth, index=E.keys)
df = pd.DataFrame({"bs": bs, "y": y, "cls": per.reindex(E.keys), "mic": permic.reindex(E.keys), "solo": solo, "sero": E.sero})
g = df.groupby("bs").agg(y=("y", "max"), cls=("cls", lambda x: x.dropna().iloc[0] if x.notna().any() else np.nan),
                         mic=("mic", "max"), solo=("solo", "max"), sero=("sero", "first"))
gs = g[g.solo]
print(f"so chung: {len(g)} | gyrA mot minh: {int(g.solo.sum())} | co nhan kieu hinh CIP: {int(gs.y.notna().sum())} | co MIC: {int(gs.cls.notna().sum())}"
      f" | co ca hai: {int((gs.y.notna() & gs.cls.notna()).sum())}")
print(pd.crosstab(gs.y.fillna(-1).map({-1: "khong nhan", 0.0: "nhan = nhay", 1.0: "nhan = khang"}), gs.cls.fillna("khong MIC")).to_string())
bb = gs[gs.y.notna() & gs.cls.notna()]
print("gyrA mot minh co ca nhan lan MIC: MIC =", bb.mic.value_counts().sort_index().to_dict())
ga = g[g.y.notna() & g.cls.notna()]
print("toan cohort, chung co ca nhan kieu hinh CIP va MIC CIP:", len(ga))
print(pd.crosstab(ga.y, ga.cls).to_string())
xi = rc[rc.genome_id.isin(set(E.keys))]
print("toan cohort CIP, ban ghi lab theo kieu hinh ghi san:", xi.resistant_phenotype.fillna("(trong)").value_counts().to_dict())
k_solo = set(E.keys[solo.to_numpy()])
x = rc[rc.genome_id.isin(k_solo) & rc.resistant_phenotype.notna()]
print("gyrA mot minh: phuong phap x kieu hinh ghi san:", x.groupby([x.laboratory_typing_method.fillna("(trong)"), x.resistant_phenotype]).size().to_dict())

# ----------------------------------------------------------------------------- (7)
print("\n(7) MIC CIP cua nen va cua gyrA mot minh (dau + gia tri), ban ghi lab")
bg = set(E.keys[~gy & ~oth])
for name, ks in (("nen", bg), ("gyrA mot minh", k_solo)):
    xx = rcm[rcm.genome_id.isin(ks)]
    print(f"  {name}: {len(xx)} ban ghi | {(xx.sign + xx.mic.astype(str)).value_counts().to_dict()}")
xx = rcm[rcm.genome_id.isin(bg)]
cens = xx.sign.isin(["<", "<="]).mean()
print(f"  ti le ban ghi nen bi chan trai (<=): {cens:.1%} -> trung vi that cua nen la '<= 0,015', khong phai 0,0075;"
      f" ti so voi trung vi 0,125 cua gyrA mot minh la 'tu 8 lan tro len', con so 16 lan la do quy uoc chia doi gia tri bi chan")

# ----------------------------------------------------------------------------- (8)
print("\n(8) Diem bat dong: chay lai phep soat voi danh muc SUA lam goc, co sinh them co nao khong")
ALL = np.ones(len(E.XA), bool)
a8 = E.scan(ALL, L.REV)
sai8, thieu8 = E.flags(a8)
print("   liet sai:", [(r.ho, r.thuoc, int(r.n_don), int(r.R_don)) for _, r in a8[sai8].iterrows()],
      "| thieu:", [(r.ho, r.thuoc, int(r.n_don), int(r.R_don)) for _, r in a8[thieu8].iterrows()])
print(a8[(a8.thuoc == "GEN") & a8.ho.isin(["aac", "ant", "aph", "aadA"])][["ho", "liet", "n_don", "R_don", "p_don", "p_nen"]].round(4).to_string(index=False))

# ----------------------------------------------------------------------------- (9)
AL9 = {k: L.parse_alleles(calls[calls.cohort == "external"].set_index("key").AMR_genotypes.get(k)) for k in E.keys}


def amg9(t):
    tl = t.lower()
    return tl.startswith(("aac", "aph", "ant", "aada")) or tl in ("stra", "strb")


y9 = E.Y["GEN"]
ex9 = [k for k in E.keys if {t for t in AL9[k] if amg9(t)} == {"aph(3'')-Ib", "aph(6)-Id"} and not np.isnan(y9[k])]
print(f"\n(9) C5 theo chung: {len(ex9)} ma bo gen 'dung strA + strB' co nhan GEN = {bs.loc[ex9].nunique()} biosample khac nhau | khang {int(sum(y9[k] == 1 for k in ex9))}")
