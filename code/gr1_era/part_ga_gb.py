"""Dem thu bon muoi hai: cham GA va GB theo PREREGISTRATION_GA_GB.md.

  /c/Python313/python.exe -P code/gr1_era/part_ga_gb.py > results/xoay_20261230/part_ga_gb_console.txt
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/xoay_20261230"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
BANG = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]


def chuan(s):
    s = "" if pd.isna(s) else str(s).strip()
    l = s.lower()
    if not l:
        return ""
    if "iiia" in l or "arizonae" in l:
        return "IIIa"
    if "typhimurium" in l or re.search(r"4,\s*\[?5\]?,?\s*12:i", l) or "4,12:i" in l:
        return "Typhimurium"
    for b in BANG:
        if b.lower() in l:
            return b
    return "khac:" + s[:25]


G = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str}).set_index("bo_gen")
X = pd.read_csv(ROOT / "results/lech_mot_20261229/fx_mlst.csv", dtype={"bo_gen": str, "st": str}).set_index("bo_gen")


def kieu(g, vai):
    if vai == "doi_chung":
        return G.at[g, "serovar"]
    st = str(X.at[g, "st"]) if g in X.index and str(X.at[g, "st"]) not in ("nan", "") else ""
    nk = int(G.at[g, "so_kmer"])
    if st in ("19", "34"):
        return "Typhimurium"
    if st == "869":
        return "IIIa"
    if st == "" and nk >= 185_000:
        return "Typhimurium"
    if nk < 100_000:
        return None
    return G.at[g, "da_so"]


A = pd.read_csv(OUT / "ga_lang_gieng.tsv", sep="\t", dtype=str)
A["sv"] = [chuan(a) if chuan(a) else chuan(b) for a, b in zip(A.serovar, A.serotype)]
A["so"] = pd.to_numeric(A.run_accession.str.extract(r"(\d+)$")[0], errors="coerce")
rows = []
for (g, vai), d in A.groupby(["bo_gen", "vai_tro"], sort=False):
    goc = d.luot_goc.iloc[0]
    me = d[d.run_accession == goc]
    if me.empty:
        rows.append(dict(bo_gen=g, vai_tro=vai, ly_do="luot goc khong co o ENA")); continue
    study = me.study_accession.iloc[0]
    s = d[d.study_accession == study].drop_duplicates("run_accession").sort_values("so").reset_index(drop=True)
    i = int(s.index[s.run_accession == goc][0])
    truoc = s.iloc[i - 1] if i > 0 else None
    sau = s.iloc[i + 1] if i + 1 < len(s) else None
    T = kieu(g, vai)
    lg = [x for x in (truoc, sau) if x is not None and x.sv != ""]
    cs = s.drop(index=i); cs = cs[cs.sv != ""]
    f = float((cs.sv == T).mean()) if len(cs) and T else np.nan
    if T is None or not lg:
        rows.append(dict(bo_gen=g, vai_tro=vai, T=T, study=study, ly_do="khong du dieu kien", sv_truoc=None if truoc is None else truoc.sv,
                         sv_sau=None if sau is None else sau.sv)); continue
    p = 1 - (1 - f) ** len(lg)
    rows.append(dict(bo_gen=g, vai_tro=vai, T=T, ghi=G.at[g, "serovar"], study=study, luot=goc, sv_truoc=None if truoc is None else truoc.sv,
                     sv_sau=None if sau is None else sau.sv, khop_truoc=bool(truoc is not None and truoc.sv == T), khop_sau=bool(sau is not None and sau.sv == T),
                     khop=any(x.sv == T for x in lg), f=round(f, 3), p=round(p, 4), n_cua_so=len(cs), ly_do=""))
R = pd.DataFrame(rows)
R.to_csv(OUT / "ga_ket_qua.csv", index=False)


def duoi_tren(ps, k):
    d = np.zeros(len(ps) + 1); d[0] = 1.0
    for p in ps:
        d[1:] = d[1:] * (1 - p) + d[:-1] * p; d[0] *= (1 - p)
    return float(d[k:].sum())


kq = {}
L = R[(R.vai_tro == "lech") & (R.ly_do == "")]
print("BAN GHI LECH (ngoai bo 13 luot):")
print(R[R.vai_tro == "lech"][["bo_gen", "ghi", "T", "study", "luot", "sv_truoc", "sv_sau", "khop", "f", "p", "n_cua_so", "ly_do"]].to_string(index=False))
n = len(L); k = int(L.khop.sum()); E = float(L.p.sum()); pt = duoi_tren(L.p.values, k) if n else np.nan
print(f"\nban ghi lech du dieu kien: {n} | khop lang gieng: {k} = {k / max(n, 1):.3f} | ky vong co hoi {E:.2f} | p mot phia {pt:.5f}")
kq["GA1"] = "KHONG PHAI PHEP THU" if n < 10 else ("DAT" if k / n >= 0.40 else "TRUOT")
kq["GA2"] = "KHONG PHAI PHEP THU" if n < 10 else ("DAT" if pt < 0.05 else "TRUOT")
print(f"  khop phia truoc {int(L.khop_truoc.sum())}, phia sau {int(L.khop_sau.sum())}")
r43 = R[R.bo_gen == "590.12643"]
if r43.empty or r43.ly_do.iloc[0] not in ("",):
    kq["GA3"] = "KHONG PHAI PHEP THU"
else:
    kq["GA3"] = "DAT" if bool(r43.khop.iloc[0]) else "TRUOT"
print(f"GA3: 590.12643 -> {r43[['T', 'sv_truoc', 'sv_sau', 'study', 'luot']].to_dict('records') if not r43.empty else None} -> {kq['GA3']}")
C = R[(R.vai_tro == "doi_chung") & (R.ly_do == "")]
nc = len(C); kc = int(C.khop.sum()); Ec = float(C.p.sum())
ti_c = kc / Ec if Ec else np.nan
kq["GA4"] = "KHONG PHAI PHEP THU" if nc < 50 else ("DAT" if 0.7 <= ti_c <= 1.3 else "TRUOT")
print(f"\nDOI CHUNG du dieu kien: {nc} | khop {kc} | ky vong {Ec:.2f} | ti so {ti_c:.2f} -> GA4 {kq['GA4']}")
print(f"ti so quan sat tren ky vong: ban ghi lech {k / E if E else np.nan:.2f}, doi chung {ti_c:.2f}")
print("doi chung khong du dieu kien:", R[(R.vai_tro == "doi_chung") & (R.ly_do != "")].ly_do.value_counts().to_dict())

# GB
print("\nGB: do khop LT2 trung binh cua doc")
kh = {}
for acc in ("SRR3664707", "SRR3664702", "SRR3664706", "SRR3664703"):
    f = OUT / "ket_qua_gb" / f"{acc}_hist.csv"
    if not f.exists():
        kh[acc] = None; print(f"  {acc}: chua co"); continue
    h = np.array([int(x) for x in f.read_text(encoding="utf-8").strip().split(",")])
    kh[acc] = float((np.arange(71) * h).sum() / (70 * h.sum()))
    print(f"  {acc}: {kh[acc]:.4f} (doc {int(h.sum())}, doc la duoi 7 tren 70: {h[:7].sum() / h.sum():.3f})")
a = [kh["SRR3664707"], kh["SRR3664702"]]; b = [kh["SRR3664706"], kh["SRR3664703"]]
kq["GB1"] = "KHONG PHAI PHEP THU" if None in a else ("DAT" if max(a) <= 0.35 else "TRUOT")
kq["GB2"] = "KHONG PHAI PHEP THU" if None in b else ("DAT" if min(b) >= 0.60 else "TRUOT")
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "ga_gb_ket_qua.csv", header=["ket_qua"])
