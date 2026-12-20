"""Dem thu bon muoi ba: cham GD1 toi GD5 theo PREREGISTRATION_GD.md (ca phan sua doi GD5).

  /c/Python313/python.exe -P code/gr1_era/part_gd.py > results/quet_du_an_20261231/part_gd_console.txt
"""
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/quet_du_an_20261231"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)


def chuan(a, b=None):
    for x in (a, b):
        x = "" if (x is None or pd.isna(x)) else str(x)
        l = x.lower().strip()
        if not l or l in ("missing", "not collected", "not applicable", "na", "n/a", "unknown"):
            continue
        if "iiia" in l or "arizonae" in l or "18:z4,z23" in l:
            return "IIIa"
        if "typhimurium" in l or re.search(r"4,\s*\[?5\]?,?\s*12:i", l) or "4,12:i" in l:
            return "Typhimurium"
        for w in ("salmonella", "enterica", "subsp.", "serovar", "ser."):
            l = l.replace(w, " ")
        l = " ".join(l.split())
        return l
    return ""


R = pd.read_csv(OUT / "gd_ena_prjna292661.tsv", sep="\t", dtype=str)
R["sv"] = [chuan(a, b) for a, b in zip(R.serovar, R.serotype)]
R["so"] = pd.to_numeric(R.run_accession.str.extract(r"(\d+)$")[0], errors="coerce")
R = R.sort_values("so").reset_index(drop=True)
B = pd.read_csv(OUT / "gd_bvbrc_theo_sra.csv", dtype=str)
B["st"] = B.mlst.fillna("").str.extract(r"\.(\d+)$")[0]
st = {}
for s_, t in zip(B.sra_accession, B.st):
    for r in re.split(r"[,; ]+", str(s_)):
        if r and pd.notna(t) and r not in st:
            st[r] = t
R["st"] = R.run_accession.map(st)
E = R[(R.sv != "") & R.st.notna()].copy()
print(f"luot chay ENA: {len(R)} | co serovar ghi: {int((R.sv != '').sum())} | co ST: {int(R.st.notna().sum())} | danh gia duoc: {len(E)}")
by = {}
for i_, (t, v) in enumerate(zip(E.st, E.sv)):
    by.setdefault(t, []).append(v)
stsv = []
for t, v in zip(E.st, E.sv):
    c = Counter(by[t]); c[v] -= 1
    n = sum(c.values())
    if n >= 5:
        top, k = c.most_common(1)[0]
        stsv.append(top if k / n >= 0.8 else None)
    else:
        stsv.append(None)
E["st_sv"] = stsv
R = R.merge(E[["run_accession", "st_sv"]], on="run_accession", how="left")
pg = R[R.st_sv.notna()]
R["trai"] = R.st_sv.notna() & (R.st_sv != R.sv)
BO = {f"SRR{i}" for i in range(3664702, 3664715)}
R["bo"] = R.run_accession.isin(BO)
kq = {}
n_pg = len(pg); n_tr = int(R.trai.sum())
print(f"phan giai duoc: {n_pg} | trai MLST: {n_tr} = {n_tr / max(n_pg, 1):.4f} | trong bo da biet: {int((R.trai & R.bo).sum())}")
du = n_pg >= 2000
kq["GD1"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if 0.005 <= n_tr / n_pg <= 0.03 else "TRUOT")

# GD2: cum ngoai bo da biet
pos = np.arange(len(R))
ev = R.st_sv.notna() & ~R.bo
tr = (R.trai & ~R.bo).values


def dem_cum(lab):
    idx = np.flatnonzero(lab)
    s = set(idx.tolist())
    return sum(1 for i in idx if any((j in s) for j in range(i - 2, i + 3) if j != i))


obs = dem_cum(tr)
rng = np.random.default_rng(2026)
evi = np.flatnonzero(ev.values); k = int(tr.sum())
perm = []
for _ in range(2000):
    lab = np.zeros(len(R), dtype=bool); lab[rng.choice(evi, k, replace=False)] = True
    perm.append(dem_cum(lab))
perm = np.array(perm); p2 = float((perm >= obs).mean())
kq["GD2"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if p2 < 0.01 else "TRUOT")
print(f"GD2: luot trai MLST ngoai bo: {k} | co luot trai khac trong vong hai vi tri: {obs} | hoan vi trung binh {perm.mean():.2f}, phan vi 99 {np.quantile(perm, 0.99):.0f} | p {p2:.4f}")


# GD3
def lg_va_p(i, T):
    sv = R.sv.values
    trc = next((sv[j] for j in range(i - 1, max(i - 13, -1), -1) if sv[j] != ""), None)
    sau = next((sv[j] for j in range(i + 1, min(i + 13, len(R))) if sv[j] != ""), None)
    lg = [x for x in (trc, sau) if x is not None]
    w = [sv[j] for j in range(max(0, i - 12), min(len(R), i + 13)) if j != i and sv[j] != ""]
    if not lg or not w:
        return None
    f = sum(1 for x in w if x == T) / len(w)
    return int(T in lg), 1 - (1 - f) ** len(lg)


def duoi(ps, kk):
    d = np.zeros(len(ps) + 1); d[0] = 1.0
    for p in ps:
        d[1:] = d[1:] * (1 - p) + d[:-1] * p; d[0] *= (1 - p)
    return float(d[kk:].sum())


m = [lg_va_p(i, R.st_sv.iloc[i]) for i in np.flatnonzero(tr)]
m = [x for x in m if x is not None]
km, Em = sum(x[0] for x in m), sum(x[1] for x in m); p3 = duoi([x[1] for x in m], km)
khop = np.flatnonzero((R.st_sv.notna() & ~R.trai & ~R.bo).values)
dc = rng.choice(khop, min(500, len(khop)), replace=False)
c = [lg_va_p(i, R.sv.iloc[i]) for i in dc]; c = [x for x in c if x is not None]
kc, Ec = sum(x[0] for x in c), sum(x[1] for x in c)
tm, tc = km / Em if Em else np.nan, kc / Ec if Ec else np.nan
kq["GD3"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if (p3 < 0.05 and tm >= 1.5 * tc) else "TRUOT")
print(f"GD3: trai MLST {len(m)} luot, khop lang gieng {km}, ky vong {Em:.2f}, ti so {tm:.2f}, p {p3:.4f} | doi chung {len(c)} luot, khop {kc}, ky vong {Ec:.2f}, ti so {tc:.2f}")


# GD4, GD5: chuoi chat
lien = np.zeros(len(R), dtype=bool)   # lien[i]: luot i -> i+1
for i in range(len(R) - 1):
    t = R.st_sv.iloc[i]
    if t is not None and pd.notna(t) and R.sv.iloc[i + 1] != "" and t == R.sv.iloc[i + 1] and t != R.sv.iloc[i]:
        lien[i] = True
chuoi = []
i = 0
while i < len(R) - 1:
    if lien[i]:
        j = i
        while j < len(R) - 1 and lien[j]:
            j += 1
        chuoi.append((i, j))   # luot i toi j (j - i lien ket, j - i + 1 luot)
        i = j
    else:
        i += 1
dai = [(R.run_accession.iloc[a], R.run_accession.iloc[b], b - a + 1, bool(R.bo.iloc[a:b + 1].any())) for a, b in chuoi if b - a + 1 >= 3]
print("chuoi chat tu ba luot tro len (dau, cuoi, so luot, cham bo da biet):", dai)
ngoai = [d for d in dai if not d[3]]
kq["GD4"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if ngoai else "TRUOT")
ib = [i for i in range(len(R) - 1) if R.run_accession.iloc[i] in BO and R.run_accession.iloc[i + 1] in BO]
cap = sum(1 for i in ib if pd.notna(R.st_sv.iloc[i]) and R.st_sv.iloc[i] == R.sv.iloc[i + 1])
trong = max([d[2] for d in dai if d[3]] + [0])
kq["GD5"] = "DAT" if (cap >= 9 and trong >= 5) else "TRUOT"
print(f"GD5: cap lien nhau trong bo: {len(ib)} | serovar cua ST luot truoc trung serovar ghi luot sau: {cap} | chuoi chat dai nhat cham bo: {trong}")
print(R[R.bo][["run_accession", "library_name", "sv", "st", "st_sv", "trai"]].to_string(index=False))
print("\nTONG KET:", kq)
R.to_csv(OUT / "gd_luot.csv", index=False)
pd.Series(kq).to_csv(OUT / "gd_ket_qua.csv", header=["ket_qua"])
