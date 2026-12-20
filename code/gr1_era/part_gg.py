"""Dem thu bon muoi sau: cham GG0 toi GG3 theo PREREGISTRATION_GG.md.

  /c/Python313/python.exe -P code/gr1_era/part_gg.py > results/quet_csdl_20270103/part_gg_console.txt
"""
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/quet_csdl_20270103"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230); pd.set_option("display.max_colwidth", 40)


def chuan(x):
    x = "" if pd.isna(x) else str(x).strip().lower()
    if not x or x in ("missing", "not collected", "not applicable", "na", "n/a", "unknown", "-"):
        return ""
    if "iiia" in x or "arizonae" in x or "18:z4,z23" in x:
        return "IIIa"
    if "typhimurium" in x or re.search(r"4,\s*\[?5\]?,?\s*12:i", x) or "4,12:i" in x:
        return "Typhimurium"
    for w in ("salmonella", "enterica", "subsp.", "serovar", "ser."):
        x = x.replace(w, " ")
    return " ".join(x.split())


M = pd.read_csv(OUT / "gg_bvbrc_meta.csv", dtype=str)
M["luot"] = M.sra_accession.fillna("").str.extract(r"([SED]RR\d+)")[0]
M["tien_to"] = M.luot.str[:3]; M["so"] = pd.to_numeric(M.luot.str[3:], errors="coerce")
M["sv"] = M.serovar.map(chuan)
# SUA LOI (khai trong SUMMARY): BV-BRC ghi ST cua khoang 6.300 ban ghi o dang so tran ("414"), khong co tien to "MLST..."; ban dau bieu thuc
# chinh quy doi dau cham nen bo sot chung. Nay lay phan sau dau cham cuoi cung, hoac ca chuoi neu khong co dau cham.
M["st"] = M.mlst.fillna("").map(lambda m: m.rsplit(".", 1)[-1].strip() if m.rsplit(".", 1)[-1].strip().isdigit() else None)
E = M[M.luot.notna() & (M.sv != "") & M.st.notna()].drop_duplicates("luot").sort_values(["tien_to", "so"]).reset_index(drop=True)
print(f"ban ghi AMR Panel: {len(M)} | co SRA: {int(M.luot.notna().sum())} | co serovar: {int((M.sv != '').sum())} | co ST: {int(M.st.notna().sum())} | danh gia duoc: {len(E)}")
by = {}
for t, v in zip(E.st, E.sv):
    by.setdefault(t, Counter())[v] += 1
ss = []
for t, v in zip(E.st, E.sv):
    c = by[t].copy(); c[v] -= 1; n = sum(c.values())
    if n >= 5:
        top, k = c.most_common(1)[0]
        ss.append(top if k / n >= 0.8 else None)
    else:
        ss.append(None)
E["ss"] = ss
E["trai"] = E.ss.notna() & (E.ss != E.sv)
BO = {f"SRR{i}" for i in range(3664702, 3664715)}
E["bo"] = E.luot.isin(BO)
pg = int(E.ss.notna().sum()); tr = int(E.trai.sum())
print(f"phan giai duoc: {pg} | trai MLST: {tr} = {tr / max(pg, 1):.4f} | trong bo da biet: {int((E.trai & E.bo).sum())} / {int(E.bo.sum())} ban ghi cua bo co mat")
du = pg >= 5000
kq = {}
kq["GG1"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if 0.005 <= tr / pg <= 0.03 else "TRUOT")
lien = np.zeros(len(E), dtype=bool)   # i noi voi i+1
for i in range(len(E) - 1):
    lien[i] = E.tien_to.iloc[i] == E.tien_to.iloc[i + 1] and (E.so.iloc[i + 1] - E.so.iloc[i]) <= 5
lk = np.zeros(len(E), dtype=bool)
for i in range(len(E) - 1):
    t = E.ss.iloc[i]
    lk[i] = lien[i] and t is not None and pd.notna(t) and t == E.sv.iloc[i + 1] and t != E.sv.iloc[i]
chuoi = []; i = 0
while i < len(E) - 1:
    if lk[i]:
        j = i
        while j < len(E) - 1 and lk[j]:
            j += 1
        chuoi.append((i, j)); i = j
    else:
        i += 1
dai = [(E.luot.iloc[a], E.luot.iloc[b], b - a + 1, bool(E.bo.iloc[a:b + 1].any())) for a, b in chuoi if b - a + 1 >= 3]
print("chuoi chat tu ba ban ghi:", dai)
ib = [i for i in range(len(E) - 1) if E.bo.iloc[i] and E.bo.iloc[i + 1]]
lk_bo = int(sum(lk[i] for i in ib))
print(f"GG0: lien ket cua bo da biet tim lai: {lk_bo} tren {len(ib)} cap lien nhau co mat")
kq["GG0"] = "KHONG PHAI PHEP THU" if not ib else ("DAT" if lk_bo >= 5 else "TRUOT")
moi = [d for d in dai if not d[3]]
kq["GG2"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if moi else "TRUOT")
# doan lien nhau
doan = np.zeros(len(E), dtype=int); d = 0
for i in range(1, len(E)):
    if not lien[i - 1]:
        d += 1
    doan[i] = d
SAU_CAP = {frozenset(p) for p in [("SRR3665015", "SRR3665020"), ("SRR3665216", "SRR3665218"), ("SRR3665272", "SRR3665273"), ("SRR3932886", "SRR3932889"),
                                  ("SRR3932887", "SRR3932888"), ("SRR3932945", "SRR3932946")]}
sv = E.sv.values; luot = E.luot.values; bo = E.bo.values


def cap(ss_):
    t_ = np.flatnonzero(np.array([bool(x) and x != y for x, y in zip(ss_, sv)]))
    out = []
    for a in range(len(t_)):
        i = t_[a]
        for b in range(a + 1, len(t_)):
            j = t_[b]
            if j - i > 5 or doan[j] != doan[i]:
                break
            if ss_[i] == sv[j] and ss_[j] == sv[i]:
                out.append((i, j))
    return out


ssv = np.array([x if (x is not None and pd.notna(x)) else "" for x in E.ss])
ob = [(i, j) for i, j in cap(ssv) if not (bo[i] and bo[j]) and frozenset((luot[i], luot[j])) not in SAU_CAP]
print(f"cap trao doi ngoai bo xoay va sau cap da biet: {len(ob)}")
for i, j in ob[:40]:
    print(f"  {luot[i]} ({E.genome_id.iloc[i]}, ghi {sv[i]}, ST {E.st.iloc[i]} -> {ssv[i]})  <->  {luot[j]} ({E.genome_id.iloc[j]}, ghi {sv[j]}, ST {E.st.iloc[j]} -> {ssv[j]}), cach {j - i}")
rng = np.random.default_rng(2026)
tidx = np.flatnonzero((ssv != "") & (ssv != sv))
dem = []
for _ in range(2000):
    s2 = ssv.copy(); s2[tidx] = rng.permutation(ssv[tidx])
    dem.append(len([(i, j) for i, j in cap(s2) if not (bo[i] and bo[j]) and frozenset((luot[i], luot[j])) not in SAU_CAP]))
dem = np.array(dem); p3 = float((dem >= len(ob)).mean())
print(f"GG3: hoan vi trung binh {dem.mean():.2f}, phan vi 99 {np.quantile(dem, 0.99):.0f}, p {p3:.4f}")
kq["GG3"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if p3 < 0.01 else "TRUOT")
print("\nTONG KET:", kq)
E.to_csv(OUT / "gg_ban_ghi.csv", index=False)
pd.Series(kq).to_csv(OUT / "gg_ket_qua.csv", header=["ket_qua"])
