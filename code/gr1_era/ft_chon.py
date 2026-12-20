"""Dem thu ba muoi chin: chon bang bo gen cho dot FT (dong cua nhom Z ngoai do bang k-mer nhiem sac the tren toan bo gen), va dung mau k-mer.

  /c/Python313/python.exe -P code/gr1_era/ft_chon.py > results/dong_20261227/ft_chon_console.txt

- Moi serovar co bo gen Z (trong allele, co thuoc chinh mang nhan khang): moi bo gen Z, toi da 40 bo gen Q (khang co gene, luat goi dung) va toi
  da 40 bo gen P (nhay, trong allele), boc ngau nhien hat 2026. Q, P, Z dinh nghia y nhu dot FN.
- Mau k-mer: 200.000 k-mer chinh tac 31 boc ngau nhien (hat 2026) tu nhiem sac the LT2 (NC_003197.2, khong lay pSLT), de do dong ma khong dinh plasmid.
Khong tai bo gen nao o day, khong tinh khoang cach nao.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/dong_20261227"
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\tham_chieu")
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import doc_tho_kmer as D  # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
keys = [str(k) for k in Ye.index]
thuoc = [d for d in K.PRIMARY if d in Ye.columns]
coR = pd.Series(False, index=keys); coNhan = pd.Series(False, index=keys); Q = pd.Series(False, index=keys)
for d in thuoc:
    y = Ye[d].dropna(); lu = K.rule_pred(Xe.loc[y.index], cat_noi, d)
    kk = [str(k) for k in y.index]; yv = y.to_numpy() > 0
    coNhan.loc[kk] = True; coR.loc[[k for k, a in zip(kk, yv) if a]] = True
    Q.loc[[k for k, a, b in zip(kk, yv, lu) if a and b]] = True
trong = pd.Series([ALS.get(k, "") == "" for k in keys], index=keys)
Z = trong & coR; P = trong & coNhan & ~coR
sv = pd.Series([SV.get(k, "") for k in keys], index=keys)
rng = np.random.default_rng(2026)
rows = []
for s in sorted(sv[Z].unique()):
    z = [k for k in keys if Z[k] and sv[k] == s]
    q = [k for k in keys if Q[k] and sv[k] == s]; p = [k for k in keys if P[k] and sv[k] == s]
    qc = sorted(rng.choice(q, size=min(40, len(q)), replace=False)) if q else []
    pc = sorted(rng.choice(p, size=min(40, len(p)), replace=False)) if p else []
    rows += [dict(bo_gen=k, serovar=s, nhom="Z") for k in z] + [dict(bo_gen=k, serovar=s, nhom="Q") for k in qc] + [dict(bo_gen=k, serovar=s, nhom="P") for k in pc]
    print(f"{s}: Z {len(z)}, Q {len(qc)} (tren {len(q)}), P {len(pc)} (tren {len(p)})")
T = pd.DataFrame(rows)
T.to_csv(OUT / "bang_ft.csv", index=False)
print("tong bo gen:", len(T))
seq = "".join(l.strip() for l in (TM / "LT2.fa").read_text(encoding="ascii").split(">NC_003277.2")[0].splitlines()[1:])
code = D.MA[np.frombuffer(seq.upper().encode(), dtype=np.uint8)]
bad = np.flatnonzero(code == 255); edges = np.concatenate([[-1], bad, [len(code)]]); kms = []
for a, b in zip(edges[:-1], edges[1:]):
    seg = code[a + 1:b]
    if len(seg) >= D.K:
        kms.append(D._kmer_chinh_tac(seg[None, :])[0])
km = np.unique(np.concatenate(kms))
mau = np.sort(np.random.default_rng(2026).choice(km, size=200_000, replace=False))
np.save(OUT / "mau_kmer_lt2_nst.npy", mau)
print("nhiem sac the LT2:", len(seq), "base |", len(km), "k-mer chinh tac khac nhau | mau", len(mau))
