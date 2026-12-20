"""Dot FN, HAU NGHIEM (viet sau khi thay pi bang 0): moi bo gen D dong gop the nao, va pi con bang 0 khong khi bo cac dong ma
ca Q lan P deu khong co bo gen nao (o do chi phep lam tron quyet dinh). Them: ti so chenh tho cua bao nham theo hoi cuu.

  /c/Python313/python.exe -P code/gr1_era/part_fn_hau_nghiem.py > results/gr1_era_20261223/part_fn_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261223"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import importlib.util  # noqa: E402
sys.argv = ["x"]
spec = importlib.util.spec_from_file_location("fm", ROOT / "code/gr1_era/part_fm_fn.py")
# chay lai phan nap va dinh nghia, khong chay phan in: doc tu bang da luu
T = pd.read_csv(OUT / "fm_bo_gen.csv", dtype={"bo_gen": str}).set_index("bo_gen")
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K      # noqa: E402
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
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
ST = dict(zip(meta.key, meta.mlst))
st = pd.Series([ST.get(k, np.nan) for k in keys], index=keys)
co_st = st.notna() & (st.astype(str).str.strip() != "")
sv = pd.Series([SV.get(k, "") for k in keys], index=keys)
L = (sv + "|" + st.astype(str)).where(co_st)
Dk = [k for k in keys if Z[k] and co_st[k]]; Qk = [k for k in keys if Q[k] and co_st[k]]; Pk = [k for k in keys if P[k] and co_st[k]]
allk = [k for k in keys if co_st[k]]
rows = []
for k in Dk:
    s = sv[k]; l = L[k]
    ins = [x for x in allk if sv[x] == s]
    f = L[ins].value_counts(normalize=True).get(l, 0.0)
    nq = sum(1 for x in Qk if sv[x] == s); np_ = sum(1 for x in Pk if sv[x] == s)
    cq = sum(1 for x in Qk if L[x] == l); cp = sum(1 for x in Pk if L[x] == l)
    q = (cq + f) / (nq + 1); p = (cp + f) / (np_ + 1)
    rows.append(dict(bo_gen=k, serovar=s, mlst=l.split("|")[1].replace("MLST.senterica_achtman_2.", "ST"), Q_trong_serovar=nq,
                     P_trong_serovar=np_, Q_cung_dong=cq, P_cung_dong=cp, ti_le_Q_dong=round(cq / nq, 3) if nq else np.nan,
                     ti_le_P_dong=round(cp / np_, 3) if np_ else np.nan, log_q_tren_p=round(float(np.log(q / p)), 3)))
R = pd.DataFrame(rows)
pd.set_option("display.width", 220)
print("dong gop cua tung bo gen D (ban trong serovar; log q tren p am la giong chung nhay):")
print(R.to_string(index=False))
R.to_csv(OUT / "fn_tung_bo_gen.csv", index=False)
GRID = np.round(np.arange(0, 1.0001, 0.01), 2)
co_dl = R[(R.Q_cung_dong + R.P_cung_dong) > 0]
print(f"\nbo gen D co dong xuat hien o Q hoac P: {len(co_dl)} tren {len(R)}")


def pi_tu(r):
    q = np.exp(r.log_q_tren_p.to_numpy()); p = np.ones(len(r))
    ll = [np.sum(np.log(g * q + (1 - g) * p)) for g in GRID]
    return float(GRID[int(np.argmax(ll))])


print(f"pi chi tren cac bo gen ay: {pi_tu(co_dl):.2f} | pi tren ca D: {pi_tu(R):.2f}")
print(f"so bo gen D co log q tren p duong (giong chung khang): {int((R.log_q_tren_p > 0).sum())}")
co = T[T.tre.notna()]
a = int((co.hoi_cuu & co.F).sum()); b = int((co.hoi_cuu & ~co.F).sum()); c = int((~co.hoi_cuu & co.F).sum()); d = int((~co.hoi_cuu & ~co.F).sum())
o, pv = fisher_exact([[a, b], [c, d]], alternative="greater")
print(f"\nbao nham, Fisher tho moi nam (hau nghiem, cung cach FM2): F o hoi cuu {a} tren {a + b}, o ngay {c} tren {c + d} | OR {o:.3f} | p mot phia {pv:.2e}")
bo = R[(R.bo_gen != "590.12643") & ((R.Q_cung_dong + R.P_cung_dong) > 0)]
print(f"\npi khi bo ca 590.12643 (luot doc khong phai Salmonella o dot FL) lan hai bo gen chi do lam tron quyet dinh: {pi_tu(bo):.2f} "
      f"tren {len(bo)} bo gen")
print("bo gen D thuoc dong phan biet duoc (ti le dong o Q va o P chenh nhau tu 0,1):",
      R[(R.ti_le_Q_dong - R.ti_le_P_dong).abs() >= 0.1][["bo_gen", "serovar", "mlst", "ti_le_Q_dong", "ti_le_P_dong"]].to_dict("records"))
# bao nham hoi cuu: bao nhieu bo gen co o bao nham AXO ma mang blaHERA
yA = Ye["AXO"].dropna(); luA = K.rule_pred(Xe.loc[yA.index], cat_noi, "AXO")
fa_axo = {str(k) for k, a, b in zip(yA.index, yA.to_numpy() > 0, luA) if (not a) and b}
her = {str(k) for k in Xe.index if "blaHERA" in Xe.columns and float(Xe.at[k, "blaHERA"]) > 0}
Fh = co[co.F & co.hoi_cuu]
n_her = sum(1 for k in Fh.index if k in fa_axo and k in her)
print(f"\nbo gen F hoi cuu: {len(Fh)} | trong do co o bao nham AXO va mang blaHERA: {n_her} | nam thu mau cua nhom ay: "
      f"{sorted(Fh.loc[[k for k in Fh.index if k in fa_axo and k in her]].nam_thu.astype(int).unique().tolist())}")
hc = co[co.hoi_cuu]
print(f"bo gen hoi cuu thu truoc 2015: {int((hc.nam_thu < 2015).sum())} tren {len(hc)} ({(hc.nam_thu < 2015).mean():.4f})")
