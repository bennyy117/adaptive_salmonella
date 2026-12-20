"""Mo hinh nhieu do cho khang dinh C3: neu hai sinh doi cung MIC that va chi khac nhau do nhieu do, ti le cap lech nhan
cach nhau tu hai lan nhan doi tro len la bao nhieu. So voi ti le quan sat.

  /c/Python313/python.exe code/gr1_era/mo_hinh_nhieu.py > results/ban_thao_q1/mo_hinh_nhieu_console.txt

Day la mot phep tinh mo hinh, KHONG phai mot du doan chot truoc. Gia dinh, ghi ro:
- moi lan do = MIC that cong nhieu, nhieu lech mot lan nhan doi xuong voi xac suat p, len voi xac suat p, khong lech voi
  xac suat 1 - 2p (dung dang "trong vong mot bac" ma cac nghien cuu do lap lai dung); thu p tu 0,025 toi 0,15.
- hai sinh doi co cung MIC that m, lay deu tren moi vi tri m sao cho cap co the lech nhan quanh vach.
- cap lech nhan khi hai lan do nam hai ben vach.
Khoang cach tinh bang so lan nhan doi (hieu log co so 2), khong phai vi tri tren luoi, vi nhieu tac dong tren thang pha loang that.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}; _re = re.compile(r"=.*$")


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


print("=" * 30, "phan bo khoang cach (lan nhan doi) cua cap lech nhan trong du lieu")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
nhom = {}
for k in Xi.index:
    nhom.setdefault(ALS.get(str(k), ""), []).append(k)
rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); mic = s[f"{d}_mic"]; cl = s[f"{d}_c"]
    h_nhan, h_tg = {}, {}
    for al, ks in nhom.items():
        ks2 = [k for k in ks if not np.isnan(mic.get(k, np.nan)) and cl.get(k) in ("S", "I", "R")]
        for i in range(len(ks2)):
            for j in range(i + 1, len(ks2)):
                a, b = ks2[i], ks2[j]
                if cl[a] == cl[b]:
                    continue
                dd = abs(np.log2(float(mic[a])) - np.log2(float(mic[b])))
                if "I" in (cl[a], cl[b]):
                    h_tg[dd] = h_tg.get(dd, 0) + 1
                elif a in y.index and b in y.index:
                    h_nhan[dd] = h_nhan.get(dd, 0) + 1
    n1 = sum(h_nhan.values()); n2 = sum(h_tg.values())
    rows.append(dict(thuoc=d, cap_lech_co_nhan=n1,
                     ti_le_tu_2_lan=sum(v for k, v in h_nhan.items() if k >= 2) / max(n1, 1),
                     cap_lech_co_trung_gian=n2,
                     ti_le_tu_2_lan_tg=sum(v for k, v in h_tg.items() if k >= 2) / max(n2, 1) if n2 else np.nan))
T = pd.DataFrame(rows)
print(T.round(4).to_string(index=False))
N = int(T.cap_lech_co_nhan.sum())
gop = float((T.ti_le_tu_2_lan * T.cap_lech_co_nhan).sum() / N)
print(f"\ngop: {N} cap lech nhan co nhan, ti le cach nhau tu 2 lan nhan doi tro len: {gop:.4f}")

print("=" * 30, "mo hinh nhieu +-1 lan nhan doi")
# vach R tai bac 0 (MIC >= vach la khang); MIC that m chay tu -3 toi +3 bac quanh vach; hai lan do doc lap
for p in (0.025, 0.05, 0.10, 0.15):
    pr = {-1: p, 0: 1 - 2 * p, 1: p}
    lech = xa = 0.0
    for m in range(-3, 4):
        for e1, p1 in pr.items():
            for e2, p2 in pr.items():
                a, b = m + e1, m + e2
                if (a >= 0) != (b >= 0):
                    lech += p1 * p2
                    if abs(a - b) >= 2:
                        xa += p1 * p2
    print(f"  p = {p:.3f}: trong cac cap lech nhan do nhieu, ti le cach nhau tu 2 lan nhan doi = {xa/lech:.4f}")
print(f"\nquan sat: {gop:.4f}. Nhieu do +-1 lan nhan doi, ke ca o muc p = 0,15 (chi 70 phan tram do lap lai dung bac),")
print("chi tao ra mot phan nho cap lech cach nhau tu hai lan nhan doi.")
