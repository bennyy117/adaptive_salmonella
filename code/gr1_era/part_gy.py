"""Dem thu sau muoi ba: cham GY1 toi GY4 theo PREREGISTRATION_GY.md.
Khoang tin cay bootstrap cho phan dong gop (population attributable fraction) cua ban ghi trai serovar.

  /c/Python313/python.exe -P code/gr1_era/part_gy.py > results/khoang_tin_20270121/part_gy_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/khoang_tin_20270121"
OUT.mkdir(parents=True, exist_ok=True)
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 240)
LAN = 20_000
P_VAL = [("quan the ngoai cohort, phan giai duoc (407/13.080)", 0.0311),
         ("ca co so du lieu, phan giai duoc (426/14.933)", 0.0285),
         ("co trong so theo kha nang co bang thuoc", 0.0431)]

R = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
D = R[R.du == True].copy()  # noqa: E712
D["co_o_sai"] = D.co_o_sai.astype(bool)
D["tang"] = D.bioproject.fillna("(trong)")
trai = D[D.nhom == "trai"]; dchung = D[D.nhom != "trai"]
print(f"ban ghi dung duoc: {len(D)} | trai {len(trai)} | doi chung {len(dchung)}")
p1 = trai.co_o_sai.mean(); p0 = dchung.co_o_sai.mean()
rr = p1 / p0
print(f"ti le co o sai: trai {p1:.4f} ({int(trai.co_o_sai.sum())}/{len(trai)}) | "
      f"doi chung {p0:.4f} ({int(dchung.co_o_sai.sum())}/{len(dchung)}) | ti so ti le {rr:.3f}")


def paf(rr_, p):
    return p * (rr_ - 1.0) / (1.0 + p * (rr_ - 1.0))


print("\ndiem (tinh lai, phai khop console dem 51):")
for ten, p in P_VAL:
    print(f"  p {p:.4f} ({ten}) -> phan dong gop {paf(rr, p):.4f}")

a1 = trai.co_o_sai.to_numpy(); a0 = dchung.co_o_sai.to_numpy()
rng = np.random.default_rng(20270121)

# --- bootstrap theo ban ghi
print(f"\n=== Bootstrap THEO BAN GHI, {LAN} lan, lay lai trong tung nhom")
rr_b = np.empty(LAN)
for i in range(LAN):
    x1 = a1[rng.integers(0, len(a1), len(a1))].mean()
    x0 = a0[rng.integers(0, len(a0), len(a0))].mean()
    rr_b[i] = x1 / x0 if x0 > 0 else np.nan
ok = np.isfinite(rr_b)
print(f"  lan dung duoc: {int(ok.sum())}/{LAN} | ti so ti le: trung vi {np.median(rr_b[ok]):.3f} "
       f"| khoang {np.percentile(rr_b[ok], 2.5):.3f} toi {np.percentile(rr_b[ok], 97.5):.3f}")
kq_bg = {}
for ten, p in P_VAL:
    v = paf(rr_b[ok], p)
    lo, hi = np.percentile(v, [2.5, 97.5])
    kq_bg[p] = (lo, hi)
    print(f"  p {p:.4f} -> phan dong gop {paf(rr, p):.4f} | khoang 95 phan tram {lo:.4f} toi {hi:.4f}")

# --- bootstrap theo du an (cluster)
tangs = sorted(set(D.tang))
co_hai = [t for t in tangs if ((D.tang == t) & (D.nhom == "trai")).any() and ((D.tang == t) & (D.nhom != "trai")).any()]
print(f"\n=== Bootstrap THEO DU AN (cluster), {LAN} lan | tong du an {len(tangs)} | du an co ca hai nhom {len(co_hai)}")
nhom_tang = {t: (D[(D.tang == t) & (D.nhom == "trai")].co_o_sai.to_numpy(),
                 D[(D.tang == t) & (D.nhom != "trai")].co_o_sai.to_numpy()) for t in tangs}
rr_c = np.empty(LAN)
nt = len(tangs)
for i in range(LAN):
    pick = rng.integers(0, nt, nt)
    s1 = n1 = s0 = n0 = 0
    for j in pick:
        u, v = nhom_tang[tangs[j]]
        s1 += u.sum(); n1 += len(u); s0 += v.sum(); n0 += len(v)
    rr_c[i] = (s1 / n1) / (s0 / n0) if n1 and n0 and s0 else np.nan
okc = np.isfinite(rr_c)
print(f"  lan dung duoc: {int(okc.sum())}/{LAN} | ti so ti le: trung vi {np.median(rr_c[okc]):.3f} "
       f"| khoang {np.percentile(rr_c[okc], 2.5):.3f} toi {np.percentile(rr_c[okc], 97.5):.3f}")
kq_du = {}
for ten, p in P_VAL:
    v = paf(rr_c[okc], p)
    lo, hi = np.percentile(v, [2.5, 97.5])
    kq_du[p] = (lo, hi)
    print(f"  p {p:.4f} -> khoang 95 phan tram {lo:.4f} toi {hi:.4f}")

# --- cham
kq = {}
khong_chua_0 = all(kq_bg[p][0] > 0 for _, p in P_VAL)
print(f"\nGY1: ca ba khoang (theo ban ghi) khong chua 0: {khong_chua_0}")
kq["GY1"] = "DAT" if khong_chua_0 else "TRUOT"
hi285 = kq_bg[0.0285][1]
print(f"GY2: bien tren cua khoang voi p 0,0285 la {hi285:.4f} | nguong 0,06 -> {'dat' if hi285 <= 0.06 else 'truot'}")
kq["GY2"] = "DAT" if hi285 <= 0.06 else "TRUOT"
if len(co_hai) < 5:
    print(f"GY3, GY4: chi {len(co_hai)} du an co ca hai nhom, duoi nam: khong phai phep thu")
    kq["GY3"] = kq["GY4"] = "KHONG PHAI PHEP THU"
else:
    rong = all((kq_du[p][1] - kq_du[p][0]) > (kq_bg[p][1] - kq_bg[p][0]) for _, p in P_VAL)
    print(f"GY3: khoang theo du an rong hon theo ban ghi o ca ba p: {rong}")
    for _, p in P_VAL:
        print(f"     p {p:.4f}: ban ghi {kq_bg[p][1] - kq_bg[p][0]:.4f} | du an {kq_du[p][1] - kq_du[p][0]:.4f}")
    kq["GY3"] = "DAT" if rong else "TRUOT"
    chua0 = kq_du[0.0285][0] <= 0
    print(f"GY4: khoang theo du an voi p 0,0285 ({kq_du[0.0285][0]:.4f} toi {kq_du[0.0285][1]:.4f}) chua 0: {chua0}")
    kq["GY4"] = "DAT" if chua0 else "TRUOT"

pd.DataFrame([dict(p=p, ten=ten, diem=paf(rr, p), bg_thap=kq_bg[p][0], bg_cao=kq_bg[p][1],
                   du_an_thap=kq_du[p][0], du_an_cao=kq_du[p][1]) for ten, p in P_VAL]).to_csv(
    OUT / "gy_khoang.csv", index=False)
np.save(OUT / "gy_rr_ban_ghi.npy", rr_b[ok]); np.save(OUT / "gy_rr_du_an.npy", rr_c[okc])
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gy_ket_qua.csv", header=["ket_qua"])
