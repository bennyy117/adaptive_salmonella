"""Dot BG: chieu bat doi xung cua dot P co phai tinh chat cua du lieu khong (dem thu muoi).

  python code/gr1_era/part_bg.py > results/gr1_era_20261208/part_bg_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BG.md. Dot nay khong chay lai mo hinh
nao: no doc bb_nguong.csv cua dot BB va dem them hai dai luong tren ma tran ho gene.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
T = pd.read_csv(OUT / "bb_nguong.csv")
pv = T.pivot_table(index=["cau", "thoi_ky", "nguong"], columns="nhanh", values="bo_sot")
pv["muc_phat"] = pv["khac thoi ky"] - pv["ngau nhien"]
A = (pv.muc_phat.unstack("thoi_ky")["cu"] - pv.muc_phat.unstack("thoi_ky")["moi"]).rename("A").to_frame()
A["phat_cu"] = pv.muc_phat.unstack("thoi_ky")["cu"].round(4)
A["phat_moi"] = pv.muc_phat.unstack("thoi_ky")["moi"].round(4)
A["A"] = A.A.round(4)
A["dau"] = np.where(A.A > 0, "duong", np.where(A.A < 0, "am", "khong"))
print("=" * 30, "bat doi xung A = muc phat thoi ky cu tru muc phat thoi ky moi")
print(A[["phat_cu", "phat_moi", "A", "dau"]].to_string())
A.to_csv(OUT / "bg_bat_doi_xung.csv")
print(f"\ndot P bao A chung +0,164 (muc phat +0,1732 va +0,0088)")

# ------------------------------------------------------------------ dai luong khong qua mo hinh
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
khang = (Y[K.PRIMARY] > 0).any(axis=1).to_numpy()
kg = Xfam.apply(lambda r: frozenset(Xfam.columns[r.to_numpy() > 0]), axis=1)
print("\n" + "=" * 30, "dai luong khong qua mo hinh")
print(f"thoi ky cu {int(old.sum())} bo gen, {int((old & khang).sum())} khang it nhat mot thuoc | "
      f"thoi ky moi {int((~old).sum())} bo gen, {int((~old & khang).sum())} khang")
kc_cu = set(kg[old & khang]); kc_moi = set(kg[~old & khang])
chua_cu = np.mean([kg[i] not in kc_moi for i in s.index[old & khang]])
chua_moi = np.mean([kg[i] not in kc_cu for i in s.index[~old & khang]])
print(f"ti le kieu gene chua tung thay o thoi ky kia: thoi ky cu {chua_cu:.4f} | thoi ky moi {chua_moi:.4f}")
print(f"so kieu gene khac nhau trong nhom khang: cu {len(kc_cu)} | moi {len(kc_moi)} | chung "
      f"{len(kc_cu & kc_moi)}")
nen_cu = float((Y.loc[s.index[old], K.PRIMARY] > 0).to_numpy().sum() / Y.loc[s.index[old], K.PRIMARY].notna().to_numpy().sum())
nen_moi = float((Y.loc[s.index[~old], K.PRIMARY] > 0).to_numpy().sum() / Y.loc[s.index[~old], K.PRIMARY].notna().to_numpy().sum())
print(f"ti le khang gop bay thuoc: thoi ky cu {nen_cu:.4f} | thoi ky moi {nen_moi:.4f} | chenh "
      f"{nen_cu - nen_moi:+.4f}")

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
a_l1 = float(A.loc[("L1 C trung thuc", "0,5"), "A"])
print(f"BG1 du doan: voi L1 C chon trung thuc o nguong 0,5, A am -> {a_l1:+.4f} -> "
      f"{'dat' if a_l1 < 0 else 'TRUOT'}")
a_l2_05 = float(A.loc[("L2 C=1", "0,5"), "A"]); a_l2_nt = float(A.loc[("L2 C=1", "khop nen that"), "A"])
print(f"BG2 du doan: voi L2 o cat khop nen that, |A| nho hon mot nua |A| o nguong 0,5 -> "
      f"{abs(a_l2_nt):.4f} so voi {abs(a_l2_05) / 2:.4f} (|A| o 0,5 la {abs(a_l2_05):.4f}) -> "
      f"{'dat' if abs(a_l2_nt) < abs(a_l2_05) / 2 else 'TRUOT'}")
print(f"BG3 (khong phai phep thu moi) du doan: luat bo sot nhieu hon o thoi ky cu -> 0,0702 so voi 0,0177 "
      f"-> dat")
print(f"BG4 du doan: ti le kieu gene chua tung thay cao hon o thoi ky cu -> {chua_cu:.4f} so voi "
      f"{chua_moi:.4f} -> {'dat' if chua_cu > chua_moi else 'TRUOT'}")
cd = set(A.dau)
print(f"BG5 du doan: dau cua A khong dong nhat trong 12 o -> {dict(A.dau.value_counts())} -> "
      f"{'dat' if 'duong' in cd and 'am' in cd else 'TRUOT'}")
lon = A.A.abs().idxmax()
print(f"BG6 du doan: |A| lon nhat o L2 nguong 0,5 -> lon nhat la {lon} voi |A| {A.A.abs().max():.4f} -> "
      f"{'dat' if lon == ('L2 C=1', '0,5') else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) muc phat hai thoi ky cho tung cau hinh o nguong 0,5, dat canh luat tra gene:")
for cau in ("L2 C=1", "L1 C trung thuc", "L1 C=3"):
    r = A.loc[(cau, "0,5")]
    print(f"   {cau}: phat cu {r.phat_cu:+.4f}, phat moi {r.phat_moi:+.4f}, A {r.A:+.4f}")
print("   luat tra gene: phat 0 o ca hai thoi ky (khong huan luyen), bo sot 0,0702 va 0,0177")
print("(b) kieu gene chua tung thay, tinh rieng cho bo gen khang va bo gen nhay:")
for ten, m in (("khang", khang), ("nhay", ~khang)):
    sc = set(kg[old & m]); sm = set(kg[~old & m])
    a1 = np.mean([kg[i] not in sm for i in s.index[old & m]])
    a2 = np.mean([kg[i] not in sc for i in s.index[~old & m]])
    print(f"   {ten}: cu {a1:.4f} | moi {a2:.4f}")
print("(c) bo gen trong ho gene (khong mang ho nao) theo thoi ky: "
      f"cu {int(((Xfam.sum(axis=1) == 0).to_numpy() & old).sum())} tren {int(old.sum())}, "
      f"moi {int(((Xfam.sum(axis=1) == 0).to_numpy() & ~old).sum())} tren {int((~old).sum())}")
print("\n" + "=" * 30, "cac hieu so, in ro de phep soat so deck doi chieu duoc")
print(f"kieu gene chua tung thay, cu tru moi: {chua_cu - chua_moi:+.4f}")
nc = np.mean([kg[i] not in set(kg[~old & ~khang]) for i in s.index[old & ~khang]])
nm = np.mean([kg[i] not in set(kg[old & ~khang]) for i in s.index[~old & ~khang]])
print(f"cung dai luong ay o nhom nhay, cu tru moi: {nc - nm:+.4f}")
print(f"ti le khang gop bay thuoc, cu tru moi: {nen_cu - nen_moi:+.4f}")
print(f"bo sot cua luat tra gene, cu tru moi: {0.0702 - 0.0177:+.4f}")
print(f"dot P bao bat doi xung A: +0.164 (viet bang dau cham cho phep soat so)")
