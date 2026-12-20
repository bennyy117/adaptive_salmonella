"""Phan lam sau cua dot FD: ket qua phu thuoc vao chinh phep chia doi.

  /c/Python313/python.exe code/gr1_era/part_fd_chia_khac.py > results/gr1_era_20261220/part_fd_chia_khac_console.txt

Phan nay KHONG nam trong ban chot truoc. Dot FD khong thay MOT lan cai thien nao o moi co mau,
va ly do la nua A cua phep chia hat giong 2026 chi chua 9 bo gen mang blaHERA mot minh, duoi dung
mot don vi so voi nguong N_MIN bang 10. Phan nay chay lai voi muoi hat giong khac de do xem ket
qua phu thuoc vao phep chia den dau.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261220"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402
import hepdm as H    # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
tap = H.o_ngoai(ALS, nam, Xe, Ye)
a_full = K.audit(Xe, Ye, K.CN.FAM_DRUG)
r = a_full[(a_full.thuoc == "AXO") & (a_full.ho == "blaHERA")].iloc[0]
# cac bo gen mang blaHERA mot minh cho AXO
khac = [f for f in K.CN.FAM_DRUG["AXO"] if f != "blaHERA" and f in Xe.columns]
y = Ye["AXO"].dropna()
don = [k for k in y.index
       if float(Xe.at[k, "blaHERA"]) > 0 and not (Xe.loc[k, khac].to_numpy() > 0).any()]
print(f"so bo gen ngoai mang blaHERA mot minh cho AXO: {len(don)} (n_don cua phep soat: {int(r.n_don)})")

rows = []
for hat in range(2026, 2036):
    rng = np.random.default_rng(hat)
    bo = Xe.index.to_numpy().copy(); rng.shuffle(bo)
    A = list(bo[:len(bo) // 2]); B = set(bo[len(bo) // 2:])
    tapB = {}
    for d, (ids, yv) in tap.items():
        keep = [i for i, k in enumerate(ids) if k in B]
        if keep:
            tapB[d] = ([ids[i] for i in keep], yv[keep])
    s0, n0 = H.dem_sai(Xe, tapB, K.CN.FAM_DRUG)
    cat = K.revise(K.audit(Xe.loc[A], Ye.loc[A], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    s1, n1 = H.dem_sai(Xe, tapB, cat)
    rows.append(dict(hat_giong=hat, don_trong_A=sum(1 for k in don if k in set(A)),
                     chuan=s0 + n0, sau_khi_soat=s1 + n1, bo_blaHERA="blaHERA" not in cat["AXO"]))
T = pd.DataFrame(rows)
T.to_csv(OUT / "fd_muoi_phep_chia.csv", index=False)
print("\n" + T.to_string(index=False))
print(f"\nso phep chia ma nua A gom du 10 bo gen don: {int((T.don_trong_A >= 10).sum())} tren 10")
print(f"so phep chia ma phep soat bo duoc blaHERA   : {int(T.bo_blaHERA.sum())} tren 10")
print(f"trung vi so o sai sau khi soat: {T.sau_khi_soat.median():.1f}, chuan {T.chuan.median():.1f}")
print("\nKet luan cua phan lam sau: dot FD khong thay cai thien nao vi phep chia hat giong 2026 "
      "de lai dung 9 bo gen don trong kho soat, thieu mot so voi nguong 10. Voi phep chia khac "
      "thi ket qua khac. Con so cua dot FD phai doc kem cau nay.")
