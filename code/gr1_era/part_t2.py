"""Bo sung T2 (LAM SAU): diem cua mo hinh bi loang vi cac ban dong hanh bien mat.

  python code/gr1_era/part_t2.py > results/gr1_era_20261208/part_t2_console.txt

T3 cho thay dau cua thoi ky moi hiem hon han o nhom khang thoi ky cu, con T1 cho thay noi nao con
dau thi no van gan voi khang y nhu cu. Giai thich kha di: trong so bi trai ra tren ca cot co che
lan cac cot di kem, nen khi ban dong hanh bien mat thi tong diem tut duoi 0,5 du cot co che van bat.
Phep do o day: so tong trong so duong ma bo gen khang thu duoc, giua hai thoi ky.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]; gb = genes[band]
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

rows, detail = [], []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = ((np.where(ok, yv.to_numpy(), 0) == 1) & ok)
    i_moi = np.where(ok & ~old)[0]; i_cu = np.where(ok & old)[0]
    m = LogisticRegression(C=1.0, max_iter=3000).fit(M[i_moi], y[i_moi].astype(int))
    w = m.coef_[0]
    pos = w > 0
    # tong trong so duong thu duoc, chuan hoa de hai thuoc so sanh duoc
    got = M[:, pos] @ w[pos]
    sc = m.decision_function(M)
    rule = K.rule_pred(Xfam, cat_sua, d)
    R_moi = i_moi[y[i_moi]]; R_cu = i_cu[y[i_cu]]
    miss = R_cu[sc[R_cu] < 0]
    rows.append(dict(thuoc=d, R_moi=len(R_moi), R_cu=len(R_cu),
                     trong_so_duong_khang_moi=float(np.median(got[R_moi])),
                     trong_so_duong_khang_cu=float(np.median(got[R_cu])),
                     ti_so=float(np.median(got[R_cu]) / max(np.median(got[R_moi]), 1e-9)),
                     bo_sot_cu=len(miss),
                     trong_so_cua_ca_bo_sot=float(np.median(got[miss])) if len(miss) else np.nan,
                     luat_bat_duoc_trong_so_bo_sot=int(rule[miss].sum()) if len(miss) else 0,
                     so_cot_duong=int(pos.sum())))
    # cac ca bi bo sot ma luat bat duoc: cot co che co bat khong
    if len(miss):
        hit = miss[rule[miss]]
        if len(hit):
            top = np.argsort(-w)[:30]
            detail.append(dict(thuoc=d, n=len(hit),
                               tb_so_cot_top30_mang_o_ca_bo_sot=float(M[np.ix_(hit, top)].sum(axis=1).mean()),
                               tb_so_cot_top30_mang_o_khang_moi=float(M[np.ix_(R_moi, top)].sum(axis=1).mean())))
T = pd.DataFrame(rows)
print(T.round(4).to_string(index=False)); T.round(4).to_csv(OUT / "t2_weight_dilution.csv", index=False)
print(f"\nti so trung binh 7 thuoc: {T.ti_so.mean():.4f}")
print("Doc: duoi 1 nghia la bo gen khang thoi ky cu thu duoc it trong so duong hon han, du van khang.")
D = pd.DataFrame(detail)
print()
print(D.round(3).to_string(index=False)); D.round(4).to_csv(OUT / "t2_top30_coverage.csv", index=False)
print("\nDoc: neu bo gen bi bo sot mang it cot top 30 hon han nhom khang thoi ky moi, thi mo hinh")
print("khong mat kha nang doc co che, no mat cac ban dong hanh dang le cong them diem.")
