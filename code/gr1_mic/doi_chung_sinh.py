"""Doi chung sinh du lieu: tren du lieu ma em BIET su that, essential agreement chat co xep mo hinh
DUNG thap hon mo hinh SAI khong?

Neu co, thi luan diem cua dem nay khong con cho cai: do khong phai chuyen mo hinh cua em kem, ma la
chuyen thuoc do thuong viec tai tao lai chinh dau vet kiem duyet.

Cach sinh: MIC that nam tren thang log2 lien tuc, sinh tu mot mo hinh tuyen tinh co nhieu. Sau do
"do" no bang mot panel co san va co tran: gia tri duoi san ghi la "<= san", tren tran ghi la "> tran",
o giua lam tron len bac luoi gan nhat ben tren (dung cach day pha loang hoat dong).

  /c/Python313/python.exe code/gr1_mic/doi_chung_sinh.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H   # noqa: E402


def sinh(n, p, san, tran, sigma, seed):
    """Tra (X, t_ghi, dau, t_that)."""
    rng = np.random.default_rng(seed)
    X = (rng.uniform(size=(n, p)) < 0.25).astype(float)
    beta = rng.normal(0, 1.2, size=p)
    t_that = X @ beta + rng.normal(0, sigma, size=n) + (san + tran) / 2.0
    bac = np.ceil(t_that)                       # day pha loang: doc duoc bac nho nhat uc che duoc
    dau = np.where(bac <= san, "<=", np.where(bac > tran, ">", "="))
    t_ghi = np.clip(bac, san, tran)
    return X, t_ghi, dau, t_that, beta


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    rows = []
    for san, tran, nhan in [(-2.0, 5.0, "kiem duyet nhe"), (0.0, 5.0, "kiem duyet vua"),
                            (1.0, 5.0, "kiem duyet nang"), (2.0, 5.0, "kiem duyet rat nang")]:
        X, t, dau, t_that, beta = sinh(1500, 12, san, tran, 1.2, seed=7)
        lo, hi = H.intervals(t, dau)
        cen = float(np.mean(dau != "="))
        ntr = 1000
        Xtr, Xte = X[:ntr], X[ntr:]
        # mo hinh DUNG: khop co kiem duyet
        b, _ = H.fit_cens_lin(Xtr, lo[:ntr], hi[:ntr], 1.0)
        p_dung = np.hstack([np.ones((len(Xte), 1)), Xte]) @ b
        # mo hinh SAI: coi gia tri ghi la so that roi binh phuong sai so
        from sklearn.linear_model import Ridge
        p_sai = Ridge(alpha=1.0).fit(Xtr, t[:ntr]).predict(Xte)
        tt, dd, ll, hh = t[ntr:], dau[ntr:], lo[ntr:], hi[ntr:]
        that_te = t_that[ntr:]
        for nh, pp in [("DUNG (co kiem duyet)", p_dung), ("SAI (ngay tho)", p_sai)]:
            rows.append(dict(
                canh=nhan, kiem_duyet=round(cen, 3), mo_hinh=nh,
                EA_chat=round(float(np.mean(np.abs(np.round(pp) - tt) <= 1)), 4),
                EA_khoan=round(float(np.mean(np.where(dd == "<=", np.round(pp) <= tt + 1,
                                             np.where(dd == ">", np.round(pp) >= tt - 1,
                                                      np.abs(np.round(pp) - tt) <= 1)))), 4),
                sai_so_voi_SU_THAT=round(float(np.sqrt(np.mean((pp - that_te) ** 2))), 4),
                log_hop_ly=round(float(H.cens_ll(pp, H.sigma_for(pp, ll, hh), ll, hh).mean()), 4)))
    R = pd.DataFrame(rows)
    R.to_csv(out / "doi_chung_sinh.csv", index=False)
    print(R.to_string(index=False))
    print("\n=== Doc ket qua ===")
    for canh, g in R.groupby("canh", sort=False):
        d = g.set_index("mo_hinh")
        a, b2 = "DUNG (co kiem duyet)", "SAI (ngay tho)"
        print(f"{canh} (kiem duyet {g.kiem_duyet.iloc[0]}): "
              f"EA_chat {d.EA_chat[a]:.3f} so voi {d.EA_chat[b2]:.3f}; "
              f"sai so voi SU THAT {d.sai_so_voi_SU_THAT[a]:.3f} so voi {d.sai_so_voi_SU_THAT[b2]:.3f}")
    bad = R.pivot(index="canh", columns="mo_hinh", values="EA_chat")
    err = R.pivot(index="canh", columns="mo_hinh", values="sai_so_voi_SU_THAT")
    n_dao = int(((bad["SAI (ngay tho)"] > bad["DUNG (co kiem duyet)"])
                 & (err["SAI (ngay tho)"] > err["DUNG (co kiem duyet)"])).sum())
    print(f"\nSo canh ma EA chat xep mo hinh SAI len tren mo hinh DUNG, trong khi mo hinh DUNG that su "
          f"gan SU THAT hon: {n_dao} tren {len(bad)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
