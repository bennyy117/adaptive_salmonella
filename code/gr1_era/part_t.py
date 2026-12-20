"""Dot T: co phai chinh cac cot danh dau da thay giua hai thoi ky.

  python code/gr1_era/part_t.py > results/gr1_era_20261208/part_t_console.txt
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
rng = np.random.default_rng(20261208)
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc)
TOP = 20


def phi(M, y):
    """Tuong quan phi cua tung cot nhi phan voi nhan nhi phan."""
    y = y.astype(np.float64)
    n = len(y)
    px = M.mean(axis=0).astype(np.float64)
    py = y.mean()
    cov = (M.astype(np.float64) * y[:, None]).mean(axis=0) - px * py
    den = np.sqrt(np.maximum(px * (1 - px) * py * (1 - py), 1e-12))
    return cov / den


def retained(M, rows_pick, rows_test, y, top=TOP):
    """Chon top cot tren rows_pick, do lai tren rows_test. Tra (phi_pick, phi_test, cot)."""
    if y[rows_pick].sum() < 5 or y[rows_test].sum() < 5:
        return None
    a = phi(M[rows_pick], y[rows_pick])
    keep = np.argsort(-np.abs(a))[:top]
    b = phi(M[rows_test], y[rows_test])
    return float(np.abs(a[keep]).mean()), float(np.abs(b[keep]).mean()), keep


print(f"{len(s)} bo gen | cu {int(old.sum())} | moi {int((~old).sum())} | "
      f"{len(band)} cot accessory, {Xfam.shape[1]} cot ho gene")
print("Doi chung bat buoc: chon tren mot nua thoi ky moi, do tren nua kia cua chinh thoi ky moi.")
print("Khong co doi chung nay thi 'giu lai' luon nho hon 1 chi vi hoi quy ve trung binh.\n")

rows = []
for name, M in (("accessory", Xacc[:, band]), ("ho gene", Xfam.to_numpy())):
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = ((np.where(ok, yv.to_numpy(), 0) == 1) & ok)
        i_moi = np.where(ok & ~old)[0]; i_cu = np.where(ok & old)[0]
        r = retained(M, i_moi, i_cu, y)
        if r is None:
            continue
        a_moi, a_cu, keep = r
        # doi chung: chia doi thoi ky moi, 20 lan
        ctrl = []
        for _ in range(20):
            p = rng.permutation(i_moi)
            h1, h2 = p[:len(p) // 2], p[len(p) // 2:]
            c = retained(M, h1, h2, y)
            if c:
                ctrl.append(c[1] / max(c[0], 1e-9))
        rows.append(dict(dac_trung=name, thuoc=d, n_moi=len(i_moi), n_cu=len(i_cu),
                         R_moi=int(y[i_moi].sum()), R_cu=int(y[i_cu].sum()),
                         phi_moi=a_moi, phi_cu=a_cu, giu_lai=a_cu / max(a_moi, 1e-9),
                         doi_chung=float(np.mean(ctrl)) if ctrl else np.nan))
T = pd.DataFrame(rows)
T["giu_lai_da_chuan"] = T.giu_lai / T.doi_chung
print(T.round(4).to_string(index=False)); T.round(4).to_csv(OUT / "t_marker_turnover.csv", index=False)

print()
for name in ("accessory", "ho gene"):
    sub = T[T.dac_trung == name]
    print(f"{name}: giu lai trung binh {sub.giu_lai.mean():.4f} | doi chung trong cung thoi ky moi "
          f"{sub.doi_chung.mean():.4f} | ti so {sub.giu_lai_da_chuan.mean():.4f}")
acc = T[T.dac_trung == "accessory"]; fam = T[T.dac_trung == "ho gene"]
print(f"T1 du doan: accessory giu lai duoi 0,50 -> {acc.giu_lai.mean():.4f} -> "
      f"{'dat' if acc.giu_lai.mean() < 0.50 else 'TRUOT'}")
print(f"T2 du doan: ho gene giu lai tu 0,80 -> {fam.giu_lai.mean():.4f} -> "
      f"{'dat' if fam.giu_lai.mean() >= 0.80 else 'TRUOT'}")

print("\n" + "=" * 30, "T3 tan suat cua dau trong nhom khang")
rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = ((np.where(ok, yv.to_numpy(), 0) == 1) & ok)
    M = Xacc[:, band]
    i_moi = np.where(ok & ~old)[0]; i_cu = np.where(ok & old)[0]
    a = phi(M[i_moi], y[i_moi]); keep = np.argsort(-np.abs(a))[:TOP]
    f_moi = M[np.ix_(i_moi[y[i_moi]], keep)].mean(axis=0)
    f_cu = M[np.ix_(i_cu[y[i_cu]], keep)].mean(axis=0)
    rows.append(dict(thuoc=d, trung_vi_moi=float(np.median(f_moi)), trung_vi_cu=float(np.median(f_cu)),
                     thap_hon_o_cu=bool(np.median(f_cu) < np.median(f_moi))))
T3 = pd.DataFrame(rows)
print(T3.round(4).to_string(index=False)); T3.round(4).to_csv(OUT / "t3_marker_frequency.csv", index=False)
k = int(T3.thap_hon_o_cu.sum())
print(f"T3 du doan: thap hon o thoi ky cu o it nhat 5 tren 7 thuoc -> {k} thuoc -> "
      f"{'dat' if k >= 5 else 'TRUOT'}")

print("\n" + "=" * 30, "cac dau accessory do la gi (chi de doc, khong phai phep kiem)")
for d in ["AMP", "TET"]:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = ((np.where(ok, yv.to_numpy(), 0) == 1) & ok)
    i_moi = np.where(ok & ~old)[0]
    a = phi(Xacc[:, band][i_moi], y[i_moi]); keep = np.argsort(-np.abs(a))[:8]
    print(f"  {d}: " + ", ".join(str(genes[band][j])[:38] for j in keep))
