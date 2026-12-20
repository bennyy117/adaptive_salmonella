"""Cham sau du doan cua dot HAC theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
DL = ["auc_mien", "nghi_ngo", "kc_gene", "gene_la", "lech_tam"]
VO_DUNG_TOI_DA = 0.50
HR_PHU_HEP = 0.8579


def rho(x, y):
    m = pd.notna(x) & pd.notna(y)
    if m.sum() < 10 or np.nanstd(x[m]) < 1e-12 or np.nanstd(y[m]) < 1e-12:
        return np.nan, np.nan
    r = spearmanr(x[m], y[m])
    return float(r.statistic), float(r.pvalue)


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hac_theo_o.csv")
    print(f"=== {len(F)} o, {F.thuoc.nunique()} thuoc, {F.cham.nunique()} cap serovar ===\n")

    vd = [c for c in ["vd_A", "vd_C", "vd_D"] if c in F.columns]
    bo = (F[vd] > VO_DUNG_TOI_DA).any(axis=1)
    print(f"CHAN NGHIEM SUY BIEN: bo {int(bo.sum())} / {len(F)} o, con {len(F) - int(bo.sum())}")
    G = F[~bo].copy()

    # --- QUY TAC DOC: do phu nhanh chia doi phai THAP HON hoac BANG tri cua dot HR ---
    # Phai so CUNG CACH GOP voi dot HR: HR lay trung binh KHONG trong so tren TAT CA o, khong loc.
    # (Lan chay dau so sai: co trong so, sau loc. Da sua 13:49 ngay 14/12/2026.)
    pa = float(F.phu_A.mean())
    print(f"\nNHAT QUAN: do phu nhanh chia doi chuan tren fold moi {pa:.4f}, dot HR {HR_PHU_HEP:.4f}"
          f"  (ca hai: trung binh KHONG trong so tren TAT CA o)"
          f"  -> {'HOP LY' if pa <= HR_PHU_HEP else 'CAO HON, PHAI TRA LOI O BAN TOM TAT'}")
    _hr = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    _w_hac = float((F.phu_A * F.n_te).sum() / F.n_te.sum())
    _w_hr = float((_hr.phu_hep * _hr.n_te).sum() / _hr.n_te.sum())
    print(f"  kiem them, cung CO trong so tren tat ca o: HAC {_w_hac:.4f}, HR {_w_hr:.4f}"
          f"  -> {'HAC thap hon, dung huong' if _w_hac < _w_hr else 'HAC CAO HON'}")
    print("  --- tu day tro xuong: sau chan nghiem, CO trong so theo co tap test, nhat quan ---")
    print(f"  do phu cac nhanh: A {float((G.phu_A * G.n_te).sum() / G.n_te.sum()):.4f}  C "
          f"{float((G.phu_C * G.n_te).sum() / G.n_te.sum()):.4f}  D "
          f"{float((G.phu_D * G.n_te).sum() / G.n_te.sum()):.4f}")
    print(f"  so muc: A {float((G.rong_A * G.n_te).sum() / G.n_te.sum()):.3f}  D "
          f"{float((G.rong_D * G.n_te).sum() / G.n_te.sum()):.3f}")

    print(f"\n=== Tuong quan hang, in HET tam dai luong ===")
    kq = {}
    for c in ["tan_trong", "tan_giua"]:
        r, p = rho(G[c].values, G.rong_D.values)
        kq[c] = r
        print(f"  {c:10s} voi SO MUC cua cach tot nhat: rho {r:+.3f}  p {p:.5f}")
    for c in ["hiem_nhan"] + DL:
        r, p = rho(G[c].values, G.hut_phu.values)
        kq[c] = r
        nhan = "CAN nhan " if c == "hiem_nhan" else "chua nhan"
        print(f"  {c:10s} ({nhan}) voi CHO HUT PHU: rho {r:+.3f}  p {p:.5f}")
    pd.Series(kq).to_csv(out / "hac_tuong_quan.csv")

    # --- tran nhieu ---
    p_ = G.phu_A.values
    vq = float(np.var(p_, ddof=1))
    vl = float(np.mean(p_ * (1 - p_) / G.n_te.values))
    tin = max(0.0, (vq - vl) / vq)
    print(f"\n=== TRAN NHIEU ===")
    print(f"  phuong sai quan sat {vq:.5f}, phan lay mau {vl:.5f}, do tin cay {tin:.3f}, "
          f"tran |rho| {np.sqrt(tin):.3f}")

    n = len(G)
    print(f"\n=== CHAM DU DOAN ({n} o sau chan nghiem) ===")
    if n < 100:
        for k in ["HAC1", "HAC2", "HAC3", "HAC4", "HAC5", "HAC6"]:
            print(f"{k} KHONG PHAI PHEP THU (can 100 o, co {n})")
        return
    rt, rg = kq["tan_trong"], kq["tan_giua"]
    if not np.isfinite(rt):
        print("HAC1 KHONG PHAI PHEP THU (tan_trong suy bien)")
    else:
        print(f"HAC1 tan TRONG dong voi so muc, |rho| tu 0,40: {abs(rt):.3f} -> "
              f"{'DAT' if abs(rt) >= 0.40 else 'TRUOT'}  (tri hau nghiem cu 0,770)")
    if not (np.isfinite(rt) and np.isfinite(rg)):
        print("HAC2 KHONG PHAI PHEP THU (mot trong hai suy bien)")
    else:
        print(f"HAC2 tan TRONG manh hon tan GIUA: |{rt:+.3f}| vs |{rg:+.3f}| -> "
              f"{'DAT' if abs(rt) > abs(rg) else 'TRUOT'}")
    rh = kq["hiem_nhan"]
    if not np.isfinite(rh):
        print("HAC3 KHONG PHAI PHEP THU (hiem_nhan suy bien)")
        print("HAC4 KHONG PHAI PHEP THU (hiem_nhan suy bien)")
    else:
        print(f"HAC3 hiem_nhan voi cho hut phu, rho tu 0,20: {rh:+.3f} -> "
              f"{'DAT' if rh >= 0.20 else 'TRUOT'}  (tri hau nghiem cu 0,299)")
        print(f"HAC4 hiem_nhan VAN duoi 0,30: {rh:+.3f} -> "
              f"{'DAT' if rh < 0.30 else 'TRUOT'}")
    hl = {c: abs(kq[c]) for c in DL if np.isfinite(kq[c])}
    if len(hl) < 5:
        print(f"HAC5 KHONG PHAI PHEP THU ({5 - len(hl)} dai luong suy bien)")
    else:
        tot = max(hl, key=hl.get)
        print(f"HAC5 ca nam dai luong chua nhan duoi 0,30: manh nhat {tot} {hl[tot]:.3f} -> "
              f"{'DAT' if hl[tot] < 0.30 else 'TRUOT'}")
    print(f"HAC6 tran nhieu tren 0,90: {np.sqrt(tin):.3f} -> "
          f"{'DAT' if np.sqrt(tin) > 0.90 else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bo_hai_dong_20270217")
    main(ap.parse_args())
