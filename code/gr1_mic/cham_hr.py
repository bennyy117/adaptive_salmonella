"""Cham sau du doan cua dot HR theo dung tien dang ky."""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
DL = ["auc_mien", "nghi_ngo", "kc_gene", "gene_la", "lech_tam"]
TEN = {"auc_mien": "AUC phan biet mien (chuan nganh)", "nghi_ngo": "mo hinh tu nghi ngo",
       "kc_gene": "khoang cach gene gan nhat", "gene_la": "ho gene chua tung thay",
       "lech_tam": "lech tam du doan"}


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 240)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hr_theo_o.csv")
    n = len(F)
    print(f"=== {n} o (thuoc x serovar giu lai), {F.thuoc.nunique()} thuoc, "
          f"{F.cham.nunique()} serovar ===\n")

    # --- QUY TAC DOC: nhat quan trong voi dot HK ---
    K = pd.read_csv(ROOT / "results/mic_cheo_dong_20270130/hk_theo_o.csv")
    kh = (K[K.nhanh == "ngau_nhien"].set_index(["thuoc", "cham"]).phu
          .rename("phu_hk"))
    cmp = F.set_index(["thuoc", "cham"]).join(kh, how="inner")
    d = (cmp.phu_hep - cmp.phu_hk).abs()
    print(f"NHAT QUAN voi hk_theo_o.csv tren {len(cmp)} o chung: "
          f"lech lon nhat {d.max():.4f}, trung binh {d.mean():.4f}")
    print(f"  -> {'KHOP' if d.max() <= 0.01 else 'LECH, NGHI CAI DAT TRUOC KHI TIN KET QUA'}\n")

    # --- doi chung rong cho phep do dich chuyen ---
    if "auc_doi_chung" in F.columns:
        print(f"DOI CHUNG RONG: chia ngau nhien chinh tap huan luyen lam doi, "
              f"auc trung binh {F.auc_doi_chung.mean():.4f} (phai gan 0,50)\n")

    # --- nam he so tuong quan, IN CA NAM ---
    print(f"=== Tuong quan hang (Spearman) voi hut_phu = 0,90 tru do phu, tren {n} o ===")
    print("    Em thu NAM dai luong. Day la ca nam, khong phai chi cai tot nhat.")
    R = {}
    for c in DL:
        v = F[c].values
        if np.nanstd(v) < 1e-12:
            R[c] = (np.nan, np.nan)
            print(f"  {c:10s} {TEN[c]:34s} SUY BIEN (hang so {np.nanmean(v):.4g}), rho khong dinh nghia")
            continue
        rho, p = spearmanr(v, F.hut_phu.values, nan_policy="omit")
        R[c] = (float(rho), float(p))
        print(f"  {c:10s} {TEN[c]:34s} rho {rho:+.3f}  p {p:.4f}")
    hl = {c: abs(v[0]) for c, v in R.items() if np.isfinite(v[0])}
    best = max(hl, key=hl.get) if hl else None
    print(f"\n  manh nhat: {best}  |rho| {hl[best]:.3f}" if best else "\n  khong co cai nao dung duoc")
    pd.DataFrame({"rho": {c: R[c][0] for c in DL},
                  "p": {c: R[c][1] for c in DL}}).to_csv(out / "hr_tuong_quan.csv")

    # --- bo chon: noi rong CO CHON LOC ---
    loi_hk = float((F.phu_rong - F.phu_hep).mean())
    gia_hk = float((F.rong_rong - F.rong_hep).mean())
    tt = ""
    if best:
        v = F[best].values
        nguong = float(np.nanmedian(v))
        co = (v >= nguong) if R[best][0] > 0 else (v <= nguong)
        F["co"] = co
        ok = sum(1 for _, gg in F.groupby("thuoc") if 0 < gg.co.sum() < len(gg))
        loi_chon = float((F.phu_rong - F.phu_hep)[co].sum() / n)
        gia_chon = float((F.rong_rong - F.rong_hep)[co].sum() / n)
        rng = np.random.default_rng(7)
        rnd = np.array([float((F.phu_rong - F.phu_hep).values[
            rng.choice(n, size=int(co.sum()), replace=False)].sum() / n) for _ in range(2000)])
        pct = float((rnd >= loi_chon).mean())
        rho_n, p_n = spearmanr(co.astype(float), F.n_te.values)
        tt = (f"\n=== Noi rong co chon loc, theo {best}, nguong o trung vi {nguong:.4g} ===\n"
              f"  gan co {int(co.sum())} / {n} o, {ok} / {F.thuoc.nunique()} thuoc co ca co lan khong\n"
              f"  loi do phu  HK toan bo {loi_hk:+.4f}   chon loc {loi_chon:+.4f}   "
              f"ti le {loi_chon / loi_hk if loi_hk else float('nan'):.3f}\n"
              f"  gia do rong HK toan bo {gia_hk:+.4f}   chon loc {gia_chon:+.4f}   "
              f"ti le {gia_chon / gia_hk if gia_hk else float('nan'):.3f}\n"
              f"  doi chung NGAU NHIEN cung so o: loi trung binh {rnd.mean():+.4f}, "
              f"ti le lan ngau nhien bang hoac hon chan doan {pct:.4f}\n"
              f"  QUY TAC DOC, co co don thuan la o it mau khong: "
              f"rho(co, n_te) {rho_n:+.3f} p {p_n:.4f}")
        print(tt)
        F.to_csv(out / "hr_theo_o_co.csv", index=False)

    # --- DICH CHUYEN O NHAN, them SAU chot truoc, KHONG cham du doan nao ---
    # Cau hoi: thu bao truoc duoc do phu vo co nam trong tam voi cua du lieu CHUA GAN NHAN khong?
    # `hiem_nhan` la ti le quan sat test roi vao muc pha loang HIEM trong tap huan luyen (duoi 5%).
    # No can NHAN test moi tinh duoc, nen no khong bao gio la cong cu trien khai. No o day de do xem
    # thu cai ma ta KHONG thay co giai thich duoc chuyen vo hay khong.
    _lp = out / "hr_lech_nhan.csv"
    if _lp.exists():
        L = pd.read_csv(_lp)[["thuoc", "cham", "lech_nhan", "lech_tb", "hiem_nhan"]]
        G = F.merge(L, on=["thuoc", "cham"], how="left")
        print("\n=== DICH CHUYEN O NHAN (them sau chot truoc, khong cham du doan nao) ===")
        rr = {}
        for c in ["hiem_nhan", "lech_nhan", "lech_tb"]:
            m = G[c].notna()
            rho, pv = spearmanr(G[c][m], G.hut_phu[m])
            rr[c] = float(rho)
            print(f"  {c:10s} rho {rho:+.3f}  p {pv:.5f}  tren {int(m.sum())} o")
        bu = hl[best] if best else float("nan")
        print(f"  manh nhat trong cac dai luong CAN NHAN: {max(rr, key=lambda k: abs(rr[k]))} "
              f"|rho| {max(abs(v) for v in rr.values()):.3f}")
        print(f"  manh nhat trong cac dai luong KHONG CAN NHAN: {best} |rho| {bu:.3f}")
        G.to_csv(out / "hr_theo_o_day_du.csv", index=False)

    # --- TRAN NHIEU, them SAU chot truoc, KHONG dung de cham du doan nao ---
    # Do phu cua mot o la trung binh cua n_te bien Bernoulli, nen no da co nhieu lay mau san.
    # Phuong sai quan sat = phuong sai that + trung binh cua p(1-p)/n_te. Tu do suy ra do tin cay
    # va tran tren cua |rho| ma BAT KY dai luong bao truoc nao cung khong vuot duoc (he so suy
    # giam Spearman co dien).
    _p = F.phu_hep.values
    v_qs = float(np.var(_p, ddof=1))
    v_lm = float(np.mean(_p * (1 - _p) / F.n_te.values))
    tin = max(0.0, (v_qs - v_lm) / v_qs)
    print(f"\n=== TRAN NHIEU (them sau chot truoc, khong cham du doan nao) ===")
    print(f"  phuong sai quan sat cua do phu {v_qs:.5f}, phan do lay mau {v_lm:.5f}")
    print(f"  do tin cay {tin:.3f}, tran tren cua |rho| khoang {np.sqrt(tin):.3f}")
    print(f"  n_te tu {int(F.n_te.min())} den {int(F.n_te.max())}, trung vi {int(F.n_te.median())}")

    # --- auc theo thuoc ---
    am = F.groupby("thuoc").auc_mien.median()
    nc = F.groupby("thuoc").size()
    print(f"\n=== Trung vi auc_mien theo thuoc ===\n{am.round(3).to_string()}")

    print(f"\n=== CHAM DU DOAN ===")
    rong1 = n >= 40
    if not rong1:
        print(f"HR1 KHONG PHAI PHEP THU (can tu 40 o, co {n})")
        print(f"HR2 KHONG PHAI PHEP THU (can tu 40 o, co {n})")
        print(f"HR6 KHONG PHAI PHEP THU (can tu 40 o, co {n})")
    else:
        v1 = hl[best] if best else float("nan")
        print(f"HR1 cai tot nhat dat |rho| tu 0,30: {best} {v1:.3f} -> "
              f"{'DAT' if v1 >= 0.30 else 'TRUOT'}")
        a, b = R["nghi_ngo"][0], R["auc_mien"][0]
        if not (np.isfinite(a) and np.isfinite(b)):
            print("HR2 KHONG PHAI PHEP THU (mot trong hai dai luong suy bien)")
        else:
            print(f"HR2 nghi_ngo manh hon auc_mien: |{a:+.3f}| vs |{b:+.3f}| -> "
                  f"{'DAT' if abs(a) > abs(b) else 'TRUOT'}")
        g = R["gene_la"][0]
        if not np.isfinite(g):
            print("HR6 KHONG PHAI PHEP THU (gene_la suy bien, hang so)")
        else:
            print(f"HR6 gene_la yeu, |rho| duoi 0,20: {abs(g):.3f} -> "
                  f"{'DAT' if abs(g) < 0.20 else 'TRUOT'}")

    du3 = int((nc >= 3).sum())
    if du3 < 8:
        print(f"HR3 KHONG PHAI PHEP THU (can tu 8 thuoc co tu 3 o, co {du3})")
    else:
        c3 = int((am > 0.80).sum())
        print(f"HR3 trung vi auc_mien vuot 0,80 tren tu 6 thuoc: {c3} / {len(am)} -> "
              f"{'DAT' if c3 >= 6 else 'TRUOT'}")

    if not best or ok < 6:
        print(f"HR4 KHONG PHAI PHEP THU (can tu 6 thuoc co ca co lan khong, co {ok if best else 0})")
        print(f"HR5 KHONG PHAI PHEP THU (can tu 6 thuoc co ca co lan khong, co {ok if best else 0})")
    else:
        t_loi = loi_chon >= 0.80 * loi_hk
        t_gia = gia_chon <= 0.60 * gia_hk
        print(f"HR4 lay tu 80% loi voi khong qua 60% gia: loi {loi_chon / loi_hk:.3f} "
              f"({'dat' if t_loi else 'truot'}), gia {gia_chon / gia_hk:.3f} "
              f"({'dat' if t_gia else 'truot'}) -> {'DAT' if (t_loi and t_gia) else 'TRUOT'}")
        print(f"HR5 hon doi chung ngau nhien: {loi_chon:+.4f} vs {rnd.mean():+.4f} -> "
              f"{'DAT' if loi_chon > rnd.mean() else 'TRUOT'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bao_truoc_20270206")
    main(ap.parse_args())
