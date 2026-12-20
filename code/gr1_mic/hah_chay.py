"""Dot HAH: kiem soat rui ro conformal (Angelopoulos, Bates, Fisch, Lei, Schuster, ICLR 2024) cho LOI
RAT NGHIEM TRONG: mot bo gen that su khang ma bi goi chac nhay.

Chot truoc o results/mic_kiem_soat_rui_ro_20270221/PREREGISTRATION_HAH.md. KHONG doi sau khi chay.

Tep nay CHI khop mo hinh va ghi du doan tho: ham phan phoi tich luy cua tung bo gen thu duoi ba mo
hinh (nen khong trong so, chia doi co trong so, gop cheo dong co trong so), khoi m = F(s) va diem do
phu F(j-1) cua tung bo gen hieu chuan, va can tren cua duong ong khuyen nghi. Moi nguong, moi loi goi
va moi con so tong hop tinh o hah_cham.py, de verify_hah.py tinh lai doc lap duoc tu tep.

Luu so thuc bang 17 chu so co nghia, tuc khong mat gi, de tinh lai cho ket qua y het.

  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/hah_chay.py --nhan quy_uoc
  OMP_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/hah_chay.py --nhan kiem_duyet \
      --thuoc cefoxitin sulfisoxazole
"""
from pathlib import Path
import argparse
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402
import chay_ho as O                                      # noqa: E402
import mo_hinh_thu_tu as TT                              # noqa: E402
import mo_hinh_thu_tu_w as TW                            # noqa: E402
from hah_kha_thi import chia_doi, du_lieu, kieu, nhan_khang   # noqa: E402

OUT = ROOT / "results/mic_kiem_soat_rui_ro_20270221"


def chuoi(C):
    return [";".join(f"{v:.17g}" for v in r) for r in C]


def khop_w(X, j, kind, K, y):
    """Mo hinh nen cua dot: hop ly nhan trong so can bang lop, trong so tinh BEN TRONG tap khop."""
    return TW.fit_w(X, j, kind, K, lam=1.0, w=TW.trong_so_can_bang(y))


def mot_thuoc(ab, g, X, nhan, hc_rows, te_rows):
    sm, rm = H.CLSI[ab]
    Xg = X.loc[g.genome_id].values
    t, sign = g.t.values, g.sign.values
    kind = kieu(sign)
    y = nhan_khang(t, kind, rm, nhan)
    lv = I.luoi(t, kind)
    K = len(lv)
    j = np.searchsorted(lv, t)
    s = int(np.searchsorted(lv, np.log2(sm), side="right") - 1)   # muc lon nhat <= diem gay S
    sero = g.serovar.values
    gid = g.genome_id.values
    so_o = 0

    def ghi_hc(cham, so_do, idx, P):
        C = np.cumsum(P, axis=1)
        dp = O.khoi_duoi(P, j[idx])
        for k, i in enumerate(idx):
            hc_rows.append(dict(thuoc=ab, nhan=nhan, cham=cham, so_do=so_do, genome=gid[i],
                                dong=sero[i], y=int(y[i]), kind=int(kind[i]), j=int(j[i]),
                                m=f"{C[k, s]:.17g}",
                                diem_phu=f"{dp[k]:.17g}" if kind[i] == 0 else ""))

    for cham in sorted(set(sero)):
        te = sero == cham
        itr, ite = np.flatnonzero(~te), np.flatnonzero(te)
        if te.sum() < 20 or len(itr) < 120 or len(np.unique(y[itr])) < 2:
            continue
        so_o += 1
        # --- duong ong khuyen nghi cua bai, nguyen ban, y nhu dot HAE ---
        bo = BD.BoDuDoanMIC(alpha=0.10, can_bang=True, cheo_dong=True, trong_so=True)
        bo.fit(Xg[itr], t[itr], sign[itr], sero[itr], khang=y[itr])
        U_kn = bo.can_tren(Xg[ite])
        muc_kn = bo.muc_[U_kn]
        chac_kn = muc_kn <= np.log2(float(sm))
        rong_kn = np.searchsorted(lv, muc_kn + 1e-9, side="right")    # so muc luoi toan thuoc <= can
        # --- chia doi chuan, tren MOI bo gen huan luyen ---
        F_nen = F_chia = F_gop = [""] * len(ite)
        ihc, ipt = chia_doi(ab, cham, itr)
        if ihc is not None and len(ipt) >= 80 and len(np.unique(j[ipt])) >= 2 \
                and len(np.unique(y[ipt])) == 2:
            th, be = khop_w(Xg[ipt], j[ipt], kind[ipt], K, y[ipt])
            _, _, Ph = TT.predict_grid(th, be, Xg[ihc], lv)
            _, _, Pt = TT.predict_grid(th, be, Xg[ite], lv)
            ghi_hc(cham, "chia", ihc, Ph)
            F_chia = chuoi(np.cumsum(Pt, axis=1))
            th0, be0 = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
            _, _, Ph0 = TT.predict_grid(th0, be0, Xg[ihc], lv)
            _, _, Pt0 = TT.predict_grid(th0, be0, Xg[ite], lv)
            ghi_hc(cham, "nen", ihc, Ph0)
            F_nen = chuoi(np.cumsum(Pt0, axis=1))
        # --- gop cheo dong: moi dong huan luyen cham bang mo hinh khong thay no ---
        nd = 0
        for tt in sorted(set(sero) - {cham}):
            ihc_t = np.flatnonzero(sero == tt)
            ipt_t = np.flatnonzero((sero != cham) & (sero != tt))
            if len(ihc_t) < 10 or len(ipt_t) < 80 or len(np.unique(j[ipt_t])) < 2:
                continue
            th, be = khop_w(Xg[ipt_t], j[ipt_t], kind[ipt_t], K, y[ipt_t])
            _, _, Ph = TT.predict_grid(th, be, Xg[ihc_t], lv)
            ghi_hc(cham, "gop", ihc_t, Ph)
            nd += 1
        if nd:
            th, be = khop_w(Xg[itr], j[itr], kind[itr], K, y[itr])
            _, _, Pt = TT.predict_grid(th, be, Xg[ite], lv)
            F_gop = chuoi(np.cumsum(Pt, axis=1))
        for k, i in enumerate(ite):
            te_rows.append(dict(thuoc=ab, nhan=nhan, cham=cham, genome=gid[i], y=int(y[i]),
                                kind=int(kind[i]), t=float(t[i]), j=int(j[i]),
                                F_nen=F_nen[k], F_chia=F_chia[k], F_gop=F_gop[k],
                                muc_kn=float(muc_kn[k]), rong_kn=int(rong_kn[k]),
                                chac_kn=bool(chac_kn[k])))
    return dict(thuoc=ab, nhan=nhan, luoi=";".join(f"{v:g}" for v in lv), K=K, s=s,
                smax=sm, rmin=rm, so_o=so_o, n=len(g), n_khang=int(y.sum()))


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    lab, X, THUOC = du_lieu()
    chon = args.thuoc if args.thuoc else THUOC
    hc_rows, te_rows, meta = [], [], []
    t_all = time.time()
    for ab in THUOC:
        if ab not in chon:
            continue
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        t0 = time.time()
        mt = mot_thuoc(ab, g, X, args.nhan, hc_rows, te_rows)
        meta.append(mt)
        print(f"  {ab[:28]:28s} {mt['so_o']} o  ({time.time() - t0:.0f}s)", flush=True)
    duoi = "" if args.nhan == "quy_uoc" else "_kiem_duyet"
    pd.DataFrame(hc_rows).to_csv(OUT / f"hah_hieu_chuan{duoi}.csv", index=False)
    pd.DataFrame(te_rows).to_csv(OUT / f"hah_thu{duoi}.csv", index=False)
    pd.DataFrame(meta).to_csv(OUT / f"hah_luoi{duoi}.csv", index=False)
    print(f"\nda ghi {len(te_rows)} dong thu, {len(hc_rows)} dong hieu chuan "
          f"({time.time() - t_all:.0f}s)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nhan", default="quy_uoc", choices=["quy_uoc", "kiem_duyet"])
    ap.add_argument("--thuoc", nargs="*", default=None)
    main(ap.parse_args())
