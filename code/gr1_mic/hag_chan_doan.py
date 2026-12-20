"""Dot HAG, chan doan HAU NGHIEM (khong chot truoc, khong cham): vi sao dam quyet cua R roi o serovar moi.

Sau khi cham, thay phan lon phan roi dam quyet o Typhimurium nam o ciprofloxacin (R goi chac nhay 14
tren 864, S 860), khong phai o cefoxitin nhu em viet luc dau. De noi dung nguyen nhan, tat TUNG manh
mot: trong so ti so mat do (trong_so) va trong so lop (can_bang), tren dung tap huan luyen, dac trung,
lo test va dinh nghia cua lan chay chinh. Khong doi ket cuc nao da cham.

  /c/Python313/python.exe code/gr1_mic/hag_chan_doan.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402
import hag_chay as C                                     # noqa: E402

OUT = C.OUT


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    lab, _ = C.huan_luyen(None)
    giu = pd.read_csv(OUT / "hag_thuoc_giu.csv")
    F = pd.read_csv(OUT / f"hag_dac_trung_{giu.cach.iloc[0]}.csv",
                    dtype={"genome_id": str}).set_index("genome_id")
    M = pd.read_csv(OUT / "hag_mic_sach.csv", dtype={"genome_id": str, "sign": str})
    for c in ["trong_cohort_raw", "trung_biosample", "serovar_tam"]:
        M[c] = M[c].astype(str) == "True"
    M = M[~M.trong_cohort_raw & ~M.trung_biosample & ~M.serovar_tam & M.nhom.isin(C.MOI)]
    rows = []
    phu_rows = []
    for ab in list(giu[giu.giu].thuoc):
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xtr = F.loc[g.genome_id].values.astype(float)
        co = ab in H.CLSI
        khang = (g.t.values >= np.log2(H.CLSI[ab][1])).astype(int) if co else None
        smax = H.CLSI[ab][0] if co else None
        for ten, cb, ts in [("R_day_du", True, True), ("R_tat_trong_so", True, False),
                            ("R_tat_can_bang", False, True)]:
            m = BD.BoDuDoanMIC(alpha=0.10, can_bang=cb, cheo_dong=True, trong_so=ts)
            m.fit(Xtr, g.t.values, g.sign.values, g.serovar.values, khang=khang)
            for nh, d in M[M.antibiotic == ab].groupby("nhom"):
                Xte = F.loc[d.genome_id].values.astype(float)
                kind = C.kieu(d.sign.fillna("=").values)
                cx = kind == 0
                if cx.sum() >= 20:
                    K = len(m.muc_)
                    jt = np.clip(np.searchsorted(m.muc_, d.t.values[cx], side="left"), 0, K - 1)
                    tap = m.tap_du_doan(Xte[cx])
                    phu_rows.append(dict(thuoc=ab, nhom=nh, bien_the=ten, n_te=int(cx.sum()),
                                         phu=float(tap[np.arange(int(cx.sum())), jt].mean()),
                                         rong=float(tap.sum(axis=1).mean())))
                if not co:
                    continue
                U = m.can_tren(Xte)
                chac = m.muc_[U] <= np.log2(smax)
                y = d.t.values >= np.log2(H.CLSI[ab][1])
                rows.append(dict(thuoc=ab, nhom=nh, bien_the=ten, n=len(d), n_khang=int(y.sum()),
                                 so_chac=int(chac.sum()), bo_sot_so=int((chac & y).sum()),
                                 dinh_luoi=int((U == len(m.muc_) - 1).sum())))
        print(f"  {ab}", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "hag_chan_doan.csv", index=False)
    Q = pd.DataFrame(phu_rows)
    Q.to_csv(OUT / "hag_chan_doan_phu.csv", index=False)
    print("\n=== do phu hai phia, trung binh theo o (o moi du dk, chin thuoc) ===")
    print(Q.groupby("bien_the").agg(o=("phu", "size"), phu=("phu", "mean"), rong=("rong", "mean"))
          .round(4).to_string())
    s = R.groupby(["bien_the"])[["n", "so_chac", "bo_sot_so", "n_khang"]].sum()
    s["dam_quyet"] = s.so_chac / s.n
    s["bo_sot"] = s.bo_sot_so / s.n_khang
    print("\n=== moi nhom moi, bay thuoc co nguong ===")
    print(s.round(4).to_string())
    t = R[R.nhom == "Typhimurium"].pivot(index="thuoc", columns="bien_the", values="so_chac")
    t["n"] = R[(R.nhom == "Typhimurium") & (R.bien_the == "R_day_du")].set_index("thuoc").n
    print("\n=== Typhimurium: so loi goi chac nhay theo bien the ===")
    print(t.to_string())
    c = R[R.thuoc == "ciprofloxacin"].pivot(index="nhom", columns="bien_the", values="so_chac")
    print("\n=== ciprofloxacin: so loi goi chac nhay theo nhom ===")
    print(c.to_string())


if __name__ == "__main__":
    main()
