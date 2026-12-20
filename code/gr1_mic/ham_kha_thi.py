"""Dot HAM, buoc 1: dem kha thi TRUOC khi chot truoc va TRUOC moi lan khop mo hinh.

Ba dot HO, HS, HY chon o (thuoc x serovar bo ra) theo tieu chi KHONG phu thuoc nhan khang, nen tap o
cua lan chay lai trung voi tap o cu. Tep nay dem, tren dung tap o cu cua tung dot:
  - so ca khang theo nhan cu va nhan dung, tung o va tung thuoc;
  - kieu lat nhan (khong khang -> khang, khang -> khong khang);
  - thuoc nao vuot nguong >= 5 ca khang moi o (ti le bo sot co nghia) va >= 20 ca khang moi thuoc
    (dieu kien vao tap so trung binh cua HS va HY);
  - do pho bien cua Hinh 1, theo hai nhan.
Khong khop mo hinh nao.

  /c/Python313/python.exe code/gr1_mic/ham_kha_thi.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import hah_kha_thi as HK                                 # noqa: E402

OUT = ROOT / "results/mic_nhan_dung_20270222"
CU = {"HO": ROOT / "results/mic_can_tren_20270203/ho_theo_o.csv",
      "HS": ROOT / "results/mic_doi_muc_tieu_20270207/hs_theo_o.csv",
      "HY": ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv"}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    nhan = {}
    pb = []
    for ab in sorted(set(THUOC) | set(H.CLSI)):
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        if not len(g):
            continue
        smax, rmin = H.CLSI.get(ab, (None, None))
        t, sign = g.t.values, g.sign.values
        kind = HK.kieu(sign)
        if rmin:
            cu = HK.nhan_khang(t, kind, rmin, "quy_uoc")
            moi = HK.nhan_khang(t, kind, rmin, "kiem_duyet")
        else:
            cu = moi = np.zeros(len(t), int)
        nhan[ab] = pd.DataFrame({"serovar": g.serovar.values, "cu": cu, "moi": moi,
                                 "kind": kind, "t": t})
        if rmin:
            pb.append(dict(thuoc=ab, nghien_cuu=ab in THUOC, n=len(g),
                           khang_cu=int(cu.sum()), khang_moi=int(moi.sum()),
                           pho_bien_cu=float(cu.mean()), pho_bien_moi=float(moi.mean()),
                           lat_len=int(((cu == 0) & (moi == 1)).sum()),
                           lat_xuong=int(((cu == 1) & (moi == 0)).sum()),
                           lat_len_kiem_duyet_phai=int(((cu == 0) & (moi == 1) & (kind == 2)).sum())))
    PB = pd.DataFrame(pb).set_index("thuoc")
    PB.to_csv(OUT / "kha_thi_pho_bien.csv")
    pd.set_option("display.width", 250)
    print("=== Do pho bien theo hai nhan, MOI bo gen co thuoc (co so cua Hinh 1) ===")
    print(PB.round(4).to_string())

    rows = []
    for dot, p in CU.items():
        F = pd.read_csv(p)
        for _, r in F.iterrows():
            d = nhan[r.thuoc]
            m = d.serovar == r.cham
            rows.append(dict(dot=dot, thuoc=r.thuoc, cham=r.cham, n_te=int(m.sum()),
                             n_khang_cu_tep=int(r.n_khang), khang_cu=int(d.cu[m].sum()),
                             khang_moi=int(d.moi[m].sum())))
    O = pd.DataFrame(rows)
    O["khop_tep_cu"] = O.n_khang_cu_tep == O.khang_cu
    O.to_csv(OUT / "kha_thi_theo_o.csv", index=False)
    print("\n=== Nhan cu dem lai co khop cot n_khang cua tep cu khong (tung o) ===")
    print(O.groupby("dot").khop_tep_cu.agg(["sum", "size"]).to_string())
    print("\n=== Theo dot va thuoc: so o, ca khang cu -> moi, so o du 5 ca khang cu -> moi ===")
    T = O.groupby(["dot", "thuoc"]).agg(
        o=("cham", "size"), khang_cu=("khang_cu", "sum"), khang_moi=("khang_moi", "sum"),
        o5_cu=("khang_cu", lambda s: int((s >= 5).sum())),
        o5_moi=("khang_moi", lambda s: int((s >= 5).sum())))
    T["doi"] = T.khang_moi - T.khang_cu
    T.to_csv(OUT / "kha_thi_theo_thuoc.csv")
    print(T.to_string())
    print("\n=== Tong ca khang tren tap o cua tung dot ===")
    print(O.groupby("dot")[["khang_cu", "khang_moi"]].sum().to_string())
    print("\n=== Thuoc doi nhan: o nao doi va doi bao nhieu ===")
    print(O[O.khang_cu != O.khang_moi][["dot", "thuoc", "cham", "n_te", "khang_cu",
                                        "khang_moi"]].to_string(index=False))


if __name__ == "__main__":
    main()
