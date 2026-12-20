"""Dot HAH, buoc 0: dem kha thi DUNG dai luong ma du doan noi toi, TRUOC khi chot truoc.

Dai luong: so bo gen THAT SU KHANG nam trong tap hieu chuan, theo tung thuoc va tung serovar giu lai,
duoi dung hai cach dung tap hieu chuan se chay (chia doi chuan va gop cheo dong), va duoi hai dinh
nghia nhan khang:
  quy_uoc     t >= log2(R), dung y nhu moi dot truoc (HAE, HS, HQ...). Nhan chinh.
  kiem_duyet  ton trong kiem duyet: ghi "> v" thi MIC that >= 2v, nen khang khi t + 1 >= log2(R).

Khong khop mo hinh nao, khong nhin ket qua nao. Chi dem.

  /c/Python313/python.exe code/gr1_mic/hah_kha_thi.py
"""
from pathlib import Path
import hashlib
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import chay_hi as I                                      # noqa: E402

OUT = ROOT / "results/mic_kiem_soat_rui_ro_20270221"


def kieu(sign):
    sign = np.asarray(sign, dtype=object)
    return np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))


def nhan_khang(t, kind, rmin, dinh_nghia):
    r = np.log2(rmin)
    if dinh_nghia == "quy_uoc":
        return (t >= r).astype(int)
    return np.where(kind == 2, t + 1.0 >= r, np.where(kind == 1, False, t >= r)).astype(int)


def chia_doi(ab, cham, itr):
    """Tap hieu chuan chia doi chuan: max(40, 25%) cua MOI bo gen huan luyen, hat MD5."""
    rng = np.random.default_rng(int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
    k = max(40, int(0.25 * len(itr)))
    if k >= len(itr) - 80:
        return None, None
    ihc = rng.choice(itr, size=k, replace=False)
    return ihc, np.setdiff1d(itr, ihc)


def du_lieu():
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    thuoc = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    return lab, X, [a for a in H.CLSI if a in thuoc]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    lab, X, THUOC = du_lieu()
    print("bay thuoc cua bai co diem gay CLSI:", THUOC)
    o = []
    for ab in THUOC:
        sm, rm = H.CLSI[ab]
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        t, kind = g.t.values, kieu(g.sign.values)
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        sero = g.serovar.values
        for dn in ["quy_uoc", "kiem_duyet"]:
            y = nhan_khang(t, kind, rm, dn)
            for cham in sorted(set(sero)):
                te = sero == cham
                itr = np.flatnonzero(~te)
                r = dict(thuoc=ab, nhan=dn, cham=cham, n_te=int(te.sum()), n_te_R=int(y[te].sum()),
                         n_R_tong=int(y.sum()), o_hop_le=True)
                if te.sum() < 20 or len(itr) < 120 or len(np.unique(y[itr])) < 2:
                    r["o_hop_le"] = False
                    o.append(r)
                    continue
                ihc, ipt = chia_doi(ab, cham, itr)
                if ihc is not None and len(ipt) >= 80 and len(np.unique(j[ipt])) >= 2 \
                        and len(np.unique(y[ipt])) == 2:
                    r.update(chia_hc=len(ihc), chia_hc_R=int(y[ihc].sum()),
                             chia_hc_cx=int((kind[ihc] == 0).sum()))
                n_all = n_R = n_cx = nd = 0
                for tt in sorted(set(sero) - {cham}):
                    ihc_t = np.flatnonzero(sero == tt)
                    ipt_t = np.flatnonzero((sero != cham) & (sero != tt))
                    if len(ihc_t) < 10 or len(ipt_t) < 80 or len(np.unique(j[ipt_t])) < 2:
                        continue
                    nd += 1
                    n_all += len(ihc_t)
                    n_R += int(y[ihc_t].sum())
                    if (kind[ihc_t] == 0).sum() >= 10:
                        n_cx += int((kind[ihc_t] == 0).sum())
                r.update(gop_dong=nd, gop_hc=n_all, gop_hc_R=n_R, gop_hc_cx=n_cx)
                o.append(r)
    D = pd.DataFrame(o)
    D.to_csv(OUT / "kha_thi_hah.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    for dn in ["quy_uoc", "kiem_duyet"]:
        d = D[(D.nhan == dn)]
        print(f"\n=== nhan {dn}: so ca khang tong theo thuoc ===")
        print(d.groupby("thuoc").n_R_tong.first().to_string())
        dh = d[d.o_hop_le]
        print(f"\n--- nhan {dn}: ca khang trong tap hieu chuan, CHIA DOI (hang thuoc, cot serovar) ---")
        print(dh.pivot(index="thuoc", columns="cham", values="chia_hc_R").to_string())
        print(f"\n--- nhan {dn}: ca khang trong tap hieu chuan, GOP CHEO DONG ---")
        print(dh.pivot(index="thuoc", columns="cham", values="gop_hc_R").to_string())
        print(f"\n--- nhan {dn}: ca khang trong serovar GIU LAI (tap thu) ---")
        print(dh.pivot(index="thuoc", columns="cham", values="n_te_R").to_string())
        for a, nmin in [(0.05, 19), (0.10, 9)]:
            for sch in ["chia_hc_R", "gop_hc_R"]:
                ok = dh[sch].fillna(-1) >= nmin
                print(f"   alpha {a}: o kha thi theo lop ({sch} >= {nmin}): {int(ok.sum())} tren "
                      f"{len(dh)} o hop le; ca khang thu trong o kha thi: "
                      f"{int(dh.loc[ok, 'n_te_R'].sum())}")
    print(f"\nda ghi {OUT / 'kha_thi_hah.csv'}")


if __name__ == "__main__":
    main()
