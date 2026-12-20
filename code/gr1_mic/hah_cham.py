"""Dot HAH, buoc cham: tu tep du doan tho, tinh nguong, loi goi, moi con so tong hop, roi cham.

Chot truoc o results/mic_kiem_soat_rui_ro_20270221/PREREGISTRATION_HAH.md. KHONG doi sau khi chay.

Doc hah_hieu_chuan.csv, hah_thu.csv, hah_luoi.csv (va ban _kiem_duyet cho phan tich phu). Khong khop
mo hinh nao. Ma genome doc la CHUOI: doc la so thuc thi 58712.10 thanh 58712.1.

  /c/Python313/python.exe code/gr1_mic/hah_cham.py > results/mic_kiem_soat_rui_ro_20270221/cham_hah.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import binom, spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_kiem_soat_rui_ro_20270221"
TOL = 1e-12

# (ten, mo hinh, so do hieu chuan, kieu nguong, alpha)
NHANH = [("nen", "nen", "nen", "phu", 0.10),
         ("khuyen_nghi", None, None, "kn", 0.10),
         ("phu_chia_10", "chia", "chia", "phu", 0.10), ("phu_chia_05", "chia", "chia", "phu", 0.05),
         ("phu_gop_10", "gop", "gop", "phu", 0.10), ("phu_gop_05", "gop", "gop", "phu", 0.05),
         ("crc_bien_chia_10", "chia", "chia", "bien", 0.10),
         ("crc_bien_chia_05", "chia", "chia", "bien", 0.05),
         ("crc_bien_gop_10", "gop", "gop", "bien", 0.10), ("crc_bien_gop_05", "gop", "gop", "bien", 0.05),
         ("crc_lop_chia_10", "chia", "chia", "lop", 0.10), ("crc_lop_chia_05", "chia", "chia", "lop", 0.05),
         ("crc_lop_gop_10", "gop", "gop", "lop", 0.10), ("crc_lop_gop_05", "gop", "gop", "lop", 0.05)]
MO_TA = [("crc_lop_chia_015", "chia", "chia", "lop", 0.015),
         ("crc_lop_gop_015", "gop", "gop", "lop", 0.015)]
CHINH = [n[0] for n in NHANH]
BON_LON = ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "gentamicin"]
BA_LON = ["amoxicillin/clavulanic acid", "cefoxitin", "gentamicin"]


def nguong_phu(diem, a):
    """Thong ke thu tu dang numpy, y nhu bai: phan vi ceil((n+1)(1-a))/n, method higher."""
    n = len(diem)
    return float(np.quantile(diem, min(1.0, np.ceil((n + 1) * (1 - a)) / n), method="higher"))


def lam_crc(mR, n, a):
    """lambda_hat = inf{lambda : (n/(n+1)) R_hat + 1/(n+1) <= a}; tra (lambda, c)."""
    c = int(np.floor(a * (n + 1) - 1 + 1e-9))
    if c < 0:
        return 1.0, c
    if c >= len(mR):
        return 0.0, c
    return float(np.sort(mR)[::-1][c]), c


def ma_tran(col):
    return np.array([np.array(v.split(";"), dtype=float) for v in col])


def doc(duoi=""):
    meta = pd.read_csv(OUT / f"hah_luoi{duoi}.csv").set_index("thuoc")
    hc = pd.read_csv(OUT / f"hah_hieu_chuan{duoi}.csv", dtype={"genome": str, "m": str,
                                                               "diem_phu": str},
                     keep_default_na=False)
    hc["m"] = hc.m.astype(float)
    hc["diem_phu"] = pd.to_numeric(hc.diem_phu.replace("", np.nan))
    te = pd.read_csv(OUT / f"hah_thu{duoi}.csv",
                     dtype={"genome": str, "F_nen": str, "F_chia": str, "F_gop": str},
                     keep_default_na=False)
    te["chac_kn"] = te.chac_kn.astype(str) == "True"
    return meta, hc, te


def danh_gia_o(meta, hc, te, nhanh_ds):
    """Moi o nhan moi nhanh: nguong, kha thi, so goi, so bo sot, tong be rong, kiem D2."""
    rows = []
    for (ab, cham), T in te.groupby(["thuoc", "cham"], sort=True):
        s = int(meta.loc[ab, "s"])
        y = T.y.values
        F = {k: (ma_tran(T[f"F_{k}"]) if (T[f"F_{k}"] != "").all() else None)
             for k in ["nen", "chia", "gop"]}
        Hc = hc[(hc.thuoc == ab) & (hc.cham == cham)]
        for ten, mh, sd, kieu_ng, a in nhanh_ds:
            r = dict(thuoc=ab, cham=cham, nhanh=ten, alpha=a, n_te=len(T), n_te_R=int(y.sum()))
            if kieu_ng == "kn":
                goi = T.chac_kn.values
                r.update(co=True, kha_thi=True, lam=np.nan, n_hc=np.nan, n_hc_R=np.nan, c=np.nan,
                         n_goi=int(goi.sum()), n_bo_sot=int((goi & (y == 1)).sum()),
                         tong_rong=int(T.rong_kn.sum()), lech_U=0, vi_pham_hc=0)
                rows.append(r)
                continue
            Fm = F[mh]
            C = Hc[Hc.so_do == sd]
            if Fm is None or len(C) == 0:
                r.update(co=False)
                rows.append(r)
                continue
            vp = 0
            if kieu_ng == "phu":
                if sd == "gop":
                    cx = C[C.kind == 0]
                    du = cx.groupby("dong").size()
                    diem = cx[cx.dong.isin(du[du >= 10].index)].diem_phu.values
                    toi = 40
                else:
                    diem = C[C.kind == 0].diem_phu.values
                    toi = 20
                if len(diem) < toi:
                    r.update(co=False)
                    rows.append(r)
                    continue
                lam, c, kt, n, nR = nguong_phu(diem, a), np.nan, True, len(diem), np.nan
            else:
                mR = C.m.values[C.y.values == 1]
                n = len(C) if kieu_ng == "bien" else len(mR)
                nR = len(mR)
                lam, c = lam_crc(mR, n, a)
                kt = c >= 0
                # D2: rang buoc tai lambda_hat dung, va sai ngay duoi lambda_hat
                dem = int((mR > lam + TOL).sum())
                if (dem + 1) / (n + 1) > a + 1e-12 and kt:
                    vp += 1
                if kt and lam > 0:
                    dem_duoi = int((mR >= lam).sum())
                    if (dem_duoi + 1) / (n + 1) <= a + 1e-12:
                        vp += 1
            m = Fm[:, s]
            goi = m > lam + TOL
            Fprev = np.hstack([np.zeros((len(Fm), 1)), Fm[:, :-1]])
            U = (Fprev <= lam + TOL).sum(axis=1) - 1
            r.update(co=True, kha_thi=bool(kt), lam=lam, n_hc=n, n_hc_R=nR, c=c,
                     n_goi=int(goi.sum()), n_bo_sot=int((goi & (y == 1)).sum()),
                     tong_rong=int((U + 1).sum()), lech_U=int(((U <= s) != goi).sum()),
                     vi_pham_hc=vp)
            rows.append(r)
    return pd.DataFrame(rows)


def gop(D):
    nte, nR = D.n_te.sum(), D.n_te_R.sum()
    return dict(n_o=len(D), n_te=int(nte), n_te_R=int(nR), n_goi=int(D.n_goi.sum()),
                n_bo_sot=int(D.n_bo_sot.sum()),
                vme=D.n_bo_sot.sum() / nR if nR else np.nan,
                rr=D.n_bo_sot.sum() / nte if nte else np.nan,
                chac=D.n_goi.sum() / nte if nte else np.nan,
                rong=D.tong_rong.sum() / nte if nte else np.nan)


def p_nhi_thuc(k, n, a):
    return float(binom.sf(k - 1, n, a)) if n else np.nan


def f4(x):
    return "nan" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.4f}"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    pd.set_option("display.max_rows", 400)
    meta, hc, te = doc()
    R = danh_gia_o(meta, hc, te, NHANH + MO_TA)
    R.to_csv(OUT / "hah_theo_o.csv", index=False)
    o = R.set_index(["thuoc", "cham"])

    # ---------- tap o ----------
    R["co_i"] = R.co.fillna(False).astype(bool).astype(int)
    co = R[R.nhanh.isin(CHINH)].pivot_table(index=["thuoc", "cham"], columns="nhanh", values="co_i",
                                            aggfunc="first").fillna(0)
    O_tat_ca = set(co.index[(co == 1).all(axis=1)])
    tat_ca_o = set(co.index)

    def kha(ten):
        d = R[(R.nhanh == ten) & (R.co == True) & (R.kha_thi == True)]          # noqa: E712
        return set(zip(d.thuoc, d.cham))

    def tren(ten, tap, thuoc=None):
        d = R[(R.nhanh == ten) & R.set_index(["thuoc", "cham"]).index.isin(list(tap))]
        if thuoc is not None:
            d = d[d.thuoc.isin(thuoc if isinstance(thuoc, list) else [thuoc])]
        return gop(d)

    print("=== DOT HAH: kiem soat rui ro conformal cho loi rat nghiem trong ===\n")
    print(f"o co du lieu: {len(tat_ca_o)}; O_tat_ca (ca 14 nhanh deu co): {len(O_tat_ca)}")
    roi = sorted(tat_ca_o - O_tat_ca)
    for k in roi:
        thieu = co.loc[k][co.loc[k] == 0].index.tolist()
        print(f"   o roi khoi O_tat_ca: {k}  nhanh thieu: {thieu}")
    print("thuoc trong O_tat_ca:", sorted({k[0] for k in O_tat_ca}))
    print("sulfisoxazole: 0 ca khang theo nhan chinh nen khong co o nao; "
          "ciprofloxacin: 2 ca khang nen nhanh theo lop khong bao gio kha thi (can >= 9).")

    # ---------- D1: dung lai duong ong khuyen nghi ----------
    print("\n=== D1: khuyen_nghi chay lai so voi hae_theo_ca.csv (nhanh co_trong_so) ===")
    hae = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv",
                      dtype={"genome": str})
    hae = hae[hae.nhanh == "co_trong_so"]
    mg = hae.merge(te[["thuoc", "cham", "genome", "chac_kn", "y"]], on=["thuoc", "cham", "genome"],
                   how="left")
    khong_khop = int(mg.chac_kn.isna().sum())
    mg = mg[mg.chac_kn.notna()].copy()
    mg["chac_kn"] = mg.chac_kn.astype(bool)
    lech = khong_khop + int((mg.goi_chac_nhay.astype(bool) != mg.chac_kn).sum())
    lech_nhan = int((mg.khang != mg.y).sum())
    bs = int((mg.chac_kn & (mg.y == 1)).sum())
    print(f"quan sat HAE: {len(hae)}; khop duoc: {len(mg)}; "
          f"lech loi goi: {lech}; lech nhan: {lech_nhan}")
    print(f"chay lai: bo sot {bs} tren {int(mg.y.sum())} = {bs / mg.y.sum():.4f}; "
          f"dam quyet {mg.chac_kn.mean():.4f}  (HAE: 14 tren 631 = 0,0222; 0,7504)")
    D1 = lech == 0 and lech_nhan == 0
    print("D1:", "QUA" if D1 else "TRUOT -> DUNG, chan doan truoc khi doc so nao")

    # ---------- D2 ----------
    print("\n=== D2: rang buoc hieu chuan va dang thuc can tren ===")
    print(f"vi pham rang buoc (dung tai lambda_hat, sai ngay duoi): {int(R.vi_pham_hc.fillna(0).sum())}")
    print(f"lech giua (U <= s) va (F(s) > lambda): {int(R.lech_U.fillna(0).sum())} "
          f"tren {int(R[R.co == True].n_te.sum())} luot bo gen nhan nhanh")       # noqa: E712

    # ---------- bang tong tren O_tat_ca ----------
    print("\n=== BANG TONG, O_tat_ca, gop moi thuoc ===")
    base = tren("nen", O_tat_ca)
    kn = tren("khuyen_nghi", O_tat_ca)
    tong = []
    for ten in CHINH + [n[0] for n in MO_TA]:
        g = tren(ten, O_tat_ca)
        dv, dc = base["vme"] - g["vme"], base["chac"] - g["chac"]
        dvk, dck = kn["vme"] - g["vme"], kn["chac"] - g["chac"]
        g.update(nhanh=ten, tap_o="O_tat_ca",
                 ti_so_rong=g["rong"] / base["rong"], giam_vme=dv, mat_chac=dc,
                 gia=dc / dv if dv >= 0.005 else np.nan,
                 ti_so_rong_kn=g["rong"] / kn["rong"], giam_vme_kn=dvk, mat_chac_kn=dck,
                 gia_kn=dck / dvk if dvk >= 0.005 else np.nan,
                 p_vme=p_nhi_thuc(g["n_bo_sot"], g["n_te_R"], R[R.nhanh == ten].alpha.iloc[0]))
        tong.append(g)
    # nhanh theo lop tren o kha thi cua chinh no, kem nen va khuyen_nghi tren cung o
    for ten in ["crc_lop_chia_10", "crc_lop_chia_05", "crc_lop_gop_10", "crc_lop_gop_05",
                "crc_lop_chia_015", "crc_lop_gop_015"]:
        tap = kha(ten) & O_tat_ca
        g = tren(ten, tap)
        b2, k2 = tren("nen", tap), tren("khuyen_nghi", tap)
        dv, dc = b2["vme"] - g["vme"], b2["chac"] - g["chac"]
        dvk, dck = k2["vme"] - g["vme"], k2["chac"] - g["chac"]
        g.update(nhanh=ten, tap_o="O_kha_thi",
                 ti_so_rong=g["rong"] / b2["rong"], giam_vme=dv, mat_chac=dc,
                 gia=dc / dv if dv >= 0.005 else np.nan,
                 ti_so_rong_kn=g["rong"] / k2["rong"], giam_vme_kn=dvk, mat_chac_kn=dck,
                 gia_kn=dck / dvk if dvk >= 0.005 else np.nan,
                 p_vme=p_nhi_thuc(g["n_bo_sot"], g["n_te_R"], R[R.nhanh == ten].alpha.iloc[0]),
                 vme_nen=b2["vme"], chac_nen=b2["chac"], vme_kn=k2["vme"], chac_kn=k2["chac"])
        tong.append(g)
    TG = pd.DataFrame(tong)
    cot = ["nhanh", "tap_o", "n_o", "n_te", "n_te_R", "n_bo_sot", "vme", "p_vme", "rr", "chac", "rong",
           "ti_so_rong", "giam_vme", "mat_chac", "gia", "ti_so_rong_kn", "giam_vme_kn", "mat_chac_kn",
           "gia_kn", "vme_nen", "chac_nen", "vme_kn", "chac_kn"]
    TG = TG[cot]
    TG.to_csv(OUT / "hah_tong.csv", index=False)
    print(TG.round(4).to_string(index=False))

    # ---------- theo thuoc ----------
    print("\n=== THEO THUOC, O_tat_ca (va o kha thi cho nhanh theo lop) ===")
    tt = []
    for ten in CHINH + [n[0] for n in MO_TA]:
        for ab in sorted({k[0] for k in O_tat_ca}):
            g = tren(ten, O_tat_ca, ab)
            g.update(nhanh=ten, thuoc=ab, tap_o="O_tat_ca")
            tt.append(g)
            if ten.startswith("crc_lop"):
                tap = kha(ten) & O_tat_ca
                g = tren(ten, tap, ab)
                k2 = tren("khuyen_nghi", tap, ab)
                g.update(nhanh=ten, thuoc=ab, tap_o="O_kha_thi", vme_kn=k2["vme"], chac_kn=k2["chac"])
                tt.append(g)
    TT_ = pd.DataFrame(tt)
    TT_.to_csv(OUT / "hah_theo_thuoc.csv", index=False)
    for v in ["vme", "chac", "rong"]:
        print(f"\n--- {v}, O_tat_ca ---")
        print(TT_[TT_.tap_o == "O_tat_ca"].pivot(index="nhanh", columns="thuoc", values=v)
              .reindex(CHINH + [n[0] for n in MO_TA]).round(4).to_string())
    print("\n--- nhanh theo lop tren o kha thi cua no: vme / chac / so o / ca khang thu ---")
    d = TT_[TT_.tap_o == "O_kha_thi"]
    for v in ["vme", "chac", "n_o", "n_te_R", "chac_kn"]:
        print(f"[{v}]")
        print(d.pivot(index="nhanh", columns="thuoc", values=v).round(4).to_string())

    # ---------- nguong ----------
    print("\n=== NGUONG: trung vi lambda_hat (rui ro) va q (do phu) theo thuoc, tren O_tat_ca ===")
    Rt = R[R.set_index(["thuoc", "cham"]).index.isin(list(O_tat_ca))]
    print(Rt[Rt.nhanh.isin(["phu_gop_10", "phu_gop_05", "crc_lop_gop_10", "crc_lop_gop_05",
                            "phu_chia_10", "crc_lop_chia_10", "crc_lop_chia_05"])]
          .pivot_table(index="thuoc", columns="nhanh", values="lam", aggfunc="median").round(4)
          .to_string())
    print("\nso o KHONG kha thi theo thuoc (nhanh theo lop):")
    print(Rt[Rt.nhanh.str.startswith("crc_lop")].assign(kt=lambda x: ~x.kha_thi.astype(bool))
          .pivot_table(index="thuoc", columns="nhanh", values="kt", aggfunc="sum").to_string())

    # ---------- D3 ----------
    print(f"\n=== D3: vme cua nen tren O_tat_ca = {base['vme']:.4f}; phai trong 0,25 toi 0,40 -> "
          f"{'HOP LY' if 0.25 <= base['vme'] <= 0.40 else 'NGOAI KHOANG, nghi cai dat'}")

    # ---------- CHAM ----------
    print("\n=== CHAM DU DOAN ===")
    kq = {}

    # HAH1
    a1, a2 = tren("crc_bien_chia_10", O_tat_ca), tren("crc_bien_gop_10", O_tat_ca)
    kq["HAH1"] = ("dat" if a1["vme"] > 0.30 and a2["vme"] > 0.30 else "truot",
                  f"vme crc_bien_chia_10 {a1['vme']:.4f}, crc_bien_gop_10 {a2['vme']:.4f}; can ca hai > 0,30")

    # HAH2, HAH3
    for pid, ten, a in [("HAH2", "crc_lop_gop_10", 0.10), ("HAH3", "crc_lop_gop_05", 0.05)]:
        tap = kha(ten) & O_tat_ca
        g = tren(ten, tap)
        d = R[(R.nhanh == ten) & R.set_index(["thuoc", "cham"]).index.isin(list(tap))]
        so_thuoc = int(d[d.n_te_R > 0].thuoc.nunique())
        if so_thuoc < 3 or g["n_te_R"] < 100:
            kq[pid] = ("khong_phai_phep_thu", f"{so_thuoc} thuoc, {g['n_te_R']} ca khang thu")
        else:
            kq[pid] = ("dat" if g["vme"] <= a else "truot",
                       f"vme {g['vme']:.4f} ({g['n_bo_sot']} tren {g['n_te_R']}), {g['n_o']} o, "
                       f"{so_thuoc} thuoc; can <= {a}; p nhi thuc {p_nhi_thuc(g['n_bo_sot'], g['n_te_R'], a):.4f}")

    # HAH4, HAH5
    for pid, a, sfx in [("HAH4", 0.10, "10"), ("HAH5", 0.05, "05")]:
        tap = kha(f"crc_lop_chia_{sfx}") & kha(f"crc_lop_gop_{sfx}") & O_tat_ca
        gc, gg = tren(f"crc_lop_chia_{sfx}", tap), tren(f"crc_lop_gop_{sfx}", tap)
        if gc["n_te_R"] < 100:
            kq[pid] = ("khong_phai_phep_thu", f"O_ca_hai co {gc['n_te_R']} ca khang thu")
        else:
            kq[pid] = ("dat" if gc["vme"] > gg["vme"] else "truot",
                       f"O_ca_hai({a}): {gc['n_o']} o, {gc['n_te_R']} ca khang; vme chia {gc['vme']:.4f}"
                       f" ({gc['n_bo_sot']}), gop {gg['vme']:.4f} ({gg['n_bo_sot']}); dam quyet chia "
                       f"{gc['chac']:.4f}, gop {gg['chac']:.4f}")

    # HAH6
    tap6 = kha("crc_lop_gop_05") & O_tat_ca
    tinh, khac, mo = 0, 0, []
    for ab in BON_LON:
        gC = tren("crc_lop_gop_05", tap6, ab)
        gP = tren("phu_gop_10", tap6, ab)
        if gC["n_te_R"] < 20:
            mo.append(f"{ab}: khong tinh ({gC['n_te_R']} ca khang)")
            continue
        tinh += 1
        khac += int(gC["n_bo_sot"] != gP["n_bo_sot"])
        mo.append(f"{ab}: crc {gC['n_bo_sot']} / phu {gP['n_bo_sot']} tren {gC['n_te_R']}")
    if tinh < 3:
        kq["HAH6"] = ("khong_phai_phep_thu", "; ".join(mo))
    else:
        kq["HAH6"] = ("dat" if khac >= 3 else "truot", f"khac o {khac} tren {tinh} thuoc: " + "; ".join(mo))

    # HAH7
    d7 = TG[(TG.tap_o == "O_tat_ca") & TG.nhanh.isin(CHINH) & (TG.nhanh != "nen") & TG.gia.notna()]
    if len(d7) < 5:
        kq["HAH7"] = ("khong_phai_phep_thu", f"{len(d7)} nhanh co gia")
    else:
        rho, p = spearmanr(d7.ti_so_rong, d7.gia)
        kq["HAH7"] = ("dat" if rho >= 0.6 else "truot",
                      f"Spearman {rho:.3f} (p {p:.4f}) tren {len(d7)} nhanh: " +
                      ", ".join(f"{a} {b:.3f}/{c:.3f}" for a, b, c in
                                zip(d7.nhanh, d7.ti_so_rong, d7.gia)))

    # HAH8
    g8 = tren("crc_lop_gop_05", tap6, BA_LON)
    k8 = tren("khuyen_nghi", tap6, BA_LON)
    rong8 = all(tren("crc_lop_gop_05", tap6, ab)["n_o"] > 0 for ab in BA_LON)
    if not rong8 or g8["n_te"] < 1000:
        kq["HAH8"] = ("khong_phai_phep_thu", f"{g8['n_te']} bo gen")
    else:
        kq["HAH8"] = ("dat" if g8["chac"] > k8["chac"] else "truot",
                      f"dam quyet crc_lop_gop_05 {g8['chac']:.4f} so voi khuyen_nghi {k8['chac']:.4f} "
                      f"tren {g8['n_o']} o, {g8['n_te']} bo gen; vme {g8['vme']:.4f} so voi {k8['vme']:.4f}")

    # HAH9
    tap9 = kha("crc_lop_gop_10") & O_tat_ca
    g9 = tren("crc_lop_gop_10", tap9, "nalidixic acid")
    k9 = tren("khuyen_nghi", tap9, "nalidixic acid")
    if g9["n_te"] < 500:
        kq["HAH9"] = ("khong_phai_phep_thu", f"{g9['n_te']} bo gen")
    else:
        kq["HAH9"] = ("dat" if g9["chac"] < k9["chac"] else "truot",
                      f"nalidixic: dam quyet crc_lop_gop_10 {g9['chac']:.4f} so voi khuyen_nghi "
                      f"{k9['chac']:.4f} tren {g9['n_o']} o, {g9['n_te']} bo gen; vme {g9['vme']:.4f} "
                      f"so voi {k9['vme']:.4f}")

    # HAH10
    mo10, vuot, tinh10 = [], 0, 0
    for ab in sorted({k[0] for k in O_tat_ca}):
        g = tren("crc_bien_gop_05", O_tat_ca, ab)
        if g["n_te_R"] < 50:
            continue
        tinh10 += 1
        vuot += int(g["rr"] > 0.05)
        mo10.append(f"{ab}: rr {g['rr']:.4f}")
    kq["HAH10"] = (("dat" if vuot >= 1 else "truot") if tinh10 else "khong_phai_phep_thu",
                   f"{vuot} tren {tinh10} thuoc vuot 0,05: " + "; ".join(mo10))

    tin = {"HAH1": 85, "HAH2": 65, "HAH3": 55, "HAH4": 60, "HAH5": 55, "HAH6": 70, "HAH7": 60,
           "HAH8": 60, "HAH9": 70, "HAH10": 65}
    for pid in tin:
        print(f"{pid} (tin {tin[pid]}) {kq[pid][0].upper()}  {kq[pid][1]}")
    so = [p for p in tin if kq[p][0] != "khong_phai_phep_thu"]
    sai = [p for p in so if kq[p][0] == "truot"]
    print(f"\n{len(so)} phep thu that, sai {len(sai)}; du bao sai "
          f"{sum(1 - tin[p] / 100 for p in so):.2f}")
    pd.DataFrame([dict(pred_id=p, confidence=tin[p], outcome=kq[p][0], note=kq[p][1]) for p in tin]) \
        .to_csv(OUT / "hah_cham.csv", index=False)

    # ---------- D4: neu HAH2 hoac HAH3 truot ----------
    for pid, ten in [("HAH2", "crc_lop_gop_10"), ("HAH3", "crc_lop_gop_05")]:
        if kq[pid][0] != "truot":
            continue
        print(f"\n=== D4 cho {pid} ({ten}): ba o bo sot nhieu nhat ===")
        tap = kha(ten) & O_tat_ca
        d = R[(R.nhanh == ten) & R.set_index(["thuoc", "cham"]).index.isin(list(tap))]
        for _, r in d.sort_values("n_bo_sot", ascending=False).head(3).iterrows():
            T = te[(te.thuoc == r.thuoc) & (te.cham == r.cham)]
            s = int(meta.loc[r.thuoc, "s"])
            m = ma_tran(T.F_gop)[:, s]
            C = hc[(hc.thuoc == r.thuoc) & (hc.cham == r.cham) & (hc.so_do == "gop") & (hc.y == 1)]
            bo = (m > r.lam + TOL) & (T.y.values == 1)
            print(f"  {r.thuoc} / {r.cham}: bo sot {r.n_bo_sot} tren {r.n_te_R}; lambda {r.lam:.6f}; "
                  f"m lon nhat cua ca khang hieu chuan {C.m.max():.6f}; m cua ca bo sot: "
                  f"{np.round(np.sort(m[bo])[::-1], 6).tolist()}")
            print(f"     ca bo sot co m vuot moi ca khang hieu chuan: {int((m[bo] > C.m.max()).sum())}")

    # ---------- D8: neu HAH6 truot ----------
    if kq["HAH6"][0] == "truot":
        print("\n=== D8: ca bo sot cua crc_lop_gop_05 co m vuot moi ca khang hieu chuan ===")
        tong_bo, vuot_bo = 0, 0
        for (ab, cham) in sorted(tap6):
            T = te[(te.thuoc == ab) & (te.cham == cham)]
            s = int(meta.loc[ab, "s"])
            lam = float(o.loc[(ab, cham)].query("nhanh == 'crc_lop_gop_05'").lam.iloc[0])
            m = ma_tran(T.F_gop)[:, s]
            C = hc[(hc.thuoc == ab) & (hc.cham == cham) & (hc.so_do == "gop") & (hc.y == 1)]
            bo = (m > lam + TOL) & (T.y.values == 1)
            tong_bo += int(bo.sum())
            vuot_bo += int((m[bo] > C.m.max()).sum())
        print(f"   {vuot_bo} tren {tong_bo}")

    # ---------- mo ta: ca bo sot cua nhanh gop theo lop, vi tri so voi ca hieu chuan ----------
    print("\n=== MO TA: ca khang bi bo sot, m so voi m lon nhat cua ca khang hieu chuan (nhanh gop) ===")
    for ten in ["phu_gop_10", "crc_lop_gop_10", "crc_lop_gop_05"]:
        tap = (kha(ten) if ten.startswith("crc") else O_tat_ca) & O_tat_ca
        tong_bo, vuot_bo = 0, 0
        for (ab, cham) in sorted(tap):
            T = te[(te.thuoc == ab) & (te.cham == cham)]
            s = int(meta.loc[ab, "s"])
            lam = float(o.loc[(ab, cham)].query("nhanh == @ten").lam.iloc[0])
            m = ma_tran(T.F_gop)[:, s]
            C = hc[(hc.thuoc == ab) & (hc.cham == cham) & (hc.so_do == "gop") & (hc.y == 1)]
            bo = (m > lam + TOL) & (T.y.values == 1)
            tong_bo += int(bo.sum())
            vuot_bo += int((m[bo] > C.m.max()).sum()) if len(C) else int(bo.sum())
        print(f"   {ten}: {tong_bo} ca bo sot, {vuot_bo} co m vuot moi ca khang hieu chuan")

    # ---------- THEM SAU KHI CO KET QUA (19:30 ngay 14/12/2026), mo ta, khong cham ----------
    print("\n=== THEM SAU KET QUA 1: chan doan D3 ===")
    dn = TT_[(TT_.nhanh == "nen") & (TT_.tap_o == "O_tat_ca")].set_index("thuoc")
    tb = float(dn[dn.n_te_R >= 5].vme.mean())
    print(f"D3 bao vi so sanh hai cach gop khac nhau. 0,3308 (HY) va 0,323 (HS) la TRUNG BINH ti le "
          f"theo thuoc (cham_hy.py: B.bo_sot_00.mean(); cham_hs.py: du.bo_sot_A.mean()), con D3 cua "
          f"dot nay gop theo bo gen. Cung cach gop voi HY/HS (trung binh nam thuoc co tu 5 ca khang): "
          f"nen = {tb:.4f}, trong 0,25 toi 0,40. Gop theo bo gen: {base['vme']:.4f}.")
    print(dn[["n_te_R", "n_bo_sot", "vme"]].round(4).to_string())

    print("\n=== THEM SAU KET QUA 2: rui ro tren tap hieu chuan tai lambda_hat so voi tren tap thu ===")
    rows_ht = []
    for ten in ["crc_lop_chia_10", "crc_lop_chia_05", "crc_lop_gop_10", "crc_lop_gop_05"]:
        sd = "gop" if "_gop_" in ten else "chia"
        for ab in sorted({k[0] for k in O_tat_ca}):
            tap = [k for k in (kha(ten) & O_tat_ca) if k[0] == ab]
            if not tap:
                continue
            bo_hc = n_hc = 0
            for (x, cham) in tap:
                lam = float(o.loc[(x, cham)].query("nhanh == @ten").lam.iloc[0])
                C = hc[(hc.thuoc == x) & (hc.cham == cham) & (hc.so_do == sd) & (hc.y == 1)]
                bo_hc += int((C.m.values > lam + TOL).sum())
                n_hc += len(C)
            g = tren(ten, set(tap))
            rows_ht.append(dict(nhanh=ten, thuoc=ab, n_o=len(tap), vme_hieu_chuan=bo_hc / n_hc,
                                vme_thu=g["vme"], n_te_R=g["n_te_R"]))
    HT = pd.DataFrame(rows_ht)
    HT.to_csv(OUT / "hah_hieu_chuan_so_thu.csv", index=False)
    print(HT.round(4).to_string(index=False))

    print("\n=== THEM SAU KET QUA 3: theo serovar giu lai, cefoxitin va gentamicin ===")
    for ab in ["cefoxitin", "gentamicin"]:
        d = R[(R.thuoc == ab) & R.nhanh.isin(["khuyen_nghi", "phu_gop_10", "crc_lop_gop_10",
                                              "crc_lop_gop_05"])]
        print(f"--- {ab}: so ca khang thu, bo sot theo nhanh, lambda ---")
        print(d.pivot(index="cham", columns="nhanh", values="n_bo_sot")
              .join(d[d.nhanh == "crc_lop_gop_05"].set_index("cham")[["n_te_R", "n_hc_R"]])
              .join(d[d.nhanh == "crc_lop_gop_05"].set_index("cham").lam.rename("lam_05"))
              .join(d[d.nhanh == "phu_gop_10"].set_index("cham").lam.rename("q_phu_10"))
              .round(4).to_string())

    # ---------- phan tich phu: nhan ton trong kiem duyet ----------
    if (OUT / "hah_thu_kiem_duyet.csv").exists():
        print("\n=== PHAN TICH PHU, MO TA: nhan ton trong kiem duyet (cefoxitin, sulfisoxazole) ===")
        meta2, hc2, te2 = doc("_kiem_duyet")
        R2 = danh_gia_o(meta2, hc2, te2, NHANH + MO_TA)
        R2.to_csv(OUT / "hah_theo_o_kiem_duyet.csv", index=False)
        R2["co_i"] = R2.co.fillna(False).astype(bool).astype(int)
        co2 = R2[R2.nhanh.isin(CHINH)].pivot_table(index=["thuoc", "cham"], columns="nhanh",
                                                   values="co_i", aggfunc="first").fillna(0)
        O2 = set(co2.index[(co2 == 1).all(axis=1)])
        rows2 = []
        for ab in sorted({k[0] for k in O2}):
            for ten in CHINH + [n[0] for n in MO_TA]:
                d = R2[(R2.nhanh == ten) & (R2.thuoc == ab)
                       & R2.set_index(["thuoc", "cham"]).index.isin(list(O2))]
                g = gop(d)
                dk = d[d.kha_thi == True]                                      # noqa: E712
                gk = gop(dk) if ten.startswith("crc_lop") else g
                g.update(thuoc=ab, nhanh=ten, n_o_kha_thi=len(dk), vme_kha_thi=gk["vme"],
                         chac_kha_thi=gk["chac"], n_te_R_kha_thi=gk["n_te_R"])
                rows2.append(g)
        P2 = pd.DataFrame(rows2)
        P2.to_csv(OUT / "hah_phu_kiem_duyet.csv", index=False)
        print(f"o co ca 14 nhanh: {len(O2)}")
        print(P2[["thuoc", "nhanh", "n_o", "n_te", "n_te_R", "n_bo_sot", "vme", "chac", "rong",
                  "n_o_kha_thi", "n_te_R_kha_thi", "vme_kha_thi", "chac_kha_thi"]]
              .round(4).to_string(index=False))


if __name__ == "__main__":
    main()
