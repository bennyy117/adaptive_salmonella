"""Kiem doc lap dot HAH. In TAT CA KHOP khi moi con so bao cao deu tinh lai duoc.

Doc lap voi hah_cham.py o cho:
  - lambda_hat tim bang QUET VET CAN qua moi ung vien (moi m hieu chuan, 0 va 1), kiem truc tiep bat
    dang thuc (n/(n+1)) R_hat + 1/(n+1) <= alpha, khong dung cong thuc dong;
  - nguong do phu tinh bang thong ke thu tu viet tay (chi so ceil(q (n-1)) tren mang da sap), khong
    goi numpy.quantile;
  - loi goi va be rong tinh lai tu ham phan phoi tich luy luu trong tep;
  - moi con so tong hop tinh lai tu tung bo gen roi so voi hah_theo_o.csv, hah_tong.csv,
    hah_theo_thuoc.csv, hah_cham.csv va cac con so trich trong SUMMARY_VI.md;
  - khop lai hai mo hinh tu dau cho hai o de kiem chinh du doan tho;
  - dem lai tap hieu chuan so voi phep dem kha thi.

  /c/Python313/python.exe results/mic_kiem_soat_rui_ro_20270221/verify_hah.py
"""
from pathlib import Path
import hashlib
import math
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
TOL = 1e-12
LOI = []


def kiem(ten, a, b, tol=1e-9):
    ok = (isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b)) or \
         (a == b if isinstance(a, (str, bool, np.bool_)) or isinstance(b, (str, bool, np.bool_))
          else abs(float(a) - float(b)) <= tol)
    if not ok:
        LOI.append(f"{ten}: tinh lai {a} != bao cao {b}")
    return ok


def ma(col):
    return np.array([[float(x) for x in v.split(";")] for v in col])


def lam_quet(mR, n, a):
    """Quet vet can: lambda nho nhat trong {0, 1, moi m} thoa bat dang thuc; khong co thi 1."""
    ung = np.unique(np.concatenate([[0.0, 1.0], mR]))
    for lam in ung:                                     # tang dan
        dem = int(np.sum(mR > lam + TOL))
        if (n / (n + 1)) * (dem / n if n else 0.0) + 1.0 / (n + 1) <= a + 1e-12:
            return float(lam)
    return 1.0


def q_tay(diem, a):
    d = np.sort(np.asarray(diem, dtype=float))
    n = len(d)
    ql = min(1.0, math.ceil((n + 1) * (1 - a)) / n)
    return float(d[int(math.ceil(ql * (n - 1)))])


NHANH = {"nen": ("nen", "nen", "phu", 0.10),
         "phu_chia_10": ("chia", "chia", "phu", 0.10), "phu_chia_05": ("chia", "chia", "phu", 0.05),
         "phu_gop_10": ("gop", "gop", "phu", 0.10), "phu_gop_05": ("gop", "gop", "phu", 0.05),
         "crc_bien_chia_10": ("chia", "chia", "bien", 0.10),
         "crc_bien_chia_05": ("chia", "chia", "bien", 0.05),
         "crc_bien_gop_10": ("gop", "gop", "bien", 0.10), "crc_bien_gop_05": ("gop", "gop", "bien", 0.05),
         "crc_lop_chia_10": ("chia", "chia", "lop", 0.10), "crc_lop_chia_05": ("chia", "chia", "lop", 0.05),
         "crc_lop_gop_10": ("gop", "gop", "lop", 0.10), "crc_lop_gop_05": ("gop", "gop", "lop", 0.05),
         "crc_lop_chia_015": ("chia", "chia", "lop", 0.015),
         "crc_lop_gop_015": ("gop", "gop", "lop", 0.015)}
CHINH14 = ["nen", "khuyen_nghi", "phu_chia_10", "phu_chia_05", "phu_gop_10", "phu_gop_05",
           "crc_bien_chia_10", "crc_bien_chia_05", "crc_bien_gop_10", "crc_bien_gop_05",
           "crc_lop_chia_10", "crc_lop_chia_05", "crc_lop_gop_10", "crc_lop_gop_05"]


def tinh_lai(duoi=""):
    meta = pd.read_csv(HERE / f"hah_luoi{duoi}.csv").set_index("thuoc")
    hc = pd.read_csv(HERE / f"hah_hieu_chuan{duoi}.csv", dtype=str, keep_default_na=False)
    te = pd.read_csv(HERE / f"hah_thu{duoi}.csv", dtype=str, keep_default_na=False)
    for c in ["y", "kind", "j"]:
        hc[c] = hc[c].astype(int)
        te[c] = te[c].astype(int)
    hc["m"] = hc.m.astype(float)
    te["rong_kn"] = te.rong_kn.astype(int)
    te["kn"] = te.chac_kn == "True"
    rec = {}                                            # (thuoc, cham, nhanh) -> dict
    for (ab, cham), T in te.groupby(["thuoc", "cham"]):
        s = int(meta.loc[ab, "s"])
        y = T.y.values
        rec[(ab, cham, "khuyen_nghi")] = dict(n_te=len(T), n_te_R=int(y.sum()), n_goi=int(T.kn.sum()),
                                              n_bo_sot=int((T.kn.values & (y == 1)).sum()),
                                              tong_rong=int(T.rong_kn.sum()), lam=np.nan, co=True,
                                              kha_thi=True)
        Hc = hc[(hc.thuoc == ab) & (hc.cham == cham)]
        for ten, (mh, sd, kieu, a) in NHANH.items():
            col = T[f"F_{mh}"]
            C = Hc[Hc.so_do == sd]
            if (col == "").any() or len(C) == 0:
                rec[(ab, cham, ten)] = dict(co=False)
                continue
            if kieu == "phu":
                cx = C[C.kind == 0]
                if sd == "gop":
                    dem = cx.dong.value_counts()
                    cx = cx[cx.dong.isin(dem[dem >= 10].index)]
                if len(cx) < (40 if sd == "gop" else 20):
                    rec[(ab, cham, ten)] = dict(co=False)
                    continue
                lam, kt = q_tay(cx.diem_phu.astype(float).values, a), True
                nR, c = np.nan, np.nan
            else:
                mR = C.m.values[C.y.values == 1]
                n = len(C) if kieu == "bien" else len(mR)
                lam = lam_quet(mR, n, a)
                kt = (1.0 / (n + 1)) <= a + 1e-12
                nR, c = len(mR), math.floor(a * (n + 1) - 1 + 1e-9)
            F = ma(col)
            K = F.shape[1]
            # can tren theo dinh nghia: muc L lon nhat voi F(L-1) <= lam
            U = np.array([max(L for L in range(K) if (F[i, L - 1] if L else 0.0) <= lam + TOL)
                          for i in range(len(F))])
            goi = U <= s
            rec[(ab, cham, ten)] = dict(n_te=len(T), n_te_R=int(y.sum()), n_goi=int(goi.sum()),
                                        n_bo_sot=int((goi & (y == 1)).sum()),
                                        tong_rong=int((U + 1).sum()), lam=lam, co=True, kha_thi=kt,
                                        n_hc_R=nR, c=c)
    return meta, hc, te, rec


def gop(rec, keys):
    d = [rec[k] for k in keys]
    nte = sum(x["n_te"] for x in d)
    nR = sum(x["n_te_R"] for x in d)
    bo = sum(x["n_bo_sot"] for x in d)
    goi = sum(x["n_goi"] for x in d)
    rong = sum(x["tong_rong"] for x in d)
    return dict(n_o=len(d), n_te=nte, n_te_R=nR, n_bo_sot=bo, n_goi=goi,
                vme=bo / nR if nR else np.nan, rr=bo / nte if nte else np.nan,
                chac=goi / nte if nte else np.nan, rong=rong / nte if nte else np.nan)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    meta, hc, te, rec = tinh_lai()
    o_ds = sorted({(k[0], k[1]) for k in rec})
    O = [c for c in o_ds if all(rec[(c[0], c[1], n)]["co"] for n in CHINH14)]
    print(f"o: {len(o_ds)}, O_tat_ca: {len(O)}")

    # --- 1. tung o, tung nhanh, so voi hah_theo_o.csv ---
    R = pd.read_csv(HERE / "hah_theo_o.csv")
    for _, r in R.iterrows():
        x = rec[(r.thuoc, r.cham, r.nhanh)]
        kiem(f"co {r.thuoc}/{r.cham}/{r.nhanh}", bool(x["co"]), bool(r.co))
        if not x["co"]:
            continue
        for c in ["n_te", "n_te_R", "n_goi", "n_bo_sot", "tong_rong"]:
            kiem(f"{c} {r.thuoc}/{r.cham}/{r.nhanh}", x[c], r[c], 0)
        if r.nhanh != "khuyen_nghi":
            kiem(f"lam {r.thuoc}/{r.cham}/{r.nhanh}", x["lam"], float(r.lam), 1e-15)
            kiem(f"kha_thi {r.thuoc}/{r.cham}/{r.nhanh}", bool(x["kha_thi"]), str(r.kha_thi) == "True")
    print(f"1. tung o: {len(R)} dong da so")

    def kha(ten):
        return [c for c in O if rec[(c[0], c[1], ten)]["kha_thi"]]

    # --- 2. bang tong ---
    TG = pd.read_csv(HERE / "hah_tong.csv")
    base, kn = gop(rec, [(a, b, "nen") for a, b in O]), gop(rec, [(a, b, "khuyen_nghi") for a, b in O])
    for _, r in TG.iterrows():
        tap = O if r.tap_o == "O_tat_ca" else kha(r.nhanh)
        g = gop(rec, [(a, b, r.nhanh) for a, b in tap])
        b2 = gop(rec, [(a, b, "nen") for a, b in tap])
        k2 = gop(rec, [(a, b, "khuyen_nghi") for a, b in tap])
        dv, dc = b2["vme"] - g["vme"], b2["chac"] - g["chac"]
        dvk, dck = k2["vme"] - g["vme"], k2["chac"] - g["chac"]
        vals = dict(n_o=g["n_o"], n_te=g["n_te"], n_te_R=g["n_te_R"], n_bo_sot=g["n_bo_sot"],
                    vme=g["vme"], rr=g["rr"], chac=g["chac"], rong=g["rong"],
                    ti_so_rong=g["rong"] / b2["rong"], giam_vme=dv, mat_chac=dc,
                    gia=dc / dv if dv >= 0.005 else np.nan, ti_so_rong_kn=g["rong"] / k2["rong"],
                    giam_vme_kn=dvk, mat_chac_kn=dck, gia_kn=dck / dvk if dvk >= 0.005 else np.nan)
        for c, v in vals.items():
            kiem(f"tong {r.nhanh}/{r.tap_o}/{c}", float(v), float(r[c]))
    print(f"2. bang tong: {len(TG)} dong da so")

    # --- 3. theo thuoc ---
    TT_ = pd.read_csv(HERE / "hah_theo_thuoc.csv")
    for _, r in TT_.iterrows():
        tap = O if r.tap_o == "O_tat_ca" else kha(r.nhanh)
        tap = [c for c in tap if c[0] == r.thuoc]
        g = gop(rec, [(a, b, r.nhanh) for a, b in tap])
        for c in ["n_o", "n_te", "n_te_R", "n_bo_sot", "vme", "chac", "rong", "rr"]:
            kiem(f"thuoc {r.thuoc}/{r.nhanh}/{r.tap_o}/{c}", float(g[c]), float(r[c]))
    print(f"3. theo thuoc: {len(TT_)} dong da so")

    # --- 4. cham du doan ---
    CH = pd.read_csv(HERE / "hah_cham.csv").set_index("pred_id")
    kq = {}
    a1 = gop(rec, [(a, b, "crc_bien_chia_10") for a, b in O])
    a2 = gop(rec, [(a, b, "crc_bien_gop_10") for a, b in O])
    kq["HAH1"] = "dat" if a1["vme"] > 0.30 and a2["vme"] > 0.30 else "truot"
    for pid, ten, a in [("HAH2", "crc_lop_gop_10", 0.10), ("HAH3", "crc_lop_gop_05", 0.05)]:
        tap = kha(ten)
        g = gop(rec, [(x, y, ten) for x, y in tap])
        nt = len({x for x, y in tap if rec[(x, y, ten)]["n_te_R"] > 0})
        kq[pid] = ("khong_phai_phep_thu" if nt < 3 or g["n_te_R"] < 100
                   else ("dat" if g["vme"] <= a else "truot"))
    for pid, sfx in [("HAH4", "10"), ("HAH5", "05")]:
        tap = [c for c in kha(f"crc_lop_chia_{sfx}") if c in kha(f"crc_lop_gop_{sfx}")]
        gc = gop(rec, [(x, y, f"crc_lop_chia_{sfx}") for x, y in tap])
        gg = gop(rec, [(x, y, f"crc_lop_gop_{sfx}") for x, y in tap])
        kq[pid] = ("khong_phai_phep_thu" if gc["n_te_R"] < 100
                   else ("dat" if gc["vme"] > gg["vme"] else "truot"))
    tap6 = kha("crc_lop_gop_05")
    tinh = khac = 0
    for ab in ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "gentamicin"]:
        t6 = [c for c in tap6 if c[0] == ab]
        gC = gop(rec, [(x, y, "crc_lop_gop_05") for x, y in t6])
        gP = gop(rec, [(x, y, "phu_gop_10") for x, y in t6])
        if gC["n_te_R"] < 20:
            continue
        tinh += 1
        khac += int(gC["n_bo_sot"] != gP["n_bo_sot"])
    kq["HAH6"] = "khong_phai_phep_thu" if tinh < 3 else ("dat" if khac >= 3 else "truot")
    pts = []
    for ten in CHINH14:
        if ten == "nen":
            continue
        g = gop(rec, [(a, b, ten) for a, b in O])
        dv = base["vme"] - g["vme"]
        if dv >= 0.005:
            pts.append((g["rong"] / base["rong"], (base["chac"] - g["chac"]) / dv))
    rho = spearmanr([p[0] for p in pts], [p[1] for p in pts])[0] if len(pts) >= 5 else np.nan
    kq["HAH7"] = "khong_phai_phep_thu" if len(pts) < 5 else ("dat" if rho >= 0.6 else "truot")
    ba = ["amoxicillin/clavulanic acid", "cefoxitin", "gentamicin"]
    t8 = [c for c in tap6 if c[0] in ba]
    g8 = gop(rec, [(x, y, "crc_lop_gop_05") for x, y in t8])
    k8 = gop(rec, [(x, y, "khuyen_nghi") for x, y in t8])
    du8 = all(any(c[0] == ab for c in t8) for ab in ba) and g8["n_te"] >= 1000
    kq["HAH8"] = "khong_phai_phep_thu" if not du8 else ("dat" if g8["chac"] > k8["chac"] else "truot")
    t9 = [c for c in kha("crc_lop_gop_10") if c[0] == "nalidixic acid"]
    g9 = gop(rec, [(x, y, "crc_lop_gop_10") for x, y in t9])
    k9 = gop(rec, [(x, y, "khuyen_nghi") for x, y in t9])
    kq["HAH9"] = "khong_phai_phep_thu" if g9["n_te"] < 500 else ("dat" if g9["chac"] < k9["chac"] else "truot")
    vuot = tinh10 = 0
    for ab in sorted({c[0] for c in O}):
        g = gop(rec, [(x, y, "crc_bien_gop_05") for x, y in O if x == ab])
        if g["n_te_R"] < 50:
            continue
        tinh10 += 1
        vuot += int(g["rr"] > 0.05)
    kq["HAH10"] = "khong_phai_phep_thu" if not tinh10 else ("dat" if vuot >= 1 else "truot")
    for pid, v in kq.items():
        kiem(f"cham {pid}", v, CH.loc[pid, "outcome"])
    print(f"4. cham: {kq}")

    # --- 5. so cai ---
    L = pd.read_csv(HERE / "ledger_rows.csv", dtype=str)
    kiem("cot so cai", ",".join(L.columns),
         "round,pred_id,night,confidence,outcome,prereg_file,outcome_source,note")
    for _, r in L.iterrows():
        kiem(f"so cai {r.pred_id} outcome", r.outcome, kq[r.pred_id])
        kiem(f"so cai {r.pred_id} tin", int(r.confidence), int(CH.loc[r.pred_id, "confidence"]), 0)
        kiem(f"so cai {r.pred_id} round/night", f"{r['round']}/{r.night}", "HAH/91")
    kiem("so dong so cai", len(L), len(kq), 0)
    print(f"5. so cai: {len(L)} dong")

    # --- 6. D1: khuyen_nghi so voi HAE ---
    hae = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv", dtype=str)
    hae = hae[hae.nhanh == "co_trong_so"]
    mg = hae.merge(te[["thuoc", "cham", "genome", "chac_kn", "y"]], on=["thuoc", "cham", "genome"])
    kiem("D1 so dong khop", len(mg), len(hae), 0)
    kiem("D1 lech loi goi", int((mg.goi_chac_nhay != mg.chac_kn).sum()), 0, 0)
    kiem("D1 lech nhan", int((mg.khang.astype(int) != mg.y).sum()), 0, 0)
    print(f"6. D1: {len(mg)} quan sat, lech {int((mg.goi_chac_nhay != mg.chac_kn).sum())}")

    # --- 7. tap hieu chuan so voi phep dem kha thi ---
    KT = pd.read_csv(HERE / "kha_thi_hah.csv")
    KT = KT[(KT.nhan == "quy_uoc") & KT.o_hop_le]
    for _, r in KT.iterrows():
        Hc = hc[(hc.thuoc == r.thuoc) & (hc.cham == r.cham)]
        if not np.isnan(r.chia_hc_R):
            kiem(f"kha thi chia {r.thuoc}/{r.cham}", int((Hc[Hc.so_do == "chia"].y == 1).sum()),
                 int(r.chia_hc_R), 0)
        kiem(f"kha thi gop {r.thuoc}/{r.cham}", int((Hc[Hc.so_do == "gop"].y == 1).sum()),
             int(r.gop_hc_R), 0)
    print(f"7. kha thi: {len(KT)} o da so")

    # --- 8. khop lai tu dau hai o ---
    import chay_hc as H                                  # noqa: E402
    import chay_hi as I                                  # noqa: E402
    import mo_hinh_thu_tu as TT                          # noqa: E402
    import mo_hinh_thu_tu_w as TW                        # noqa: E402
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    for ab, cham in [("gentamicin", "Heidelberg"), ("chloramphenicol", "Newport")]:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        t = g.t.values
        sign = g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        y = (t >= np.log2(H.CLSI[ab][1])).astype(int)
        sero = g.serovar.values
        Xg = X.loc[g.genome_id].values
        itr = np.flatnonzero(sero != cham)
        ite = np.flatnonzero(sero == cham)
        rng = np.random.default_rng(int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
        ihc = rng.choice(itr, size=max(40, int(0.25 * len(itr))), replace=False)
        ipt = np.setdiff1d(itr, ihc)
        T = te[(te.thuoc == ab) & (te.cham == cham)]
        kiem(f"refit thu tu genome {ab}/{cham}", ",".join(T.genome), ",".join(g.genome_id.values[ite]))
        for ten, idx in [("chia", ipt), ("gop", itr)]:
            th, be = TW.fit_w(Xg[idx], j[idx], kind[idx], len(lv), lam=1.0,
                              w=TW.trong_so_can_bang(y[idx]))
            _, _, P = TT.predict_grid(th, be, Xg[ite], lv)
            d = float(np.abs(np.cumsum(P, axis=1) - ma(T[f"F_{ten}"])).max())
            kiem(f"refit {ab}/{cham}/{ten} lech lon nhat {d:.2e}", d <= 1e-9, True)
            print(f"8. khop lai {ab}/{cham}/{ten}: lech lon nhat {d:.2e}")

    # dem nhan tu du lieu tho: ca "> v" ma 2v = R, tuc khang theo CLSI ma quy uoc goi la khong
    dem_nhan = {}
    for ab in ["sulfisoxazole", "cefoxitin"]:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        r_ = np.log2(H.CLSI[ab][1])
        phai = g.sign.isin([">", ">="]).values
        dem_nhan[(ab, "lech")] = int((phai & (g.t.values + 1 >= r_) & (g.t.values < r_)).sum())
        dem_nhan[(ab, "quy_uoc")] = int((g.t.values >= r_).sum())
        dem_nhan[(ab, "kiem_duyet")] = int(((g.t.values >= r_) | (phai & (g.t.values + 1 >= r_))).sum())
    print(f"8b. nhan: {dem_nhan}")

    # --- 8c. rui ro hieu chuan so voi thu (hah_hieu_chuan_so_thu.csv) ---
    def hc_thu(ten, ab):
        sd = "gop" if "_gop_" in ten else "chia"
        tap = [c for c in kha(ten) if c[0] == ab]
        bo = n = 0
        for (x, cham) in tap:
            lam = rec[(x, cham, ten)]["lam"]
            C = hc[(hc.thuoc == x) & (hc.cham == cham) & (hc.so_do == sd) & (hc.y == 1)]
            bo += int((C.m.values > lam + TOL).sum())
            n += len(C)
        g = gop(rec, [(x, y, ten) for x, y in tap])
        return dict(n_o=len(tap), vme_hieu_chuan=bo / n if n else np.nan, vme_thu=g["vme"],
                    n_te_R=g["n_te_R"])
    HT = pd.read_csv(HERE / "hah_hieu_chuan_so_thu.csv")
    for _, r in HT.iterrows():
        x = hc_thu(r.nhanh, r.thuoc)
        for c in ["n_o", "vme_hieu_chuan", "vme_thu", "n_te_R"]:
            kiem(f"hc_thu {r.nhanh}/{r.thuoc}/{c}", float(x[c]), float(r[c]))
    print(f"8c. hieu chuan so voi thu: {len(HT)} dong da so")

    # --- 8d. phan tich phu, nhan ton trong kiem duyet (hah_phu_kiem_duyet.csv) ---
    _, _, _, rec2 = tinh_lai("_kiem_duyet")
    o2 = sorted({(k[0], k[1]) for k in rec2})
    O2 = [c for c in o2 if all(rec2[(c[0], c[1], n)]["co"] for n in CHINH14)]
    P2 = pd.read_csv(HERE / "hah_phu_kiem_duyet.csv")
    phu = {}
    for _, r in P2.iterrows():
        cells = [c for c in O2 if c[0] == r.thuoc]
        g = gop(rec2, [(a, b, r.nhanh) for a, b in cells])
        kt = [c for c in cells if rec2[(c[0], c[1], r.nhanh)]["kha_thi"]]
        gk = gop(rec2, [(a, b, r.nhanh) for a, b in kt]) if r.nhanh.startswith("crc_lop") else g
        x = dict(n_o=g["n_o"], n_te=g["n_te"], n_te_R=g["n_te_R"], n_bo_sot=g["n_bo_sot"],
                 vme=g["vme"], chac=g["chac"], rong=g["rong"], n_o_kha_thi=len(kt),
                 vme_kha_thi=gk["vme"], chac_kha_thi=gk["chac"], n_te_R_kha_thi=gk["n_te_R"])
        phu[(r.thuoc, r.nhanh)] = x
        for c, v in x.items():
            kiem(f"phu {r.thuoc}/{r.nhanh}/{c}", float(v), float(r[c]))
    print(f"8d. phan tich phu: {len(P2)} dong da so, {len(O2)} o")

    # --- 9. con so trich trong SUMMARY_VI.md ---
    dn = {ab: gop(rec, [(a, b, "nen") for a, b in O if a == ab]) for ab in sorted({c[0] for c in O})}
    d3 = float(np.mean([v["vme"] for v in dn.values() if v["n_te_R"] >= 5]))
    p = HERE / "so_trich_tom_tat.csv"
    if p.exists():
        S = pd.read_csv(p, keep_default_na=False)
        for _, r in S.iterrows():
            if r.nguon in ("tong", "thuoc"):
                tap = O if r.tap_o == "O_tat_ca" else kha(r.nhanh)
                if r.nguon == "thuoc":
                    ds = r.thuoc.split("+")
                    tap = [c for c in tap if c[0] in ds]
                g = gop(rec, [(a, b, r.nhanh) for a, b in tap])
                b2 = gop(rec, [(a, b, "nen") for a, b in tap])
                k2 = gop(rec, [(a, b, "khuyen_nghi") for a, b in tap])
                extra = dict(ti_so_rong=g["rong"] / b2["rong"], ti_so_rong_kn=g["rong"] / k2["rong"],
                             gia=(b2["chac"] - g["chac"]) / (b2["vme"] - g["vme"])
                             if b2["vme"] - g["vme"] >= 0.005 else np.nan,
                             vme_kn=k2["vme"], chac_kn=k2["chac"], vme_nen=b2["vme"],
                             chac_nen=b2["chac"], n_bo_sot_kn=k2["n_bo_sot"])
                v = g[r.cot] if r.cot in g else extra[r.cot]
            elif r.nguon == "o":
                v = rec[(r.thuoc, r.cham, r.nhanh)][r.cot]
            elif r.nguon == "hc_thu":
                v = hc_thu(r.nhanh, r.thuoc)[r.cot]
            elif r.nguon == "phu":
                v = phu[(r.thuoc, r.nhanh)][r.cot]
            elif r.nguon == "ca_hai":
                sfx = r.tap_o
                tap = [c for c in kha(f"crc_lop_chia_{sfx}") if c in kha(f"crc_lop_gop_{sfx}")]
                v = gop(rec, [(a, b, r.nhanh) for a, b in tap])[r.cot]
            elif r.nguon == "trung_vi_lam":
                v = float(np.median([rec[(a, b, r.nhanh)]["lam"] for a, b in O if a == r.thuoc]))
            elif r.nguon == "vuot":
                tap = kha(r.nhanh) if r.nhanh.startswith("crc") else O
                tong_bo = vuot_bo = 0
                for (ab, cham) in tap:
                    T = te[(te.thuoc == ab) & (te.cham == cham)]
                    s = int(meta.loc[ab, "s"])
                    m = ma(T.F_gop)[:, s]
                    C = hc[(hc.thuoc == ab) & (hc.cham == cham) & (hc.so_do == "gop") & (hc.y == 1)]
                    bo = (m > rec[(ab, cham, r.nhanh)]["lam"] + TOL) & (T.y.values == 1)
                    tong_bo += int(bo.sum())
                    vuot_bo += int((m[bo] > C.m.max()).sum())
                v = {"tong_bo": tong_bo, "vuot_bo": vuot_bo}[r.cot]
            elif r.nguon in ("m_bo", "m_hc_max"):
                T = te[(te.thuoc == r.thuoc) & (te.cham == r.cham)]
                s_ = int(meta.loc[r.thuoc, "s"])
                C = hc[(hc.thuoc == r.thuoc) & (hc.cham == r.cham) & (hc.so_do == "gop") & (hc.y == 1)]
                if r.nguon == "m_hc_max":
                    v = float(C.m.max())
                else:
                    m = ma(T.F_gop)[:, s_]
                    bo = (m > rec[(r.thuoc, r.cham, r.nhanh)]["lam"] + TOL) & (T.y.values == 1)
                    v = float(m[bo].min() if r.cot == "min" else m[bo].max())
            elif r.nguon == "du_bao":
                that = [p_ for p_ in kq if kq[p_] != "khong_phai_phep_thu"]
                v = {"du_bao": sum(1 - CH.loc[p_, "confidence"] / 100 for p_ in that),
                     "so_sai": sum(kq[p_] == "truot" for p_ in that), "so_thu": len(that)}[r.cot]
            elif r.nguon == "rho":
                v = rho
            elif r.nguon == "d3":
                v = d3
            elif r.nguon == "nhan":
                v = dem_nhan[(r.thuoc, r.cot)]
            else:
                LOI.append(f"nguon la: {r.nguon}")
                continue
            cs = int(r.chu_so)
            kiem(f"tom tat: {r.mo_ta}", round(float(v), cs), round(float(r.gia_tri), cs),
                 10 ** (-cs) / 2)
        print(f"9. tom tat: {len(S)} con so da so")
    else:
        LOI.append("chua co so_trich_tom_tat.csv")

    print()
    if LOI:
        print(f"CO {len(LOI)} CHO LECH:")
        for x in LOI[:60]:
            print("  ", x)
    else:
        print("TAT CA KHOP")


if __name__ == "__main__":
    main()
