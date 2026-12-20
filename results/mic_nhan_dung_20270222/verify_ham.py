"""Kiem doc lap dot HAM. In TAT CA KHOP neu moi con so khop.

KHONG nhap ham_cham.py. Tinh lai tu dau, bang vong lap thuan:
  1. nhan kham tu du lieu tho (dinh nghia viet lai tu chuoi dau kiem duyet), so ca khang tung o,
     cu va moi, so voi cot n_khang cua sau tep theo o;
  2. tai lap (D1) va phan khong dung nhan (D2), tung o, tung cot;
  3. moi con so dau bai cu va moi, so voi ham_cu_moi.csv, ca cot dich_chuyen;
  4. ket qua tung du doan, so voi ham_cham.csv va ledger_rows.csv;
  5. khop lai tu dau mot o cua HY (sulfisoxazole, Heidelberg, nhanh 00 va 01, chia doi) va mot o
     cua HO (sulfisoxazole, Saintpaul, nhanh cheo), so voi tep theo o moi;
  6. moi con so ban tom tat trich dan (so_trich_tom_tat.csv).

  /c/Python313/python.exe results/mic_nhan_dung_20270222/verify_ham.py > results/mic_nhan_dung_20270222/verify_ham.txt
"""
from pathlib import Path
import hashlib
import math
import sys

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
LOI = []
THUOC = {}   # (ten, dot, thuoc, cot) -> gia tri theo thuoc, tinh doc lap
NHAN_THO = {}   # dem tu du lieu tho tren bay thuoc nghien cuu co nguong R
TAI_LAP = {}    # so o cua D1 va D2, dem lai
NH = ["00", "01", "10", "11"]
HS_NH = ["A", "B", "C", "D", "E"]


def kiem(ten, dung, chi_tiet=""):
    if not dung:
        LOI.append(f"{ten}: {chi_tiet}")
        print(f"  LECH  {ten}  {chi_tiet}")


def gan(a, b, tol=1e-9):
    if (a is None or (isinstance(a, float) and math.isnan(a))) and \
       (b is None or (isinstance(b, float) and math.isnan(b))):
        return True
    try:
        return abs(float(a) - float(b)) <= tol
    except (TypeError, ValueError):
        return False


def la_nan(x):
    return x is None or (isinstance(x, float) and math.isnan(x))


# ============================================================ 1. nhan tu du lieu tho
def khang_tho(t, sign, rmin, dung):
    """Viet lai tu dinh nghia. Cu: t >= log2 R. Dung: chinh xac t >= log2 R; '> v' khang khi
    muc nhan doi ke tiep (t + 1) >= log2 R; '<= v' khong bao gio chac khang."""
    r = math.log2(rmin)
    o = []
    for ti, si in zip(t, sign):
        si = str(si).strip()
        if not dung:
            o.append(1 if ti >= r else 0)
        elif si in ("<=", "<"):
            o.append(0)
        elif si in (">", ">="):
            o.append(1 if ti + 1.0 >= r else 0)
        else:
            o.append(1 if ti >= r else 0)
    return np.array(o)


def buoc1():
    print("=== 1. nhan tu du lieu tho ===")
    import chay_hc as H
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    print(f"  so dau '>=' trong du lieu: {int((lab.sign.astype(str).str.strip() == '>=').sum())}")
    dem = {}
    tong = {}
    nghien_cuu = set(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv", index_col=0).index)
    for k in ("khang_cu", "khang_moi", "chinh_xac_khang_cu", "chinh_xac_khang_moi"):
        NHAN_THO[k] = 0.0
    for ab in lab.antibiotic.unique():
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        smax, rmin = H.CLSI.get(ab, (None, None))
        if rmin is None:
            cu = moi = np.zeros(len(g), int)
        else:
            cu = khang_tho(g.t.values, g.sign.values, rmin, False)
            moi = khang_tho(g.t.values, g.sign.values, rmin, True)
        for s_, c_, m_ in zip(g.serovar.values, cu, moi):
            k = (ab, s_)
            a, b = dem.get(k, (0, 0))
            dem[k] = (a + c_, b + m_)
        if rmin is not None:
            tong[ab] = (len(g), int(cu.sum()), int(moi.sum()))
            if ab in nghien_cuu:
                cx = np.array([str(x).strip() not in ("<=", "<", ">", ">=") for x in g.sign.values])
                for ten, v in (("cu", cu), ("moi", moi)):
                    NHAN_THO[f"khang_{ten}"] += float(v.sum())
                    NHAN_THO[f"chinh_xac_khang_{ten}"] += float((v.astype(bool) & cx).sum())
                    NHAN_THO[f"chinh_xac|{ab}|{ten}"] = float((v.astype(bool) & cx).sum())
                    NHAN_THO[f"khang|{ab}|{ten}"] = float(v.sum())
    for dot, cu_p, moi_p in [("HO", "results/mic_can_tren_20270203/ho_theo_o.csv", "ho_theo_o.csv"),
                             ("HS", "results/mic_doi_muc_tieu_20270207/hs_theo_o.csv", "hs_theo_o.csv"),
                             ("HY", "results/mic_giai_thua_20270211/hy_theo_o.csv", "hy_theo_o.csv")]:
        for ten, p, j in [("cu", ROOT / cu_p, 0), ("moi", D / moi_p, 1)]:
            if not p.exists():
                kiem(f"{dot} {ten} co tep", False, "thieu tep")
                continue
            F = pd.read_csv(p)
            sai = [(r.thuoc, r.cham) for r in F.itertuples() if dem[(r.thuoc, r.cham)][j] != r.n_khang]
            kiem(f"{dot} n_khang {ten} theo o", not sai, f"{len(sai)} o lech: {sai[:3]}")
            print(f"  {dot} {ten}: {len(F)} o, tong ca khang {int(F.n_khang.sum())}")
    for ten in ("cu", "moi"):
        NHAN_THO[f"ti_le_mat_khi_chi_chinh_xac_{ten}"] = 1 - NHAN_THO[f"chinh_xac_khang_{ten}"] / NHAN_THO[f"khang_{ten}"]
    print(f"  bay thuoc nghien cuu: khang {NHAN_THO['khang_cu']:.0f} -> {NHAN_THO['khang_moi']:.0f}, doc chinh xac "
          f"{NHAN_THO['chinh_xac_khang_cu']:.0f} -> {NHAN_THO['chinh_xac_khang_moi']:.0f}")
    PB = pd.read_csv(D / "kha_thi_pho_bien.csv", index_col=0)
    for ab, (n, c_, m_) in tong.items():
        r = PB.loc[ab]
        kiem(f"pho bien {ab}", r.n == n and r.khang_cu == c_ and r.khang_moi == m_
             and gan(r.pho_bien_cu, c_ / n) and gan(r.pho_bien_moi, m_ / n), f"{tuple(r)} vs {(n, c_, m_)}")
    return {ab: (c_ / n, m_ / n) for ab, (n, c_, m_) in tong.items()}


# ============================================================ gop doc lap (vong lap)
def tb_co_trong_so(rows, c, w):
    """Trung binh co trong so theo thuoc, bo o NaN o c hoac w."""
    tu, mau = {}, {}
    for r in rows:
        x, y = r.get(c), r.get(w)
        if la_nan(x) or la_nan(y):
            continue
        tu[r["thuoc"]] = tu.get(r["thuoc"], 0.0) + x * y
        mau[r["thuoc"]] = mau.get(r["thuoc"], 0.0) + y
    return {k: tu[k] / mau[k] for k in tu if mau[k] != 0}


def tb(xs):
    xs = [x for x in xs if not la_nan(x)]
    return sum(xs) / len(xs) if xs else float("nan")


def ho_doc_lap(F, pb, ten="?"):
    rows = F.to_dict("records")
    dem = {}
    for r in rows:
        dem[r["thuoc"]] = dem.get(r["thuoc"], 0) + 1
    rows = [r for r in rows if dem[r["thuoc"]] >= 5]
    thuoc = sorted({r["thuoc"] for r in rows})
    phu = tb_co_trong_so(rows, "phu_cheo", "n_te")
    vd = tb_co_trong_so(rows, "vo_dung_cheo", "n_te")
    tc = tb_co_trong_so(rows, "ti_chac_nhay_cheo", "n_te")
    vme = tb_co_trong_so(rows, "vme_cheo", "n_khang")
    nk = {a: sum(r["n_khang"] for r in rows if r["thuoc"] == a) for a in thuoc}
    for a in thuoc:
        for cot, dd in [("vme", vme), ("phu", phu), ("ti_chac_nhay", tc), ("vo_dung", vd)]:
            THUOC[(ten, "HO", a, cot)] = dd.get(a, float("nan"))
        THUOC[(ten, "HO", a, "n_khang")] = float(nk[a])
    s = {"HO.1 do phu trung binh": tb([phu.get(a) for a in thuoc]),
         "HO.1 vo dung trung binh": tb([vd.get(a) for a in thuoc]),
         "HO.1 ti le chac nhay trung binh": tb([tc.get(a) for a in thuoc]),
         "HO.3 bo sot trung binh theo thuoc": tb([vme.get(a) for a in thuoc])}
    co = [r for r in rows if not la_nan(r["vme_cheo"])]
    s["HO.3 bo sot gop theo bo gen"] = sum(r["n_vme_cheo"] for r in co) / sum(r["n_khang"] for r in co)
    s["HO.3 ca khang trong o co bo sot"] = float(sum(r["n_khang"] for r in co))
    s["HO.3 ca khang tren tap o"] = float(sum(r["n_khang"] for r in rows))
    s["HO.3 so thuoc co bo sot"] = float(len(vme))
    s["HO.3 ti so theo thuoc / gop"] = s["HO.3 bo sot trung binh theo thuoc"] / s["HO.3 bo sot gop theo bo gen"]
    for a in sorted({r["thuoc"] for r in co}):
        s[f"HO.3 ca khang trong o co bo sot {a}"] = float(sum(r["n_khang"] for r in co if r["thuoc"] == a))
    for a in vme:
        if a in pb:
            s[f"HO.2 pho bien {a}"] = pb[a]
            s[f"HO.2 bo sot {a}"] = vme[a]
            s[f"HO.2 ca khang {a}"] = float(nk[a])
    return s, vme


def hs_doc_lap(F, ten="?"):
    rows = F.to_dict("records")
    thuoc = sorted({r["thuoc"] for r in rows})
    bo = {n: tb_co_trong_so(rows, f"bo_sot_{n}", "n_khang") for n in HS_NH}
    ch = {n: tb_co_trong_so(rows, f"ti_chac_{n}", "n_te") for n in HS_NH}
    nk = {a: sum(r["n_khang"] for r in rows if r["thuoc"] == a) for a in thuoc}
    for a in thuoc:
        for n in HS_NH:
            THUOC[(ten, "HS", a, f"bo_sot_{n}")] = bo[n].get(a, float("nan"))
            THUOC[(ten, "HS", a, f"chac_{n}")] = ch[n].get(a, float("nan"))
    du = []
    for a in thuoc:
        if a not in bo["A"] or a not in bo["D"] or nk[a] < 20:
            continue
        v = {n: (bo[n].get(a) if ch[n].get(a, float("nan")) >= 0.50 else float("nan")) for n in HS_NH}
        if all(not la_nan(v[n]) for n in HS_NH):
            du.append((a, v))
    s = {"HS.0 so thuoc trong tap du": float(len(du))}
    for n in HS_NH:
        s[f"HS.1 bo sot {n}"] = tb([v[n] for _, v in du])
    for n in HS_NH:
        s[f"HS.2 ti le chac {n}"] = tb([ch[n][a] for a, _ in du])
    s["HS.2 khoang cach chac B - D"] = s["HS.2 ti le chac B"] - s["HS.2 ti le chac D"]
    s["HS.2 loi goi mat cua chot chan A - D"] = s["HS.2 ti le chac A"] - s["HS.2 ti le chac D"]
    h2 = [a for a in thuoc if a in bo["A"]]
    for n in ["A", "B", "D", "E"]:
        s[f"HS.3 Hinh 2 bo sot {n}"] = tb([bo[n].get(a) for a in h2])
        s[f"HS.3 Hinh 2 dam quyet {n}"] = tb([ch[n].get(a) for a in h2])
    for a in ["chloramphenicol", "nalidixic acid", "cefoxitin", "sulfisoxazole"]:
        if a in thuoc:
            for n in ["A", "B", "D", "E"]:
                s[f"HS.4 {a} bo sot {n}"] = bo[n].get(a, float("nan"))
    return s


def hy_doc_lap(F, ten="?"):
    rows = F.to_dict("records")
    giu = [r for r in rows if not (any(r[f"vd_{n}"] > 0.50 for n in NH)
                                   or any(r[f"chac_{n}"] < 0.50 for n in NH))]
    thuoc = sorted({r["thuoc"] for r in giu})
    phu = {n: tb_co_trong_so(giu, f"phu_{n}", "n_te") for n in NH}
    rong = {n: tb_co_trong_so(giu, f"rong_{n}", "n_te") for n in NH}
    bo = {n: tb_co_trong_so(giu, f"bo_sot_{n}", "n_khang") for n in NH}
    ch = {n: tb_co_trong_so(giu, f"chac_{n}", "n_te_all") for n in NH}
    nk = {a: sum(r["n_khang"] for r in giu if r["thuoc"] == a) for a in thuoc}
    for a in thuoc:
        for n in NH:
            for cot, dd in [("phu", phu), ("rong", rong), ("bo_sot", bo), ("chac", ch)]:
                THUOC[(ten, "HY", a, f"{cot}_{n}")] = dd[n].get(a, float("nan"))
    mp = [a for a in thuoc if all(a in phu[n] for n in NH)]
    mb = [a for a in thuoc if all(a in bo[n] for n in NH) and nk[a] >= 20]
    s = {"HY.0 so o bi loc suy bien": float(len(rows) - len(giu)), "HY.0 so thuoc tap mp": float(len(mp)),
         "HY.0 so thuoc tap B": float(len(mb))}
    for n in NH:
        s[f"HY.1 do phu {n}"] = tb([phu[n][a] for a in mp])
        s[f"HY.2 bo sot {n}"] = tb([bo[n][a] for a in mb])
        s[f"HY.3 ti le chac {n}"] = tb([ch[n][a] for a in mb])
        s[f"HY.4 so muc {n}"] = tb([rong[n][a] for a in mp])
    for n in ["01", "10", "11"]:
        s[f"HY.3 loi goi mat {n}"] = s["HY.3 ti le chac 00"] - s[f"HY.3 ti le chac {n}"]
    s["HY.4 so muc them 11 - 00"] = s["HY.4 so muc 11"] - s["HY.4 so muc 00"]
    ddp = [(phu["10"][a] + phu["11"][a]) / 2 - (phu["00"][a] + phu["01"][a]) / 2 for a in mp]
    dlp = [(phu["01"][a] + phu["11"][a]) / 2 - (phu["00"][a] + phu["10"][a]) / 2 for a in mp]
    dlb = [(bo["01"][a] + bo["11"][a]) / 2 - (bo["00"][a] + bo["10"][a]) / 2 for a in mb]
    ddb = [(bo["10"][a] + bo["11"][a]) / 2 - (bo["00"][a] + bo["01"][a]) / 2 for a in mb]
    tt = tb([(bo["11"][a] - bo["10"][a]) - (bo["01"][a] - bo["00"][a]) for a in mb])
    s.update({"HY.5 DONG len do phu": tb(ddp), "HY.5 LOP cheo len do phu": tb(dlp),
              "HY.5 LOP len bo sot": tb(dlb), "HY.5 DONG cheo len bo sot": tb(ddb),
              "HY.5 tuong tac len bo sot": tt})
    s["HY.6 thuoc dat danh nghia 00"] = float(sum(phu["00"][a] >= 0.90 for a in mp))
    s["HY.6 thuoc dat danh nghia 11"] = float(sum(phu["11"][a] >= 0.90 for a in mp))
    s["HY.6 ti so bo sot 00 / 11"] = s["HY.2 bo sot 00"] / s["HY.2 bo sot 11"]
    for n in ["01", "10", "11"]:
        s[f"HY.7 gia {n}"] = abs((s["HY.3 ti le chac 00"] - s[f"HY.3 ti le chac {n}"])
                                 / (s["HY.2 bo sot 00"] - s[f"HY.2 bo sot {n}"]))
        s[f"HY.7 ti so be rong {n}"] = s[f"HY.4 so muc {n}"] / s["HY.4 so muc 00"]
    s["HY.7 ti so gia 10 / 01"] = s["HY.7 gia 10"] / s["HY.7 gia 01"]
    s["HY.8 HY1 so thuoc DONG tang do phu"] = float(sum(x > 0 for x in ddp))
    s["HY.8 HY2 so thuoc LOP giam bo sot"] = float(sum(x < 0 for x in dlb))
    tot_phu = max(NH, key=lambda n: s[f"HY.1 do phu {n}"])
    tot_bo = min(NH, key=lambda n: s[f"HY.2 bo sot {n}"])
    ket = {"HY1": sum(x > 0 for x in ddp) >= 7, "HY4": abs(tb(dlp)) < abs(tb(ddp)) / 3,
           "HY2": sum(x < 0 for x in dlb) >= 4, "HY3": abs(tb(ddb)) < abs(tb(dlb)) / 3,
           "HY5": abs(tt) < abs(tb(dlb)) / 2, "HY6": tot_phu == "11" and tot_bo == "11"}
    return s, ket


def xep_hang(x):
    o = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    for k, i in enumerate(o):
        r[i] = k + 1.0
    return r


def gia_tri_tai_1(x, y):
    """Duong hoi quy binh phuong nho nhat y = a + b x, viet tay, tai x = 1."""
    mx, my = sum(x) / len(x), sum(y) / len(y)
    b = sum((u - mx) * (v - my) for u, v in zip(x, y)) / sum((u - mx) ** 2 for u in x)
    return my + b * (1.0 - mx)


def thong_ke_5a(x, y):
    """Duong thang, p hai phia (t voi n - 2 = 2 bac tu do, dang dong: p = 1 - |t| / sqrt(2 + t^2)),
    va r khi bo tung diem. Chi dung cho bon diem."""
    assert len(x) == 4
    mx, my = sum(x) / 4, sum(y) / 4
    b = sum((u - mx) * (v - my) for u, v in zip(x, y)) / sum((u - mx) ** 2 for u in x)

    def p2(rr):
        t = rr * math.sqrt(2.0 / (1.0 - rr * rr))
        return 1.0 - abs(t) / math.sqrt(2.0 + t * t)
    bo1 = [pearson([x[i] for i in range(4) if i != k], [y[i] for i in range(4) if i != k]) for k in range(4)]
    return {"do doc": b, "he so tu do": my - b * mx, "Pearson p": p2(pearson(x, y)),
            "Spearman p": p2(pearson(xep_hang(x), xep_hang(y))),
            "r bo mot diem nho nhat": min(bo1), "r bo mot diem lon nhat": max(bo1)}


def pearson(a, b):
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    return sab / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))


# ============================================================ 2-4
def buoc2_4(pb):
    print("=== 2. tai lap va phan khong dung nhan ===")
    cu = {"HO": pd.read_csv(ROOT / "results/mic_can_tren_20270203/ho_theo_o.csv"),
          "HS": pd.read_csv(ROOT / "results/mic_doi_muc_tieu_20270207/hs_theo_o.csv"),
          "HY": pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv")}
    moi = {k: pd.read_csv(D / f"{k.lower()}_theo_o.csv") for k in cu if (D / f"{k.lower()}_theo_o.csv").exists()}
    TL = pd.read_csv(D / "ham_tai_lap.csv").set_index("dot")
    for dot in moi:
        A = {(r["thuoc"], r["cham"]): r for r in cu[dot].to_dict("records")}
        B = {(r["thuoc"], r["cham"]): r for r in moi[dot].to_dict("records")}
        kiem(f"{dot} cung tap o", set(A) == set(B), f"{len(set(A) ^ set(B))} o le")
        m1, m2 = 0.0, 0.0
        if dot == "HO":
            c2 = [c for c in cu[dot].columns if c.split("_")[0] in ("phu", "vo", "U", "ti", "sai")
                  and not c.startswith("phu_khang")] + [c for c in cu[dot].columns if c.startswith("n_chac")]
        elif dot == "HY":
            c2 = [f"{a}_{n}" for n in ("00", "10") for a in ("phu", "rong", "vd", "chac")] + ["n_te", "n_te_all"]
        else:
            c2 = ["phu_A", "phu_C", "phu_D", "vo_dung_A", "vo_dung_C", "vo_dung_D", "ti_chac_A", "ti_chac_C", "n_te"]
        for k in set(A) & set(B):
            for c in A[k]:
                if c in ("thuoc", "cham") or c not in B[k]:
                    continue
                a, b = A[k][c], B[k][c]
                d = 0.0 if (la_nan(a) and la_nan(b)) else (float("inf") if (la_nan(a) or la_nan(b)) else abs(a - b))
                if k[0] not in ("cefoxitin", "sulfisoxazole"):
                    m1 = max(m1, d)
                if c in c2:
                    m2 = max(m2, d)
        print(f"  {dot}: D1 lech {m1:.3g}, D2 lech {m2:.3g}")
        TAI_LAP[f"{dot}|D1_so_o"] = float(sum(1 for k in set(A) & set(B) if k[0] not in ("cefoxitin", "sulfisoxazole")))
        TAI_LAP[f"{dot}|D2_so_o"] = float(len(set(A) & set(B)))
        kiem(f"{dot} D1 khop tep ham_tai_lap", gan(TL.loc[dot, "D1_lech_max"], m1, 1e-12), f"{TL.loc[dot, 'D1_lech_max']} vs {m1}")
        kiem(f"{dot} D2 khop tep ham_tai_lap", gan(TL.loc[dot, "D2_lech_max"], m2, 1e-12), f"{TL.loc[dot, 'D2_lech_max']} vs {m2}")

    print("=== 3. con so dau bai, cu va moi ===")
    so = {"cu": {}, "moi": {}}
    vme_moi, ket = {}, {}
    for ten, F, j in [("cu", cu, 0), ("moi", moi, 1)]:
        p = {a: v[j] for a, v in pb.items()}
        if "HO" in F:
            s, v = ho_doc_lap(F["HO"], p, ten)
            so[ten].update(s)
            if ten == "moi":
                vme_moi = v
        if "HS" in F:
            so[ten].update(hs_doc_lap(F["HS"], ten))
        if "HY" in F:
            s, k = hy_doc_lap(F["HY"], ten)
            so[ten].update(s)
            ket[ten] = k
    TIS, GIA = [1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677]
    so["cu"]["H5.1 Hinh 5A Pearson r (tron nhan)"] = pearson(TIS, GIA)
    so["cu"]["H5.1 Hinh 5A Spearman rho (tron nhan)"] = pearson(xep_hang(TIS), xep_hang(GIA))
    if "HY" in moi:
        t2 = [1.011, so["moi"]["HY.7 ti so be rong 01"], so["moi"]["HY.7 ti so be rong 10"], 1.922]
        g2 = [0.053, so["moi"]["HY.7 gia 01"], so["moi"]["HY.7 gia 10"], 0.677]
        so["moi"]["H5.1 Hinh 5A Pearson r (tron nhan)"] = pearson(t2, g2)
        so["moi"]["H5.1 Hinh 5A Spearman rho (tron nhan)"] = pearson(xep_hang(t2), xep_hang(g2))
        so["moi"]["H5.1 Hinh 5A duong thang tai ti so 1 (tron nhan)"] = gia_tri_tai_1(t2, g2)
    so["cu"]["H5.1 Hinh 5A duong thang tai ti so 1 (tron nhan)"] = gia_tri_tai_1(TIS, GIA)
    for k, v in thong_ke_5a(TIS, GIA).items():
        so["cu"][f"H5.1 Hinh 5A {k} (tron nhan)"] = v
    if "HY" in moi:
        for k, v in thong_ke_5a(t2, g2).items():
            so["moi"][f"H5.1 Hinh 5A {k} (tron nhan)"] = v
    CM = pd.read_csv(D / "ham_cu_moi.csv")
    n_ok = 0
    for r in CM.to_dict("records"):
        k = f"{r['ma']} {r['con_so']}"
        a, b = so["cu"].get(k, float("nan")), so["moi"].get(k, float("nan"))
        ok = gan(a, r["cu"]) and gan(b, r["moi"])
        cs = int(r["chu_so_in"])
        ra = f"{a:.{cs}f}" if not la_nan(a) else ""
        rb = f"{b:.{cs}f}" if not la_nan(b) else ""
        dc = "moi" if la_nan(a) and not la_nan(b) else "mat" if not la_nan(a) and la_nan(b) else \
             "khong doi" if ra == rb else "co"
        ok = ok and dc == r["dich_chuyen"]
        kiem(f"cu_moi {k}", ok, f"tep {r['cu']}, {r['moi']}, {r['dich_chuyen']} | tinh lai {a}, {b}, {dc}")
        n_ok += ok
    thieu = (set(so["cu"]) | set(so["moi"])) - {f"{r['ma']} {r['con_so']}" for r in CM.to_dict("records")}
    kiem("cu_moi khong thieu dong", not thieu, str(sorted(thieu))[:300])
    print(f"  {n_ok} / {len(CM)} dong cu doi moi khop")

    print("=== 4. du doan ===")
    m, c = so["moi"], so["cu"]
    kq = {}
    if "HO" in moi:
        cao = [a for a in vme_moi if a in pb and pb[a][1] >= 0.05]
        kq["HAM1"] = m["HO.2 bo sot sulfisoxazole"] <= 0.05 and all(vme_moi[a] < 0.10 for a in cao)
        kq["HAM2"] = c["HO.2 bo sot cefoxitin"] < m["HO.2 bo sot cefoxitin"] < 0.10
        a3, b3 = m["HO.3 bo sot trung binh theo thuoc"], m["HO.3 bo sot gop theo bo gen"]
        kq["HAM3"] = 0.25 <= a3 <= 0.30 and 0.06 <= b3 <= 0.09 and a3 >= 2 * b3
        ks = ["HO.1 do phu trung binh", "HO.1 vo dung trung binh", "HO.1 ti le chac nhay trung binh"] + \
             [f"HO.2 bo sot {x}" for x in ["nalidixic acid", "chloramphenicol", "amoxicillin/clavulanic acid", "gentamicin"]]
        kq["HAM4"] = all(round(m[x], 4) == round(c[x], 4) for x in ks)
    if "HS" in moi:
        kq["HAM5"] = all(m[f"HS.1 bo sot {n}"] < c[f"HS.1 bo sot {n}"] for n in "ABDE") and \
            m["HS.1 bo sot E"] < m["HS.1 bo sot B"] < m["HS.1 bo sot D"] < m["HS.1 bo sot A"]
        kq["HAM6"] = 0 < m["HS.2 khoang cach chac B - D"] and m["HS.2 khoang cach chac B - D"] > c["HS.2 khoang cach chac B - D"]
    if "HY" in moi:
        k2 = ket["moi"]
        kq["HAM7"] = (round(m["HY.1 do phu 00"], 4) == round(c["HY.1 do phu 00"], 4)
                      and round(m["HY.1 do phu 10"], 4) == round(c["HY.1 do phu 10"], 4)
                      and abs(m["HY.1 do phu 01"] - c["HY.1 do phu 01"]) <= 0.005
                      and abs(m["HY.1 do phu 11"] - c["HY.1 do phu 11"]) <= 0.005)
        kh = {"00": (0.26, 0.30), "01": (0.025, 0.040), "10": (0.11, 0.14), "11": (0.018, 0.030)}
        kq["HAM8"] = all(m[f"HY.2 bo sot {n}"] < c[f"HY.2 bo sot {n}"] and kh[n][0] <= m[f"HY.2 bo sot {n}"] <= kh[n][1] for n in NH)
        kq["HAM9"] = k2["HY1"] and k2["HY4"]
        kq["HAM10"] = k2["HY6"]
        kq["HAM11"] = m["HY.5 tuong tac len bo sot"] > 0.10 and m["HY.5 DONG cheo len bo sot"] < 0 and not k2["HY3"] and not k2["HY5"]
        kq["HAM12"] = 0.020 <= m["HY.7 gia 01"] <= 0.040 and abs(m["HY.7 ti so be rong 01"] - 1.067) <= 0.010
        kq["HAM13"] = c["HY.7 gia 10"] < m["HY.7 gia 10"] and 0.26 <= m["HY.7 gia 10"] <= 0.31 and f"{m['HY.7 ti so be rong 10']:.3f}" == "1.247"
        kq["HAM14"] = m["HY.7 ti so gia 10 / 01"] > 8.7
        kq["HAM14b"] = m["HY.7 ti so gia 10 / 01"] >= 5
        kq["HAM15"] = m["HY.6 thuoc dat danh nghia 00"] == 1 and m["HY.6 thuoc dat danh nghia 11"] == 6 and m["HY.0 so thuoc tap mp"] == 7
    lat = None
    if all(x in moi for x in ("HO", "HS", "HY")):
        k2 = ket["moi"]
        hai = sorted(vme_moi, key=lambda a: -vme_moi[a])[:2]
        cao = [a for a in vme_moi if a in pb and pb[a][1] >= 0.05]
        K = {"K1": any(vme_moi[a] >= 0.10 for a in cao) or set(hai) != {"nalidixic acid", "chloramphenicol"},
             "K2": m["HO.3 bo sot trung binh theo thuoc"] < 2 * m["HO.3 bo sot gop theo bo gen"],
             "K3": m["HS.1 bo sot B"] >= m["HS.1 bo sot D"],
             "K4": m["HS.2 ti le chac B"] <= m["HS.2 ti le chac D"],
             "K5": min(HS_NH, key=lambda n: m[f"HS.1 bo sot {n}"]) != "E",
             "K6": not (k2["HY1"] and k2["HY4"]), "K7": m["HY.7 ti so gia 10 / 01"] < 3,
             "K8": m["HY.5 tuong tac len bo sot"] <= 0, "K9": not k2["HY6"],
             "K10": m["HY.6 ti so bo sot 00 / 11"] < 5 or m["HY.3 loi goi mat 11"] > 0.10}
        lat = [k for k, v in K.items() if v]
        kq["HAM16"] = not lat
        KL = pd.read_csv(D / "ham_ket_luan.csv").set_index("ket_luan")
        for k, v in K.items():
            kiem(f"ket luan {k}", KL.loc[k, "nhan_dung"] == ("LAT" if v else "GIU"), f"tep {KL.loc[k, 'nhan_dung']}")
    TIN = {"HAM1": 80, "HAM2": 60, "HAM3": 80, "HAM4": 95, "HAM5": 75, "HAM6": 70, "HAM7": 75, "HAM8": 70,
           "HAM9": 90, "HAM10": 65, "HAM11": 80, "HAM12": 60, "HAM13": 70, "HAM14": 55, "HAM14b": 90,
           "HAM15": 80, "HAM16": 70}
    CH = pd.read_csv(D / "ham_cham.csv").set_index("pred_id")
    kiem("ham_cham du 17 du doan", sorted(CH.index) == sorted(TIN), str(list(CH.index)))
    for pid, conf in TIN.items():
        mong = ("dat" if kq[pid] else "truot") if pid in kq else "khong_phai_phep_thu"
        kiem(f"du doan {pid}", CH.loc[pid, "outcome"] == mong and int(CH.loc[pid, "confidence"]) == conf,
             f"tep {CH.loc[pid, 'outcome']} {CH.loc[pid, 'confidence']} | tinh lai {mong} {conf}")
    L = pd.read_csv(D / "ledger_rows.csv", dtype=str)
    kiem("so cai: cot", list(L.columns) == ["round", "pred_id", "night", "confidence", "outcome",
                                           "prereg_file", "outcome_source", "note"], str(list(L.columns)))
    kiem("so cai: round va night", (L["round"] == "HAM").all() and (L["night"] == "91").all(), "")
    kiem("so cai: outcome hop le", L.outcome.isin(["dat", "truot", "khong_phai_phep_thu"]).all(), "")
    for r in L.itertuples():
        kiem(f"so cai {r.pred_id}", CH.loc[r.pred_id, "outcome"] == r.outcome
             and int(r.confidence) == TIN[r.pred_id], "")
        kiem(f"so cai tep {r.pred_id}", (ROOT / r.prereg_file).exists() and (ROOT / r.outcome_source).exists(), "")
    that = [p for p in TIN if p in kq]
    sai = [p for p in that if not kq[p]]
    du_bao = sum(1 - TIN[p] / 100 for p in that)
    print(f"  {len(that)} phep thu, {len(sai)} truot ({sai}); du bao {du_bao:.2f}; ket luan lat: {lat}")
    return so, kq, ket


# ============================================================ 5. khop lai tu dau
def buoc5():
    print("=== 5. khop lai tu dau hai o ===")
    import chay_hc as H
    import chay_hi as I
    import mo_hinh_thu_tu as TT
    import mo_hinh_thu_tu_w as TW
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    ab = "sulfisoxazole"
    smax, rmin = H.CLSI[ab]
    g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
    Xg = X.loc[g.genome_id].values
    t, sign = g.t.values, g.sign.values
    kind = np.array([1 if str(s).strip() in ("<=", "<") else 2 if str(s).strip() in (">", ">=") else 0
                     for s in sign])
    lv = np.sort(np.unique(t))
    if (kind == 2).any() and t[kind == 2].max() >= lv[-1]:
        lv = np.append(lv, lv[-1] + 1.0)
    j = np.searchsorted(lv, t)
    K = len(lv)
    y = khang_tho(t, sign, rmin, True)
    sero = g.serovar.values
    cx = kind == 0

    def Fp(P):                                   # F(L-1), cot dau bang 0
        C = np.cumsum(P, axis=1)
        return np.hstack([np.zeros((len(P), 1)), C[:, :-1]])

    def q_tren(s, a=0.10):
        """Thong ke thu tu viet tay. Muc p = min(1, ceil((n+1)(1-a))/n); chi so 'higher' cua numpy
        la ceil(p (n-1)), tuc thong ke thu tu thu ceil(p (n-1)) + 1, KHONG phai thu k = p n."""
        s = np.sort(s)
        n = len(s)
        p = min(1.0, math.ceil((n + 1) * (1 - a)) / n)
        return float(s[math.ceil(p * (n - 1))])

    def U_cua(P, q):
        return (Fp(P) <= q + 1e-12).sum(axis=1) - 1

    # --- HY, Heidelberg, nhanh 00 va 01 (chia doi chuan) ---
    cham = "Heidelberg"
    te = np.flatnonzero((sero == cham) & cx)
    te_all = np.flatnonzero(sero == cham)
    itr = np.flatnonzero(sero != cham)
    rng = np.random.default_rng(int(hashlib.md5(f"{ab}|{cham}".encode()).hexdigest()[:8], 16))
    kho = np.flatnonzero((sero != cham) & cx)
    nk = max(40, int(0.25 * len(kho)))
    ihc = rng.choice(kho, size=nk, replace=False)
    ipt = np.setdiff1d(itr, ihc)
    F = pd.read_csv(D / "hy_theo_o.csv")
    r = F[(F.thuoc == ab) & (F.cham == cham)].iloc[0]
    kiem("HY o mau n_khang", int(y[te_all].sum()) == r.n_khang, f"{y[te_all].sum()} vs {r.n_khang}")
    for nhan, w in [("00", None), ("01", "can_bang")]:
        if w is None:
            th, be = TT.fit(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0)
        else:
            yy = y[ipt]
            n1 = yy.sum()
            ww = np.where(yy == 1, len(yy) / (2.0 * n1), len(yy) / (2.0 * (len(yy) - n1)))
            th, be = TW.fit_w(Xg[ipt], j[ipt], kind[ipt], K, lam=1.0, w=ww)
        _, _, Ph = TT.predict_grid(th, be, Xg[ihc], lv)
        _, _, Pt = TT.predict_grid(th, be, Xg[te], lv)
        _, _, Pa = TT.predict_grid(th, be, Xg[te_all], lv)
        # do phu hai phia: diem 1 - khoi xac suat cua khoang quan sat (chinh xac: P(j))
        s2 = 1.0 - Ph[np.arange(len(ihc)), j[ihc]]
        q2 = q_tren(s2)
        tap = Pt >= 1.0 - q2
        phu = float(tap[np.arange(len(te)), j[te]].mean())
        rong = float(tap.sum(axis=1).mean())
        q1 = q_tren(Fp(Ph)[np.arange(len(ihc)), j[ihc]])
        U = U_cua(Pa, q1)
        cn = lv[U] <= math.log2(smax)
        chac = float(cn.mean())
        bo = float((cn & (y[te_all] == 1)).sum() / y[te_all].sum())
        for ten, a, b in [("phu", phu, r[f"phu_{nhan}"]), ("rong", rong, r[f"rong_{nhan}"]),
                          ("chac", chac, r[f"chac_{nhan}"]), ("bo_sot", bo, r[f"bo_sot_{nhan}"])]:
            kiem(f"HY khop lai {cham} {nhan} {ten}", gan(a, b, 1e-9), f"{a} vs {b}")
        print(f"  HY {ab} {cham} {nhan}: phu {phu:.4f} rong {rong:.4f} chac {chac:.4f} bo sot {bo:.4f} "
              f"(tep {r[f'phu_{nhan}']:.4f} {r[f'rong_{nhan}']:.4f} {r[f'chac_{nhan}']:.4f} {r[f'bo_sot_{nhan}']:.4f})")

    # --- HO, Saintpaul, nhanh cheo ---
    cham = "Saintpaul"
    te = sero == cham
    ite = np.flatnonzero(te)
    itr = np.flatnonzero(~te)
    diem = []
    for tt in sorted(set(sero) - {cham}):
        ih = np.flatnonzero((sero == tt) & cx)
        ip = np.flatnonzero((sero != cham) & (sero != tt))
        if len(ih) < 10 or len(ip) < 80 or len(np.unique(j[ip])) < 2:
            continue
        th, be = TT.fit(Xg[ip], j[ip], kind[ip], K, lam=1.0)
        _, _, P = TT.predict_grid(th, be, Xg[ih], lv)
        diem.append(Fp(P)[np.arange(len(ih)), j[ih]])
    q = q_tren(np.concatenate(diem))
    th, be = TT.fit(Xg[itr], j[itr], kind[itr], K, lam=1.0)
    _, _, Pt = TT.predict_grid(th, be, Xg[ite], lv)
    U = U_cua(Pt, q)
    cn = lv[U] <= math.log2(smax)
    kh = y[ite] == 1
    vme = float((cn & kh).sum() / kh.sum())
    F = pd.read_csv(D / "ho_theo_o.csv")
    r = F[(F.thuoc == ab) & (F.cham == cham)].iloc[0]
    kiem("HO khop lai Saintpaul vme", gan(vme, r.vme_cheo, 1e-9), f"{vme} vs {r.vme_cheo}")
    kiem("HO khop lai Saintpaul n_vme", int((cn & kh).sum()) == r.n_vme_cheo, f"{(cn & kh).sum()} vs {r.n_vme_cheo}")
    kiem("HO khop lai Saintpaul chac", gan(float(cn.mean()), r.ti_chac_nhay_cheo, 1e-9), "")
    print(f"  HO {ab} {cham} cheo: vme {vme:.4f} ({int((cn & kh).sum())} / {int(kh.sum())}), chac "
          f"{cn.mean():.4f} (tep {r.vme_cheo:.4f}, {r.ti_chac_nhay_cheo:.4f})")


# ============================================================ 6. so trich trong ban tom tat
def buoc6(so):
    print("=== 6. so ban tom tat trich dan ===")
    p = D / "so_trich_tom_tat.csv"
    if not p.exists():
        kiem("so_trich_tom_tat.csv co mat", False, "thieu tep")
        return
    S = pd.read_csv(p, dtype={"gia_tri": str})
    if "he_so" not in S.columns:
        S["he_so"] = 1.0
    S["he_so"] = S.he_so.fillna(1.0)
    HAH = pd.read_csv(ROOT / "results/mic_kiem_soat_rui_ro_20270221/hah_phu_kiem_duyet.csv")
    KT = pd.read_csv(D / "kha_thi_theo_thuoc.csv")
    CH = pd.read_csv(D / "ham_cham.csv")
    txt = (D / "SUMMARY_VI.md").read_text(encoding="utf-8").replace("\u2212", "-")
    for r in S.itertuples():
        if r.nguon in ("cu", "moi"):
            x = so[r.nguon].get(r.khoa, float("nan"))
        elif r.nguon == "chenh":
            x = so["moi"].get(r.khoa, float("nan")) - so["cu"].get(r.khoa, float("nan"))
        elif r.nguon == "kha_thi":
            dot, ab, cot = r.khoa.split("|")
            x = float(KT[(KT["dot"] == dot) & (KT.thuoc == ab)][cot].sum()) if ab != "*" else \
                float(KT[KT["dot"] == dot][cot].sum())
        elif r.nguon == "thuoc":
            ten, dot, ab, cot = r.khoa.split("|")
            x = THUOC.get((ten, dot, ab, cot), float("nan"))
        elif r.nguon == "hieu_thuoc":
            ten, dot, ab, c1, c2 = r.khoa.split("|")
            x = THUOC.get((ten, dot, ab, c1), float("nan")) - THUOC.get((ten, dot, ab, c2), float("nan"))
        elif r.nguon == "hieu":
            (ta, ka), (tb_, kb) = [z.split(":", 1) for z in r.khoa.split("|")]
            x = so[ta].get(ka, float("nan")) - so[tb_].get(kb, float("nan"))
        elif r.nguon == "hah":
            ab, nh, cot = r.khoa.split("|")
            x = float(HAH[(HAH.thuoc == ab) & (HAH.nhanh == nh)][cot].iloc[0])
        elif r.nguon == "nhan_tho":
            x = NHAN_THO.get(r.khoa, float("nan"))
        elif r.nguon == "tai_lap":
            x = TAI_LAP.get(r.khoa, float("nan"))
        elif r.nguon == "cham":
            x = {"so_that": float((CH.outcome != "khong_phai_phep_thu").sum()),
                 "so_truot": float((CH.outcome == "truot").sum()),
                 "du_bao": float((1 - CH[CH.outcome != "khong_phai_phep_thu"].confidence / 100).sum())}[r.khoa]
        else:
            x = float("nan")
        cs = int(r.chu_so)
        x = x * float(r.he_so) if not la_nan(x) else x
        tinh = f"{x:.{cs}f}" if not la_nan(x) else "nan"
        kiem(f"trich {r.mo_ta}", tinh == r.gia_tri, f"tom tat {r.gia_tri} | tinh lai {tinh}")
        kiem(f"trich co trong van ban {r.mo_ta}", r.gia_tri.replace(".", ",") in txt or r.gia_tri in txt,
             f"{r.gia_tri} khong thay trong SUMMARY_VI.md")
    print(f"  {len(S)} so trich da kiem")
    # bang cu doi moi in trong ban tom tat: moi dong phai khop so tinh lai
    CM = pd.read_csv(D / "ham_cu_moi.csv").set_index(["ma", "con_so"])
    n_dong = 0
    for dong in txt.splitlines():
        o = [x.strip() for x in dong.strip().strip("|").split("|")]
        if len(o) != 6 or not o[0][:3] in ("HO.", "HS.", "HY.", "H5."):
            continue
        k = f"{o[0]} {o[1]}"
        cs = int(CM.loc[(o[0], o[1]), "chu_so_in"])
        for cot, ten in [(2, "cu"), (3, "moi")]:
            x = so[ten].get(k, float("nan"))
            mong = f"{x:.{cs}f}".replace(".", ",") if not la_nan(x) else ""
            kiem(f"bang tom tat {k} {ten}", o[cot] == mong, f"tom tat '{o[cot]}' | tinh lai '{mong}'")
        n_dong += 1
    kiem("bang tom tat co dong", n_dong >= 40, f"{n_dong} dong")
    print(f"  {n_dong} dong bang cu doi moi trong ban tom tat da kiem")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    pb = buoc1()
    so, kq, ket = buoc2_4(pb)
    if "--nhanh" not in sys.argv:
        buoc5()
    buoc6(so)
    print()
    if LOI:
        print(f"CO {len(LOI)} CHO LECH")
        for x in LOI[:40]:
            print("  " + x)
    else:
        print("TAT CA KHOP")
