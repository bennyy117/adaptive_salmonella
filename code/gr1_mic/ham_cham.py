"""Dot HAM, buoc cham: bang cu doi moi cho moi con so dau bai cua HO, HS, HY, roi cham du doan.

Chot truoc o results/mic_nhan_dung_20270222/PREREGISTRATION_HAM.md. Phep gop chep dung tu
cham_ho.py, cham_hs.py, cham_hy.py, hinh_bai2.py (Hinh 1, Hinh 2) va hinh5_bai2.py (Hinh 5A).
Cung mot ham gop chay tren tep theo o CU va tep theo o MOI, nen moi chenh lech chi den tu nhan.

  /c/Python313/python.exe code/gr1_mic/ham_cham.py > results/mic_nhan_dung_20270222/cham_ham.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_nhan_dung_20270222"
CU = {"HO": ROOT / "results/mic_can_tren_20270203/ho_theo_o.csv",
      "HS": ROOT / "results/mic_doi_muc_tieu_20270207/hs_theo_o.csv",
      "HY": ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv"}
MOI = {"HO": OUT / "ho_theo_o.csv", "HS": OUT / "hs_theo_o.csv", "HY": OUT / "hy_theo_o.csv"}
DOI_NHAN = ["cefoxitin", "sulfisoxazole"]
NH_HY = ["00", "01", "10", "11"]
NH_HS = ["A", "B", "C", "D", "E"]
# Hai diem Hinh 5A KHONG chay lai o dot nay (tu dot khac, nhan cu): gradient boosting, relaxed PO.
H5_KHAC = {"gradient boosting": (1.011, 0.053), "relaxed proportional odds": (1.922, 0.677)}


# ----------------------------------------------------------------------------- HO
def ho_bang(F):
    """Y het cham_ho.main: bang theo thuoc."""
    dem = F.groupby("thuoc").size()
    F = F[F.thuoc.isin(dem[dem >= 5].index)]

    def gop(c, w="n_te"):
        g = F[F[c].notna()] if c in F.columns else F.iloc[0:0]
        if not len(g):
            return pd.Series(dtype=float)
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()

    return pd.DataFrame({
        "phu": gop("phu_cheo"), "vo_dung": gop("vo_dung_cheo"),
        "phu_chuan": gop("phu_chuan"), "U_tb": gop("U_tb_cheo"),
        "phu_khang": gop("phu_khang_cheo", "n_khang"),
        "ti_chac_nhay": gop("ti_chac_nhay_cheo"),
        "sai_chac_nhay": gop("sai_chac_nhay_cheo", "n_chac_nhay_cheo"),
        "vme": gop("vme_cheo", "n_khang"),
        "n_khang": F.groupby("thuoc").n_khang.sum(),
        "n_chac": F.groupby("thuoc").n_chac_nhay_cheo.sum(),
    })


def ho_so(F, pb):
    """Con so dau bai cua HO. pb: do pho bien theo thuoc (Hinh 1, moi bo gen co thuoc)."""
    T = ho_bang(F)
    D = pd.DataFrame({"do_pho_bien": pb, "bo_sot": T.vme, "n_khang": T.n_khang}).dropna()
    D = D.sort_values("do_pho_bien")
    g = F[F.vme_cheo.notna()]
    s = {"HO.1 do phu trung binh": T.phu.mean(),
         "HO.1 vo dung trung binh": T.vo_dung.mean(),
         "HO.1 ti le chac nhay trung binh": T.ti_chac_nhay.mean(),
         "HO.3 bo sot trung binh theo thuoc": T.vme.mean(),
         "HO.3 bo sot gop theo bo gen": g.n_vme_cheo.sum() / g.n_khang.sum(),
         "HO.3 ca khang trong o co bo sot": float(g.n_khang.sum()),
         "HO.3 ca khang tren tap o": float(F.n_khang.sum()),
         "HO.3 so thuoc co bo sot": float(T.vme.notna().sum())}
    s["HO.3 ti so theo thuoc / gop"] = s["HO.3 bo sot trung binh theo thuoc"] / s["HO.3 bo sot gop theo bo gen"]
    for ab, v in g.groupby("thuoc").n_khang.sum().items():
        s[f"HO.3 ca khang trong o co bo sot {ab}"] = float(v)
    for ab, r in D.iterrows():
        s[f"HO.2 pho bien {ab}"] = r.do_pho_bien
        s[f"HO.2 bo sot {ab}"] = r.bo_sot
        s[f"HO.2 ca khang {ab}"] = r.n_khang
    return s, T, D


# ----------------------------------------------------------------------------- HS
def hs_bang(F):
    """Y het cham_hs.main: bang theo thuoc."""
    def gop(c, w):
        if c not in F.columns:
            return pd.Series(dtype=float)
        gg = F[F[c].notna() & F[w].notna()]
        if not len(gg):
            return pd.Series(dtype=float)
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    T = pd.DataFrame(index=pd.Index(sorted(F.thuoc.unique()), name="thuoc"))
    for n in NH_HS:
        T[f"bo_sot_{n}"] = gop(f"bo_sot_{n}", "n_khang")
    for n in NH_HS:
        T[f"chac_{n}"] = gop(f"ti_chac_{n}", "n_te")
        T[f"phu_{n}"] = gop(f"phu_{n}", "n_te")
    T["n_khang"] = F.groupby("thuoc").n_khang.sum()
    return T


def hs_du(T):
    du = T[T.bo_sot_A.notna() & T.bo_sot_D.notna() & (T.n_khang >= 20)].copy()
    for n in NH_HS:
        bad = du.index[du[f"chac_{n}"] < 0.50]
        if len(bad):
            du.loc[bad, f"bo_sot_{n}"] = np.nan
    return du[du[[f"bo_sot_{n}" for n in NH_HS]].notna().all(axis=1)]


def hs_so(F):
    T = hs_bang(F)
    du = hs_du(T)
    s = {"HS.0 so thuoc trong tap du": float(len(du))}
    for n in NH_HS:
        s[f"HS.1 bo sot {n}"] = du[f"bo_sot_{n}"].mean()
    for n in NH_HS:
        s[f"HS.2 ti le chac {n}"] = du[f"chac_{n}"].mean()
    s["HS.2 khoang cach chac B - D"] = s["HS.2 ti le chac B"] - s["HS.2 ti le chac D"]
    s["HS.2 loi goi mat cua chot chan A - D"] = s["HS.2 ti le chac A"] - s["HS.2 ti le chac D"]
    S = T[T.bo_sot_A.notna()]                      # y het hinh_bai2.hinh_2
    for n in ["A", "B", "D", "E"]:
        s[f"HS.3 Hinh 2 bo sot {n}"] = S[f"bo_sot_{n}"].mean()
        s[f"HS.3 Hinh 2 dam quyet {n}"] = S[f"chac_{n}"].mean()
    for ab in ["chloramphenicol", "nalidixic acid", "cefoxitin", "sulfisoxazole"]:
        if ab in T.index:
            for n in ["A", "B", "D", "E"]:
                s[f"HS.4 {ab} bo sot {n}"] = T.loc[ab, f"bo_sot_{n}"]
    return s, T, du


# ----------------------------------------------------------------------------- HY
def hy_bang(F):
    """Y het cham_hy.main: chan nghiem suy bien roi bang theo thuoc."""
    vd = [f"vd_{n}" for n in NH_HY]
    ch = [f"chac_{n}" for n in NH_HY]
    bo = (F[vd] > 0.50).any(axis=1) | (F[ch] < 0.50).any(axis=1)
    G = F[~bo].copy()

    def gop(c, w):
        gg = G[G[c].notna() & G[w].notna()]
        if not len(gg):
            return pd.Series(dtype=float)
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()

    T = pd.DataFrame(index=pd.Index(sorted(G.thuoc.unique()), name="thuoc"))
    for n in NH_HY:
        T[f"phu_{n}"] = gop(f"phu_{n}", "n_te")
        T[f"rong_{n}"] = gop(f"rong_{n}", "n_te")
        T[f"bo_sot_{n}"] = gop(f"bo_sot_{n}", "n_khang")
        T[f"chac_{n}"] = gop(f"chac_{n}", "n_te_all")
    T["n_khang"] = G.groupby("thuoc").n_khang.sum()
    o_bo = F[bo][["thuoc", "cham"]].apply(lambda r: f"{r.thuoc}|{r.cham}", axis=1).tolist()
    return T, o_bo


def hy_so(F):
    T, o_bo = hy_bang(F)
    mp = T[[f"phu_{n}" for n in NH_HY]].notna().all(axis=1)
    mb = T[[f"bo_sot_{n}" for n in NH_HY]].notna().all(axis=1) & (T.n_khang >= 20)
    P, B = T[mp], T[mb]
    s = {"HY.0 so o bi loc suy bien": float(len(o_bo)), "HY.0 so thuoc tap mp": float(mp.sum()),
         "HY.0 so thuoc tap B": float(mb.sum())}
    for n in NH_HY:
        s[f"HY.1 do phu {n}"] = P[f"phu_{n}"].mean()
    for n in NH_HY:
        s[f"HY.2 bo sot {n}"] = B[f"bo_sot_{n}"].mean()
    for n in NH_HY:
        s[f"HY.3 ti le chac {n}"] = B[f"chac_{n}"].mean()
    for n in ["01", "10", "11"]:
        s[f"HY.3 loi goi mat {n}"] = s["HY.3 ti le chac 00"] - s[f"HY.3 ti le chac {n}"]
    for n in NH_HY:
        s[f"HY.4 so muc {n}"] = P[f"rong_{n}"].mean()
    s["HY.4 so muc them 11 - 00"] = s["HY.4 so muc 11"] - s["HY.4 so muc 00"]
    d_dong_phu = (P.phu_10 + P.phu_11) / 2 - (P.phu_00 + P.phu_01) / 2
    d_lop_phu = (P.phu_01 + P.phu_11) / 2 - (P.phu_00 + P.phu_10) / 2
    d_lop_bo = (B.bo_sot_01 + B.bo_sot_11) / 2 - (B.bo_sot_00 + B.bo_sot_10) / 2
    d_dong_bo = (B.bo_sot_10 + B.bo_sot_11) / 2 - (B.bo_sot_00 + B.bo_sot_01) / 2
    tt = ((B.bo_sot_11 - B.bo_sot_10) - (B.bo_sot_01 - B.bo_sot_00)).mean()
    s.update({"HY.5 DONG len do phu": d_dong_phu.mean(), "HY.5 LOP cheo len do phu": d_lop_phu.mean(),
              "HY.5 LOP len bo sot": d_lop_bo.mean(), "HY.5 DONG cheo len bo sot": d_dong_bo.mean(),
              "HY.5 tuong tac len bo sot": tt})
    s["HY.6 thuoc dat danh nghia 00"] = float((P.phu_00 >= 0.90).sum())
    s["HY.6 thuoc dat danh nghia 11"] = float((P.phu_11 >= 0.90).sum())
    s["HY.6 ti so bo sot 00 / 11"] = s["HY.2 bo sot 00"] / s["HY.2 bo sot 11"]
    for n in ["01", "10", "11"]:
        s[f"HY.7 gia {n}"] = abs((s["HY.3 ti le chac 00"] - s[f"HY.3 ti le chac {n}"])
                                 / (s["HY.2 bo sot 00"] - s[f"HY.2 bo sot {n}"]))
        s[f"HY.7 ti so be rong {n}"] = s[f"HY.4 so muc {n}"] / s["HY.4 so muc 00"]
    s["HY.7 ti so gia 10 / 01"] = s["HY.7 gia 10"] / s["HY.7 gia 01"]
    # cham lai du doan cu cua HY tren tap nay (mo ta)
    ket = {"HY1": int((d_dong_phu > 0).sum()) >= 7,
           "HY4": abs(d_lop_phu.mean()) < abs(d_dong_phu.mean()) / 3,
           "HY2": int((d_lop_bo < 0).sum()) >= 4,
           "HY3": abs(d_dong_bo.mean()) < abs(d_lop_bo.mean()) / 3,
           "HY5": abs(tt) < abs(d_lop_bo.mean()) / 2,
           "HY6": (T[mp][[f"phu_{n}" for n in NH_HY]].mean().idxmax() == "phu_11")
           and (B[[f"bo_sot_{n}" for n in NH_HY]].mean().idxmin() == "bo_sot_11")}
    s["HY.8 HY1 so thuoc DONG tang do phu"] = float((d_dong_phu > 0).sum())
    s["HY.8 HY2 so thuoc LOP giam bo sot"] = float((d_lop_bo < 0).sum())
    return s, T, B, ket, o_bo


# ----------------------------------------------------------------------------- tien ich
def dong_nhat(dot, A, B, cot, chi_thuoc=None):
    """Sai khac lon nhat theo o giua tep cu A va tep moi B, tren cac cot cho truoc."""
    k = ["thuoc", "cham"]
    J = A.merge(B, on=k, suffixes=("_cu", "_moi"), how="outer", indicator=True)
    thieu = int((J._merge != "both").sum())
    J = J[J._merge == "both"]
    if chi_thuoc is not None:
        J = J[J.thuoc.isin(chi_thuoc)]
    m = 0.0
    for c in cot:
        a, b = J[f"{c}_cu"].astype(float), J[f"{c}_moi"].astype(float)
        nan_lech = int((a.isna() != b.isna()).sum())
        d = (a - b).abs().max()
        m = max(m, 0.0 if np.isnan(d) else float(d), float("inf") if nan_lech else 0.0)
    return m, len(J), thieu


IN = {  # gia tri ban thao in, de kiem phep gop (D3). chu so = so chu so thap phan ban thao in
    "HO.1 do phu trung binh": ("0.9029", 4), "HO.1 vo dung trung binh": ("0.101", 3),
    "HO.1 ti le chac nhay trung binh": ("0.849", 3),
    "HO.3 bo sot trung binh theo thuoc": ("0.323", 3), "HO.3 bo sot gop theo bo gen": ("0.103", 3),
    "HO.2 pho bien nalidixic acid": ("0.014", 3), "HO.2 bo sot nalidixic acid": ("1.000", 3),
    "HO.2 pho bien chloramphenicol": ("0.039", 3), "HO.2 bo sot chloramphenicol": ("0.5625", 4),
    "HO.2 pho bien cefoxitin": ("0.079", 3), "HO.2 bo sot cefoxitin": ("0.023", 3),
    "HO.2 pho bien amoxicillin/clavulanic acid": ("0.094", 3),
    "HO.2 bo sot amoxicillin/clavulanic acid": ("0.014", 3),
    "HO.2 pho bien gentamicin": ("0.153", 3), "HO.2 bo sot gentamicin": ("0.016", 3),
    "HS.1 bo sot A": ("0.323", 3), "HS.1 bo sot B": ("0.039", 3), "HS.1 bo sot D": ("0.085", 3),
    "HS.1 bo sot E": ("0.0297", 4), "HS.2 ti le chac B": ("0.878", 3),
    "HS.2 ti le chac D": ("0.858", 3),
    "HS.2 loi goi mat cua chot chan A - D": ("0.029", 3), "HS.4 chloramphenicol bo sot D": ("0.000", 3),
    "HS.4 nalidixic acid bo sot D": ("0.389", 3),
    "HY.1 do phu 00": ("0.843", 3), "HY.1 do phu 01": ("0.842", 3), "HY.1 do phu 10": ("0.917", 3),
    "HY.1 do phu 11": ("0.919", 3), "HY.2 bo sot 00": ("0.331", 3), "HY.2 bo sot 01": ("0.038", 3),
    "HY.2 bo sot 10": ("0.147", 3), "HY.2 bo sot 11": ("0.028", 3),
    "HY.3 loi goi mat 01": ("0.0080", 4), "HY.3 loi goi mat 10": ("0.0437", 4),
    "HY.3 loi goi mat 11": ("0.053", 3), "HY.4 so muc 00": ("2.15", 2), "HY.4 so muc 10": ("2.68", 2),
    "HY.4 so muc them 11 - 00": ("0.78", 2), "HY.5 DONG len do phu": ("0.0754", 4),
    "HY.5 LOP cheo len do phu": ("0.0005", 4), "HY.5 tuong tac len bo sot": ("0.1746", 4),
    "HY.6 thuoc dat danh nghia 00": ("1", 0), "HY.6 thuoc dat danh nghia 11": ("6", 0),
    "HY.6 ti so bo sot 00 / 11": ("12", 0),
    "HY.7 gia 01": ("0.027", 3), "HY.7 gia 10": ("0.237", 3), "HY.7 ti so be rong 01": ("1.067", 3),
    "HY.7 ti so be rong 10": ("1.247", 3), "HY.7 ti so gia 10 / 01": ("8.7", 1),
}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 400)
    cu = {k: pd.read_csv(p) for k, p in CU.items()}
    co = {k: MOI[k].exists() for k in MOI}
    moi = {k: pd.read_csv(p) for k, p in MOI.items() if p.exists()}
    print("=== Tep moi co mat: " + ", ".join(f"{k} {'co' if v else 'KHONG'}" for k, v in co.items()))

    # ---------------- D1, D2: tai lap va phan khong phu thuoc nhan ----------------
    print("\n=== D1 tai lap (thuoc khong doi nhan, MOI cot) va D2 (cot khong dung nhan, MOI thuoc) ===")
    D12 = []
    for dot in moi:
        A, B = cu[dot], moi[dot]
        cot_so = [c for c in A.columns if c not in ("thuoc", "cham") and c in B.columns]
        khong_doi = sorted(set(A.thuoc) - set(DOI_NHAN))
        m1, n1, t1 = dong_nhat(dot, A, B, cot_so, khong_doi)
        if dot == "HO":
            cot2 = [c for c in A.columns if c.split("_")[0] in ("phu", "vo", "U", "ti", "sai")
                    and not c.startswith("phu_khang")] + [c for c in A.columns if c.startswith("n_chac")]
        elif dot == "HY":
            cot2 = [f"{a}_{n}" for n in ("00", "10") for a in ("phu", "rong", "vd", "chac")] + ["n_te", "n_te_all"]
        else:
            cot2 = ["phu_A", "phu_C", "phu_D", "vo_dung_A", "vo_dung_C", "vo_dung_D", "ti_chac_A", "ti_chac_C", "n_te"]
        m2, n2, t2 = dong_nhat(dot, A, B, cot2)
        D12.append(dict(dot=dot, D1_lech_max=m1, D1_so_o=n1, D2_lech_max=m2, D2_so_o=n2,
                        o_khong_khop=t1, D1=m1 <= 1e-9 and t1 == 0, D2=m2 <= 1e-9))
        print(f"  {dot}: D1 lech lon nhat {m1:.3g} tren {n1} o ({len(cot_so)} cot), o le {t1} -> "
              f"{'KHOP' if m1 <= 1e-9 and t1 == 0 else 'LECH'};  D2 lech lon nhat {m2:.3g} tren "
              f"{n2} o ({len(cot2)} cot) -> {'KHOP' if m2 <= 1e-9 else 'LECH'}")
    pd.DataFrame(D12).to_csv(OUT / "ham_tai_lap.csv", index=False)

    # ---------------- so dau bai, cu va moi ----------------
    PB = pd.read_csv(OUT / "kha_thi_pho_bien.csv", index_col=0)
    so_cu, so_moi, bang = {}, {}, {}
    s, Tc, Dc = ho_so(cu["HO"], PB.pho_bien_cu)
    so_cu.update(s)
    bang["HO_cu"], bang["H1_cu"] = Tc, Dc
    if "HO" in moi:
        s, Tm, Dm = ho_so(moi["HO"], PB.pho_bien_moi)
        so_moi.update(s)
        bang["HO_moi"], bang["H1_moi"] = Tm, Dm
        Tm.to_csv(OUT / "ho_theo_thuoc_ham.csv")
        Dm.to_csv(OUT / "hinh_1_data_nhan_dung.csv")
    s, Tc, duc = hs_so(cu["HS"])
    so_cu.update(s)
    bang["HS_cu"] = Tc
    if "HS" in moi:
        s, Tm, dum = hs_so(moi["HS"])
        so_moi.update(s)
        bang["HS_moi"] = Tm
        Tm.to_csv(OUT / "hs_theo_thuoc_ham.csv")
        pd.DataFrame([dict(nhanh=t, bo_sot=s[f"HS.3 Hinh 2 bo sot {n}"],
                           dam_quyet=s[f"HS.3 Hinh 2 dam quyet {n}"])
                      for n, t in [("A", "no fix"), ("B", "class weighted likelihood"),
                                   ("D", "decision layer guard"), ("E", "both")]]).to_csv(
            OUT / "hinh_2_data_nhan_dung.csv", index=False)
    s, Tc, Bc, ket_cu, obc = hy_so(cu["HY"])
    so_cu.update(s)
    bang["HY_cu"] = Tc
    ket_moi, obm = None, None
    if "HY" in moi:
        s, Tm, Bm, ket_moi, obm = hy_so(moi["HY"])
        so_moi.update(s)
        bang["HY_moi"] = Tm
        Tm.to_csv(OUT / "hy_theo_thuoc_ham.csv")

    # ---------------- D3: so cu doc lai co khop ban thao in ----------------
    print("\n=== D3 so cu (tinh lai tu tep theo o cu) so voi so ban thao in ===")
    d3 = []
    for k, (v, cs) in IN.items():
        x = so_cu.get(k, np.nan)
        ok = abs(x - float(v)) <= 0.5 * 10 ** (-cs) + 1e-12 or (cs and abs(x - float(v)) <= 10 ** (-cs) + 1e-12)
        d3.append(dict(con_so=k, cu=x, ban_thao_in=v, khop=bool(ok)))
    D3 = pd.DataFrame(d3)
    print(D3.to_string(index=False))
    print(f"  D3: {int(D3.khop.sum())} / {len(D3)} khop (mot don vi o chu so cuoi ban thao in)")

    # ---------------- bang cu doi moi ----------------
    rows = []
    for k in sorted(set(so_cu) | set(so_moi), key=lambda x: (x.split(" ")[0], x)):
        a, b = so_cu.get(k, np.nan), so_moi.get(k, np.nan)
        cs = IN[k][1] if k in IN else (0 if any(w in k for w in ("ca khang", "so thuoc", "so o",
                                                                "dat danh nghia")) else 4)
        ra = f"{a:.{cs}f}" if pd.notna(a) else ""
        rb = f"{b:.{cs}f}" if pd.notna(b) else ""
        rows.append(dict(ma=k.split(" ")[0], con_so=k[len(k.split(" ")[0]) + 1:], cu=a, moi=b,
                         chenh=(b - a) if pd.notna(a) and pd.notna(b) else np.nan,
                         chu_so_in=cs, in_cu=ra, in_moi=rb,
                         dich_chuyen=("moi" if pd.isna(a) and pd.notna(b) else
                                      "mat" if pd.notna(a) and pd.isna(b) else
                                      "khong doi" if ra == rb else "co"),
                         ban_thao_in=IN[k][0] if k in IN else ""))
    CM = pd.DataFrame(rows)
    CM.to_csv(OUT / "ham_cu_moi.csv", index=False)
    print("\n=== BANG CU DOI MOI (moi con so dau bai) ===")
    print(CM[["ma", "con_so", "in_cu", "in_moi", "dich_chuyen", "ban_thao_in"]].to_string(index=False))

    # ---------------- K: ket luan ban thao, tinh tren cu va moi ----------------
    def ket_luan(s, ket, H1):
        k = {}
        if "HO.3 bo sot trung binh theo thuoc" in s and H1 is not None:
            cao = H1[H1.do_pho_bien >= 0.05]
            hai = H1.bo_sot.sort_values(ascending=False).index[:2]
            k["K1"] = (cao.bo_sot >= 0.10).any() or set(hai) != {"nalidixic acid", "chloramphenicol"}
            k["K2"] = s["HO.3 bo sot trung binh theo thuoc"] < 2 * s["HO.3 bo sot gop theo bo gen"]
        if "HS.1 bo sot B" in s:
            k["K3"] = s["HS.1 bo sot B"] >= s["HS.1 bo sot D"]
            k["K4"] = s["HS.2 ti le chac B"] <= s["HS.2 ti le chac D"]
            k["K5"] = min(NH_HS, key=lambda n: s[f"HS.1 bo sot {n}"]) != "E"
        if ket is not None:
            k["K6"] = not (ket["HY1"] and ket["HY4"])
            k["K7"] = s["HY.7 ti so gia 10 / 01"] < 3
            k["K8"] = s["HY.5 tuong tac len bo sot"] <= 0
            k["K9"] = not ket["HY6"]
            k["K10"] = (s["HY.6 ti so bo sot 00 / 11"] < 5) or (s["HY.3 loi goi mat 11"] > 0.10)
        return k
    K_cu = ket_luan(so_cu, ket_cu, bang["H1_cu"])
    K_moi = ket_luan(so_moi, ket_moi, bang.get("H1_moi"))
    print("\n=== Ket luan ban thao: LAT hay GIU (tren nhan cu, roi nhan dung) ===")
    KL = []
    for k in [f"K{i}" for i in range(1, 11)]:
        a, b = K_cu.get(k), K_moi.get(k)
        KL.append(dict(ket_luan=k, nhan_cu=("LAT" if a else "GIU") if a is not None else "",
                       nhan_dung=("LAT" if b else "GIU") if b is not None else "khong tinh duoc"))
        print(f"  {k}: nhan cu {KL[-1]['nhan_cu']:4s}  nhan dung {KL[-1]['nhan_dung']}")
    pd.DataFrame(KL).to_csv(OUT / "ham_ket_luan.csv", index=False)
    if ket_moi is not None:
        print("\n=== Du doan cu cua HY, cham lai tren nhan dung (mo ta) ===")
        for k in ["HY1", "HY2", "HY3", "HY4", "HY5", "HY6"]:
            print(f"  {k}: nhan cu {'DAT' if ket_cu[k] else 'TRUOT'}  nhan dung "
                  f"{'DAT' if ket_moi[k] else 'TRUOT'}")
        print(f"  o bi loc suy bien, nhan cu ({len(obc)}): {obc}")
        print(f"  o bi loc suy bien, nhan dung ({len(obm)}): {obm}")

    # ---------------- Hinh 5A, sau khi thay hai diem HY ----------------
    if ket_moi is not None:
        h5 = pd.DataFrame([
            dict(nhan="gradient boosting", ti_so=H5_KHAC["gradient boosting"][0],
                 gia=H5_KHAC["gradient boosting"][1], nguon="dot khac, nhan cu"),
            dict(nhan="class weighted likelihood", ti_so=so_moi["HY.7 ti so be rong 01"],
                 gia=so_moi["HY.7 gia 01"], nguon="HAM, nhan dung"),
            dict(nhan="pooled cross lineage plus weights", ti_so=so_moi["HY.7 ti so be rong 10"],
                 gia=so_moi["HY.7 gia 10"], nguon="HAM, nhan dung"),
            dict(nhan="relaxed proportional odds", ti_so=H5_KHAC["relaxed proportional odds"][0],
                 gia=H5_KHAC["relaxed proportional odds"][1], nguon="dot khac, nhan cu")])
        h5.to_csv(OUT / "hinh_5A_data_nhan_dung.csv", index=False)
        r, rho = pearsonr(h5.ti_so, h5.gia).statistic, spearmanr(h5.ti_so, h5.gia).statistic
        r0 = pearsonr([1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677]).statistic
        rho0 = spearmanr([1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677]).statistic
        so_cu["H5.1 Hinh 5A Pearson r (tron nhan)"], so_moi["H5.1 Hinh 5A Pearson r (tron nhan)"] = r0, r
        so_cu["H5.1 Hinh 5A Spearman rho (tron nhan)"], so_moi["H5.1 Hinh 5A Spearman rho (tron nhan)"] = rho0, rho
        print(f"\n=== Hinh 5A (hai diem HY moi, hai diem khac giu nhan cu: so sanh TRON NHAN) ===")
        print(h5.round(4).to_string(index=False))
        print(f"  Pearson r {r0:.3f} -> {r:.3f};  Spearman rho {rho0:.3f} -> {rho:.3f}")
        tai0 = float(np.polyval(np.polyfit([1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677], 1), 1.0))
        tai1 = float(np.polyval(np.polyfit(h5.ti_so.values, h5.gia.values, 1), 1.0))
        print(f"  duong thang tai ti so be rong 1: {tai0:.4f} -> {tai1:.4f}")
        thong = []
        for ten_, (x_, y_) in [("cu", ([1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677])),
                               ("moi", (list(h5.ti_so.values), list(h5.gia.values)))]:
            b_, a_ = np.polyfit(x_, y_, 1)
            bo1 = [pearsonr([x_[i] for i in range(4) if i != k], [y_[i] for i in range(4) if i != k]).statistic
                   for k in range(4)]
            thong.append({"do doc": b_, "he so tu do": a_, "Pearson p": pearsonr(x_, y_).pvalue,
                          "Spearman p": spearmanr(x_, y_).pvalue, "r bo mot diem nho nhat": min(bo1),
                          "r bo mot diem lon nhat": max(bo1)})
        IN5 = {"do doc": "0.712", "he so tu do": "-0.686", "Pearson p": "0.007", "Spearman p": "0.200",
               "r bo mot diem nho nhat": "0.942", "r bo mot diem lon nhat": "0.999"}
        for k_ in thong[0]:
            a0, a1 = thong[0][k_], thong[1][k_]
            CM = pd.concat([CM, pd.DataFrame([dict(
                ma="H5.1", con_so=f"Hinh 5A {k_} (tron nhan)", cu=a0, moi=a1, chenh=a1 - a0, chu_so_in=3,
                in_cu=f"{a0:.3f}", in_moi=f"{a1:.3f}",
                dich_chuyen="khong doi" if f"{a0:.3f}" == f"{a1:.3f}" else "co",
                ban_thao_in=IN5[k_])])], ignore_index=True)
            print(f"  {k_}: {a0:.4f} -> {a1:.4f}")
        CM = pd.concat([CM, pd.DataFrame([
            dict(ma="H5.1", con_so="Hinh 5A Pearson r (tron nhan)", cu=r0, moi=r, chenh=r - r0,
                 chu_so_in=3, in_cu=f"{r0:.3f}", in_moi=f"{r:.3f}",
                 dich_chuyen="khong doi" if f"{r0:.3f}" == f"{r:.3f}" else "co", ban_thao_in=""),
            dict(ma="H5.1", con_so="Hinh 5A Spearman rho (tron nhan)", cu=rho0, moi=rho,
                 chenh=rho - rho0, chu_so_in=3, in_cu=f"{rho0:.3f}", in_moi=f"{rho:.3f}",
                 dich_chuyen="khong doi" if f"{rho0:.3f}" == f"{rho:.3f}" else "co",
                 ban_thao_in=""),
            dict(ma="H5.1", con_so="Hinh 5A duong thang tai ti so 1 (tron nhan)", cu=tai0, moi=tai1,
                 chenh=tai1 - tai0, chu_so_in=3, in_cu=f"{tai0:.3f}", in_moi=f"{tai1:.3f}",
                 dich_chuyen="khong doi" if f"{tai0:.3f}" == f"{tai1:.3f}" else "co",
                 ban_thao_in="0.027")])], ignore_index=True)

    CM.to_csv(OUT / "ham_cu_moi.csv", index=False)

    # ---------------- cham du doan ----------------
    print("\n=== CHAM DU DOAN HAM ===")
    C = []

    def ghi(pid, conf, cond, note, can=None):
        if can is not None and not can:
            out = "khong_phai_phep_thu"
        else:
            out = "dat" if cond else "truot"
        C.append(dict(pred_id=pid, confidence=conf, outcome=out, note=note))
        print(f"  {pid} ({conf}%): {out.upper()}  {note}")

    m, c = so_moi, so_cu
    co_ho, co_hs, co_hy = "HO" in moi, "HS" in moi, "HY" in moi
    if co_ho:
        H1m = bang["H1_moi"]
        sv = m.get("HO.2 bo sot sulfisoxazole", np.nan)
        cao = H1m[H1m.do_pho_bien >= 0.05]
        ghi("HAM1", 80, (sv <= 0.05) and bool((cao.bo_sot < 0.10).all()),
            f"sulfisoxazole bo sot {sv:.4f} (pho bien {m.get('HO.2 pho bien sulfisoxazole', np.nan):.4f}); "
            f"lon nhat o thuoc pho bien >= 0,05: {cao.bo_sot.max():.4f}", can=pd.notna(sv))
        cf = m["HO.2 bo sot cefoxitin"]
        ghi("HAM2", 60, (cf > c["HO.2 bo sot cefoxitin"]) and (cf < 0.10),
            f"cefoxitin bo sot {c['HO.2 bo sot cefoxitin']:.4f} -> {cf:.4f}")
        a3, b3 = m["HO.3 bo sot trung binh theo thuoc"], m["HO.3 bo sot gop theo bo gen"]
        ghi("HAM3", 80, (0.25 <= a3 <= 0.30) and (0.06 <= b3 <= 0.09) and (a3 >= 2 * b3),
            f"theo thuoc {a3:.4f}, gop {b3:.4f}, ti so {a3 / b3:.2f}")
        ks = ["HO.1 do phu trung binh", "HO.1 vo dung trung binh", "HO.1 ti le chac nhay trung binh"] + \
             [f"HO.2 bo sot {x}" for x in ["nalidixic acid", "chloramphenicol",
                                          "amoxicillin/clavulanic acid", "gentamicin"]]
        ok4 = all(round(m[x], 4) == round(c[x], 4) for x in ks)
        ghi("HAM4", 95, ok4, "bay so: " + "; ".join(f"{round(c[x], 4)}->{round(m[x], 4)}" for x in ks))
    else:
        for pid, conf in [("HAM1", 80), ("HAM2", 60), ("HAM3", 80), ("HAM4", 95)]:
            ghi(pid, conf, False, "HO chua chay xong", can=False)
    if co_hs:
        ab = ["A", "B", "D", "E"]
        giam = all(m[f"HS.1 bo sot {n}"] < c[f"HS.1 bo sot {n}"] for n in ab)
        thu_tu = m["HS.1 bo sot E"] < m["HS.1 bo sot B"] < m["HS.1 bo sot D"] < m["HS.1 bo sot A"]
        ghi("HAM5", 75, giam and thu_tu,
            "; ".join(f"{n} {c[f'HS.1 bo sot {n}']:.4f}->{m[f'HS.1 bo sot {n}']:.4f}" for n in ab)
            + f"; {int(m['HS.0 so thuoc trong tap du'])} thuoc")
        g0, g1 = c["HS.2 khoang cach chac B - D"], m["HS.2 khoang cach chac B - D"]
        ghi("HAM6", 70, (g1 > 0) and (g1 > g0),
            f"chac B {m['HS.2 ti le chac B']:.4f}, D {m['HS.2 ti le chac D']:.4f}; khoang cach {g0:.4f}->{g1:.4f}")
    else:
        for pid, conf in [("HAM5", 75), ("HAM6", 70)]:
            ghi(pid, conf, False, "HS chua chay xong", can=False)
    if co_hy:
        ok7 = (round(m["HY.1 do phu 00"], 4) == round(c["HY.1 do phu 00"], 4)
               and round(m["HY.1 do phu 10"], 4) == round(c["HY.1 do phu 10"], 4)
               and abs(m["HY.1 do phu 01"] - c["HY.1 do phu 01"]) <= 0.005
               and abs(m["HY.1 do phu 11"] - c["HY.1 do phu 11"]) <= 0.005)
        ghi("HAM7", 75, ok7, "; ".join(f"{n} {c[f'HY.1 do phu {n}']:.4f}->{m[f'HY.1 do phu {n}']:.4f}"
                                       for n in NH_HY))
        kh = {"00": (0.26, 0.30), "01": (0.025, 0.040), "10": (0.11, 0.14), "11": (0.018, 0.030)}
        ok8 = all((m[f"HY.2 bo sot {n}"] < c[f"HY.2 bo sot {n}"])
                  and (kh[n][0] <= m[f"HY.2 bo sot {n}"] <= kh[n][1]) for n in NH_HY)
        ghi("HAM8", 70, ok8, "; ".join(f"{n} {c[f'HY.2 bo sot {n}']:.4f}->{m[f'HY.2 bo sot {n}']:.4f}"
                                       for n in NH_HY) + f"; tap B {int(m['HY.0 so thuoc tap B'])} thuoc")
        ghi("HAM9", 90, ket_moi["HY1"] and ket_moi["HY4"],
            f"HY1 {int(m['HY.8 HY1 so thuoc DONG tang do phu'])}/{int(m['HY.0 so thuoc tap mp'])}; "
            f"HY4 |{m['HY.5 LOP cheo len do phu']:+.4f}| vs {abs(m['HY.5 DONG len do phu']) / 3:.4f}")
        ghi("HAM10", 65, ket_moi["HY6"],
            f"do phu 10 {m['HY.1 do phu 10']:.4f}, 11 {m['HY.1 do phu 11']:.4f}; bo sot 01 "
            f"{m['HY.2 bo sot 01']:.4f}, 11 {m['HY.2 bo sot 11']:.4f}")
        ghi("HAM11", 80, (m["HY.5 tuong tac len bo sot"] > 0.10) and (m["HY.5 DONG cheo len bo sot"] < 0)
            and (not ket_moi["HY3"]) and (not ket_moi["HY5"]),
            f"tuong tac {m['HY.5 tuong tac len bo sot']:+.4f}; DONG cheo {m['HY.5 DONG cheo len bo sot']:+.4f}; "
            f"HY3 {'DAT' if ket_moi['HY3'] else 'TRUOT'}, HY5 {'DAT' if ket_moi['HY5'] else 'TRUOT'}")
        ghi("HAM12", 60, (0.020 <= m["HY.7 gia 01"] <= 0.040) and abs(m["HY.7 ti so be rong 01"] - 1.067) <= 0.010,
            f"gia 01 {c['HY.7 gia 01']:.4f}->{m['HY.7 gia 01']:.4f}; ti so be rong 01 "
            f"{c['HY.7 ti so be rong 01']:.4f}->{m['HY.7 ti so be rong 01']:.4f}")
        ghi("HAM13", 70, (m["HY.7 gia 10"] > c["HY.7 gia 10"]) and (0.26 <= m["HY.7 gia 10"] <= 0.31)
            and f"{m['HY.7 ti so be rong 10']:.3f}" == "1.247",
            f"gia 10 {c['HY.7 gia 10']:.4f}->{m['HY.7 gia 10']:.4f}; ti so be rong 10 "
            f"{c['HY.7 ti so be rong 10']:.4f}->{m['HY.7 ti so be rong 10']:.4f}")
        ghi("HAM14", 55, m["HY.7 ti so gia 10 / 01"] > 8.7,
            f"ti so gia {c['HY.7 ti so gia 10 / 01']:.2f}->{m['HY.7 ti so gia 10 / 01']:.2f}")
        ghi("HAM14b", 90, m["HY.7 ti so gia 10 / 01"] >= 5,
            f"ti so gia {m['HY.7 ti so gia 10 / 01']:.2f}; can >= 5")
        ghi("HAM15", 80, (m["HY.6 thuoc dat danh nghia 00"] == 1) and (m["HY.6 thuoc dat danh nghia 11"] == 6)
            and int(m["HY.0 so thuoc tap mp"]) == 7,
            f"00 {int(m['HY.6 thuoc dat danh nghia 00'])}/{int(m['HY.0 so thuoc tap mp'])}, "
            f"11 {int(m['HY.6 thuoc dat danh nghia 11'])}/{int(m['HY.0 so thuoc tap mp'])}")
    else:
        for pid, conf in [("HAM7", 75), ("HAM8", 70), ("HAM9", 90), ("HAM10", 65), ("HAM11", 80),
                          ("HAM12", 60), ("HAM13", 70), ("HAM14", 55), ("HAM14b", 90), ("HAM15", 80)]:
            ghi(pid, conf, False, "HY chua chay xong", can=False)
    du_k = all(K_moi.get(k) is not None for k in [f"K{i}" for i in range(1, 11)])
    lat = [k for k, v in K_moi.items() if v]
    ghi("HAM16", 70, du_k and not lat, f"lat: {lat if lat else 'khong'}", can=du_k)
    CH = pd.DataFrame(C)
    CH.to_csv(OUT / "ham_cham.csv", index=False)
    that = CH[CH.outcome != "khong_phai_phep_thu"]
    du_bao = float((1 - that.confidence / 100).sum())
    print(f"\n  {len(that)} phep thu, {int((that.outcome == 'truot').sum())} truot; du bao {du_bao:.2f}")

    # ---------------- bang theo thuoc cho sulfisoxazole va cefoxitin, cu va moi ----------------
    print("\n=== Chi tiet hai thuoc doi nhan ===")
    for dot in ["HO", "HS", "HY"]:
        if f"{dot}_moi" not in bang:
            continue
        A, B = bang[f"{dot}_cu"], bang[f"{dot}_moi"]
        i = [x for x in DOI_NHAN if x in B.index]
        cols = [x for x in B.columns if x.startswith(("bo_sot", "vme", "chac", "ti_chac", "phu", "rong", "n_khang"))]
        print(f"-- {dot}, nhan cu")
        print(A.reindex(i)[cols].round(4).to_string())
        print(f"-- {dot}, nhan dung")
        print(B.loc[i, cols].round(4).to_string())


if __name__ == "__main__":
    main()
