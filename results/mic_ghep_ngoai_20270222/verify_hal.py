"""Tinh lai DOC LAP moi con so dot HAL bao cao, chi tu cac tep CSV. In TAT CA KHOP neu moi so khop.

Khong import ma nao cua du an: chi pandas va numpy. Nguong CLSI, nhan khang dung (hah_kha_thi.nhan_khang
"kiem_duyet"), dinh nghia bon nhanh, cac dai luong va mười mot du doan viet lai tai day tu
PREREGISTRATION_HAL.md. Gan allele kiem lai o muc ma tran (tu hal_ky_hieu.csv va ban ghi sp_gene), kappa
tinh lai tu allele AMRFinderPlus (unified_raw_calls.csv va av_bang_allele.csv).

  /c/Python313/python.exe results/mic_ghep_ngoai_20270222/verify_hal.py
"""
from pathlib import Path
import json
import re
import sys

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
CLSI = {"amoxicillin/clavulanic acid": (8, 32), "chloramphenicol": (8, 32),
        "sulfisoxazole": (256, 512), "cefoxitin": (8, 32), "ciprofloxacin": (0.06, 1),
        "nalidixic acid": (16, 32), "gentamicin": (4, 16)}
MA = {"amoxicillin/clavulanic acid": "AUG", "cefoxitin": "FOX", "chloramphenicol": "CHL",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN", "sulfisoxazole": "FIS"}
BAY = list(MA.values())
MOI = ["Typhimurium", "Hadar", "Reading", "Schwarzengrund", "Derby", "I 4,[5],12:i:-", "Agona",
       "Senftenberg", "IIIa 18:z4,z23:-", "Muenchen"]
DC = ["Kentucky", "Heidelberg", "Enteritidis"]
KHONG_DOI = ["amoxicillin/clavulanic acid", "chloramphenicol", "ciprofloxacin", "gentamicin",
             "nalidixic acid"]
TIN = {"HAL1": 80, "HAL2": 75, "HAL3": 70, "HAL4": 65, "HAL5": 80, "HAL6": 70, "HAL7": 70,
       "HAL8": 65, "HAL9": 85, "HAL10": 60, "HAL11": 70}
SO = {}
LOI = []
SO_VN = r"-?\d{1,3}(?:\.\d{3})+(?:,\d+)?|-?\d+(?:,\d+)?"


def dat(ten, gt):
    SO[ten] = gt


def doc_so(s):
    return float(s.replace(".", "").replace(",", ".")), (len(s.split(",")[1]) if "," in s else 0)


def khop(gt, ky_vong):
    if isinstance(ky_vong, bool):
        return bool(gt) == ky_vong
    if isinstance(ky_vong, str) and re.fullmatch(SO_VN, ky_vong):
        x, d = doc_so(ky_vong)
        return abs(float(gt) - x) <= 0.5 * 10 ** -d + 1e-9
    return str(gt) == str(ky_vong)


def kiem(ten, ky_vong, in_ra=True):
    if ten not in SO:
        LOI.append(f"{ten}: khong duoc tinh lai")
        print(f"  THIEU {ten}")
        return False
    ok = khop(SO[ten], ky_vong)
    if not ok:
        LOI.append(f"{ten}: tinh lai {SO[ten]}, bao cao {ky_vong}")
    if in_ra:
        print(f"  {'khop' if ok else 'LECH'}  {ten}: bao cao {ky_vong}, tinh lai {SO[ten]}")
    return ok


def can(dk, mo_ta):
    if not dk:
        LOI.append(mo_ta)
    print(f"  {'dung' if dk else 'SAI '}  {mo_ta}")


def kappa(a, b):
    a, b = np.asarray(a, int), np.asarray(b, int)
    po = float(np.mean(a == b))
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return float((po - pe) / (1 - pe)) if pe < 1 else np.nan


def tach(s):
    out = set()
    for tok in str(s if isinstance(s, str) else "").strip('"').split(","):
        tok = tok.strip().strip('"')
        if tok:
            out.add(re.sub(r"=.*$", "", tok))
    return out


def nhan_dung(t, kind, r):
    lr = np.log2(r)
    return np.where(kind == 2, t + 1.0 >= lr, np.where(kind == 1, False, t >= lr)).astype(int)


def do(d, ten):
    y = d.khang.values.astype(bool)
    dat(f"{ten}_n", len(d))
    dat(f"{ten}_khang", int(y.sum()))
    for nh in ["R", "quy_tac", "ghep", "S"]:
        ch = d[f"v_{nh}"].values.astype(bool)
        dat(f"{ten}_chac_so_{nh}", int(ch.sum()))
        dat(f"{ten}_chac_{nh}", float(ch.mean()))
        dat(f"{ten}_sot_so_{nh}", int((ch & y).sum()))
        dat(f"{ten}_sot_{nh}", float((ch & y).sum() / y.sum()) if y.sum() else np.nan)
    mat = SO[f"{ten}_chac_so_R"] - SO[f"{ten}_chac_so_ghep"]
    bat = SO[f"{ten}_sot_so_R"] - SO[f"{ten}_sot_so_ghep"]
    dat(f"{ten}_mat_chac_so", int(mat))
    dat(f"{ten}_mat_chac", mat / len(d))
    dat(f"{ten}_bat_them", int(bat))
    dat(f"{ten}_gia", mat / bat if bat else np.nan)
    mn = int(((~y) & d.v_R.values.astype(bool) & ~d.v_ghep.values.astype(bool)).sum())
    dat(f"{ten}_mat_nhay_so", mn)
    dat(f"{ten}_gia_nhay", mn / len(d))
    dat(f"{ten}_troi", bool(SO[f"{ten}_sot_so_ghep"] <= SO[f"{ten}_sot_so_R"] and mn / len(d) <= 0.02))


def main():
    sys.stdout.reconfigure(encoding="utf-8")

    print("== A. thu tu thoi gian ==")
    mt = {f: (D / f).stat().st_mtime for f in ["QUY_TAC_ALLELE_HAL.md", "hal_dong_thuan.csv",
                                                "PREREGISTRATION_HAL.md", "hal_theo_bo_gen.csv"]}
    can(mt["QUY_TAC_ALLELE_HAL.md"] < mt["hal_dong_thuan.csv"], "quy tac gan allele viet truoc khi do dong thuan")
    can(mt["PREREGISTRATION_HAL.md"] < mt["hal_theo_bo_gen.csv"], "chot truoc khong sua sau khi co loi goi")

    print("\n== B. gan allele: ban ghi, ky hieu, ma tran, kappa ==")
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype=str)
    dat("sp_ban_ghi", len(sp))
    dat("sp_gene_trong", int(sp.gene.isna().sum()))
    dat("sp_ky_hieu_gene", int(sp.gene.dropna().nunique()))
    tep = [ROOT / "results/gr1_reannot_20261120/amrfinder_full_calls.tsv",
           ROOT / "results/gr1_reannot_20261120/amrfinder_calls.tsv",
           ROOT / "results/fis_amrfinderplus2026_calls.tsv"]
    acc = set(pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in tep]).loc[:, "Closest reference accession"].dropna())
    dat("sp_ban_ghi_ma_gap", int(sp.source_id.isin(acc).sum()))
    dat("sp_ma_gap", int(sp.source_id[sp.source_id.isin(acc)].nunique()))
    dat("sp_ma", int(sp.source_id.nunique()))
    KH = pd.read_csv(D / "hal_ky_hieu.csv", dtype=str)
    KH["ban_ghi"] = KH.ban_ghi.astype(int)
    for bt in ["A", "B"]:
        kg = KH[KH[f"thuoc_{bt}"] == "KHONG GAN"]
        co = kg[~kg.nhan.str.startswith("[san pham]")]
        dat(f"{bt}_khong_gan_ban_ghi", int(kg.ban_ghi.sum()))
        dat(f"{bt}_khong_gan_ky_hieu", len(co))
        dat(f"{bt}_khong_gan_ky_hieu_ban_ghi", int(co.ban_ghi.sum()))
        dat(f"{bt}_khong_ky_hieu_ban_ghi", int(kg.ban_ghi.sum() - co.ban_ghi.sum()))
    # ma tran tu bang ky hieu: moi ban ghi lay nhan nhu hal_allele (ky hieu, hoac '[san pham] ...')
    # kiem ma tran B bang cach dung lai tu ban ghi va bang ky hieu
    tr = pd.read_csv(D / "hal_bo_gen_huan_luyen.csv", dtype=str).genome_id.tolist()
    rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
    rc = rc[rc.cohort == "external"]
    Bc = pd.read_csv(ROOT / "results/gr1_catalog_20261208/av_bang_allele.csv", dtype=str)
    cat = {a: set(str(t).split()) if isinstance(t, str) else set() for a, t in zip(Bc.allele, Bc.thuoc)}
    am = {}
    for k, s in zip(rc.key.astype(str), rc.AMR_genotypes):
        am[k] = {c for a in tach(s) for c in cat.get(a, set())}
    tr = [g for g in tr if g in am]
    dat("kappa_n", len(tr))
    DT = pd.read_csv(D / "hal_dong_thuan.csv")
    for bt in ["A", "B"]:
        Mx = pd.read_csv(D / f"hal_allele_bo_gen_{bt}.csv", dtype={"genome_id": str}).set_index("genome_id")
        dat_ = 0
        ks = []
        for c in BAY:
            a = Mx.loc[tr, c].values
            b = np.array([int(c in am[g]) for g in tr])
            k = kappa(a, b)
            ks.append(k)
            dat(f"kappa_{bt}_{c}", k)
            dat(f"mang_bvbrc_{bt}_{c}", int(a.sum()))
            dat(f"mang_amr_{c}", int(b.sum()))
            dat_ += k >= 0.80
            ghi = DT[(DT.bien_the == bt) & (DT.ma == c)].kappa.iloc[0]
            if abs(ghi - k) > 1e-9:
                LOI.append(f"kappa {bt} {c}: tep {ghi}, tinh lai {k}")
        dat(f"kappa_{bt}_so_dat", int(dat_))
        dat(f"kappa_{bt}_tb", float(np.mean(ks)))
    chon = "B" if (SO["kappa_B_so_dat"] > SO["kappa_A_so_dat"] or (SO["kappa_B_so_dat"] == SO["kappa_A_so_dat"] and SO["kappa_B_tb"] > SO["kappa_A_tb"])) else "A"
    dat("bien_the_chon", chon)
    can(chon == "B", "bien the duoc chon theo quy tac viet truoc la B")

    print("\n== C. nhan dung va dem kha thi ==")
    T = pd.read_csv(D / "hal_theo_bo_gen.csv", dtype={"genome_id": str})
    dat("bo_gen_dong", len(T))
    r = T.thuoc.map(lambda a: CLSI[a][1]).values
    s = T.thuoc.map(lambda a: CLSI[a][0]).values
    y = nhan_dung(T.t.values, T.kind.values, r)
    can(bool((y == T.khang.values).all()), "nhan dung tinh lai trung cot khang o moi dong")
    can(bool(((T.t.values >= np.log2(r)).astype(int) == T.khang_cu.values).all()), "nhan cu tinh lai trung cot khang_cu")
    kind2 = np.where(T.sign.isin(["<=", "<"]), 1, np.where(T.sign.isin([">", ">="]), 2, 0))
    can(bool((kind2 == T.kind.values).all()), "kieu kiem duyet tinh lai tu dau")
    MB = pd.read_csv(D / "hal_allele_bo_gen_B.csv", dtype={"genome_id": str}).set_index("genome_id")
    mg = np.array([MB.at[g, MA[a]] for g, a in zip(T.genome_id, T.thuoc)])
    can(bool((mg == T.mang_allele.values).all()), "mang allele trung ma tran bien the B")
    for tap in ["moi", "doi_chung"]:
        d = T[T.tap == tap]
        dat(f"{tap}_khang_cu", int(d.khang_cu.sum()))
        dat(f"{tap}_fis_khang", int(d[d.thuoc == "sulfisoxazole"].khang.sum()))
        dat(f"{tap}_fox_them", int(d[d.thuoc == "cefoxitin"].khang.sum() - d[d.thuoc == "cefoxitin"].khang_cu.sum()))
        dat(f"{tap}_khong_mang", int(((d.khang == 1) & (d.mang_allele == 0)).sum()))
    can(set(T[T.tap == "moi"].nhom) == set(MOI), "mười nhom moi")
    can(set(T[T.tap == "doi_chung"].nhom) == set(DC), "ba nhom doi chung")

    print("\n== D. bon nhanh, tinh lai tu can tren ==")
    T["v_R"] = (T.muc_tren_R.values <= np.log2(s)).astype(int)
    T["v_S"] = (T.muc_tren_S.values <= np.log2(s)).astype(int)
    T["v_quy_tac"] = (T.mang_allele.values == 0).astype(int)
    T["v_ghep"] = T.v_R & T.v_quy_tac
    for nh in ["R", "S", "quy_tac", "ghep"]:
        can(bool((T[f"v_{nh}"] == T[f"chac_{nh}"]).all()), f"loi goi {nh} tinh lai trung cot trong tep")
    for tap in ["moi", "doi_chung"]:
        do(T[T.tap == tap], tap)
    Tm = T[T.tap == "moi"]
    for ab, d in Tm.groupby("thuoc"):
        do(d, f"thuoc_{MA[ab]}")
    for sv, d in Tm.groupby("nhom"):
        do(d, f"nhom_{sv}")
    for ab, d in T[T.tap == "doi_chung"].groupby("thuoc"):
        do(d, f"dc_thuoc_{MA[ab]}")
    dat("so_thuoc_troi", sum(int(SO[f"thuoc_{c}_troi"]) for c in BAY))
    dat("so_nhom_troi", sum(int(SO[f"nhom_{sv}_troi"]) for sv in MOI))
    dat("gia_nhay_max_thuoc", max(SO[f"thuoc_{c}_gia_nhay"] for c in BAY))
    dat("gia_nhay_max_nhom", max(SO[f"nhom_{sv}_gia_nhay"] for sv in MOI))
    bat = {c: SO[f"thuoc_{c}_bat_them"] for c in BAY}
    dat("bat_them_max_thuoc", max(bat.values()))
    kn = Tm[(Tm.khang == 1) & (Tm.mang_allele == 0)]
    dat("khong_mang_R_bat", int((kn.v_R == 0).sum()))
    dat("khong_mang_R_sot", int((kn.v_R == 1).sum()))

    print("\n== E. du doan ==")
    m = SO
    kq = {"HAL1": m["moi_sot_R"] <= 0.05, "HAL2": m["thuoc_FIS_sot_R"] <= 0.05,
          "HAL3": m["moi_sot_so_R"] > 49, "HAL4": m["moi_sot_ghep"] <= 0.0150,
          "HAL5": m["moi_mat_chac"] <= 0.02,
          "HAL6": (m["moi_gia"] <= 10) if m["moi_bat_them"] else (None if m["moi_mat_chac_so"] == 0 else False),
          "HAL7": m["so_thuoc_troi"] == 7, "HAL8": m["so_nhom_troi"] == 10,
          "HAL9": m["moi_sot_so_ghep"] < m["moi_sot_so_S"], "HAL10": m["doi_chung_sot_ghep"] <= 0.03,
          "HAL11": m["moi_sot_S"] <= 0.05}
    L = pd.read_csv(D / "ledger_rows.csv", dtype=str)
    can(list(L.columns) == ["round", "pred_id", "night", "confidence", "outcome", "prereg_file",
                            "outcome_source", "note"], "cot so cai dung thu tu")
    can(bool((L["round"] == "HAL").all() and (L.night == "91").all()), "round HAL, night 91")
    for pid, ok in kq.items():
        out = "khong_phai_phep_thu" if ok is None else ("dat" if ok else "truot")
        row = L[L.pred_id == pid]
        can(len(row) == 1 and row.outcome.iloc[0] == out and int(row.confidence.iloc[0]) == TIN[pid],
            f"{pid}: {out}, tin {TIN[pid]}")
    thu = [p for p in kq if kq[p] is not None]
    dat("so_dat", sum(bool(kq[p]) for p in thu))
    dat("so_truot", sum(not kq[p] for p in thu))
    dat("du_kien_sai", sum(1 - TIN[p] / 100 for p in thu))
    if kq["HAL4"] and kq["HAL5"] and kq["HAL6"] and kq["HAL7"]:
        v = "CHUYEN DUOC"
    elif kq["HAL5"] and kq["HAL6"]:
        v = "CHUYEN DUOC MOT PHAN"
    else:
        v = "KHONG CHUYEN DUOC"
    dat("ket_luan", v)
    print(f"  ket luan theo quy tac doc: {v}")

    print("\n== F. kiem cai dat so voi HAG ==")
    G = pd.read_csv(HAG / "hag_theo_bo_gen.csv", dtype={"genome_id": str})
    k = ["tap", "nhom", "thuoc", "genome_id"]
    J = T.merge(G[k + ["muc_tren_R", "muc_tren_S"]], on=k, how="left", suffixes=("", "_hag"))
    dat("K1_khac", int((J.muc_tren_S != J.muc_tren_S_hag).sum()))
    jk = J[J.thuoc.isin(KHONG_DOI)]
    dat("K2_khac", int((jk.muc_tren_R != jk.muc_tren_R_hag).sum()))
    dat("K2_dong", len(jk))
    for ab in ["sulfisoxazole", "cefoxitin"]:
        jj = J[J.thuoc == ab]
        dat(f"R_doi_{MA[ab]}", int((jj.muc_tren_R != jj.muc_tren_R_hag).sum()))
        dat(f"R_doi_{MA[ab]}_dong", len(jj))
    # HAG, nhan cu: bo sot R o nam thuoc khong doi
    Gm = G[(G.tap == "moi") & G.thuoc.isin(KHONG_DOI)].copy()
    Gm["S"] = Gm.thuoc.map(lambda a: CLSI[a][0])
    Gm["R"] = Gm.thuoc.map(lambda a: CLSI[a][1])
    dat("hag_sot_5_thuoc", int(((Gm.muc_tren_R <= np.log2(Gm.S)) & (Gm.t >= np.log2(Gm.R))).sum()))

    print("\n== G. do phu hai phia (phu, khong chot truoc) ==")
    cx = Tm[Tm.kind == 0]
    C = cx.groupby(["nhom", "thuoc"]).agg(n=("phu_R", "size"), phu_R=("phu_R", "mean"), phu_S=("phu_S", "mean"))
    C = C[C.n >= 20]
    dat("phu_o", len(C))
    dat("phu_R_tb", float(C.phu_R.mean()))
    dat("phu_S_tb", float(C.phu_S.mean()))

    print("\n== K. chan doan sau khi cham, tinh lai tu ban ghi sp_gene ==")
    calls = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in tep], ignore_index=True)
    from collections import Counter
    accsym = {a: Counter(g["Element symbol"]).most_common(1)[0][0]
              for a, g in calls.groupby("Closest reference accession")}
    sym = [accsym.get(s, g if isinstance(g, str) else None) for s, g in zip(sp.source_id, sp.gene)]
    gs = {}
    for gid, s_ in zip(sp.genome_id, sym):
        if s_:
            gs.setdefault(gid, set()).add(s_)

    def co(df, s_):
        return int(sum(s_ in gs.get(g, set()) for g in df.genome_id))
    yb = T.khang == 1
    bat = T[(T.tap == "moi") & yb & (T.v_R == 1) & (T.v_ghep == 0)]
    g = bat[bat.thuoc == "gentamicin"]
    dat("ph_gen_bat", len(g))
    dat("ph_gen_grdA", co(g, "grdA"))
    dat("ph_gen_armA", co(g, "armA"))
    dat("ph_senft_gen_bat", int((g.nhom == "Senftenberg").sum()))
    c = bat[bat.thuoc == "chloramphenicol"]
    dat("ph_chl_cmlA1", co(c, "cmlA1"))
    dat("ph_chl_catA2", co(c, "catA2"))
    f = bat[bat.thuoc == "sulfisoxazole"]
    dat("ph_fis_sul3", co(f, "sul3"))
    dat("ph_fis_senft", int((f.nhom == "Senftenberg").sum()))
    n_ = bat[bat.thuoc == "nalidixic acid"]
    dat("ph_nal_qnrB", co(n_, "qnrB"))
    dat("ph_bat_khac_gen", len(bat) - len(g))
    con = T[(T.tap == "moi") & yb & (T.v_ghep == 1)]
    lr = np.log2(con.thuoc.map(lambda a: CLSI[a][1]).values)
    sat = ((con.kind.values == 0) & (con.t.values == lr)) | ((con.kind.values == 2) & (con.t.values == lr - 1))
    dat("ph_con_sat", int(sat.sum()))
    dat("ph_con_fis", int((con.thuoc == "sulfisoxazole").sum()))
    dat("ph_con_fis_256", int(((con.thuoc == "sulfisoxazole") & (con.kind == 2) & (con.t == 8)).sum()))
    dat("ph_con_khong_mang", int((con.mang_allele == 0).sum()))
    cd = T[(T.tap == "doi_chung") & yb & (T.v_ghep == 1)]
    dat("ph_dc_con_khong_mang", int((cd.mang_allele == 0).sum()))
    dat("ph_dc_con_fis_256", int(((cd.thuoc == "sulfisoxazole") & (cd.kind == 2) & (cd.t == 8)).sum()))
    kn = T[(T.tap == "moi") & yb & (T.mang_allele == 0)]
    dat("khong_mang_R_bat_AUG", int(((kn.v_R == 0) & (kn.thuoc == "amoxicillin/clavulanic acid")).sum()))
    kd = T[(T.tap == "doi_chung") & yb & (T.mang_allele == 0)]
    dat("dc_khong_mang_R_bat", int((kd.v_R == 0).sum()))
    kb = KH[(KH.thuoc_B == "KHONG GAN") & KH.nhan.str.contains("Subclass B3 beta-lactamase|BlaEC family", regex=True)]
    dat("B_khong_gan_cham_AUG_FOX", int(kb.ban_ghi.sum()))
    Gn = G[(G.tap == "moi") & G.thuoc.isin(list(CLSI))].copy()
    dat("hag_n_moi", len(Gn))
    dat("hag_chac_R_moi", int((Gn.muc_tren_R <= np.log2(Gn.thuoc.map(lambda a: CLSI[a][0]))).sum()))
    can(SO["hag_chac_R_moi"] == SO["moi_chac_so_R"], "loi goi chac cua duong ong tren serovar moi bang HAG")

    print("\n== H. doi chieu voi so bao cao ==")
    BAO = json.loads((D / "so_bao_cao.json").read_text(encoding="utf-8"))
    for ten, kv in BAO.items():
        kiem(ten, kv)

    print("\n== I. loi cai san: checker phai bat duoc ==")
    for ten in ["moi_sot_so_ghep", "moi_chac_ghep", "kappa_B_CIP"]:
        if ten in BAO:
            x, d = doc_so(BAO[ten]) if isinstance(BAO[ten], str) else (BAO[ten], 0)
            sai = f"{x + 10 ** -d:.{d}f}".replace(".", ",") if d else str(int(x) + 1)
            can(not khop(SO[ten], sai), f"so cai sai {ten} = {sai} bi bat")

    print("\n== J. quet moi con so trong SUMMARY_VI.md ==")
    txt = (D / "SUMMARY_VI.md").read_text(encoding="utf-8")
    t2 = re.sub(r"`[^`]*`", " ", txt)
    t2 = re.sub(r"\d{1,2}:\d{2}(?::\d{2})?", " ", t2)
    t2 = re.sub(r"\d{1,2}/\d{1,2}/\d{4}", " ", t2)
    toks = re.findall(r"(?<![\w.,])(\d{1,3}(?:\.\d{3})+(?:,\d+)?|\d+(?:,\d+)?)(?![\w])", t2)
    gia = [float(x) for x in SO.values() if isinstance(x, (int, float, np.integer, np.floating))
           and not isinstance(x, bool) and np.isfinite(x)]
    CAU_TRUC = json.loads((D / "so_cau_truc.json").read_text(encoding="utf-8"))
    khong_khop = []
    for tk in toks:
        x = float(tk.replace(".", "").replace(",", "."))
        d = len(tk.split(",")[1]) if "," in tk else 0
        if d == 0 and x < 10:
            continue
        if tk in CAU_TRUC:
            continue
        if any(round(g, d) == round(x, d) for g in gia):
            continue
        khong_khop.append(tk)
    print(f"  {len(toks)} con so trong tep, {len(khong_khop)} khong truy duoc: {sorted(set(khong_khop))}")
    if khong_khop:
        LOI.append(f"so trong SUMMARY_VI.md khong truy duoc: {sorted(set(khong_khop))}")
    if LOI:
        print("\nLECH:")
        for x in LOI:
            print("  ", x)
        sys.exit(1)
    print(f"\n{len(BAO)} con so bao cao, tinh lai doc lap tu CSV; {len(toks)} con so trong tom tat.\nTAT CA KHOP")


if __name__ == "__main__":
    main()
