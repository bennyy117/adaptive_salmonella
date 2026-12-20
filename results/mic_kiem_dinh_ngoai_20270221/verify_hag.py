"""Tinh lai DOC LAP moi con so dot HAG bao cao, chi tu cac tep CSV. In TAT CA KHOP neu moi so khop.

Khong import ma nao cua du an: chi pandas va numpy. Nguong CLSI, anh xa ho quyet dinh va quy tac tach
sul, aadA viet lai tai day tu chot truoc va QUY_TAC_DAC_TRUNG_HAG.md.

  /c/Python313/python.exe -I results/mic_kiem_dinh_ngoai_20270221/verify_hag.py
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
CLSI = {"amoxicillin/clavulanic acid": (8, 32), "chloramphenicol": (8, 32),
        "sulfisoxazole": (256, 512), "cefoxitin": (8, 32), "ciprofloxacin": (0.06, 1),
        "nalidixic acid": (16, 32), "gentamicin": (4, 16)}
TAM = ["Heidelberg", "Saintpaul", "Enteritidis", "Kentucky", "Anatum", "Infantis", "Montevideo",
       "Newport"]
MOI = ["Typhimurium", "Hadar", "Reading", "Schwarzengrund", "Derby", "I 4,[5],12:i:-", "Agona",
       "Senftenberg", "IIIa 18:z4,z23:-", "Muenchen"]
DC = ["Kentucky", "Heidelberg", "Enteritidis"]
GOP = {"Typhimurium var. 5-": "Typhimurium", "Typhimurium var. Copenhagen": "Typhimurium",
       "I 4,5,12:i:-": "I 4,[5],12:i:-", "I 4,12:i:-": "I 4,[5],12:i:-"}
HO_THUOC = {
    "amoxicillin/clavulanic acid": ["blaCMY"], "cefoxitin": ["blaCMY", "blaFOX"],
    "ceftiofur": ["blaCMY", "blaFOX", "blaCTX-M", "blaSHV", "blaHERA"],
    "chloramphenicol": ["floR", "cat", "cmlA"],
    "ciprofloxacin": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "nalidixic acid": ["qnr", "gyrA", "parC", "oqx"], "gentamicin": ["aac", "aph"],
    "sulfisoxazole": ["sul"], "streptomycin": ["aadA", "aph", "ant"],
    "azithromycin": ["mph", "msr", "ere"]}
TIN = {"HAG1": 70, "HAG2": 80, "HAG3": 60, "HAG4": 55, "HAG5": 60, "HAG6": 80, "HAG7": 60,
       "HAG8": 65, "HAG9": 85, "HAG10": 65, "HAG11": 55, "HAG12": 60, "HAG13": 30}

SO = {}          # moi con so tinh lai, ten -> gia tri
LOI = []


def dat(ten, gt):
    SO[ten] = gt


SO_VN = r"-?\d{1,3}(?:\.\d{3})+(?:,\d+)?|-?\d+(?:,\d+)?"


def doc_so(s):
    """'11.764' -> (11764.0, 0); '0,9264' -> (0.9264, 4)."""
    return float(s.replace(".", "").replace(",", ".")), (len(s.split(",")[1]) if "," in s else 0)


def kiem(ten, ky_vong):
    """So bao cao ghi dung nhu trong SUMMARY_VI.md; sai so cho phep la nua don vi chu so cuoi."""
    import re
    if ten not in SO:
        LOI.append(f"{ten}: khong duoc tinh lai")
        print(f"  THIEU {ten}")
        return
    gt = SO[ten]
    if isinstance(ky_vong, bool):
        ok = gt == ky_vong
    elif isinstance(ky_vong, str) and re.fullmatch(SO_VN, ky_vong):
        x, d = doc_so(ky_vong)
        ok = abs(float(gt) - x) <= 0.5 * 10 ** -d + 1e-9
    else:
        ok = str(gt) == str(ky_vong)
    if not ok:
        LOI.append(f"{ten}: tinh lai {gt}, bao cao {ky_vong}")
    print(f"  {'khop' if ok else 'LECH'}  {ten}: bao cao {ky_vong}, tinh lai {gt}")


def snap(v):
    g = np.array([2.0 ** k for k in range(-10, 12)])
    return np.log2(g[np.argmin(np.abs(np.log2(g) - np.log2(v)))]) if v > 0 else np.nan


def kappa(a, b):
    a, b = np.asarray(a, int), np.asarray(b, int)
    po = float(np.mean(a == b))
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return float((po - pe) / (1 - pe)) if pe < 1 else np.nan


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    thuoc = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv", index_col=0).index)

    print("== A. du lieu tai ve ==")
    A = pd.read_csv(D / "hag_amr_lab_raw.csv", dtype=str)
    G = pd.read_csv(D / "hag_genome_meta.csv", dtype=str)
    dat("ban_ghi_amr", len(A))
    dat("id_duy_nhat", A["id"].nunique())
    dat("tat_ca_lab", bool((A.evidence == "Laboratory Method").all()))
    dat("tat_ca_mgL", bool((A.measurement_unit == "mg/L").all()))
    dat("bo_gen_pool", A.genome_id.nunique())
    dat("bo_gen_meta", G.genome_id.nunique())
    dat("bo_gen_thieu_meta", len(json.loads((D / "hag_genome_thieu.json").read_text())))
    dat("serovar_rong", int(G.serovar.isna().sum()))

    print("== B. lam sach ==")
    A["v"] = pd.to_numeric(A.measurement_value, errors="coerce")
    a = A[A.v.notna() & A.antibiotic.isin(thuoc)].copy()
    a["sign"] = a.measurement_sign.fillna("=").replace("", "=")
    a["t"] = a.v.map(snap)
    k = a.groupby(["genome_id", "antibiotic"]).agg(nt=("t", "nunique"), ns=("sign", "nunique"),
                                                   n=("t", "size")).reset_index()
    xung = k[(k.nt > 1) | (k.ns > 1)]
    dat("cap_mau_thuan", len(xung))
    dat("ban_ghi_bo_mau_thuan", int(xung.n.sum()))
    sach = k[(k.nt == 1) & (k.ns == 1)]
    dat("cap_giu", len(sach))
    M = pd.read_csv(D / "hag_mic_sach.csv", dtype={"genome_id": str})
    dat("cap_giu_tep", len(M))
    a1 = a.drop_duplicates(["genome_id", "antibiotic"]).merge(
        sach[["genome_id", "antibiotic"]], on=["genome_id", "antibiotic"])
    mm = a1.merge(M[["genome_id", "antibiotic", "t", "sign"]], on=["genome_id", "antibiotic"],
                  suffixes=("", "_f"))
    dat("t_khop_tep", bool(len(mm) == len(M) and (mm.t == mm.t_f).all() and (mm.sign == mm.sign_f).all()))
    raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str,
                      usecols=["genome_id"])
    da_co = set(raw.genome_id)
    G["nhom"] = G.serovar.map(lambda s: GOP.get(s, s))
    G = G.sort_values("genome_id")
    G["trung"] = G.biosample_accession.notna() & G.duplicated("biosample_accession")
    dat("bo_gen_trong_cohort_raw", int(G.genome_id.isin(da_co).sum()))
    dat("bo_gen_serovar_tam", int(G.nhom.isin(TAM).sum()))
    dat("bo_gen_trung_biosample", int(G.trung.sum()))

    print("== C. kha thi ==")
    g = G.set_index("genome_id")
    m = M.copy()
    m["nhom2"] = m.genome_id.map(g.nhom)
    m["ok"] = ~m.genome_id.isin(da_co) & ~m.genome_id.map(g.trung).astype(bool)
    giu = pd.read_csv(D / "hag_thuoc_giu.csv")
    T9 = list(giu[giu.giu].thuoc)
    dat("so_thuoc_giu", len(T9))
    dat("streptomycin_bi_loai", bool("streptomycin" not in T9))
    m["kind"] = np.where(m.sign.isin(["<=", "<"]), 1, np.where(m.sign.isin([">", ">="]), 2, 0))
    m["khang"] = [t >= np.log2(CLSI[ab][1]) if ab in CLSI else False for t, ab in zip(m.t, m.antibiotic)]
    for ten, ds, tam in [("moi", MOI, False), ("dc", DC, True)]:
        x = m[m.ok & m.nhom2.isin(ds) & m.antibiotic.isin(T9) & (m.nhom2.isin(TAM) == tam)]
        c = x.groupby(["nhom2", "antibiotic"]).kind.apply(lambda s: int((s == 0).sum()))
        dat(f"{ten}_o_du_dk", int((c >= 20).sum()))
        dat(f"{ten}_quan_sat_chinh_xac_o_du_dk", int(c[c >= 20].sum()))
        xc = x[x.antibiotic.isin(CLSI)]
        dat(f"{ten}_quan_sat_clsi", len(xc))
        dat(f"{ten}_ca_khang", int(xc.khang.sum()))
        for ab in ["amoxicillin/clavulanic acid", "cefoxitin", "gentamicin", "chloramphenicol",
                   "nalidixic acid", "ciprofloxacin", "sulfisoxazole"]:
            dat(f"{ten}_ca_khang_{ab}", int(xc[xc.antibiotic == ab].khang.sum()))
        if ten == "moi":
            dat("moi_ca_khang_typhimurium", int(xc[xc.nhom2 == "Typhimurium"].khang.sum()))
            dat("moi_so_nhom_khang_gentamicin",
                int((xc[xc.antibiotic == "gentamicin"].groupby("nhom2").khang.sum() > 0).sum()))

    print("== D. dac trung va dong thuan ==")
    S = pd.read_csv(D / "hag_sp_gene_ndaro.csv", dtype=str)
    dat("sp_gene_ban_ghi", len(S))
    hoi = pd.read_csv(D / "hag_sp_gene_da_hoi.csv", dtype=str).genome_id
    dat("sp_gene_bo_gen_hoi", len(hoi))
    dat("sp_gene_bo_gen_co_ban_ghi", S.genome_id.nunique())
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    X = (uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric) > 0
         ).astype(int)
    r0 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
    r0["v"] = pd.to_numeric(r0.measurement_value, errors="coerce")
    lab = r0[(r0.evidence == "Laboratory Method") & r0.v.notna() & (r0.measurement_unit == "mg/L")]
    m0 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    sv = m0.set_index(m0.columns[0]).serovar
    lab = lab[lab.genome_id.isin(X.index) & lab.antibiotic.isin(thuoc)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    lab = lab[lab.serovar.isin(TAM)]
    tr = sorted(lab.genome_id.unique())
    dat("bo_gen_huan_luyen", len(tr))
    P = {c: pd.read_csv(D / f"hag_dac_trung_{c}.csv", dtype={"genome_id": str}).set_index("genome_id")
         for c in ["P0", "P1a", "P1"]}
    for c in P:
        for h in ["sul", "aadA"]:
            dat(f"mang_{h}_{c}", round(float(P[c].loc[tr, h].mean()), 4))
            dat(f"kappa_{h}_{c}", round(kappa(X.loc[tr, h], P[c].loc[tr, h]), 4))
        so = 0
        for ab in thuoc:
            gg = sorted(lab[lab.antibiotic == ab].genome_id.unique())
            kp = kappa(X.loc[gg, HO_THUOC[ab]].max(axis=1), P[c].loc[gg, HO_THUOC[ab]].max(axis=1))
            dat(f"kappa_thuoc_{c}_{ab}", round(kp, 4))
            so += kp >= 0.80
        dat(f"so_thuoc_qua_{c}", int(so))
    dat("mang_sul_X", round(float(X.loc[tr, "sul"].mean()), 4))
    dat("mang_aadA_X", round(float(X.loc[tr, "aadA"].mean()), 4))
    # tach sul va aadA theo van ban, viet lai doc lap
    s = S.copy()
    s["txt"] = (s.gene.fillna("") + " " + s["product"].fillna("")).str.lower()
    sul = s[s.txt.str.contains("sulfonamide resistance") | s.gene.fillna("").str.lower().str.match(r"^sul\d")]
    dat("sul_van_ban_bo_gen_huan_luyen", int(sul[sul.genome_id.isin(tr)].genome_id.nunique()))
    dat("sul_P1a_bo_gen_huan_luyen", int(P["P1a"].loc[tr, "sul"].sum()))
    ant3 = s[s["product"].fillna("").str.contains("ANT(3'')-Ia (AadA family) @", regex=False)]
    dat("ant3_so_bo_gen_pool", int(ant3.genome_id.nunique()))
    od = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", index_col=0)
    dat("sul_tep_cu", round(float(od[["folP", "sul1", "sul2"]].drop(columns="folP").max(axis=1).mean()), 4))
    dat("mang_sul_X_toan_bo", round(float(X.sul.mean()), 4))
    dat("so_bo_gen_X", len(X))
    # ti le mang ho o Typhimurium (bo gen test moi)
    mt = m[m.ok & (m.nhom2 == "Typhimurium") & ~m.nhom2.isin(TAM)].genome_id.unique()
    for h in ["blaCMY", "sul", "tet"]:
        dat(f"typh_mang_{h}", round(float(P["P1a"].loc[mt, h].mean()), 4))
    dat("mbandaka_bo_gen", int(m[m.ok & (m.nhom2 == "Mbandaka")].genome_id.nunique()))

    print("== E. ket qua tung o, tinh lai tu tep tung bo gen ==")
    B = pd.read_csv(D / "hag_theo_bo_gen.csv", dtype={"genome_id": str})
    Tt = pd.read_csv(D / "hag_theo_o.csv")
    lu = pd.read_csv(D / "hag_luoi.csv")
    luoi = {r.thuoc: [float(x) for x in r.muc.split(";")] for r in lu.itertuples()}
    rows = []
    for (tap, nhom, ab), d in B.groupby(["tap", "nhom", "thuoc"]):
        cx = d.kind == 0
        for nh in ["R", "S"]:
            r = dict(tap=tap, nhom=nhom, thuoc=ab, nhanh=nh, n_te=int(cx.sum()), n_te_all=len(d),
                     phu=d[f"phu_{nh}"][cx].mean() if cx.any() else np.nan,
                     rong=d[f"rong_{nh}"][cx].mean() if cx.any() else np.nan,
                     ngoai_luoi=int((cx & ~d.t.isin(luoi[ab])).sum()),
                     tron=(d[f"rong_{nh}"][cx] == d.so_muc[cx]).mean() if cx.any() else np.nan)
            if ab in CLSI:
                smax, rmin = CLSI[ab]
                y = d.t >= np.log2(rmin)
                ch = d[f"muc_tren_{nh}"] <= np.log2(smax)
                r.update(n_khang=int(y.sum()), so_chac=int(ch.sum()), bo_sot_so=int((ch & y).sum()))
            rows.append(r)
    O = pd.DataFrame(rows)
    so = O.merge(Tt, on=["tap", "nhom", "thuoc", "nhanh"], suffixes=("", "_t"))
    ok = len(so) == len(Tt) == len(O)
    for c in ["n_te", "n_te_all", "ngoai_luoi"]:
        ok &= bool((so[c] == so[f"{c}_t"]).all())
    for c in ["phu", "rong"]:
        ok &= bool(np.allclose(so[c].fillna(-1), so[f"{c}_t"].fillna(-1), atol=1e-9))
    for c in ["n_khang", "so_chac", "bo_sot_so"]:
        x = so[so.thuoc.isin(CLSI)]
        ok &= bool((x[c] == x[f"{c}_t"]).all())
    dat("o_tinh_lai_khop_tep_o", bool(ok))
    dat("so_dong_hag_theo_o", len(Tt))

    def bang(tap, nh):
        return O[(O.tap == tap) & (O.nhanh == nh)].set_index(["nhom", "thuoc"])
    R, Sx = bang("moi", "R"), bang("moi", "S")
    e = R[R.n_te >= 20]
    es = Sx.loc[e.index]
    dat("o_moi_du_dk", len(e))
    dat("ngoai_luoi_o_moi", int(e.ngoai_luoi.sum()))
    dat("HAG1", round(e.phu.mean(), 4))
    dat("S_phu_theo_o", round(es.phu.mean(), 4))
    dat("HAG3", round(e.phu.mean() - es.phu.mean(), 4))
    dat("HAG4", round(float((e.phu >= 0.85).mean()), 4))
    dat("HAG4_so_o", int((e.phu >= 0.85).sum()))
    c = R[R.index.get_level_values(1).isin(CLSI)]
    cs = Sx.loc[c.index]
    dat("HAG5_sot", int(c.bo_sot_so.sum()))
    dat("HAG5_khang", int(c.n_khang.sum()))
    dat("HAG5", round(c.bo_sot_so.sum() / c.n_khang.sum(), 4))
    dat("S_sot", int(cs.bo_sot_so.sum()))
    dat("S_bo_sot", round(cs.bo_sot_so.sum() / c.n_khang.sum(), 4))
    gm = c[c.index.get_level_values(1) == "gentamicin"]
    dat("HAG7_sot", int(gm.bo_sot_so.sum()))
    dat("HAG7", round(gm.bo_sot_so.sum() / gm.n_khang.sum(), 4))
    dat("HAG8_chac", int(c.so_chac.sum()))
    dat("HAG8_n", int(c.n_te_all.sum()))
    dat("HAG8", round(c.so_chac.sum() / c.n_te_all.sum(), 4))
    dat("S_dam_quyet", round(cs.so_chac.sum() / c.n_te_all.sum(), 4))
    hr = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    rg = hr.groupby("thuoc").phu_rong.agg(["min", "max", "size"])
    th = e.index.get_level_values(1)
    mn, mx = rg.loc[th, "min"].values, rg.loc[th, "max"].values
    dat("HAG10", round(float(np.mean(e.phu.values < mn)), 4))
    dat("HAG10_so_o", int(np.sum(e.phu.values < mn)))
    dat("HAG11", round(float(np.mean((e.phu.values >= mn) & (e.phu.values <= mx))), 4))
    dat("tren_max", round(float(np.mean(e.phu.values > mx)), 4))
    dat("ky_vong_hoan_doi", round(float(np.mean([(rg.loc[a_, "size"] - 1) / (rg.loc[a_, "size"] + 1)
                                                  for a_ in th])), 4))
    Rd = bang("doi_chung", "R")
    ed = Rd[Rd.n_te >= 20]
    dat("o_dc_du_dk", len(ed))
    dat("HAG12", round(ed.phu.mean(), 4))
    tn = e.groupby(level=0).phu.mean().sort_values()
    dat("HAG13_thap_nhat", tn.index[0])
    dat("HAG13", round(float(tn.iloc[0]), 4))
    dat("cao_nhat_nhom", tn.index[-1])
    dat("cao_nhat_gia_tri", round(float(tn.iloc[-1]), 4))
    # mo ta
    dat("phu_gop_R", round((e.phu * e.n_te).sum() / e.n_te.sum(), 4))
    dat("phu_gop_S", round((es.phu * es.n_te).sum() / es.n_te.sum(), 4))
    dat("rong_R", round(e.rong.mean(), 4))
    dat("rong_S", round(es.rong.mean(), 4))
    nt = e[e.index.get_level_values(0) != "Typhimurium"]
    dat("bo_typh_phu_R", round(nt.phu.mean(), 4))
    dat("bo_typh_phu_S", round(Sx.loc[nt.index].phu.mean(), 4))
    ct = c[c.index.get_level_values(0) != "Typhimurium"]
    dat("bo_typh_sot_R", int(ct.bo_sot_so.sum()))
    dat("bo_typh_khang", int(ct.n_khang.sum()))
    dat("bo_typh_bo_sot_R", round(ct.bo_sot_so.sum() / ct.n_khang.sum(), 4))
    dat("bo_typh_bo_sot_S", round(Sx.loc[ct.index].bo_sot_so.sum() / ct.n_khang.sum(), 4))
    dat("bo_typh_dam_R", round(ct.so_chac.sum() / ct.n_te_all.sum(), 4))
    dat("bo_typh_dam_S", round(Sx.loc[ct.index].so_chac.sum() / ct.n_te_all.sum(), 4))
    ty = c[c.index.get_level_values(0) == "Typhimurium"]
    dat("typh_dam_R", round(ty.so_chac.sum() / ty.n_te_all.sum(), 4))
    dat("typh_dam_S", round(Sx.loc[ty.index].so_chac.sum() / ty.n_te_all.sum(), 4))
    et = e[e.index.get_level_values(0) == "Typhimurium"]
    dat("typh_phu_R", round(et.phu.mean(), 4))
    dat("typh_phu_S", round(Sx.loc[et.index].phu.mean(), 4))
    dat("typh_cefoxitin_tron_luoi", round(float(R.loc[("Typhimurium", "cefoxitin"), "tron"]), 4))
    dat("typh_amc_tron_luoi", round(float(R.loc[("Typhimurium", "amoxicillin/clavulanic acid"), "tron"]), 4))
    sg = c.loc[("Senftenberg", "gentamicin")]
    dat("senft_gen_sot", int(sg.bo_sot_so))
    dat("senft_gen_khang", int(sg.n_khang))
    gm2 = gm[gm.index.get_level_values(0) != "Senftenberg"]
    dat("gen_bo_senft", round(gm2.bo_sot_so.sum() / gm2.n_khang.sum(), 4))
    dat("gen_bo_senft_sot", int(gm2.bo_sot_so.sum()))
    dat("gen_bo_senft_khang", int(gm2.n_khang.sum()))
    dat("gen_khang_typh", int(gm.loc["Typhimurium"].n_khang.sum()))
    dat("reading_cefoxitin", round(float(e.loc[("Reading", "cefoxitin"), "phu"]), 4))
    # bang theo nhom
    for nh_ in MOI:
        x = e.loc[nh_]
        xs = Sx.loc[nh_].loc[x.index]
        y_ = c.loc[nh_]
        ys = Sx.loc[nh_].loc[y_.index]
        dat(f"nhom_{nh_}_o", len(x))
        dat(f"nhom_{nh_}_phu_R", round(x.phu.mean(), 4))
        dat(f"nhom_{nh_}_phu_S", round(xs.phu.mean(), 4))
        dat(f"nhom_{nh_}_dam_R", round(y_.so_chac.sum() / y_.n_te_all.sum(), 4))
        dat(f"nhom_{nh_}_dam_S", round(ys.so_chac.sum() / y_.n_te_all.sum(), 4))
        dat(f"nhom_{nh_}_sot_R", int(y_.bo_sot_so.sum()))
        dat(f"nhom_{nh_}_khang", int(y_.n_khang.sum()))
    dat("R_hon_S_ca_10_nhom", bool(all(SO[f"nhom_{n_}_phu_R"] > SO[f"nhom_{n_}_phu_S"] for n_ in MOI)))
    cd = Rd[Rd.index.get_level_values(1).isin(CLSI)]
    cds = bang("doi_chung", "S").loc[cd.index]
    dat("dc_sot_R", int(cd.bo_sot_so.sum()))
    dat("dc_sot_S", int(cds.bo_sot_so.sum()))
    dat("dc_khang", int(cd.n_khang.sum()))
    dat("dc_dam_R", round(cd.so_chac.sum() / cd.n_te_all.sum(), 4))
    dat("dc_bo_sot_R", round(cd.bo_sot_so.sum() / cd.n_khang.sum(), 4))
    dat("dc_phu_S", round(bang("doi_chung", "S").loc[ed.index].phu.mean(), 4))
    iii = e.loc["IIIa 18:z4,z23:-"]
    dat("IIIa_azi", round(float(iii.loc["azithromycin", "phu"]), 4))
    dat("IIIa_chl", round(float(iii.loc["chloramphenicol", "phu"]), 4))
    # tap tron luoi, quan sat chinh xac cua o moi du dk
    bm = B[(B.tap == "moi") & (B.kind == 0)].merge(e.reset_index()[["nhom", "thuoc"]], on=["nhom", "thuoc"])
    tR = bm.rong_R == bm.so_muc
    dat("typh_tron_luoi", round(float(tR[bm.nhom == "Typhimurium"].mean()), 4))
    dat("tron_luoi_R", round(float(tR.mean()), 4))
    dat("tron_luoi_S", round(float((bm.rong_S == bm.so_muc).mean()), 4))
    dat("phu_R_khong_tron", round(float(bm.phu_R[~tR].mean()), 4))
    dat("phu_S_cung_qs", round(float(bm.phu_S[~tR].mean()), 4))
    # ca khang theo co mang ho quyet dinh
    Fp = P[giu.cach.iloc[0]]
    bk = B[(B.tap == "moi") & B.thuoc.isin(CLSI)].copy()
    bk = bk[bk.t >= np.log2(bk.thuoc.map(lambda x: CLSI[x][1]))]
    bk["mang"] = [int(Fp.loc[gid, HO_THUOC[ab]].max()) for gid, ab in zip(bk.genome_id, bk.thuoc)]
    smx = np.log2(bk.thuoc.map(lambda x: CLSI[x][0]))
    bk["sR"] = bk.muc_tren_R <= smx
    bk["sS"] = bk.muc_tren_S <= smx
    for mg in [0, 1]:
        x = bk[bk.mang == mg]
        dat(f"khang_mang{mg}", len(x))
        dat(f"sot_R_mang{mg}", int(x.sR.sum()))
        dat(f"sot_S_mang{mg}", int(x.sS.sum()))
    gk = bk[bk.thuoc == "gentamicin"].copy()
    for h in ["aac", "ant", "aph"]:
        gk[h] = Fp.loc[gk.genome_id, h].values
    co = (gk.aac == 1) | (gk.ant == 1)
    dat("gen_khang_khong_aac_ant", int((~co).sum()))
    dat("gen_sot_khong_aac_ant", int(gk.sR[~co].sum()))
    dat("gen_khang_co_aac_ant", int(co.sum()))
    dat("gen_sot_co_aac_ant", int(gk.sR[co].sum()))
    sf = gk[gk.nhom == "Senftenberg"]
    dat("senft_sot_khong_ho", int((sf.sR & (sf.aac == 0) & (sf.ant == 0) & (sf.aph == 0)).sum()))
    dat("senft_sot_chi_aph", int((sf.sR & (sf.aac == 0) & (sf.ant == 0) & (sf.aph == 1)).sum()))

    print("== F. cham va so cai ==")
    K = pd.read_csv(D / "hag_cham_so.csv")
    Lg = pd.read_csv(D / "ledger_rows.csv")
    dung = {"HAG1": SO["HAG1"] >= 0.88, "HAG2": SO["HAG1"] > SO["S_phu_theo_o"],
            "HAG3": SO["HAG3"] >= 0.03, "HAG4": SO["HAG4"] >= 0.80, "HAG5": SO["HAG5"] <= 0.05,
            "HAG6": SO["HAG5"] < SO["S_bo_sot"], "HAG7": SO["HAG7"] <= 0.10, "HAG8": SO["HAG8"] >= 0.70,
            "HAG9": SO["HAG8"] < SO["S_dam_quyet"], "HAG10": SO["HAG10"] <= 0.10,
            "HAG11": SO["HAG11"] >= 0.70, "HAG12": SO["HAG12"] >= SO["HAG1"],
            "HAG13": SO["HAG13_thap_nhat"] == "IIIa 18:z4,z23:-"}
    kq = {k_: ("dat" if v_ else "truot") for k_, v_ in dung.items()}
    dat("cham_khop_tep", bool(all(K.set_index("pred_id").outcome[k_] == v_ for k_, v_ in kq.items())))
    dat("so_cai_khop", bool(all(Lg.set_index("pred_id").outcome[k_] == v_ for k_, v_ in kq.items())
                           and list(Lg.columns) == ["round", "pred_id", "night", "confidence", "outcome",
                                                    "prereg_file", "outcome_source", "note"]
                           and (Lg["round"] == "HAG").all() and (Lg.night == 91).all()
                           and all(Lg.set_index("pred_id").confidence[k_] == TIN[k_] for k_ in TIN)))
    dat("so_dat", sum(v_ == "dat" for v_ in kq.values()))
    dat("so_truot", sum(v_ == "truot" for v_ in kq.values()))
    dat("du_kien_sai", round(len(TIN) - sum(TIN.values()) / 100, 2))
    dat("tin_trung_binh", round(sum(TIN.values()) / len(TIN), 1))
    dat("ti_le_dat", round(SO["so_dat"] / len(TIN), 4))

    print("== G. quy tac doc ==")
    kx = pd.read_csv(D / "hag_kiem_x.csv")
    ls = pd.read_csv(D / "hag_loso_sp.csv")
    hy = pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_o.csv")
    mh = kx.merge(hy, on=["thuoc", "cham"])
    dat("kiem_x_o", len(kx))
    dat("kiem_x_o_chung_hy", len(mh))
    dat("kiem_x_lech_tb", round(float((mh.phu - mh.phu_11).abs().mean()), 4))
    dat("kiem_x_lech_max", round(float((mh.phu - mh.phu_11).abs().max()), 4))
    m2 = ls.merge(kx, on=["thuoc", "cham"], suffixes=("_sp", "_x"))
    dat("loso_o_chung", len(m2))
    dat("loso_phu_sp", round(float(m2.phu_sp.mean()), 4))
    dat("loso_phu_x", round(float(m2.phu_x.mean()), 4))
    dat("loso_hieu", round(float((m2.phu_sp - m2.phu_x).mean()), 4))
    rs = ls.groupby("thuoc").phu.agg(["min", "max"])
    mn2, mx2 = rs.loc[th, "min"].values, rs.loc[th, "max"].values
    dat("khop_sp_duoi_min", round(float(np.mean(e.phu.values < mn2)), 4))
    dat("khop_sp_trong", round(float(np.mean((e.phu.values >= mn2) & (e.phu.values <= mx2))), 4))
    lc = ls[ls.thuoc.isin(CLSI)]
    dat("loso_sp_sot", int(lc.bo_sot_so.sum()))
    dat("loso_sp_khang", int(lc.n_khang.sum()))
    dat("loso_sp_dam", round(float(lc.so_chac.sum() / lc.n_te_all.sum()), 4))
    xc = kx[kx.thuoc.isin(CLSI)]
    dat("kiem_x_sot", int(xc.bo_sot_so.sum()))
    dat("kiem_x_khang", int(xc.n_khang.sum()))
    dat("kiem_x_dam", round(float(xc.so_chac.sum() / xc.n_te_all.sum()), 4))
    dat("kiem_x_phu", round(float(kx.phu.mean()), 4))
    dat("loso_sp_bo_sot", round(float(lc.bo_sot_so.sum() / lc.n_khang.sum()), 4))
    h9 = hy[hy.thuoc.isin(T9)]
    dat("hy_phu_11", round(float(h9.phu_11.mean()), 4))
    h9k = h9[h9.n_khang.notna()]
    for a_ in ["11", "00"]:
        dat(f"hy_bo_sot_{a_}", round(float((h9k[f"bo_sot_{a_}"] * h9k.n_khang).sum()
                                         / h9k.n_khang[h9k[f"bo_sot_{a_}"].notna()].sum()), 4))

    print("== G2. chan doan hau nghiem ==")
    cd = pd.read_csv(D / "hag_chan_doan.csv")
    cp = pd.read_csv(D / "hag_chan_doan_phu.csv")
    ten_bt = {"R_day_du": "day_du", "R_tat_can_bang": "tat_cb", "R_tat_trong_so": "tat_ts"}
    for bt, k_ in ten_bt.items():
        x = cd[cd.bien_the == bt]
        y_ = cp[cp.bien_the == bt]
        dat(f"cd_dam_{k_}", round(float(x.so_chac.sum() / x.n.sum()), 4))
        dat(f"cd_sot_{k_}", int(x.bo_sot_so.sum()))
        dat(f"cd_phu_{k_}", round(float(y_.phu.mean()), 4))
        dat(f"cd_rong_{k_}", round(float(y_.rong.mean()), 4))
        dat(f"cd_o_{k_}", len(y_))
    dat("cd_typh_phu_tat_ts", round(float(cp[(cp.bien_the == "R_tat_trong_so")
                                             & (cp.nhom == "Typhimurium")].phu.mean()), 4))
    dat("cd_mua_phu_ts", round(SO["cd_phu_day_du"] - SO["cd_phu_tat_ts"], 4))
    dat("cd_tra_dam_ts", round(SO["cd_dam_tat_ts"] - SO["cd_dam_day_du"], 4))
    dat("cd_tra_dam_cb", round(SO["cd_dam_tat_cb"] - SO["cd_dam_day_du"], 4))
    dat("cd_mua_sot_cb", SO["cd_sot_tat_cb"] - SO["cd_sot_day_du"])
    q = cp[cp.bien_the == "R_day_du"].merge(e.reset_index()[["nhom", "thuoc", "phu"]], on=["nhom", "thuoc"],
                                            suffixes=("_cd", "_chinh"))
    dat("cd_khop_chinh_o", len(q))
    dat("cd_khop_chinh_lech", round(float((q.phu_cd - q.phu_chinh).abs().max()), 4))
    for ab, k_ in [("cefoxitin", "fox"), ("ciprofloxacin", "cip"), ("amoxicillin/clavulanic acid", "amc"),
                   ("chloramphenicol", "chl")]:
        dat(f"typh_chac_R_{k_}", int(R.loc[("Typhimurium", ab), "so_chac"]))
        dat(f"typh_chac_S_{k_}", int(Sx.loc[("Typhimurium", ab), "so_chac"]))
        dat(f"typh_n_{k_}", int(R.loc[("Typhimurium", ab), "n_te_all"]))

    print("\n== H. doi chieu voi so bao cao ==")
    BAO = json.loads((D / "so_bao_cao.json").read_text(encoding="utf-8"))
    for ten, kv in BAO.items():
        kiem(ten, kv)
    thieu = [k_ for k_ in BAO if k_ not in SO]
    if thieu:
        LOI.append(f"so bao cao khong duoc tinh lai: {thieu}")

    print("\n== I. quet moi con so trong SUMMARY_VI.md ==")
    import re
    txt = (D / "SUMMARY_VI.md").read_text(encoding="utf-8")
    t2 = re.sub(r"`[^`]*`", " ", txt)
    t2 = re.sub(r"\d{1,2}:\d{2}", " ", t2)
    t2 = re.sub(r"\d{1,2}/\d{1,2}/\d{4}", " ", t2)
    toks = re.findall(r"(?<![\w.,])(\d{1,3}(?:\.\d{3})+(?:,\d+)?|\d+(?:,\d+)?)(?![\w])", t2)
    # doi chieu voi so TINH LAI (khong phai voi so bao cao), nen moi con so trong tep phai bang mot
    # con so tinh lai o do chinh xac duoc in
    gia = [float(x) for x in SO.values() if not isinstance(x, (str, bool))]
    # so cau truc: vach chot truoc, do tin, san, nguong CLSI, taxon, dem, va mot so cua de bai
    CAU_TRUC = {
        "0,88": "vach HAG1", "0,03": "vach HAG3", "0,85": "vach HAG4", "0,05": "vach HAG5",
        "0,10": "vach HAG7, HAG10", "0,70": "vach HAG8, HAG11", "0,80": "vach HAG4 va nguong kappa",
        "0,02": "vach quy tac doc", "0,12": "ky vong hoan doi duoi min, chot truoc",
        "60": "san bo gen; do tin", "70": "do tin", "80": "do tin", "55": "do tin", "65": "do tin",
        "85": "do tin", "30": "do tin", "91": "dem", "256": "muc ghi CLSI", "512": "nguong CLSI",
        "590": "taxon", "13": "so du doan", "19,78": "con so cua de bai, da noi khong dung lai duoc",
        "20": "so quan sat toi thieu moi o", "16": "muc ghi cefoxitin", "32": "nguong CLSI cefoxitin"}
    khong_khop = []
    for tk in toks:
        x = float(tk.replace(".", "").replace(",", "."))
        d = len(tk.split(",")[1]) if "," in tk else 0
        if d == 0 and x < 10:
            continue
        if tk in CAU_TRUC:
            continue
        if any(round(g, d) == round(x, d) for g in gia) or (d == 0 and any(int(g) == x and g == int(g) for g in gia)):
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
    print(f"\n{len(BAO)} con so bao cao, tinh lai doc lap tu CSV.\nTAT CA KHOP")


if __name__ == "__main__":
    main()
