"""Dot HAG, buoc 3b: dung 30 cot ho gene tu sp_gene NDARO, do dong thuan voi X tren tap huan luyen,
chon cach dung va loai thuoc theo quy tac da chot o QUY_TAC_DAC_TRUNG_HAG.md (19:07 ngay 14/12/2026).

Khong doc ket cuc nao cua bo gen serovar moi. Chi dung nhan MIC cua cohort tam serovar de biet bo gen
nao thuoc tap huan luyen cua thuoc nao.

  /c/Python313/python.exe code/gr1_mic/hag_dac_trung.py
"""
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon as C                                        # noqa: E402
import chay_hc as H                                      # noqa: E402
import hag_dem as D                                      # noqa: E402

OUT = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
HO_THUOC = {
    "amoxicillin/clavulanic acid": ["blaCMY"],
    "cefoxitin": ["blaCMY", "blaFOX"],
    "ceftiofur": ["blaCMY", "blaFOX", "blaCTX-M", "blaSHV", "blaHERA"],
    "chloramphenicol": ["floR", "cat", "cmlA"],
    "ciprofloxacin": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "nalidixic acid": ["qnr", "gyrA", "parC", "oqx"],
    "gentamicin": ["aac", "aph"],
    "sulfisoxazole": ["sul"],
    "streptomycin": ["aadA", "aph", "ant"],
    "azithromycin": ["mph", "msr", "ere"],
}
NGUONG_KAPPA = 0.80


def ho_P0(gene, product):
    """Dung nhu external_fetch.fam + build_unified.family."""
    g = gene.strip() if isinstance(gene, str) else ""
    if not g:
        p = product if isinstance(product, str) else ""
        m = re.search(r"=>\s*([A-Za-z0-9/_-]+)", p)
        g = m.group(1).split("/")[0] if m else ""
    if not g:
        return None
    low = g.lower()
    if low.startswith("folp"):
        return None
    if low.startswith("blapse"):
        return "blaCARB"
    return C.canon(g)


def ho_P1(gene, product):
    """Tach theo van ban san pham, roi van qua canon.canon."""
    g = gene.strip() if isinstance(gene, str) else ""
    p = product if isinstance(product, str) else ""
    s = f"{g} {p}".lower()
    if "sulfonamide resistance" in s or re.match(r"^sul\d", g.lower()):
        return "sul"
    if "dna gyrase subunit a" in s:
        return "gyrA"
    if "dna gyrase subunit b" in s:
        return "gyrB"
    if "topoisomerase iv subunit a" in s:
        return "parC"
    if "dihydrofolate reductase" in s or "dfr" in s:
        return "dfrA"
    if "fosa" in s:
        return "fosA"
    if "qnr" in s:
        return "qnr"
    if "aac(6')-ib-cr" in s:
        return "aac6Ib-cr"
    if "ant(3'')" in s or "aada family" in s:
        return "aadA"
    if "ant(2'')" in s:
        return "ant"
    if g:
        return ho_P0(g, "")
    return ho_P0("", p)


def ma_tran(S, ham, cot, gids, loc=None):
    S = S if loc is None else S[loc(S)]
    f = [ham(g, p) for g, p in zip(S.gene, S["product"])]
    T = pd.DataFrame({"genome_id": S.genome_id.values, "ho": f}).dropna()
    T = T[T.ho.isin(cot)].drop_duplicates()
    M = pd.DataFrame(0, index=pd.Index(gids, name="genome_id"), columns=cot, dtype=np.uint8)
    for gid, h in zip(T.genome_id, T.ho):
        if gid in M.index:
            M.at[gid, h] = 1
    return M


def kappa(a, b):
    a, b = np.asarray(a, int), np.asarray(b, int)
    po = float(np.mean(a == b))
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return float((po - pe) / (1 - pe)) if pe < 1 else np.nan


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    lab, _, X, sv = H.load()
    thuoc = D.thuoc_nghien_cuu()
    cot = list(X.columns)
    assert len(cot) == 30, cot
    S = pd.read_csv(OUT / "hag_sp_gene_ndaro.csv", dtype=str)
    for c in ["identity", "query_coverage"]:
        S[c] = pd.to_numeric(S[c], errors="coerce")
    gids = sorted(pd.read_csv(OUT / "hag_sp_gene_da_hoi.csv", dtype=str).genome_id)
    cach = {
        "P0": ma_tran(S, ho_P0, cot, gids),
        "P1a": ma_tran(S, ho_P1, cot, gids),
        "P1": ma_tran(S, ho_P1, cot, gids,
                      loc=lambda d: (d.identity >= 99) & (d.query_coverage >= 95)),
    }
    for k, M in cach.items():
        M.to_csv(OUT / f"hag_dac_trung_{k}.csv")
    # tap huan luyen thuc te: bo gen tam serovar, trong X, co MIC do that cua thuoc nghien cuu
    lab = lab[lab.genome_id.isin(X.index) & lab.antibiotic.isin(thuoc)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    lab = lab[lab.serovar.isin(D.TAM)]
    tr = sorted(lab.genome_id.unique())
    print(f"bo gen huan luyen (tam serovar, co MIC do that): {len(tr)}; "
          f"thieu trong sp_gene: {len(set(tr) - set(gids))}")
    ho_rows, th_rows = [], []
    for k, M in cach.items():
        A, B = X.loc[tr, cot].astype(int), M.loc[tr, cot].astype(int)
        for h in cot:
            a, b = A[h].values, B[h].values
            ho_rows.append(dict(cach=k, ho=h, n=len(a), mang_X=round(a.mean(), 4),
                                mang_sp=round(b.mean(), 4), kappa=round(kappa(a, b), 4),
                                do_nhay=round(b[a == 1].mean(), 4) if a.sum() else np.nan,
                                do_dac_hieu=round(1 - b[a == 0].mean(), 4) if (a == 0).sum() else np.nan))
        for ab in thuoc:
            g = sorted(lab[lab.antibiotic == ab].genome_id.unique())
            hs = HO_THUOC[ab]
            a = X.loc[g, hs].astype(int).max(axis=1).values
            b = M.loc[g, hs].astype(int).max(axis=1).values
            kp = kappa(a, b)
            th_rows.append(dict(cach=k, thuoc=ab, n=len(g), mang_X=round(a.mean(), 4),
                                mang_sp=round(b.mean(), 4), kappa=round(kp, 4),
                                qua=bool(kp >= NGUONG_KAPPA)))
    HO = pd.DataFrame(ho_rows)
    TH = pd.DataFrame(th_rows)
    HO.to_csv(OUT / "hag_dong_thuan_ho.csv", index=False)
    TH.to_csv(OUT / "hag_dong_thuan_thuoc.csv", index=False)
    print("\n=== dong thuan tung ho (tap huan luyen) ===")
    print(HO.pivot(index="ho", columns="cach", values=["mang_X", "mang_sp", "kappa"]).round(3)
          .to_string())
    print("\n=== chi so cap thuoc ===")
    print(TH.pivot(index="thuoc", columns="cach", values=["mang_X", "mang_sp", "kappa", "qua"])
          .to_string())
    # chon cach theo quy tac
    tom = []
    for k in cach:
        h = HO[(HO.cach == k) & (HO.mang_X >= 0.02)]
        tom.append(dict(cach=k, so_thuoc_qua=int(TH[TH.cach == k].qua.sum()),
                        trung_vi_kappa=float(h.kappa.median())))
    T = pd.DataFrame(tom).sort_values(["so_thuoc_qua", "trung_vi_kappa"], ascending=False)
    print("\n=== chon cach ===")
    print(T.to_string(index=False))
    chon = T.iloc[0].cach
    giu = list(TH[(TH.cach == chon) & TH.qua].thuoc)
    loai = list(TH[(TH.cach == chon) & ~TH.qua].thuoc)
    print(f"\nCHON: {chon}\nthuoc giu ({len(giu)}): {giu}\nthuoc loai ({len(loai)}): {loai}")
    pd.DataFrame(dict(thuoc=thuoc, giu=[a in giu for a in thuoc])).assign(cach=chon).to_csv(
        OUT / "hag_thuoc_giu.csv", index=False)


if __name__ == "__main__":
    main()
