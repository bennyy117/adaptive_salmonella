"""Dem thu nam muoi tu: cham GO1 toi GO3 theo PREREGISTRATION_GO.md.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_go.py > results/lang_gieng_csdl_20270111/part_go_console.txt
"""
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import binomtest, fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lang_gieng_csdl_20270111"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {f: float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean()) for f, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family")}


def goi(r):
    ph = str(r.resistant_phenotype).lower()
    if ph in ("resistant", "intermediate"):
        return 1
    if ph == "susceptible":
        return 0
    try:
        v = float(r.measurement_value)
    except (TypeError, ValueError):
        return None
    if str(r.measurement_sign) in ("<=", "<"):
        return 0
    return int(v * (2 if str(r.measurement_sign) == ">" else 1) >= NG[r.thuoc])


def bang_kieu_hinh(*tep):
    A = pd.concat([pd.read_csv(f, dtype=str) for f in tep if Path(f).exists()])
    for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
        if c not in A.columns:
            A[c] = None
    A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()].copy()
    A["goi"] = [goi(r) for r in A.itertuples()]
    kh = {}
    for (g, d), x in A.groupby(["genome_id", "thuoc"]):
        v = set(x.goi.dropna().astype(int))
        if len(v) == 1:
            kh.setdefault(str(g), {})[d] = v.pop()
    return kh


G = ROOT / "results/csdl_sai_goi_20270108"
kh = bang_kieu_hinh(G / "gl_bvbrc_amr.csv", G / "gl_bvbrc_amr_them.csv", OUT / "go_bvbrc_amr.csv")
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((G / "gl_gene_tung").glob("*.csv"))])
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
gen_cua = {str(g): (x.ho.tolist(), x.lop.tolist()) for g, x in Gn.groupby("bo_gen")}


def luat(g):
    ten, lop = gen_cua.get(g, ([], []))
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if str(t).startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}


C = pd.read_csv(OUT / "go_cap.csv", dtype={"bo_gen": str, "lang_gieng": str})
print(f"cap lang gieng: {len(C)} | ban ghi co lang gieng: {C.bo_gen.nunique()} | theo nhom: {C.groupby('nhom').bo_gen.nunique().to_dict()}")
rows = []
for r in C.itertuples():
    me, lg = kh.get(r.bo_gen, {}), kh.get(r.lang_gieng, {})
    lu = luat(r.bo_gen)
    for t in THUOC:
        if t in me and t in lg and me[t] != lg[t]:
            rows.append(dict(bo_gen=r.bo_gen, nhom=r.nhom, lang_gieng=r.lang_gieng, lech=r.lech, thuoc=t,
                             kieu_hinh_minh=me[t], kieu_hinh_lg=lg[t], gene=lu[t], hop_minh=int(lu[t] == me[t]), hop_lg=int(lu[t] == lg[t])))
D = pd.DataFrame(rows)
D.to_csv(OUT / "go_o_phan_biet.csv", index=False)
kq = {}
if not len(D):
    print("khong co o phan biet nao"); kq = {k: "KHONG PHAI PHEP THU" for k in ("GO1", "GO2", "GO3")}
else:
    print(f"\no phan biet: {len(D)} | theo nhom: {D.groupby('nhom').size().to_dict()}")
    for nhom in ("trai", "doi_chung"):
        d = D[D.nhom == nhom]
        if len(d):
            print(f"  {nhom}: {len(d)} o | hop lang gieng {int(d.hop_lg.sum())} | hop chinh no {int(d.hop_minh.sum())} | ti le hop lang gieng {d.hop_lg.mean():.4f}")
    dt_ = D[D.nhom == "trai"]; dc = D[D.nhom == "doi_chung"]
    if len(dt_) >= 50:
        a, b = int(dt_.hop_lg.sum()), int(dt_.hop_minh.sum())
        p1 = binomtest(a, a + b, 0.5, alternative="greater").pvalue
        print(f"\nGO1: nhom trai hop lang gieng {a} so voi hop chinh no {b} | p nhi thuc mot phia {p1:.5f}")
        kq["GO1"] = "DAT" if (a > b and p1 < 0.01) else "TRUOT"
    else:
        print(f"\nGO1: khong du o phan biet ({len(dt_)})"); kq["GO1"] = "KHONG PHAI PHEP THU"
    if len(dc) >= 50:
        a2, b2 = int(dc.hop_lg.sum()), int(dc.hop_minh.sum())
        print(f"GO2: doi chung hop lang gieng {a2} so voi hop chinh no {b2}")
        kq["GO2"] = "DAT" if b2 >= a2 else "TRUOT"
        if len(dt_) >= 50:
            o, p3 = fisher_exact([[int(dt_.hop_lg.sum()), int(dt_.hop_minh.sum())], [a2, b2]], alternative="greater")
            chenh = dt_.hop_lg.mean() - dc.hop_lg.mean()
            print(f"GO3: ti le hop lang gieng trai {dt_.hop_lg.mean():.4f} so voi doi chung {dc.hop_lg.mean():.4f} | chenh {chenh:+.4f} | OR {o:.2f} | p {p3:.5f}")
            kq["GO3"] = "DAT" if (chenh >= 0.15 and p3 < 0.01) else "TRUOT"
        else:
            kq["GO3"] = "KHONG PHAI PHEP THU"
    else:
        print(f"GO2: khong du o phan biet doi chung ({len(dc)})"); kq["GO2"] = kq["GO3"] = "KHONG PHAI PHEP THU"
if len(D):
    _t, _c = D[D.nhom == "trai"], D[D.nhom == "doi_chung"]
    print(f"\nda lam tron de doi chieu: ti le hop lang gieng trai {_t.hop_lg.mean() * 100:.1f} phan tram | "
          f"doi chung {_c.hop_lg.mean() * 100:.1f} phan tram | chenh {(_t.hop_lg.mean() - _c.hop_lg.mean()) * 100:.1f} diem | nguong da dang ky 15 diem")
    print("p mot phia cua GO3 nho hon 0.00001")
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "go_ket_qua.csv", header=["ket_qua"])
