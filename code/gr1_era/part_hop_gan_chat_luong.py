"""Mo ta hau nghiem (KHONG phai phep thu): tieu chi "hop hang xom o moi o phan biet" manh den dau o ca ba dot GO, GP, GR?
Mot bo gen khong mang gene nao se hop bat ky ban ghi NHAY nao, nen o nhu the khong rieng cho bo gen ay.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_hop_gan_chat_luong.py > results/ung_vien_moi_20270113/part_hop_gan_chat_luong_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}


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


def kieu_hinh(*tep):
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


def gene_map(*thu_muc):
    G = pd.concat([pd.read_csv(f, dtype=str) for d in thu_muc for f in sorted((ROOT / d).glob("*.csv"))]).drop_duplicates(["bo_gen", "ho"])
    G = G[~G.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
    return {g: sorted(set(x.ho)) for g, x in G.groupby("bo_gen")}


print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print("Cau hoi: trong cac ca 'hop hang xom o moi o phan biet', bao nhieu ca dua vao mot bo gen CO gene khop mot hang xom KHANG,")
print("va bao nhieu ca chi la bo gen TRONG gene khop mot hang xom NHAY (ca nao cung hop)?\n")
GEN = gene_map("results/csdl_sai_goi_20270108/gl_gene_tung", "results/du_an_moi_20270112/gp_gene_tung", "results/lap_lai_du_an_20270114/gr_gene_tung")
KH = kieu_hinh(ROOT / "results/csdl_sai_goi_20270108/gl_bvbrc_amr.csv", ROOT / "results/csdl_sai_goi_20270108/gl_bvbrc_amr_them.csv",
               ROOT / "results/lang_gieng_csdl_20270111/go_bvbrc_amr.csv", ROOT / "results/du_an_moi_20270112/gp_bvbrc_amr.csv",
               ROOT / "results/lap_lai_du_an_20270114/gr_bvbrc_amr.csv")
dot = [("GO, chin ung vien cua dem 54", [("590.12216", None), ("590.12690", None), ("590.13762", None), ("590.15405", None),
                                         ("590.15759", None), ("590.16236", None), ("590.16351", None), ("590.16407", None), ("590.17313", None)]),
       ("GP, tam ca cua PRJNA183848 (mo rong muoi vi tri)", None),
       ("GR, hai ca cua PRJNA183847 (mo rong muoi vi tri)", None)]
# GP va GR: doc tu console hau nghiem
import re
gp = re.findall(r"^(590\.\d+)\s+(590\.\d+)\s+(\d+)\s+(-?\d+)$",
                open(ROOT / "results/du_an_moi_20270112/part_gp_hau_nghiem_console.txt", encoding="utf-8").read(), re.M)
gr = pd.read_csv(ROOT / "results/lap_lai_du_an_20270114/gr_hop_gan.csv", dtype={"bo_gen": str, "hang_xom": str})
D54 = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})


def xet(ten, cap):
    print(f"--- {ten}: {len(cap)} ca")
    manh = 0
    for g, h in cap:
        ho = GEN.get(g, [])
        me, lg = KH.get(g, {}), KH.get(h, {})
        o = [t for t in THUOC if t in me and t in lg and me[t] != lg[t]]
        khang = sum(1 for t in o if lg[t] == 1)
        manh += int(khang > 0 and len(ho) > 0)
        print(f"   {g} voi {h}: bo gen co {len(ho)} ho gene | o phan biet {len(o)} | trong do hang xom KHANG {khang}")
    print(f"   => ca dua vao gene khop hang xom khang: {manh} tren {len(cap)}\n")


cap54 = []
for g in [x[0] for x in dot[0][1]]:
    d = D54[(D54.bo_gen == g) & (D54.hop_lg == 1)]
    if len(d):
        cap54.append((g, d.lang_gieng.iloc[0]))
xet(dot[0][0], cap54)
xet(dot[1][0], [(a, b) for a, b, _, _ in gp])
xet(dot[2][0], list(zip(gr.bo_gen, gr.hang_xom)))

# Tieu chi chat hon: hop hang xom o moi o phan biet VA bo gen co gene khop it nhat mot o ma hang xom KHANG.
print("\n\n=== Tieu chi chat hon, ap dung cho ca hai nhom cua dem 54 ===")
C = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})
for nhom in ("trai", "doi_chung"):
    d = C[C.nhom == nhom]
    tong = d.bo_gen.nunique()
    long_, chat = set(), set()
    for (g, h), x in d.groupby(["bo_gen", "lang_gieng"]):
        if len(x) >= 2 and x.hop_lg.sum() == len(x):
            long_.add(g)
            if (x.kieu_hinh_lg == 1).any() and len(GEN.get(g, [])) > 0:
                chat.add(g)
    print(f"  {nhom}: {tong} ban ghi co o phan biet | tieu chi cu {len(long_)} | tieu chi chat hon {len(chat)}")
    if chat:
        print(f"     cac ca chat: {sorted(chat)}")

from scipy.stats import fisher_exact as _fe
for ten, a, n_a, b, n_b in (("tieu chi cu, theo tung cap", 12, 112, 4, 550),
                            ("tieu chi chat hon", 2, 112, 2, 550)):
    o, p = _fe([[a, n_a - a], [b, n_b - b]], alternative="greater")
    print(f"\n{ten}: trai {a}/{n_a} ({a / n_a:.4f}) | doi chung {b}/{n_b} ({b / n_b:.4f}) | ti so chenh {o:.2f} | p mot phia {p:.4f}")
    print("   da lam tron de doi chieu: p " + ("nho hon 0.0001" if p < 0.0001 else f"{p:.2f}"))
print("\nDoc hieu: dinh nghia cua dem 54 ('moi o phan biet cua ban ghi, voi moi hang xom') cho 9 va 6;")
print("dinh nghia theo tung cap ('moi o phan biet doi voi MOT hang xom') cho 12 va 4. Hai dinh nghia khac nhau va phai goi dung ten.")
