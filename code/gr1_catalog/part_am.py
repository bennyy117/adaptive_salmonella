"""Dot AM: sua mot loi cua dot AK, roi lap lai tren nua nhan da bi loai oan.

  python code/gr1_catalog/part_am.py > results/gr1_catalog_20261208/part_am_console.txt

DINH CHINH. Dot AK loai ca nhom nhan `kieu_hinh` cua cohort ngoai voi ly do "75,9 phan tram nhom ay
la du doan cua mot mo hinh XGBoost". Cau do sai: con so 75,9 phan tram thuoc bang nhan cu
(seqgraph_data/external_labels.csv). Bang external_labels_lab_plus_mic_clsi.csv khong chua nhan may
nao. `kieu_hinh` = o da co kieu hinh (Resistant / Susceptible) do phong thi nghiem ghi san;
`MIC` = o chua co chu S hay R nhung co nong do do, du an tu xep lop theo nguong CLSI. Ca hai nua
deu la du lieu phong thi nghiem; khac nhau o cho ai xep lop. Con so cua dot AK dung tren nua no
chay (nua `MIC`); cai sai la ly do loai nua kia va cau mo ta.

Dot nay lap lai phan tich cua AK tren nua `kieu_hinh`, tren nua `MIC`, va gop ca hai nua.
Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AM.md. Cho nao ban chot truoc
khong noi ro thi lay cach doc sat chu nhat va in mot dong "MO HO" ngay tai cho.
Moi so nam duoi dong HAU NGHIEM o cuoi la so them, khong co du doan chot truoc.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact, binomtest, rankdata

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
RES = ROOT / "results/gr1_residual_20261206"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
DRUGS = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]      # sau thuoc chung cho moi con so gop
NUA = ["kieu_hinh", "MIC"]
BA = NUA + ["gop"]
TEN = {"kieu_hinh": "nua kieu_hinh (lab tu ghi S hay R)",
       "MIC": "nua MIC (lab do nong do, du an xep lop theo CLSI)",
       "gop": "gop ca hai nua (moi nhan lab)"}
KQ = []
DOI = {}      # cach doc khac cua mot du doan -> co lam doi ket qua khong


def chot(ma, loi, quan_sat, ket):
    """In dong ket cua mot du doan theo mau cua du an va ghi lai de tong ket."""
    nhan = "khong danh gia duoc" if ket is None else ("dat" if ket else "TRUOT")
    print(f"{ma} du doan: {loi} -> {quan_sat} -> {nhan}")
    KQ.append(dict(du_doan=ma, loi=loi, quan_sat=quan_sat, ket_qua=nhan))
    return ket


def tl(k, n, so=4):
    return f"{k / n:.{so}f}" if n else "khong xac dinh"


def pt(k, n):
    return f"{k / n:.1%}" if n else "khong xac dinh"


def kw(k, n):
    lo, hi = K.wilson(k, n)
    return f"[{lo:.4f}; {hi:.4f}]"


# ---------------------------------------------------------------- nap du lieu
X, Y, sv = K.load_external()
GOC = {d: list(v) for d, v in K.CN.FAM_DRUG.items()}
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
# khoa bo gen ngoai phai la CHUOI (590.1223 khac 590.12230): doc bang read_keyed cua du an
src_all = K.CO.read_keyed(RES / "external_labels_lab_plus_mic_clsi_source.csv", numeric=False)
Y_all = K.CO.read_keyed(RES / "external_labels_lab_plus_mic_clsi.csv")
assert X.index.is_unique and src_all.index.is_unique and X.index.isin(src_all.index).all()
src = src_all.reindex(index=X.index, columns=K.DRUGS)
meta = K.CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
year = pd.to_numeric(meta.year, errors="coerce").reindex(X.index)
SVA = np.array(sv.tolist(), dtype=object)
n_ho = X.to_numpy().sum(axis=1).astype(int)
nho = n_ho == 0                                          # bo gen trong ho gene: tong 30 cot bang 0


def nguon_la(ten, d, bang=None):
    """Mat na cac o co nguon nhan dung bang `ten` (o rong khong bao gio khop)."""
    b = src if bang is None else bang
    return np.array([v == ten for v in b[d].tolist()], dtype=bool)


print("DOT AM: sua mot loi cua dot AK, roi lap lai tren nua nhan da bi loai oan")
print("dinh chinh: nhom `kieu_hinh` KHONG chua du doan cua mo hinh nao. `kieu_hinh` = kieu hinh do")
print("phong thi nghiem ghi san; `MIC` = nong do do duoc, du an xep lop theo CLSI. Ca hai nua deu la")
print("du lieu phong thi nghiem. Con so cua dot AK dung tren nua no chay; cai sai la ly do loai nua")
print("kia va cau mo ta.")
print(f"\n{len(X)} bo gen ngoai | {X.shape[1]} cot ho gene | {int(nho.sum())} bo gen mang 0 ho "
      f"({nho.mean():.1%} ca cohort) | {sv.nunique()} serovar, {int(sv.isna().sum())} bo gen thieu serovar")

print("\ndanh muc sua 08/12 = K.revise(K.audit(X, Y, FAM_DRUG), FAM_DRUG) tren ca cohort ngoai:")
print(K.fmt_cat_diff(GOC, cat_sua))
MONG = {("AXO", "blaHERA", "bo"), ("CIP", "gyrA", "bo"), ("GEN", "aph", "bo"), ("GEN", "ant", "them")}
THUC = set()
for d in K.DRUGS:
    THUC |= {(d, f, "bo") for f in set(GOC[d]) - set(cat_sua[d])}
    THUC |= {(d, f, "them") for f in set(cat_sua[d]) - set(GOC[d])}
print("  khop voi bon dong ghi trong ban chot truoc (bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi "
      f"GEN, them ant vao GEN): {'co' if THUC == MONG else 'KHONG'}")

# ---------------------------------------------------------------- hai nua nguon nhan
S_KH = {d: nguon_la("kieu_hinh", d) for d in K.DRUGS}
S_MIC = {d: nguon_la("MIC", d) for d in K.DRUGS}
LAB = {d: Y[d].notna().to_numpy() for d in K.DRUGS}
M = {"kieu_hinh": {d: S_KH[d] & LAB[d] for d in K.DRUGS},     # nguon kieu_hinh VA nhan khong rong
     "MIC": {d: S_MIC[d].copy() for d in K.DRUGS}}            # nguon MIC
M["gop"] = {d: M["kieu_hinh"][d] | M["MIC"][d] for d in K.DRUGS}
RULE = {d: K.rule_pred(X, cat_sua, d) for d in K.DRUGS}
RULE_GOC = {d: K.rule_pred(X, GOC, d) for d in K.DRUGS}
YB = {d: (Y[d].fillna(0).to_numpy() > 0) for d in K.DRUGS}

print("\n" + "=" * 30, "nguon nhan tung thuoc, trong 2.518 bo gen")
gia_tri = sorted({v for d in K.DRUGS for v in src[d].tolist() if isinstance(v, str)})
print(f"gia tri co trong bang nguon: {gia_tri} (ngoai ra la o rong)")
NG = pd.DataFrame([dict(thuoc=d, co_nhan=int(LAB[d].sum()), nguon_kieu_hinh=int(S_KH[d].sum()),
                        nguon_MIC=int(S_MIC[d].sum()),
                        kieu_hinh_ma_nhan_rong=int((S_KH[d] & ~LAB[d]).sum()),
                        MIC_ma_nhan_rong=int((S_MIC[d] & ~LAB[d]).sum()),
                        co_nhan_ma_khong_nguon=int((LAB[d] & ~S_KH[d] & ~S_MIC[d]).sum()),
                        trong_sau_thuoc_gop=d in DRUGS) for d in K.DRUGS])
NG.to_csv(OUT / "am_nguon.csv", index=False)
print(NG.to_string(index=False))
sach = int(NG.kieu_hinh_ma_nhan_rong.sum() + NG.MIC_ma_nhan_rong.sum() + NG.co_nhan_ma_khong_nguon.sum())
print(f"o co nguon ma nhan rong, hoac co nhan ma khong co nguon: {sach} "
      f"(bang 0 thi hai nua phu het va khong chong len nhau)")


def dem_kh(Yf, Sf, drugs):
    return sum(int((nguon_la("kieu_hinh", d, Sf) & Yf[d].notna().to_numpy()).sum()) for d in drugs)


assert list(src_all.index) == list(Y_all.index)
print(f"so o `kieu_hinh` co nhan: toan bang nhan {len(Y_all)} bo gen x 10 thuoc = "
      f"{dem_kh(Y_all, src_all, K.DRUGS)}; trong {len(X)} bo gen cua tap phan tich: 10 thuoc "
      f"{dem_kh(Y, src, K.DRUGS)}, bay thuoc chinh {dem_kh(Y, src, K.PRIMARY)}, sau thuoc chung "
      f"{dem_kh(Y, src, DRUGS)}")
print("MO HO: ban chot truoc viet nua `kieu_hinh` co 6.446 o. Do la so o cua CA bang nhan (ke ca bo gen")
print("  ngoai tap 2.518 va ca muoi thuoc). Dinh nghia da chot dung tap 2.518 bo gen va sau thuoc chung,")
print("  nen moi con so gop duoi day tinh tren so o `sau thuoc chung` o dong tren.")


def dem(nua, d, rule=None):
    m, y, r = M[nua][d], YB[d], (RULE if rule is None else rule)[d]
    return dict(nua=nua, thuoc=d, o=int(m.sum()), R=int((m & y).sum()), S=int((m & ~y).sum()),
                R_trong=int((m & y & nho).sum()), FN=int((m & y & ~r).sum()),
                FN_trong=int((m & y & ~r & nho).sum()), FP=int((m & ~y & r).sum()))


print("\ndoi chieu voi nhung gi da biet truoc khi chay (dem 06/12, muc D2: danh muc GOC, bay thuoc chinh):")
for nua, mong in (("kieu_hinh", (633, 21, 20)), ("MIC", (1510, 33, 51))):
    t = pd.DataFrame([dem(nua, d, RULE_GOC) for d in K.PRIMARY])
    co = (int(t.R.sum()), int(t.FN.sum()), int(t.FP.sum()))
    print(f"  nua {nua}: {co[0]} o khang, luat bo sot {co[1]}, bao nham {co[2]} | ban chot truoc ghi "
          f"{mong[0]}, {mong[1]}, {mong[2]} -> {'khop' if co == mong else 'KHONG khop'}")

# ---------------------------------------------------------------- bang theo thuoc
print("\n" + "=" * 30, "theo thuoc, danh muc sua, tung nua va gop")
BD = pd.DataFrame([dem(nua, d) for nua in BA for d in DRUGS])
AUG = pd.DataFrame([dem("kieu_hinh", "AUG")])
pd.concat([BD.assign(trong_so_gop=True), AUG.assign(trong_so_gop=False)], ignore_index=True).to_csv(
    OUT / "am_by_drug.csv", index=False)
for nua in BA:
    print(f"\n{TEN[nua]}:")
    print(BD[BD.nua == nua].drop(columns="nua").to_string(index=False))
print("\nAUG (chi co o nua kieu_hinh, bao rieng, KHONG gop vao con so nao):")
print(AUG.drop(columns="nua").to_string(index=False))
try:
    ak = pd.read_csv(OUT / "ak_by_drug.csv")
    cot = ["thuoc", "o", "R", "R_trong", "FN", "FN_trong", "FP"]
    moi = BD[BD.nua == "MIC"][cot].astype(str).to_numpy().tolist()
    print("\nnua MIC o tren so voi bang ak_by_drug.csv cua dot AK: "
          f"{'khop tung o' if moi == ak[cot].astype(str).to_numpy().tolist() else 'KHONG khop'}")
except FileNotFoundError:
    print("\n(khong tim thay ak_by_drug.csv de doi chieu)")

# ---------------------------------------------------------------- bang hai nua canh nhau
print("\n" + "=" * 30, "BANG PHAI BAO: hai nua canh nhau va bang gop (sau thuoc, danh muc sua)")
T, G = {}, {}
for nua in BA:
    t = BD[BD.nua == nua]
    v = {c: int(t[c].sum()) for c in ("o", "R", "S", "R_trong", "FN", "FN_trong", "FP")}
    assert v["R_trong"] == v["FN_trong"]     # bo gen trong ho gene thi luat khong bao gio goi khang
    co_nhan = np.zeros(len(X), bool); co_khang = np.zeros(len(X), bool)
    for d in DRUGS:
        co_nhan |= M[nua][d]; co_khang |= M[nua][d] & YB[d]
    G[nua] = (co_nhan, co_khang)
    v["R_sau"] = v["R"] - v["R_trong"]; v["FN_sau"] = v["FN"] - v["FN_trong"]
    v["bg_co_nhan"] = int(co_nhan.sum()); v["bg_co_khang"] = int(co_khang.sum())
    v["bg_co_khang_trong"] = int((co_khang & nho).sum())
    v["bg_khong_khang"] = int((co_nhan & ~co_khang).sum())
    v["bg_khong_khang_trong"] = int((co_nhan & ~co_khang & nho).sum())
    T[nua] = v


def cot_bang(v):
    truoc = v["FN"] / v["R"] if v["R"] else np.nan
    sau = v["FN_sau"] / v["R_sau"] if v["R_sau"] else np.nan
    giam = 1 - sau / truoc if (v["R"] and v["R_sau"] and v["FN"]) else np.nan
    return {"o co nhan": f"{v['o']}",
            "o khang": f"{v['R']}",
            "o luat bo sot": f"{v['FN']}",
            "o bo sot thuoc bo gen trong ho gene": f"{v['FN_trong']}",
            "phan o bo sot thuoc bo gen trong ho gene": f"{pt(v['FN_trong'], v['FN'])}",
            "ti le bo sot TRUOC khi dat sang mot ben": f"{tl(v['FN'], v['R'])} {kw(v['FN'], v['R'])}",
            "o khang con lai sau khi dat sang mot ben": f"{v['R_sau']}",
            "o bo sot con lai sau khi dat sang mot ben": f"{v['FN_sau']}",
            "ti le bo sot SAU khi dat sang mot ben": f"{tl(v['FN_sau'], v['R_sau'])} {kw(v['FN_sau'], v['R_sau'])}",
            "ti le bo sot giam (tuong doi)": f"{giam:.1%}",
            "o luat bao nham (tren o nhay)": f"{v['FP']} tren {v['S']}",
            "bo gen co nhan": f"{v['bg_co_nhan']}",
            "bo gen co khang": f"{v['bg_co_khang']}",
            "bo gen co khang ma trong ho gene": f"{v['bg_co_khang_trong']}",
            "ti le bo gen co khang ma trong ho gene":
                f"{tl(v['bg_co_khang_trong'], v['bg_co_khang'])} "
                f"{kw(v['bg_co_khang_trong'], v['bg_co_khang'])}"}


B = pd.DataFrame({nua: cot_bang(T[nua]) for nua in BA})
B.columns = ["nua kieu_hinh", "nua MIC", "GOP ca hai nua"]
print(B.to_string())
rows = []
for nua in BA:
    v = dict(T[nua]); r = dict(nua=nua, **v)
    r["phan_FN_trong"] = v["FN_trong"] / v["FN"] if v["FN"] else np.nan
    r["bo_sot_truoc"] = v["FN"] / v["R"]; r["bo_sot_truoc_lo"], r["bo_sot_truoc_hi"] = K.wilson(v["FN"], v["R"])
    r["bo_sot_sau"] = v["FN_sau"] / v["R_sau"]
    r["bo_sot_sau_lo"], r["bo_sot_sau_hi"] = K.wilson(v["FN_sau"], v["R_sau"])
    r["giam"] = 1 - r["bo_sot_sau"] / r["bo_sot_truoc"] if v["FN"] else np.nan
    r["ti_le_trong"] = v["bg_co_khang_trong"] / v["bg_co_khang"]
    r["ti_le_trong_lo"], r["ti_le_trong_hi"] = K.wilson(v["bg_co_khang_trong"], v["bg_co_khang"])
    rows.append(r)
pd.DataFrame(rows).round(6).to_csv(OUT / "am_hai_nua.csv", index=False)
ca_hai = int((G["kieu_hinh"][0] & G["MIC"][0]).sum())
ca_hai_khang = int((G["kieu_hinh"][1] & G["MIC"][1]).sum())
print(f"\nghi chu doc bang: {ca_hai} bo gen co o o CA hai nua (thuoc nay lab ghi S hay R, thuoc kia chi co "
      f"nong do); {ca_hai_khang} bo gen co khang o ca hai nua.")
if ca_hai == 0:
    print("  hai nua roi nhau theo bo gen, nen cot gop la tong cua hai cot kia, ca ve o lan ve bo gen.")
else:
    print("  vi the cot gop ve bo gen khong phai la tong hai cot kia; ve o thi dung la tong.")
print("cot `GOP ca hai nua` la con so dung cua cohort ngoai: no dung moi nhan phong thi nghiem.")

# ---------------------------------------------------------------- AM1
kh, mi, go = T["kieu_hinh"], T["MIC"], T["gop"]
print("\n" + "=" * 30, "AM1 o ma luat bo sot tren nua kieu_hinh thuoc ve dau")
print(f"luat bo sot {kh['FN']} tren {kh['R']} o khang = {tl(kh['FN'], kh['R'])} {kw(kh['FN'], kh['R'])}")
print(f"trong so ay {kh['FN_trong']} o ({pt(kh['FN_trong'], kh['FN'])}) thuoc bo gen trong ho gene; "
      f"khoang Wilson cua phan ay {kw(kh['FN_trong'], kh['FN'])}")
chot("AM1", "tu mot nua so o luat bo sot tren nua kieu_hinh thuoc bo gen trong ho gene",
     f"{kh['FN_trong']} tren {kh['FN']} = {pt(kh['FN_trong'], kh['FN'])}",
     None if kh["FN"] == 0 else 2 * kh["FN_trong"] >= kh["FN"])

# ---------------------------------------------------------------- AM2
print("\n" + "=" * 30, "AM2 dat cac o ay sang mot ben thi ti le bo sot giam bao nhieu")
print(f"truoc: {kh['FN']} tren {kh['R']} o = {tl(kh['FN'], kh['R'])} {kw(kh['FN'], kh['R'])}")
print(f"dat sang mot ben: {kh['FN_sau']} tren {kh['R_sau']} o = {tl(kh['FN_sau'], kh['R_sau'])} "
      f"{kw(kh['FN_sau'], kh['R_sau'])}")
if kh["FN"] and kh["R_sau"]:
    giam = 1 - (kh["FN_sau"] / kh["R_sau"]) / (kh["FN"] / kh["R"])
    # giam >= 1/3  <=>  3 * FN_sau * R <= 2 * FN * R_sau (so nguyen, khong lam tron)
    chot("AM2", "ti le bo sot tren nua kieu_hinh giam it nhat mot phan ba", f"giam {giam:.1%}",
         3 * kh["FN_sau"] * kh["R"] <= 2 * kh["FN"] * kh["R_sau"])
else:
    chot("AM2", "ti le bo sot tren nua kieu_hinh giam it nhat mot phan ba", "khong co o bo sot", None)

# ---------------------------------------------------------------- AM3
print("\n" + "=" * 30, "AM3 bao nhieu bo gen co khang cua nua kieu_hinh ma trong ho gene")
a_kh, b_kh = kh["bg_co_khang_trong"], kh["bg_co_khang"]
a_mi, b_mi = mi["bg_co_khang_trong"], mi["bg_co_khang"]
a_go, b_go = go["bg_co_khang_trong"], go["bg_co_khang"]
print(f"bo gen co nhan o nua kieu_hinh: {kh['bg_co_nhan']}; co khang it nhat mot trong sau thuoc: {b_kh}")
print(f"trong {b_kh} bo gen co khang, mang 0 ho gene: {a_kh} = {tl(a_kh, b_kh)} {kw(a_kh, b_kh)}")
print("MO HO: `nam giua 0,5 va 4 phan tram` doc la khoang ho, dung 0,5 hay dung 4 phan tram thi khong dat.")
am3_ho = (1000 * a_kh > 5 * b_kh) and (100 * a_kh < 4 * b_kh)
DOI["AM3, khoang dong thay vi khoang ho"] = am3_ho != ((1000 * a_kh >= 5 * b_kh) and (100 * a_kh <= 4 * b_kh))
chot("AM3", "ti le bo gen co khang cua nua kieu_hinh mang 0 ho gene nam giua 0,5 va 4 phan tram",
     f"{a_kh} tren {b_kh} = {a_kh / b_kh:.2%}" if b_kh else "khong co bo gen co khang",
     None if b_kh == 0 else am3_ho)

# ---------------------------------------------------------------- AM4
print("\n" + "=" * 30, "AM4 ti le ay co cao hon nua MIC khong")
print(f"nua kieu_hinh: {a_kh} tren {b_kh} = {tl(a_kh, b_kh, 5)} {kw(a_kh, b_kh)}")
print(f"nua MIC, tinh lai: {a_mi} tren {b_mi} = {tl(a_mi, b_mi, 5)} {kw(a_mi, b_mi)} "
      f"(dot AK ghi 9 tren 805 -> {'khop' if (a_mi, b_mi) == (9, 805) else 'KHONG khop'})")
hon_chu = None if b_kh == 0 else 10000 * a_kh > 112 * b_kh             # cao hon con so 1,12 phan tram
hon_dung = None if (b_kh == 0 or b_mi == 0) else a_kh * b_mi > a_mi * b_kh  # cao hon ti le tinh lai
print("MO HO: moc so sanh la con so `1,12 phan tram` ghi trong ban chot truoc, hay ti le nua MIC tinh lai "
      f"({tl(a_mi, b_mi, 5)})? Cham theo con so da ghi; cach doc kia cho "
      f"{'cung ket qua' if hon_chu == hon_dung else 'ket qua KHAC'} "
      f"({'cao hon' if hon_dung else 'khong cao hon'} ti le tinh lai).")
DOI["AM4, so voi ti le nua MIC tinh lai thay vi con so 1,12 phan tram"] = hon_chu != hon_dung
chot("AM4", "ti le ay cao hon 1,12 phan tram cua nua MIC",
     f"{a_kh / b_kh:.2%} so voi 1,12% (nua MIC tinh lai {a_mi / b_mi:.2%})" if b_kh and b_mi else "khong xac dinh",
     hon_chu)

# ---------------------------------------------------------------- AM5
print("\n" + "=" * 30, "AM5 bang muc nen cua dot AK co con dung khi gop hai nua khong")
s, _, _ = C.load()
Xi0, Yi0, _, _ = K.load_internal()
du = s.index.isin(Xi0.index)
Xi = Xi0.reindex(s.index); Yi = Yi0.reindex(s.index)
nho_i = (Xi.fillna(0).to_numpy().sum(axis=1) == 0) & du
co_khang_i = np.zeros(len(s), bool)
for d in DRUGS:
    co_khang_i |= (Yi[d].fillna(0).to_numpy() > 0)
co_khang_i &= du
nam = s.year.to_numpy()
cu = np.isin(nam, [2015, 2016]); moi_ = (nam >= 2017) & (nam <= 2022)
print(f"noi bo, tinh lai tu dau: {len(s)} bo gen Typhimurium, {int((~du).sum())} bo gen thieu trong ma tran ho; "
      f"nam {int(nam.min())} toi {int(nam.max())}, {int((~cu & ~moi_).sum())} bo gen nam ngoai hai khoang nam")
a_i, b_i = int((co_khang_i & nho_i).sum()), int(co_khang_i.sum())
a_cu, b_cu = int((co_khang_i & nho_i & cu).sum()), int((co_khang_i & cu).sum())
a_mo, b_mo = int((co_khang_i & nho_i & moi_).sum()), int((co_khang_i & moi_).sum())
print(f"  lo 2015 va 2016: {a_cu} tren {b_cu} (ban chot truoc ghi 15 tren 120 -> "
      f"{'khop' if (a_cu, b_cu) == (15, 120) else 'KHONG khop'})")
print(f"  2017 toi 2022:   {a_mo} tren {b_mo} (ban chot truoc ghi 1 tren 128 -> "
      f"{'khop' if (a_mo, b_mo) == (1, 128) else 'KHONG khop'})")
rows = []
for ten, k_, n_ in (("ngoai, nua kieu_hinh", a_kh, b_kh), ("ngoai, nua MIC", a_mi, b_mi),
                    ("ngoai, GOP ca hai nua", a_go, b_go), ("noi bo, tat ca", a_i, b_i),
                    ("noi bo, 2015 va 2016", a_cu, b_cu), ("noi bo, 2017 toi 2022", a_mo, b_mo)):
    lo, hi = K.wilson(k_, n_)
    rows.append(dict(nhom=ten, trong_ho_gene=k_, bo_gen_co_khang=n_, ti_le=k_ / n_ if n_ else np.nan,
                     lo=lo, hi=hi))
MN = pd.DataFrame(rows)
p_cu = a_cu / b_cu; p_mo = a_mo / b_mo
so = []
for ten, k_, n_ in (("ngoai, nua kieu_hinh", a_kh, b_kh), ("ngoai, nua MIC", a_mi, b_mi),
                    ("ngoai, GOP ca hai nua", a_go, b_go)):
    lo, hi = K.wilson(k_, n_)
    so.append(dict(muc_nen=ten, ti_le=k_ / n_,
                   lo_cu_gap_may_lan=(p_cu / (k_ / n_)) if k_ else np.inf,
                   gap_tu_5_lan=bool(a_cu * n_ >= 5 * k_ * b_cu),
                   ti_le_moi_trong_khoang=bool(lo <= p_mo <= hi),
                   ky_vong_lo_cu=b_cu * k_ / n_, quan_sat_lo_cu=a_cu,
                   ky_vong_moi=b_mo * k_ / n_, quan_sat_moi=a_mo,
                   p_fisher_noi_bo_cao_hon=fisher_exact([[a_i, b_i - a_i], [k_, n_ - k_]],
                                                        alternative="greater")[1],
                   p_nhi_thuc_noi_bo=binomtest(a_i, b_i, k_ / n_, alternative="greater").pvalue if k_ else np.nan))
SO = pd.DataFrame(so)
MN.round(6).to_csv(OUT / "am_muc_nen.csv", index=False)
SO.to_csv(OUT / "am_muc_nen_so_sanh.csv", index=False)
print("\nbang muc nen: ti le bo gen CO KHANG ma mang 0 ho gene AMR, sau thuoc chung")
print(MN.round(4).to_string(index=False))
print("\nso lo noi bo voi tung muc nen cua cohort ngoai (dong GOP la dong cua du doan AM5):")
print(SO.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
lo_g, hi_g = K.wilson(a_go, b_go)
dk1 = a_cu * b_go >= 5 * a_go * b_cu
dk2 = lo_g <= p_mo <= hi_g
print("MO HO: `muc nen gop cua cohort ngoai` doc la ti le theo BO GEN (bo gen co khang ma trong ho gene "
      "tren bo gen co khang) khi gop o cua hai nua, cung don vi voi bang muc nen cua dot AK.")
print(f"muc nen gop: {a_go} tren {b_go} = {tl(a_go, b_go, 5)} [{lo_g:.5f}; {hi_g:.5f}]")
print(f"  ve mot: lo 2015 va 2016 la {p_cu:.4f}, gap {(p_cu / (a_go / b_go)) if a_go else np.inf:.1f} lan muc nen "
      f"gop (can tu 5 lan) -> {'dat' if dk1 else 'TRUOT'}")
print(f"  ve hai: 2017 toi 2022 la {p_mo:.5f}, {'nam trong' if dk2 else 'nam NGOAI'} khoang Wilson "
      f"[{lo_g:.5f}; {hi_g:.5f}] -> {'dat' if dk2 else 'TRUOT'}")
chot("AM5", "lo noi bo 2015 va 2016 gap it nhat nam lan muc nen gop cua cohort ngoai, va noi bo 2017 toi "
     "2022 nam trong khoang Wilson 95 phan tram cua muc nen gop",
     f"gap {(p_cu / (a_go / b_go)) if a_go else np.inf:.1f} lan; {p_mo:.4f} "
     f"{'trong' if dk2 else 'NGOAI'} [{lo_g:.4f}; {hi_g:.4f}]", bool(dk1 and dk2))

# ---------------------------------------------------------------- AM6
print("\n" + "=" * 30, "AM6 serovar cua cac o khong gene khang nhieu hay it (nua kieu_hinh)")


def bang_serovar(nua):
    """Moi o khang cua mot nua: ti le khang thuoc ay trong cung serovar, tinh tren cac o CUNG NUA,
    bo chinh bo gen dang xet. Phan loai o nhu dot AK: khong_gene = bo gen trong ho gene; co_gene =
    luat goi khang; khac = luat bo sot nhung bo gen co mang ho gene khac."""
    out = []
    for d in DRUGS:
        m, y, r = M[nua][d], YB[d], RULE[d]
        for i in np.where(m & y)[0]:
            anh = (SVA == SVA[i]) & m
            anh[i] = False
            n_anh = int(anh.sum())
            out.append(dict(nua=nua, thuoc=d, genome=X.index[i], serovar=SVA[i], n_anh=n_anh,
                            ti_le=float(y[anh].mean()) if n_anh else np.nan,
                            loai="khong_gene" if (nho[i] and not r[i]) else
                                 ("co_gene" if r[i] else "khac")))
    return pd.DataFrame(out)


def mann(L):
    kg = L[L.loai == "khong_gene"].ti_le.to_numpy(); cg = L[L.loai == "co_gene"].ti_le.to_numpy()
    p = float(mannwhitneyu(kg, cg, alternative="less").pvalue) if len(kg) and len(cg) else np.nan
    return len(kg), len(cg), p


def tom_serovar(L):
    return L.groupby("loai").ti_le.agg(n="size", trung_vi="median", q25=lambda v: v.quantile(.25),
                                       q75=lambda v: v.quantile(.75)).round(4)


LS = {nua: bang_serovar(nua) for nua in NUA}
pd.concat([LS[n_] for n_ in NUA], ignore_index=True).to_csv(OUT / "am_serovar_rate.csv", index=False)
L = LS["kieu_hinh"]
print(f"o khang cua nua kieu_hinh: {len(L)}; o khong con o nao khac cung serovar cung nua de tinh ti le: "
      f"{int((L.n_anh == 0).sum())}; so o cung serovar it nhat {int(L.n_anh.min())}, "
      f"trung vi {int(L.n_anh.median())}")
L1 = L[L.n_anh >= 1]
print(tom_serovar(L1).to_string())
print("\ntheo thuoc, trung vi ti le khang cua serovar (nua kieu_hinh):")
print(L1.pivot_table(index="thuoc", columns="loai", values="ti_le", aggfunc="median").round(4).to_string())
n_kg, n_cg, p6 = mann(L1)
print(f"\nMann Whitney mot phia (o khong gene thap hon o co gene): p = {p6:.3g} (n {n_kg} so voi {n_cg})")
print("MO HO: ma cua dot AK chi giu o co tu 10 o khac cung serovar; ban chot truoc AM khong ghi nguong ay. "
      f"Cham theo dinh nghia da ghi (khong nguong); o day co {int((L.n_anh < 10).sum())} o duoi 10 o cung "
      "serovar. Cach doc co nguong 10 in o phan HAU NGHIEM.")
bs_r = L1[L1.loai != "co_gene"].ti_le.to_numpy(); cg_r = L1[L1.loai == "co_gene"].ti_le.to_numpy()
p6_rong = float(mannwhitneyu(bs_r, cg_r, alternative="less").pvalue) if len(bs_r) and len(cg_r) else np.nan
AM6_DOI = (not np.isnan(p6)) and (not np.isnan(p6_rong)) and ((p6 < 0.01) != (p6_rong < 0.01))
p6_10 = mann(L[L.n_anh >= 10])[2]
DOI["AM6, chi giu o co tu 10 o cung serovar (nhu ma dot AK)"] = bool((p6 < 0.01) != (p6_10 < 0.01))
DOI["AM6, `o khong gene` = moi o ma luat bo sot"] = bool(AM6_DOI)
print("MO HO: ban chot truoc AM khong dinh nghia `o khong gene`. Doc nhu ma dot AK (ma dot AM lap lai): o "
      "khang cua bo gen trong ho gene; `o co gene` = o khang ma luat goi khang. Nhom `khac` (luat bo sot nhung bo "
      "gen co mang ho gene khac) khong vao phep thu. Cach doc kia, `o khong gene` = MOI o ma luat bo sot "
      f"(n {len(bs_r)} so voi {len(cg_r)}), cho p = {p6_rong:.3g}, tuc "
      f"{'ket qua KHAC: ket qua AM6 phu thuoc cach doc nay' if AM6_DOI else 'cung ket qua'}.")
chot("AM6", "o khong gene nam trong serovar co ti le khang thuoc ay thap hon o co gene, Mann Whitney mot "
     "phia p duoi 0,01", f"p = {p6:.3g} (n {n_kg} so voi {n_cg})", None if np.isnan(p6) else p6 < 0.01)

# ---------------------------------------------------------------- AM7
print("\n" + "=" * 30, "AM7 nhom agar dilution co phai noi don cac o bo sot khong (nua kieu_hinh)")
# ten thuoc trong BV-BRC -> ma thuoc: dung bang da dung de dung nhan kieu_hinh (gr1_reads/evidence_followup.py)
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[raw.antibiotic.isin(list(AB))].copy()
raw["thuoc"] = raw.antibiotic.map(AB)
raw["pp"] = [v.strip() if isinstance(v, str) else "khong ghi" for v in raw.laboratory_typing_method.tolist()]
la_agar = np.array([v.casefold() == "agar dilution" for v in raw.pp.tolist()], dtype=bool)
la_lab = np.array([v != "Computational Method" for v in raw.evidence.tolist()], dtype=bool)
co_kh = np.array([v in ("Resistant", "Susceptible") for v in raw.resistant_phenotype.tolist()], dtype=bool)
cap_agar = set(zip(raw.genome_id[la_agar].tolist(), raw.thuoc[la_agar].tolist()))
cap_agar_kh = set(zip(raw.genome_id[la_agar & la_lab & co_kh].tolist(),
                      raw.thuoc[la_agar & la_lab & co_kh].tolist()))
pp_o = (raw[la_lab & co_kh].groupby(["genome_id", "thuoc"]).pp
        .agg(lambda v: " + ".join(sorted(set(v)))).to_dict())
AGAR = {d: np.array([(g, d) in cap_agar for g in X.index], dtype=bool) for d in K.PRIMARY}
AGAR_KH = {d: np.array([(g, d) in cap_agar_kh for g in X.index], dtype=bool) for d in K.PRIMARY}
print(f"gia tri cot laboratory_typing_method (muoi thuoc cua du an): {raw.pp.value_counts().to_dict()}")
print("so ban ghi Agar dilution theo thuoc:", raw[la_agar].thuoc.value_counts().to_dict())
rows = []
for d in DRUGS:
    fn = M["kieu_hinh"][d] & YB[d] & ~RULE[d]
    rows.append(dict(thuoc=d, FN=int(fn.sum()), FN_co_agar=int((fn & AGAR[d]).sum()),
                     FN_co_agar_kem_kieu_hinh=int((fn & AGAR_KH[d]).sum()),
                     FN_khong_tim_thay_ban_ghi_lab=int(sum((g, d) not in pp_o for g in X.index[fn]))))
AG = pd.DataFrame(rows)
AG.to_csv(OUT / "am_agar.csv", index=False)
print(AG.to_string(index=False))
fn_all, fn_ag = int(AG.FN.sum()), int(AG.FN_co_agar.sum())
print(f"trong {fn_all} o luat bo sot o nua kieu_hinh, {fn_ag} o ({pt(fn_ag, fn_all)}) thuoc bo gen co ban ghi "
      f"Agar dilution cho dung thuoc ay")
print("MO HO: `ban ghi Agar dilution cho thuoc ay` doc la bat ky ban ghi nao cua bo gen ay, dung thuoc ay, co "
      "laboratory_typing_method = Agar dilution; chi tinh ban ghi lab co kem kieu hinh thi duoc "
      f"{int(AG.FN_co_agar_kem_kieu_hinh.sum())} o. Dem tren sau thuoc chung nhu moi con so gop.")
DOI["AM7, chi tinh ban ghi lab co kem kieu hinh"] = bool(
    (2 * fn_ag < fn_all) != (2 * int(AG.FN_co_agar_kem_kieu_hinh.sum()) < fn_all))
chot("AM7", "duoi mot nua so o luat bo sot o nua kieu_hinh thuoc bo gen co ban ghi Agar dilution cho thuoc ay",
     f"{fn_ag} tren {fn_all} = {pt(fn_ag, fn_all)}", None if fn_all == 0 else 2 * fn_ag < fn_all)

# ---------------------------------------------------------------- bang AL voi ten cot dung
print("\n" + "=" * 30, "BANG PHAI BAO: bang AL (bo tung serovar) voi ten cot dung")
print("dinh chinh ten cot: cot ma dot AL goi la `chi o MIC do that` thuc ra la `chi o suy tu MIC`; cot kia")
print("la `moi nhan lab`. Them cot `chi o kieu hinh lab ghi` la nua ma dot AK da loai oan.")
print("cham nhu dot AL: dem o bo sot cong o bao nham tren MUOI thuoc, gop (dung nhu cat.score).")


def doi(cat_a, cat_b):
    out = []
    for d in K.DRUGS:
        out += [(d, f, "bo") for f in set(cat_a[d]) - set(cat_b[d])]
        out += [(d, f, "them") for f in set(cat_b[d]) - set(cat_a[d])]
    return sorted(out)


def cham(cat, rows_, nguon=None, drugs=None):
    """Dem o bo sot va o bao nham tren cac dong rows_; nguon = None | 'kieu_hinh' | 'MIC'."""
    fn = fp = R = n = 0
    for d in (drugs or K.DRUGS):
        y = Y[d].reindex(rows_).dropna()
        if nguon is not None:
            y = y[np.array([v == nguon for v in src[d].reindex(y.index).tolist()], dtype=bool)]
        if not len(y):
            continue
        p = K.rule_pred(X.loc[y.index], cat, d)
        yb = y.to_numpy() > 0
        fn += int((yb & ~p).sum()); fp += int((~yb & p).sum())
        R += int(yb.sum()); n += len(y)
    return dict(FN=fn, FP=fp, sai=fn + fp, R=R, n=n)


NHAN = (("moi_nhan_lab", None, "moi nhan lab"), ("chi_kieu_hinh", "kieu_hinh", "chi o kieu hinh lab ghi"),
        ("chi_o_suy_tu_MIC", "MIC", "chi o suy tu MIC"))
CAT_LO = {}
rows = []
for s_ in sorted(sv.dropna().unique()):
    te = sv.index[(sv == s_).to_numpy()]; tr = sv.index[(sv != s_).to_numpy()]
    CAT_LO[s_] = K.revise(K.audit(X, Y, K.CN.FAM_DRUG, rows_keep=tr), K.CN.FAM_DRUG)
    r = dict(serovar=s_, n_bo_gen=len(te), n_dong=len(doi(GOC, CAT_LO[s_])))
    for ma, nguon, _ in NHAN:
        for ten, cat in (("goc", GOC), ("boS", CAT_LO[s_]), ("trong_mau", cat_sua)):
            v = cham(cat, te, nguon)
            r[f"n_o_{ma}"] = v["n"]; r[f"R_{ma}"] = v["R"]
            r[f"sai_{ten}_{ma}"] = v["sai"]; r[f"FN_{ten}_{ma}"] = v["FN"]; r[f"FP_{ten}_{ma}"] = v["FP"]
    rows.append(r)
AL = pd.DataFrame(rows)
AL.to_csv(OUT / "am_loso.csv", index=False)
for ma, _, ten in NHAN:
    cot = ["serovar", "n_bo_gen", f"n_o_{ma}", f"R_{ma}", "n_dong"] + \
          [f"{k_}_{c_}_{ma}" for k_ in ("sai", "FN", "FP") for c_ in ("goc", "boS", "trong_mau")]
    print(f"\n{ten}:")
    print(AL[cot].rename(columns=lambda c_: c_.replace(f"_{ma}", "")).to_string(index=False))
print()
for ma, _, ten in NHAN:
    g = AL[[f"sai_goc_{ma}", f"sai_boS_{ma}", f"sai_trong_mau_{ma}", f"n_o_{ma}", f"R_{ma}"]].sum()
    print(f"gop tam serovar, {ten}: goc {int(g.iloc[0])} o sai | bo serovar {int(g.iloc[1])} | "
          f"trong mau {int(g.iloc[2])} (tren {int(g.iloc[3])} o, {int(g.iloc[4])} o khang)")
for ma, _, ten in NHAN:
    vang = list(AL.serovar[AL[f"n_o_{ma}"] == 0])
    if vang:
        print(f"ghi chu doc bang: serovar khong co o nao thuoc `{ten}`: {vang}")
try:
    cu_ = pd.read_csv(OUT / "al_loso.csv")
    cap = [("sai_goc", "sai_goc_moi_nhan_lab"), ("sai_boS", "sai_boS_moi_nhan_lab"),
           ("sai_trong_mau", "sai_trong_mau_moi_nhan_lab"), ("sai_goc_mic", "sai_goc_chi_o_suy_tu_MIC"),
           ("sai_boS_mic", "sai_boS_chi_o_suy_tu_MIC"), ("sai_trong_mau_mic", "sai_trong_mau_chi_o_suy_tu_MIC")]
    khop = list(cu_.serovar) == list(AL.serovar) and all(
        (cu_[a_].to_numpy() == AL[b_].to_numpy()).all() for a_, b_ in cap)
    print(f"so voi al_loso.csv cua dot AL (cot cu -> cot ten dung): {'khop tung o' if khop else 'KHONG khop'}")
except FileNotFoundError:
    print("(khong tim thay al_loso.csv de doi chieu)")

# ---------------------------------------------------------------- tong ket
print("\n" + "=" * 30, "TONG KET cac du doan chot truoc cua dot AM")
KQF = pd.DataFrame(KQ)
KQF.to_csv(OUT / "am_du_doan.csv", index=False)
for r in KQ:
    print(f"  {r['du_doan']}: {r['ket_qua']:<19} | {r['quan_sat']}")
kq = {r["du_doan"]: r["ket_qua"] for r in KQ}
print(f"dat {sum(v == 'dat' for v in kq.values())} | truot {sum(v == 'TRUOT' for v in kq.values())} | "
      f"khong danh gia duoc {sum(v == 'khong danh gia duoc' for v in kq.values())} tren {len(kq)} du doan")
print("cac cach doc khac da neu o cac dong MO HO, va chung co lam doi ket qua khong:")
for ten_, doi_ in DOI.items():
    print(f"  {ten_}: {'DOI KET QUA' if doi_ else 'khong doi'}")
if kq.get("AM1") == "TRUOT" or kq.get("AM3") == "TRUOT":
    truot = [m_ for m_ in ("AM1", "AM3") if kq.get(m_) == "TRUOT"]
    print(f"\nHAI NUA KHAC NHAU RO ({' va '.join(truot)} truot). Phai noi ra: phep lap cua dot AK chi dung cho nua")
    print("nhan thuan hon (nua MIC, mot cach xep lop duy nhat theo CLSI); no KHONG lap lai tren nua kieu_hinh")
    print("theo tieu chi da chot. Khong duoc chon nua nao dep hon: con so cua cohort ngoai la cot GOP.")
else:
    print("\nAM1 va AM3 khong truot: theo tieu chi da chot, hai nua khong khac nhau ro. Con so cua cohort ngoai")
    print("van la cot GOP, khong phai nua nao dep hon.")
lap = (mi["FN_trong"], mi["FN"], a_mi, b_mi) == (17, 33, 9, 805)
print(f"khong duoc noi dot AK `sai`: tren nua no chay, cot nua MIC o tren cho {mi['FN_trong']} tren {mi['FN']} o "
      f"bo sot va {a_mi} tren {b_mi} bo gen, {'dung bang' if lap else 'KHAC'} con so dot AK da ghi (17 tren 33 va "
      "9 tren 805). Cai sai la ly do loai nua kia va cau mo ta.")

# ================================================================ HAU NGHIEM
print("\n" + "#" * 100)
print("HAU NGHIEM (post hoc): moi so duoi dong nay KHONG co du doan chot truoc, chi de doc cac so o tren.")
print("#" * 100)

print("\n" + "=" * 30, "HN1 AM6 theo cac cach doc khac (nguong 10 o cung serovar la cua ma dot AK)")
LG = pd.concat([LS[n_] for n_ in NUA], ignore_index=True)
rows = []
for ten, Lx in (("kieu_hinh", LS["kieu_hinh"]), ("MIC", LS["MIC"]), ("gop", LG)):
    for nguong in (1, 10):
        Ly = Lx[Lx.n_anh >= nguong]
        a_, b_, p_ = mann(Ly)
        rows.append(dict(nua=ten, nguong_o_cung_serovar=nguong, n_khong_gene=a_, n_co_gene=b_,
                         trung_vi_khong_gene=Ly[Ly.loai == "khong_gene"].ti_le.median(),
                         trung_vi_co_gene=Ly[Ly.loai == "co_gene"].ti_le.median(), p_mot_phia=p_))
H1 = pd.DataFrame(rows)
H1.to_csv(OUT / "am_hn_am6.csv", index=False)
print(H1.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
print("(dot AK ghi nua MIC, nguong 10: n 17 so voi 1477, p = 0.00027)")
# AM6 sat nguong 0,01: p co phu thuoc cach tinh khong. Hat co dinh 20261208, 200.000 hoan vi.
kg6 = L1[L1.loai == "khong_gene"].ti_le.to_numpy(); cg6 = L1[L1.loai == "co_gene"].ti_le.to_numpy()
if len(kg6) and len(cg6):
    p_kht = float(mannwhitneyu(kg6, cg6, alternative="less", use_continuity=False).pvalue)
    hang = rankdata(np.concatenate([kg6, cg6])); qs = hang[:len(kg6)].sum()
    rng = np.random.default_rng(20261208); dem_hv = 0; n_hv = 200000
    for _ in range(n_hv // 10000):
        ix = rng.random((10000, len(hang))).argpartition(len(kg6), axis=1)[:, :len(kg6)]
        dem_hv += int((hang[ix].sum(axis=1) <= qs + 1e-9).sum())
    p_hv = (dem_hv + 1) / (n_hv + 1)
    bg = L1[L1.loai != "khac"].groupby(["genome", "loai"]).ti_le.median().reset_index()
    a_, b_, p_bg = mann(bg)
    print(f"nua kieu_hinh, cung phep thu, cach tinh p khac: tiem can co hieu chinh lien tuc (da cham) "
          f"{p6:.4g}; khong hieu chinh {p_kht:.4g}; hoan vi {n_hv} lan {p_hv:.4g}")
    print(f"cac o khong doc lap: {n_kg} o khong gene thuoc "
          f"{L1[L1.loai == 'khong_gene'].genome.nunique()} bo gen. Moi bo gen mot gia tri (trung vi cac o cua "
          f"no): n {a_} so voi {b_}, p mot phia = {p_bg:.4g}")
    pd.DataFrame([dict(cach="tiem can, co hieu chinh lien tuc (da cham)", p=p6),
                  dict(cach="tiem can, khong hieu chinh", p=p_kht),
                  dict(cach=f"hoan vi {n_hv} lan, hat 20261208", p=p_hv),
                  dict(cach="moi bo gen mot gia tri (trung vi)", p=p_bg)]).to_csv(
        OUT / "am_hn_am6_cach_tinh_p.csv", index=False)
rows = []
for ten, Lx in (("kieu_hinh", LS["kieu_hinh"]), ("MIC", LS["MIC"]), ("gop", LG)):
    Ly = Lx[Lx.n_anh >= 1]
    bs_ = Ly[Ly.loai != "co_gene"].ti_le.to_numpy(); cg_ = Ly[Ly.loai == "co_gene"].ti_le.to_numpy()
    rows.append(dict(nua=ten, n_o_bo_sot=len(bs_), n_co_gene=len(cg_),
                     trung_vi_o_bo_sot=float(np.median(bs_)) if len(bs_) else np.nan,
                     trung_vi_co_gene=float(np.median(cg_)) if len(cg_) else np.nan,
                     p_mot_phia=float(mannwhitneyu(bs_, cg_, alternative="less").pvalue)
                     if len(bs_) and len(cg_) else np.nan))
H1b = pd.DataFrame(rows)
H1b.to_csv(OUT / "am_hn_am6_moi_o_bo_sot.csv", index=False)
print("\ncach doc khac cua `o khong gene`: MOI o ma luat bo sot, ke ca nhom `khac` (bo gen co mang ho gene khac):")
print(H1b.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

print("\n" + "=" * 30, "HN2 phan con lai cua giao thuc AK: bo gen khong khang gi, nam va serovar")
rows = []
for nua in BA:
    v = T[nua]
    a_, b_, c_, e_ = v["bg_co_khang_trong"], v["bg_co_khang"], v["bg_khong_khang_trong"], v["bg_khong_khang"]
    rows.append(dict(nua=nua, co_khang=b_, co_khang_trong=a_, khong_khang=e_, khong_khang_trong=c_,
                     ti_le_khong_khang_trong=c_ / e_ if e_ else np.nan,
                     p_fisher_khang_it_trong_hon=fisher_exact([[a_, b_ - a_], [c_, e_ - c_]],
                                                              alternative="less")[1]))
H2 = pd.DataFrame(rows)
H2.to_csv(OUT / "am_hn_khong_khang.csv", index=False)
print(H2.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
rows = []
for nua in NUA:
    co_khang = G[nua][1]
    for i in np.where(co_khang & nho)[0]:
        g = X.index[i]
        rows.append(dict(nua=nua, genome=g, serovar=SVA[i], year=year.iloc[i], n_ho=int(n_ho[i]),
                         thuoc_khang_trong_nua=" ".join(d for d in DRUGS if M[nua][d][i] and YB[d][i]),
                         co_o_o_nua_kia=bool(G[[n_ for n_ in NUA if n_ != nua][0]][0][i]),
                         AUG_khang=bool(M["kieu_hinh"]["AUG"][i] and YB["AUG"][i])))
GE = pd.DataFrame(rows, columns=["nua", "genome", "serovar", "year", "n_ho", "thuoc_khang_trong_nua",
                                 "co_o_o_nua_kia", "AUG_khang"])
GE.to_csv(OUT / "am_genomes.csv", index=False)
for nua in NUA:
    ge = GE[GE.nua == nua]
    print(f"\n{TEN[nua]}: {len(ge)} bo gen co khang ma trong ho gene")
    if len(ge):
        print(ge.drop(columns="nua").to_string(index=False))
        yy = ge.year.dropna()
        if len(yy):
            vc = yy.astype(int).value_counts().sort_index()
            print(f"  phan bo nam: {vc.to_dict()}; nam dong nhat chiem {vc.max() / vc.sum():.1%} "
                  f"(dot AK chot truoc cho nua MIC: khong nam nao qua mot nua)")
        print(f"  serovar: {ge.serovar.value_counts().to_dict()}")

print("\n" + "=" * 30, "HN3 hai nua co khac nhau ve thong ke khong "
      f"({'hai nua roi nhau theo bo gen' if ca_hai == 0 else 'co bo gen nam o ca hai nua, phep thu chi de tham khao'})")
f1 = fisher_exact([[a_kh, b_kh - a_kh], [a_mi, b_mi - a_mi]])[1]
f2 = fisher_exact([[kh["FN_trong"], kh["FN"] - kh["FN_trong"]], [mi["FN_trong"], mi["FN"] - mi["FN_trong"]]])[1]
f3 = fisher_exact([[kh["FN"], kh["R"] - kh["FN"]], [mi["FN"], mi["R"] - mi["FN"]]])[1]
print(f"ti le bo gen co khang ma trong ho gene: kieu_hinh {a_kh}/{b_kh} = {tl(a_kh, b_kh)} so voi MIC "
      f"{a_mi}/{b_mi} = {tl(a_mi, b_mi)}; Fisher hai phia p = {f1:.3g}")
print(f"phan o bo sot thuoc bo gen trong ho gene: kieu_hinh {kh['FN_trong']}/{kh['FN']} so voi MIC "
      f"{mi['FN_trong']}/{mi['FN']}; Fisher hai phia p = {f2:.3g}")
print(f"ti le bo sot cua luat: kieu_hinh {kh['FN']}/{kh['R']} = {tl(kh['FN'], kh['R'])} so voi MIC "
      f"{mi['FN']}/{mi['R']} = {tl(mi['FN'], mi['R'])}; Fisher hai phia p = {f3:.3g}")

print("\n" + "=" * 30, "HN4 boi canh cho AM7: agar dilution chiem bao nhieu o cua nua kieu_hinh")
rows = []
for d in DRUGS:
    m, y, r, ag = M["kieu_hinh"][d], YB[d], RULE[d], AGAR[d]
    rows.append(dict(thuoc=d, o=int(m.sum()), o_agar=int((m & ag).sum()), R=int((m & y).sum()),
                     R_agar=int((m & y & ag).sum()), FN=int((m & y & ~r).sum()),
                     FN_agar=int((m & y & ~r & ag).sum()),
                     FN_trong=int((m & y & ~r & nho).sum()),
                     FN_trong_agar=int((m & y & ~r & nho & ag).sum())))
H4 = pd.DataFrame(rows)
H4.to_csv(OUT / "am_hn_agar.csv", index=False)
print(H4.to_string(index=False))
g4 = H4.drop(columns="thuoc").sum()
print(f"gop sau thuoc: agar dilution chiem {pt(g4.o_agar, g4.o)} so o co nhan, {pt(g4.R_agar, g4.R)} so o khang, "
      f"{pt(g4.FN_agar, g4.FN)} so o bo sot")
fa, ra = int(g4.FN_agar), int(g4.R_agar)
fk, rk = int(g4.FN - g4.FN_agar), int(g4.R - g4.R_agar)
p_ag = fisher_exact([[fa, ra - fa], [fk, rk - fk]])[1]
print(f"ti le bo sot trong nhom agar dilution: {fa} tren {ra} = {tl(fa, ra)}; ngoai nhom ay: {fk} tren {rk} = "
      f"{tl(fk, rk)}; Fisher hai phia p = {p_ag:.3g}")
co3 = H4[H4.o_agar > 0]
g3 = co3.drop(columns="thuoc").sum()
print(f"chi cac thuoc co ban ghi agar dilution ({' '.join(co3.thuoc)}): agar chiem {pt(g3.o_agar, g3.o)} so o, "
      f"{pt(g3.R_agar, g3.R)} so o khang, {pt(g3.FN_agar, g3.FN)} so o bo sot")
rows = []
for d in DRUGS:
    m, y, r = M["kieu_hinh"][d], YB[d], RULE[d]
    for i in np.where(m & y)[0]:
        rows.append(dict(thuoc=d, phuong_phap=pp_o.get((X.index[i], d), "khong tim thay"),
                         bo_sot=bool(not r[i]), trong_ho_gene=bool(nho[i])))
PP = pd.DataFrame(rows)
H4b = PP.groupby("phuong_phap").agg(o_khang=("bo_sot", "size"), bo_sot=("bo_sot", "sum"),
                                    bo_sot_trong_ho_gene=("trong_ho_gene", "sum")).reset_index()
H4b["ti_le_bo_sot"] = (H4b.bo_sot / H4b.o_khang).round(4)
H4b.to_csv(OUT / "am_hn_phuong_phap.csv", index=False)
print("\no khang cua nua kieu_hinh theo phuong phap ghi trong ban ghi lab co kem kieu hinh:")
print(H4b.to_string(index=False))

print("\n" + "=" * 30, "HN5 danh sach o ma luat bo sot, ca hai nua (AUG ghi rieng)")
rows = []
for nua in NUA:
    for d in DRUGS + (["AUG"] if nua == "kieu_hinh" else []):
        m, y, r = M[nua][d], YB[d], RULE[d]
        for i in np.where(m & y & ~r)[0]:
            g = X.index[i]
            rows.append(dict(nua=nua, thuoc=d, genome=g, serovar=SVA[i], year=year.iloc[i],
                             n_ho=int(n_ho[i]), trong_ho_gene=bool(nho[i]),
                             ho=" ".join(X.columns[X.iloc[i].to_numpy() > 0]),
                             agar_dilution=(g, d) in cap_agar, phuong_phap=pp_o.get((g, d), "")))
FNL = pd.DataFrame(rows, columns=["nua", "thuoc", "genome", "serovar", "year", "n_ho", "trong_ho_gene", "ho",
                                  "agar_dilution", "phuong_phap"])
FNL.to_csv(OUT / "am_o_bo_sot.csv", index=False)
print("nua kieu_hinh:")
print(FNL[FNL.nua == "kieu_hinh"].drop(columns="nua").to_string(index=False))
f6 = FNL[(FNL.nua == "kieu_hinh") & (FNL.thuoc != "AUG")]
print(f"\nnua kieu_hinh, sau thuoc: {len(f6)} o bo sot thuoc {f6.genome.nunique()} bo gen; "
      f"{int(f6.trong_ho_gene.sum())} o thuoc {f6[f6.trong_ho_gene].genome.nunique()} bo gen trong ho gene; "
      f"{int((~f6.trong_ho_gene).sum())} o thuoc {f6[~f6.trong_ho_gene].genome.nunique()} bo gen co mang ho gene")
print("  theo serovar:", f6.serovar.value_counts().to_dict())
print("  theo thuoc:", f6.thuoc.value_counts().to_dict())
f6m = FNL[FNL.nua == "MIC"]
print(f"nua MIC, sau thuoc: {len(f6m)} o bo sot thuoc {f6m.genome.nunique()} bo gen; "
      f"theo serovar: {f6m.serovar.value_counts().to_dict()}")

print("\n" + "=" * 30, "HN6 do nhay: neu tinh ca AUG vao nua kieu_hinh (ban chot truoc noi KHONG gop)")
t7 = pd.DataFrame([dem("kieu_hinh", d) for d in DRUGS + ["AUG"]])
R7, FN7, FNt7 = int(t7.R.sum()), int(t7.FN.sum()), int(t7.FN_trong.sum())
ck7 = np.zeros(len(X), bool)
for d in DRUGS + ["AUG"]:
    ck7 |= M["kieu_hinh"][d] & YB[d]
a7, b7 = int((ck7 & nho).sum()), int(ck7.sum())
H6 = pd.DataFrame([dict(tap="sau thuoc (da chot)", R=kh["R"], FN=kh["FN"], FN_trong=kh["FN_trong"],
                        phan_FN_trong=kh["FN_trong"] / kh["FN"] if kh["FN"] else np.nan,
                        giam=(1 - (kh["FN_sau"] / kh["R_sau"]) / (kh["FN"] / kh["R"])) if kh["FN"] else np.nan,
                        bo_gen_co_khang=b_kh, trong_ho_gene=a_kh, ti_le=a_kh / b_kh),
                   dict(tap="bay thuoc (them AUG)", R=R7, FN=FN7, FN_trong=FNt7,
                        phan_FN_trong=FNt7 / FN7 if FN7 else np.nan,
                        giam=(1 - ((FN7 - FNt7) / (R7 - FNt7)) / (FN7 / R7)) if FN7 else np.nan,
                        bo_gen_co_khang=b7, trong_ho_gene=a7, ti_le=a7 / b7)])
H6.to_csv(OUT / "am_hn_co_aug.csv", index=False)
print(H6.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

print("\n" + "=" * 30, "HN7 bang AL: bo serovar lay lai bao nhieu phan cai thien, va ban sau thuoc")
rows = []
for ten_tap, drugs_ in (("muoi thuoc (nhu dot AL)", None), ("sau thuoc chung", DRUGS)):
    for ma, nguon, ten in NHAN:
        tong = dict(goc=0, boS=0, trong_mau=0)
        for s_ in sorted(sv.dropna().unique()):
            te = sv.index[(sv == s_).to_numpy()]
            for k_, cat in (("goc", GOC), ("boS", CAT_LO[s_]), ("trong_mau", cat_sua)):
                tong[k_] += cham(cat, te, nguon, drugs_)["sai"]
        cai_tm = tong["goc"] - tong["trong_mau"]; cai_lo = tong["goc"] - tong["boS"]
        rows.append(dict(tap_thuoc=ten_tap, nhan=ten, sai_goc=tong["goc"], sai_boS=tong["boS"],
                         sai_trong_mau=tong["trong_mau"],
                         lay_lai=cai_lo / cai_tm if cai_tm else np.nan))
H7 = pd.DataFrame(rows)
H7.to_csv(OUT / "am_hn_loso.csv", index=False)
print(H7.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

print("\n" + "=" * 30, "HN8 cung phep so muc nen nhung tren TUNG O (nhu phan hai cua part_ak2)")
Ri = sum(int((Yi[d].fillna(0).to_numpy() > 0).sum()) for d in DRUGS)
Rti = sum(int(((Yi[d].fillna(0).to_numpy() > 0) & nho_i).sum()) for d in DRUGS)
H8 = pd.DataFrame([dict(cohort="ngoai, nua kieu_hinh", R=kh["R"], R_trong=kh["R_trong"]),
                   dict(cohort="ngoai, nua MIC", R=mi["R"], R_trong=mi["R_trong"]),
                   dict(cohort="ngoai, gop", R=go["R"], R_trong=go["R_trong"]),
                   dict(cohort="noi bo", R=Ri, R_trong=Rti)])
H8["ti_le"] = (H8.R_trong / H8.R).round(4)
H8.to_csv(OUT / "am_hn_tung_o.csv", index=False)
print(H8.to_string(index=False))

print("\n" + "=" * 30, "HN9 thanh phan serovar cua hai nua (bo gen va o, sau thuoc)")
rows = []
for s_ in sorted(sv.dropna().unique()):
    la_s = SVA == s_
    r = dict(serovar=s_)
    for nua in NUA:
        co_nhan, co_khang = G[nua]
        fn = np.zeros(len(X), int); fnt = np.zeros(len(X), int)
        for d in DRUGS:
            bs = M[nua][d] & YB[d] & ~RULE[d]
            fn += bs; fnt += bs & nho
        r[f"bg_co_nhan_{nua}"] = int((co_nhan & la_s).sum())
        r[f"bg_co_khang_{nua}"] = int((co_khang & la_s).sum())
        r[f"bg_khang_trong_{nua}"] = int((co_khang & nho & la_s).sum())
        r[f"o_bo_sot_{nua}"] = int(fn[la_s].sum())
        r[f"o_bo_sot_trong_{nua}"] = int(fnt[la_s].sum())
    rows.append(r)
H9 = pd.DataFrame(rows)
H9.to_csv(OUT / "am_hn_serovar.csv", index=False)
print(H9.to_string(index=False))

print("\n" + "=" * 30, "HN10 vi sao AM1 truot: o bo sot cua nua kieu_hinh don vao bo gen nao")
print("dinh nghia noi rong duoi day duoc dat ra SAU KHI da xem so. No KHONG doi ket qua AM1.")
bs6 = FNL[FNL.thuoc != "AUG"]
H10 = (bs6.groupby(["nua", "genome"]).agg(serovar=("serovar", "first"), year=("year", "first"),
                                         n_ho=("n_ho", "first"), ho=("ho", "first"),
                                         o_bo_sot=("thuoc", "size"),
                                         thuoc=("thuoc", lambda v: " ".join(v))).reset_index()
       .sort_values(["nua", "o_bo_sot"], ascending=[False, False]))
H10.to_csv(OUT / "am_hn_bo_sot_theo_bo_gen.csv", index=False)
print("nua kieu_hinh, moi bo gen co o bo sot:")
print(H10[H10.nua == "kieu_hinh"].drop(columns="nua").to_string(index=False))
khong_lq = np.ones(len(X), bool)             # bo gen khong mang ho gene nao thuoc danh muc cua sau thuoc
for d in DRUGS:
    khong_lq &= ~RULE[d]
rows = []
for nua in BA:
    fn = fn_lq = 0
    for d in DRUGS:
        bs = M[nua][d] & YB[d] & ~RULE[d]
        fn += int(bs.sum()); fn_lq += int((bs & khong_lq).sum())
    rows.append(dict(nua=nua, o_bo_sot=fn, thuoc_bg_trong_30_ho=T[nua]["FN_trong"],
                     phan_trong_30_ho=T[nua]["FN_trong"] / fn if fn else np.nan,
                     thuoc_bg_khong_ho_nao_cua_sau_thuoc=fn_lq,
                     phan_khong_ho_nao_cua_sau_thuoc=fn_lq / fn if fn else np.nan))
H10b = pd.DataFrame(rows)
H10b.to_csv(OUT / "am_hn_dinh_nghia_rong.csv", index=False)
print("\no bo sot thuoc bo gen trong ca 30 ho (da chot) so voi bo gen khong mang ho nao trong danh muc sua cua "
      "sau thuoc (noi rong, hau nghiem):")
print(H10b.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

print("\n" + "=" * 30, "HN11 AM5 dat sat mep den dau")
k_dat = [k_ for k_ in range(0, b_go + 1)
         if a_cu * b_go >= 5 * k_ * b_cu and K.wilson(k_, b_go)[0] <= p_mo <= K.wilson(k_, b_go)[1]]
print(f"quan sat {a_go} bo gen trong ho gene tren {b_go} bo gen co khang; can duoi Wilson {lo_g:.5f}, "
      f"ti le noi bo 2017 toi 2022 la {p_mo:.5f} (cach can duoi {p_mo - lo_g:.5f})")
if k_dat:
    print(f"voi mau so {b_go}, AM5 dat khi so bo gen trong ho gene nam tu {min(k_dat)} toi {max(k_dat)}; "
          f"quan sat {a_go}. Them mot bo gen ({a_go + 1}) thi can duoi la {K.wilson(a_go + 1, b_go)[0]:.5f}.")
else:
    print(f"voi mau so {b_go}, khong co so bo gen trong ho gene nao lam AM5 dat.")
for ten, k_, n_ in (("nua kieu_hinh", a_kh, b_kh), ("nua MIC", a_mi, b_mi)):
    lo_, hi_ = K.wilson(k_, n_)
    print(f"  cung phep thu voi rieng {ten}: {k_} tren {n_}, khoang [{lo_:.5f}; {hi_:.5f}], "
          f"{p_mo:.5f} {'nam trong' if lo_ <= p_mo <= hi_ else 'nam NGOAI'}")
