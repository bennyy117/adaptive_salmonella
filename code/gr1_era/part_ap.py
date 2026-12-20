"""Dot AP: nhan nhieu o phia huan luyen co phai ly do mo hinh thua luat khong.

  python code/gr1_era/part_ap.py > results/gr1_era_20261208/part_ap_console.txt

Dot AH4 dat 20 bo gen bat thuong (S20) sang mot ben KHI CHAM: luat bo sot 4 o sach, mo hinh L1 o
ngan sach bang luat bo sot 61. Nhung chinh cac nhan ay cung nam trong tap HUAN LUYEN cua mo hinh.
Dot nay huan luyen lai voi tap huan luyen da lam sach theo hai cach (V1 bo cac bo gen S20, V2 giu
ma sua nhan) roi cham dung nhu cu, cho L1 va L2, khac thoi ky va (nhanh phu) chia ngau nhien.

Phep tai lap bat buoc (V0, L1, khac thoi ky: 12, 49 va 61) chay truoc het. Khong ra thi script dung
ngay, khong tinh va khong in so nao khac.

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_AP.md; giao thuc chep tu
code/gr1_catalog/part_ah4.py. Cho nao ban chot truoc khong noi ro thi script lay cach doc sat chu
nhat, in ra o dau console, va de cach doc con lai o phan HAU NGHIEM cuoi file (khong dung de cham).

Thu tu trong console: tai lap -> khac thoi ky (mang ca sau du doan AP1 toi AP6) -> luat doc ket
qua -> nhanh ngau nhien -> HAU NGHIEM. Nhanh ngau nhien la 7 thuoc x 10 hat x 5 phan x 3 cach x 2
mo hinh = 2.100 lan huan luyen; doi chung gia o phan HAU NGHIEM them 1.120 lan nua. Lan chay
07/12 mat khoang 13 phut tren may nay. Tien do in ra stderr, nen co the chay nen:

  python code/gr1_era/part_ap.py > results/gr1_era_20261208/part_ap_console.txt 2> tien_do.log &

Moi bang luu o results/gr1_era_20261208/ap_*.csv. Script ep BLAS chay mot luong (may dang chay
nhieu tien trinh python); cac so dem cua phan khac thoi ky va cua hat 0, 1 o nhanh ngau nhien da
duoc doi voi mot ban viet lai chay BLAS mac dinh va ra giong het.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"     # nhieu tien trinh python dang chay cung luc tren may nay: giu mot luong
import sys
sys.stdout.reconfigure(encoding="utf-8")
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
SEEDS = list(range(10))
N_GIA = 40                                                  # so lan cua doi chung gia o phan HAU NGHIEM
MODELS = {"L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0),
          "L2": dict(C=1.0, solver="lbfgs", max_iter=3000)}
CACH = ["V0", "V1", "V2"]
ERAS = ("cu", "moi")                                        # ten = thoi ky KIEM, nhu part_ah4
CHIEU = {"cu": "huan moi kiem cu", "moi": "huan cu kiem moi"}
GOP = "gop hai chieu"
HUAN_CU = CHIEU["moi"]                                      # chieu huan luyen tren 2015 va 2016
PHAM_VI = ((CHIEU["cu"], ("cu",)), (CHIEU["moi"], ("moi",)), (GOP, ERAS))

# ---------------------------------------------------------------- du lieu, chep giao thuc part_ah4
s, Xacc, _ = C.load()
M = Xacc[:, C.band(Xacc)]
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
cu = s.year.values <= 2016
ERA = {"cu": cu, "moi": ~cu}
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
t_gen = C.genome_table(s)
la_s20 = s.index.isin(t_gen.index[t_gen.nFN.values > 0])    # S20 = bo gen co nFN > 0

DAT = {}
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()                   # o muc trung gian la NaN: bo khoi huan luyen lan kiem
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    r = K.rule_pred(Xfam, cat_sua, d)
    nhieu = ok & (y == 1) & ~r                              # nhan khang ma luat goi nhay
    y2 = y.copy(); y2[nhieu & la_s20] = 0                   # V2: chi o cua cac bo gen S20
    y2r = y.copy(); y2r[nhieu] = 0                          # chi dung o HAU NGHIEM: ca o ngoai S20
    DAT[d] = dict(ok=ok, y=y, r=r, V0=y, V1=y, V2=y2, V2r=y2r)


def tap_huan(cach, tr, d):
    """Tap huan luyen cua mot cach: (chi so bo gen, nhan dung de huan luyen)."""
    if cach == "V1":
        tr = tr[~la_s20[tr]]
    return tr, DAT[d][cach][tr]


def fit_predict(tr, ytr, te, kw):
    """Tra (diem tren te, he so chan, so he so khac khong)."""
    if len(np.unique(ytr)) < 2:
        return np.full(len(te), float(ytr.mean())), np.nan, 0
    m = LogisticRegression(**kw).fit(M[tr], ytr)
    return m.predict_proba(M[te])[:, 1], float(m.intercept_[0]), int((m.coef_ != 0).sum())


def top_k(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


def cham(p, t, r, kg, cu_te=None):
    """Cham mot tap kiem: p diem, t nhan khang, r luat goi khang, kg bo gen thuoc S20.

    Tap kiem la moi bo gen co nhan (ca S20); ngan sach = so o luat goi khang; o "sach" chi dem
    bo gen khong thuoc S20. Nguong 0,5: goi khang khi p >= 0,5.
    """
    k = int(r.sum()); goi = top_k(p, k); g05 = p >= 0.5; sach = ~kg
    out = dict(n=len(p), R=int(t.sum()), R_sach=int((t & sach).sum()), S_sach=int((~t & sach).sum()),
               ngan_sach=k, FN_ns=int((t & ~goi).sum()), FN_ns_sach=int((t & ~goi & sach).sum()),
               goi05=int(g05.sum()), FN05=int((t & ~g05).sum()), FN05_sach=int((t & ~g05 & sach).sum()),
               FP05=int((~t & g05).sum()), FP05_sach=int((~t & g05 & sach).sum()),
               ap_sach=float(average_precision_score(t[sach], p[sach])))
    if cu_te is not None:                                   # nhanh ngau nhien: tach o theo thoi ky cua bo gen kiem
        for ten, m_ in (("cu", cu_te), ("moi", ~cu_te)):
            out[f"R_sach_{ten}"] = int((t & sach & m_).sum())
            out[f"FN_ns_sach_{ten}"] = int((t & ~goi & sach & m_).sum())
            out[f"FN05_sach_{ten}"] = int((t & ~g05 & sach & m_).sum())
            out[f"FP05_sach_{ten}"] = int((~t & g05 & sach & m_).sum())
    return out, goi


P, GOI, ROWS = {}, {}, {}        # khoa (mo hinh, cach, thuoc, thoi ky kiem)


def khac_thoi_ky(mh, cach, d, e):
    """Huan luyen tren thoi ky con lai, cham tren moi bo gen co nhan cua thoi ky e."""
    D = DAT[d]
    te = np.where(D["ok"] & ERA[e])[0]; tr = np.where(D["ok"] & ~ERA[e])[0]
    trv, ytr = tap_huan(cach, tr, d)
    p, b0, nnz = fit_predict(trv, ytr, te, MODELS[mh])
    c_, goi = cham(p, D["y"][te] == 1, D["r"][te], la_s20[te])
    P[(mh, cach, d, e)] = p; GOI[(mh, cach, d, e)] = goi
    ROWS[(mh, cach, d, e)] = dict(mo_hinh=mh, cach=cach, chieu=CHIEU[e], thuoc=d, n_tr=len(trv),
                                  R_tr=int(ytr.sum()), he_so_chan=b0, n_he_so=nnz, **c_)
    return ROWS[(mh, cach, d, e)]


def ap_gop(mh, cach, es):
    """AP sach gop: don moi o kiem sach cua bay thuoc va cac chieu vao MOT danh sach, tinh mot AP."""
    ts, ps = [], []
    for d in K.PRIMARY:
        for e in es:
            D = DAT[d]; te = np.where(D["ok"] & ERA[e])[0]; sach = ~la_s20[te]
            ts.append((D["y"][te] == 1)[sach]); ps.append(P[(mh, cach, d, e)][sach])
    return float(average_precision_score(np.concatenate(ts), np.concatenate(ps)))


CNT = ["R_sach", "S_sach", "ngan_sach", "FN_ns", "FN_ns_sach", "FN05_sach", "FP05_sach", "goi05"]


def bang_gop(cachs):
    """Gop = cong o tren bay thuoc (va hai chieu o dong 'gop hai chieu')."""
    out = []
    for mh in MODELS:
        for pv, es in PHAM_VI:
            for v in cachs:
                r_ = dict(mo_hinh=mh, pham_vi=pv, cach=v)
                for c_ in CNT:
                    r_[c_] = int(sum(ROWS[(mh, v, d, e)][c_] for d in K.PRIMARY for e in es))
                r_["bo_sot_ns_sach"] = r_["FN_ns_sach"] / r_["R_sach"]
                r_["bo_sot05_sach"] = r_["FN05_sach"] / r_["R_sach"]
                r_["bao_nham05_sach"] = r_["FP05_sach"] / r_["S_sach"]
                r_["ap_sach_gop"] = ap_gop(mh, v, es)
                out.append(r_)
    return pd.DataFrame(out).set_index(["mo_hinh", "pham_vi", "cach"])


COT_GOP = ["R_sach", "S_sach", "ngan_sach", "FN_ns", "FN_ns_sach", "bo_sot_ns_sach", "FN05_sach",
           "bo_sot05_sach", "FP05_sach", "bao_nham05_sach", "ap_sach_gop"]

print(f"{len(s)} bo gen | {M.shape[1]} cot accessory | cu (2015 toi 2016) {int(cu.sum())} | "
      f"moi (2017 toi 2022) {int((~cu).sum())}")
print(f"S20 (nFN > 0 trong C.genome_table): {int(la_s20.sum())} bo gen | cu {int((la_s20 & cu).sum())} | "
      f"moi {int((la_s20 & ~cu).sum())}")
print("danh muc dung o day la ban sua 08/12:"); print(K.fmt_cat_diff(K.CN.FAM_DRUG, cat_sua))
print("""
cach doc da chon o nhung cho ban chot truoc khong noi ro (chon truoc khi tinh so nao):
  1. V2 chi sua o cua cac bo gen S20 (cau "giu cac bo gen S20, nhung o nao nhan la khang ma luat
     goi nhay thi doi thanh nhay" doc la o cua chinh cac bo gen ay). Cach doc rong hon (sua moi o
     nhu the, ca o ngoai S20) nam o phan HAU NGHIEM.
  2. "AP sach gop" = don moi o kiem sach cua bay thuoc va hai chieu vao mot danh sach roi tinh
     MOT AP (gop = cong o). Cach doc con lai (trung binh 14 AP) nam o phan HAU NGHIEM.
  3. AP3, "ti le bo sot sach" cua mot chieu = tong o bo sot sach chia tong o khang sach cua bay
     thuoc. Cach doc con lai (trung binh bay ti le) nam o phan HAU NGHIEM.
  4. AP2 khong nhac lai mo hinh: doc la L1 o ngan sach bang luat, noi tiep AP1 (49 la so cua L1).
  5. Nguong 0,5: goi khang khi p >= 0,5, nhu cac dot truoc.
  6. Nhanh ngau nhien: StratifiedKFold(5, shuffle=True, random_state=hat) tren nhan goc cua tung
     thuoc, moi bo gen co nhan cua ca hai thoi ky; ba cach huan luyen va hai mo hinh dung chung
     mot phep chia; moi phan la mot tap kiem voi ngan sach rieng cua no; cong o tren 5 phan va 7
     thuoc roi lay trung binh 10 hat.
  7. Ban chot truoc AP khong co muc "Phai bao du ket qua the nao". Script in moi dai luong co
     trong muc dinh nghia, cho ca hai mo hinh, ba cach huan luyen, hai chieu va gop.
  8. Luat doc ket qua thu hai ("tut tu 10 o tro len") khong noi V1 hay V2: script bao ca hai.""")

# ---------------------------------------------------------------- phep tai lap bat buoc
print("\n" + "=" * 30, "phep tai lap bat buoc: V0, L1, khac thoi ky phai ra dung 12, 49 va 61")
tl = []
for d in K.PRIMARY:
    for e in ERAS:
        row = khac_thoi_ky("L1", "V0", d, e)
        D = DAT[d]; te = np.where(D["ok"] & ERA[e])[0]
        t = D["y"][te] == 1; r = D["r"][te]; kg = la_s20[te]
        tl.append(dict(thuoc=d, thoi_ky=e, R=row["R"], R_sach=row["R_sach"],
                       luat_FN=int((t & ~r).sum()), luat_FN_kt=int((t & ~r & kg).sum()),
                       luat_FN_sach=int((t & ~r & ~kg).sum()), mh_FN=row["FN_ns"],
                       mh_FN_kt=row["FN_ns"] - row["FN_ns_sach"], mh_FN_sach=row["FN_ns_sach"]))
TL = pd.DataFrame(tl)
print("tung thuoc va thoi ky kiem (cung cot voi ah4_hau_qua.csv):")
print(TL.to_string(index=False))
g = TL.groupby("thoi_ky").sum(numeric_only=True)
g.loc["gop"] = g.sum()
print(g.to_string())
f_ah4 = ROOT / "results/gr1_catalog_20261208/ah4_hau_qua.csv"
if f_ah4.exists():
    cu_ = pd.read_csv(f_ah4).merge(TL, on=["thuoc", "thoi_ky"], suffixes=("_ah4", ""))
    cols = [c_ for c_ in TL.columns if c_ not in ("thuoc", "thoi_ky")]
    lech = int(sum((cu_[c_ + "_ah4"] != cu_[c_]).sum() for c_ in cols))
    print(f"so voi ah4_hau_qua.csv: {len(cu_)} dong ghep duoc, {lech} o lech tren {len(cu_) * len(cols)} o")
ba = tuple(int(g.at[e, "mh_FN_sach"]) for e in ("cu", "moi", "gop"))
LUAT = {CHIEU["cu"]: int(g.at["cu", "luat_FN_sach"]), CHIEU["moi"]: int(g.at["moi", "luat_FN_sach"]),
        GOP: int(g.at["gop", "luat_FN_sach"])}
print(f"mo hinh L1, V0, o bo sot sach o ngan sach bang luat: kiem cu {ba[0]} | kiem moi {ba[1]} | gop {ba[2]}")
print(f"luat tra gene, o bo sot sach: kiem cu {LUAT[CHIEU['cu']]} | kiem moi {LUAT[CHIEU['moi']]} | "
      f"gop {LUAT[GOP]}")
if ba != (12, 49, 61):
    print(f"TAI LAP KHONG RA: can (12, 49, 61), duoc {ba}. DUNG O DAY, khong doc so nao khac.")
    sys.exit(1)
print("tai lap: ra dung 12, 49 va 61 -> di tiep")
sys.stdout.flush()

# ---------------------------------------------------------------- tap huan luyen cua ba cach
print("\n" + "=" * 30, "tap huan luyen cua ba cach")
tr_rows = []
for e in ERAS:
    for d in K.PRIMARY:
        D = DAT[d]; tr = np.where(D["ok"] & ~ERA[e])[0]; kg = la_s20[tr]
        tr_rows.append(dict(chieu=CHIEU[e], thuoc=d, n_tr_V0=len(tr), S20_trong_tr=int(kg.sum()),
                            n_tr_V1=int((~kg).sum()), R_tr_V0=int(D["y"][tr].sum()),
                            R_tr_V1=int(D["y"][tr][~kg].sum()), R_tr_V2=int(D["V2"][tr].sum()),
                            o_sua_V2=int((D["y"][tr] != D["V2"][tr]).sum()),
                            o_khang_luat_goi_nhay_ngoai_S20=int((D["V2"][tr] != D["V2r"][tr]).sum())))
TR = pd.DataFrame(tr_rows)
TR.to_csv(OUT / "ap_tap_huan_luyen.csv", index=False)
print(TR.to_string(index=False))
for e in ERAS:
    sub = TR[TR.chieu == CHIEU[e]]
    print(f"{CHIEU[e]}: {int((la_s20 & ~ERA[e]).sum())} tren {int((~ERA[e]).sum())} bo gen huan luyen thuoc S20 | "
          f"V2 sua {int(sub.o_sua_V2.sum())} tren {int(sub.R_tr_V0.sum())} o khang cua tap huan luyen "
          f"= {sub.o_sua_V2.sum() / sub.R_tr_V0.sum():.4f} | V1 bo {int((sub.R_tr_V0 - sub.R_tr_V1).sum())} o khang")

# ---------------------------------------------------------------- khac thoi ky, ba cach, hai mo hinh
for mh in MODELS:
    for v in CACH:
        for d in K.PRIMARY:
            for e in ERAS:
                if (mh, v, d, e) not in ROWS:
                    khac_thoi_ky(mh, v, d, e)
A = pd.DataFrame([ROWS[(mh, v, d, e)] for mh in MODELS for v in CACH for e in ERAS for d in K.PRIMARY])
A.round(6).to_csv(OUT / "ap_khac_thoi_ky.csv", index=False)
G = bang_gop(CACH)
G.round(6).to_csv(OUT / "ap_khac_thoi_ky_gop.csv")
cells = []
for mh in MODELS:
    for e in ERAS:
        for d in K.PRIMARY:
            D = DAT[d]; te = np.where(D["ok"] & ERA[e])[0]
            f = pd.DataFrame(dict(mo_hinh=mh, chieu=CHIEU[e], thuoc=d, genome=s.index[te],
                                  nam=s.year.values[te], nhan=D["y"][te], luat=D["r"][te].astype(int),
                                  S20=la_s20[te].astype(int)))
            for v in CACH:
                f[f"p_{v}"] = np.round(P[(mh, v, d, e)], 6)
                f[f"goi_ns_{v}"] = GOI[(mh, v, d, e)].astype(int)
            cells.append(f)
pd.concat(cells, ignore_index=True).to_csv(OUT / "ap_o_khac_thoi_ky.csv", index=False)

print("\n" + "=" * 30, "khac thoi ky: tung thuoc, tung chieu, ba cach huan luyen")
print("cot: ns = o bo sot sach o ngan sach bang luat | FN05, FP05 = o bo sot sach, o bao nham sach o "
      "nguong 0,5 | ap = AP sach")
for mh in MODELS:
    out = []
    for e in ERAS:
        for d in K.PRIMARY:
            r0 = ROWS[(mh, "V0", d, e)]
            row = dict(chieu=CHIEU[e], thuoc=d, ngan_sach=r0["ngan_sach"], R_sach=r0["R_sach"],
                       S_sach=r0["S_sach"])
            for c_, ten in (("FN_ns_sach", "ns"), ("FN05_sach", "FN05"), ("FP05_sach", "FP05")):
                for v in CACH:
                    row[f"{ten}_{v}"] = ROWS[(mh, v, d, e)][c_]
            for v in CACH:
                row[f"ap_{v}"] = round(ROWS[(mh, v, d, e)]["ap_sach"], 4)
            out.append(row)
    print("-" * 20, mh, "| so he so khac khong, trung binh 14 mo hinh:",
          {v: round(float(A[(A.mo_hinh == mh) & (A.cach == v)].n_he_so.mean()), 1) for v in CACH})
    print(pd.DataFrame(out).to_string(index=False))

print("\n" + "=" * 30, "khac thoi ky: gop bay thuoc (va gop hai chieu)")
print("FN_ns = o bo sot o ngan sach bang luat tinh ca o cua bo gen S20 (de doi voi 99 cua dot AH4) | "
      "ap_sach_gop = mot AP tren moi o kiem sach cua pham vi ay")
print(G[COT_GOP].round(4).to_string())
sys.stdout.flush()

# ---------------------------------------------------------------- sau du doan
DD = []


def chot(ma, loi, quan_sat, dat):
    kq = "khong danh gia duoc" if dat is None else ("dat" if dat else "TRUOT")
    DD.append(dict(du_doan=ma, noi_dung=loi, quan_sat=quan_sat, ket_qua=kq))
    print(f"{ma} du doan: {loi} -> {quan_sat} -> {kq}")


def so(mh, pv, v, cot):
    return G.at[(mh, pv, v), cot]


print("\n" + "=" * 30, "AP1 khac thoi ky, L1, ngan sach bang luat, gop hai chieu")
for pv, _ in PHAM_VI:
    print(f"  {pv}: " + " | ".join(f"{v} {int(so('L1', pv, v, 'FN_ns_sach'))}" for v in CACH)
          + f" o bo sot sach tren {int(so('L1', pv, 'V0', 'R_sach'))} o khang sach (luat: {LUAT[pv]})")
v0, v1, v2 = (int(so("L1", GOP, v, "FN_ns_sach")) for v in CACH)
chot("AP1", "so o bo sot sach cua V1 va cua V2 deu nam trong khoang 58 toi 64 (lech khong qua 3 o so voi 61)",
     f"V1 {v1} o, V2 {v2} o (V0 {v0})", 58 <= v1 <= 64 and 58 <= v2 <= 64)

print("\n" + "=" * 30, "AP2 rieng chieu huan luyen tren 2015 va 2016 (kiem 2017 toi 2022), L1, ngan sach bang luat")
print("  tung thuoc (V0 | V1 | V2): " + "; ".join(
    f"{d} " + " | ".join(str(ROWS[("L1", v, d, "moi")]["FN_ns_sach"]) for v in CACH) for d in K.PRIMARY))
m0, m1, m2 = (int(so("L1", HUAN_CU, v, "FN_ns_sach")) for v in CACH)
print(f"  gop bay thuoc: V0 {m0} | V1 {m1} | V2 {m2} o bo sot sach")
chot("AP2", "so o bo sot sach cua V1 nam trong khoang 46 toi 52", f"V1 {m1} o (V0 {m0})", 46 <= m1 <= 52)

print("\n" + "=" * 30, "AP3 cung chieu ay, L2, nguong 0,5: ti le bo sot sach")
Rs = int(so("L2", HUAN_CU, "V0", "R_sach"))
f0, f1, f2 = (int(so("L2", HUAN_CU, v, "FN05_sach")) for v in CACH)
print("  tung thuoc (V0 | V1 | V2): " + "; ".join(
    f"{d} " + " | ".join(str(ROWS[("L2", v, d, "moi")]["FN05_sach"]) for v in CACH) for d in K.PRIMARY))
print(f"  gop bay thuoc, tren {Rs} o khang sach: V0 {f0} = {f0 / Rs:.4f} | V1 {f1} = {f1 / Rs:.4f} | "
      f"V2 {f2} = {f2 / Rs:.4f}")
chot("AP3", "ti le bo sot sach cua V1 lech so voi V0 duoi 0,01",
     f"V0 {f0 / Rs:.4f}, V1 {f1 / Rs:.4f}, lech {abs(f1 - f0) / Rs:.5f} ({abs(f1 - f0)} o)",
     abs(f1 - f0) / Rs < 0.01)

print("\n" + "=" * 30, "AP4 cung chieu ay, L1, nguong 0,5: o bao nham sach")
Ss = int(so("L1", HUAN_CU, "V0", "S_sach"))
a0, a1, a2 = (int(so("L1", HUAN_CU, v, "FP05_sach")) for v in CACH)
print("  tung thuoc (V0 | V1 | V2): " + "; ".join(
    f"{d} " + " | ".join(str(ROWS[("L1", v, d, "moi")]["FP05_sach"]) for v in CACH) for d in K.PRIMARY))
print(f"  gop bay thuoc, tren {Ss} o nhay sach: V0 {a0} | V1 {a1} | V2 {a2} o bao nham sach")
chot("AP4", "so o bao nham sach cua V1 lech so voi V0 khong qua 2 o",
     f"V0 {a0} o, V1 {a1} o, lech {abs(a1 - a0)} o", abs(a1 - a0) <= 2)

print("\n" + "=" * 30, "AP5 AP sach gop (mot AP tren moi o kiem sach cua bay thuoc va hai chieu)")
ok5, parts = True, []
for mh in MODELS:
    p0 = float(so(mh, GOP, "V0", "ap_sach_gop"))
    for v in ("V1", "V2"):
        pv_ = float(so(mh, GOP, v, "ap_sach_gop")); lech = abs(pv_ - p0)
        if not np.isfinite(lech):
            ok5 = None
        elif ok5 is not None:
            ok5 = ok5 and lech < 0.005
        parts.append(f"{mh} {v} {pv_ - p0:+.5f}")
        print(f"  {mh}: V0 {p0:.5f} | {v} {pv_:.5f} | lech {lech:.5f} -> "
              f"{'duoi' if lech < 0.005 else 'KHONG duoi'} 0,005")
print("  (cach doc con lai cua 'gop', trung binh 14 AP, nam o phan HAU NGHIEM)")
chot("AP5", "AP sach gop lech duoi 0,005 giua V0 va moi cach lam sach, cho ca L1 lan L2",
     "; ".join(parts), ok5)

print("\n" + "=" * 30, "AP6 chieu cua thay doi: chieu huan luyen tren 2015 va 2016, L2, nguong 0,5")
print(f"  o bo sot sach: V0 {f0} | V1 {f1} | V2 {f2} (tren {Rs} o khang sach)")
chot("AP6", "lam sach giup (so o bo sot sach cua V1 khong lon hon cua V0)",
     f"V1 {f1} o so voi V0 {f0} o ({f1 - f0:+d})", f1 <= f0)
pd.DataFrame(DD).to_csv(OUT / "ap_du_doan.csv", index=False)

print("\n" + "=" * 30, "luat doc ket qua, chot truoc")
dat12 = DD[0]["ket_qua"] == "dat" and DD[1]["ket_qua"] == "dat"
tut = {"V1": m0 - m1, "V2": m0 - m2}
tut10 = [v for v in tut if tut[v] >= 10]
print(f"  dong 1 (AP1 va AP2 deu dat -> nhan nhieu o phia huan luyen KHONG phai ly do mo hinh thua): "
      f"{'AP DUNG' if dat12 else 'khong ap dung'}")
print(f"  dong 2 (o bo sot sach o chieu huan luyen cu tut tu 10 o tro len, {m0} xuong {m0 - 10} hoac "
      f"thap hon): V1 {m1} (tut {tut['V1']}), V2 {m2} (tut {tut['V2']}) -> "
      f"{'AP DUNG voi ' + ', '.join(tut10) if tut10 else 'khong ap dung'}")
print(f"  dong 3 (o giua: bao con so, khong doi ket luan): "
      f"{'AP DUNG' if not dat12 and not tut10 else 'khong ap dung'}")
print(f"  con so so sanh, gop hai chieu, o bo sot sach: luat {LUAT[GOP]} | L1 o ngan sach bang luat "
      f"V0 {v0}, V1 {v1}, V2 {v2}")
sys.stdout.flush()

# ---------------------------------------------------------------- nhanh ngau nhien (phu)
print("\n" + "=" * 30, f"nhanh ngau nhien (phu): 5 phan phan tang theo nhan, {len(SEEDS)} hat, cung ba cach, "
      "cung cach cham")
CNT_NN = ["R_sach", "S_sach", "ngan_sach", "FN_ns_sach", "FN05_sach", "FP05_sach",
          "R_sach_cu", "R_sach_moi", "FN_ns_sach_cu", "FN_ns_sach_moi",
          "FN05_sach_cu", "FN05_sach_moi", "FP05_sach_cu", "FP05_sach_moi"]
OOF, nn = {}, []
t0 = time.time()
for d in K.PRIMARY:
    D = DAT[d]; idx = np.where(D["ok"])[0]; y = D["y"]
    for seed in SEEDS:
        tong = {(mh, v): dict.fromkeys(CNT_NN, 0) for mh in MODELS for v in CACH}
        aps = {k_: [] for k_ in tong}
        for mh, v in tong:
            OOF[(mh, v, seed, d)] = np.full(len(y), np.nan)
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        for a, b in skf.split(np.zeros(len(idx)), y[idx]):
            tr, te = idx[a], idx[b]
            t = y[te] == 1; r = D["r"][te]; kg = la_s20[te]
            for mh, kw in MODELS.items():
                for v in CACH:
                    trv, ytr = tap_huan(v, tr, d)
                    p = fit_predict(trv, ytr, te, kw)[0]
                    OOF[(mh, v, seed, d)][te] = p
                    c_, _ = cham(p, t, r, kg, cu[te])
                    for k_ in CNT_NN:
                        tong[(mh, v)][k_] += c_[k_]
                    aps[(mh, v)].append(c_["ap_sach"])
        for (mh, v), tg in tong.items():
            nn.append(dict(mo_hinh=mh, cach=v, hat=seed, thuoc=d, **tg,
                           ap_sach_tb5=float(np.mean(aps[(mh, v)]))))
        print(f"[nhanh ngau nhien] {d} hat {seed} xong sau {time.time() - t0:.0f} giay",
              file=sys.stderr, flush=True)
NN = pd.DataFrame(nn)
NN.round(6).to_csv(OUT / "ap_ngau_nhien.csv", index=False)


def ap_gop_nn(mh, v, seed):
    """Mot AP tren moi o kiem sach cua bay thuoc (moi bo gen co nhan nam trong dung mot phan kiem)."""
    ts, ps = [], []
    for d in K.PRIMARY:
        D = DAT[d]; m_ = D["ok"] & ~la_s20
        ts.append(D["y"][m_] == 1); ps.append(OOF[(mh, v, seed, d)][m_])
    return float(average_precision_score(np.concatenate(ts), np.concatenate(ps)))


H = NN.groupby(["mo_hinh", "cach", "hat"])[CNT_NN].sum()           # cong o tren 7 thuoc va 5 phan
H["ap_sach_gop"] = [ap_gop_nn(*k_) for k_ in H.index]
H["bo_sot_ns_sach"] = H.FN_ns_sach / H.R_sach
H["bo_sot05_sach"] = H.FN05_sach / H.R_sach
H["bao_nham05_sach"] = H.FP05_sach / H.S_sach
H.round(6).to_csv(OUT / "ap_ngau_nhien_theo_hat.csv")
COT_NN = ["R_sach", "S_sach", "ngan_sach", "FN_ns_sach", "bo_sot_ns_sach", "FN_ns_sach_cu",
          "FN_ns_sach_moi", "FN05_sach", "bo_sot05_sach", "FP05_sach", "bao_nham05_sach", "ap_sach_gop"]
TB = H.groupby(level=["mo_hinh", "cach"])[COT_NN].mean()
TB.round(6).to_csv(OUT / "ap_ngau_nhien_gop.csv")
print(f"{len(SEEDS)} hat x 5 phan x 7 thuoc; moi hat: cong o tren 7 thuoc va 5 phan (moi phan co ngan sach rieng)")
print("trung binh tren hat (FN_ns_sach_cu, FN_ns_sach_moi = tach theo thoi ky cua bo gen kiem):")
print(TB.round(4).to_string())
print("\ndo lech chuan giua cac hat (ddof=1):")
print(H.groupby(level=["mo_hinh", "cach"])[["FN_ns_sach", "FN05_sach", "FP05_sach", "ap_sach_gop"]]
      .std().round(4).to_string())
print("\nchenh tung hat so voi V0 (cung phep chia), trung binh [nho nhat; lon nhat] tren hat:")
ch_rows = []
for mh in MODELS:
    for v in ("V1", "V2"):
        dlt = H.loc[(mh, v)] - H.loc[(mh, "V0")]
        r_ = dict(mo_hinh=mh, cach=v)
        for c_ in ("FN_ns_sach", "FN_ns_sach_cu", "FN_ns_sach_moi", "FN05_sach", "FP05_sach", "ap_sach_gop"):
            r_[c_ + "_tb"] = float(dlt[c_].mean()); r_[c_ + "_min"] = float(dlt[c_].min())
            r_[c_ + "_max"] = float(dlt[c_].max())
        ch_rows.append(r_)
        r_["FN_ns_sach_so_hat_giam"] = int((dlt.FN_ns_sach < 0).sum())
        print(f"  {mh} {v} tru V0: o bo sot sach o ngan sach {dlt.FN_ns_sach.mean():+.1f} "
              f"[{dlt.FN_ns_sach.min():+.0f}; {dlt.FN_ns_sach.max():+.0f}], giam o "
              f"{int((dlt.FN_ns_sach < 0).sum())} tren {len(dlt)} hat | o bo sot sach o 0,5 "
              f"{dlt.FN05_sach.mean():+.1f} [{dlt.FN05_sach.min():+.0f}; {dlt.FN05_sach.max():+.0f}] | "
              f"o bao nham sach o 0,5 {dlt.FP05_sach.mean():+.1f} [{dlt.FP05_sach.min():+.0f}; "
              f"{dlt.FP05_sach.max():+.0f}] | AP sach gop {dlt.ap_sach_gop.mean():+.5f} "
              f"[{dlt.ap_sach_gop.min():+.5f}; {dlt.ap_sach_gop.max():+.5f}]")
pd.DataFrame(ch_rows).round(6).to_csv(OUT / "ap_ngau_nhien_chenh.csv", index=False)
print("\ntheo thuoc, o bo sot sach o ngan sach bang luat, trung binh tren hat:")
print(NN.groupby(["mo_hinh", "thuoc", "cach"]).FN_ns_sach.mean().unstack("cach").round(1).T.to_string())
sys.stdout.flush()

# ================================================================ HAU NGHIEM
print("\n" + "#" * 30, "HAU NGHIEM: tu day tro xuong khong chot truoc, khong dung de cham du doan nao")

print("\n" + "=" * 30, "HAU NGHIEM 1: cach doc rong cua V2 (sua MOI o khang ma luat goi nhay, ca ngoai S20)")
for e in ERAS:
    sub = TR[TR.chieu == CHIEU[e]]
    them = {r_.thuoc: int(r_.o_khang_luat_goi_nhay_ngoai_S20) for r_ in sub.itertuples()
            if r_.o_khang_luat_goi_nhay_ngoai_S20 > 0}
    print(f"  {CHIEU[e]}: sua them {int(sub.o_khang_luat_goi_nhay_ngoai_S20.sum())} o ngoai S20 {them}")
for mh in MODELS:
    for d in K.PRIMARY:
        for e in ERAS:
            khac_thoi_ky(mh, "V2r", d, e)
G2 = pd.concat([G, bang_gop(["V2r"])]).sort_index()
G2.loc[(slice(None), slice(None), ["V2", "V2r"]), :].round(6).to_csv(OUT / "ap_hau_nghiem_v2_rong.csv")
print(G2.loc[(slice(None), slice(None), ["V0", "V2", "V2r"]), COT_GOP].round(4).to_string())
w2 = int(G2.at[("L1", GOP, "V2r"), "FN_ns_sach"])
print(f"  AP1 neu doc V2 theo cach rong: V1 {v1}, V2 rong {w2} -> "
      f"{'dat' if 58 <= v1 <= 64 and 58 <= w2 <= 64 else 'TRUOT'} (cach cham chinh: {DD[0]['ket_qua']})")
ok5r = all(abs(G2.at[(mh, GOP, v), "ap_sach_gop"] - G2.at[(mh, GOP, "V0"), "ap_sach_gop"]) < 0.005
           for mh in MODELS for v in ("V1", "V2r"))
print("  AP5 neu doc V2 theo cach rong: " + "; ".join(
    f"{mh} V2 rong {G2.at[(mh, GOP, 'V2r'), 'ap_sach_gop'] - G2.at[(mh, GOP, 'V0'), 'ap_sach_gop']:+.5f}"
    for mh in MODELS) + f" -> {'dat' if ok5r else 'TRUOT'} (cach cham chinh: {DD[4]['ket_qua']})")

print("\n" + "=" * 30, "HAU NGHIEM 2: AP5 neu 'gop' la trung binh 14 AP (bay thuoc x hai chieu)")
mac = A.groupby(["mo_hinh", "cach"]).ap_sach.mean()
mac_c = A.groupby(["mo_hinh", "chieu", "cach"]).ap_sach.mean().unstack("cach")
print(mac_c.round(5).to_string())
ok5m = True
for mh in MODELS:
    for v in ("V1", "V2"):
        lech = abs(mac[(mh, v)] - mac[(mh, "V0")]); ok5m = ok5m and lech < 0.005
        print(f"  {mh}: V0 {mac[(mh, 'V0')]:.5f} | {v} {mac[(mh, v)]:.5f} | lech {lech:.5f}")
print(f"  AP5 theo cach doc nay -> {'dat' if ok5m else 'TRUOT'} (cach cham chinh: {DD[4]['ket_qua']})")

print("\n" + "=" * 30, "HAU NGHIEM 3: AP3 neu 'ti le bo sot sach' la trung binh bay ti le theo thuoc")
sub = A[(A.mo_hinh == "L2") & (A.chieu == HUAN_CU)].copy()
sub["ti_le"] = sub.FN05_sach / sub.R_sach
tb7 = sub.groupby("cach").ti_le.mean()
print("  " + " | ".join(f"{v} {tb7[v]:.4f}" for v in CACH) + f" | lech V1 so voi V0 {abs(tb7['V1'] - tb7['V0']):.5f}"
      f" -> {'dat' if abs(tb7['V1'] - tb7['V0']) < 0.01 else 'TRUOT'} (cach cham chinh: {DD[2]['ket_qua']})")

print("\n" + "=" * 30, "HAU NGHIEM 4: diem hoa o bien ngan sach co doi so o bo sot sach khong")
print("neu nhieu o cung diem nam ngang bien ngan sach, top_k chon theo thu tu cua argsort; day la khoang "
      "it nhat va nhieu nhat co the:")
hoa_rows = []
for mh in MODELS:
    for v in CACH:
        for pv, es in PHAM_VI:
            lo = hi = nh = dem = 0
            for d in K.PRIMARY:
                for e in es:
                    D = DAT[d]; te = np.where(D["ok"] & ERA[e])[0]
                    p = P[(mh, v, d, e)]; k = int(D["r"][te].sum())
                    ts = (D["y"][te] == 1) & ~la_s20[te]            # o khang sach cua tap kiem
                    dem += ROWS[(mh, v, d, e)]["FN_ns_sach"]
                    if k <= 0 or k >= len(p):                       # goi khong o nao hoac goi het: khong co bien
                        lo += int(ts.sum()) if k <= 0 else 0; hi += int(ts.sum()) if k <= 0 else 0
                        continue
                    ng = np.sort(p)[::-1][k - 1]; hoa = p == ng     # diem cua o thu k va cac o cung diem
                    m_ = k - int((p > ng).sum())                    # so o cung diem ay duoc goi
                    a_ = int((hoa & ts).sum()); b_ = int(hoa.sum()) - a_
                    duoi = int(((p < ng) & ts).sum())
                    lo += duoi + a_ - min(a_, m_); hi += duoi + a_ - max(0, m_ - b_)
                    nh += int(hoa.sum()) if m_ < int(hoa.sum()) else 0   # nhom hoa bi bien cat doi
            hoa_rows.append(dict(mo_hinh=mh, cach=v, pham_vi=pv, FN_ns_sach=dem, it_nhat=lo, nhieu_nhat=hi,
                                 o_hoa_bi_bien_cat=nh))
HOA = pd.DataFrame(hoa_rows)
HOA.to_csv(OUT / "ap_hau_nghiem_hoa.csv", index=False)
print(HOA.to_string(index=False))

print("\n" + "=" * 30, "HAU NGHIEM 5: so gop dung yen co phai vi tung o dung yen khong (o ngan sach bang luat)")
doi_rows = []
for mh in MODELS:
    for v in ("V1", "V2"):
        for pv, es in PHAM_VI:
            cuu = mat = chung = cuu_luat = nham0 = nham1 = 0
            bg = set()
            for d in K.PRIMARY:
                for e in es:
                    D = DAT[d]; te = np.where(D["ok"] & ERA[e])[0]
                    ts = (D["y"][te] == 1) & ~la_s20[te]            # o khang sach
                    ns_ = (D["y"][te] == 0) & ~la_s20[te]           # o nhay sach
                    g0 = GOI[(mh, "V0", d, e)]; g1 = GOI[(mh, v, d, e)]
                    cuu += int((ts & ~g0 & g1).sum()); mat += int((ts & g0 & ~g1).sum())
                    chung += int((ts & ~g0 & ~g1).sum())
                    cuu_luat += int((ts & ~g0 & g1 & D["r"][te]).sum())
                    bg |= set(s.index[te][ts & ~g0 & g1])
                    nham0 += int((ns_ & g0).sum()); nham1 += int((ns_ & g1).sum())
            doi_rows.append(dict(mo_hinh=mh, cach=v, pham_vi=pv, V0_sot_ma_cach_nay_bat=cuu,
                                 so_bo_gen_cua_o_bat_them=len(bg), o_bat_them_ma_luat_goi_khang=cuu_luat,
                                 V0_bat_ma_cach_nay_sot=mat, ca_hai_cung_sot=chung,
                                 o_nhay_sach_duoc_goi_V0=nham0, o_nhay_sach_duoc_goi_cach_nay=nham1))
DOI = pd.DataFrame(doi_rows)
DOI.to_csv(OUT / "ap_hau_nghiem_doi_o.csv", index=False)
print("o_nhay_sach_duoc_goi = o nhay sach nam trong ngan sach, tuc cho ma mot o khang le ra duoc goi:")
print(DOI.to_string(index=False))

print("\n" + "=" * 30, "HAU NGHIEM 6: ly do em viet trong AP1 (nhan nhieu day he so chan, it doi thu hang)")
print(f"he so chan cua {int((A.mo_hinh == 'L1').sum())} mo hinh L1: lon nhat ve tri tuyet doi "
      f"{float(A[A.mo_hinh == 'L1'].he_so_chan.abs().max()):.6f} (liblinear phat ca he so chan)")
cc_rows = []
for mh in MODELS:
    for e in ERAS:
        for v in ("V1", "V2"):
            rho, b0, b1, dg, giu, ns = [], [], [], [], 0, 0
            for d in K.PRIMARY:
                p0, p1 = P[(mh, "V0", d, e)], P[(mh, v, d, e)]
                rho.append(1.0 if np.array_equal(p0, p1) else float(spearmanr(p0, p1)[0]))
                b0.append(ROWS[(mh, "V0", d, e)]["he_so_chan"]); b1.append(ROWS[(mh, v, d, e)]["he_so_chan"])
                dg.append(ROWS[(mh, v, d, e)]["goi05"] - ROWS[(mh, "V0", d, e)]["goi05"])
                giu += int((GOI[(mh, "V0", d, e)] & GOI[(mh, v, d, e)]).sum())
                ns += ROWS[(mh, "V0", d, e)]["ngan_sach"]
            cc_rows.append(dict(mo_hinh=mh, chieu=CHIEU[e], cach=v, spearman_tb=round(float(np.mean(rho)), 4),
                                spearman_min=round(float(np.min(rho)), 4), ngan_sach=ns, o_goi_chung_voi_V0=giu,
                                he_so_chan_V0_tb=round(float(np.mean(b0)), 4),
                                he_so_chan_cach_tb=round(float(np.mean(b1)), 4),
                                chenh_so_o_goi_khang_o_05=int(np.sum(dg))))
CC = pd.DataFrame(cc_rows)
CC.to_csv(OUT / "ap_hau_nghiem_co_che.csv", index=False)
print("spearman giua diem cua V0 va cua cach lam sach tren moi bo gen kiem (bay thuoc); so o trong ngan sach ma ca "
      "hai cung goi;")
print("he so chan trung binh bay thuoc; chenh so o goi khang o nguong 0,5 (cong bay thuoc, ca S20):")
print(CC.to_string(index=False))

print("\n" + "=" * 30, "HAU NGHIEM 7: nhanh ngau nhien cham theo cach cua dot AI (don diem ngoai phan, ngan sach "
      "theo thoi ky)")
print("cung tap kiem va cung ngan sach voi nhanh khac thoi ky, nen so duoc truc tiep; trung binh tren hat.")
print("(nhanh ngau nhien huan luyen tren bon phan nam cua ca 1.167 bo gen, nhanh khac thoi ky tren 454 hoac 713 bo "
      "gen, nen cot chenh gom ca phan do co tap huan luyen)")
alt = []
for (mh, v, seed, d), oof in OOF.items():
    D = DAT[d]
    for e in ERAS:
        te = np.where(D["ok"] & ERA[e])[0]
        c_, _ = cham(oof[te], D["y"][te] == 1, D["r"][te], la_s20[te])
        alt.append(dict(mo_hinh=mh, cach=v, hat=seed, thuoc=d, chieu_so_sanh=CHIEU[e],
                        **{k_: c_[k_] for k_ in ("R_sach", "ngan_sach", "FN_ns_sach", "FN05_sach", "FP05_sach")}))
ALT = pd.DataFrame(alt)
alt_h = ALT.groupby(["mo_hinh", "chieu_so_sanh", "cach", "hat"])[["R_sach", "FN_ns_sach", "FN05_sach",
                                                                 "FP05_sach"]].sum()
alt_tb = alt_h.groupby(level=["mo_hinh", "chieu_so_sanh", "cach"]).mean()
alt_tb["khac_thoi_ky_FN_ns_sach"] = [int(G.at[(mh, pv, v), "FN_ns_sach"]) for mh, pv, v in alt_tb.index]
alt_tb["khac_thoi_ky_tru_ngau_nhien"] = alt_tb.khac_thoi_ky_FN_ns_sach - alt_tb.FN_ns_sach
alt_tb.round(4).to_csv(OUT / "ap_hau_nghiem_ngau_nhien_theo_thoi_ky.csv")
print(alt_tb.round(2).to_string())
sys.stdout.flush()

print("\n" + "=" * 30, "HAU NGHIEM 8: doi chung gia cho V1 o chieu huan luyen tren 2015 va 2016")
n_bo = int((la_s20 & cu).sum())
co_khang = np.zeros(len(s), bool)
for d in K.PRIMARY:
    co_khang |= DAT[d]["ok"] & (DAT[d]["y"] == 1)
NHOM = {"bat ky": np.where(cu & ~la_s20)[0],
        "co khang it nhat mot thuoc": np.where(cu & ~la_s20 & co_khang)[0]}
print(f"bo ngau nhien {n_bo} bo gen KHONG thuoc S20 khoi tap huan luyen cu (S20 o lai, nhan giu nguyen), "
      f"{N_GIA} lan moi kieu, roi cham nhu cu.")
print("nhom de rut: " + " | ".join(f"{k_}: {len(v_)} bo gen" for k_, v_ in NHOM.items()))
gia = []
for kieu, nhom in NHOM.items():
    for lan in range(N_GIA):
        bo = np.random.default_rng(20261208 + lan).choice(nhom, size=n_bo, replace=False)
        giu_lai = np.ones(len(s), bool); giu_lai[bo] = False
        for mh, kw in MODELS.items():
            tong = dict(o_khang_bi_bo=0, FN_ns_sach=0, FN05_sach=0, FP05_sach=0)
            for d in K.PRIMARY:
                D = DAT[d]; te = np.where(D["ok"] & ~cu)[0]; tr = np.where(D["ok"] & cu & giu_lai)[0]
                p = fit_predict(tr, D["y"][tr], te, kw)[0]
                c_, _ = cham(p, D["y"][te] == 1, D["r"][te], la_s20[te])
                tong["o_khang_bi_bo"] += int((D["ok"][bo] & (D["y"][bo] == 1)).sum())
                for k_ in ("FN_ns_sach", "FN05_sach", "FP05_sach"):
                    tong[k_] += c_[k_]
            gia.append(dict(kieu=kieu, lan=lan, mo_hinh=mh, **tong))
        print(f"[doi chung gia] {kieu} lan {lan} xong", file=sys.stderr, flush=True)
GIA = pd.DataFrame(gia)
GIA.to_csv(OUT / "ap_hau_nghiem_doi_chung_gia.csv", index=False)
tk = []
for (kieu, mh), sub in GIA.groupby(["kieu", "mo_hinh"], sort=False):
    r_ = dict(kieu=kieu, mo_hinh=mh, so_lan=len(sub), o_khang_bi_bo_tb=round(float(sub.o_khang_bi_bo.mean()), 1))
    for c_ in ("FN_ns_sach", "FN05_sach", "FP05_sach"):
        x0, x1 = int(so(mh, HUAN_CU, "V0", c_)), int(so(mh, HUAN_CU, "V1", c_))
        r_[c_ + "_V0"] = x0; r_[c_ + "_V1"] = x1
        r_[c_ + "_gia_tb"] = round(float(sub[c_].mean()), 1)
        r_[c_ + "_gia_min"] = int(sub[c_].min()); r_[c_ + "_gia_max"] = int(sub[c_].max())
        r_[c_ + "_so_lan_gia_toi_V1"] = int((sub[c_] <= x1).sum())
    tk.append(r_)
TK = pd.DataFrame(tk)
TK.to_csv(OUT / "ap_hau_nghiem_doi_chung_gia_tom_tat.csv", index=False)
print(f"V1 that bo {int((TR[TR.chieu == HUAN_CU].R_tr_V0 - TR[TR.chieu == HUAN_CU].R_tr_V1).sum())} o khang; "
      "so_lan_gia_toi_V1 = so lan doi chung gia ra so nho bang hoac nho hon V1:")
for c_, ten in (("FN_ns_sach", "o bo sot sach o ngan sach bang luat"), ("FN05_sach", "o bo sot sach o nguong 0,5"),
                ("FP05_sach", "o bao nham sach o nguong 0,5")):
    print("-" * 20, ten)
    print(TK[["kieu", "mo_hinh", "so_lan", "o_khang_bi_bo_tb"] + [c_ + h for h in
              ("_V0", "_V1", "_gia_tb", "_gia_min", "_gia_max", "_so_lan_gia_toi_V1")]].to_string(index=False))
