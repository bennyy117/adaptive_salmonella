"""Kiem toan dot AH, phan 4: hau qua (C7). 'Dat 34 o sang mot ben' thi luat va mo hinh L1 con bo sot bao nhieu.

  /c/Python313/python.exe code/gr1_audit/audit_ah_4_model.py > results/gr1_audit_20261208/ah_4_model_console.txt

Giao thuc cua ban goc (part_ah4.py): L1 logistic C=1 liblinear random_state=0 tren 4.073 cot accessory trong dai,
huan luyen thoi ky nay kiem thoi ky kia, goi khang top-k voi k = so lan LUAT goi khang tren tap kiem.
O day: nap tep tho, tu viet vong cham; chay HAI thu tu dong (thu tu npz nhu ban goc, va thu tu source_samples.csv)
de xem ket qua co phu thuoc thu tu (hoa o cho cat top-k) khong.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_ah_load as L  # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
g = L.nap_noi_bo()
X = L.nap_ho(g)
T = L.sau_lop(g)
CAT1 = L.danh_muc_sua()
Xacc, genes, npz_order = L.nap_accessory(g)
kt = set(T.index[T.nFN > 0])
la20 = np.array([k in kt for k in g.index])
nfam = X.sum(axis=1).values
freq = Xacc.mean(axis=0)
band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
M = Xacc[:, band]
old = g.old.values
KW = dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)
print(f"{len(g)} bo gen | {M.shape[1]} cot trong dai | 20 bo gen: {int(la20.sum())}")

# thu tu npz (de lap lai dung ban goc) va thu tu source (thu tu cua toi)
pos = {k: i for i, k in enumerate(g.index)}
perm_npz = np.array([pos[k] for k in npz_order])
ORDERS = {"npz (nhu ban goc)": perm_npz, "source_samples.csv": np.arange(len(g))}

LAB, RULE = {}, {}
for d in L.PRIMARY:
    c = g[f"{d}_c"].values
    LAB[d] = np.where(c == "R", 1, np.where(c == "S", 0, -1))
    RULE[d] = L.luat(X, CAT1, d)


def top_k_goc(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


def chay(perm, loai_khoi_train=None):
    """Tra ve bang o kiem: moi dong mot o (thuoc, thoi ky, bo gen) voi nhan, luat, xac suat."""
    rows = []
    for d in L.PRIMARY:
        y = LAB[d][perm]; ok = y >= 0
        o = old[perm]
        for e, m_ in (("cu", o), ("moi", ~o)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            if loai_khoi_train is not None:
                tr = tr[~loai_khoi_train[perm][tr]]
            mdl = LogisticRegression(**KW).fit(M[perm][tr], y[tr])
            p = mdl.predict_proba(M[perm][te])[:, 1]
            for j, i in enumerate(te):
                rows.append((d, e, perm[i], int(y[i]), bool(RULE[d][perm][i]), float(p[j]), j))
    return pd.DataFrame(rows, columns=["thuoc", "thoi_ky", "gi", "y", "luat", "p", "vi_tri"])


def cham(P, bo=None, ngan_sach="goc"):
    """bo: mask tren o (dong cua P) bi dat sang mot ben. ngan_sach:
       'goc'  = top-k tinh tren CA tap kiem voi k = so lan luat goi tren ca tap kiem (nhu ban goc), roi moi bo o;
       'sach' = bo o truoc, k = so lan luat goi tren phan con lai, top-k tinh tren phan con lai."""
    P = P.copy()
    P["bo"] = False if bo is None else bo
    out = []
    for (d, e), s_ in P.groupby(["thuoc", "thoi_ky"], sort=False):
        s_ = s_.sort_values("vi_tri")
        if ngan_sach == "goc":
            k = int(s_.luat.sum())
            mh = top_k_goc(s_.p.values, k)
            keep = ~s_.bo.values
        else:
            keep = ~s_.bo.values
            k = int(s_.luat.values[keep].sum())
            mh = np.zeros(len(s_), bool)
            idx = np.where(keep)[0]
            mh[idx[np.argsort(-s_.p.values[idx])[:k]]] = True
        t = s_.y.values == 1
        out.append(dict(thuoc=d, thoi_ky=e, R=int((t & keep).sum()), luat_goi=int((s_.luat.values & keep).sum()),
                        mh_goi=int((mh & keep).sum()), luat_FN=int((t & ~s_.luat.values & keep).sum()),
                        mh_FN=int((t & ~mh & keep).sum()),
                        luat_FP=int((~t & s_.luat.values & keep).sum()), mh_FP=int((~t & mh & keep).sum())))
    return pd.DataFrame(out)


def tong(A):
    return {c: int(A[c].sum()) for c in ("R", "luat_goi", "mh_goi", "luat_FN", "mh_FN", "luat_FP", "mh_FP")}


def dong_wilson(ten, k, n):
    lo, hi = L.wilson(k, n)
    return f"{ten}: {k} tren {n} = {k / n:.4f} [{lo:.4f}; {hi:.4f}]"


for ten_tt, perm in ORDERS.items():
    print("\n" + "=" * 100)
    print(f"THU TU DONG: {ten_tt}")
    P = chay(perm)
    P["genome"] = g.index[P.gi.values]
    P["trong20"] = la20[P.gi.values]
    P["so_ho"] = nfam[P.gi.values]
    R = P.y == 1
    # ---- lap lai ban goc
    A0 = cham(P)
    t0 = tong(A0)
    Asach = cham(P, bo=P.trong20.values)
    ts = tong(Asach)
    print("lap lai ban goc (tung thuoc va thoi ky): R | luat_FN | mh_FN  va sau khi bo MOI o cua 20 bo gen")
    both = A0[["thuoc", "thoi_ky", "R", "luat_goi", "luat_FN", "mh_FN"]].merge(
        Asach[["thuoc", "thoi_ky", "R", "luat_FN", "mh_FN"]], on=["thuoc", "thoi_ky"], suffixes=("", "_sach"))
    print(both.to_string(index=False))
    print(dong_wilson("  luat, tinh ca", t0["luat_FN"], t0["R"]), "  (ban goc 38/921 = 0,0413 [0,0302; 0,0561])")
    print(dong_wilson("  L1,   tinh ca", t0["mh_FN"], t0["R"]), "  (ban goc 99/921 = 0,1075 [0,0891; 0,1292])")
    print(dong_wilson("  luat, bo 20 bo gen", ts["luat_FN"], ts["R"]), "  (ban goc 4/870 = 0,0046 [0,0018; 0,0118])")
    print(dong_wilson("  L1,   bo 20 bo gen", ts["mh_FN"], ts["R"]), "  (ban goc 61/870 = 0,0701 [0,0550; 0,0890])")
    if ten_tt.startswith("npz"):
        try:
            og = pd.read_csv(L.CATDIR / "ah4_hau_qua.csv")
            mm = A0.merge(og, on=["thuoc", "thoi_ky"])
            print(f"  so voi ah4_hau_qua.csv: R khop {bool((mm.R_x == mm.R_y).all())}; luat_FN khop {bool((mm.luat_FN_x == mm.luat_FN_y).all())}; "
                  f"mh_FN khop {bool((mm.mh_FN_x == mm.mh_FN_y).all())} (lech lon nhat {int((mm.mh_FN_x - mm.mh_FN_y).abs().max())})")
        except Exception as e:  # noqa: BLE001
            print("  khong doc duoc ah4_hau_qua.csv:", e)

    # ---- cai gi bi bo khoi mau so
    print("\nCAI GI BI BO KHOI MAU SO (921 -> 870)")
    c20 = P[R & P.trong20]
    mh_all = np.zeros(len(P), bool)
    for (d, e), s_ in P.groupby(["thuoc", "thoi_ky"], sort=False):
        s_ = s_.sort_values("vi_tri")
        mh_all[s_.index.values] = top_k_goc(s_.p.values, int(s_.luat.sum()))
    P["mh"] = mh_all
    c20 = P[R & P.trong20]
    print(f"  o khang cua 20 bo gen: {len(c20)} = {int((~c20.luat).sum())} o luat bo sot + {int(c20.luat.sum())} o luat BAT DUNG")
    print(f"  => 'dat 34 o sang mot ben' thuc ra bo {len(c20)} o khang (ca {int(c20.luat.sum())} o luat bat dung), va bo ca "
          f"{int(((P.y == 0) & P.trong20).sum())} o nhay cua 20 bo gen khoi phan bao nham")
    tp17 = c20[c20.luat]
    print("  cac o luat bat dung ma van bi bo, theo bo gen:")
    for k_, v in tp17.groupby("genome"):
        print(f"     {k_} {g.specimen[k_]} so ho {int(nfam[pos[k_]])} FNset [{T.FNset[k_]}]: {' '.join(sorted(v.thuoc))} "
              f"| mo hinh bo sot {int((~v.mh).sum())} trong {len(v)} o nay")
    print(f"  mo hinh tren 51 o ay: bo sot {int((~c20.mh).sum())}; trong 34 o luat bo sot mo hinh bo sot {int((~c20.mh & ~c20.luat).sum())}, "
          f"bat duoc {int((c20.mh & ~c20.luat).sum())}; trong 17 o luat bat dung mo hinh bo sot {int((~c20.mh & c20.luat).sum())}")

    # ---- cac cach 'dat sang mot ben' khac
    print("\nCAC CACH DAT SANG MOT BEN, CUNG MOT QUY TAC CHO LUAT VA MO HINH")
    la34 = (R & P.trong20 & ~P.luat).values
    la33 = (R & P.trong20 & ~P.luat & (P.so_ho == 0)).values
    g16 = (P.trong20 & (P.so_ho == 0)).values
    cach = {
        "A. ban goc: bo MOI o cua 20 bo gen": P.trong20.values,
        "B. bo dung 34 o (khang, trong 20 bo gen, luat bo sot)": la34,
        "C. bo moi o cua 16 bo gen 0 ho gene": g16,
        "D. bo dung 33 o cua 16 bo gen 0 ho gene": la33,
    }
    for ten, bo in cach.items():
        for ns in ("goc", "sach"):
            a_ = tong(cham(P, bo=bo, ngan_sach=ns))
            lo, hi = L.wilson(a_["luat_FN"], a_["R"]); lo2, hi2 = L.wilson(a_["mh_FN"], a_["R"])
            print(f"  {ten} | ngan sach {ns:4s}: R {a_['R']}; luat goi {a_['luat_goi']}, mo hinh goi {a_['mh_goi']}; "
                  f"luat FN {a_['luat_FN']} = {a_['luat_FN'] / a_['R']:.4f} [{lo:.4f}; {hi:.4f}]; "
                  f"L1 FN {a_['mh_FN']} = {a_['mh_FN'] / a_['R']:.4f} [{lo2:.4f}; {hi2:.4f}]; FP luat {a_['luat_FP']}, L1 {a_['mh_FP']}")

    # ---- hoa o cho cat
    print("\nHOA O CHO CAT TOP-K (xac suat bang nhau quanh vi tri thu k)")
    worst = best = 0
    for (d, e), s_ in P.groupby(["thuoc", "thoi_ky"], sort=False):
        k = int(s_.luat.sum())
        pv = np.sort(s_.p.values)[::-1]
        cut = pv[k - 1]
        n_tie = int((s_.p.values == cut).sum()); n_above = int((s_.p.values > cut).sum())
        t = s_.y.values == 1
        tie_R = int(((s_.p.values == cut) & t).sum())
        slots = k - n_above
        fn_fixed = int((t & (s_.p.values < cut)).sum())
        b_ = fn_fixed + max(0, tie_R - slots)           # tot nhat: uu tien o khang trong nhom hoa
        w_ = fn_fixed + min(tie_R, n_tie - slots)        # xau nhat
        best += b_; worst += w_
        if n_tie > 1:
            print(f"   {d} {e}: k {k}; {n_tie} o hoa o xac suat cat {cut:.6f} (trong do {tie_R} o khang), {slots} cho; FN tot nhat {b_}, xau nhat {w_}")
    print(f"  tong FN cua L1 theo cach pha hoa: tot nhat {best}, xau nhat {worst} (ban goc bao 99)")

    # ---- huan luyen khong co 20 bo gen
    if ten_tt.startswith("npz"):
        print("\nHUAN LUYEN LAI KHONG CO 20 BO GEN (neu 34 o la nhan sai thi chung cung lam ban tap huan luyen)")
        P2 = chay(perm, loai_khoi_train=la20)
        P2["trong20"] = la20[P2.gi.values]
        for ns in ("goc", "sach"):
            a_ = tong(cham(P2, bo=P2.trong20.values, ngan_sach=ns))
            print(f"  bo 20 bo gen khoi ca huan luyen lan kiem | ngan sach {ns}: R {a_['R']}; luat FN {a_['luat_FN']}; L1 FN {a_['mh_FN']} "
                  f"= {a_['mh_FN'] / a_['R']:.4f}")
        # AH6 phu: thu hang cua 27 o thoi ky cu
        sub = P[P.thoi_ky == "cu"].copy()
        sub["pct"] = sub.groupby("thuoc").p.rank(pct=True)
        s27 = sub[(sub.y == 1) & sub.trong20 & ~sub.luat]
        print(f"\n(phu, AH6) {len(s27)} o khong gene thoi ky cu: phan vi trung vi {s27.pct.median():.4f}, xac suat lon nhat {s27.p.max():.4f}, "
              f"{int((s27.pct < 0.5).sum())} o o nua duoi   (ban goc 0,3678; 0,0794; 16 tren 27)")

        # ---- khoang tin cay: o trong cung bo gen khong doc lap -> bootstrap theo bo gen
        print("\nKHOANG TIN CAY: Wilson coi o la doc lap; bootstrap theo BO GEN (2.000 lan) cho ti le bo sot sau khi bo 20 bo gen")
        Pc = P[~P.trong20 & (P.y == 1)]
        per = Pc.groupby("gi").agg(n=("y", "size"), lfn=("luat", lambda v: int((~v).sum())), mfn=("mh", lambda v: int((~v).sum())))
        rng = np.random.default_rng(20261208)
        nn, lf, mf = per.n.values, per.lfn.values, per.mfn.values
        bl, bm = [], []
        for _ in range(2000):
            j = rng.integers(0, len(per), len(per))
            bl.append(lf[j].sum() / nn[j].sum()); bm.append(mf[j].sum() / nn[j].sum())
        print(f"  {len(per)} bo gen co o khang (ngoai 20 bo gen), {int(nn.sum())} o; luat {int(lf.sum())} FN o {int((lf > 0).sum())} bo gen; "
              f"L1 {int(mf.sum())} FN o {int((mf > 0).sum())} bo gen")
        print(f"  luat: {lf.sum() / nn.sum():.4f}, bootstrap bo gen [{np.percentile(bl, 2.5):.4f}; {np.percentile(bl, 97.5):.4f}] (Wilson [0,0018; 0,0118])")
        print(f"  L1:   {mf.sum() / nn.sum():.4f}, bootstrap bo gen [{np.percentile(bm, 2.5):.4f}; {np.percentile(bm, 97.5):.4f}] (Wilson [0,0550; 0,0890])")
        P.drop(columns=["gi"]).to_csv(L.OUT / "ah_model_cells.csv", index=False)
