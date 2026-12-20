"""Kiem toan doc lap dot AG: thu vien dung chung cua nguoi kiem toan (khong dung ham cua du an).

Doc thang tep tho bang module csv, khoa bo gen giu nguyen la chuoi. Khong import cat.py, cohort.py,
common.py o day. Moi vong cham diem viet lai tu dau.
"""
import csv
import sys
import warnings
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
THUOC_CHINH = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# Danh muc GOC, chep tay tu code/seqgraph_pipeline/canon.py (FAM_DRUG), de khong phai import du an.
DANH_MUC_GOC = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA", "blaACC",
            "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC",
            "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
    "CIP": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "aph"],
}


def danh_muc_sua():
    """Danh muc SUA theo de bai: bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN."""
    m = {d: list(v) for d, v in DANH_MUC_GOC.items()}
    m["AXO"].remove("blaHERA")
    m["CIP"].remove("gyrA")
    m["GEN"].remove("aph")
    m["GEN"].append("ant")
    return m


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")


def doc_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        r = list(csv.reader(f))
    return r[0], r[1:]


class Ngoai:
    """Cohort ngoai, moi mang xep theo thu tu dong cua unified_family_amr.csv (cohort = external)."""

    def __init__(self):
        h, rows = doc_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv")
        assert h[0] == "cohort" and h[1] == "key"
        self.ho = h[2:]
        ext = [r for r in rows if r[0] == "external"]
        self.khoa = [r[1] for r in ext]
        assert len(set(self.khoa)) == len(self.khoa), "khoa trung trong ma tran ho"
        self.X = np.array([[int(v) for v in r[2:]] for r in ext], dtype=float)
        assert set(np.unique(self.X)) <= {0.0, 1.0}
        n = len(self.khoa)

        h, rows = doc_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
        self.thuoc = h[1:]
        lab = {r[0]: r[1:] for r in rows}
        assert len(lab) == len(rows), "khoa trung trong bang nhan"
        h2, rows2 = doc_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
        assert h2[1:] == self.thuoc
        src = {r[0]: r[1:] for r in rows2}
        self.Y = np.full((n, len(self.thuoc)), np.nan)
        self.nguon = np.full((n, len(self.thuoc)), "", dtype=object)
        for i, k in enumerate(self.khoa):
            for j, v in enumerate(lab[k]):
                if v != "":
                    fv = float(v)
                    assert fv in (0.0, 1.0), (k, v)
                    self.Y[i, j] = fv
                self.nguon[i, j] = src[k][j]

        h, rows = doc_csv(ROOT / "results/seqgraph_data/external_meta.csv")
        assert h[1:] == ["serovar", "mlst", "geo", "year"]
        self.meta_n_dong = len(rows)
        self.meta_n_co_nam = sum(1 for r in rows if r[4].strip() != "")
        meta = {r[0]: r for r in rows}
        assert len(meta) == len(rows), "khoa trung trong meta"
        self.serovar = np.array([meta[k][1] for k in self.khoa], dtype=object)
        self.mlst = np.array([meta[k][2] for k in self.khoa], dtype=object)
        self.geo = np.array([meta[k][3] if meta[k][3] != "" else "khong ghi" for k in self.khoa], dtype=object)
        self.nam = np.array([float(meta[k][4]) if meta[k][4].strip() != "" else np.nan for k in self.khoa])

    def cot(self, d):
        return self.thuoc.index(d)

    def luat(self, danh_muc, d):
        """Luat tra gene: co it nhat mot ho gene duoc liet cho thuoc d -> goi khang. Tra mang bool n."""
        cols = [self.ho.index(f) for f in danh_muc[d] if f in self.ho]
        if not cols:
            return np.zeros(len(self.khoa), bool)
        return self.X[:, cols].max(axis=1) > 0


def chia_trung_vi(D, n_min_nua=80, som_gom_trung_vi=True):
    """Chia tung serovar o trung vi nam cua chinh no. Tra dict serovar -> (moc, vi tri som, vi tri muon)."""
    out = {}
    for sv in sorted(set(D.serovar)):
        ix = np.where((D.serovar == sv) & ~np.isnan(D.nam))[0]
        if len(ix) < 2 * n_min_nua:
            continue
        med = float(np.median(D.nam[ix]))
        if som_gom_trung_vi:
            som = ix[D.nam[ix] <= med]
            muon = ix[D.nam[ix] > med]
        else:
            som = ix[D.nam[ix] < med]
            muon = ix[D.nam[ix] >= med]
        if min(len(som), len(muon)) >= n_min_nua:
            out[sv] = (med, som, muon)
    return out


def mo_hinh(phat, C=1.0):
    if phat == "L2":
        return LogisticRegression(penalty="l2", C=C, max_iter=3000, random_state=0)
    if phat == "L1":
        return LogisticRegression(penalty="l1", C=C, solver="liblinear", random_state=0)
    raise ValueError(phat)


def than_goc(y, p):
    """Nguong than theo dung cach cua ban goc: cat o moi tien to cua thu tu argsort, KHONG de y diem hoa."""
    o = np.argsort(-p)
    yy = y[o]
    tp = np.cumsum(yy)
    fp = np.cumsum(1 - yy)
    fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    k = int(np.argmax(f1))
    cat_giua_hoa = bool(k + 1 < len(p) and abs(p[o][k] - p[o][k + 1]) < 1e-9)
    return int(fn[k]), int(fp[k]), cat_giua_hoa


def than_co_hoa(y, p, nd=9):
    """Nguong than CO de y diem hoa: chi cat giua hai gia tri diem khac nhau (goi khang neu p >= v).

    Tra (FN, FP, nguong). Hoa F1 thi lay nguong cao nhat (it o goi khang nhat), giong argmax dau tien.
    """
    pr = np.round(p, nd)
    R = int(y.sum())
    best = None
    for v in np.unique(pr)[::-1]:
        call = pr >= v
        tp = int((call & (y == 1)).sum())
        fp = int((call & (y == 0)).sum())
        fn = R - tp
        f1 = 2 * tp / max(2 * tp + fp + fn, 1)
        if best is None or f1 > best[0] + 1e-12:
            best = (f1, fn, fp, float(v))
    return best[1], best[2], best[3]


def top_k(p, k):
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


def nhanh_ngau_nhien(D, ins, y_ins, phat, hat, C=1.0, n_cat=None, rng_cat=None):
    """5 lop trong chinh serovar, khong nhin nam. ins: vi tri (tang dan), y_ins: nhan 0/1.

    n_cat: neu co, cat tap huan luyen cua moi lop xuong con n_cat bo gen (nhanh cat co).
    """
    n = len(ins)
    pr = np.full(n, np.nan)
    perm = np.random.default_rng(hat).permutation(n)
    for f in range(5):
        tf = perm[f::5]
        rf = np.setdiff1d(np.arange(n), tf)
        if n_cat is not None and len(rf) > n_cat:
            rf = np.sort(rng_cat.choice(rf, size=n_cat, replace=False))
        if len(np.unique(y_ins[rf])) < 2:
            pr[tf] = y_ins[rf].mean()
            continue
        pr[tf] = mo_hinh(phat, C).fit(D.X[ins[rf]], y_ins[rf]).predict_proba(D.X[ins[tf]])[:, 1]
    return pr


def chay(D, halves, danh_muc, phat_list=("L2", "L1"), hat_nn=20261208, C=1.0, Y=None,
         n_min_r=10, giu_p=False):
    """Vong cham diem cua nguoi kiem toan. halves: dict ten -> (moc, vi tri som, vi tri muon).

    Dieu kien o: tap kiem co tu n_min_r ca khang va n_min_r ca nhay; tap huan co du hai lop va tu 50 bo gen.
    """
    Y = D.Y if Y is None else Y
    rows = []
    for phat in phat_list:
        for sv, (moc, som, muon) in halves.items():
            for chieu, tr_all, te_all in (("huan muon kiem som", muon, som),
                                          ("huan som kiem muon", som, muon)):
                for d in THUOC_CHINH:
                    j = D.cot(d)
                    te = te_all[~np.isnan(Y[te_all, j])]
                    tr = tr_all[~np.isnan(Y[tr_all, j])]
                    te = np.sort(te)
                    tr = np.sort(tr)
                    yte = Y[te, j].astype(int)
                    ytr = Y[tr, j].astype(int)
                    if yte.sum() < n_min_r or (1 - yte).sum() < n_min_r:
                        continue
                    if len(np.unique(ytr)) < 2 or len(tr) < 50:
                        rows.append(dict(phat=phat, serovar=sv, chieu=chieu, thuoc=d, bi_loai="tap huan mot lop hoac duoi 50",
                                         n=len(te), R=int(yte.sum()), n_tr=len(tr), R_tr=int(ytr.sum())))
                        continue
                    m = mo_hinh(phat, C).fit(D.X[tr], ytr)
                    p = m.predict_proba(D.X[te])[:, 1]
                    ins = np.sort(np.concatenate([te, tr]))
                    y_ins = Y[ins, j].astype(int)
                    pr = nhanh_ngau_nhien(D, ins, y_ins, phat, hat_nn, C)
                    vt = {g: k for k, g in enumerate(ins)}
                    pos = np.array([pr[vt[g]] for g in te])
                    r = D.luat(danh_muc, d)[te]
                    t = yte == 1
                    khop = top_k(p, int(r.sum()))
                    pv = top_k(p, int(round(t.mean() * len(te))))
                    fn_tv, fp_tv, hoa_v = than_goc(yte, p)
                    fn_tn, fp_tn, hoa_n = than_goc(yte, pos)
                    fn_hv, fp_hv, ng_v = than_co_hoa(yte, p)
                    fn_hn, fp_hn, ng_n = than_co_hoa(yte, pos)
                    row = dict(phat=phat, serovar=sv, chieu=chieu, thuoc=d, bi_loai="",
                               n=len(te), R=int(t.sum()), n_tr=len(tr), R_tr=int(ytr.sum()),
                               p_khang_kiem=float(t.mean()), p_khang_huan=float(ytr.mean()),
                               p_goi_vuot=float((p >= .5).mean()), n_goi_vuot=int((p >= .5).sum()),
                               p_max=float(p.max()),
                               FN_vuot=int((t & (p < .5)).sum()), FP_vuot=int(((~t) & (p >= .5)).sum()),
                               FN_nn=int((t & (pos < .5)).sum()), FP_nn=int(((~t) & (pos >= .5)).sum()),
                               FN_than_vuot=fn_tv, FN_than_nn=fn_tn,
                               FN_thanhoa_vuot=fn_hv, FN_thanhoa_nn=fn_hn,
                               FP_thanhoa_vuot=fp_hv, FP_thanhoa_nn=fp_hn,
                               cat_giua_hoa_vuot=hoa_v, cat_giua_hoa_nn=hoa_n,
                               n_gia_tri_p=int(len(np.unique(np.round(p, 9)))),
                               FN_luat=int((t & ~r).sum()), FP_luat=int(((~t) & r).sum()),
                               FN_khop=int((t & ~khop).sum()), FP_khop=int(((~t) & khop).sum()),
                               FN_pv=int((t & ~pv).sum()))
                    if giu_p:
                        row.update(_te=te, _p=p, _pos=pos, _yte=yte, _tr=tr)
                    rows.append(row)
    return rows


def gop(rows, phat, cot_fn, chieu=None, bo_serovar=()):
    """Cong o roi chia: tra (tong FN cua cot, tong R)."""
    s = [r for r in rows if r["phat"] == phat and r["bi_loai"] == "" and r["serovar"] not in bo_serovar
         and (chieu is None or r["chieu"] == chieu)]
    return sum(r[cot_fn] for r in s), sum(r["R"] for r in s), len(s)
