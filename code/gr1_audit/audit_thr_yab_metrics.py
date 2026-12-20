"""Kiem toan thr_yab: thuoc do va tim nguong TU VIET (khong goi sklearn.metrics de cham diem).

- ap_own      : average precision, gop cac diem hoa thanh mot nguong (cung dinh nghia voi sklearn).
- auc_own     : dien tich ROC qua thong ke Mann Whitney voi hang trung binh (midrank).
- cut_table   : moi diem cat THUC HIEN DUOC "goi khang neu diem >= t", t la mot gia tri diem phan biet.
- oracle_f1   : nguong than theo F1, chi cat tai gia tri diem phan biet; tra ve ca tap diem cat dong hang.
- topk_calls  : goi khang k diem cao nhat (cat theo ngan sach); bao so diem hoa tai ranh gioi.
- em_prior_own: hieu chinh tien nghiem Saerens Latinne Decaestecker, viet lai.
"""
import numpy as np
from scipy.stats import rankdata


def ap_own(y, p):
    y = np.asarray(y, int); p = np.asarray(p, float)
    o = np.argsort(-p, kind="mergesort")
    ys = y[o]; ps = p[o]
    tp = np.cumsum(ys); fp = np.cumsum(1 - ys)
    last = np.r_[ps[1:] != ps[:-1], True]
    tpk = tp[last].astype(float); fpk = fp[last].astype(float)
    prec = tpk / (tpk + fpk)
    rec = tpk / ys.sum()
    return float(np.sum(np.diff(np.r_[0.0, rec]) * prec))


def auc_own(y, p):
    y = np.asarray(y, int); p = np.asarray(p, float)
    r = rankdata(p)
    n1 = int(y.sum()); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def cut_table(y, p):
    """Tra ve (t, TP, FP, FN) cho moi nguong t la gia tri diem phan biet, giam dan.
    Dong dau la nguong cao nhat. Them mot dong 'khong goi ai' (t = +inf) o dau."""
    y = np.asarray(y, int); p = np.asarray(p, float)
    o = np.argsort(-p, kind="mergesort")
    ys = y[o]; ps = p[o]
    tp = np.cumsum(ys); fp = np.cumsum(1 - ys)
    last = np.r_[ps[1:] != ps[:-1], True]
    t = np.r_[np.inf, ps[last]]
    TP = np.r_[0, tp[last]]; FP = np.r_[0, fp[last]]
    FN = int(ys.sum()) - TP
    return t, TP, FP, FN


def oracle_f1(y, p):
    """Nguong than theo F1 tren diem cat thuc hien duoc.
    Tra ve dict: f1, FN_first/FP_first (nguong CAO nhat trong nhom dong hang, giong argmax cua ban goc),
    FN_min/FN_max trong nhom dong hang, thr_first."""
    t, TP, FP, FN = cut_table(y, p)
    den = 2 * TP + FP + FN
    f1 = np.where(den > 0, 2 * TP / np.maximum(den, 1), 0.0)
    best = f1.max()
    sel = np.where(np.abs(f1 - best) <= 1e-12)[0]
    k = sel[0]
    return dict(f1=float(best), FN_first=int(FN[k]), FP_first=int(FP[k]), thr_first=float(t[k]),
                FN_min=int(FN[sel].min()), FN_max=int(FN[sel].max()), n_tie=int(len(sel)))


def oracle_f1_naive(y, p):
    """Ban goc (part_y.best_f1): cat tai MOI vi tri sau khi sap xep, khong gop diem hoa."""
    y = np.asarray(y, int); p = np.asarray(p, float)
    o = np.argsort(-p); yy = y[o]
    tp = np.cumsum(yy); fp = np.cumsum(1 - yy); fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    k = int(np.argmax(f1))
    return float(f1[k]), int(fn[k]), int(fp[k])


def counts_at(y, p, thr):
    y = np.asarray(y, int); p = np.asarray(p, float)
    call = p >= thr
    return int(((y == 1) & ~call).sum()), int(((y == 0) & call).sum())   # FN, FP


def topk_calls(y, p, k):
    """Goi khang dung k diem cao nhat. Neu ranh gioi roi vao nhom diem hoa thi bao so diem hoa bi tach.
    Tra ve FN, FP, nguong (diem thap nhat duoc goi), so_hoa_bi_tach."""
    y = np.asarray(y, int); p = np.asarray(p, float)
    k = int(max(0, min(len(p), k)))
    if k == 0:
        return int(y.sum()), 0, np.inf, 0
    o = np.argsort(-p, kind="mergesort")
    call = np.zeros(len(p), bool); call[o[:k]] = True
    thr = p[o[k - 1]]
    split = int(((p == thr) & ~call).sum())
    return int(((y == 1) & ~call).sum()), int(((y == 0) & call).sum()), float(thr), split


def match_fp(y, p, fp_target):
    """Diem cat thuc hien duoc co FP lon nhat ma van <= fp_target (lo) va diem cat co FP nho nhat >= fp_target (hi).
    Tra ve (FN_lo, FP_lo, FN_hi, FP_hi)."""
    t, TP, FP, FN = cut_table(y, p)
    lo = np.where(FP <= fp_target)[0]
    hi = np.where(FP >= fp_target)[0]
    klo = lo[np.argmax(FP[lo] * 10_000 + TP[lo])]          # FP lon nhat <= dich, uu tien TP lon
    khi = hi[np.argmin(FP[hi] * 10_000 - TP[hi])] if len(hi) else klo
    return int(FN[klo]), int(FP[klo]), int(FN[khi]), int(FP[khi])


def em_prior_own(p0, pi0, init=None, iters=100_000, tol=1e-13):
    """EM cua Saerens, Latinne, Decaestecker (2002). Chi dung diem p0 va ti le huan luyen pi0.
    Tra ve (posterior da chinh, pi uoc luong, so vong)."""
    p0 = np.asarray(p0, float)
    pi = float(p0.mean()) if init is None else float(init)
    it = 0
    for it in range(1, iters + 1):
        a = (pi / pi0) * p0
        b = ((1.0 - pi) / (1.0 - pi0)) * (1.0 - p0)
        q = a / (a + b)
        new = float(q.mean())
        if abs(new - pi) < tol:
            pi = new
            break
        pi = new
    a = (pi / pi0) * p0
    b = ((1.0 - pi) / (1.0 - pi0)) * (1.0 - p0)
    return a / (a + b), pi, it


def rescale_prior(p0, pi0, pi1):
    a = (pi1 / pi0) * p0
    b = ((1.0 - pi1) / (1.0 - pi0)) * (1.0 - p0)
    return a / (a + b)


def jaccard_matrix(B):
    """Khoang cach Jaccard giua cac hang nhi phan, tinh bang tich ma tran. 0/0 -> 0."""
    Bf = np.asarray(B, np.float64)
    inter = Bf @ Bf.T
    r = Bf.sum(axis=1)
    union = r[:, None] + r[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        D = 1.0 - inter / union
    D[union == 0] = 0.0
    return D


def cosine_matrix(B):
    """Khoang cach cosine; hang toan 0 -> khoang cach 1 toi moi hang (quy uoc cua sklearn)."""
    Bf = np.asarray(B, np.float64)
    inter = Bf @ Bf.T
    r = np.sqrt(Bf.sum(axis=1))
    den = r[:, None] * r[None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        S = inter / den
    S[den == 0] = 0.0
    return 1.0 - S


if __name__ == "__main__":
    # tu kiem: so voi sklearn tren du lieu ngau nhien co diem hoa
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    from sklearn.metrics import average_precision_score, roc_auc_score, pairwise_distances
    g = np.random.default_rng(1)
    worst = 0.0
    for _ in range(300):
        n = int(g.integers(20, 400))
        y = (g.random(n) < 0.2).astype(int)
        if y.sum() in (0, n):
            continue
        p = np.round(g.random(n) * 0.6 + 0.3 * y, int(g.integers(1, 4)))   # nhieu diem hoa
        worst = max(worst, abs(ap_own(y, p) - average_precision_score(y, p)),
                    abs(auc_own(y, p) - roc_auc_score(y, p)))
    print("sai lech lon nhat AP/AUC tu viet so voi sklearn (300 bo ngau nhien co hoa):", worst)
    B = g.random((60, 40)) < 0.3
    B[0] = False; B[1] = False
    dj = np.abs(jaccard_matrix(B) - pairwise_distances(B, metric="jaccard")).max()
    dc = np.abs(cosine_matrix(B) - pairwise_distances(B.astype(float), metric="cosine"))
    np.fill_diagonal(dc, 0)
    print("sai lech lon nhat Jaccard tu viet so voi sklearn:", dj, "| cosine (ngoai duong cheo):", dc.max())
    # oracle co hoa: ban tu viet khong duoc tach nhom hoa
    y = np.array([1, 0, 1, 0, 0]); p = np.array([.9, .9, .9, .1, .1])
    print("oracle co hoa:", oracle_f1(y, p), "| ban goc:", oracle_f1_naive(y, p))
