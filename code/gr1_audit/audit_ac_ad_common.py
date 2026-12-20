"""Kiem toan doc lap, ho ac_ad (dot AC va AD). Phan dung chung.

Khong goi cat.py, common.py hay cohort.py cua du an: doc thang cac tep goc, tu viet vong cham.
Chi DOC du lieu, khong ghi gi ngoai code/gr1_audit/ va results/gr1_audit_20261208/.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ERA = ROOT / "results/gr1_era_20261208"
OUT = ROOT / "results/gr1_audit_20261208"
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
GCN_DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]

# Danh muc GOC chep tay tu code/seqgraph_pipeline/canon.py (FAM_DRUG), bay thuoc chinh.
CAT_GOC = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM",
            "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
# Danh muc SUA theo de bai: bo blaHERA khoi AXO (ba sua con lai nam o CIP va GEN, ngoai bay thuoc).
CAT_SUA = {d: [f for f in v if not (d == "AXO" and f == "blaHERA")] for d, v in CAT_GOC.items()}


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    pd.set_option("display.max_rows", 500)


def nap_noi_bo():
    """Tra (bang mau theo thu tu ma tran accessory, ma tran dai 1..99%, id bo gen).

    Bang mau co cot year va cot <THUOC>_c (S/I/R nguyen ban)."""
    s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
    assert len(s) == 1167 and s["NCBI Accession Number"].is_unique
    m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
    assert m.BioSample.is_unique and m.GenBank.is_unique
    s["gid"] = s["NCBI Accession Number"].map(dict(zip(m.BioSample, m.GenBank)))
    assert s.gid.notna().all() and s.gid.is_unique
    s["year"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
    z = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
    ids = np.array([str(g) for g in z["genomes"]])
    assert len(set(ids)) == 1167 and set(ids) == set(s.gid)
    s = s.set_index("gid").loc[ids]
    X = z["X"]
    assert X.shape[0] == 1167 and set(np.unique(X)) <= {0, 1}
    f = X.mean(axis=0)
    M = X[:, (f >= 0.01) & (f <= 0.99)]
    for d in PRIMARY:
        s[d + "_c"] = s[d + " Concl"]
        assert s[d + "_c"].isin(["S", "I", "R"]).all()
    return s, M, ids


def nhan_R_S(s, d):
    """Nhan nhu cac dot khac: R = 1, S = 0, I = bo (ok = False)."""
    c = s[d + "_c"].to_numpy()
    ok = (c == "R") | (c == "S")
    return ok, (c == "R").astype(int)


def nap_ho_gene(ids):
    """30 cot ho gene cua cohort noi bo, xep theo ids."""
    u = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    u = u[u.cohort == "internal"].drop(columns="cohort")
    assert u.key.is_unique
    u = u.set_index("key")
    assert set(ids) <= set(u.index), "thieu bo gen trong bang ho gene"
    F = u.loc[list(ids)].apply(pd.to_numeric)
    assert F.notna().all().all() and set(np.unique(F.to_numpy())) <= {0, 1}
    return F.astype(int)


def luat(F, cat, d):
    """Luat tra gene: co it nhat mot ho gene liet cho thuoc d -> goi khang."""
    co = [f for f in cat[d] if f in F.columns]
    out = np.zeros(len(F), dtype=bool)
    for f in co:
        out |= F[f].to_numpy() > 0
    return out


# ---------------------------------------------------------------- cham

def nguong_than(y, p, chon="cao"):
    """Nguong than CO xu ly hoa: chi xet cac diem cat thuc hien duoc (goi khang neu p >= v).

    chon = 'cao': neu nhieu nguong cung F1 cao nhat thi lay nguong cao nhat (it o goi nhat),
                  giong argmax dau tien cua ban goc;
    chon = 'thap': lay nguong thap nhat (it bo sot nhat).
    Tra (FN, FP, nguong, F1)."""
    y = np.asarray(y).astype(int); p = np.asarray(p, dtype=float)
    R = int(y.sum())
    best = None
    for v in np.unique(p)[::-1]:
        goi = p >= v
        tp = int((goi & (y == 1)).sum()); fp = int((goi & (y == 0)).sum()); fn = R - tp
        f1 = 2 * tp / max(2 * tp + fp + fn, 1)
        if best is None or f1 > best[3] or (chon == "thap" and f1 == best[3]):
            best = (fn, fp, float(v), f1)
    return best


def nguong_than_vitri(y, p):
    """Ban theo VI TRI nhu part_ac.py (cat giua nhom hoa cung duoc), viet lai bang vong lap.

    Dung de tim cho hai duong tach nhau, khong phai duong chinh cua toi."""
    y = np.asarray(y).astype(int); p = np.asarray(p, dtype=float)
    o = np.argsort(-p)
    R = int(y.sum()); tp = fp = 0
    best = None
    for k in o:
        if y[k] == 1:
            tp += 1
        else:
            fp += 1
        fn = R - tp
        f1 = 2 * tp / max(2 * tp + fp + fn, 1)
        if best is None or f1 > best[3]:
            best = (fn, fp, float(p[k]), f1)
    return best


def ap_tu_viet(y, p):
    """AP = tong (recall_k - recall_{k-1}) * precision_k tren cac nguong phan biet, giam dan."""
    y = np.asarray(y).astype(int); p = np.asarray(p, dtype=float)
    R = int(y.sum())
    if R == 0:
        return np.nan
    ap = 0.0; rec_truoc = 0.0
    for v in np.unique(p)[::-1]:
        goi = p >= v
        tp = int((goi & (y == 1)).sum())
        ap += (tp / R - rec_truoc) * tp / int(goi.sum())
        rec_truoc = tp / R
    return ap


def auc_tu_viet(y, p):
    """Dien tich ROC bang hang trung binh (Mann Whitney), co xu ly hoa."""
    from scipy.stats import rankdata
    y = np.asarray(y).astype(int); r = rankdata(p)
    n1 = int(y.sum()); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
