"""Kiem toan doc lap, ho AI va AJ (khoa ai_aj). Phan dung chung.

Duong di DOC LAP: nap thang cac tep tho (source_samples.csv, SAMN2GCA.txt, accessory_original.npz,
unified_family_amr.csv, external_labels_*.csv, external_meta.csv), KHONG di qua cat.py, common.py
hay cohort.py cua du an. Danh muc sua duoc go tay theo mo ta cua de bai (bo blaHERA khoi AXO, bo
gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN). Cac thuoc do (AP, AUC, precision o recall) duoc
viet lai bang tay, khong goi sklearn.metrics.

Tep nay chi DOC du lieu, khong ghi gi vao cac thu muc cua du an.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
ERA = ROOT / "results/gr1_era_20261208"
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# Danh muc GOC, go tay tu code/seqgraph_pipeline/canon.py (chi bay thuoc chinh la dung o day)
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
# Danh muc SUA theo mo ta: voi bay thuoc chinh chi co AXO doi (bo blaHERA)
CAT_SUA = {d: [f for f in v if not (d == "AXO" and f == "blaHERA")] for d, v in CAT_GOC.items()}


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    pd.set_option("display.max_rows", 400)


# ----------------------------------------------------------------------------- noi bo
def nap_noi_bo():
    """Tra (bang mau theo thu tu ma tran accessory, ma tran accessory, nhan 7 thuoc, ma tran ho)."""
    s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
    khoa = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
    assert khoa.BioSample.is_unique and khoa.GenBank.is_unique
    s = s.merge(khoa, left_on="NCBI Accession Number", right_on="BioSample", how="left",
                validate="one_to_one")
    assert s.GenBank.notna().all() and s.GenBank.is_unique
    z = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
    genomes = [str(g) for g in z["genomes"]]
    assert len(set(genomes)) == len(genomes) == len(s) == 1167
    assert set(genomes) == set(s.GenBank)
    s = s.set_index("GenBank").loc[genomes]          # dung thu tu hang cua ma tran accessory
    X = np.asarray(z["X"])
    assert X.shape[0] == len(s)
    nam = s["Data Year"].str.replace("*", "", regex=False).astype(int).to_numpy()
    # nhan: R = 1, S = 0, I hoac trong = NaN
    Y = pd.DataFrame(index=s.index, columns=PRIMARY, dtype=float)
    for d in PRIMARY:
        c = s[f"{d} Concl"]
        assert set(c.dropna().unique()) <= {"R", "S", "I"}, c.unique()
        Y[d] = np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))
    u = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    ui = u[u.cohort == "internal"].drop(columns="cohort").set_index("key")
    assert ui.index.is_unique and set(ui.index) == set(genomes)
    F = ui.loc[genomes].apply(pd.to_numeric).astype(int)
    assert F.notna().all().all()
    return s, X, nam, Y, F


def dai(X, lo=0.01, hi=0.99):
    """Cot co tan suat trong [lo, hi] tinh tren toan bo 1.167 bo gen."""
    f = X.mean(axis=0)
    return np.where((f >= lo) & (f <= hi))[0]


def luat(F, cat, d):
    """Luat tra gene: co bat ky ho nao trong danh muc cua thuoc d thi goi khang."""
    cols = [f for f in cat[d] if f in F.columns]
    if not cols:
        return np.zeros(len(F), bool)
    return F[cols].to_numpy().sum(axis=1) > 0


# ----------------------------------------------------------------------------- ngoai
def nap_ngoai():
    """Tra (ma tran ho, nhan, nguon nhan, serovar, nam) cua cohort ngoai, khoa la CHUOI."""
    u = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    ue = u[u.cohort == "external"].drop(columns="cohort").set_index("key")
    assert ue.index.is_unique
    F = ue.apply(pd.to_numeric).astype(int)
    lab = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv",
                      dtype=str)
    lab = lab.set_index(lab.columns[0])
    assert lab.index.is_unique
    Y = lab.apply(pd.to_numeric, errors="coerce")
    src = pd.read_csv(ROOT / "results/gr1_residual_20261206/"
                      "external_labels_lab_plus_mic_clsi_source.csv", dtype=str)
    src = src.set_index(src.columns[0])
    meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    meta = meta.set_index(meta.columns[0])
    assert meta.index.is_unique
    chung = [k for k in F.index if k in set(Y.index) and k in set(meta.index)]
    F = F.loc[chung]; Y = Y.loc[chung, :]; meta = meta.loc[chung]
    src = src.reindex(chung)
    nam = pd.to_numeric(meta.year, errors="coerce")
    return F, Y, src, meta.serovar, nam


# ----------------------------------------------------------------------------- thuoc do viet tay
def duong_pr(y, p):
    """Duong precision recall, moi nguong la mot gia tri diem khac nhau (hoa gop chung).

    Tra (precision, recall) theo nguong giam dan, KHONG them diem (recall 0, precision 1).
    """
    y = np.asarray(y).astype(int); p = np.asarray(p, float)
    o = np.argsort(-p, kind="mergesort")
    ys, ps = y[o], p[o]
    cuoi = np.r_[np.where(np.diff(ps) != 0)[0], len(ps) - 1]     # vi tri cuoi cua moi nhom hoa
    tp = np.cumsum(ys)[cuoi]
    n_goi = cuoi + 1
    return tp / n_goi, tp / ys.sum()


def ap_tay(y, p):
    """AP = tong (R_k - R_{k-1}) * P_k tren cac nguong khac nhau."""
    pr, rc = duong_pr(y, p)
    return float(np.sum(np.diff(np.r_[0.0, rc]) * pr))


def auc_tay(y, p):
    """AUC = xac suat mot ca khang duoc diem cao hon mot ca nhay, hoa tinh mot nua."""
    y = np.asarray(y).astype(bool); p = np.asarray(p, float)
    r = pd.Series(p).rank(method="average").to_numpy()
    n1 = int(y.sum()); n0 = int((~y).sum())
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def pr_tai(y, p, r_min):
    """Do chinh xac cao nhat dat duoc tai recall tu r_min tro len (dinh nghia chot truoc)."""
    pr, rc = duong_pr(y, p)
    m = rc >= r_min
    return float(pr[m].max()) if m.any() else np.nan


def ap_theo_dai(y, p, moc):
    """Tach AP thanh phan dong gop cua tung dai recall (moc la cac bien, vi du 0, .5, .7, ... 1).

    AP = tich phan bac thang cua precision theo recall; phan cua dai (a, b] la tong cac buoc
    (R_k - R_{k-1}) * P_k cat theo doan recall roi vao (a, b]. Tong cac dai = AP.
    """
    pr, rc = duong_pr(y, p)
    truoc = np.r_[0.0, rc[:-1]]
    out = []
    for a, b in zip(moc[:-1], moc[1:]):
        doan = np.clip(np.minimum(rc, b) - np.maximum(truoc, a), 0, None)
        out.append(float(np.sum(doan * pr)))
    return out


def fn_ngan_sach(t, p, k):
    """So o khang bi bo sot khi goi khang dung k o diem cao nhat.

    Tra (xau nhat, tot nhat, ky vong) theo cach pha hoa o bien ngan sach: ky vong la pha hoa
    ngau nhien deu trong nhom hoa nam vat qua bien.
    """
    t = np.asarray(t).astype(bool); p = np.asarray(p, float)
    R = int(t.sum())
    if k <= 0:
        return R, R, float(R)
    if k >= len(p):
        return 0, 0, 0.0
    o = np.argsort(-p, kind="mergesort")
    nguong = p[o][k - 1]
    tren = p > nguong; bang = p == nguong
    con = k - int(tren.sum())                 # so cho con lai cho nhom hoa
    tp_chac = int((t & tren).sum())
    r_hoa = int((t & bang).sum()); n_hoa = int(bang.sum())
    tot = tp_chac + min(con, r_hoa)
    xau = tp_chac + max(0, con - (n_hoa - r_hoa))
    kv = tp_chac + con * r_hoa / n_hoa
    return R - xau, R - tot, R - kv


def top_k_goc(p, k):
    """Chep dung cach pha hoa cua ban goc (argsort mac dinh) de so tung con so."""
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


def spearman_tay(a, b):
    """Spearman = Pearson tren hang trung binh (xu ly hoa)."""
    ra = pd.Series(np.asarray(a, float)).rank(method="average").to_numpy()
    rb = pd.Series(np.asarray(b, float)).rank(method="average").to_numpy()
    ra = ra - ra.mean(); rb = rb - rb.mean()
    den = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / den) if den > 0 else np.nan
