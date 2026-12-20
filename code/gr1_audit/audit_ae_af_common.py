"""Kiem toan doc lap dot AE va AF: phan dung chung (nap du lieu tho, cham diem tu viet).

KHONG import cat.py, common.py, cohort.py hay verify.py cua du an. Moi thu doc thang tu tep tho:
  - results/gr1_reannot_20261120/unified_family_amr.csv   (ma tran 30 ho gene, hai cohort)
  - results/gr1_reannot_20261120/unified_raw_calls.csv     (chuoi AMRFinder tho, de dem allele sul)
  - results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi(.csv, _source.csv)
  - results/seqgraph_data/external_meta.csv
  - data/gr1_gcn/source_samples.csv, SAMN2GCA.txt, accessory_original.npz
Danh muc goc duoc chep tay o day roi doi chieu voi canon.py bang cach phan tich cu phap tep (ast),
khong import.
"""
import ast
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
DRUGS10 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# danh muc GOC, chep tay tu de bai / canon.py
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
    "CIP": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "aph"],
}


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    pd.set_option("display.max_rows", 500)


def catalog_revised():
    """Danh muc SUA theo de bai: bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN."""
    c = {d: list(v) for d, v in CAT_GOC.items()}
    c["AXO"].remove("blaHERA")
    c["CIP"].remove("gyrA")
    c["GEN"].remove("aph")
    c["GEN"].append("ant")
    return c


def check_catalog_against_canon():
    """Doc FAM_DRUG trong canon.py bang ast (khong import) va so voi ban chep tay."""
    src = (ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    found = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "FAM_DRUG" for t in node.targets):
            found = ast.literal_eval(node.value)
    assert found is not None, "khong tim thay FAM_DRUG"
    same = all(sorted(found[d]) == sorted(CAT_GOC[d]) for d in DRUGS10) and set(found) == set(CAT_GOC)
    return same


# ----------------------------------------------------------------------------- nap du lieu
def load_external():
    """Tra ve X (30 ho, int), Y (10 thuoc, float co NaN), SRC (nguon nhan), serovar. Khoa la CHUOI."""
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    ext = uni[uni.cohort == "external"]
    assert ext.key.is_unique
    X = ext.set_index("key").drop(columns="cohort").astype(int)
    lab = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str)
    src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                      dtype=str)
    meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    meta = meta.rename(columns={meta.columns[0]: "genome_id"})
    for name, fr in (("lab", lab), ("src", src), ("meta", meta)):
        assert fr.genome_id.is_unique, name
    lab = lab.set_index("genome_id"); src = src.set_index("genome_id"); meta = meta.set_index("genome_id")
    keys = [k for k in X.index if (k in lab.index) and (k in meta.index)]
    X = X.loc[keys]
    Y = lab.loc[keys, DRUGS10].apply(pd.to_numeric)
    vals = set(np.unique(Y.to_numpy()[~np.isnan(Y.to_numpy())]))
    assert vals <= {0.0, 1.0}, vals
    S = src.reindex(keys)[DRUGS10]
    # nguon phai co dung o nhung o co nhan
    assert (S.notna().to_numpy() == Y.notna().to_numpy()).all()
    return X, Y, S, meta.serovar.loc[keys], meta.loc[keys]


def load_internal():
    """Tra ve dict: genomes (thu tu npz), year, Y (7 thuoc), Yraw (S/I/R), Xacc (uint8), genes, Xfam (30 ho)."""
    s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
    m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
    assert m.BioSample.is_unique and m.GenBank.is_unique
    s["gid"] = s["NCBI Accession Number"].map(dict(zip(m.BioSample, m.GenBank)))
    assert s.gid.notna().all() and s.gid.is_unique
    s["year"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
    z = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
    genomes = [str(g) for g in z["genomes"]]
    assert len(set(genomes)) == len(genomes) == 1167 and set(genomes) == set(s.gid)
    s = s.set_index("gid").loc[genomes]
    Yraw = pd.DataFrame({d: s[f"{d} Concl"] for d in PRIMARY})
    assert set(np.unique(Yraw.to_numpy())) <= {"S", "I", "R"}
    Y = Yraw.replace({"R": 1.0, "S": 0.0, "I": np.nan}).astype(float)
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    it = uni[uni.cohort == "internal"]
    assert it.key.is_unique and set(it.key) == set(genomes)
    Xfam = it.set_index("key").drop(columns="cohort").astype(int).loc[genomes]
    return dict(genomes=genomes, year=s.year.to_numpy(), Y=Y, Yraw=Yraw, Xacc=z["X"],
                genes=np.array(z["genes"]), Xfam=Xfam, s=s)


def rule_calls(Xfam, cat, d):
    cols = [f for f in cat[d] if f in Xfam.columns]
    if not cols:
        return np.zeros(len(Xfam), bool)
    return Xfam[cols].to_numpy().sum(axis=1) > 0


# ----------------------------------------------------------------------------- cham diem tu viet
def ap_grouped(y, s):
    """AP voi diem hoa gop thanh mot nguong (quy uoc cua sklearn), tu viet."""
    y = np.asarray(y, int); s = np.asarray(s, float)
    R = y.sum()
    ap, tp, n, r_prev = 0.0, 0, 0, 0.0
    for v in np.sort(np.unique(s))[::-1]:
        m = s == v
        tp += int(y[m].sum()); n += int(m.sum())
        rec = tp / R
        ap += (rec - r_prev) * (tp / n)
        r_prev = rec
    return ap


def ap_expected(y, s):
    """Ky vong CHINH XAC cua AP khi pha hoa ngau nhien deu trong moi nhom diem bang nhau.

    Nhom co p duong, q am, dung sau a duong va b am. O vi tri j trong nhom (1..m, m=p+q):
    P(vi tri j la duong) = p/m; biet vay thi so duong truoc no trong nhom ky vong (j-1)(p-1)/(m-1).
    """
    y = np.asarray(y, int); s = np.asarray(s, float)
    R = y.sum()
    tot, a, n0 = 0.0, 0, 0
    for v in np.sort(np.unique(s))[::-1]:
        m_ = s == v
        p = int(y[m_].sum()); m = int(m_.sum())
        if p > 0:
            j = np.arange(1, m + 1)
            inner = (j - 1) * (p - 1) / (m - 1) if m > 1 else np.zeros(1)
            tot += (p / m) * np.sum((a + 1 + inner) / (n0 + j))
        a += p; n0 += m
    return tot / R


def auc_mw(y, s):
    """AUC Mann-Whitney, hoa tinh nua diem. Tu viet."""
    y = np.asarray(y, int); s = np.asarray(s, float)
    pos = s[y == 1]; neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return (gt + 0.5 * eq) / (len(pos) * len(neg))


def wilson(k, n, z=1.959964):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    mid = p + z * z / (2 * n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((mid - half) / den, (mid + half) / den)


def topk_stable(p, k):
    """Mat na k diem cao nhat, pha hoa theo thu tu dong (stable)."""
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-np.asarray(p), kind="stable")[:min(k, len(p))]] = True
    return out


def fn_tie_range(p, t, k):
    """So bo sot khi goi k diem cao nhat: (it nhat, ky vong, nhieu nhat, so diem hoa o bien, so can lay o bien)."""
    p = np.asarray(p, float); t = np.asarray(t, bool)
    R = int(t.sum())
    if k <= 0:
        return R, float(R), R, 0, 0
    if k >= len(p):
        return 0, 0.0, 0, 0, 0
    vk = np.sort(p)[::-1][k - 1]
    above = p > vk; tie = p == vk
    need = k - int(above.sum())
    tp_above = int((t & above).sum())
    b = int(tie.sum()); tpos = int((t & tie).sum())
    best = min(need, tpos); worst = max(0, need - (b - tpos))
    exp = need * tpos / b
    return R - tp_above - best, R - tp_above - exp, R - tp_above - worst, b, need
