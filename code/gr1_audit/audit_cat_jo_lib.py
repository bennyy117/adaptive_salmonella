"""Thu vien dung chung cho cac script kiem toan cat_jo (phan 2 tro di).

Doc thang tep goc, KHONG import cat.py / common.py / cohort.py / canon.py cua du an.
"""
import re
import ast
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]


def original_catalog():
    """Doc FAM_DRUG tu VAN BAN cua canon.py (khong import)."""
    txt = (ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
    m = re.search(r"FAM_DRUG\s*=\s*(\{.*?\n\})", txt, flags=re.S)
    return ast.literal_eval(m.group(1))


ORIG = original_catalog()


def revised_fixed():
    c = {d: list(v) for d, v in ORIG.items()}
    c["AXO"].remove("blaHERA")
    c["CIP"].remove("gyrA")
    c["GEN"].remove("aph")
    c["GEN"].append("ant")
    return c


REV = revised_fixed()


class Ext:
    """Cohort ngoai: ma tran ho, nhan, nguon nhan, serovar; moi khoa la chuoi."""

    def __init__(self):
        uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
        self.fams = [c for c in uni.columns if c not in ("cohort", "key")]
        ext = uni[uni.cohort == "external"]
        assert ext.key.is_unique
        X = ext.set_index("key")[self.fams].astype(int)
        lab = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str)
        lab = lab.set_index(lab.columns[0])
        src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv", dtype=str)
        src = src.set_index(src.columns[0])
        meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
        meta = meta.set_index(meta.columns[0])
        assert lab.index.is_unique and src.index.is_unique and meta.index.is_unique
        keys = [k for k in X.index if k in lab.index and k in meta.index]
        self.keys = np.array(keys)
        self.X = X.loc[keys]
        self.XA = self.X.to_numpy()
        self.Y = lab.loc[keys, DRUGS].apply(pd.to_numeric)
        self.S = src.loc[keys, DRUGS].fillna("")
        self.sero = meta.loc[keys, "serovar"]
        self.year = pd.to_numeric(meta.loc[keys, "year"], errors="coerce")
        self.fidx = {f: i for i, f in enumerate(self.fams)}
        self.serovars = sorted(self.sero.unique())

    def carries(self, f):
        return self.XA[:, self.fidx[f]] == 1

    def calls(self, catalog, d):
        out = np.zeros(len(self.XA), bool)
        for f in catalog[d]:
            if f in self.fidx:
                out |= self.carries(f)
        return out

    def scan(self, rows, catalog):
        recs = []
        for d in DRUGS:
            y = self.Y[d].to_numpy()
            has = ~np.isnan(y) & rows
            listed = [f for f in catalog[d] if f in self.fidx]
            any_listed = np.zeros(len(y), bool)
            for f in listed:
                any_listed |= self.carries(f)
            bg = has & ~any_listed
            n_bg = int(bg.sum())
            p_bg = float(np.nansum(y[bg]) / n_bg) if n_bg else float("nan")
            for f in self.fams:
                other = np.zeros(len(y), bool)
                for g in listed:
                    if g != f:
                        other |= self.carries(g)
                solo = has & self.carries(f) & ~other
                n = int(solo.sum())
                k = int(np.nansum(y[solo])) if n else 0
                recs.append(dict(thuoc=d, ho=f, liet=f in catalog[d], n_don=n, R_don=k,
                                 p_don=(k / n if n else np.nan), n_nen=n_bg, p_nen=p_bg))
        return pd.DataFrame(recs)

    @staticmethod
    def flags(a, n_min=10, p_sai=0.25, p_thieu=0.75, p_nen=0.25):
        sai = a.liet & (a.n_don >= n_min) & (a.p_don <= p_sai)
        thieu = (~a.liet) & (a.n_don >= n_min) & (a.p_don >= p_thieu) & (a.p_nen < p_nen)
        return sai, thieu

    def derive(self, rows, catalog=None):
        """Danh muc sua suy tu cac dong `rows`."""
        catalog = ORIG if catalog is None else catalog
        a = self.scan(rows, catalog)
        sai, thieu = self.flags(a)
        c = {d: list(v) for d, v in catalog.items()}
        for _, r in a[sai].iterrows():
            c[r.thuoc].remove(r.ho)
        for _, r in a[thieu].iterrows():
            c[r.thuoc].append(r.ho)
        return c


# ----------------------------------------------------------------------------- AP tu viet
def _groups(y, s):
    order = np.argsort(-s, kind="mergesort")
    y = np.asarray(y)[order]
    s = np.asarray(s)[order]
    ends = np.r_[np.where(np.diff(s) != 0)[0], len(s) - 1]
    starts = np.r_[0, ends[:-1] + 1]
    return y, starts, ends


def ap_grouped(y, s):
    """AP kieu sklearn: moi nhom hoa diem la MOT nguong (tu viet, khong goi sklearn)."""
    y, starts, ends = _groups(y, s)
    P = y.sum()
    ctp = np.cumsum(y)[ends]
    prec = ctp / (ends + 1)
    rec = ctp / P
    return float(np.sum(np.diff(np.r_[0.0, rec]) * prec))


def ap_random_exact(y, s):
    """Ky vong CHINH XAC cua AP khi pha hoa ngau nhien deu trong tung nhom hoa (cong thuc dong)."""
    y, starts, ends = _groups(y, s)
    P = y.sum()
    tot = 0.0
    Tb = 0
    Nb = 0
    for a, b in zip(starts, ends):
        n = int(b - a + 1)
        t = int(y[a:b + 1].sum())
        if t > 0:
            k = np.arange(1, n + 1)
            eb = (k - 1) * (t - 1) / (n - 1) if n > 1 else np.zeros(1)
            tot += (t / n) * float(np.sum((Tb + 1 + eb) / (Nb + k)))
        Tb += t
        Nb += n
    return tot / P


def ap_random_mc(y, s, reps, rng):
    """AP pha hoa ngau nhien bang Monte Carlo voi hat rieng (de kiem cong thuc dong)."""
    y = np.asarray(y)
    out = []
    for _ in range(reps):
        perm = rng.permutation(len(y))
        yy = y[perm]
        ss = np.asarray(s)[perm]
        order = np.argsort(-ss, kind="mergesort")
        yo = yy[order]
        hits = np.where(yo == 1)[0]
        out.append(np.mean((np.arange(1, len(hits) + 1)) / (hits + 1)))
    return float(np.mean(out))


def boot_mean(v, n=20000, seed=1):
    v = np.asarray(v, float)
    g = np.random.default_rng(seed)
    d = g.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


def cluster_boot(v, cl, n=20000, seed=1):
    """Bootstrap theo cum (lay lai CUM, giu moi o cua cum)."""
    v = np.asarray(v, float)
    cl = np.asarray(cl)
    u = np.unique(cl)
    idx = {c: np.where(cl == c)[0] for c in u}
    g = np.random.default_rng(seed)
    out = np.empty(n)
    for i in range(n):
        pick = g.choice(u, size=len(u), replace=True)
        ii = np.concatenate([idx[c] for c in pick])
        out[i] = v[ii].mean()
    return float(v.mean()), float(np.quantile(out, .025)), float(np.quantile(out, .975))


# ----------------------------------------------------------------------------- allele
DROP = {"MISTRANSLATION", "HMM"}


def parse_alleles(cell):
    if not isinstance(cell, str) or cell in ("", "NULL"):
        return set()
    out = set()
    for t in cell.strip('"').split(","):
        t = t.strip()
        if not t:
            continue
        nm, _, suf = t.partition("=")
        if suf in DROP:
            continue
        out.add(nm)
    return out
