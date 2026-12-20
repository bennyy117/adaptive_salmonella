"""Thu vien dung chung cho nhom kiem toan docs_b (deck 61, 62, 63 va ban chi muc DEM_20261208_VI.md).

Khong goi ham nao cua du an (cat.py, common.py, cohort.py, verify.py). Moi thu o day tu doc tep tho:
  - tep build_deck*.py duoc doc bang ast (khong chay), de lay nguyen van tung slide;
  - console va CSV duoc doc bang regex va pandas;
  - du lieu tho (source_samples.csv, unified_family_amr.csv, nhan ngoai, accessory npz) duoc nap
    bang ham rieng viet lai tu dau.
"""
import ast
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CODE_ERA = ROOT / "code/gr1_era"
CAT = ROOT / "results/gr1_catalog_20261208"
ERA = ROOT / "results/gr1_era_20261208"
OUT = ROOT / "results/gr1_audit_20261208"
DEM = ROOT / "results/DEM_20261208_VI.md"

PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
DRUGS10 = PRIMARY + ["CIP", "NAL", "GEN"]


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    pd.set_option("display.max_rows", 500)


# ------------------------------------------------------------------ doc tep build_deck bang ast
def _strings_in(node):
    """Moi hang chuoi trong mot nut ast, theo thu tu xuat hien trong ma nguon."""
    out = []
    for n in ast.walk(node):
        if isinstance(n, ast.Constant) and isinstance(n.value, str):
            out.append((n.lineno, n.col_offset, n.value))
    out.sort()
    return [(ln, v) for ln, _, v in out]


def read_deck(deck, lang):
    """Tra ve danh sach slide theo dung thu tu ORDER.

    Moi slide: dict(so, ham, dong, chuoi) voi chuoi la danh sach (so dong, noi dung).
    Chuoi docstring cua ham (neu co) bi loai.
    """
    path = CODE_ERA / f"build_deck{deck}_{lang}.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    funcs = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    order = None
    for n in tree.body:
        if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "ORDER" for t in n.targets):
            order = [e.id for e in n.value.elts]
    assert order, f"khong thay ORDER trong {path}"
    slides = []
    for i, name in enumerate(order, start=1):
        fn = funcs[name]
        doc = ast.get_docstring(fn, clean=False)
        strs = [(ln, v) for ln, v in _strings_in(fn) if v != doc]
        slides.append(dict(so=i, ham=name, dong=fn.lineno, chuoi=strs, tep=path.name))
    return slides


# ------------------------------------------------------------------ tach con so
# Khong lay chu so dinh lien voi chu cai (AC5, G3, L1, P5, 30x ...), tru khi la so dung rieng.
_NUM_EN = re.compile(r"(?<![A-Za-z0-9_.,])(\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?)(?![A-Za-z0-9_]|[.,]\d)")
_NUM_VI = re.compile(r"(?<![A-Za-zÀ-ỹ0-9_.,])(\d{1,3}(?:\.\d{3})+(?:,\d+)?|\d+(?:,\d+)?)(?![A-Za-zÀ-ỹ0-9_]|[.,]\d)")


def nums(text, lang):
    """Tra ve danh sach chuoi so da chuan hoa ve kieu Anh (dau cham thap phan, khong dau ngan)."""
    out = []
    if lang == "en":
        for m in _NUM_EN.finditer(text):
            out.append(m.group(1).replace(",", ""))
    else:
        for m in _NUM_VI.finditer(text):
            t = m.group(1)
            t = t.replace(".", "").replace(",", ".")
            out.append(t)
    return out


def canon_num(t):
    """Chuan hoa de so sanh hai ngon ngu: bo so khong thua o dau, giu nguyen so chu so thap phan."""
    if "." in t:
        a, b = t.split(".")
        return f"{int(a)}.{b}"
    return str(int(t))


# ------------------------------------------------------------------ console
_cache = {}


def con(path):
    path = Path(path)
    if path not in _cache:
        _cache[path] = path.read_text(encoding="utf-8", errors="replace")
    return _cache[path]


def rx(path, pattern, group=1, cast=float, flags=0):
    """Nhom thu `group` cua lan khop dau tien. Bao loi ro neu khong khop."""
    m = re.search(pattern, con(path), flags)
    if not m:
        raise LookupError(f"khong khop {pattern!r} trong {Path(path).name}")
    v = m.group(group)
    return cast(v) if cast else v


def line_of(path, pattern, flags=0):
    """So dong (tu 1) cua dong dau tien khop pattern."""
    for i, ln in enumerate(con(path).splitlines(), start=1):
        if re.search(pattern, ln, flags):
            return i
    return None


def toks(path, pattern, flags=0):
    """Cac truong cach nhau bang khoang trang cua dong dau tien khop pattern."""
    for ln in con(path).splitlines():
        if re.search(pattern, ln, flags):
            return ln.split()
    raise LookupError(f"khong thay dong khop {pattern!r} trong {Path(path).name}")


def ndec(tok):
    return len(tok.split(".")[1]) if "." in tok else 0


def match_written(written, value, scale=1.0, how="round"):
    """So da viet (chuoi kieu Anh) co bang gia tri nguon sau khi lam tron ve dung so chu so da viet khong.

    how = 'round' (lam tron thuong), 'abs' (so sanh tri tuyet doi, cho cau viet 'am 0,0010').
    Tra ve (dung/sai, gia tri nguon da lam tron).
    """
    d = ndec(written)
    v = value * scale
    if how == "abs":
        v = abs(v)
    r = round(v + 0.0, d)
    w = float(written)
    ok = abs(r - w) < 0.5 * 10 ** (-d) * 1e-6 + 1e-12
    return ok, r


# ------------------------------------------------------------------ du lieu tho, nap doc lap
def load_internal_raw():
    """Bang NARMS noi bo, chi so la ma GenBank (khoa bo gen), dung thu tu ma tran accessory.

    Tra ve s (DataFrame), Xacc (ndarray), genes (ndarray), fam (DataFrame 30 cot ho gene).
    Nhan R/S/I giu nguyen trong cot '<THUOC> Concl'.
    """
    s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
    m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
    mp = dict(zip(m["BioSample"], m["GenBank"]))
    s["gid"] = s["NCBI Accession Number"].map(mp)
    assert s.gid.notna().all(), "co BioSample khong co ma GenBank"
    assert s.gid.is_unique, "ma GenBank bi trung"
    s["nam"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
    z = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
    genomes = [str(g) for g in z["genomes"]]
    assert len(genomes) == len(set(genomes)) == len(s), (len(genomes), len(s))
    assert set(genomes) == set(s.gid)
    s = s.set_index("gid").loc[genomes]
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    fam = uni[uni.cohort == "internal"].drop(columns="cohort").set_index("key").apply(pd.to_numeric)
    assert fam.index.is_unique
    assert set(fam.index) == set(genomes), "ma tran ho gene noi bo khong trung khoa voi accessory"
    fam = fam.loc[genomes]
    return s, np.asarray(z["X"]), np.asarray(z["genes"]), fam


def internal_labels(s):
    """Nhan nhi phan 7 thuoc chinh tu cot Concl: R=1, S=0, I va trong = NaN.
    CIP, NAL, GEN tu token cua cot Resistance Pattern."""
    Y = pd.DataFrame(index=s.index, dtype=float)
    for d in PRIMARY:
        c = s[f"{d} Concl"]
        Y[d] = np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))
    pat = s["Resistance Pattern"].fillna("")

    def tokset(x):
        return set() if x.startswith("No ") else set(re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x))
    T = pat.map(tokset)
    for d, t in (("CIP", "Cip"), ("NAL", "Nal"), ("GEN", "Gen")):
        Y[d] = T.map(lambda v, t=t: float(t in v)).values
    return Y, T


def load_external_raw():
    """Ma tran 30 ho gene ngoai, nhan, nguon nhan, meta. Giao cua bon tep, giu thu tu cua ma tran ho."""
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    X = uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric)
    R = ROOT / "results/gr1_residual_20261206"
    Y = pd.read_csv(R / "external_labels_lab_plus_mic_clsi.csv", dtype=str).set_index("genome_id")
    S = pd.read_csv(R / "external_labels_lab_plus_mic_clsi_source.csv", dtype=str).set_index("genome_id")
    meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    meta = meta.rename(columns={meta.columns[0]: "genome_id"}).set_index("genome_id")
    for t in (X, Y, S, meta):
        assert t.index.is_unique
    idx = [g for g in X.index if g in Y.index and g in meta.index]
    Y = Y.loc[idx].apply(pd.to_numeric)
    S = S.reindex(idx)
    meta = meta.loc[idx].copy()
    meta["nam"] = pd.to_numeric(meta.year, errors="coerce")
    return X.loc[idx], Y, S, meta


def catalog_original():
    """Doc FAM_DRUG tu canon.py bang ast, khong import (tranh chay ma cua du an)."""
    src = (ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    for n in tree.body:
        if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "FAM_DRUG" for t in n.targets):
            return ast.literal_eval(n.value)
    raise LookupError("khong thay FAM_DRUG")


def catalog_revised():
    c = {d: list(v) for d, v in catalog_original().items()}
    c["AXO"] = [f for f in c["AXO"] if f != "blaHERA"]
    c["CIP"] = [f for f in c["CIP"] if f != "gyrA"]
    c["GEN"] = [f for f in c["GEN"] if f != "aph"] + ["ant"]
    return c


def rule(fam, cat, d):
    cols = [f for f in cat[d] if f in fam.columns]
    if not cols:
        return np.zeros(len(fam), bool)
    return fam[cols].to_numpy().max(axis=1) > 0


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / den), min(1.0, (c + h) / den))
