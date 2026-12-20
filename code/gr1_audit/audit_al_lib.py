"""Dung chung cho cac phan 2 tro di cua kiem toan dot AL: nap du lieu tho va cac ham cot loi.

Cung mot duong nhu audit_al_1_core.py (doc tep tho bang module csv, phep do / sua / cham bang tap
hop), nhung im lang, de cac script tan cong goi lai. Khi nap xong tu kiem ba con so 598 / 184 / 164
de chac hai ban khong lech nhau. Khong goi ham nao cua code/gr1_catalog/cat.py.
"""
import csv
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
N_MIN, P_SAI, P_THIEU, P_NEN = 10, 0.25, 0.75, 0.25
GOC = {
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
BON = {("AXO", "blaHERA", "bo"), ("CIP", "gyrA", "bo"), ("GEN", "aph", "bo"), ("GEN", "ant", "them")}


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")


def tieu_de(s):
    print("\n" + "=" * 100)
    print(s)
    print("=" * 100)


def doc_bang(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh)
        dau = next(rd)
        out = {}
        for dong in rd:
            assert dong[0] not in out, f"khoa trung {dong[0]}"
            out[dong[0]] = dict(zip(dau[1:], dong[1:]))
    return dau[1:], out


mang = {"external": {}, "internal": {}}
with open(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8") as _fh:
    _rd = csv.reader(_fh)
    _dau = next(_rd)
    HO = _dau[2:]
    for _dong in _rd:
        assert _dong[1] not in mang[_dong[0]]
        mang[_dong[0]][_dong[1]] = frozenset(f for f, v in zip(HO, _dong[2:]) if float(v) > 0)
MX, MI = mang["external"], mang["internal"]

_, bang_nhan = doc_bang(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
_, bang_nguon = doc_bang(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
_, bang_meta = doc_bang(ROOT / "results/seqgraph_data/external_meta.csv")
NG = sorted(set(MX) & set(bang_nhan) & set(bang_meta))
nhan = {d: {} for d in THUOC}
nguon = {d: {} for d in THUOC}
for _k in NG:
    for _d in THUOC:
        _v = bang_nhan[_k][_d]
        if _v != "":
            nhan[_d][_k] = int(float(_v))
            nguon[_d][_k] = bang_nguon[_k][_d]
sv = {k: bang_meta[k]["serovar"] for k in NG}
SV = sorted(set(sv.values()))

# chu giai tho (allele) va ma BioSample cua tung khoa
THO = {"external": {}, "internal": {}}
with open(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", newline="", encoding="utf-8") as _fh:
    for _r in csv.DictReader(_fh):
        _al = [a.strip() for a in _r["AMR_genotypes"].strip('"').split(",") if a.strip()]
        THO[_r["cohort"]][_r["key"]] = dict(biosample=_r["biosample_acc"], target=_r["target_acc"],
                                            asm=_r["asm_acc"], allele=_al)


def do_dm(keys, nhan_, mang_, dm, n_min=N_MIN, p_sai=P_SAI, p_thieu=P_THIEU, p_nen_max=P_NEN, thuoc=None):
    bang, bo, them = [], [], []
    for d in (thuoc or THUOC):
        co = [(k, nhan_[d][k]) for k in keys if k in nhan_[d]]
        if not co:
            continue
        liet = set(dm[d])
        nen = [y for k, y in co if not (mang_[k] & liet)]
        p_nen = (sum(nen) / len(nen)) if nen else float("nan")
        for f in HO:
            khac = liet - {f}
            don = [y for k, y in co if (f in mang_[k]) and not (mang_[k] & khac)]
            n = len(don)
            if n == 0:
                continue
            r = sum(don)
            trong = f in liet
            bang.append(dict(thuoc=d, ho=f, trong=trong, n_don=n, R_don=r, p_don=r / n,
                             n_nen=len(nen), p_nen=p_nen))
            if trong and n >= n_min and r / n <= p_sai:
                bo.append((d, f))
            if (not trong) and n >= n_min and r / n >= p_thieu and p_nen < p_nen_max:
                them.append((d, f))
    return bang, bo, them


def sua_dm(dm, bo, them):
    moi = {d: list(v) for d, v in dm.items()}
    for d, f in bo:
        moi[d].remove(f)
    for d, f in them:
        assert f not in moi[d]
        moi[d].append(f)
    return moi


def dong_khac(dm_a, dm_b):
    out = set()
    for d in THUOC:
        for f in set(dm_a[d]) - set(dm_b[d]):
            out.add((d, f, "bo"))
        for f in set(dm_b[d]) - set(dm_a[d]):
            out.add((d, f, "them"))
    return out


def cham(keys, nhan_, mang_, dm, loc=None, thuoc=None):
    tong = dict(FN=0, FP=0, TP=0, TN=0, R=0, n=0)
    theo = {}
    for d in (thuoc or THUOC):
        liet = set(dm[d])
        c = dict(FN=0, FP=0, TP=0, TN=0, R=0, n=0)
        for k in keys:
            if k not in nhan_[d]:
                continue
            if loc is not None and not loc(d, k):
                continue
            y = nhan_[d][k]
            g = bool(mang_[k] & liet)
            c["n"] += 1
            c["R"] += y
            if y and g:
                c["TP"] += 1
            elif y and not g:
                c["FN"] += 1
            elif (not y) and g:
                c["FP"] += 1
            else:
                c["TN"] += 1
        theo[d] = c
        for kk in tong:
            tong[kk] += c[kk]
    tong["sai"] = tong["FN"] + tong["FP"]
    return tong, theo


def lay(bang, d, f):
    r = [x for x in bang if x["thuoc"] == d and x["ho"] == f]
    return r[0] if r else None


def loso(keys, nhan_, mang_, sv_, dm0=GOC, loc_cham=None, nhan_do=None, **kw):
    """Bo mot serovar. Tra (dm trong mau, dong theo lan, bang diem gop, bang theo serovar).

    nhan_do: nhan dung cho PHEP DO (mac dinh = nhan_); nhan_ dung cho phep cham.
    """
    nd = nhan_do if nhan_do is not None else nhan_
    svs = sorted(set(sv_[k] for k in keys))
    _, bo, them = do_dm(keys, nd, mang_, dm0, **kw)
    dm_tm = sua_dm(dm0, bo, them)
    dong, hang = {}, []
    for s_ in svs:
        tr = [k for k in keys if sv_[k] != s_]
        te = [k for k in keys if sv_[k] == s_]
        _, bo, them = do_dm(tr, nd, mang_, dm0, **kw)
        dm_s = sua_dm(dm0, bo, them)
        dong[s_] = dong_khac(dm0, dm_s)
        r = dict(serovar=s_, n=len(te))
        for ten, dm in (("goc", dm0), ("boS", dm_s), ("tm", dm_tm)):
            t, _ = cham(te, nhan_, mang_, dm, loc=loc_cham)
            r[f"sai_{ten}"], r[f"FN_{ten}"], r[f"FP_{ten}"] = t["sai"], t["FN"], t["FP"]
            r["n_o"], r["R"] = t["n"], t["R"]
        hang.append(r)
    gop = {c: sum(r[c] for r in hang) for c in hang[0] if c != "serovar"}
    return dm_tm, dong, gop, hang


# tu kiem: phai ra dung ba con so cua phan 1
_dm, _dong, _g, _h = loso(NG, nhan, MX, sv)
assert (_g["sai_goc"], _g["sai_boS"], _g["sai_tm"], _g["n_o"], _g["R"]) == (598, 184, 164, 16660, 2464), _g
assert dong_khac(GOC, _dm) == BON
SUA = _dm
LOSO_GOC = (_dm, _dong, _g, _h)

# ------------------------------------------------------------------ nhan noi bo tu bang tho
TU_VUNG = sorted(["Azm", "Au", "A", "Cip", "Col", "Cot", "Cx", "C", "Fox", "Gen", "Kan", "Mer", "Nal", "Su",
                  "S", "Tio", "T"], key=len, reverse=True)


def tach(x):
    if x.startswith("No "):
        return []
    out, i = [], 0
    while i < len(x):
        for v in TU_VUNG:
            if x.startswith(v, i):
                out.append(v); i += len(v)
                break
        else:
            raise ValueError(f"khong tach duoc {x!r} tai vi tri {i}")
    return out


_samn = {}
with open(ROOT / "data/gr1_gcn/SAMN2GCA.txt", newline="", encoding="utf-8") as _fh:
    _rd = csv.reader(_fh, delimiter="\t"); next(_rd)
    for _a, _b in _rd:
        _samn[_a] = _b
NB_ROWS = {}
with open(ROOT / "data/gr1_gcn/source_samples.csv", newline="", encoding="utf-8") as _fh:
    for _r in csv.DictReader(_fh):
        NB_ROWS[_samn[_r["NCBI Accession Number"]]] = _r
NB = sorted(set(NB_ROWS) & set(MI))
assert len(NB) == 1167
TOK = {k: tach(NB_ROWS[k]["Resistance Pattern"]) for k in NB}
nhan_nb = {d: {} for d in THUOC}
for _k in NB:
    for _d in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"):
        _c = NB_ROWS[_k][f"{_d} Concl"]
        if _c == "R":
            nhan_nb[_d][_k] = 1
        elif _c == "S":
            nhan_nb[_d][_k] = 0
    for _d, _t in (("CIP", "Cip"), ("NAL", "Nal"), ("GEN", "Gen")):
        nhan_nb[_d][_k] = int(_t in TOK[_k])
