"""Kiem toan doc lap, ho claim era_pu (dot P, R, S, T, U): bo nap du lieu RIENG.

Khong import code/gr1_catalog/cat.py, code/gr1_residual/common.py hay code/gr1_scaling/cohort.py.
Doc thang cac tep tho:
  data/gr1_gcn/source_samples.csv, data/gr1_gcn/SAMN2GCA.txt, data/gr1_gcn/accessory_original.npz,
  results/gr1_reannot_20261120/unified_family_amr.csv
Danh muc SUA duoc go tay tu mo ta nhiem vu (bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN,
them ant vao GEN), khong chay lai ham audit/revise cua tac gia.
"""
import csv
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "gr1_gcn"
OUT = ROOT / "results" / "gr1_audit_20261208"
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# danh muc GOC, chep tay tu code/seqgraph_pipeline/canon.py (FAM_DRUG), chi 7 thuoc chinh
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
# danh muc SUA: voi 7 thuoc chinh chi khac o AXO (bo blaHERA)
CAT_SUA = {d: [f for f in v if not (d == "AXO" and f == "blaHERA")] for d, v in CAT_GOC.items()}


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")


def load(verbose=True):
    """Tra ve dict: ids (thu tu ma tran accessory), year, old (bool), X (accessory day du),
    genes, band (chi so cot 1..99 phan tram), Y (dict thuoc -> mang float 1/0/nan),
    concl (dict thuoc -> mang chuoi S/I/R), mic (dict thuoc -> chuoi tho), F (ma tran 30 ho),
    fam (ten 30 ho), samn, specimen.
    """
    # 1. bang mau
    with open(DATA / "source_samples.csv", newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1167, len(rows)
    # 2. BioSample -> GenBank
    samn2gca = {}
    with open(DATA / "SAMN2GCA.txt", encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        assert head == ["BioSample", "GenBank"], head
        for line in fh:
            a, b = line.rstrip("\n").split("\t")
            assert a not in samn2gca, f"BioSample lap: {a}"
            samn2gca[a] = b
    assert len(set(samn2gca.values())) == len(samn2gca), "GenBank id lap trong SAMN2GCA"
    by_gid = {}
    for r in rows:
        g = samn2gca[r["NCBI Accession Number"]]
        assert g not in by_gid, f"bo gen lap trong source_samples: {g}"
        by_gid[g] = r
    # 3. ma tran accessory
    z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    ids = [str(g) for g in z["genomes"]]
    X = np.asarray(z["X"])
    genes = np.array([str(g) for g in z["genes"]])
    assert len(ids) == len(set(ids)) == 1167 and X.shape[0] == 1167 and X.shape[1] == len(genes)
    assert set(ids) == set(by_gid), "tap bo gen cua ma tran accessory khac bang mau"
    assert set(np.unique(X)).issubset({0, 1}), np.unique(X)
    tab = [by_gid[g] for g in ids]
    year = np.array([int(r["Data Year"].rstrip("*")) for r in tab])
    old = year <= 2016
    Y, concl, mic = {}, {}, {}
    for d in PRIMARY:
        c = np.array([r[f"{d} Concl"].strip() for r in tab])
        concl[d] = c
        mic[d] = np.array([r[f"{d} Rslt"].strip() for r in tab])
        y = np.full(len(c), np.nan)
        y[c == "R"] = 1.0
        y[c == "S"] = 0.0
        Y[d] = y
    # 4. ma tran 30 ho gene, khoa = genome id
    with open(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh)
        head = next(rd)
        assert head[:2] == ["cohort", "key"]
        fam = head[2:]
        frow = {}
        for r in rd:
            if r[0] == "internal":
                assert r[1] not in frow, f"khoa lap: {r[1]}"
                frow[r[1]] = [int(v) for v in r[2:]]
    missing = [g for g in ids if g not in frow]
    assert not missing, f"{len(missing)} bo gen noi bo khong co dong ho gene"
    assert len(frow) == 1167
    F = np.array([frow[g] for g in ids], dtype=np.uint8)
    assert len(fam) == 30 and set(np.unique(F)).issubset({0, 1}), np.unique(F)
    # 5. dai tan suat 1..99 phan tram, tinh tren ca 1.167 bo gen (khong dung nhan)
    freq = X.mean(axis=0)
    band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
    out = dict(ids=np.array(ids), year=year, old=old, X=X, genes=genes, band=band, Y=Y, concl=concl,
               mic=mic, F=F, fam=fam, samn=np.array([r["NCBI Accession Number"] for r in tab]),
               specimen=np.array([r["Specimen ID"] for r in tab]),
               pattern=np.array([r["Resistance Pattern"] for r in tab]),
               determinants=np.array([r["Resistance Determinants"] for r in tab]))
    if verbose:
        print(f"[nap] {len(ids)} bo gen | accessory {X.shape} dtype {X.dtype} | dai 1..99%: {len(band)} cot | "
              f"ho gene {F.shape}")
        print(f"[nap] thoi ky cu (<=2016): {int(old.sum())} | moi: {int((~old).sum())} | "
              f"nam: {dict(zip(*[a.tolist() for a in np.unique(year, return_counts=True)]))}")
    return out


def rule_call(D, d, cat=None):
    """Luat tra gene: co it nhat mot ho liet ke cho thuoc d -> goi khang. Tra mang bool."""
    cat = CAT_SUA if cat is None else cat
    cols = [D["fam"].index(f) for f in cat[d] if f in D["fam"]]
    if not cols:
        return np.zeros(D["F"].shape[0], bool)
    return D["F"][:, cols].sum(axis=1) > 0


def auc_rank(y, p):
    """AUC bang thong ke Mann-Whitney, tu viet (khong dung sklearn.metrics)."""
    from scipy.stats import rankdata
    y = np.asarray(y).astype(bool)
    r = rankdata(p)
    n1 = int(y.sum()); n0 = int((~y).sum())
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
