"""Kiem toan thr_yab: bo nap du lieu DOC LAP (khong dung cat.py, common.py, cohort.py).

Doc thang tep tho:
  data/gr1_gcn/source_samples.csv, SAMN2GCA.txt, accessory_original.npz
Nhan: cot '<THUOC> Concl' : R -> 1, S -> 0, moi gia tri khac (I, rong) -> NaN.
Thoi ky: 'Data Year' (bo dau * neu co) <= 2016 la cu.
Dai accessory: cot co tan suat trong [0.01, 0.99] tren ca 1.167 bo gen.
"""
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "gr1_gcn"
OUT = ROOT / "results" / "gr1_audit_20261208"
DRUGS7 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")


def load_raw(verbose=True):
    """Tra ve dict: keys (thu tu cua npz), year, old, Y (n x 7, float, NaN = I hoac thieu),
    concl (n x 7 chuoi), X (n x p uint8), band (chi so cot), genes."""
    # 1. bang mau
    with open(DATA / "source_samples.csv", newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    # 2. BioSample -> GenBank
    samn2gca = {}
    dup_samn = 0
    with open(DATA / "SAMN2GCA.txt", encoding="utf-8-sig") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        assert header[:2] == ["BioSample", "GenBank"], header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 or not parts[0]:
                continue
            if parts[0] in samn2gca and samn2gca[parts[0]] != parts[1]:
                dup_samn += 1
            samn2gca[parts[0]] = parts[1]
    # 3. ma tran accessory
    z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    genomes = [str(g) for g in z["genomes"]]
    X = np.asarray(z["X"])
    genes = np.array([str(g) for g in z["genes"]])
    pos = {g: i for i, g in enumerate(genomes)}
    assert len(pos) == len(genomes), "khoa bo gen trong npz bi trung"

    n = len(genomes)
    year = np.full(n, -1, int)
    concl = np.full((n, len(DRUGS7)), "", dtype=object)
    mic = np.full((n, len(DRUGS7)), np.nan)
    specimen = np.full(n, "", dtype=object)
    seen = np.zeros(n, int)
    star = 0
    missing = []
    for r in rows:
        key = samn2gca.get(r["NCBI Accession Number"])
        if key is None or key not in pos:
            missing.append(r["NCBI Accession Number"])
            continue
        i = pos[key]
        seen[i] += 1
        yr = r["Data Year"].strip()
        if yr.endswith("*"):
            star += 1
            yr = yr.rstrip("*")
        year[i] = int(yr)
        specimen[i] = r["Specimen ID"]
        for j, d in enumerate(DRUGS7):
            concl[i, j] = r[f"{d} Concl"].strip()
            try:
                mic[i, j] = float(r[f"{d} Rslt"])
            except ValueError:
                pass
    Y = np.full((n, len(DRUGS7)), np.nan)
    Y[concl == "R"] = 1.0
    Y[concl == "S"] = 0.0
    old = year <= 2016
    freq = (X > 0).mean(axis=0)
    band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
    if verbose:
        print(f"[nap] dong source_samples: {len(rows)} | khoa npz: {n} | khong khop: {len(missing)} "
              f"| bo gen duoc gan 1 lan: {int((seen == 1).sum())} | gan >1 lan: {int((seen > 1).sum())} "
              f"| khong duoc gan: {int((seen == 0).sum())}")
        print(f"[nap] SAMN trung voi GCA khac nhau: {dup_samn} | nam co dau *: {star}")
        print(f"[nap] X shape {X.shape} dtype {X.dtype} | gia tri khac 0/1: {int(((X != 0) & (X != 1)).sum())}")
        print(f"[nap] cot trong dai 1..99 phan tram: {len(band)}")
        print(f"[nap] thoi ky cu (<=2016): {int(old.sum())} | moi: {int((~old).sum())} | "
              f"nam: {dict(zip(*np.unique(year, return_counts=True)))}")
        vals, cnt = np.unique(concl, return_counts=True)
        print(f"[nap] gia tri Concl: {dict(zip(vals, cnt))}")
    assert (seen == 1).all(), "co bo gen khong duoc gan dung 1 lan"
    return dict(keys=np.array(genomes), year=year, old=old, Y=Y, concl=concl, mic=mic, X=X,
                band=band, genes=genes, specimen=specimen)


if __name__ == "__main__":
    utf8()
    D = load_raw()
    Y, old = D["Y"], D["old"]
    print("\nthuoc | n_cu(khong I) R_cu I_cu | n_moi R_moi I_moi")
    for j, d in enumerate(DRUGS7):
        ok = ~np.isnan(Y[:, j])
        print(f"{d:4s} | {int((ok & old).sum()):4d} {int((Y[old, j] == 1).sum()):4d} "
              f"{int((D['concl'][old, j] == 'I').sum()):3d} | {int((ok & ~old).sum()):4d} "
              f"{int((Y[~old, j] == 1).sum()):4d} {int((D['concl'][~old, j] == 'I').sum()):3d}")
    print("tong R cu:", int(np.nansum(Y[old])), "| tong R moi:", int(np.nansum(Y[~old])))
    # ban sao: ho so accessory trung nhau hoan toan
    M = (D["X"][:, D["band"]] > 0)
    _, inv, cnt = np.unique(M, axis=0, return_inverse=True, return_counts=True)
    print(f"ho so accessory (4.073 cot) khac nhau: {len(cnt)} tren {len(M)} bo gen; "
          f"bo gen nam trong nhom trung ho so: {int((cnt[inv] > 1).sum())}")
    print("Specimen ID trung:", len(D["specimen"]) - len(set(D["specimen"])))
