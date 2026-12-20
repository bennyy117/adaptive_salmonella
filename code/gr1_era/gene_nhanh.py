"""Tim gene khang nhanh tren ban lap rap: ti le k-mer 31 cua tung allele (AMRFinderPlus, bon lop BETA-LACTAM, PHENICOL, SULFONAMIDE, TETRACYCLINE)
co mat trong tap k-mer cua ban lap rap; mot ho gene co mat khi it nhat mot allele cua ho dat nguong ti le.

Dung: import gene_nhanh as GN; db = GN.nap(); km = GN.kmer_ban_lap_rap(seqs); GN.goi(km, db, nguong)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
LOP = ("BETA-LACTAM", "PHENICOL", "SULFONAMIDE", "TETRACYCLINE")


def nap(thu_muc=TM / "csdl_amr"):
    cat = pd.read_csv(thu_muc / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
    giu = cat[(cat["type"] == "AMR") & (cat["class"].isin(LOP))]
    p2 = {}
    for _, r in giu.iterrows():
        for acc in (r.get("genbank_protein_accession"), r.get("refseq_protein_accession")):
            if isinstance(acc, str) and acc:
                p2[acc] = (r["gene_family"], r["class"], r.get("subclass") or "")
    seqs, cur, name = [], [], None
    for line in open(thu_muc / "AMR_CDS.fa", encoding="ascii", errors="replace"):
        if line.startswith(">"):
            if name is not None:
                seqs.append((name, "".join(cur)))
            name, cur = line[1:].strip(), []
        else:
            cur.append(line.strip())
    if name is not None:
        seqs.append((name, "".join(cur)))
    ho, lop, phan_lop, km_all, idx_all, n_km = [], [], [], [], [], []
    for name, sq in seqs:
        acc = name.split("|")[0]
        if acc not in p2:
            continue
        code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
        if (code == 255).any() or len(code) < D.K:
            continue
        km = np.unique(D._kmer_chinh_tac(code[None, :])[0])
        i = len(ho)
        f, c, sc = p2[acc]
        ho.append(f); lop.append(c); phan_lop.append(sc)
        km_all.append(km); idx_all.append(np.full(len(km), i, dtype=np.int32)); n_km.append(len(km))
    km = np.concatenate(km_all); idx = np.concatenate(idx_all)
    o = np.argsort(km, kind="stable")
    return dict(km=km[o], idx=idx[o], ho=np.array(ho), lop=np.array(lop), phan_lop=np.array(phan_lop), n_km=np.array(n_km))


def kmer_ban_lap_rap(seqs):
    kms = []
    for sq in seqs:
        code = D.MA[np.frombuffer(str(sq).upper().encode(), dtype=np.uint8)]
        bad = np.flatnonzero(code == 255); edges = np.concatenate([[-1], bad, [len(code)]])
        for a, b in zip(edges[:-1], edges[1:]):
            seg = code[a + 1:b]
            if len(seg) >= D.K:
                kms.append(D._kmer_chinh_tac(seg[None, :])[0])
    return np.unique(np.concatenate(kms)) if kms else np.zeros(0, dtype=np.uint64)


def ti_le_allele(km_asm, db):
    pos = np.searchsorted(km_asm, db["km"]); pos[pos >= len(km_asm)] = 0
    co = km_asm[pos] == db["km"] if len(km_asm) else np.zeros(len(db["km"]), bool)
    dem = np.bincount(db["idx"][co], minlength=len(db["ho"]))
    return dem / db["n_km"]


def goi(km_asm, db, nguong):
    """Tra ve DataFrame cac ho gene co mat: ho, lop, ti le allele tot nhat, phan lop cua allele tot nhat."""
    tl = ti_le_allele(km_asm, db)
    df = pd.DataFrame(dict(ho=db["ho"], lop=db["lop"], phan_lop=db["phan_lop"], ti_le=tl))
    best = df.sort_values("ti_le", ascending=False).drop_duplicates("ho")
    return best[best.ti_le >= nguong].reset_index(drop=True)
