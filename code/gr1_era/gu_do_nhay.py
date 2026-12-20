"""Hieu chuan do nhay cua phep tim protein va phep tim nucleotide theo muc phan ky, tren doc gia lap.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/gu_do_nhay.py > results/protein_doc_tho_20270117/gu_do_nhay_console.txt

Cach lam: lay mot allele that cua moi ho tieu bieu, dot bien **o muc axit amin** toi ti le cho truoc bang cach doi codon
sang codon cua mot axit amin khac (giu khung), roi sinh doc 100 base do phu 30, va chay ca hai phep tim.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
sys.stdout.reconfigure(encoding="utf-8")
import doc_tho_kmer as D     # noqa: E402
import doc_tho_protein as P  # noqa: E402

CSDL = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr")
rng = np.random.default_rng(60)
cat = pd.read_csv(CSDL / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
seqs, cur, name = [], [], None
for line in open(CSDL / "AMR_CDS.fa", encoding="ascii", errors="replace"):
    if line.startswith(">"):
        if name is not None:
            seqs.append((name, "".join(cur)))
        name, cur = line[1:].strip(), []
    else:
        cur.append(line.strip())
seqs.append((name, "".join(cur)))


def lay(fam):
    acc = set(cat[cat.gene_family == fam].refseq_protein_accession.dropna()) | set(cat[cat.gene_family == fam].genbank_protein_accession.dropna())
    for n, s in seqs:
        if n.split("|")[0] in acc and len(s) >= 600:
            return s
    return None


CODON_CUA = {}
for cod, a in P._BANG.items():
    if a != "*":
        CODON_CUA.setdefault(a, []).append(cod)
AA_LIST = sorted(CODON_CUA)


def dot_bien(seq, ti_le):
    """Doi ti_le phan tram axit amin sang axit amin khac, giu khung doc."""
    cods = [seq[i:i + 3].upper() for i in range(0, len(seq) - len(seq) % 3, 3)]
    aa = [P._BANG.get(c, "X") for c in cods]
    n = len(cods)
    doi = rng.random(n) < ti_le
    ra = []
    for i, c in enumerate(cods):
        if doi[i] and aa[i] in AA_LIST:
            khac = [x for x in AA_LIST if x != aa[i]]
            ra.append(CODON_CUA[rng.choice(khac)][0])
        else:
            ra.append(c)
    return "".join(ra)


def doc_gia(seq, phu=30):
    code = D.MA[np.frombuffer(seq.upper().encode(), dtype=np.uint8)]
    code = code[code != 255]
    n = max(int(phu * len(code) / 100), 1)
    st = rng.integers(0, max(len(code) - 100, 1), n)
    R = np.stack([code[s:s + 100] for s in st if s + 100 <= len(code)])
    ng = rng.random(len(R)) < 0.5
    R[ng] = (3 - R[ng])[:, ::-1]
    return R


dbn = D.nap_csdl(CSDL)
dbp = P.nap_csdl_p(CSDL)
Fn, Fp = len(dbn["ten"]), len(dbp["ten"])
print("do nhay theo muc phan ky axit amin, doc gia lap do phu 30, moi muc 5 lan lap\n")
print(f"{'ho':<10}{'phan ky':>9}{'doc protein':>13}{'doc nucleotide':>16}")
rows = []
for fam in ("blaTEM", "blaCMY", "tet(A)", "floR", "sul1"):
    sq = lay(fam)
    if sq is None:
        print(f"{fam}: khong tim thay allele dai"); continue
    for tl in (0.0, 0.05, 0.10, 0.20, 0.30):
        dp = dn = 0
        for _ in range(5):
            s2 = dot_bien(sq, tl)
            R = doc_gia(s2)
            hist = np.zeros((Fp, 27), dtype=np.int64)
            P.dem_khoi(R, dbp, Fp, hist)
            i = dbp["ten"].index(fam)
            dp += int(hist[i, P.NGUONG_P:].sum())
            # phep nucleotide
            km = D._kmer_chinh_tac(R)
            pos = np.searchsorted(dbn["km"], km); pos[pos >= len(dbn["km"])] = 0
            tr = dbn["km"][pos] == km
            r_idx, c_idx = np.nonzero(tr)
            if len(r_idx):
                fa = dbn["fa"][pos[r_idx, c_idx]]
                j = dbn["ten"].index(fam)
                u, c = np.unique(r_idx[fa == j], return_counts=True)
                dn += int((np.bincount(r_idx[fa == j], minlength=len(R)) >= D.NGUONG).sum())
        print(f"{fam:<10}{tl * 100:>8.0f}%{dp / 5:>13.1f}{dn / 5:>16.1f}")
        rows.append(dict(ho=fam, phan_ky=tl, doc_protein=dp / 5, doc_nucleotide=dn / 5))
pd.DataFrame(rows).to_csv(ROOT / "results/protein_doc_tho_20270117/gu_do_nhay.csv", index=False)
print("\nDoc hieu: so doc ung ho trung binh moi lan lap. Nguong goi 'co' cua ca hai phep la 15 doc.")
