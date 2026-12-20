"""Mo ta hau nghiem dem 53 (KHONG phai phep thu): 0,442 ti le k-mer cua sul1 la mot khoi lien tuc (gene bi cat) hay rai rac (allele khac)?

  /c/Python313/python.exe -P code/gr1_era/part_gn_hau_nghiem3.py > results/doi_chieu_gene_20270110/part_gn_hau_nghiem3_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
sys.stdout.reconfigure(encoding="utf-8")
import doc_tho_kmer as D   # noqa: E402
import gene_nhanh as GN    # noqa: E402
import ft_ho_so as F       # noqa: E402

TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
sul = cat[(cat["type"] == "AMR") & (cat["gene_family"] == "sul1")]
acc = set(sul.genbank_protein_accession.dropna()) | set(sul.refseq_protein_accession.dropna())
seqs, cur, name = [], [], None
for line in open(TM / "csdl_amr" / "AMR_CDS.fa", encoding="ascii", errors="replace"):
    if line.startswith(">"):
        if name is not None:
            seqs.append((name, "".join(cur)))
        name, cur = line[1:].strip(), []
    else:
        cur.append(line.strip())
seqs.append((name, "".join(cur)))
alleles = [(n, s) for n, s in seqs if n.split("|")[0] in acc]
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
print(f"allele sul1 trong csdl AMRFinderPlus: {len(alleles)} | do dai: {sorted({len(s) for _, s in alleles})}")
for bg in ("590.12302", "590.12603"):
    d = F.lay(bg)
    km_asm = GN.kmer_ban_lap_rap([c.get("sequence") or "" for c in d])
    tot_ten, tot_tl, tot_mask = None, -1, None
    for n, s in alleles:
        code = D.MA[np.frombuffer(s.upper().encode(), dtype=np.uint8)]
        if (code == 255).any() or len(code) < D.K:
            continue
        km = D._kmer_chinh_tac(code[None, :])[0]          # k-mer theo vi tri, chua bo trung
        pos = np.searchsorted(km_asm, km); pos[pos >= len(km_asm)] = 0
        co = km_asm[pos] == km
        tl = float(np.unique(km[co]).size / np.unique(km).size)
        if tl > tot_tl:
            tot_ten, tot_tl, tot_mask = n, tl, co
    n_co = int(tot_mask.sum()); n = len(tot_mask)
    # so khoi lien tuc cua cac vi tri co mat
    khoi = int(np.sum(np.diff(np.concatenate([[0], tot_mask.view(np.int8), [0]])) == 1))
    dai_nhat = 0 if not n_co else int(max(len(b) for b in "".join("1" if x else "0" for x in tot_mask).split("0") if b))
    dau = int(np.flatnonzero(tot_mask)[0]) if n_co else -1
    cuoi = int(np.flatnonzero(tot_mask)[-1]) if n_co else -1
    print(f"\n=== {bg} | allele khop nhat: {tot_ten.split('|')[0]} | ti le k-mer doc nhat {tot_tl:.3f}")
    print(f"  vi tri k-mer cua allele: {n} | co mat {n_co} | so khoi lien tuc {khoi} | khoi dai nhat {dai_nhat} vi tri")
    print(f"  vung co mat chay tu vi tri {dau} toi {cuoi} tren {n}")
    print("  doc hieu: mot khoi lien tuc o mot dau gene nghia la gene bi cat; nhieu khoi ngan rai rac nghia la allele khac voi tham chieu.")

# Phan hai: manh sul1 ay nam o dau trong contig?
print("\n\n=== manh sul1 nam o dau trong ban lap rap ===")
best = [(n, s) for n, s in alleles if n.split("|")[0] == "WP_000259018.1"][0][1]
code_a = D.MA[np.frombuffer(best.upper().encode(), dtype=np.uint8)]
km_a = D._kmer_chinh_tac(code_a[None, :])[0]
co_mat = set(km_a[452:810].tolist())
for bg in ("590.12302", "590.12603"):
    d = F.lay(bg)
    for c in d:
        sq = str(c.get("sequence") or "")
        code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
        if (code == 255).any() or len(code) < D.K:
            continue
        km_c = D._kmer_chinh_tac(code[None, :])[0]
        co = np.isin(km_c, list(co_mat))
        if co.sum() < 50:
            continue
        # khoi dai nhat cac vi tri lien tiep deu thuoc manh sul1
        chuoi = "".join("1" if x else "0" for x in co)
        khoi = max(chuoi.split("0"), key=len)
        if len(khoi) < 50:
            continue
        dau = chuoi.index(khoi); cuoi = dau + len(khoi) - 1
        n_vi = len(km_c)
        print(f"  {bg} | contig {c.get('accession') or c.get('sequence_id')} dai {len(sq)} base | khoi lien tuc dai {len(khoi)} vi tri k-mer")
        print(f"     khoi chay tu vi tri {dau} toi {cuoi} tren {n_vi} vi tri cua contig; cach dau contig {dau} base, cach cuoi contig {n_vi - 1 - cuoi} base")
