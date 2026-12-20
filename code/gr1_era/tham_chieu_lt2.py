"""Dem thu ba muoi bay: lay bo gen tham chieu Salmonella Typhimurium LT2 (nhiem sac the NC_003197.2 va plasmid pSLT NC_003277.2)
tu NCBI E-utilities, dung tap k-mer chinh tac 31 de do ti le doc 'giong Salmonella' trong doc tho.

  /c/Python313/python.exe -P code/gr1_era/tham_chieu_lt2.py
Luu: scratchpad/tham_chieu/LT2.fa (du lieu) va LT2_km.npy (mang uint64 da sap xep). Chi la du lieu trinh tu, khong co ma chay.
"""
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\tham_chieu")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
fa = TM / "LT2.fa"
if not fa.exists():
    txt = ""
    for acc in ("NC_003197.2", "NC_003277.2"):
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
        for lan in range(5):
            try:
                txt += urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read().decode("ascii")
                break
            except Exception as e:  # noqa: BLE001
                print("thu lai", lan, type(e).__name__); time.sleep(10)
        time.sleep(1)
    fa.write_text(txt, encoding="ascii")
seqs, cur = [], []
for line in fa.read_text(encoding="ascii").splitlines():
    if line.startswith(">"):
        if cur:
            seqs.append("".join(cur)); cur = []
        print(line[:90])
    else:
        cur.append(line.strip())
if cur:
    seqs.append("".join(cur))
print("so trinh tu:", len(seqs), "| do dai:", [len(x) for x in seqs], "| tong:", sum(len(x) for x in seqs))
kms = []
for sq in seqs:
    code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
    # tach o cac ky tu khong phai ACGT
    bad = np.flatnonzero(code == 255)
    edges = np.concatenate([[-1], bad, [len(code)]])
    for a, b in zip(edges[:-1], edges[1:]):
        seg = code[a + 1:b]
        if len(seg) >= D.K:
            kms.append(D._kmer_chinh_tac(seg[None, :])[0])
km = np.unique(np.concatenate(kms))
np.save(TM / "LT2_km.npy", km)
print("so k-mer chinh tac khac nhau:", len(km), "| tep:", fa.stat().st_size, "byte")
