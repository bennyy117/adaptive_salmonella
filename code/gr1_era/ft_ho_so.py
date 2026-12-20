"""Dot FT: tai ban lap rap tu API BV-BRC va tinh ho so co hay khong co cua 200.000 k-mer nhiem sac the LT2. Chi luu ho so, khong luu trinh tu.

  /c/Python313/python.exe -P code/gr1_era/ft_ho_so.py   (chay lai duoc: bo qua bo gen da co ho so)
"""
import json
import ssl
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/dong_20261227"
HS = OUT / "ho_so"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
MAU = np.load(OUT / "mau_kmer_lt2_nst.npy")
T = pd.read_csv(OUT / "bang_ft.csv", dtype=str)


def lay(bg):
    q = f"genome_sequence/?eq(genome_id,{bg})&select(accession,length,sequence)&limit(5000)"
    for lan in range(6):
        try:
            req = urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"})
            return json.loads(urllib.request.urlopen(req, timeout=300, context=CTX).read())
        except Exception as e:  # noqa: BLE001
            time.sleep(10 * (lan + 1)); err = e
    raise RuntimeError(f"het lan thu {bg}: {err}")


def mot(bg):
    f = HS / f"{bg}.npz"
    if f.exists():
        return bg, "da co"
    try:
        d = lay(bg)
        kms = []
        tong = 0
        for c in d:
            sq = c.get("sequence") or ""
            tong += len(sq)
            code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
            bad = np.flatnonzero(code == 255); edges = np.concatenate([[-1], bad, [len(code)]])
            for a, b in zip(edges[:-1], edges[1:]):
                seg = code[a + 1:b]
                if len(seg) >= D.K:
                    kms.append(D._kmer_chinh_tac(seg[None, :])[0])
        km = np.unique(np.concatenate(kms)) if kms else np.zeros(0, dtype=np.uint64)
        pos = np.searchsorted(km, MAU); pos[pos >= len(km)] = 0
        co = (km[pos] == MAU) if len(km) else np.zeros(len(MAU), dtype=bool)
        np.savez_compressed(f, co=np.packbits(co), contig=len(d), do_dai=tong)
        return bg, f"xong {len(d)} contig, {tong} base, co {int(co.sum())}"
    except Exception as e:  # noqa: BLE001
        return bg, f"LOI {type(e).__name__}: {str(e)[:80]}"


if __name__ == "__main__":
    log = open(OUT / "ft_ho_so_log.txt", "a", encoding="utf-8")
    with ThreadPoolExecutor(max_workers=4) as ex:
        for bg, kq in ex.map(mot, T.bo_gen.tolist()):
            log.write(f"{bg}\t{kq}\n"); log.flush()
    log.write("XONG\n"); log.close()
    print("xong:", len(list(HS.glob("*.npz"))), "ho so tren", len(T))
