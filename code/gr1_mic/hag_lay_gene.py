"""Dot HAG, buoc 3a: lay gene khang thuoc (sp_gene, source NDARO) cua BV-BRC cho CA tap huan luyen
lan tap kiem dinh, cung mot lan, cung mot nguon.

Vi sao ca hai: ma tran X cua cohort den tu AMRFinderPlus 4.2.7 chay lai tai cho, con bo gen moi chi co
chu giai cua BV-BRC. Huan luyen tren X roi thu tren chu giai BV-BRC la tao ra mot dich chuyen gia
(sul 19,78 phan tram so voi 4,75). Nen dac trung cua CA HAI phia deu dung lai tu sp_gene.

Chong cat cut: moi lo 40 bo gen hoi `numFound` truoc roi lay, doi chieu so ban ghi. Lo nao dat dung
gioi han thi chia doi va lay lai.

  /c/Python313/python.exe code/gr1_mic/hag_lay_gene.py
"""
from pathlib import Path
import concurrent.futures as cf
import sys
import time

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hag_lay as L                                     # noqa: E402

OUT = L.OUT
F = ["id", "genome_id", "feature_id", "patric_id", "gene", "product", "source", "source_id",
     "property", "evidence", "identity", "query_coverage", "subject_coverage", "e_value"]
GIOI = 25000


def mot_lo(b):
    q = f"and(in(genome_id,({','.join(b)})),eq(source,NDARO))"
    n = L.dem("sp_gene", q)
    if n >= GIOI:
        h = len(b) // 2
        return mot_lo(b[:h]) + mot_lo(b[h:])
    js = L.post("sp_gene", f"{q}&select({','.join(F)})&limit({GIOI})")
    if len(js) != n:
        js = L.post("sp_gene", f"{q}&select({','.join(F)})&limit({GIOI})")
        if len(js) != n:
            raise RuntimeError(f"lo {b[0]}..: {len(js)} ban ghi, numFound {n}")
    return js


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    G = pd.read_csv(OUT / "hag_genome_meta.csv", dtype=str)
    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str,
                      usecols=["cohort", "key"])
    xk = uni[uni.cohort == "external"].key.astype(str)
    gids = sorted(set(G.genome_id.astype(str)) | set(xk))
    print(f"bo gen can lay gene: {len(gids)} (pool {G.genome_id.nunique()}, X {xk.nunique()})",
          flush=True)
    lo = [gids[i:i + 40] for i in range(0, len(gids), 40)]
    rows = []
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        for k, js in enumerate(ex.map(mot_lo, lo)):
            rows += js
            if k % 20 == 0:
                print(f"  lo {k}/{len(lo)}: {len(rows)} ban ghi ({time.time() - t0:.0f}s)", flush=True)
    S = pd.DataFrame(rows)
    for c in F:
        if c not in S.columns:
            S[c] = None
    S = S[F]
    if S["id"].duplicated().any():
        print(f"  ban ghi trung id: {int(S['id'].duplicated().sum())}, bo", flush=True)
        S = S.drop_duplicates("id")
    S.to_csv(OUT / "hag_sp_gene_ndaro.csv", index=False)
    pd.Series(gids, name="genome_id").to_csv(OUT / "hag_sp_gene_da_hoi.csv", index=False)
    print(f"ghi hag_sp_gene_ndaro.csv: {len(S)} ban ghi, {S.genome_id.nunique()} bo gen co it nhat "
          f"mot ban ghi tren {len(gids)} da hoi ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
