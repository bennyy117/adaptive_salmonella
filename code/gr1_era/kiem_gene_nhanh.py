"""Kiem phep tim gene nhanh (ti le k-mer allele) so voi phep tim cua so 100 base tren cac bo gen da tim o dem 44 toi 49. Chi dung bo gen da biet ket qua.

  /c/Python313/python.exe -P code/gr1_era/kiem_gene_nhanh.py > results/kiem_gene_nhanh/kiem_console.txt
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/kiem_gene_nhanh"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import gene_nhanh as GN  # noqa: E402
import ft_ho_so as F     # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
cu = pd.concat([pd.read_csv(ROOT / f, dtype=str) for f in ("results/trao_20270101/ge_gene.csv", "results/kiem_ung_vien_20270104/gh_gene.csv",
                                                           "results/z_lang_gieng_20270105/gi_gene.csv", "results/doi_tac_20270106/gj_gene.csv")])
da_tim = sorted(set(cu[cu.ho == "_DA_TIM"].bo_gen)) if "_DA_TIM" in set(cu.ho) else sorted(set(cu.bo_gen))
da_tim = sorted(set(da_tim) | set(cu[cu.ho != "_DA_TIM"].bo_gen))
cu = cu[~cu.ho.isin(["_DA_TIM", "mdsA", "mdsB"])]
print(f"bo gen da tim bang cua so: {len(da_tim)}")
db = GN.nap()


def mot(bg):
    f = OUT / f"{bg}.npy"
    if not f.exists():
        d = F.lay(bg)
        np.save(f, GN.kmer_ban_lap_rap([c.get("sequence") or "" for c in d]))
    km = np.load(f)
    return bg, GN.ti_le_allele(km, db)


rows = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for bg, tl in ex.map(mot, da_tim):
        rows[bg] = tl
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")


def lop_cua(ho, lop):
    s = set()
    for h, l in zip(ho, lop):
        s.add(l)
        if l == "BETA-LACTAM" and str(h).startswith(AMPC):
            s.add("AMPC")
    return s


for ng in (0.3, 0.5, 0.7, 0.9):
    dong = khac = 0; chi_tiet = []
    for bg in da_tim:
        tl = rows[bg]
        df = pd.DataFrame(dict(ho=db["ho"], lop=db["lop"], ti_le=tl))
        best = df.sort_values("ti_le", ascending=False).drop_duplicates("ho")
        nhanh = best[best.ti_le >= ng]
        a = lop_cua(nhanh.ho, nhanh.lop)
        c = cu[cu.bo_gen == bg]
        b = lop_cua(c.ho, c.lop)
        for k in ("BETA-LACTAM", "AMPC", "PHENICOL", "SULFONAMIDE", "TETRACYCLINE"):
            if (k in a) == (k in b):
                dong += 1
            else:
                khac += 1; chi_tiet.append((bg, k, "chi nhanh" if k in a else "chi cua so"))
    print(f"nguong {ng}: lop khop {dong}, lech {khac} ({khac / (dong + khac):.4f}) | vi du lech: {chi_tiet[:6]}")
