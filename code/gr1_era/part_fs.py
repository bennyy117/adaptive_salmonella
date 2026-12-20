"""Dot FS (dem thu ba muoi tam): bo gen hoi cuu co hay mang plasmid duoi muc mot ban sao hon bo gen giai trinh tu ngay khong.

  /c/Python313/python.exe -P code/gr1_era/part_fs.py > results/doc_tho_20261226/part_fs_console.txt

Moi dinh nghia chep tu results/doc_tho_20261226/PREREGISTRATION_FS.md. Gop bo gen noi bo cua dot FQ (fq_moi_o.csv) voi 80 bo gen moi.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261226"
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import common as C  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)


def ho_du_an(f):
    if f == "blaPSE":
        return "blaCARB"
    if f == "blaHER":
        return "blaHERA"
    for p in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p):
            return p
    return re.sub(r"-\d+$", "", f)


def muc(dp, doc):
    if dp >= 0.5:
        return "du"
    if dp >= 0.2 and doc >= 10:
        return "mot phan"
    if dp >= 0.01 and doc >= 3:
        return "vet"
    return "vang"


s, _, _ = C.load()
lag = dict(zip(s.index.astype(str), s.lag))
T = pd.read_csv(OUT / "danh_sach_fs.csv", dtype=str).fillna("")
KQ = {p.stem: pd.read_csv(p) for p in (OUT / "ket_qua_fs").glob("*.csv") if not p.stem.endswith("_hist")}
kem = sorted(bg for bg, df in KQ.items() if int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()) < 50)
print(f"bo gen moi co ket qua: {len(KQ)} tren {T.bo_gen.nunique()} | bi loai vi duoi 50 doc mds: {kem if kem else 'khong'}")
rows = []
for _, r in T.iterrows():
    if r.bo_gen not in KQ or r.bo_gen in kem:
        continue
    df = KQ[r.bo_gen]; luat = set(r.ho_trong_luat.split("/")) - {""}
    q = df[df.ho.map(ho_du_an).isin(luat)]
    if len(q):
        top = q.loc[q.do_phu_tuong_doi.idxmax()]; dp, doc, ho = float(top.do_phu_tuong_doi), int(top.doc_ung_ho), str(top.ho)
    else:
        dp, doc, ho = 0.0, 0, ""
    rows.append(dict(bo_gen=r.bo_gen, nguon="fs", thuoc=r.thuoc, ho_trong_luat=r.ho_trong_luat, ho_ncbi=ho, do_phu=round(dp, 4), doc=doc, muc=muc(dp, doc)))
M = pd.DataFrame(rows)
M.to_csv(OUT / "fs_moi_o.csv", index=False)
FQ = pd.read_csv(ROOT / "results/doc_tho_20261225/fq_moi_o.csv", dtype={"bo_gen": str})
FQ = FQ[FQ.cohort == "noi"][["bo_gen", "thuoc", "ho_trong_luat", "ho_ncbi", "do_phu", "doc", "muc"]].assign(nguon="fq")
A = pd.concat([M, FQ], ignore_index=True)
A["hoi_cuu"] = A.bo_gen.map(lambda k: lag[k] >= 2)
print(f"o gop: {len(A)} (moi {len(M)}, FQ {len(FQ)}) | bo gen: {A.bo_gen.nunique()}")
print("\ntheo muc va nhom:"); print(pd.crosstab([A.hoi_cuu], A.muc).to_string())
G = A.groupby("bo_gen").agg(hoi_cuu=("hoi_cuu", "first"), duoi=("do_phu", lambda x: bool((x < 0.5).any())), nguon=("nguon", "first"))
ct = pd.crosstab(G.hoi_cuu, G.duoi)
print("\nbo gen co plasmid duoi muc mot ban sao, theo nhom:"); print(ct.to_string())
print("\ncac o duoi muc du:"); print(A[A.do_phu < 0.5].sort_values(["hoi_cuu", "bo_gen"]).to_string(index=False))
nh = int(G.hoi_cuu.sum()); nn = int((~G.hoi_cuu).sum())
a = int((G.hoi_cuu & G.duoi).sum()); c = int((~G.hoi_cuu & G.duoi).sum())
o1, p1 = fisher_exact([[a, nh - a], [c, nn - c]], alternative="greater")
u, p2 = mannwhitneyu(A[A.hoi_cuu].do_phu, A[~A.hoi_cuu].do_phu, alternative="less")
print(f"\nhoi cuu: {a} tren {nh} bo gen | ngay: {c} tren {nn} | Fisher mot phia p {p1:.4f}")
print(f"do phu o: trung vi hoi cuu {A[A.hoi_cuu].do_phu.median():.3f}, ngay {A[~A.hoi_cuu].do_phu.median():.3f} | Mann Whitney mot phia p {p2:.4f}")
print("\n" + "=" * 30 + " cham du doan")
if nh < 30 or nn < 30:
    for m_ in ("FS1 (tin 30)", "FS2 (tin 35)", "FS4 (tin 60)"):
        print(f"{m_}: KHONG PHAI PHEP THU | hoi cuu {nh}, ngay {nn}")
else:
    print(f"FS1 (tin 30): {'DAT' if p1 < 0.05 else 'TRUOT'} | hoi cuu {a}/{nh}, ngay {c}/{nn}, p {p1:.4f}")
    print(f"FS2 (tin 35): {'DAT' if p2 < 0.05 else 'TRUOT'} | p {p2:.4f}")
    ti = (a + c) / (nh + nn)
    print(f"FS4 (tin 60): {'DAT' if 0.03 <= ti <= 0.15 else 'TRUOT'} | {a + c} tren {nh + nn} bo gen, {ti:.4f}")
nb = M.bo_gen.nunique()
if nb < 60:
    print(f"FS3 (tin 70): KHONG PHAI PHEP THU | {nb} bo gen moi")
else:
    nv = int(M.muc.isin(["vet", "vang"]).sum())
    print(f"FS3 (tin 70): {'DAT' if nv == 0 else 'TRUOT'} | {nv} o goi dung moi o muc vet hoac vang")
o2, p_hai = fisher_exact([[a, nh - a], [c, nn - c]], alternative="two-sided")
print(f"\nhau nghiem: Fisher hai phia cho chieu nguoc lai p {p_hai:.4f}")
print("bo gen ngay co plasmid duoi muc mot ban sao, theo nam:", sorted(int(s.loc[k].year) for k in G[(~G.hoi_cuu) & G.duoi].index))
