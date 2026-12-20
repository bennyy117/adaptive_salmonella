"""Dot FU va FV (dem thu bon muoi): ban ghi lech serovar va o sai o cohort ngoai; nhom A co phai Typhimurium o muc doc tho khong.

  /c/Python313/python.exe -P code/gr1_era/part_fu_fv.py > results/lech_ban_ghi_20261228/part_fu_fv_console.txt

Moi dinh nghia chep tu results/lech_ban_ghi_20261228/PREREGISTRATION_FU_FV.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_ban_ghi_20261228"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 220)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
keys = [str(k) for k in Ye.index]
HSD = ROOT / "results/dong_20261227/ho_so"
co = [k for k in keys if (HSD / f"{k}.npz").exists()]
print(f"FU: bo gen ngoai co ho so: {len(co)} tren {len(keys)}")
B = np.stack([np.unpackbits(np.load(HSD / f"{k}.npz")["co"])[:200_000].astype(np.float32) for k in co])
n = B.sum(axis=1)
sv = np.array([SV.get(k, "") for k in co])
d_same = np.full(len(co), np.nan)
for s in np.unique(sv):
    idx = np.flatnonzero(sv == s); Bs = B[idx]; ns = n[idx]
    Dm = (ns[:, None] + ns[None, :] - 2 * (Bs @ Bs.T)) / Bs.shape[1]
    np.fill_diagonal(Dm, np.inf)
    d_same[idx] = Dm.min(axis=1)
G = pd.DataFrame({"bo_gen": co, "serovar": sv, "so_kmer": n.astype(int), "d_cung_serovar": d_same})
G["lech"] = (G.d_cung_serovar > 0.05) | (G.so_kmer < 100_000)
W = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
W = set(W[W.cohort == "ngoai"].bo_gen)
trong = {k for k in keys if ALS.get(k, "") == ""}
coR = set()
for d in K.PRIMARY:
    if d in Ye.columns:
        y = Ye[d].dropna(); coR |= {str(k) for k, a in zip(y.index, y.to_numpy() > 0) if a}
Z = trong & coR
G["o_sai"] = G.bo_gen.isin(W); G["Z"] = G.bo_gen.isin(Z)
G.to_csv(OUT / "fu_bo_gen.csv", index=False)
print(f"ban ghi lech serovar: {int(G.lech.sum())} tren {len(G)} ({G.lech.mean():.4f}) | theo serovar: {G.groupby('serovar').lech.sum().to_dict()}")
print(f"bo gen co o sai: {int(G.o_sai.sum())} | trong do lech: {int((G.o_sai & G.lech).sum())}")
print("\nbo gen co o sai ma lech serovar:")
print(G[G.o_sai & G.lech][["bo_gen", "serovar", "so_kmer", "d_cung_serovar", "Z"]].to_string(index=False))


def fis(df):
    a = int((df.o_sai & df.lech).sum()); b = int((df.o_sai & ~df.lech).sum()); c = int((~df.o_sai & df.lech).sum()); d = int((~df.o_sai & ~df.lech).sum())
    o, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    return a, a + b, c, c + d, o, p


a1 = fis(G); a2 = fis(G[~G.Z])
print(f"\nFU1 (moi bo gen): lech o bo gen co o sai {a1[0]}/{a1[1]}, o bo gen khong co {a1[2]}/{a1[3]} | OR {a1[4]:.2f} | p {a1[5]:.4f}")
print(f"FU2 (bo Z): lech o bo gen co o sai {a2[0]}/{a2[1]}, o bo gen khong co {a2[2]}/{a2[3]} | OR {a2[4]:.2f} | p {a2[5]:.4f}")

# ---------- FV
def bd(f):
    return np.array([int(x) for x in f.read_text(encoding="utf-8").strip().split(",")])


def chi_so(h):
    return float((np.arange(71) * h).sum() / (70 * h.sum())), float(h[:7].sum() / h.sum())


fq = pd.read_csv(ROOT / "results/doc_tho_20261225/danh_sach_fq_fr.csv", dtype=str)
dc_keys = [(ROOT / "results/doc_tho_20261225/ket_qua_fq", k) for k in fq[(fq.nhom == "fq") & (fq.cohort == "noi")].bo_gen.unique()]
dc_keys += [(ROOT / "results/doc_tho_20261226/ket_qua_fs", k) for k in pd.read_csv(ROOT / "results/doc_tho_20261226/danh_sach_fs.csv", dtype=str).bo_gen.unique()]


def mds_ok(d, k):
    df = pd.read_csv(d / f"{k}.csv")
    return int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()) >= 50


DC = pd.DataFrame([dict(bo_gen=k, khop=chi_so(bd(d / f"{k}_hist.csv"))[0], la=chi_so(bd(d / f"{k}_hist.csv"))[1]) for d, k in dc_keys
                   if (d / f"{k}_hist.csv").exists() and mds_ok(d, k)])
A = pd.read_csv(OUT / "ena_run_fv.tsv", sep="\t", dtype=str)
FA = pd.DataFrame([dict(bo_gen=r.bo_gen, specimen=r.specimen_id, khop=chi_so(bd(OUT / "ket_qua_fv" / f"{r.bo_gen}_hist.csv"))[0],
                        la=chi_so(bd(OUT / "ket_qua_fv" / f"{r.bo_gen}_hist.csv"))[1]) for _, r in A.iterrows()
                   if (OUT / "ket_qua_fv" / f"{r.bo_gen}_hist.csv").exists() and mds_ok(OUT / "ket_qua_fv", r.bo_gen)])
FA.to_csv(OUT / "fv_nhom_a.csv", index=False); DC.to_csv(OUT / "fv_doi_chung.csv", index=False)
print(f"\nFV: doi chung {len(DC)} bo gen: do khop LT2 nho nhat {DC.khop.min():.4f}, trung vi {DC.khop.median():.4f}, lon nhat {DC.khop.max():.4f} | doc la lon nhat {DC.la.max():.4f}")
print(FA.sort_values("khop").to_string(index=False))

print("\n" + "=" * 30 + " cham du doan")
if len(G) < 2400:
    for m_ in ("FU1 (tin 55)", "FU2 (tin 35)", "FU3 (tin 65)"):
        print(f"{m_}: KHONG PHAI PHEP THU | {len(G)} bo gen co ho so")
else:
    print(f"FU1 (tin 55): {'DAT' if a1[5] < 0.05 else 'TRUOT'} | p {a1[5]:.4f}")
    print(f"FU2 (tin 35): {'DAT' if a2[5] < 0.05 else 'TRUOT'} | p {a2[5]:.4f}")
    print(f"FU3 (tin 65): {'DAT' if 0.01 <= G.lech.mean() <= 0.06 else 'TRUOT'} | {G.lech.mean():.4f}")
if len(FA) < 14 or len(DC) < 100:
    for m_ in ("FV1 (tin 75)", "FV2 (tin 85)"):
        print(f"{m_}: KHONG PHAI PHEP THU | nhom A {len(FA)}, doi chung {len(DC)}")
else:
    ok1 = bool(((FA.khop >= DC.khop.min()) & (FA.khop <= DC.khop.max())).all())
    print(f"FV1 (tin 75): {'DAT' if ok1 else 'TRUOT'} | nhom A trong khoang doi chung: {int(((FA.khop >= DC.khop.min()) & (FA.khop <= DC.khop.max())).sum())} tren {len(FA)}")
    ok2 = bool((FA.la <= DC.la.max()).all())
    print(f"FV2 (tin 85): {'DAT' if ok2 else 'TRUOT'} | doc la lon nhat cua nhom A {FA.la.max():.4f}, doi chung {DC.la.max():.4f}")
