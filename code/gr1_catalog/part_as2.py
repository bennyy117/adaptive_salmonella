"""Dot AS, phan hai: sua phep ghep khoa voi cac bang QRDR roi tinh lai moi dai luong da chot (dem thu sau).

  python code/gr1_catalog/part_as2.py > results/gr1_catalog_20261208/part_as2_console.txt

Loi tim ra sau khi chay part_as.py: ba bang QRDR (external_qrdr_residues.csv, external_qrdr.csv,
external_qrdr_extended.csv) duoc ghi ra sau khi khoa bo gen bi doc thanh so thuc, nen 263 khoa mat so 0 o
cuoi ('108619.140' thanh '108619.14') va khong ghep duoc voi bang nhan; part_as.py da coi 263 bo gen ay la
"khong co du lieu QRDR". Phep ghep sua: voi moi khoa cua bang nhan, tim dong QRDR co CUNG GIA TRI SO THUC.
Cap khoa cua bang nhan dung vao nhau khi doc thanh so thuc (vi du 149539.349 va 149539.3490) thi khong biet
dong QRDR la cua bo nao, nen BO ca hai. Dinh nghia cua PREREGISTRATION_AS.md khong doi.
"""
import importlib.util
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)


def keyed(path):
    f = pd.read_csv(path, dtype=str)
    return f.set_index(f.columns[0])


T = keyed(OUT / "as_bo_gen.csv")
for c in ("n_dot", "n_pmqr", "n_qd"):
    T[c] = pd.to_numeric(T[c], errors="coerce")
keys = T.index
fl = pd.Series([float(k) for k in keys], index=keys)
dung = fl[fl.duplicated(keep=False)].index
print(f"bang nhan {len(keys)} khoa | cap khoa dung nhau khi doc thanh so thuc: {len(dung) // 2} cap ({len(dung)} khoa), bo")


def ghep(path):
    q = keyed(path)
    q = q[~q.index.duplicated(keep=False)]          # dong trung khoa ngay trong bang: khong biet cua ai
    qf = pd.Series(q.index, index=[float(k) for k in q.index])
    qf = qf[~qf.index.duplicated(keep=False)]
    out = pd.DataFrame(index=keys, columns=q.columns, dtype=object)
    for k in keys:
        if k in dung:
            continue
        f = fl[k]
        if f in qf.index:
            out.loc[k] = q.loc[qf[f]].values
    return out


qr = ghep(ROOT / "results/seqgraph_data/external_qrdr_residues.csv")
cu = keyed(ROOT / "results/seqgraph_data/external_qrdr_residues.csv").reindex(keys)
WT = {"gyrA_83": "S", "gyrA_87": "D", "parC_80": "S", "parC_84": "E"}
du_moi = qr[list(WT)].notna().all(axis=1); du_cu = cu[list(WT)].notna().all(axis=1)
print(f"co du bon vi tri QRDR: ghep cu {int(du_cu.sum())} | ghep sua {int(du_moi.sum())}")
n_dot = sum((qr[c].notna() & (qr[c] != w)).astype(int) for c, w in WT.items()).where(du_moi)
T["n_dot2"] = n_dot
T["n_qd2"] = T.n_dot2 + T.n_pmqr
T["luat2"] = np.select([T.n_qd2 == 0, T.n_qd2 == 1, T.n_qd2 >= 2], ["S", "I", "R"], default="?")
T.loc[T.n_qd2.isna(), "luat2"] = "?"


def cat_qd(x):
    return np.where(x.isna(), "khong co", np.where(x >= 3, "tu 3", x.astype("Int64").astype(str)))


M = T[T.cip.notna() & T.n_qd2.notna()].copy()
print(f"\ntap cham chinh, ghep sua: {len(M)} bo gen (ghep cu 1.518) | trong cohort "
      f"{int((M.trong_cohort == 'True').sum())} | bi rot {int((M.trong_cohort != 'True').sum())}")
print("=" * 30, "bang 1, n_qd so voi lop MIC CIP, ghep sua")
print(pd.crosstab(pd.Series(cat_qd(M.n_qd2), index=M.index, name="n_qd"), M.cip.rename("lop_MIC"))
      .reindex(columns=["S", "I", "R"], fill_value=0).to_string())
for ten, sub in (("trong cohort", M[M.trong_cohort == "True"]), ("bi rot", M[M.trong_cohort != "True"])):
    print(f"--- {ten}")
    print(pd.crosstab(pd.Series(cat_qd(sub.n_qd2), index=sub.index, name="n_qd"), sub.cip.rename("lop_MIC"))
          .reindex(columns=["S", "I", "R"], fill_value=0).to_string())

acc = float((M.luat2 == M.cip).mean())
print(f"\nAS1, ghep sua: trung lop MIC {acc:.4f} ({int((M.luat2 == M.cip).sum())} tren {len(M)}) -> "
      f"{'dat' if acc >= 0.97 else 'TRUOT'}")
ns = M.cip.isin(["I", "R"]); call = M.n_qd2 >= 1
sen = float((ns & call).sum() / ns.sum()); spe = float((~ns & ~call).sum() / (~ns).sum())
print(f"AS2, ghep sua: do nhay {sen:.4f} ({int((ns & call).sum())}/{int(ns.sum())}), do dac hieu {spe:.4f} "
      f"({int((~ns & ~call).sum())}/{int((~ns).sum())}) -> {'dat' if sen >= 0.90 and spe >= 0.99 else 'TRUOT'}")
R_ = M.cip == "R"; k3 = int((R_ & (M.n_qd2 >= 2)).sum())
print(f"AS3, ghep sua: {k3} tren {int(R_.sum())} bo gen khang co n_qd tu 2 -> "
      f"{'dat' if int(R_.sum()) and k3 / R_.sum() >= 0.80 else 'TRUOT'}")
one = M.n_qd2 == 1; k4 = int((one & R_).sum())
print(f"AS4, ghep sua: {k4} tren {int(one.sum())} bo gen mot yeu to la khang -> "
      f"{'dat' if int(one.sum()) and k4 / one.sum() <= 0.10 else 'TRUOT'}")
d1 = (M.n_dot2 == 1) & (M.n_pmqr == 0); k5 = int((d1 & ns).sum())
print(f"AS5, ghep sua: {k5} tren {int(d1.sum())} bo gen mot dot bien la khong nhay -> "
      f"{'dat' if int(d1.sum()) and k5 / d1.sum() >= 0.85 else 'TRUOT'}")
N = T[T.nal.notna() & T.n_qd2.notna()]
a1 = N[(N.n_dot2 == 1) & (N.n_pmqr == 0)]; a2 = N[(N.n_dot2 == 0) & (N.n_pmqr >= 1)]
f1 = float((a1.nal == "R").mean()); f2 = float((a2.nal == "R").mean())
print(f"AS6, ghep sua: NAL mot dot bien {int((a1.nal == 'R').sum())}/{len(a1)} = {f1:.4f}; chi PMQR "
      f"{int((a2.nal == 'R').sum())}/{len(a2)} = {f2:.4f} -> {'dat' if f1 >= 0.90 and f2 <= 0.5 else 'TRUOT'}")

print("\n" + "=" * 30, "nhom khang theo chu (khong co lop MIC), ghep sua")
Rk = T.index[T.cip.isna() & (T.chu_cip == "R")]
print(f"{len(Rk)} bo gen | co du bon vi tri: {int(du_moi.reindex(Rk).sum())} | vi tri co gia tri:",
      qr.loc[Rk, list(WT)].notna().sum().to_dict())
print(qr.loc[Rk, list(WT)].fillna("-").value_counts().head(8).to_string())

print("\n" + "=" * 30, "cac bo gen lech o tap cham chinh, ghep sua")
for ten, q in (("khong nhay ma n_qd bang 0", (M.n_qd2 == 0) & M.cip.isin(["I", "R"])),
               ("nhay ma n_qd bang 1", (M.n_qd2 == 1) & (M.cip == "S")),
               ("n_qd bang 1 ma khang", (M.n_qd2 == 1) & (M.cip == "R")),
               ("n_qd tu 2", M.n_qd2 >= 2)):
    print(f"  {ten}: {list(M.index[q])}")
T[["n_dot2", "n_qd2", "luat2"]].to_csv(OUT / "as2_ghep_sua.csv")
