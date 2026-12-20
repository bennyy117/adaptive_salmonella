"""Dot AU: hai bo gen khong nhay ciprofloxacin ma QRDR kieu dai (dem thu sau).

  python code/gr1_catalog/part_au.py > results/gr1_catalog_20261208/part_au_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AU.md.
"""
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 200)

T = pd.read_csv(OUT / "as_bo_gen.csv", dtype=str)
T = T.set_index(T.columns[0])
for c in ("n_dot", "n_pmqr", "n_qd"):
    T[c] = pd.to_numeric(T[c], errors="coerce")
# ghep sua nhu part_as2.py: bang QRDR mo rong ghi khoa sau khi doc thanh so thuc (mat so 0 cuoi, 13 khoa
# trung); ghep theo gia tri so thuc, bo moi khoa trung va moi cap khoa cua bang nhan dung nhau
g2 = pd.read_csv(OUT / "as2_ghep_sua.csv", dtype=str).set_index("genome_id")
T["n_dot"] = pd.to_numeric(g2.n_dot2.reindex(T.index), errors="coerce")
q = pd.read_csv(ROOT / "results/external_qrdr_extended.csv", dtype=str)
q = q.set_index(q.columns[0]); q = q[~q.index.duplicated(keep=False)].apply(pd.to_numeric, errors="coerce")
qf = pd.Series(q.index, index=[float(k) for k in q.index]); qf = qf[~qf.index.duplicated(keep=False)]
fl = pd.Series([float(k) for k in T.index], index=T.index)
dung = set(fl[fl.duplicated(keep=False)].index)
ex = pd.DataFrame([q.loc[qf[fl[k]]].values if (k not in dung and fl[k] in qf.index) else [float("nan")] * q.shape[1]
                   for k in T.index], index=T.index, columns=q.columns)
mo = (ex.gyrB_qrdrwin_diffs >= 1) | (ex.parE_qrdrwin_diffs >= 1)
co_du = ex.gyrB_qrdrwin_diffs.notna() & ex.parE_qrdrwin_diffs.notna()
print(f"bo gen co du hai cot cua so QRDR: {int(co_du.sum())} | co dot bien QRDR mo rong: {int(mo.sum())}")

print("\n" + "=" * 30, "hai bo gen cua dot AS")
hai = ["28901.8326", "590.14817"]
cols = ["gyrB_qrdrwin_diffs", "parE_qrdrwin_diffs", "gyrB_variant", "parE_variant", "marR_variant", "acrR_variant"]
print(pd.concat([T.loc[hai, ["serovar", "st", "cip", "nal", "n_dot", "n_pmqr"]], ex.loc[hai, cols]], axis=1).to_string())
k1 = int(mo.reindex(hai).fillna(False).sum())
print(f"AU1 du doan: it nhat mot trong hai bo gen co dot bien QRDR mo rong -> {k1} tren 2 -> {'dat' if k1 >= 1 else 'TRUOT'}")

print("\n" + "=" * 30, "nhom QRDR bon vi tri kieu dai, khong gene plasmid, co lop NAL theo MIC")
W = T[(T.n_dot == 0) & (T.n_pmqr == 0) & T.nal.notna() & co_du]
print(pd.crosstab(W.nal.rename("NAL_MIC"), mo.reindex(W.index).rename("dot_bien_mo_rong")).to_string())
R_ = W[W.nal == "R"]
k2 = int(mo.reindex(R_.index).sum())
print(f"AU2 du doan: trong bo gen khang NAL o nhom ay, khong qua 10 phan tram co dot bien QRDR mo rong -> "
      f"{k2} tren {len(R_)} = {k2 / max(len(R_), 1):.4f} -> {'dat' if len(R_) and k2 / len(R_) <= 0.10 else 'TRUOT'}")
print("  serovar cua cac bo gen khang NAL o nhom ay:", R_.serovar.value_counts().to_dict())

print("\n" + "=" * 30, "cac bo gen mang dot bien QRDR mo rong")
print(pd.concat([T.loc[mo[mo].index, ["serovar", "st", "cip", "nal", "n_dot", "n_pmqr", "chu_cip"]],
                 ex.loc[mo[mo].index, ["gyrB_qrdrwin_diffs", "parE_qrdrwin_diffs"]]], axis=1).to_string())
