# -*- coding: utf-8 -*-
"""audit docs_a, buoc 1: 157 bo gen ngoai KHONG co trong ma tran ho thong nhat.
Cau hoi: dong 'gyrA cho ciprofloxacin: 93 bo gen, 0 khang' cua deck 57 co con dung neu tinh ca 157 bo gen
bi roi khi noi bang (86 trong 87 ca khang CIP nam o do)?
Duong doc lap: doc thang external_determ.csv (NDARO, 2.675 bo gen) va external_qrdr.csv, khong qua cat.py."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 80); pd.set_option("display.max_rows", 400)

def keyed(p):
    f = pd.read_csv(p, dtype=str); f = f.set_index(f.columns[0]); f.index.name = "genome_id"; return f

lab = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv").apply(pd.to_numeric, errors="coerce")
src = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
meta = keyed(ROOT / "results/seqgraph_data/external_meta.csv")
det = keyed(ROOT / "results/seqgraph_data/external_determ.csv").apply(pd.to_numeric, errors="coerce").fillna(0)
qr = keyed(ROOT / "results/seqgraph_data/external_qrdr.csv").apply(pd.to_numeric, errors="coerce")
qres = keyed(ROOT / "results/seqgraph_data/external_qrdr_residues.csv")
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
ext = uni[uni.cohort == "external"].set_index("key").drop(columns="cohort").apply(pd.to_numeric)
for n, f in (("lab", lab), ("meta", meta), ("det", det), ("qrdr", qr), ("ext", ext)):
    assert not f.index.duplicated().any(), n
print("kich thuoc: nhan", lab.shape, "determ NDARO", det.shape, "qrdr", qr.shape, "ho thong nhat", ext.shape)
print("determ co du 2.675 khoa cua bang nhan:", int(lab.index.isin(det.index).sum()), "| qrdr:", int(lab.index.isin(qr.index).sum()))
inn = pd.Series(lab.index.isin(ext.index), index=lab.index)

# --- ho lien quan CIP trong determ NDARO: cot gyrA, parC, Quinolone/qnrS (qnr); oqx va aac6Ib-cr khong co cot
print("cot NDARO lien quan quinolone:", [c for c in det.columns if c.lower().startswith(("gyr", "par", "qnr", "quinolone", "oqx"))])
g = det["gyrA"] > 0; p = det["parC"] > 0; q = (det["Quinolone"] > 0) | (det["qnrS"] > 0)
y = lab["CIP"]
print("\n=== CIP, ca bang 2.675 (determ NDARO), tach theo co/khong trong ma tran thong nhat")
for name, m in (("trong ma tran (2.518)", inn), ("bi roi (157)", ~inn), ("ca bang", inn | ~inn)):
    yy = y[m].dropna(); idx = yy.index
    solo = g[idx] & ~p[idx] & ~q[idx]
    none = ~g[idx] & ~p[idx] & ~q[idx]
    print(f"  {name}: nhan {len(yy)} | khang {int(yy.sum())} | gyrA mot minh (NDARO) {int(solo.sum())}, khang {int(yy[solo].sum())}"
          f" | gyrA+parC {int((g[idx] & p[idx]).sum())}, khang {int(yy[g[idx] & p[idx]].sum())}"
          f" | qnr {int(q[idx].sum())}, khang {int(yy[q[idx]].sum())} | khong mang gi {int(none.sum())}, khang {int(yy[none].sum())}")

# --- cung cau hoi, dung bang QRDR (vi tri 83, 87 cua gyrA; 80, 84 cua parC)
print("\n=== cung cau hoi theo bang QRDR (so dot bien gyrA 83/87; parC 80/84)")
ng = (qr["gyrA_83_mut"].fillna(0) + qr["gyrA_87_mut"].fillna(0)).reindex(lab.index)
npc = (qr["parC_80_mut"].fillna(0) + qr["parC_84_mut"].fillna(0)).reindex(lab.index)
tab = pd.DataFrame(dict(trong=inn, n_gyrA=ng, n_parC=npc, CIP=y, serovar=meta.serovar.reindex(lab.index), nguon=src["CIP"]))
t = tab.dropna(subset=["CIP"])
print(t.groupby(["trong", "n_gyrA", "n_parC"]).CIP.agg(n="size", khang="sum").to_string())
print("\nserovar cua 87 ca khang CIP:", t[t.CIP == 1].groupby(["trong", "serovar"]).size().to_dict())
print("nguon nhan cua 87 ca khang CIP:", t[t.CIP == 1].nguon.value_counts().to_dict())

# --- gyrA mot minh theo dung dinh nghia tap don cua du an nhung tren ca 2.675 (ho NDARO: gyrA, parC, qnr)
yy = y.dropna(); idx = yy.index
solo = g[idx] & ~p[idx] & ~q[idx]
print(f"\ntap don (gyrA, CIP) tren ca bang nhan 2.675, determ NDARO: n {int(solo.sum())} | khang {int(yy[solo].sum())} | ti le {yy[solo].mean():.4f}")
ins = inn[idx]
print(f"   trong do thuoc 2.518: n {int((solo & ins).sum())}, khang {int(yy[solo & ins].sum())} | thuoc 157 bi roi: n {int((solo & ~ins).sum())}, khang {int(yy[solo & ~ins].sum())}")
# doi chieu: tap don (gyrA, CIP) theo ma tran thong nhat (so cua deck: 93, 0)
FAM_CIP = ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"]
y2 = y.reindex(ext.index).dropna(); E = ext.loc[y2.index]
solo_u = (E["gyrA"] > 0) & (E[[f for f in FAM_CIP if f != "gyrA"]].max(axis=1) == 0)
print(f"tap don (gyrA, CIP) theo ma tran thong nhat: n {int(solo_u.sum())} | khang {int(y2[solo_u].sum())}  (deck 57: 93 va 0)")
# 86 ca khang CIP bi roi mang gi
drop_R = t[(t.CIP == 1) & (~t.trong)]
print("\n86 ca khang CIP bi roi, theo (so dot bien gyrA, so dot bien parC):", drop_R.groupby(["n_gyrA", "n_parC"]).size().to_dict())
print("   residue:", qres.reindex(drop_R.index).value_counts().head(6).to_dict())
# luat CIP cua danh muc goc va danh muc sua tren ca 2.675 (ho NDARO)
for name, call in (("goc (qnr, gyrA, parC)", g | p | q), ("sua (qnr, parC)", p | q)):
    c = call[idx]; yb = yy == 1
    print(f"luat CIP {name}, ca bang: bo sot {int((yb & ~c).sum())} tren {int(yb.sum())} | bao nham {int((~yb & c).sum())} tren {int((~yb).sum())}")
    for nm, mm in (("2.518", ins), ("157", ~ins)):
        print(f"     rieng {nm}: bo sot {int((yb & ~c & mm).sum())} tren {int((yb & mm).sum())} | bao nham {int((~yb & c & mm).sum())} tren {int((~yb & mm).sum())}")
