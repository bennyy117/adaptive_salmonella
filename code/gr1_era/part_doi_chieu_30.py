"""Hieu chinh dem thu ba muoi, cho deck 90 truy nguoc duoc."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")
d = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")
q = d[d.night == 30.0]
g = q[q.outcome.isin(["dat", "truot"])].copy()
g["ok"] = (g.outcome == "dat").astype(int); g["p"] = g.confidence / 100
print(f"dem 30: {len(q)} du doan, {len(g)} phep thu that, {int((1 - g.ok).sum())} truot, "
      f"{int((q.outcome == 'khong_phai_phep_thu').sum())} khong phai phep thu")
print(f"  do tin trung binh {g.confidence.mean():.1f}, ti le dat {g.ok.mean():.4f}, "
      f"truot ky vong {(1 - g.p).sum():.1f}, Brier {((g.p - g.ok) ** 2).mean():.4f}")
a = d[d.night >= 2]; ga = a[a.outcome.isin(["dat", "truot"])]
print(f"dem 2 toi 30: {len(ga)} phep thu that, {int((ga.outcome == 'truot').sum())} truot, "
      f"do tin trung binh {ga.confidence.mean():.1f}, ti le dat {(ga.outcome == 'dat').mean():.4f}")
T = pd.read_csv(ROOT / "results/gr1_era_20261217/eq_theo_nam.csv")
print(f"\nEQ, tach theo loai loi: bo sot {int(T.bo_sot.sum())} bat {int(T.bo_sot_bat.sum())} "
      f"({T.bo_sot_bat.sum()/T.bo_sot.sum():.4f}) | bao nham {int(T.bao_nham.sum())} bat "
      f"{int(T.bao_nham_bat.sum())} ({T.bao_nham_bat.sum()/T.bao_nham.sum():.4f})")
print(f"  ti le o bao nham trong tong o sai: ngoai {T.bao_nham.sum()/T.o_sai.sum():.4f}, "
      f"noi bo 11/49 = {11/49:.4f}")
print(f"  so nam duoc cham co it nhat mot o: {int((T.groupby('nam').o.sum() > 0).sum())}")

print()
EG = pd.read_csv(ROOT / "results/gr1_era_20261214/eg_tung_nam.csv")
EE = pd.read_csv(ROOT / "results/gr1_era_20261214/ee_co_chuyen_tiep.csv")
h = EE[EE.chi_bo_gen_mang_allele]
print(f"nen so sanh noi bo (dem 27): {int(EG.o.sum())} o, ti le o bi bat {h.o_bat.sum()/h.o.sum():.4f}, "
      f"{int(EG.o_sai_truoc.sum())} o sai truoc, {int(EG.o_do_lai.sum())} lan do lai, "
      f"{int(EG.o_sai_con.sum())} o sai con lai, gia "
      f"{EG.o_do_lai.sum()/(EG.o_sai_truoc.sum()-EG.o_sai_con.sum()):.1f}")
m = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402
Xe, _, _ = K.load_external()
nam = dict(zip(m.key.astype(str), pd.to_numeric(m.year, errors="coerce")))
co = [k for k in Xe.index if not pd.isna(nam.get(str(k), float("nan")))]
nams = sorted({int(nam[str(k)]) for k in co})
print(f"cohort ngoai: {len(co)} bo gen co nam tren {len(Xe)}, nam tu {min(nams)} toi {max(nams)}")
