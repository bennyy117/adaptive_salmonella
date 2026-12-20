"""Dot CY: mo hinh bo sot dung nhung bo gen ma luat bo sot khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_cy.py > results/gr1_era_20261209/part_cy_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_CY.md. Ngan sach, nhan va danh muc chep tu part_cq.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
E8 = ROOT / "results/gr1_era_20261208"
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
LUAT = {d: pd.Series(K.rule_pred(Xfam, CAT, d), index=s.index) for d in GD}
NGUON = {"da cong bo": ROOT / "results/gr1_gcn/classification_{}_test_predictions.csv",
         "CF": E8 / "cf_identity/{}_test_predictions.csv",
         "CL": E8 / "cl_identity_amr/{}_test_predictions.csv",
         "CX chi ho gene": OUT / "cx_ho_gene/{}_test_predictions.csv"}

rows, chi_tiet = [], []
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if not p.exists():
            continue
        g = pd.read_csv(p, dtype={"genome_id": str}).set_index("genome_id")
        lab = Y[d].reindex(g.index); keep = lab.notna().to_numpy()
        ids = g.index[keep].to_numpy()
        t = lab.to_numpy()[keep] == 1
        pg = g.probability.to_numpy()[keep]
        lu = LUAT[d].reindex(ids).to_numpy()
        k = int(lu.sum())
        # tap mo hinh goi: k diem cao nhat, dong diem pha bang khoa bo gen tang dan (luat chot truoc)
        thu_tu = np.lexsort((ids, -pg))
        mo = np.zeros(len(ids), bool); mo[thu_tu[:k]] = True
        sot_luat = set(ids[t & ~lu]); sot_mo = set(ids[t & ~mo])
        hop = lu | mo
        rows.append(dict(mo_hinh=nm, thuoc=d, n=len(ids), R=int(t.sum()), k=k,
                         chong=int((lu & mo).sum()), FN_luat=len(sot_luat), FN_mo=len(sot_mo),
                         FN_ca_hai=len(sot_luat & sot_mo), chi_luat=len(sot_luat - sot_mo), chi_mo=len(sot_mo - sot_luat),
                         k_hop=int(hop.sum()), FN_hop=int((t & ~hop).sum())))
        for i in sorted(sot_luat | sot_mo):
            chi_tiet.append(dict(mo_hinh=nm, thuoc=d, bo_gen=i, luat_bo_sot=i in sot_luat, mo_bo_sot=i in sot_mo,
                                 diem=float(pg[list(ids).index(i)])))
T = pd.DataFrame(rows)
T.to_csv(OUT / "cy_cung_bo_gen.csv", index=False)
pd.DataFrame(chi_tiet).to_csv(OUT / "cy_bo_gen_bo_sot.csv", index=False)
pd.set_option("display.width", 220)
print(T.to_string(index=False))
G = T.groupby("mo_hinh").agg(so_thuoc=("thuoc", "size"), R=("R", "sum"), k=("k", "sum"), chong=("chong", "sum"),
                             FN_luat=("FN_luat", "sum"), FN_mo=("FN_mo", "sum"), FN_ca_hai=("FN_ca_hai", "sum"),
                             chi_luat=("chi_luat", "sum"), chi_mo=("chi_mo", "sum"),
                             k_hop=("k_hop", "sum"), FN_hop=("FN_hop", "sum"))
G["ti_chong"] = G.chong / G.k
G["goi_them"] = G.k_hop - G.k
print("\ngop qua nam thuoc:\n" + G.round(4).to_string())

print("\n" + "=" * 30, "cham du doan")
if "CL" in G.index and G.at["CL", "so_thuoc"] == 5:
    r = G.at["CL", "ti_chong"]
    print(f"CY1 du doan: CL chong voi tap luat goi it nhat 0,90 -> {r:.4f} -> {'dat' if r >= 0.90 else 'TRUOT'}")
    khac = int(G.at["CL", "chi_luat"] + G.at["CL", "chi_mo"])
    print(f"CY2 du doan: hai tap bo sot khong trung khop hoan toan -> lech {khac} bo gen -> {'dat' if khac > 0 else 'TRUOT'}")
    ch = int(G.at["CL", "FN_ca_hai"])
    print(f"CY3 du doan: trong 5 ca luat bo sot, CL cung bo sot it nhat 3 -> {ch} -> {'dat' if ch >= 3 else 'TRUOT'}")
    bat = int(G.at["CL", "FN_luat"] - G.at["CL", "FN_hop"]); gia = int(G.at["CL", "goi_them"])
    ok = bat >= 1 and gia <= 20
    print(f"CY4 du doan: hop bat them it nhat 1 ca luat bo sot, gia nhieu nhat 20 lan goi -> bat {bat}, goi them {gia} -> "
          f"{'dat' if ok else 'TRUOT'}")
else:
    print("CY1 toi CY4: CL chua du nam thuoc, chua cham")
if "da cong bo" in G.index and G.at["da cong bo", "so_thuoc"] == 5:
    r0 = G.at["da cong bo", "ti_chong"]
    print(f"CY5 du doan: GCN da cong bo chong duoi 0,50 -> {r0:.4f} -> {'dat' if r0 < 0.50 else 'TRUOT'}")
