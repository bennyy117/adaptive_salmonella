"""Kiem toan dot AL, phan 6: cau 'CIP va NAL la thuoc dot bien, danh muc o do gan nhu chi sinh bao nham'.

  /c/Python313/python.exe code/gr1_audit/audit_al_6_cipnal.py > results/gr1_audit_20261208/al_6_cipnal_console.txt

Tinh luat goc va luat sua cho rieng CIP va NAL o ca hai cohort, va dem xem o khang CIP / NAL mang gi:
dot bien (gyrA, parC) hay gene thu nhan (qnr, aac6Ib-cr, oqx).
"""
from collections import Counter

import audit_al_lib as L
from audit_al_lib import GOC, MI, MX, NB, NB_ROWS, NG, SUA, cham, nhan, nhan_nb, tieu_de

L.utf8()
DOT_BIEN = {"gyrA", "parC"}
THU_NHAN = {"qnr", "aac6Ib-cr", "oqx"}

tieu_de("LUAT TREN CIP VA NAL, HAI COHORT")
for ten, keys, nh, mg in (("ngoai", NG, nhan, MX), ("noi bo", NB, nhan_nb, MI)):
    for tdm, dm in (("goc", GOC), ("sua", SUA)):
        _, th = cham(keys, nh, mg, dm, thuoc=["CIP", "NAL"])
        for d in ("CIP", "NAL"):
            c = th[d]
            S = c["n"] - c["R"]
            print(f"  {ten:6s} danh muc {tdm:3s} {d}: {c['n']:4d} o, {c['R']:3d} khang | bat {c['TP']:3d}, bo sot {c['FN']:2d}"
                  f" ({c['FN'] / max(c['R'], 1):.3f}) | bao nham {c['FP']:3d} tren {S} o nhay ({c['FP'] / max(S, 1):.4f})"
                  f" | trong cac lan luat goi khang, dung {c['TP']}/{c['TP'] + c['FP']}")

tieu_de("O KHANG CIP / NAL MANG GI")
for ten, keys, nh, mg in (("ngoai", NG, nhan, MX), ("noi bo", NB, nhan_nb, MI)):
    for d in ("CIP", "NAL"):
        R = [k for k in keys if nh[d].get(k) == 1]
        c = Counter()
        for k in R:
            db = bool(mg[k] & DOT_BIEN); tn = bool(mg[k] & THU_NHAN)
            c["ca dot bien lan gene thu nhan" if db and tn else "chi dot bien (gyrA / parC)" if db else
              "chi gene thu nhan (qnr / aac6Ib-cr / oqx)" if tn else "khong mang gi duoc liet"] += 1
        print(f"  {ten:6s} {d}: {len(R)} o khang -> {dict(c)}")
print("  o khang CIP noi bo, tung bo gen:")
for k in NB:
    if nhan_nb["CIP"][k]:
        print(f"     {NB_ROWS[k]['Specimen ID']:12s} {sorted(MI[k] & (DOT_BIEN | THU_NHAN))}")
print("\nXONG PHAN 6")
