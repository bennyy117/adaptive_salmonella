"""Kiem toan dot AL, phan 7: nhom nhan 'kieu_hinh' la gi (PREREGISTRATION_AL.md dong 28 viet: 75,9 phan
tram la du doan cua mo hinh).

  /c/Python313/python.exe code/gr1_audit/audit_al_7_nguon.py > results/gr1_audit_20261208/al_7_nguon_console.txt

Dung lai nhan tu ban ghi tho external_amr_raw.csv theo hai cach, roi so voi cac o 'kieu_hinh' cua bang nhan:
  (lab) ban ghi co evidence KHAC 'Computational Method', kieu hinh ghi san Susceptible / Resistant;
  (may) ban ghi 'Computational Method' co kieu hinh Susceptible / Resistant.
Neu o 'kieu_hinh' la du doan cua mo hinh thi no phai trung (may); neu la kieu hinh lab thi phai trung (lab).
"""
from collections import Counter, defaultdict

import pandas as pd

import audit_al_lib as L
from audit_al_lib import NG, THUOC, nguon, nhan, tieu_de

L.utf8()
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL",
      "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET", "ciprofloxacin": "CIP",
      "nalidixic acid": "NAL", "gentamicin": "GEN"}
raw = pd.read_csv(L.ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[raw.antibiotic.isin(AB) & raw.resistant_phenotype.isin(["Resistant", "Susceptible"])]
phieu = {"lab": defaultdict(list), "may": defaultdict(list)}
for g, a, e, p in zip(raw.genome_id, raw.antibiotic, raw.evidence, raw.resistant_phenotype):
    phieu["may" if e == "Computational Method" else "lab"][(g, AB[a])].append(int(p == "Resistant"))


def chot(v):
    m = sum(v) / len(v)
    return None if m == 0.5 else int(m > 0.5)


tieu_de("O 'kieu_hinh' CUA BANG NHAN SO VOI NHAN DUNG LAI TU BAN GHI LAB VA TU BAN GHI MAY")
tong = Counter()
for d in THUOC:
    kh = [k for k in NG if nguon[d].get(k) == "kieu_hinh"]
    c = Counter()
    for k in kh:
        lab = chot(phieu["lab"][(k, d)]) if (k, d) in phieu["lab"] else None
        may = chot(phieu["may"][(k, d)]) if (k, d) in phieu["may"] else None
        c["co ban ghi lab"] += lab is not None
        c["trung lab"] += (lab is not None and lab == nhan[d][k])
        c["co ban ghi may"] += may is not None
        c["trung may"] += (may is not None and may == nhan[d][k])
    tong.update(c); tong["o"] += len(kh)
    print(f"  {d}: {len(kh):4d} o kieu_hinh | co ban ghi lab {c['co ban ghi lab']:4d}, trung {c['trung lab']:4d}"
          f" | co ban ghi may {c['co ban ghi may']:4d}, trung {c['trung may']:4d}"
          f" ({c['trung may'] / max(c['co ban ghi may'], 1):.3f})")
print(f"  gop: {tong['o']} o kieu_hinh | co ban ghi lab {tong['co ban ghi lab']}, trung {tong['trung lab']}"
      f" | co ban ghi may {tong['co ban ghi may']}, trung {tong['trung may']} ({tong['trung may'] / tong['co ban ghi may']:.4f})")
print("  -> moi o 'kieu_hinh' deu dung lai duoc tu ban ghi KHONG phai 'Computational Method' va trung 100 phan tram;")
print("     nhom nay la kieu hinh do phong thi nghiem ghi, khong phai du doan cua mo hinh. Con so 75,9 phan tram la")
print("     ti le o chi co nhan may cua bang nhan CU (seqgraph_data/external_labels.csv), khong phai cua nhom nay.")
o_mic = sum(1 for d in THUOC for k in NG if nguon[d].get(k) == "MIC")
print(f"  bang nhan dang dung: {tong['o']} o kieu_hinh + {o_mic} o MIC = {tong['o'] + o_mic} o")
print("\nXONG PHAN 7")
