"""Kiem toan doc lap dot AG, phan 4: nhan co nguon 'kieu_hinh' la phep do lab hay du doan cua may.

  /c/Python313/python.exe code/gr1_audit/audit_ag_4_nguon.py > results/gr1_audit_20261208/ag_4_nguon_console.txt

Doi chieu tung o (bo gen x thuoc) cua bang nhan dang dung voi external_amr_raw.csv (chi DOC).
"""
from collections import Counter, defaultdict

import numpy as np

import audit_ag_lib as L

L.utf8()
D = L.Ngoai()
hr, raw = L.doc_csv(L.ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv")
ci = {c: i for i, c in enumerate(hr)}
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL",
       "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET"}
lab = defaultdict(list)     # (genome, thuoc) -> [(phuong phap, kieu hinh, co MIC)]
may = defaultdict(list)
for r in raw:
    d = TEN.get(r[ci["antibiotic"]])
    if d is None:
        continue
    k = (r[ci["genome_id"]], d)
    if r[ci["evidence"]] == "Laboratory Method":
        lab[k].append((r[ci["laboratory_typing_method"]] or "khong ghi", r[ci["resistant_phenotype"]], r[ci["measurement_value"]] != ""))
    elif r[ci["evidence"]] == "Computational Method":
        may[k].append((r[ci["computational_method"]], r[ci["resistant_phenotype"]]))

print("Nhan co nguon 'kieu_hinh' trong cohort ngoai 2.518 bo gen, 7 thuoc chinh:")
tong = co_lab = trung = chi_may = 0
pp = Counter()
for d in L.THUOC_CHINH:
    j = D.cot(d)
    n_d = lab_d = trung_d = 0
    for i, k in enumerate(D.khoa):
        if D.nguon[i, j] != "kieu_hinh":
            continue
        n_d += 1
        recs = [x for x in lab.get((k, d), []) if x[1] in ("Resistant", "Susceptible")]
        if recs:
            lab_d += 1
            ph = {x[1] for x in recs}
            muon = "Resistant" if D.Y[i, j] == 1 else "Susceptible"
            trung_d += int(ph == {muon})
            pp["+".join(sorted({x[0] for x in recs}))] += 1
        elif may.get((k, d)):
            chi_may += 1
    tong += n_d; co_lab += lab_d; trung += trung_d
    print(f"  {d}: {n_d} o 'kieu_hinh' | co ban ghi 'Laboratory Method' kem chu S hoac R: {lab_d} | nhan trung voi ban ghi lab do: {trung_d}")
print(f"  TONG: {tong} o | co ban ghi lab kem S/R: {co_lab} = {co_lab / tong:.4f} | nhan trung ban ghi lab: {trung} | chi co ban ghi may: {chi_may}")
print(f"  phuong phap lab cua cac o do: {dict(pp)}")
print("Nhan co nguon 'MIC':")
tong = co = 0
for d in L.THUOC_CHINH:
    j = D.cot(d)
    for i, k in enumerate(D.khoa):
        if D.nguon[i, j] == "MIC":
            tong += 1
            co += int(any(x[2] for x in lab.get((k, d), [])))
print(f"  {tong} o | co ban ghi lab kem gia tri MIC: {co} = {co / tong:.4f}")
print("=> trong bang external_labels_lab_plus_mic_clsi, 'kieu_hinh' la chu S/R cua mot ban ghi 'Laboratory Method' (broth, agar, disk),")
print("   KHONG phai du doan XGBoost. Con so 75,9 phan tram la ti le o chi co nhan may trong bang nhan CU (external_labels.csv), khong phai trong nhom nay.")

# 15 o 'kieu_hinh' khong co ban ghi 'Laboratory Method' kem S/R: nhan cua chung den tu dau
trong = defaultdict(list)
for r in raw:
    d = TEN.get(r[ci["antibiotic"]])
    if d and r[ci["evidence"]] == "" and r[ci["resistant_phenotype"]] in ("Resistant", "Susceptible"):
        trong[(r[ci["genome_id"]], d)].append((r[ci["laboratory_typing_method"]] or "khong ghi", r[ci["resistant_phenotype"]]))
n15 = khop15 = 0
pp15 = Counter()
for d in L.THUOC_CHINH:
    j = D.cot(d)
    for i, k in enumerate(D.khoa):
        if D.nguon[i, j] != "kieu_hinh":
            continue
        if [x for x in lab.get((k, d), []) if x[1] in ("Resistant", "Susceptible")]:
            continue
        n15 += 1
        recs = trong.get((k, d), [])
        muon = "Resistant" if D.Y[i, j] == 1 else "Susceptible"
        khop15 += int(bool(recs) and {x[1] for x in recs} == {muon})
        for x in recs:
            pp15[x[0]] += 1
print(f"{n15} o con lai: co ban ghi voi cot evidence TRONG (khong phai 'Computational Method') kem dung chu S/R cua nhan: {khop15} | phuong phap ghi trong cac ban ghi do: {dict(pp15)}")
n_may = sum(1 for d in L.THUOC_CHINH for i, k in enumerate(D.khoa)
            if D.nguon[i, D.cot(d)] == "kieu_hinh" and not lab.get((k, d)) and not trong.get((k, d)))
print(f"so o 'kieu_hinh' ma nhan chi co the den tu ban ghi may: {n_may}")
