# -*- coding: utf-8 -*-
# verify_ah_C3_rederive_3_compare.py
# So tung o: (A) tep em tu tinh, (B) ah_cells.csv cua tac gia, (C) ah_38_cells.csv cua nguoi kiem toan.
# Chi doc. Chay SAU khi em da co so cua minh (verify_ah_C3_rederive_1_cells.csv).
import sys, csv
from collections import Counter
sys.stdout.reconfigure(encoding="utf-8")
ROOT = sys.argv[1] if len(sys.argv) > 1 else "C:/Users/naryl/Downloads/salmonella/salmonella"
A = {}
with open(ROOT + "/results/gr1_audit_20261208/verify_ah_C3_rederive_1_cells.csv", newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        A[(r["bo_gen"], r["thuoc"])] = dict(mic=float(r["mic"]), kg=r["khong_ho_cua_lop"] == "1", tran=float(r["tran"]))
B = {}; B_all = Counter()
with open(ROOT + "/results/gr1_catalog_20261208/ah_cells.csv", newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        B_all[r["loai"]] += 1
        if r["loai"] != "co_gene":
            B[(r["genome"], r["thuoc"])] = dict(mic=float(r["mic"]), kg=r["loai"] == "khong_gene")
C = {}
with open(ROOT + "/results/gr1_audit_20261208/ah_38_cells.csv", newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        C[(r["genome"], r["thuoc"])] = dict(mic=float(r["mic"]), kg=r["trong_20"] == "True")
print("so o bo sot: em", len(A), "| tac gia (loai khac co_gene)", len(B), "| nguoi kiem toan", len(C))
print("tac gia, dem theo loai:", dict(B_all))
print("tap khoa giong nhau: em = tac gia:", set(A) == set(B), "| em = nguoi kiem toan:", set(A) == set(C))
lech = 0
for k in sorted(A):
    a, b, c = A[k], B.get(k), C.get(k)
    if b is None or c is None or a["mic"] != b["mic"] or a["mic"] != c["mic"] or a["kg"] != b["kg"] or a["kg"] != c["kg"]:
        lech += 1
        print("  LECH:", k, a, b, c)
print("so o lech (MIC hoac nhan 'khong gene'):", lech)
for name, D in (("em", A), ("tac gia", B), ("nguoi kiem toan", C)):
    kg = {k: v for k, v in D.items() if v["kg"]}
    at = sum(1 for k, v in kg.items() if v["mic"] == A[k]["tran"])
    print(f"{name}: o khong gene = {len(kg)} tren {len({k[0] for k in kg})} bo gen | o tran = {at}/{len(kg)}")
