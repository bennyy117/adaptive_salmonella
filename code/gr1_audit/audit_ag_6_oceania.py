"""Kiem toan doc lap dot AG, phan 6: 265 bo gen chau Dai Duong duoc do bang phuong phap nao, va nguoc lai.

  /c/Python313/python.exe code/gr1_audit/audit_ag_6_oceania.py > results/gr1_audit_20261208/ag_6_oceania_console.txt
"""
from collections import Counter, defaultdict

import numpy as np

import audit_ag_lib as L

L.utf8()
D = L.Ngoai()
hr, raw = L.doc_csv(L.ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv")
ci = {c: i for i, c in enumerate(hr)}
TEN = {"ampicillin": "AMP", "tetracycline": "TET", "chloramphenicol": "CHL"}
pp = defaultdict(set)
for r in raw:
    d = TEN.get(r[ci["antibiotic"]])
    if d and r[ci["evidence"]] == "Laboratory Method":
        pp[(r[ci["genome_id"]], d)].add((r[ci["laboratory_typing_method"]] or "khong ghi", r[ci["testing_standard"]] or "khong ghi",
                                         r[ci["testing_standard_year"]] or "khong ghi"))
oc = np.where(D.geo == "Oceania")[0]
print(f"{len(oc)} bo gen chau Dai Duong trong cohort")
for d in ("AMP", "CHL", "TET"):
    j = D.cot(d)
    c = Counter()
    for i in oc:
        if np.isnan(D.Y[i, j]):
            c["khong nhan"] += 1
        else:
            c[" + ".join(sorted("|".join(x) for x in pp.get((D.khoa[i], d), {("khong ban ghi lab", "", "")})))] += 1
    print(f"  {d}: {dict(c)}")
print("nguoc lai: moi bo gen co nhan TET tu ban ghi agar dilution, theo dia ly va serovar:")
jt = D.cot("TET")
c = Counter(); cs = Counter()
for i in range(len(D.khoa)):
    m = pp.get((D.khoa[i], "TET"))
    if m and any(x[0] == "Agar dilution" for x in m) and not np.isnan(D.Y[i, jt]):
        c[D.geo[i]] += 1; cs[D.serovar[i]] += 1
print(f"  dia ly {dict(c)} | serovar {dict(cs)}")
H = L.chia_trung_vi(D)
print("ti le bo gen chau Dai Duong trong tung nua (moi bo gen co nam) va trong so bo gen co nhan TET:")
for sv, (moc, som, muon) in H.items():
    for ten, ix in (("som", som), ("muon", muon)):
        co = ix[~np.isnan(D.Y[ix, jt])]
        print(f"  {sv:12s} {ten:4s}: {int((D.geo[ix] == 'Oceania').sum()):3d} tren {len(ix):3d} bo gen | co nhan TET: {int((D.geo[co] == 'Oceania').sum()):3d} tren {len(co):3d}")
