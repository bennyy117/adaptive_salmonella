"""Dot M: cac cap bi gan 'liet sai' co that su vo can, hay co day MIC ma chua vuot nguong.

  python code/gr1_catalog/part_m.py > results/gr1_catalog_20261208/part_m_console.txt

MIC lay tu external_amr_raw.csv nhu part_d.py cua 06/12. De xep hang, mot ban ghi bi chan duoc
doi thanh so: dau '>' thi gia tri nhan 2, dau '<' hoac '<=' thi chia 2, khong dau thi giu nguyen.
Phep doi nay giu dung thu tu so voi cac ban ghi chinh xac, va chi dung cho Mann Whitney.
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import cat as K

K.utf8()
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}
X, Y, serovar = K.load_external()
a = K.audit(X, Y, K.CN.FAM_DRUG)
cat_sua = K.revise(a, K.CN.FAM_DRUG)
sai = [(r.ho, r.thuoc) for _, r in a[a.liet_sai].iterrows()]
print("cac cap bi gan liet sai:", sai)

raw = pd.read_csv(K.ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
lab = raw[(raw.evidence == "Laboratory Method") & raw.antibiotic.isin(AB)].copy()
lab["drug"] = lab.antibiotic.map(AB)
lab["mic"] = pd.to_numeric(lab.measurement_value, errors="coerce")
lab["sign"] = lab.measurement_sign.fillna("=")
lab = lab[lab.mic.notna() & (lab.measurement_unit == "mg/L")]
lab["val"] = lab.mic * np.where(lab.sign == ">", 2.0, np.where(lab.sign.isin(["<", "<="]), 0.5, 1.0))
mic = lab.groupby(["genome_id", "drug"]).val.median().unstack()
mic = mic.reindex(index=X.index)
print(f"{len(lab)} ban ghi MIC | bo gen co MIC theo thuoc:", {d: int(mic[d].notna().sum()) for d in K.DRUGS if d in mic})

print("=" * 30, "M phan phoi MIC cua tap don so voi nen")
rows = []
for ho, d in sai:
    listed = [f for f in K.CN.FAM_DRUG[d] if f in X.columns]
    others = [g for g in listed if g != ho]
    other_hit = (X[others].to_numpy().max(axis=1) > 0) if others else np.zeros(len(X), bool)
    solo = (X[ho].to_numpy() > 0) & ~other_hit
    any_listed = (X[listed].to_numpy().max(axis=1) > 0) if listed else np.zeros(len(X), bool)
    nen = ~any_listed
    v = mic[d] if d in mic else pd.Series(np.nan, index=X.index)
    a_s = v[solo].dropna(); a_n = v[nen].dropna()
    if len(a_s) < 3 or len(a_n) < 3:
        rows.append(dict(ho=ho, thuoc=d, n_don=len(a_s), n_nen=len(a_n), p=np.nan)); continue
    u, p = mannwhitneyu(a_s, a_n, alternative="two-sided")
    rows.append(dict(ho=ho, thuoc=d, n_don=len(a_s), n_nen=len(a_n),
                     trung_vi_don=float(a_s.median()), trung_vi_nen=float(a_n.median()),
                     q75_don=float(a_s.quantile(.75)), max_don=float(a_s.max()),
                     nguong_R=K.CLSI_R[d], p=float(p)))
    print(f"-- {ho} mot minh, {d}: n {len(a_s)} | phan phoi MIC {a_s.value_counts().sort_index().to_dict()}")
    print(f"   nen {d}: n {len(a_n)} | trung vi {a_n.median()} | nguong R cua CLSI {K.CLSI_R[d]}")
M = pd.DataFrame(rows)
ok = M.p.notna()
k = int(ok.sum())
# Holm tren so cap xet
ordr = M[ok].sort_values("p").index
adj, prev = {}, 0.0
for i, ix in enumerate(ordr):
    v = min(1.0, max(prev, (k - i) * M.at[ix, "p"]))
    adj[ix] = v; prev = v
M["p_holm"] = [adj.get(i, np.nan) for i in M.index]
print(M.round(6).to_string(index=False))
M.round(6).to_csv(K.OUT / "m_mic_shift.csv", index=False)

sig = M[(M.p_holm < 0.05) & (M.trung_vi_don > M.trung_vi_nen)]
print(f"M1 du doan: it nhat mot cap van day MIC len co y nghia -> {len(sig)} cap: "
      f"{[(r.ho, r.thuoc) for _, r in sig.iterrows()]} -> {'dat' if len(sig) >= 1 else 'TRUOT'}")
print(f"   trong so do co (blaHERA, AXO): {'co' if ((sig.ho == 'blaHERA') & (sig.thuoc == 'AXO')).any() else 'khong'}")
vuot = M[M.trung_vi_don >= M.nguong_R]
print(f"M2 du doan: khong cap nao co trung vi tap don tu nguong R -> {len(vuot)} cap -> "
      f"{'dat' if len(vuot) == 0 else 'TRUOT'}")

print("=" * 30, "doi chieu: ba cap duoc giu lai, cung phep do")
rows = []
for ho, d in (("blaTEM", "AMP"), ("blaCMY", "AXO"), ("aac", "GEN")):
    listed = [f for f in K.CN.FAM_DRUG[d] if f in X.columns]
    others = [g for g in listed if g != ho]
    other_hit = X[others].to_numpy().max(axis=1) > 0
    solo = (X[ho].to_numpy() > 0) & ~other_hit
    nen = ~(X[listed].to_numpy().max(axis=1) > 0)
    v = mic[d]; a_s = v[solo].dropna(); a_n = v[nen].dropna()
    u, p = mannwhitneyu(a_s, a_n, alternative="two-sided")
    rows.append(dict(ho=ho, thuoc=d, n_don=len(a_s), trung_vi_don=float(a_s.median()),
                     trung_vi_nen=float(a_n.median()), nguong_R=K.CLSI_R[d], p=float(p)))
print(pd.DataFrame(rows).round(6).to_string(index=False))
pd.DataFrame(rows).round(6).to_csv(K.OUT / "m_control_pairs.csv", index=False)
