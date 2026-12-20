"""Dot BA: cac o bo sot co don vao mot so bo gen khong, do tren muoi sau thuoc (dem thu tam).

  python code/gr1_catalog/part_ba.py > results/gr1_catalog_20261208/part_ba_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BA.md.
"""
import re
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
CU = [d for d in K.DRUGS if d != "CIP"]
MOI = ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
THUOC = CU + MOI
print(f"muoi sau thuoc: {' '.join(THUOC)}")

Xe, Ye, sv = K.load_external()
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
B = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(B.allele, B.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(s if isinstance(s, str) else "").strip('"').split(",") if t.strip()}
         for k, s in zip(rc.key, rc.AMR_genotypes)}
keys = Xe.index
NEN = {"mdsA", "mdsB"}
trong = np.array([not (al_by.get(k, set()) - NEN) for k in keys])
print(f"cohort ngoai {len(keys)} bo gen | trong allele (ngoai mdsA, mdsB) {int(trong.sum())}")

lab = pd.DataFrame(index=keys, columns=THUOC, dtype=float)
ngu = pd.DataFrame(index=keys, columns=THUOC, dtype=object)
for d in THUOC:
    if d in K.DRUGS:
        lab[d] = Ye[d].reindex(keys); ngu[d] = "cu"
    else:
        lab[d] = pd.to_numeric(AW[d].reindex(keys), errors="coerce")
        ngu[d] = AW[f"{d}_nguon"].reindex(keys)
pred = pd.DataFrame({d: [d in set().union(*[thuoc_of.get(a, set()) for a in al_by.get(k, set())] or [set()])
                         for k in keys] for d in THUOC}, index=keys)
T = lab.to_numpy() > 0
L = lab.notna().to_numpy()
P = pred.to_numpy()
sot = L & T & ~P
nham = L & ~T & P
n_sot = sot.sum(axis=1); n_nham = nham.sum(axis=1); n_lab = L.sum(axis=1)
print(f"o co nhan {int(L.sum())} | o khang {int((L & T).sum())} | o bo sot {int(sot.sum())} | "
      f"o bao nham {int(nham.sum())}")
print("\no bo sot va bao nham theo thuoc:")
print(pd.DataFrame({"o_nhan": L.sum(axis=0), "khang": (L & T).sum(axis=0), "bo_sot": sot.sum(axis=0),
                    "bao_nham": nham.sum(axis=0)}, index=THUOC).to_string())

# ------------------------------------------------------------------ phep hoan vi
rng = np.random.default_rng(20261209)


def rong(mat, chon):
    """Rai lai so o cua tung thuoc trong cac bo gen du dieu kien (chon[:, j])."""
    out = np.zeros_like(mat)
    for j in range(mat.shape[1]):
        idx = np.where(chon[:, j])[0]
        k = int(mat[:, j].sum())
        if k:
            out[rng.choice(idx, size=k, replace=False), j] = True
    return out


def thong_ke(mat):
    n = mat.sum(axis=1)
    return int((n >= 3).sum()), int((n * (n - 1)).sum()), int((n >= 5).sum())


ket = {}
for ten, mat, chon in (("bo sot", sot, L & T), ("bao nham", nham, L & ~T)):
    th = thong_ke(mat)
    draws = np.array([thong_ke(rong(mat, chon)) for _ in range(10000)])
    lo, hi = np.percentile(draws[:, 0], [2.5, 97.5])
    p = (int((draws[:, 0] >= th[0]).sum()) + 1) / 10001
    ket[ten] = dict(tu3=th[0], cap=th[1], tu5=th[2], rong_tb=float(draws[:, 0].mean()),
                    rong_lo=float(lo), rong_hi=float(hi), p=p,
                    cap_rong_tb=float(draws[:, 1].mean()),
                    cap_p=(int((draws[:, 1] >= th[1]).sum()) + 1) / 10001,
                    tu5_rong_tb=float(draws[:, 2].mean()))
    print(f"\n{ten}: bo gen tu 3 o = {th[0]} | rong trung binh {draws[:, 0].mean():.2f}, "
          f"khoang 95 phan tram [{lo:.0f}, {hi:.0f}], p {p:.4f}")
    print(f"  cap o cung bo gen = {th[1]} | rong {draws[:, 1].mean():.1f}, p {ket[ten]['cap_p']:.4f} | "
          f"bo gen tu 5 o = {th[2]} | rong {draws[:, 2].mean():.2f}")
pd.DataFrame(ket).T.to_csv(OUT / "ba_hoan_vi.csv")

print("\n" + "=" * 30, "phan bo so o bo sot moi bo gen")
print(pd.Series(n_sot[n_sot > 0]).value_counts().sort_index().to_string())

# ------------------------------------------------------------------ bang bo gen
G = pd.DataFrame({"serovar": sv.reindex(keys), "n_nhan": n_lab, "n_sot": n_sot, "n_nham": n_nham,
                  "trong_allele": trong,
                  "thuoc_sot": [" ".join(np.array(THUOC)[sot[i]]) for i in range(len(keys))],
                  "allele": [" ".join(sorted(al_by.get(k, set()) - NEN)) or "khong" for k in keys]},
                 index=keys)
G.to_csv(OUT / "ba_bo_gen.csv")
nhieu = G[G.n_sot >= 3].sort_values("n_sot", ascending=False)
print("\n" + "=" * 30, f"{len(nhieu)} bo gen co tu 3 o bo sot")
print(nhieu.to_string())
print("\n" + "=" * 30, f"bo gen co tu 3 o bao nham: {int((G.n_nham >= 3).sum())}")
print(G[G.n_nham >= 3].sort_values("n_nham", ascending=False).head(20).to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
k1 = ket["bo sot"]
print(f"BA1 du doan: so bo gen tu 3 o bo sot vuot phan vi 97,5 cua phan bo rong -> {k1['tu3']} so voi "
      f"{k1['rong_hi']:.0f} -> {'dat' if k1['tu3'] > k1['rong_hi'] else 'TRUOT'}")
ty = sot[trong].sum() / sot.sum()
print(f"BA2 du doan (duoc thong tin tu dot AM): tu 40 phan tram o bo sot nam o bo gen trong allele -> "
      f"{ty:.4f} ({int(sot[trong].sum())}/{int(sot.sum())}) -> {'dat' if ty >= 0.40 else 'TRUOT'}")
k2 = ket["bao nham"]
trong_khoang = k2["rong_lo"] <= k2["tu3"] <= k2["rong_hi"]
print(f"BA3 du doan: phep thu cho bao nham khong co y nghia -> {k2['tu3']} trong khoang "
      f"[{k2['rong_lo']:.0f}, {k2['rong_hi']:.0f}] -> {'dat' if trong_khoang else 'TRUOT'}")
print(f"BA4 du doan: it nhat 5 bo gen co tu 5 o bo sot -> {k1['tu5']} -> {'dat' if k1['tu5'] >= 5 else 'TRUOT'}")
if len(nhieu):
    tr5 = float(nhieu.trong_allele.mean())
    print(f"BA5 du doan: trong cac bo gen tu 3 o bo sot, tu mot nua trong allele -> {tr5:.4f} "
          f"({int(nhieu.trong_allele.sum())}/{len(nhieu)}) -> {'dat' if tr5 >= 0.5 else 'TRUOT'}")
    vc = nhieu.serovar.value_counts(); dong = vc.iloc[0] / len(nhieu)
    print(f"BA6 du doan: khong tap trung mot serovar (serovar dong nhat duoi 60 phan tram) -> "
          f"{vc.index[0]} {vc.iloc[0]}/{len(nhieu)} = {dong:.4f} -> {'dat' if dong < 0.60 else 'TRUOT'}")
    print("   theo serovar: " + ", ".join(f"{s_} {n}" for s_, n in vc.items()))
else:
    print("BA5 va BA6: khong bo gen nao tu 3 o bo sot, khong cham duoc")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
cap_az = pd.read_csv(OUT / "az_cap.csv") if (OUT / "az_cap.csv").exists() else None
if cap_az is not None and len(nhieu):
    trong_cap = set(cap_az.khoa_1) | set(cap_az.khoa_2)
    print(f"(a) bo gen nhieu o bo sot nam trong cap BioSample trung: "
          f"{sum(1 for k in nhieu.index if k in trong_cap)} tren {len(nhieu)} "
          f"(ky vong neu ngau nhien {len(nhieu) * len(trong_cap) / len(keys):.2f})")
print("(b) bo gen nhieu o bo sot: nguon nhan cua cac o bo sot")
if len(nhieu):
    ng = Counter()
    for k in nhieu.index:
        for d in THUOC:
            if sot[list(keys).index(k), THUOC.index(d)]:
                ng[str(ngu.at[k, d])] += 1
    print("   " + ", ".join(f"{a} {b}" for a, b in ng.most_common()))
print("(c) so o bo sot cua bo gen trong allele so voi bo gen mang allele:")
print(f"   trong allele: {int(sot[trong].sum())} o bo sot tren {int((L & T)[trong].sum())} o khang "
      f"({sot[trong].sum() / max((L & T)[trong].sum(), 1):.4f})")
print(f"   mang allele: {int(sot[~trong].sum())} o bo sot tren {int((L & T)[~trong].sum())} o khang "
      f"({sot[~trong].sum() / max((L & T)[~trong].sum(), 1):.4f})")
print("(d) o bo sot cua bo gen trong allele, theo thuoc:")
print("   " + ", ".join(f"{d} {int(sot[trong][:, i].sum())}" for i, d in enumerate(THUOC) if sot[trong][:, i].sum()))

# ================================================================== PHEP HOAN VI SUA (hau nghiem)
print("\n" + "=" * 30, "PHEP HOAN VI SUA, khong cham (phep chot truoc la sai phep)")
print("Phep chot truoc rai lai o bo sot giua cac bo gen CO NHAN KHANG. Nhung mot bo gen trong allele thi")
print("bo sot la chac chan, khong phai ngau nhien, nen phan bo rong ay qua hep va p cua no vo nghia.")
print("Phep dung: dieu kien theo kieu gene. Voi moi thuoc, chi xet cac bo gen co nhan ma LUAT DOAN AM")
print("(bo sot chi co the xay ra o do), roi rai lai cac nhan khang trong so ay, giu nguyen so o bo sot")
print("cua tung thuoc. Tuong tu cho bao nham: chi xet cac bo gen co nhan ma luat doan DUONG.")
rng2 = np.random.default_rng(20261209)


def rong2(mat, dieu_kien):
    out = np.zeros_like(mat)
    for j in range(mat.shape[1]):
        idx = np.where(dieu_kien[:, j])[0]
        k = int(mat[:, j].sum())
        if k and len(idx) >= k:
            out[rng2.choice(idx, size=k, replace=False), j] = True
    return out


for ten, mat, dk in (("bo sot", sot, L & ~P), ("bao nham", nham, L & P)):
    th = thong_ke(mat)
    dr = np.array([thong_ke(rong2(mat, dk)) for _ in range(10000)])
    lo, hi = np.percentile(dr[:, 0], [2.5, 97.5])
    p = (int((dr[:, 0] >= th[0]).sum()) + 1) / 10001
    pc = (int((dr[:, 1] >= th[1]).sum()) + 1) / 10001
    print(f"\n{ten}: bo gen du dieu kien moi thuoc, trung binh {dk.sum(axis=0).mean():.0f}")
    print(f"  bo gen tu 3 o = {th[0]} | rong trung binh {dr[:, 0].mean():.2f}, khoang 95 phan tram "
          f"[{lo:.0f}, {hi:.0f}], p {p:.4f}")
    print(f"  cap o cung bo gen = {th[1]} | rong {dr[:, 1].mean():.1f}, p {pc:.4f} | tu 5 o = {th[2]} "
          f"| rong {dr[:, 2].mean():.2f}")
print("\nDoc lai theo phep dung: con so dang tin la p o tren, khong phai p cua phan chot truoc.")

# ------------------------------------------------------------------ danh sach hoi phong thi nghiem
hoi = []
for k, r in G[(G.n_sot >= 3) | (G.n_nham >= 3)].iterrows():
    hoi.append(dict(khoa=k, serovar=r.serovar, loai=("khang nhieu thuoc ma khong gene" if r.n_sot >= 3
                                                     else "mang du gene ma nhan nhay"),
                    so_thuoc_co_nhan=int(r.n_nhan), so_o_bo_sot=int(r.n_sot), so_o_bao_nham=int(r.n_nham),
                    thuoc_bo_sot=r.thuoc_sot,
                    thuoc_bao_nham=" ".join(np.array(THUOC)[nham[list(keys).index(k)]]),
                    allele=r.allele,
                    cau_hoi=("Bo gen nay co nhan khang o nhieu thuoc ma khong mang gene khang nao: mau va "
                             "trinh tu co cung mot chung khong, va ket qua khang sinh do da duoc thu lai chua?"
                             if r.n_sot >= 3 else
                             "Bo gen nay mang mot bo gene khang day du ma nhan la nhay o nhieu thuoc: ket qua "
                             "khang sinh do co bi nhap nham dong khong, hay cac gene nay khong bieu hien?")))
H = pd.DataFrame(hoi).sort_values(["loai", "so_o_bo_sot", "so_o_bao_nham"], ascending=[True, False, False])
H.to_csv(OUT / "hoi_lab_ngoai_cohort.csv", index=False)
print(f"\nda ghi hoi_lab_ngoai_cohort.csv: {len(H)} bo gen ({int((H.so_o_bo_sot >= 3).sum())} khang ma "
      f"khong gene, {int((H.so_o_bao_nham >= 3).sum())} co gene ma nhan nhay)")
