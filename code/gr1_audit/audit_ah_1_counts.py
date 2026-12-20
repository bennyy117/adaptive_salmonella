"""Kiem toan dot AH, phan 1: cac phep dem (C1, C2, C3, C5, C8, C9).

  /c/Python313/python.exe code/gr1_audit/audit_ah_1_counts.py > results/gr1_audit_20261208/ah_1_counts_console.txt

Duong doc lap: doc tep tho, tu viet vong cham diem. Khong import cat.py / common.py.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact, hypergeom, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_ah_load as L  # noqa: E402

L.utf8()
g = L.nap_noi_bo()
X = L.nap_ho(g)
T = L.sau_lop(g)
CAT0, CAT1 = L.CAT_GOC, L.danh_muc_sua()

print("=" * 100)
print("0. KIEM TRA DAU VAO")
print(f"bo gen: {len(g)} | khoa duy nhat: {g.index.is_unique} | ma tran ho: {X.shape} | "
      f"khoa ho == khoa mau: {list(X.index) == list(g.index)}")
print(f"thoi ky: 2015-2016 {int(g.old.sum())} bo gen, 2017-2022 {int((~g.old).sum())} bo gen")
# so danh muc go tay voi van ban cua canon.py (doc tep nhu van ban, khong import)
txt = (L.ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
blk = txt[txt.index("FAM_DRUG = {"):]
blk = blk[:blk.index("}") + 1]
ns = {}
exec(blk, ns)  # chi la mot tu dien chu, khong goi ham nao
print("danh muc goc go tay == FAM_DRUG trong canon.py:", ns["FAM_DRUG"] == L.CAT_GOC)
for d in ("AXO", "CIP", "GEN"):
    print(f"  {d}: goc {CAT0[d]} -> sua {CAT1[d]}")
# kiem: token cua Resistance Pattern trung voi Concl == R cho 7 thuoc
TOK = {"AMP": "A", "AUG": "Au", "AXO": "Cx", "CHL": "C", "FIS": "Su", "FOX": "Fox", "TET": "T"}
for d, t in TOK.items():
    a = np.array([t in x for x in g.tok]); b = (g[f"{d}_c"] == "R").values
    print(f"  token {t:3s} vs {d} Concl==R: lech {int((a != b).sum())} bo gen", end=" |")
print()

# ------------------------------------------------------------------ danh muc sua co dung la ket qua soat ngoai cohort khong
print("\n" + "=" * 100)
print("0b. DANH MUC SUA CO DUNG LA KET QUA SOAT TREN COHORT NGOAI KHONG (tu viet luat soat, chi de biet luat lay tu dau)")
ue = L.nap_ho(None, "external")
lab = pd.read_csv(L.ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str,
                  keep_default_na=False)
lab = lab.set_index(lab.columns[0])
meta = pd.read_csv(L.ROOT / "results/seqgraph_data/external_meta.csv", dtype=str, keep_default_na=False)
meta = meta.set_index(meta.columns[0])
assert lab.index.is_unique and ue.index.is_unique and meta.index.is_unique
idx = [k for k in ue.index if k in set(lab.index) and k in set(meta.index)]
print(f"ngoai cohort: ma tran ho {ue.shape}, nhan {lab.shape}, meta {meta.shape}, giao {len(idx)}")
ue = ue.loc[idx]; lab = lab.loc[idx]
DRUGS10 = PRIMARY10 = L.PRIMARY + ["CIP", "NAL", "GEN"]
doi = []
for d in DRUGS10:
    yv = lab[d].values
    ok = np.array([v != "" for v in yv])
    y = np.array([float(v) if v != "" else np.nan for v in yv])
    Xd = ue[ok]; yd = y[ok]
    listed = [f for f in CAT0[d] if f in Xd.columns]
    for f in Xd.columns:
        khac = [h for h in listed if h != f]
        don = (Xd[f].values > 0) & (Xd[khac].values.sum(axis=1) == 0 if khac else True)
        n = int(don.sum())
        if n < 10:
            continue
        p = float(yd[don].mean())
        nen_mask = Xd[listed].values.sum(axis=1) == 0
        p_nen = float(yd[nen_mask].mean())
        if f in CAT0[d] and p <= 0.25:
            doi.append((d, f, "BO (liet sai)", n, round(p, 4)))
        if f not in CAT0[d] and p >= 0.75 and p_nen < 0.25:
            doi.append((d, f, "THEM (thieu)", n, round(p, 4)))
for r in doi:
    print("  ", r)
print("  -> de bai noi: bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN")

# ------------------------------------------------------------------ C1
print("\n" + "=" * 100)
print("C1. LUAT SUA BO SOT BAO NHIEU O KHANG TREN 7 THUOC CHINH")
rows, cells = [], []
for d in L.PRIMARY:
    c = g[f"{d}_c"].values
    R = c == "R"; S = c == "S"; I = c == "I"
    r1 = L.luat(X, CAT1, d); r0 = L.luat(X, CAT0, d)
    rows.append(dict(thuoc=d, n_R=int(R.sum()), n_I=int(I.sum()), n_S=int(S.sum()),
                     FN_sua=int((R & ~r1).sum()), FN_goc=int((R & ~r0).sum()),
                     FP_sua=int((S & r1).sum()), FP_goc=int((S & r0).sum()),
                     goi_sua_tren_I=int((I & r1).sum()),
                     FN_cu=int((R & ~r1 & g.old.values).sum()), R_cu=int((R & g.old.values).sum()),
                     FN_moi=int((R & ~r1 & ~g.old.values).sum()), R_moi=int((R & ~g.old.values).sum())))
    for i in np.where(R)[0]:
        cells.append(dict(genome=g.index[i], thuoc=d, year=int(g.year.iloc[i]), old=bool(g.old.iloc[i]),
                          luat=bool(r1[i]), mic=float(g[f"{d}_mic"].iloc[i])))
A = pd.DataFrame(rows)
print(A.to_string(index=False))
O = pd.DataFrame(cells)
nR, nFN = int(A.n_R.sum()), int(A.FN_sua.sum())
lo, hi = L.wilson(nFN, nR)
print(f"\nGOP: {nFN} tren {nR} o khang = {nFN / nR:.4f}  Wilson [{lo:.4f}; {hi:.4f}]   "
      f"(ban goc: 38 tren 921 = 0,0413 [0,0302; 0,0561])")
print(f"  theo thoi ky: cu {int(A.FN_cu.sum())}/{int(A.R_cu.sum())}, moi {int(A.FN_moi.sum())}/{int(A.R_moi.sum())}"
      f"   (ban goc: 29/413 va 9/508)")
print(f"  danh muc GOC cho cung phep dem: {int(A.FN_goc.sum())} tren {nR}")
print(f"  neu tinh ca I la 'khong nhay' (I+R): mau so {nR + int(A.n_I.sum())}; luat goi khang tren "
      f"{int(A.goi_sua_tren_I.sum())} trong {int(A.n_I.sum())} o I")

# 20 bo gen theo dinh nghia 06/12 (6 lop, cot determinant NARMS)
kt = T.index[T.nFN > 0]
print(f"\nbo gen co it nhat mot LOP khang ma cot determinant NARMS khong giai thich (dinh nghia 06/12): {len(kt)}")
print(f"  so lop hut: {T.nFN[T.nFN > 0].value_counts().sort_index().to_dict()}  (chot truoc ghi 9, 7, 2, 2)")
O["trong_20"] = O.genome.isin(kt)
M38 = O[~O.luat].copy()
print(f"\n{len(M38)} o luat bo sot thuoc {M38.genome.nunique()} bo gen khac nhau")
m34 = M38[M38.trong_20]
print(f"  trong do {len(m34)} o ({len(m34) / len(M38):.1%}) thuoc {m34.genome.nunique()} bo gen nam trong 20 bo gen tren")
print(f"  {len(M38) - len(m34)} o con lai thuoc {M38[~M38.trong_20].genome.nunique()} bo gen KHAC")
print(f"  => so bo gen co it nhat mot o ma LUAT bo sot (7 thuoc chinh) la {M38.genome.nunique()}, khong phai 20")
print("  34 o theo thuoc:", m34.thuoc.value_counts().sort_index().to_dict(),
      "| theo thoi ky:", m34.old.map({True: "cu", False: "moi"}).value_counts().to_dict())
khong_o = [k for k in kt if k not in set(m34.genome)]
print(f"  {len(khong_o)} trong 20 bo gen KHONG co o nao bi luat bo sot tren 7 thuoc chinh:")
nfam = X.sum(axis=1)
for k in khong_o:
    print(f"     {k} {g.specimen[k]} nam {g.year[k]} FNset [{T.FNset[k]}] so ho {int(nfam[k])} nodet {g.nodet[k]} "
          f"kieu hinh {g.pattern[k]} | determinant: {g.determ[k].strip()}")
# 17 bo gen mang 34 o: bao nhieu thuc su trong ho gene / trong determinant
g17 = sorted(set(m34.genome))
tb = pd.DataFrame(dict(specimen=g.specimen[g17], year=g.year[g17], so_o=m34.groupby("genome").size()[g17],
                       thuoc=m34.groupby("genome").thuoc.apply(lambda v: " ".join(sorted(v)))[g17],
                       so_ho=nfam[g17].astype(int), nodet=g.nodet[g17], nR_6lop=T.nR[g17], pattern=g.pattern[g17],
                       determ=g.determ[g17].str.strip()))
print("\n17 bo gen mang 34 o:")
print(tb.sort_values(["so_ho", "year"]).to_string())
print(f"  trong 17 bo gen nay: {int((tb.so_ho == 0).sum())} mang 0 ho gene, {int(tb.nodet.sum())} co cot determinant trong; "
      f"so o thuoc bo gen 0 ho: {int(tb.so_o[tb.so_ho == 0].sum())} tren {int(tb.so_o.sum())}")
print(f"  thoi ky cua 17 bo gen: {int((tb.year <= 2016).sum())} thuoc 2015-2016")
tb.to_csv(L.OUT / "ah_17_genomes.csv")
M38.to_csv(L.OUT / "ah_38_cells.csv", index=False)
# so voi tep goc
try:
    og = pd.read_csv(L.CATDIR / "ah_cells.csv")
    mine = set(zip(m34.genome, m34.thuoc)); theirs = set(zip(og[og.loai == "khong_gene"].genome, og[og.loai == "khong_gene"].thuoc))
    print(f"  so voi ah_cells.csv cua ban goc: 34 o cua toi == 34 o cua ban goc: {mine == theirs}; "
          f"tong so o khang {len(og)} vs {len(O)}")
except Exception as e:  # noqa: BLE001
    print("  khong doc duoc ah_cells.csv:", e)

# ------------------------------------------------------------------ C2
print("\n" + "=" * 100)
print("C2. 20 BO GEN: MANG 0 HO GENE, COT DETERMINANT TRONG, FISHER")
la20 = g.index.isin(kt)
khang = (T.nR > 0).values
z0 = (nfam == 0).values
a = int((z0 & la20).sum()); khac = khang & ~la20
b = int((z0 & khac).sum())
print(f"bo gen khang it nhat mot trong 6 lop: {int(khang.sum())}; trong do 0 ho gene: {int((z0 & khang).sum())} "
      f"({(z0 & khang).sum() / khang.sum():.1%})   (ban goc: 248, 16, 6,5%)")
print(f"20 bo gen: {a} mang 0 ho; {int(khac.sum())} bo gen khang con lai: {b} mang 0 ho")
p1 = fisher_exact([[a, int(la20.sum()) - a], [b, int(khac.sum()) - b]], alternative="greater")[1]
p2 = fisher_exact([[a, int(la20.sum()) - a], [b, int(khac.sum()) - b]], alternative="two-sided")[1]
# tu tinh bang sieu boi
N_ = int(khang.sum()); K_ = a + b; n_ = int(la20.sum())
p_h = float(hypergeom.sf(a - 1, N_, K_, n_))
print(f"Fisher mot phia p = {p1:.3g} (sieu boi tu tinh {p_h:.3g}); hai phia p = {p2:.3g}   (ban goc 8,12e-22)")
print(f"cot determinant NARMS trong: {int(g.nodet[la20].sum())} tren 20   (ban goc 17 tren 20)")
print("\n-- phep Fisher nay co vong lap khong? --")
print("  nhom '228 bo gen khang con lai' = khang it nhat mot lop VA moi lop khang deu CO determinant NARMS.")
co_det = ~g.nodet.values
print(f"  trong 228 bo gen ay: {int((co_det & khac).sum())} co cot determinant KHONG trong (bat buoc theo dinh nghia)")
print(f"  ca cohort: cot determinant trong {int(g.nodet.sum())}; ma tran ho bang 0 {int(z0.sum())}; "
      f"determinant KHONG trong ma 0 ho: {int((co_det & z0).sum())}; determinant trong ma CO ho: {int((~co_det & ~z0).sum())}")
print("  bang cheo determinant NARMS trong x 0 ho gene (ca 1.167):")
print(pd.crosstab(pd.Series(g.nodet.values, name="nodet_NARMS"), pd.Series(z0, name="0_ho_reannot")).to_string())
print("  => '0 tren 228' la he qua cua cach chon nhom (da co determinant thi gan nhu chac chan co ho gene),")
print("     nen p cua Fisher khong phai bang chung doc lap. Con so mo ta dung la 16 tren 248 (6,5%).")
# theo dinh nghia 'bo gen co o ma luat bo sot'
la17 = g.index.isin(g17)
a17 = int((z0 & la17).sum()); khac17 = khang & ~la17; b17 = int((z0 & khac17).sum())
print(f"  neu dung 17 bo gen mang 34 o: {a17} tren 17 mang 0 ho; {int(khac17.sum())} bo gen khang con lai: {b17}")

# ------------------------------------------------------------------ C3
print("\n" + "=" * 100)
print("C3. NONG DO: 34 O NAM O DAU TREN BANG")
rows = []
for d in L.PRIMARY:
    mic = g[f"{d}_mic"]; c = g[f"{d}_c"]
    tran = float(mic.max()); thapR = float(mic[c == "R"].min())
    sub = O[O.thuoc == d]
    kg = sub[(~sub.luat) & sub.trong_20]; cg = sub[sub.luat]
    rows.append(dict(thuoc=d, nguong_CLSI=L.NGUONG_R[d], gia_tri=" ".join(f"{v:g}" for v in sorted(mic.unique())),
                     tran=tran, thap_nhat_R=thapR, tran_la_nguong=tran == L.NGUONG_R[d], tran_duoi_nguong=tran < L.NGUONG_R[d],
                     n_R=len(sub), R_o_tran=int((sub.mic == tran).sum()), ti_le_R_o_tran=round(float((sub.mic == tran).mean()), 4),
                     S_o_tran=int(((mic == tran) & (c == "S")).sum()),
                     n_khong_gene=len(kg), kg_o_tran=int((kg.mic == tran).sum()),
                     kg_gia_tri=" ".join(f"{v:g}" for v in sorted(kg.mic.unique())),
                     n_co_gene=len(cg), cg_o_tran=int((cg.mic == tran).sum())))
C3 = pd.DataFrame(rows)
print(C3.to_string(index=False))
print(f"\nGOP: {int(C3.kg_o_tran.sum())} tren {int(C3.n_khong_gene.sum())} o khong gene nam o gia tri lon nhat cua bang   (ban goc 33 tren 34)")
chan = C3[C3.tran_la_nguong | C3.tran_duoi_nguong]
print(f"thuoc bi chan o nguong hoac duoi nguong: {list(chan.thuoc)}; o cac thuoc nay {int(chan.R_o_tran.sum())} tren "
      f"{int(chan.n_R.sum())} o khang (moi loai) nam o tran")
print(f"  => {int(chan.n_khong_gene.sum())} trong 34 o thuoc cac thuoc ma o khang NAO cung nam o tran (khong mang thong tin).")
inf = C3[~(C3.tran_la_nguong | C3.tran_duoi_nguong)]
for _, r in inf.iterrows():
    sub = O[O.thuoc == r.thuoc]
    kg = sub[(~sub.luat) & sub.trong_20].mic.values; cg = sub[sub.luat].mic.values
    ky_vong = len(kg) * (cg == r.tran).mean()
    p = mannwhitneyu(kg, cg, alternative="two-sided").pvalue if len(kg) and len(cg) else np.nan
    print(f"  {r.thuoc}: o khong gene {int((kg == r.tran).sum())}/{len(kg)} o tran; o co gene {int((cg == r.tran).sum())}/{len(cg)} "
          f"({(cg == r.tran).mean():.1%}); ky vong neu giong o co gene {ky_vong:.2f}; Mann Whitney hai phia p = {p:.3f}")
print("  FIS: gia tri 256 vua co R vua co S:", pd.crosstab(g.FIS_mic, g.FIS_c).loc[256.0].to_dict())
# khoang cach toi mode nhom nhay (so nac pha loang)
print("  khoang cach tu MIC cua o khong gene toi MIC pho bien nhat cua nhom nhay (so nac log2):")
for d in L.PRIMARY:
    mic = g[f"{d}_mic"]; c = g[f"{d}_c"]
    mode_s = float(mic[c == "S"].mode().iloc[0])
    kg = O[(O.thuoc == d) & (~O.luat) & O.trong_20].mic.values
    if len(kg):
        print(f"     {d}: mode nhom nhay {mode_s:g}; o khong gene o {sorted(set(kg))} -> cach {np.log2(np.min(kg) / mode_s):.0f} nac tro len"
              f" (gia tri trung gian co xuat hien trong bang: {sorted(v for v in mic.unique() if mode_s < v < np.min(kg))})")

# ------------------------------------------------------------------ C5
print("\n" + "=" * 100)
print("C5. NAM THU MAU CUA 20 BO GEN")
yr = g.year[la20]
k = int((yr <= 2016).sum()); n = len(yr); nen = float(g.old.mean())
print(f"phan bo nam: {yr.value_counts().sort_index().to_dict()}")
p_b = float(binom.sf(k - 1, n, nen))
print(f"{k} tren {n} thuoc 2015-2016; muc nen {int(g.old.sum())}/{len(g)} = {nen:.4f}; nhi thuc mot phia p = {p_b:.3g}   (ban goc 3,16e-06)")
# hai phia (gap doi nho nhat hai duoi)
p_lo = float(binom.cdf(k, n, nen))
print(f"  hai phia (2 x duoi nho hon): p = {min(1.0, 2 * min(p_b, p_lo)):.3g}")
# muc nen la uoc luong tu chinh mau: sieu boi
K_old = int(g.old.sum())
p_hy = float(hypergeom.sf(k - 1, len(g), K_old, n))
print(f"  sieu boi (20 bo gen la mot phan cua 1.167, muc nen khong 'biet truoc'): mot phia p = {p_hy:.3g}")
# mau nen dung: bo gen CO khang (chi bo gen khang moi co the co o khang trong gene)
old_khang = int((g.old.values & khang).sum())
print(f"  mau nen la bo gen co khang (6 lop): {old_khang}/{int(khang.sum())} = {old_khang / khang.sum():.4f} thuoc 2015-2016")
p_hk = float(hypergeom.sf(k - 1, int(khang.sum()), old_khang, n))
print(f"    sieu boi trong bo gen khang: mot phia p = {p_hk:.3g}; nhi thuc voi muc nen ay p = {float(binom.sf(k - 1, n, old_khang / khang.sum())):.3g}")
# o khang lam mau nen
Rcu = int(A.R_cu.sum()); Rall = int(A.n_R.sum())
print(f"  mau nen la o khang (7 thuoc): {Rcu}/{Rall} = {Rcu / Rall:.4f} thuoc 2015-2016")
# doc lap? chuoi so mau lien nhau
sp = g.specimen[la20]
num = sp.str.extract(r"^(\d{4})AM-(\d+)$")
assert num.notna().all().all()
tbl = pd.DataFrame(dict(specimen=sp, nam_so_mau=num[0].astype(int).values, so=num[1].astype(int).values,
                        year=g.year[la20], nFN=T.nFN[la20], FNset=T.FNset[la20], so_ho=nfam[la20].astype(int),
                        nodet=g.nodet[la20])).sort_values(["nam_so_mau", "so"])
chuoi, cur = [], None
for _, r in tbl.iterrows():
    if cur is not None and r.nam_so_mau == cur[-1][0] and r.so - cur[-1][1] <= 2:
        cur.append((r.nam_so_mau, r.so))
    else:
        cur = [(r.nam_so_mau, r.so)]; chuoi.append(cur)
tbl["chuoi"] = np.repeat(np.arange(len(chuoi)), [len(c) for c in chuoi])
print(tbl.to_string())
n_ch = len(chuoi)
ch_old = sum(1 for c in chuoi if c[0][0] <= 2016)
print(f"  gop cac bo gen cach nhau khong qua 2 so mau thanh mot don vi: {n_ch} don vi, {ch_old} thuoc 2015-2016")
print(f"    nhi thuc tren don vi: mot phia p = {float(binom.sf(ch_old - 1, n_ch, nen)):.3g}; "
      f"voi muc nen cua bo gen khang p = {float(binom.sf(ch_old - 1, n_ch, old_khang / khang.sum())):.3g}")
print(f"  nam so mau khac nam du lieu o {int((tbl.nam_so_mau != tbl.year).sum())} tren 20 bo gen")
k17 = int((g.year[la17] <= 2016).sum())
print(f"  chi 17 bo gen mang 34 o: {k17} tren 17 thuoc 2015-2016; nhi thuc mot phia p = {float(binom.sf(k17 - 1, 17, nen)):.3g}")

# ------------------------------------------------------------------ C8
print("\n" + "=" * 100)
print("C8. BON O CON LAI VA blaCARB")
m4 = M38[~M38.trong_20]
for _, r in m4.iterrows():
    k_ = r.genome
    print(f"  {r.thuoc} {k_} {g.specimen[k_]} nam {g.year[k_]} MIC {r.mic:g} (tran AUG {g.AUG_mic.max():g}) blaCARB {int(X.at[k_, 'blaCARB'])} "
          f"ho: {' '.join(X.columns[X.loc[k_] > 0])} | NARMS: {g.determ[k_].strip()} | AMP {g.AMP_c[k_]} AUG {g.AUG_c[k_]}")
print(f"  ca 4 la AUG: {set(m4.thuoc) == {'AUG'}}; ca 4 o MIC 32: {bool((m4.mic == 32).all())}; ca 4 mang blaCARB: "
      f"{all(X.at[k_, 'blaCARB'] == 1 for k_ in m4.genome)}")
print(f"  (luu y: AUG bi chan o nguong nen 100% o AUG khang nam o 32: {int(((g.AUG_c == 'R') & (g.AUG_mic == 32)).sum())}/{int((g.AUG_c == 'R').sum())})")
carb = (X["blaCARB"] == 1).values
print(f"bo gen mang blaCARB: {int(carb.sum())}; ket luan AUG: {g.AUG_c[carb].value_counts().to_dict()}; "
      f"MIC AUG: {g.AUG_mic[carb].value_counts().sort_index().to_dict()}")
print(f"   ket luan AMP: {g.AMP_c[carb].value_counts().to_dict()}")
print(f"   ngoai blaCARB: ket luan AUG {g.AUG_c[~carb].value_counts().to_dict()}")
augR = (g.AUG_c == "R").values; augS = (g.AUG_c == "S").values; augI = (g.AUG_c == "I").values
r_truoc = L.luat(X, CAT1, "AUG"); r_sau = r_truoc | carb
print(f"them blaCARB vao AUG (bo I): bo sot {int((augR & ~r_truoc).sum())} -> {int((augR & ~r_sau).sum())}; "
      f"bao nham {int((augS & r_truoc).sum())} -> {int((augS & r_sau).sum())}   (ban goc: 5 -> 1 va 0 -> 5)")
print(f"   duoc {int((augR & carb & ~r_truoc).sum())} o, mat {int((augS & carb & ~r_truoc).sum())} o; "
      f"so o I bi goi khang them: {int((augI & carb & ~r_truoc).sum())}")
print(f"   neu coi I la khong nhay (I+R): duoc {int(((augR | augI) & carb & ~r_truoc).sum())}, mat {int((augS & carb & ~r_truoc).sum())}; "
      f"neu coi I la nhay: duoc {int((augR & carb & ~r_truoc).sum())}, mat {int(((augS | augI) & carb & ~r_truoc).sum())}")
print(f"   5 bo gen blaCARB ma AUG nhay: MIC {sorted(g.AUG_mic[carb & augS])}; ho gene khac cua AUG trong 73 bo gen: "
      f"{int((carb & r_truoc).sum())} bo gen")
ec = (ue["blaCARB"] == 1).values
aug_e = lab["AUG"].values
print(f"ngoai cohort: mang blaCARB {int(ec.sum())}; trong do co nhan AUG: {int(sum(v != '' for v in aug_e[ec]))}; "
      f"nhan AMP: {pd.Series(lab['AMP'].values[ec]).value_counts().to_dict()}")

# ------------------------------------------------------------------ C9
print("\n" + "=" * 100)
print("C9. READ THO: CHI DOI CHIEU VOI BANG DA LUU (results/gr1_reads_20261129), KHONG TAI GI")
RD = L.ROOT / "results/gr1_reads_20261129"
pg = pd.read_csv(RD / "per_genome.csv", dtype=str, keep_default_na=False)
case = pg[pg.group == "case"]
sp20 = g.specimen[la20]
in_screen = case[case.specimen.isin(set(sp20))]
print(f"per_genome.csv: {len(pg)} dong, nhom case {len(case)}; trong 20 bo gen co {len(in_screen)} bo gen nam trong mau doc read")
ngoai = [s_ for s_ in sp20 if s_ not in set(case.specimen)]
print(f"  {len(ngoai)} bo gen khong nam trong mau: " + "; ".join(f"{s_} (nodet {bool(g.nodet[g.specimen == s_].iloc[0])})" for s_ in ngoai))
co = in_screen[in_screen.status == "ok"]
print(f"  co du lieu read: {len(co)}; khong co du lieu: {list(in_screen[in_screen.status != 'ok'].specimen)}")
z = co[(co.n_expected_full.astype(float) == 0) & (co.n_expected_low.astype(float) == 0)]
print(f"  n_expected_full == 0 VA n_expected_low == 0: {len(z)} tren {len(co)}   (ban goc 15 tren 16)")
print(f"  ngoai le: {list(co[~co.specimen.isin(z.specimen)].specimen)}")
print(f"  so read: {sorted(set(co.reads))}; do sau moc: nho nhat {co.chrom_depth.astype(float).min():.1f}, "
      f"trung vi {co.chrom_depth.astype(float).median():.1f}, lon nhat {co.chrom_depth.astype(float).max():.1f}")
# tu doc per_family: co dong nao thuoc ho ky vong khong, o bat ky do phu nao duoc luu (san luu la 0,30)
EXPECT = {"A": r"^bla", "S": r"^aadA|^ant\(3''\)|^aph\(3''\)-I|^aph\(6\)-I", "Su": r"^sul", "T": r"^tet\(",
          "C": r"^floR|^cat|^cml", "Gen": r"^aac\(3\)|^ant\(2''\)"}
ANY = "|".join(EXPECT.values())
rows = []
sp2g = {v: k for k, v in g.specimen.items()}
for _, r in co.iterrows():
    f = RD / "per_family" / f"{r.run}.csv"
    d = pd.read_csv(f)
    toks = L.tach_kieu_hinh(r.pattern)
    exp = [t for t in toks if t in EXPECT]
    hit = d[d.family.map(lambda x: any(re.search(EXPECT[t], x) for t in exp))]
    anyamr = d[d.family.map(lambda x: bool(re.search(ANY, x)))]
    gk = sp2g[r.specimen]
    rows.append(dict(specimen=r.specimen, run=r.run, pattern=r.pattern, ky_vong=",".join(exp), so_dong=len(d),
                     ho_ky_vong_du=int((hit.call == "du").sum()), ho_ky_vong_thap=int((hit.call == "thap").sum()),
                     ho_ky_vong_vang_03_05=int((hit.call == "vang").sum()),
                     ho_AMR_thu_nhan_bat_ky=";".join(f"{a}({b:.2f},{c})" for a, b, c in zip(anyamr.family, anyamr.breadth, anyamr.call)),
                     min_breadth_luu=float(d.breadth.min()), so_ho=int(nfam[gk]), trong_17=gk in set(g17),
                     so_o_bo_sot=int((m34.genome == gk).sum())))
R9 = pd.DataFrame(rows)
print(R9.to_string(index=False))
R9.to_csv(L.OUT / "ah_reads_check.csv", index=False)
print(f"\n  tu doc per_family: {int(((R9.ho_ky_vong_du == 0) & (R9.ho_ky_vong_thap == 0)).sum())} tren {len(R9)} bo gen khong co ho ky vong nao o muc du hoac thap;"
      f" {int(((R9.ho_ky_vong_du == 0) & (R9.ho_ky_vong_thap == 0) & (R9.ho_ky_vong_vang_03_05 == 0)).sum())} tren {len(R9)} khong co dong nao (do phu >= 0,30)")
allmin = min(pd.read_csv(p).breadth.min() for p in (RD / "per_family").glob("*.csv"))
print(f"  do phu nho nhat duoc luu trong moi bang per_family: {allmin:.4f} -> bang KHONG luu ho nao phu duoi 0,30,")
print("     nen 'khong mot read nao' khong kiem duoc tu bang da luu; cau kiem duoc la 'khong ho ky vong nao phu tu 30% chieu dai'.")
print("     (PREREGISTRATION 06/12 muc 7 cua chinh tac gia: dau vet mot read cua gene khang co o 2 tren 12 doi chung am.)")
sub = R9[R9.trong_17]
print(f"  trong 17 bo gen mang 34 o: {len(sub)} co du lieu read, {int(((sub.ho_ky_vong_du == 0) & (sub.ho_ky_vong_thap == 0)).sum())} "
      f"khong co ho ky vong; so o duoc phu: {int(sub.so_o_bo_sot.sum())} tren 34")
print(f"  bo gen ngoai le {list(R9[(R9.ho_ky_vong_du > 0) | (R9.ho_ky_vong_thap > 0)].specimen)} co thuoc 17 bo gen mang 34 o khong: "
      f"{list(R9[(R9.ho_ky_vong_du > 0) | (R9.ho_ky_vong_thap > 0)].trong_17)}")
neg = pg[(pg.group == "neg") & (pg.status == "ok")]
print(f"  doi chung am: {len(neg)} bo gen, acquired_low khong rong o {int((neg.acquired_low != '').sum())}; "
      f"doi chung duong: {int(((pg.group == 'pos') & (pg.status == 'ok')).sum())} bo gen")
