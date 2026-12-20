"""Phan xu C3 (dot AH): "33 tren 34 o khong gene nam o nong do cao nhat bang tung thu".

  /c/Python313/python.exe code/gr1_audit/verify_ah_C3_adjudicate.py \
      > results/gr1_audit_20261208/verify_ah_C3_adjudicate_console.txt

Duong rieng: doc thang tep tho, khong import cat.py, common.py, cohort.py, verify.py hay bo nap
cua kiem toan vien (audit_ah_load.py). Danh muc goc doc tu canon.py bang ast (khong chay tep).
Chi doc, khong sua tep nao co san. Khong huan luyen gi.

Cau hoi phan xu:
  1. con so 33 tren 34 va cau "bang bi chan" co dung khong;
  2. dong nao trong ban goc va trong ban kiem toan lam hai ben doc khac nhau;
  3. "khang het muc" co duoc du lieu do hay khong, cho bao nhieu o;
  4. ket luan "(a) do sat nguong: bac" co con dung neu chi con 10 o mang thong tin khong
     (hai duong khac khong dung tran bang: khoang trong phan bo MIC va khang nhieu lop cung luc).
"""
import ast
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_rows", 300)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
# nguong khang CLSI (R tu gia tri nay tro len), ghi tay; phan 1 so lai voi cot Concl cua NARMS
BP_R = {"AMP": 32, "AUG": 32, "AXO": 4, "CHL": 32, "FIS": 512, "FOX": 32, "TET": 16}


def line(t=""):
    print("\n" + "=" * 96)
    if t:
        print(t)


# ------------------------------------------------------------------------------------ 0. nap
line("0. NAP DU LIEU (tep tho, noi bang khoa)")
src = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str, keep_default_na=False)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str, keep_default_na=False)
assert list(mp.columns) == ["BioSample", "GenBank"] and mp.BioSample.is_unique and mp.GenBank.is_unique
src["genome"] = src["NCBI Accession Number"].map(dict(zip(mp.BioSample, mp.GenBank)))
assert src.genome.notna().all() and src.genome.is_unique and len(src) == 1167
src = src.set_index("genome")
year = src["Data Year"].str.replace("*", "", regex=False).astype(int)
mic = pd.DataFrame({d: pd.to_numeric(src[f"{d} Rslt"]) for d in DRUGS})
con = pd.DataFrame({d: src[f"{d} Concl"] for d in DRUGS})
assert set(np.unique(con.values)) <= {"S", "I", "R"}

fam = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str,
                  keep_default_na=False)
fam = fam[fam.cohort == "internal"].drop(columns="cohort").set_index("key")
assert fam.index.is_unique and set(fam.index) == set(src.index)
fam = fam.loc[src.index].astype(int)
assert fam.isin([0, 1]).all().all() and fam.shape[1] == 30

tree = ast.parse((ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8"))
CAT0 = None
for node in tree.body:
    if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "FAM_DRUG" for t in node.targets):
        CAT0 = ast.literal_eval(node.value)
assert CAT0 is not None
CAT1 = {d: list(v) for d, v in CAT0.items()}
CAT1["AXO"].remove("blaHERA"); CAT1["CIP"].remove("gyrA"); CAT1["GEN"].remove("aph"); CAT1["GEN"].append("ant")
print(f"bo gen {len(src)} | ho gene {fam.shape[1]} cot | nam {year.min()} toi {year.max()} | "
      f"2015-2016: {int((year <= 2016).sum())}, 2017-2022: {int((year > 2016).sum())}")
print("danh muc sua, 7 thuoc chinh:", {d: CAT1[d] for d in DRUGS})
print("cot dau (sign, Equiv) cua MIC co trong tep tho khong:",
      [c for c in src.columns if "quiv" in c or "ign" in c] or "KHONG CO")


def rule(d):
    cols = [f for f in CAT1[d] if f in fam.columns]
    return fam[cols].sum(axis=1).to_numpy() > 0


# ------------------------------------------------------------------------------------ 1. bang nong do
line("1. BANG NONG DO TUNG THUOC: gia tri x ket luan NARMS (ca 1.167 bo gen)")
tab = []
for d in DRUGS:
    ct = pd.crosstab(mic[d], con[d]).reindex(columns=["S", "I", "R"], fill_value=0)
    print(f"\n{d}  (nguong khang CLSI: R tu {BP_R[d]})")
    print(ct.to_string())
    vals = sorted(mic[d].unique())
    tran = max(vals)
    r_vals = sorted(mic[d][con[d] == "R"].unique())
    thapR = min(r_vals)
    # ket luan NARMS co khop nguong ghi tay khong (FIS: gia tri 256 mang ca S va R vi mat dau '>')
    lech = int(((mic[d] >= BP_R[d]) != (con[d] == "R")).sum())
    tab.append(dict(thuoc=d, nguong_R=BP_R[d], gia_tri=" ".join(f"{v:g}" for v in vals), tran=tran,
                    thap_nhat_R=thapR, so_muc_R=len(r_vals),
                    tran_so_voi_nguong=("bang" if tran == BP_R[d] else "duoi" if tran < BP_R[d] else "tren"),
                    so_nac_tren_nguong=round(float(np.log2(tran / BP_R[d])), 2),
                    n_R=int((con[d] == "R").sum()), R_o_tran=int(((con[d] == "R") & (mic[d] == tran)).sum()),
                    S_o_tran=int(((con[d] == "S") & (mic[d] == tran)).sum()),
                    lech_nguong_ghi_tay=lech))
T = pd.DataFrame(tab)
T["bi_chan"] = T.so_muc_R == 1
print()
print(T.to_string(index=False))
print("\n'bi_chan' o day = o khang chi co MOT gia tri ghi duoc trong bang (so_muc_R == 1).")
print("cot lech_nguong_ghi_tay: so bo gen ma (MIC >= nguong) khac (Concl == R). FIS lech vi 256 la gia tri")
print("  lon nhat va nguong la 512: o R cua FIS deu ghi 256 (tuc '>256'), khong o nao ghi 512.")
chan = list(T.thuoc[T.bi_chan])
print(f"thuoc bi chan: {chan}; thuoc con cho phia tren nguong: {list(T.thuoc[~T.bi_chan])}")

# ------------------------------------------------------------------------------------ 2. 34 o
line("2. TAP O: dinh nghia chot truoc cua dot AH (o khang, luat sua noi khong, bo gen thuoc 20 bo gen 06/12)")


def tok_pattern(x):
    if x.startswith("No "):
        return []
    t = re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)
    assert "".join(t) == x, x
    return t


pat = src["Resistance Pattern"].map(tok_pattern)
det = src["Resistance Determinants"].map(lambda x: [] if x.startswith("No ") else x.split())


def co(rx):
    return det.map(lambda t: any(re.search(rx, u) for u in t)).to_numpy()


R = {d: (con[d] == "R").to_numpy() for d in DRUGS}
fn = pd.DataFrame(index=src.index)
fn["BL"] = (R["AMP"] & ~co(r"^bla")) | (R["AXO"] & ~co(r"^blaCMY|^blaCTX|^blaSHV|^blaFOX"))
fn["C"] = R["CHL"] & ~co(r"^floR|^cmlA|^catA")
fn["Su"] = R["FIS"] & ~co(r"^sul")
fn["T"] = R["TET"] & ~co(r"^tet\(")
fn["Gen"] = pat.map(lambda t: "Gen" in t).to_numpy() & ~co(r"^aac\(3\)|^ant\(2''\)")
fn["Cot"] = pat.map(lambda t: "Cot" in t).to_numpy() & ~co(r"^dfrA")
in20 = fn.any(axis=1).to_numpy()
print(f"bo gen co it nhat mot lop khang ma cot determinant NARMS khong giai thich: {int(in20.sum())}")

cells = []
for d in DRUGS:
    r = rule(d)
    for i in np.where(R[d])[0]:
        g = src.index[i]
        cells.append(dict(genome=g, specimen=src["Specimen ID"].iloc[i], thuoc=d, nam=int(year.iloc[i]),
                          luat=bool(r[i]), trong_20=bool(in20[i]), mic=float(mic[d].iloc[i]),
                          so_ho=int(fam.iloc[i].sum()), kieu_hinh=src["Resistance Pattern"].iloc[i]))
C = pd.DataFrame(cells)
C["loai"] = np.where(C.luat, "co_gene", np.where(C.trong_20, "khong_gene", "khac"))
print(f"o khang 7 thuoc: {len(C)} | luat bo sot: {int((~C.luat).sum())} | theo loai: "
      f"{C.loai.value_counts().to_dict()}")
KG = C[C.loai == "khong_gene"].copy()
print(f"o khong gene: {len(KG)} thuoc {KG.genome.nunique()} bo gen; theo thuoc "
      f"{KG.thuoc.value_counts().sort_index().to_dict()}")
# doi chieu voi tep cua ban goc va cua kiem toan vien (chi so tap o, khong lay so nao tu do)
og = pd.read_csv(ROOT / "results/gr1_catalog_20261208/ah_cells.csv")
s_og = set(zip(og[og.loai == "khong_gene"].genome, og[og.loai == "khong_gene"].thuoc))
au = pd.read_csv(ROOT / "results/gr1_audit_20261208/ah_38_cells.csv")
s_au = set(zip(au[au.trong_20].genome, au[au.trong_20].thuoc))
s_me = set(zip(KG.genome, KG.thuoc))
print(f"tap 34 o cua toi == ban goc: {s_me == s_og} | == kiem toan vien: {s_me == s_au}  "
      f"-> hai ben dung CUNG tap o, khong lech nhau o dinh nghia o")
mo = og.set_index(["genome", "thuoc"]).mic
print("MIC cua 34 o trong ah_cells.csv ban goc trung voi tep tho:",
      bool(all(mo[(a, b)] == c for a, b, c in zip(KG.genome, KG.thuoc, KG.mic))))

# ------------------------------------------------------------------------------------ 3. dem
line("3. PHEP DEM CUA C3: o khong gene nam o gia tri lon nhat cua bang")
rows = []
for d in DRUGS:
    t = T[T.thuoc == d].iloc[0]
    a = KG[KG.thuoc == d].mic.to_numpy()
    b = C[(C.thuoc == d) & (C.loai == "co_gene")].mic.to_numpy()
    rows.append(dict(thuoc=d, bi_chan=bool(t.bi_chan), tran=t.tran, thap_nhat_R=t.thap_nhat_R,
                     n_khong_gene=len(a), khong_gene_o_tran=int((a == t.tran).sum()),
                     khong_gene_o_muc_R_thap_nhat=int((a == t.thap_nhat_R).sum()),
                     gia_tri_khong_gene=" ".join(f"{v:g}x{int((a == v).sum())}" for v in sorted(set(a))),
                     n_co_gene=len(b), co_gene_o_tran=int((b == t.tran).sum()),
                     co_gene_o_muc_R_thap_nhat=int((b == t.thap_nhat_R).sum()),
                     moi_o_R_o_tran=f"{int(t.R_o_tran)}/{int(t.n_R)}"))
D = pd.DataFrame(rows)
print(D.to_string(index=False))
D.to_csv(OUT / "verify_ah_C3_adjudicate_table.csv", index=False)
n34, k33 = int(D.n_khong_gene.sum()), int(D.khong_gene_o_tran.sum())
print(f"\nGOP: {k33} tren {n34} o khong gene nam o tran   <-- con so cua C3 (ban goc 33 tren 34)")
ax = KG[KG.thuoc == "AXO"]
print(f"o con lai: {list(ax.thuoc)} MIC {list(ax.mic)} = {np.log2(ax.mic.iloc[0] / BP_R['AXO']):.0f} nac tren nguong 4; "
      f"tran AXO la 64")
m38 = C[~C.luat]
tr = m38.thuoc.map(dict(zip(T.thuoc, T.tran)))
print(f"(de so) ca 38 o luat bo sot: {int((m38.mic == tr).sum())} tren {len(m38)} o tran")

# ------------------------------------------------------------------------------------ 4. thong tin
line("4. CON SO AY MANG BAO NHIEU THONG TIN: o khang BAT KY nam o tran voi xac suat bao nhieu")
Dc, Di = D[D.bi_chan], D[~D.bi_chan]
tc = T[T.bi_chan]
print(f"nam thuoc bi chan {list(Dc.thuoc)}: {int(tc.R_o_tran.sum())} tren {int(tc.n_R.sum())} o khang (moi loai) nam o tran")
print("  -> o cac thuoc nay 'nam o tran' va 'duoc xep la R' la MOT quan sat: o khang khong co gia tri nao khac de nhan.")
print(f"  o khong gene thuoc nam thuoc nay: {int(Dc.n_khong_gene.sum())} tren {n34}; o tran: {int(Dc.khong_gene_o_tran.sum())} "
      f"(xac suat tien nghiem = 1, khong phan biet duoc 'vua cham nguong' voi 'vuot xa nguong')")
print(f"  trong do o muc R THAP NHAT cua thuoc ay: {int(Dc.khong_gene_o_muc_R_thap_nhat.sum())} tren {int(Dc.n_khong_gene.sum())} "
      f"-> cung chinh 24 o ay vua la 'cao nhat' vua la 'thap nhat con khang'")
print(f"hai thuoc con cho {list(Di.thuoc)}: {int(Di.n_khong_gene.sum())} o khong gene mang thong tin; "
      f"o tran {int(Di.khong_gene_o_tran.sum())}, o muc R thap nhat {int(Di.khong_gene_o_muc_R_thap_nhat.sum())}")
print(f"\n=> 33 tren 34 = {int(Dc.khong_gene_o_tran.sum())} o bat buoc o tran + {int(Di.khong_gene_o_tran.sum())} o TET o tran "
      f"+ 0 tren 1 o AXO. So o co the da nam cho khac: {int(Di.n_khong_gene.sum())} tren {n34}.")
# cung phep do AH1 cua ban goc (ti le o muc thap nhat con khang) ap cho ca 34 o, tu bang cua chinh ban goc
am = pd.read_csv(ROOT / "results/gr1_catalog_20261208/ah_mic.csv")
am["k_thap"] = (am.o_thap_khong_gene * am.n_khong_gene).round().astype(int)
print("\nbang ah_mic.csv cua BAN GOC, cot o_thap_khong_gene (ti le o khong gene o nong do thap nhat con khang):")
print(am[["thuoc", "thap_nhat_con_khang", "tran", "bi_chan", "n_khong_gene", "o_thap_khong_gene", "k_thap"]].to_string(index=False))
print(f"  theo dung thuoc do cua AH1 ('nam o nong do thap nhat con khang'), ban goc tu tinh ra {int(am.k_thap.sum())} tren "
      f"{int(am.n_khong_gene.sum())} o khong gene nam o muc thap nhat; toi tinh lai: {int(D.khong_gene_o_muc_R_thap_nhat.sum())} tren {n34}.")
print("  Tuc la cung mot bang cho ra hai cau deu dung: '33 tren 34 o nong do cao nhat' va '24 tren 34 o nong do thap nhat")
print("  con khang'. Hai cau ay khong mau thuan vi voi 24 o do la CUNG mot gia tri; nen khong cau nao do duoc 'het muc'.")

# ------------------------------------------------------------------------------------ 5. TET AXO
line("5. HAI THUOC CON CHO: o khong gene so voi o co gene")
for d in ("TET", "AXO"):
    a = KG[KG.thuoc == d].mic.to_numpy()
    b = C[(C.thuoc == d) & (C.loai == "co_gene")].mic.to_numpy()
    t = T[T.thuoc == d].iloc[0]
    print(f"\n{d}: nguong R {BP_R[d]}, tran {t.tran:g}")
    print(f"  o khong gene (n={len(a)}): {pd.Series(a).value_counts().sort_index().to_dict()}")
    print(f"  o co gene    (n={len(b)}): {pd.Series(b).value_counts().sort_index().to_dict()}")
    k_lo = int((a == t.thap_nhat_R).sum()); n = len(a)
    f_lo = float((b == t.thap_nhat_R).mean()); f_hi = float((b == t.tran).mean())
    print(f"  o muc R thap nhat: khong gene {k_lo}/{n}; co gene {int((b == t.thap_nhat_R).sum())}/{len(b)} = {f_lo:.4f}")
    print(f"  o tran: khong gene {int((a == t.tran).sum())}/{n}; co gene {int((b == t.tran).sum())}/{len(b)} = {f_hi:.4f}; "
          f"ky vong neu giong o co gene {n * f_hi:.2f}")
    # du doan chot truoc AH1/AH2: tu 60% o khong gene nam o muc R thap nhat
    p60 = float(stats.binom.cdf(k_lo, n, 0.60))
    up = 1 - 0.05 ** (1 / n) if k_lo == 0 else float("nan")
    print(f"  neu ti le that o muc thap nhat la 0,60 (AH1/AH2): P(thay <= {k_lo} tren {n}) = {p60:.3g}")
    if k_lo == 0:
        print(f"  can tren 95% mot phia cua ti le o muc thap nhat khi thay 0/{n}: {up:.3f}")
    if n >= 2:
        fe = stats.fisher_exact([[k_lo, n - k_lo], [int((b == t.thap_nhat_R).sum()), len(b) - int((b == t.thap_nhat_R).sum())]])[1]
        print(f"  Fisher hai phia (muc thap nhat x nhom): p = {fe:.3f}")
    mw2 = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
    mwl = stats.mannwhitneyu(a, b, alternative="less").pvalue
    print(f"  Mann Whitney: hai phia p = {mw2:.3f} (kiem toan vien bao 0,666 TET va 0,958 AXO); "
          f"mot phia 'thap hon' p = {mwl:.4f} (ban goc bao 0,6757 TET va 0,4791 AXO)")
print("\nluu y TET: tran (32) chi cach muc R thap nhat (16) MOT nac, va 97,8% o co gene cung o do;")
print("  'o tran' cua TET nghia la 'khong o muc thap nhat', khong do duoc 'khang manh toi dau'.")

# ------------------------------------------------------------------------------------ 6. duong khac cho (a)
line("6. KET LUAN '(a) do sat nguong: bac' CO CAN TOI 24 O BI CHAN KHONG: hai duong KHONG dung tran bang")
print("6a. Khoang trong cua phan bo MIC. Neu o khang trong gene la duoi cua nhieu phep do quanh muc hoang da,")
print("    so bo gen phai GIAM DAN khi di len: nhieu o ngay duoi nguong hon o tren nguong.")
print("    Mau: bo gen ma luat noi KHONG cho thuoc ay (khong ho nao duoc liet).")
gap = []
for d in DRUGS:
    r = rule(d)
    v = mic[d][~r]; c = con[d][~r]
    ct = pd.crosstab(v, c).reindex(columns=["S", "I", "R"], fill_value=0)
    allv = sorted(mic[d].unique())
    t = T[T.thuoc == d].iloc[0]
    # hai nac ngay duoi muc R thap nhat tren thang pha loang doi (co the khong xuat hien trong du lieu)
    lowR = t.thap_nhat_R
    # FIS: R la '>256' nen muc ngay duoi la chinh 256 (S) va 128
    duoi = [lowR, lowR / 2] if d == "FIS" else [lowR / 2, lowR / 4]
    n_duoi = [int(((v == x) & (c != "R")).sum()) for x in duoi]
    nR = int((c == "R").sum())
    mode_s = float(v[c == "S"].mode().iloc[0])
    gap.append(dict(thuoc=d, n_khong_ho=int((~r).sum()), mode_nhay=mode_s,
                    dem_theo_gia_tri=" ".join(f"{x:g}:{int((v == x).sum())}" for x in allv),
                    muc_ngay_duoi=f"{duoi[0]:g}", n_ngay_duoi=n_duoi[0],
                    muc_duoi_hai_nac=f"{duoi[1]:g}", n_duoi_hai_nac=n_duoi[1], n_R_khong_ho=nR,
                    nac_tu_mode_toi_R=int(round(np.log2((BP_R[d]) / mode_s)))))
G = pd.DataFrame(gap)
print(G.to_string(index=False))
print("  doc: AMP khong bo gen nao (ca cohort) o 8 hay 16, ma 12 o khong ho nam tu 32 tro len -> mot dinh rieng, khong phai duoi.")
print("       CHL thi khac: mode nhay la 8, chi cach nguong 2 nac, va co o trung gian -> rieng CHL 'sat nguong' con kha di.")

print("\n6a'. Cung phep ay, mau hep hon: chi bo gen mang 0 ho gene AMR (quan the hoang da sach, khong lan blaCARB vao AUG).")
zero_all = (fam.sum(axis=1) == 0).to_numpy()
print("     Thang pha loang doi tu mode nhom nhay len toi tran (nac khong xuat hien trong du lieu dem la 0).")
print("     'giam dan' = so bo gen khong tang lai o nac nao khi di len -> hinh dang khong loai duoc duoi nhieu;")
print("     'dinh rieng' = sau khi giam, so bo gen TANG lai o muc khang -> khong phai duoi cua mot phan bo quanh mode.")
gz = []
for d in DRUGS:
    v = mic[d][zero_all]; c = con[d][zero_all]
    mode_s = float(v[c == "S"].mode().iloc[0])
    tran_d = float(mic[d].max())
    steps = []
    x = mode_s
    while x <= tran_d:
        steps.append(x); x *= 2
    seq = []
    for x in steps:
        if d == "FIS" and x == tran_d:      # 256 mang ca S ('=256') va R ('>256'): tach hai nac
            seq.append((f"{x:g}S", int(((v == x) & (c == "S")).sum())))
            seq.append((f">{x:g}R", int(((v == x) & (c == "R")).sum())))
        else:
            seq.append((f"{x:g}", int((v == x).sum())))
    cnts = [k for _, k in seq]
    tang_lai = any(cnts[i] > cnts[i - 1] for i in range(1, len(cnts)))
    gz.append(dict(thuoc=d, n=int(zero_all.sum()), R=int((c == "R").sum()), I=int((c == "I").sum()),
                   tu_mode_len_tran=" ".join(f"{a}:{k}" for a, k in seq),
                   hinh_dang="dinh rieng" if tang_lai else "giam dan"))
GZ = pd.DataFrame(gz)
print(GZ.to_string(index=False))
kg_d = KG.groupby("thuoc").size()
dr = [d for d in GZ.thuoc[GZ.hinh_dang == "dinh rieng"]]
gd = [d for d in GZ.thuoc[GZ.hinh_dang == "giam dan"]]
print(f"  dinh rieng: {dr} -> {int(sum(kg_d.get(d, 0) for d in dr))} tren {len(KG)} o khong gene "
      f"(trong do AXO chi 1 o, mot o khong lam nen mot dinh)")
print(f"  giam dan  : {gd} -> {int(sum(kg_d.get(d, 0) for d in gd))} tren {len(KG)} o khong gene; "
      f"rieng cac thuoc nay hinh dang phan bo KHONG loai duoc 'duoi nhieu'")
print("  o khong gene cua cac thuoc 'giam dan' thuoc bo gen nao:")
print(KG[KG.thuoc.isin(gd)][["specimen", "thuoc", "mic", "so_ho", "kieu_hinh"]].to_string(index=False))

print("\n6b. Khang nhieu lop cung luc. Sai so AST doc lap (kha nang E cua chot truoc 06/12: 'mot thuoc, sat breakpoint')")
print("    kho roi vao 2 toi 4 lop thuoc khac nhau tren cung mot bo gen.")
LOP = {"AMP": "BL", "AUG": "BL", "AXO": "BL", "FOX": "BL", "CHL": "C", "FIS": "Su", "TET": "T"}
KG["lop"] = KG.thuoc.map(LOP)
pg = KG.groupby("genome").agg(specimen=("specimen", "first"), nam=("nam", "first"), so_o=("thuoc", "size"),
                              thuoc=("thuoc", lambda v: " ".join(sorted(v))),
                              so_lop=("lop", "nunique"), so_ho=("so_ho", "first"),
                              kieu_hinh=("kieu_hinh", "first")).sort_values(["so_lop", "so_o"], ascending=False)
print(pg.to_string())
multi = pg.index[pg.so_lop >= 2]
n_multi_cells = int(KG.genome.isin(multi).sum())
kc = KG[KG.thuoc.isin(chan)]
print(f"\n  bo gen co o khong gene o tu 2 lop thuoc tro len: {len(multi)} tren {len(pg)}; chung mang {n_multi_cells} tren {len(KG)} o")
print(f"  trong 24 o thuoc nam thuoc bi chan: {int(kc.genome.isin(multi).sum())} o nam trong bo gen nhieu lop; "
      f"{int((~kc.genome.isin(multi)).sum())} o la o don lop")
tet32 = set(KG[(KG.thuoc == 'TET') & (KG.mic == 32)].genome)
print(f"  trong 24 o ay: {int(kc.genome.isin(tet32).sum())} o nam trong bo gen co them mot o TET khong gene o 32")
don = pg[pg.so_lop == 1]
print(f"  {len(don)} bo gen don lop: thuoc {don.thuoc.value_counts().to_dict()}; trong do kieu hinh con mang token "
      f"S hoac Gen (khang them ngoai 7 thuoc): {int(don.kieu_hinh.map(lambda x: any(t in tok_pattern(x) for t in ('S', 'Gen'))).sum())}")

# phep doi cho: giu so o khong gene cua tung lop, rai doc lap len cac bo gen 0 ho, dem bo gen trung tu 2 lop
zero = (fam.sum(axis=1) == 0).to_numpy()
kz = KG[KG.so_ho == 0]
per_class = kz.groupby("lop").genome.nunique().to_dict()
obs = int((kz.groupby("genome").lop.nunique() >= 2).sum())
nz = int(zero.sum())
rng = np.random.default_rng(20261208)
B = 20000
cnt = np.zeros(B, int)
for b_ in range(B):
    hit = np.zeros(nz, int)
    for lop, k in per_class.items():
        hit[rng.choice(nz, size=k, replace=False)] += 1
    cnt[b_] = int((hit >= 2).sum())
print(f"\n  phep doi cho tren {nz} bo gen 0 ho: so bo gen khong gene theo lop {per_class}; "
      f"quan sat {obs} bo gen trung tu 2 lop;")
print(f"    neu cac lop roi doc lap: trung binh {cnt.mean():.3f}, lon nhat trong {B} lan {cnt.max()}, "
      f"P(>= {obs}) = {(cnt >= obs).sum()}/{B} (< {1 / B:.0e} neu bang 0)")

print("\n6c. Co phai ca khay doc lech len (nhieu tuong quan giua cac thuoc) khong: MIC cua cac thuoc ma 17 bo gen ay NHAY,")
print("    so voi mode cua 916 bo gen 0 ho. Lech ca khay thi thuoc nhay cung phai doc cao.")
mode0 = {d: float(mic[d][zero_all & (con[d] == "S").to_numpy()].mode().iloc[0]) for d in DRUGS}
g17 = list(pg.index)
sh = []
for g_ in g17:
    for d in DRUGS:
        if con.at[g_, d] == "S":
            sh.append(dict(genome=g_, thuoc=d, nac=float(np.log2(mic.at[g_, d] / mode0[d]))))
SH = pd.DataFrame(sh)
print(f"    mode nhom nhay (0 ho): {mode0}")
print(f"    o nhay cua 17 bo gen: {len(SH)}; lech so voi mode (so nac log2): {SH.nac.round().astype(int).value_counts().sort_index().to_dict()}")
ref = []
for d in DRUGS:
    m_ = zero_all & (con[d] == "S").to_numpy() & ~np.isin(src.index, g17)
    ref.extend(np.log2(mic[d][m_] / mode0[d]).round().astype(int).tolist())
ref = pd.Series(ref)
print(f"    doi chung, o nhay cua cac bo gen 0 ho con lai: {len(ref)}; lech: {ref.value_counts().sort_index().to_dict()}")
print(f"    ti le o nhay lech tu +2 nac: 17 bo gen {float((SH.nac >= 2).mean()):.4f} ({int((SH.nac >= 2).sum())}/{len(SH)}); "
      f"doi chung {float((ref >= 2).mean()):.4f} ({int((ref >= 2).sum())}/{len(ref)})")
print(f"    trung binh lech: 17 bo gen {SH.nac.mean():+.3f} nac; doi chung {ref.mean():+.3f} nac; "
      f"Mann Whitney hai phia p = {stats.mannwhitneyu(SH.nac, ref, alternative='two-sided').pvalue:.3g}")
print("    lech theo thuoc (so o nhay cua 17 bo gen, theo so nac so voi mode):")
print(pd.crosstab(SH.thuoc, SH.nac.round().astype(int)).to_string())
hi = SH[SH.nac >= 2]
ampR17 = set(KG[KG.thuoc == "AMP"].genome)
print(f"    {len(hi)} o lech tu +2 nac: thuoc {hi.thuoc.value_counts().to_dict()}; trong do thuoc bo gen co o AMP khong gene: "
      f"{int(hi.genome.isin(ampR17).sum())}")
print("    -> khong phai ca khay lech: cho lech don het vao AUG cua cac bo gen khang AMP, cac thuoc khac o dung mode.")

print("\n6d. AUG la thuoc do KHONG bi chan o vung nhay (1, 2, 4, 8, 16): doc AUG cua 12 o AMP khong gene.")
print("    Mot beta-lactamase that (blaTEM, blaCARB) day AUG len vai nac du van xep nhay hoac trung gian;")
print("    nhieu phep do AMP thi khong co ly do gi keo AUG theo.")
bla_cols = [c_ for c_ in fam.columns if c_.startswith("bla")]
only_tem = ((fam["blaTEM"] == 1) & (fam[[c_ for c_ in bla_cols if c_ != "blaTEM"]].sum(axis=1) == 0)).to_numpy()
only_carb = ((fam["blaCARB"] == 1) & (fam[[c_ for c_ in bla_cols if c_ != "blaCARB"]].sum(axis=1) == 0)).to_numpy()
ampR = (con["AMP"] == "R").to_numpy(); ampS = (con["AMP"] == "S").to_numpy()
is_kg_amp = np.isin(src.index, list(ampR17))
grp = {
    "0 ho, AMP nhay (hoang da)": zero_all & ampS,
    "chi blaTEM, AMP khang": only_tem & ampR,
    "chi blaCARB, AMP khang": only_carb & ampR,
    "12 o AMP khong gene": is_kg_amp,
}
for ten, m_ in grp.items():
    v = mic["AUG"][m_]
    print(f"    {ten:28s} n={int(m_.sum()):4d}  AUG: {v.value_counts().sort_index().to_dict()}  "
          f"trung vi {float(v.median()):g}; ti le AUG tu 4 tro len {float((v >= 4).mean()):.3f}")
a_ = mic["AUG"][is_kg_amp].to_numpy()
w_ = mic["AUG"][zero_all & ampS].to_numpy()
t_ = mic["AUG"][only_tem & ampR].to_numpy()
print(f"    12 o so voi hoang da: Mann Whitney hai phia p = {stats.mannwhitneyu(a_, w_, alternative='two-sided').pvalue:.3g}; "
      f"Fisher (AUG >= 4): p = {stats.fisher_exact([[int((a_ >= 4).sum()), int((a_ < 4).sum())], [int((w_ >= 4).sum()), int((w_ < 4).sum())]])[1]:.3g}")
if len(t_):
    print(f"    12 o so voi bo gen chi mang blaTEM: Mann Whitney hai phia p = {stats.mannwhitneyu(a_, t_, alternative='two-sided').pvalue:.3g}")
print("    -> 12 o AMP khong gene mang dau cua mot beta-lactamase that tren mot thuoc do khong bi chan: khang that, khong phai nhieu.")
print("       (Day van KHONG do duoc AMP cao toi dau; no chi noi kieu hinh AMP la that.)")
# 'y nhu o co gene' co dung tren thuoc do nay khong: so voi bo gen chi mang blaTEM, cung thoi ky
old_m = (year <= 2016).to_numpy()
# bo hai bo gen co AUG tu 16 (kieu hinh giong blaCARB / blaCMY), con lai la kieu 'giong blaTEM'
kg_tem_like = is_kg_amp & (mic["AUG"] <= 8).to_numpy()
print("\n    so sanh hep: o AMP khong gene co AUG tu 8 tro xuong (kieu 'giong blaTEM') so voi bo gen chi mang blaTEM, theo thoi ky")
for ten, e_ in (("2015-2016", old_m), ("2017-2022", ~old_m), ("ca cohort", np.ones(len(src), bool))):
    x1 = mic["AUG"][kg_tem_like & e_]; x2 = mic["AUG"][only_tem & ampR & e_]
    msg = f"      {ten}: khong gene n={len(x1)} AUG {x1.value_counts().sort_index().to_dict()} | chi blaTEM n={len(x2)} AUG {x2.value_counts().sort_index().to_dict()}"
    if len(x1) >= 2 and len(x2) >= 2:
        fe_ = stats.fisher_exact([[int((x1 <= 4).sum()), int((x1 > 4).sum())], [int((x2 <= 4).sum()), int((x2 > 4).sum())]])[1]
        msg += (f" | AUG <= 4: {int((x1 <= 4).sum())}/{len(x1)} so voi {int((x2 <= 4).sum())}/{len(x2)}, Fisher hai phia p = {fe_:.3g}; "
                f"Mann Whitney hai phia p = {stats.mannwhitneyu(x1, x2, alternative='two-sided').pvalue:.3g}")
    print(msg)
print("    khong dat dieu kien gi len nhom khong gene (ca 12 o), so voi MOI o AMP khang co gene:")
co_gene_amp = np.isin(src.index, list(C[(C.thuoc == "AMP") & (C.loai == "co_gene")].genome))
for ten, e_ in (("2015-2016", old_m), ("ca cohort", np.ones(len(src), bool))):
    x1 = mic["AUG"][is_kg_amp & e_]; x2 = mic["AUG"][co_gene_amp & e_]; x3 = mic["AUG"][only_tem & ampR & e_]
    f12 = stats.fisher_exact([[int((x1 <= 4).sum()), int((x1 > 4).sum())], [int((x2 <= 4).sum()), int((x2 > 4).sum())]])[1]
    f13 = stats.fisher_exact([[int((x1 <= 4).sum()), int((x1 > 4).sum())], [int((x3 <= 4).sum()), int((x3 > 4).sum())]])[1]
    print(f"      {ten}: AUG <= 4 o khong gene {int((x1 <= 4).sum())}/{len(x1)}; o co gene (moi ho) {int((x2 <= 4).sum())}/{len(x2)}, "
          f"Fisher p = {f12:.3g}; chi blaTEM {int((x3 <= 4).sum())}/{len(x3)}, Fisher p = {f13:.3g}")
print("    (mo ta, khong chot truoc, n nho: chi de biet cau 'y nhu o co gene' co dung tren thuoc do duy nhat khong bi chan hay khong)")
print("    -> AUG cua 12 o AMP khong gene cao hon hoang da ro ret (khong phai nhieu) NHUNG thap hon o co gene:")
print("       tren thuoc do duy nhat khong bi chan, chung KHONG 'y nhu o co gene'.")

# bang 34 o de lam chung
KG2 = KG.merge(T[["thuoc", "tran", "thap_nhat_R", "bi_chan"]], on="thuoc")
KG2["o_tran"] = KG2.mic == KG2.tran
KG2["o_muc_R_thap_nhat"] = KG2.mic == KG2.thap_nhat_R
KG2["mang_thong_tin"] = ~KG2.bi_chan
KG2["AUG_cua_bo_gen"] = KG2.genome.map(mic["AUG"])
KG2["so_lop_khong_gene_cua_bo_gen"] = KG2.genome.map(pg.so_lop)
KG2.sort_values(["thuoc", "genome"]).to_csv(OUT / "verify_ah_C3_adjudicate_cells.csv", index=False)

# ------------------------------------------------------------------------------------ 7. phan xu
line("7. PHAN XU")
print(f"- Con so: {k33}/{n34} dung. Tran 32 = nguong cho AMP, AUG, CHL, FOX; FIS tran 256 < 512: dung.")
print(f"- Cho lech: KHONG o phep dem (cung 34 o, cung dinh nghia tran = gia tri lon nhat cua cot MIC).")
print("  Lech o cho GOP: ban goc gop 7 thuoc thanh mot ti le roi doc la 'khang het muc';")
print("  kiem toan vien tach 5 thuoc bi chan (24 o, xac suat o tran = 1) khoi 2 thuoc con cho (10 o).")
print("  Chot truoc AH3 cua chinh ban goc: voi 5 thuoc ay 'cau hoi (a) khong tra loi duoc bang du lieu nay',")
print("  va phep thu (a) chot truoc chi la AH1 (TET) va AH2 (AXO). Cach tach cua kiem toan vien khop chot truoc.")
print(f"- So o mang thong tin: {int(Di.n_khong_gene.sum())} tren {n34} (TET 9, AXO 1); 9 o tran, 0 o muc R thap nhat.")
print("- 'Khang het muc' cho ca 34 o: du lieu khong do duoc cho 24 o (va voi TET, tran chi cach muc thap nhat 1 nac).")
print("  Cung bang ay cho ra '24 tren 34 o nam o nong do thap nhat con khang' (cot o_thap_khong_gene cua ban goc).")
print("  Cau do duoc: 'tren bang nay khong phan biet duoc voi o co gene; o TET khong o nao o muc thap nhat (0 tren 9)'.")
print("  Tren thuoc do duy nhat khong bi chan (AUG cua 12 o AMP) chung con THAP hon o co gene (6d), nen 'y nhu o co gene' cung qua tay.")
print("- Ket luan '(a) khong phai nhieu sat nguong' VAN DUNG, nhung nho 9 o TET, khoang trong phan bo MIC (6a'),")
print("  khang nhieu lop cung luc (6b) va AUG lech cua 12 o AMP (6d), khong nho con so 33 tren 34.")
print("  Ti le 0,0046, tap 34 o dat sang mot ben va khuyen nghi hoi phong giu chung khong doi.")
print("- Kiem toan vien: moi con so toi tinh lai deu trung (655/655, 24, 10, 182/186, 8,81, p 0,666 va 0,958, FIS 256: 207 R va 2 S).")
print("  Khong thay loi rieng. Cach noi 'one step above the breakpoint' hoi long: gia tri tran BANG muc R thap nhat, khong cao hon mot nac.")
