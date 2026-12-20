"""Kiem lai DOC LAP dot AO (results/gr1_catalog_20261208/PREREGISTRATION_AO.md):
nhom bat thuong di theo lo gui mau, lo do, hay lo giai trinh tu.

  /c/Python313/python.exe code/gr1_audit/recheck_ao.py > results/gr1_audit_20261208/recheck_ao_console.txt

Duong doc lap:
  - KHONG import cat.py, common.py, cohort.py. Doc thang tep tho, tu viet lai tung dinh nghia theo
    loi van cua ban chot truoc (S20 theo bang "Dinh nghia dung chung" cua PREREGISTRATION 06/12).
  - canon.py chi duoc doc de lay FAM_DRUG (danh muc goc); danh muc sua go tay. Khong con so chot
    truoc nao cua dot AO phu thuoc danh muc; no chi dung o mot phep doi chieu hau nghiem.
  - KHONG doc part_ao.py, part_ao_console.txt hay ao_*.csv (hai duong phai mu voi nhau).
  - Thu tu dong la thu tu cua source_samples.csv (khac thu tu npz ma ban goc dung); moi phep noi di
    qua khoa genome_id, khong di qua vi tri.

Cac cach doc em phai chon o cho ban chot truoc khong noi ro (in lai o muc 9, do nhay o phan HAU NGHIEM):
  (a) AO1, "cap ngau nhien cung tien_to" = MOI cap khong thu tu cung tien_to dang AM, gop lai.
  (b) AO3, "ky vong tu nen" = ky vong chinh xac cua phep rut phan tang: E_r = tong_p n_p * |nen_p giao r| / |nen_p|.
  (c) p hoan vi = (so lan >= quan sat + 1) / (so lan + 1), nhu part_a_posthoc.py dem 06/12.
  (d) "lien BioSample" KHONG doi cung tien_to (dinh nghia khong ghi), nhung chi tinh tren bo gen tien to AM.
  (e) moi cap (tap, nen) dung mot bo sinh so moi, hat 20261209, de con so khong phu thuoc thu tu chay.
  (f) nhanh phu "moi bo gen cua nam" = moi bo gen cung tien_to (tien_to va Data Year lech nhau 1 bo gen).

Thu tu in: muc 0 toi 2 la kiem tra dau vao va dung cac tap; muc 3 toi 9 la MOI con so chot truoc va
phan quyet; sau dong ke co chu HAU NGHIEM la do nhay va doi chieu, khong phai du doan chot truoc.

Tep tao ra (chi trong results/gr1_audit_20261208/): recheck_ao_console.txt (stdout), recheck_ao_s20.csv,
recheck_ao_z16.csv, recheck_ao_vung.csv, recheck_ao_chuoi.csv, recheck_ao_du_doan.csv, recheck_ao_cua_so.csv.
"""
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True   # khong de lai __pycache__ khi doc canon.py (chi duoc tao tep recheck_ao_*)

import numpy as np   # noqa: E402
import pandas as pd   # noqa: E402
from scipy.stats import spearmanr   # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 260)
pd.set_option("display.max_columns", 80)
pd.set_option("display.max_rows", 500)
pd.set_option("display.max_colwidth", 70)

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_audit_20261208"
HAT = 20261209
N_HV = 10_000
CUA_SO = 2
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]


def tieu_de(t):
    print("\n" + "=" * 30, t)


def dat(ok):
    return "dat" if ok else "TRUOT"


def dem(x):
    """Dem gia tri, tra ve tu dien thuong (khoa da sap, so nguyen thuong) de in cho gon."""
    vc = pd.Series(np.asarray(x, dtype=object)).value_counts().sort_index()
    return {(k.item() if hasattr(k, "item") else k): int(v) for k, v in vc.items()}


# ====================================================================== 0. nap du lieu tho
tieu_de("0. NAP DU LIEU THO VA KIEM TRA DAU VAO")
src = pd.read_csv(DATA / "source_samples.csv", dtype=str)
print(f"source_samples.csv: {src.shape[0]} dong x {src.shape[1]} cot")
CAN = (["Specimen ID", "NCBI Accession Number", "Data Year", "Region Name", "Resistance Pattern",
        "Resistance Determinants"] + [f"{d} Concl" for d in PRIMARY])
assert not [c for c in CAN if c not in src.columns]
nan_cot = {c: int(src[c].isna().sum()) for c in CAN if src[c].isna().any()}
print("o NaN o cac cot can dung:", nan_cot if nan_cot else "khong co o nao")
assert not nan_cot, "co NaN o cot can dung, phai xu ly truoc"
print(f"Specimen ID duy nhat: {src['Specimen ID'].is_unique} | so BioSample duy nhat: "
      f"{src['NCBI Accession Number'].is_unique} | kieu khoa: chuoi ({src['Specimen ID'].dtype})")

smap = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str)
assert list(smap.columns) == ["BioSample", "GenBank"]
assert smap.BioSample.is_unique and smap.GenBank.is_unique and smap.notna().all().all()
src["genome_id"] = src["NCBI Accession Number"].map(dict(zip(smap.BioSample, smap.GenBank)))
assert src.genome_id.notna().all() and src.genome_id.is_unique
print(f"SAMN2GCA.txt: {len(smap)} dong, mot BioSample mot GenBank | noi duoc {int(src.genome_id.notna().sum())} "
      f"tren {len(src)} bo gen, khoa genome_id duy nhat")
t = src.set_index("genome_id")
N = len(t)

z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
npz_genomes = [str(g) for g in z["genomes"]]
Xacc = z["X"]
assert len(set(npz_genomes)) == len(npz_genomes) == N and set(npz_genomes) == set(t.index)
assert Xacc.shape[0] == N and Xacc.shape[1] == len(z["genes"])
vi_tri_npz = pd.Series(np.arange(N), index=npz_genomes).reindex(t.index).to_numpy()
assert not np.isnan(vi_tri_npz.astype(float)).any()
print(f"accessory_original.npz: X {Xacc.shape} {Xacc.dtype}, tap khoa trung voi bang mau: True | "
      f"thu tu npz trung thu tu bang mau: {npz_genomes == list(t.index)} (khong can, noi qua khoa)")

folds = pd.read_csv(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", dtype=str)
assert folds.genome_id.is_unique and set(folds.genome_id) == set(t.index)
folds = folds.set_index("genome_id").reindex(t.index)
assert folds[["cluster_L150", "cluster_L300"]].notna().all().all()
k150 = folds.cluster_L150.astype(int).to_numpy()
k300 = folds.cluster_L300.astype(int).to_numpy()
print(f"folds.csv: {len(folds)} dong, tap khoa trung: True | so cum L150 {len(np.unique(k150))}, L300 {len(np.unique(k300))}")

uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
HO = [c for c in uni.columns if c not in ("cohort", "key")]
assert len(HO) == 30, len(HO)
ui = uni[uni.cohort == "internal"]
assert ui.key.is_unique and set(ui.key) == set(t.index) and len(ui) == N
F = ui.set_index("key")[HO].apply(pd.to_numeric, errors="coerce").reindex(t.index)
assert F.notna().all().all(), "ma tran ho co NaN sau khi noi"
assert set(np.unique(F.to_numpy())) <= {0, 1}, np.unique(F.to_numpy())
F = F.astype(int)
print(f"unified_family_amr.csv: {uni.shape[0]} dong ({(uni.cohort == 'internal').sum()} noi bo, "
      f"{(uni.cohort == 'external').sum()} ngoai), {len(HO)} cot ho | noi bo: khoa trung voi bang mau, "
      f"khong NaN, gia tri chi 0 va 1")
ue = uni.loc[uni.cohort == "external", "key"]
print(f"  (bay khoa ngoai: doc chuoi {ue.nunique()} khoa duy nhat tren {len(ue)} dong; neu doc thanh so thuc "
      f"chi con {ue.astype(float).nunique()} khoa. Dot AO khong dung cohort ngoai, khoa noi bo dang GCA_ nen khong dinh bay.)")

# ====================================================================== 1. cac cot dinh nghia
tieu_de("1. CAC COT DINH NGHIA (tien_to, so, samn, nam, vung, do tre)")
m = t["Specimen ID"].str.extract(r"^(\d{4}[A-Z]+)-(\d+)")
assert m.notna().all().all(), "co Specimen ID khong khop bieu thuc"
pre = m[0].to_numpy(dtype=object).astype(str)
so = m[1].astype(int).to_numpy()
# kiem cheo bieu thuc bang cach tach tay o dau gach ngang
tach = t["Specimen ID"].str.split("-", n=1, expand=True)
assert (tach[0].to_numpy(dtype=object).astype(str) == pre).all() and (tach[1].astype(int).to_numpy() == so).all()
am = np.array([bool(re.fullmatch(r"\d{4}AM", p)) for p in pre])
samn_txt = t["NCBI Accession Number"]
assert samn_txt.str.fullmatch(r"SAMN\d+").all()
samn = samn_txt.str.slice(4).astype("int64").to_numpy()
nam = t["Data Year"].str.rstrip("*").astype(int).to_numpy()
assert t["Region Name"].str.fullmatch(r"Region \d+").all()
vung = t["Region Name"].str.replace("Region ", "", regex=False).astype(int).to_numpy()
VUNG = sorted(np.unique(vung))
NV = len(VUNG)
vcode = np.searchsorted(VUNG, vung)
TT = sorted(set(pre))
print(f"tien to: {dem(pre)}")
print(f"dang AM: {int(am.sum())} bo gen | dang khac: {int((~am).sum())} bo gen "
      f"{sorted(t['Specimen ID'][~am])}")
print(f"(tien_to, so) duy nhat: {not pd.DataFrame(dict(a=pre, b=so)).duplicated().any()} | samn duy nhat: "
      f"{len(np.unique(samn)) == N}")
nam_tt = np.array([int(p[:4]) for p in pre])
lech = np.where(nam_tt != nam)[0]
print(f"nam trong tien_to khac Data Year: {len(lech)} bo gen "
      f"{[(t['Specimen ID'].iloc[i], t['Data Year'].iloc[i]) for i in lech]}")
for y in (2015, 2016):
    print(f"  nam {y}: Data Year {int((nam == y).sum())} bo gen, tien_to {y}AM {int((pre == f'{y}AM').sum())}, "
          f"hai tap trung nhau: {bool(((nam == y) == (pre == f'{y}AM')).all())}")
print(f"vung: {NV} vung, dem ca cohort {dem(vung)}")
biet = {4: 223, 5: 187, 3: 164, 6: 148, 7: 106, 2: 88, 9: 79, 8: 69, 1: 66, 10: 37}
print(f"  khop voi so ghi trong ban chot truoc: {dem(vung) == biet}")

# do tre giai trinh tu (PREREGISTRATION 06/12): moc cua nam Y = phan vi 5 cua so BioSample cac chung nam Y;
# do tre = (nam lon nhat co moc khong vuot so BioSample cua chung) tru nam phan lap
MOC = {int(y): float(np.percentile(samn[nam == y], 5)) for y in sorted(np.unique(nam))}


def tinh_do_tre(sm, y):
    ys = [yy for yy, v in MOC.items() if v <= sm]
    return (max(ys) if ys else y) - y


do_tre = np.array([tinh_do_tre(a, b) for a, b in zip(samn, nam)])
print("moc phan vi 5 cua so BioSample theo nam:", {y: round(v) for y, v in MOC.items()})
print("do tre theo nam (hang = nam, cot = do tre):")
print(pd.crosstab(pd.Series(nam, name="nam"), pd.Series(do_tre, name="do_tre")).to_string())

# ====================================================================== 2. S20, 0 ho gene, Z16
tieu_de("2. CAC TAP: S20, BO GEN 0 HO GENE, Z16")


def token_kieu_hinh(x):
    return [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)


def token_gene(x):
    return [] if (not isinstance(x, str) or x.startswith("No ")) else x.split()


def co(tokens, bieu_thuc):
    return any(re.search(bieu_thuc, tk) for tk in tokens)


kh = [token_kieu_hinh(x) for x in t["Resistance Pattern"]]
gn = [token_gene(x) for x in t["Resistance Determinants"]]
ghep = sum("".join(a) == x for a, x in zip(kh, t["Resistance Pattern"]) if not x.startswith("No "))
print(f"token kieu hinh: {sum(1 for x in t['Resistance Pattern'] if not x.startswith('No '))} bo gen co kieu hinh, "
      f"ghep lai dung nguyen chuoi o {ghep} bo gen")
R = {d: (t[f"{d} Concl"] == "R").to_numpy() for d in PRIMARY}
print("Concl theo thuoc:", {d: dem(t[f"{d} Concl"]) for d in PRIMARY})
TOK = {"AMP": "A", "AUG": "Au", "AXO": "Cx", "CHL": "C", "FIS": "Su", "FOX": "Fox", "TET": "T"}
print("token kieu hinh so voi Concl == R (so bo gen lech):",
      {d: int((np.array([tk in a for a in kh]) != R[d]).sum()) for d, tk in TOK.items()})

BT = {"AMP": r"^bla", "AXO": r"^blaCMY|^blaCTX|^blaSHV|^blaFOX", "C": r"^floR|^cmlA|^catA", "Su": r"^sul",
      "T": r"^tet\(", "Gen": r"^aac\(3\)|^ant\(2''\)", "Cot": r"^dfrA"}
G = {k: np.array([co(a, b) for a in gn]) for k, b in BT.items()}
Rgen = np.array(["Gen" in a for a in kh])
Rcot = np.array(["Cot" in a for a in kh])
FN = {
    "BL": (R["AMP"] & ~G["AMP"]) | (R["AXO"] & ~G["AXO"]),
    "C": R["CHL"] & ~G["C"],
    "Su": R["FIS"] & ~G["Su"],
    "T": R["TET"] & ~G["T"],
    "Gen": Rgen & ~G["Gen"],
    "Cot": Rcot & ~G["Cot"],
}
nFN = sum(v.astype(int) for v in FN.values())
S20 = nFN > 0
print("o FN theo lop (sau lop, khong tinh STR):", {k: int(v.sum()) for k, v in FN.items()})
print(f"S20 = bo gen co nFN > 0: {int(S20.sum())} bo gen (ban chot truoc goi la 20) -> "
      f"{'khop' if S20.sum() == 20 else 'KHONG KHOP, dung so dem that'}")

n_ho = F.to_numpy().sum(axis=1)
Z0 = n_ho == 0
khang7 = np.zeros(N, bool)
for d in PRIMARY:
    khang7 |= R[d]
Z16 = Z0 & khang7
khong_gene_narms = np.array([len(a) == 0 for a in gn])
print(f"bo gen mang 0 tren 30 ho gene: {int(Z0.sum())} | khang (Concl == R) it nhat mot trong bay thuoc chinh: "
      f"{int(khang7.sum())}")
print(f"Z16 = khang it nhat mot thuoc chinh VA 0 ho gene: {int(Z16.sum())} bo gen (ban chot truoc goi la 16) -> "
      f"{'khop' if Z16.sum() == 16 else 'KHONG KHOP, dung so dem that'}")
print(f"giao Z16 va S20: {int((Z16 & S20).sum())} | Z16 ngoai S20: {int((Z16 & ~S20).sum())} | "
      f"S20 ngoai Z16: {int((S20 & ~Z16).sum())}")
print(f"(doi chieu) cot NARMS ghi 'No determinants': {int(khong_gene_narms.sum())} bo gen; trong so ay 0 ho gene: "
      f"{int((khong_gene_narms & Z0).sum())}; 0 ho gene ma NARMS co ghi gene: {int((Z0 & ~khong_gene_narms).sum())}")
print(f"S20 theo tien_to: {dem(pre[S20])} | dang AM: {int((S20 & am).sum())}")
print(f"Z16 theo tien_to: {dem(pre[Z16])} | dang AM: {int((Z16 & am).sum())}")
print(f"0 ho gene theo tien_to: {dem(pre[Z0])}")
# doi chieu (chi in, khong dung de tinh): tep 06/12 liet ke cac bo gen bat dong, cot FN khac rong la S20
tep_cu = ROOT / "results/gr1_residual_20261206/a1_discordant_genomes.csv"
if tep_cu.exists():
    cu = pd.read_csv(tep_cu, dtype=str)
    cu = cu[cu.FN.notna() & (cu.FN.str.strip() != "")]
    print(f"doi chieu voi a1_discordant_genomes.csv (dem 06/12): {len(cu)} bo gen co o FN, tap khoa trung voi S20 "
          f"tu viet: {set(cu.genome_id) == set(t.index[S20])}")

# ====================================================================== cong cu lien so
pcode = np.searchsorted(TT, pre)


def ke_so_mau(idx):
    """Ma tran ke 'lien so mau' tren idx: cung tien_to (chi dang AM), |so_a - so_b| <= 2."""
    v = so[idx]; g = pcode[idx]; a = am[idx]
    A = (np.abs(v[:, None] - v[None, :]) <= CUA_SO) & (g[:, None] == g[None, :]) & a[:, None] & a[None, :]
    np.fill_diagonal(A, False)
    return A


def ke_biosample(idx, cung_tien_to=False):
    """Ma tran ke 'lien BioSample' tren idx: |samn_a - samn_b| <= 2 (chi bo gen dang AM)."""
    v = samn[idx]; a = am[idx]
    A = (np.abs(v[:, None] - v[None, :]) <= CUA_SO) & a[:, None] & a[None, :]
    if cung_tien_to:
        g = pcode[idx]
        A &= g[:, None] == g[None, :]
    np.fill_diagonal(A, False)
    return A


def T_so(idx):
    return int(ke_so_mau(idx).any(axis=1).sum())


def T_bs(idx, cung_tien_to=False):
    return int(ke_biosample(idx, cung_tien_to).any(axis=1).sum())


def T_hang_xom(idx, gia_tri, nhom=None):
    """Cach dem thu hai (sap xep, nhin hang xom ke): dung de kiem cheo ma tran ke."""
    idx = idx[am[idx]]
    if len(idx) < 2:
        return 0
    g = np.zeros(len(idx), int) if nhom is None else nhom[idx]
    o = np.lexsort((gia_tri[idx], g))
    v = gia_tri[idx][o]; gg = g[o]
    co_ban = np.zeros(len(idx), bool)
    gan = (np.diff(v) <= CUA_SO) & (gg[1:] == gg[:-1])
    co_ban[1:] |= gan; co_ban[:-1] |= gan
    return int(co_ban.sum())


def thanh_phan(idx):
    """Thanh phan lien thong (tu 2 bo gen) cua do thi lien so mau tren idx."""
    A = ke_so_mau(idx)
    cha = list(range(len(idx)))

    def tim(a):
        while cha[a] != a:
            cha[a] = cha[cha[a]]
            a = cha[a]
        return a

    for i in range(len(idx)):
        for j in range(i + 1, len(idx)):
            if A[i, j]:
                ra, rb = tim(i), tim(j)
                if ra != rb:
                    cha[rb] = ra
    nhom = {}
    for i in range(len(idx)):
        nhom.setdefault(tim(i), []).append(int(idx[i]))
    out = [sorted(v, key=lambda q: (pre[q], so[q])) for v in nhom.values() if len(v) >= 2]
    return sorted(out, key=lambda v: (pre[v[0]], so[v[0]]))


iS = np.where(S20)[0]
iZ = np.where(Z16)[0]
CHUOI = thanh_phan(iS)
chuoi_cua = {}
for c, mem in enumerate(CHUOI, 1):
    for q in mem:
        chuoi_cua[q] = f"C{c}"

# ====================================================================== 3. bang phai bao: S20
tieu_de("3. PHAI BAO: BANG 20 BO GEN CUA S20 (va bang Z16 ben duoi)")


def bang_tap(idx):
    b = pd.DataFrame(dict(
        so_mau=t["Specimen ID"].to_numpy()[idx], vung=vung[idx], nam=nam[idx],
        BioSample=samn[idx], do_tre=do_tre[idx],
        chuoi=[chuoi_cua.get(int(q), "-") for q in idx],
        Z16=np.where(Z16[idx], "co", "khong"), S20=np.where(S20[idx], "co", "khong"),
        n_ho=n_ho[idx], nFN=nFN[idx],
        lop_FN=[" ".join(k for k in FN if FN[k][q]) for q in idx],
        kieu_hinh=t["Resistance Pattern"].to_numpy()[idx],
        gene_NARMS=[x[:44] for x in t["Resistance Determinants"].to_numpy()[idx]]))
    return b.sort_values(["so_mau"]).reset_index(drop=True)


B20 = bang_tap(iS)
print(B20.drop(columns=["S20"]).to_string(index=False))
B20.to_csv(OUT / "recheck_ao_s20.csv", index=False)
print(f"\nS20: {len(iS)} bo gen | nam {dem(nam[iS])} | do tre {dem(do_tre[iS])} | thuoc Z16: {int(Z16[iS].sum())}")
print("\nbang Z16 (tap chinh):")
BZ = bang_tap(iZ)
print(BZ.drop(columns=["Z16"]).to_string(index=False))
BZ.to_csv(OUT / "recheck_ao_z16.csv", index=False)
print(f"\nZ16: {len(iZ)} bo gen | nam {dem(nam[iZ])} | do tre {dem(do_tre[iZ])} | thuoc S20: {int(S20[iZ].sum())}")

# ====================================================================== 4. bang phai bao: vung
tieu_de("4. PHAI BAO: SO BO GEN THEO VUNG")
cot_vung = {"ca_cohort": np.ones(N, bool), "nam_2015": nam == 2015, "nam_2016": nam == 2016,
            "nam_2015_2016": nam <= 2016, "0_ho_gene": Z0, "0_ho_2015_2016": Z0 & (nam <= 2016),
            "Z16": Z16, "S20": S20}
BV = pd.DataFrame({k: np.bincount(vcode[v], minlength=NV) for k, v in cot_vung.items()},
                  index=[f"Region {r}" for r in VUNG])
BV.loc["tong"] = BV.sum()
print(BV.to_string())
BV.to_csv(OUT / "recheck_ao_vung.csv")

# ====================================================================== 5. AO1
tieu_de("5. AO1: cap lien so mau co cung vung khong (ca cohort, chi tien to AM)")


def dem_cap(mask):
    rows = []
    for p in sorted(set(pre[mask])):
        ix = np.where(mask & (pre == p))[0]
        iu = np.triu_indices(len(ix), k=1)
        d = np.abs(so[ix][:, None] - so[ix][None, :])[iu]
        cung = (vung[ix][:, None] == vung[ix][None, :])[iu]
        lien = d <= CUA_SO
        rows.append(dict(tien_to=p, n=len(ix), cap=len(d), cap_cung_vung=int(cung.sum()),
                         cap_lien=int(lien.sum()), cap_lien_cung_vung=int((lien & cung).sum())))
    b = pd.DataFrame(rows)
    b["ti_le_lien"] = (b.cap_lien_cung_vung / b.cap_lien.clip(lower=1)).round(4)
    b["ti_le_ngau_nhien"] = (b.cap_cung_vung / b.cap.clip(lower=1)).round(4)
    return b


P1 = dem_cap(am)
print(P1.to_string(index=False))
a_lien, a_cung = int(P1.cap_lien.sum()), int(P1.cap_lien_cung_vung.sum())
a_cap, a_capcung = int(P1.cap.sum()), int(P1.cap_cung_vung.sum())
ti_lien = a_cung / a_lien
ti_nn = a_capcung / a_cap
ti_so_ao1 = ti_lien / ti_nn
print(f"\ncap lien so mau (cung tien_to AM, lech so khong qua {CUA_SO}): {a_lien} cap, cung vung {a_cung} "
      f"-> ti le {ti_lien:.4f}")
print(f"cap ngau nhien cung tien_to (moi cap cung tien_to AM, gop): {a_cap} cap, cung vung {a_capcung} "
      f"-> ti le {ti_nn:.4f}")
print(f"ti so = {ti_so_ao1:.3f}")
AO1 = ti_so_ao1 >= 3
print(f"AO1 du doan: ti le cung vung cua cap lien so gap it nhat ba lan cap ngau nhien cung tien_to -> "
      f"{ti_so_ao1:.3f} lan -> {dat(AO1)}")

# ====================================================================== 6. AO2, AO4
tieu_de("6. AO2, AO4: cac chuoi cua S20 (thanh phan lien thong cua do thi lien so mau, tu 2 bo gen)")
print(f"S20 dang AM: {int(am[iS].sum())} tren {len(iS)} | so bo gen S20 co mot bo gen S20 khac lien so mau: "
      f"{T_so(iS)} (dem 06/12 ghi 9 tren 20) | so cap lien so mau trong S20: {int(np.triu(ke_so_mau(iS), 1).sum())}")
rows = []
for c, mem in enumerate(CHUOI, 1):
    vs = sorted(set(int(vung[q]) for q in mem))
    rows.append(dict(chuoi=f"C{c}", n=len(mem), so_mau=" ".join(t["Specimen ID"].iloc[q] for q in mem),
                     vung=" ".join(str(int(vung[q])) for q in mem), so_vung=len(vs),
                     tron_mot_vung=len(vs) == 1,
                     BioSample=" ".join(str(int(samn[q])) for q in mem),
                     cum_L150=" ".join(str(int(k150[q])) for q in mem)))
BC = pd.DataFrame(rows)
print(BC.to_string(index=False))
BC.to_csv(OUT / "recheck_ao_chuoi.csv", index=False)
n_chuoi = len(CHUOI)
n_tron = int(BC.tron_mot_vung.sum()) if n_chuoi else 0
AO2 = (n_chuoi > 0) and (n_tron == n_chuoi)
print(f"AO2 du doan: moi chuoi cua S20 nam tron trong mot vung -> {n_tron} tren {n_chuoi} chuoi nam tron mot vung "
      f"-> {dat(AO2) if n_chuoi else 'khong cham duoc (khong co chuoi)'}")
vung_chuoi = sorted(set(int(vung[q]) for mem in CHUOI for q in mem))
AO4 = len(vung_chuoi) >= 3
print(f"AO4 du doan: cac chuoi cua S20 den tu it nhat ba vung khac nhau -> {len(vung_chuoi)} vung {vung_chuoi} "
      f"-> {dat(AO4) if n_chuoi else 'khong cham duoc (khong co chuoi)'}")

# ====================================================================== 7. AO3 va hai thong ke lien so
tieu_de("7. AO3 (don vung) va hai thong ke lien so, phep hoan vi phan tang theo tien_to")
print(f"moi phep: {N_HV} lan rut, hat {HAT} (bo sinh so moi cho moi cap tap va nen), "
      f"p = (so lan >= quan sat + 1) / ({N_HV} + 1)")


def hoan_vi(mask_tap, mask_nen, tang=None, reps=N_HV, hat=HAT, day_du=True):
    """Rut phan tang: trong tung tang (mac dinh tien_to), rut dung so bo gen cua tap trong nen cua tang ay."""
    tang = pcode if tang is None else tang
    rng = np.random.default_rng(hat)
    strata, E, mo_ta = [], np.zeros(NV), []
    for p in np.unique(tang[mask_tap]):
        n_p = int((mask_tap & (tang == p)).sum())
        pool = np.where(mask_nen & (tang == p))[0]
        assert len(pool) >= n_p, f"nen cua tang {p} chi co {len(pool)} bo gen, can {n_p}"
        strata.append((pool, n_p))
        E += n_p * np.bincount(vcode[pool], minlength=NV) / len(pool)
        mo_ta.append((p, n_p, len(pool)))
    obs = np.where(mask_tap)[0]
    O = np.bincount(vcode[obs], minlength=NV)
    vo_cuc = bool(((E == 0) & (O > 0)).any())
    ok = E > 0

    def chi2(cnt):
        return float((((cnt - E) ** 2)[ok] / E[ok]).sum())

    c_obs = np.inf if vo_cuc else chi2(O)
    sims = np.zeros((reps, 5))
    Osum = np.zeros(NV)
    for b in range(reps):
        idx = np.concatenate([rng.choice(pool, n_p, replace=False) for pool, n_p in strata])
        cnt = np.bincount(vcode[idx], minlength=NV)
        Osum += cnt
        sims[b, 0] = chi2(cnt)
        sims[b, 1] = cnt.max()
        if day_du:
            sims[b, 2] = T_so(idx)
            sims[b, 3] = T_bs(idx)
            sims[b, 4] = T_bs(idx, cung_tien_to=True)
    res = dict(mo_ta=mo_ta, E=E, O=O, chi2=c_obs, vo_cuc=vo_cuc, E_hv=Osum / reps, sims=sims, reps=reps,
               max_obs=int(O.max()), Tso_obs=T_so(obs), Tbs_obs=T_bs(obs), Tbs2_obs=T_bs(obs, True))
    for ten, cot, giatri in (("chi2", 0, c_obs), ("max", 1, res["max_obs"]), ("Tso", 2, res["Tso_obs"]),
                             ("Tbs", 3, res["Tbs_obs"]), ("Tbs2", 4, res["Tbs2_obs"])):
        ge = int((sims[:, cot] >= giatri - 1e-9).sum())
        res[f"ge_{ten}"] = ge
        res[f"p_{ten}"] = (ge + 1) / (reps + 1)
        res[f"p0_{ten}"] = ge / reps
        res[f"tb_{ten}"] = float(sims[:, cot].mean())
    return res


def in_don_vung(ten_tap, ten_nen, r):
    print(f"\n--- {ten_tap}, nen: {ten_nen}")
    print("  tang (tien_to: so bo gen cua tap / co cua nen):",
          ", ".join(f"{TT[p]}: {n}/{m_}" for p, n, m_ in r["mo_ta"]))
    b = pd.DataFrame(dict(quan_sat=r["O"], ky_vong=np.round(r["E"], 3),
                          ky_vong_tb_hoan_vi=np.round(r["E_hv"], 3)), index=[f"Region {v}" for v in VUNG])
    print("  " + b.T.to_string().replace("\n", "\n  "))
    print(f"  kiem: tong ky vong {r['E'].sum():.3f} = co tap {int(r['O'].sum())} | lech lon nhat giua ky vong chinh xac "
          f"va trung binh hoan vi {np.abs(r['E'] - r['E_hv']).max():.3f}")
    i_max = np.where(r["O"] == r["O"].max())[0]
    dong = ", ".join(f"Region {VUNG[i]}" for i in i_max)
    kv = ", ".join(f"{r['E'][i]:.2f}" for i in i_max)
    print(f"  vung dong nhat: {dong} voi {r['max_obs']} bo gen (ky vong {kv})")
    se = float(np.sqrt(max(r["p0_chi2"] * (1 - r["p0_chi2"]), 1e-12) / r["reps"]))
    print(f"  chi binh phuong Pearson = {r['chi2']:.3f} (trung binh duoi hoan vi {r['tb_chi2']:.3f}) | "
          f"so lan hoan vi >= quan sat: {r['ge_chi2']} tren {r['reps']} | p = {r['p_chi2']:.4f} "
          f"(khong cong 1: {r['p0_chi2']:.4f}; sai so Monte Carlo ~{se:.4f})")
    if r["vo_cuc"]:
        print("  CANH BAO: co vung ky vong 0 ma quan sat > 0 (tap khong nam trong nen), chi2 vo cuc")


def in_lien_so(ten_tap, ten_nen, r):
    print(f"  {ten_tap} | nen {ten_nen}: lien so mau T = {r['Tso_obs']} (ky vong {r['tb_Tso']:.3f}, "
          f"{r['ge_Tso']} lan >=, p = {r['p_Tso']:.4f}) | lien BioSample T = {r['Tbs_obs']} (ky vong "
          f"{r['tb_Tbs']:.3f}, {r['ge_Tbs']} lan >=, p = {r['p_Tbs']:.4f})")


TAT = np.ones(N, bool)
NEN = {"0 ho gene cung tien_to (nen chinh)": Z0, "moi bo gen cung tien_to (nhanh phu)": TAT}
KQ = {}
for ten_tap, mk in (("Z16", Z16), ("S20", S20)):
    for ten_nen, mn in NEN.items():
        KQ[(ten_tap, ten_nen)] = hoan_vi(mk, mn)

print("\n>>> 7a. thong ke don vung (chi binh phuong Pearson so voi ky vong tu nen)")
for (ten_tap, ten_nen), r in KQ.items():
    in_don_vung(ten_tap, ten_nen, r)
r3 = KQ[("Z16", "0 ho gene cung tien_to (nen chinh)")]
p_ao3 = r3["p_chi2"]
AO3 = p_ao3 > 0.05
print(f"\nAO3 du doan (phep chinh): Z16 KHONG don vung, p hoan vi tren 0,05 -> p = {p_ao3:.4f} -> {dat(AO3)}")
r3b = KQ[("Z16", "moi bo gen cung tien_to (nhanh phu)")]
print(f"  nhanh phu (rut trong moi bo gen cua nam): p = {r3b['p_chi2']:.4f} -> "
      f"{'cung chieu' if (r3b['p_chi2'] > 0.05) == AO3 else 'NGUOC chieu voi phep chinh'}")
rs = KQ[("S20", "0 ho gene cung tien_to (nen chinh)")]
rsb = KQ[("S20", "moi bo gen cung tien_to (nhanh phu)")]
print(f"  tap phu S20: nen chinh p = {rs['p_chi2']:.4f}; nhanh phu p = {rsb['p_chi2']:.4f}")

print("\n>>> 7b. PHAI BAO: hai thong ke lien so (so bo gen cua tap co mot bo gen khac cua tap lien so), p hoan vi")
for (ten_tap, ten_nen), r in KQ.items():
    in_lien_so(ten_tap, ten_nen, r)
print("  kiem cheo cach dem thu hai (sap xep, nhin hang xom ke): "
      f"S20 so mau {T_hang_xom(iS, so, pcode)} | S20 BioSample {T_hang_xom(iS, samn)} | "
      f"Z16 so mau {T_hang_xom(iZ, so, pcode)} | Z16 BioSample {T_hang_xom(iZ, samn)}")

# ====================================================================== 8. AO5, AO6
tieu_de("8. AO5: thu tu so mau va thu tu BioSample co trung nhau khong; AO6 chi cham neu AO5 truot")
rho = {}
for y in (2015, 2016):
    mk = (nam == y) & am
    r_sp = float(spearmanr(so[mk], samn[mk]).statistic)
    ra = pd.Series(so[mk]).rank().to_numpy(); rb = pd.Series(samn[mk]).rank().to_numpy()
    r_tay = float(np.corrcoef(ra, rb)[0, 1])
    rho[y] = r_sp
    print(f"nam {y}: {int(mk.sum())} bo gen (tien to {sorted(str(x) for x in set(pre[mk]))}) | Spearman(so mau, so BioSample) = "
          f"{r_sp:.4f} (tinh tay tren hang: {r_tay:.4f})")
AO5 = all(v >= 0.90 for v in rho.values())
print(f"AO5 du doan: trong tung nam 2015 va 2016, Spearman tu 0,90 tro len -> "
      f"2015: {rho[2015]:.4f}, 2016: {rho[2016]:.4f} -> {dat(AO5)}")

n_so, n_bs = T_so(iS), T_bs(iS)
print(f"\nS20: so bo gen co mot bo gen S20 khac lien so mau = {n_so} | lien BioSample = {n_bs}")
if AO5:
    AO6 = None
    print("AO6: KHONG CHAM, vi AO5 dat (ban chot truoc: chi cham neu AO5 truot). Hai con so tren chi de bao.")
else:
    AO6 = n_so > n_bs
    print(f"AO6 du doan (cham vi AO5 truot): lien so mau lon hon lien BioSample -> {n_so} so voi {n_bs} -> {dat(AO6)}")

# ====================================================================== 9. tong ket
tieu_de("9. TONG KET PHAN QUYET (cham dung theo loi van)")
TK = [
    ("AO1", f"ti le cung vung cap lien so {ti_lien:.4f} ({a_cung}/{a_lien}) so voi cap ngau nhien cung tien_to "
            f"{ti_nn:.4f}: gap {ti_so_ao1:.3f} lan (nguong 3)", dat(AO1)),
    ("AO2", f"{n_tron} tren {n_chuoi} chuoi cua S20 nam tron mot vung", dat(AO2)),
    ("AO3", f"Z16 (n {int(Z16.sum())}), chi2 {r3['chi2']:.3f}, p hoan vi {p_ao3:.4f} (nguong tren 0,05); "
            f"nhanh phu p {r3b['p_chi2']:.4f}", dat(AO3)),
    ("AO4", f"cac chuoi cua S20 den tu {len(vung_chuoi)} vung {vung_chuoi} (nguong 3)", dat(AO4)),
    ("AO5", f"Spearman 2015 {rho[2015]:.4f}, 2016 {rho[2016]:.4f} (nguong 0,90 ca hai nam)", dat(AO5)),
    ("AO6", f"S20 lien so mau {n_so} so voi lien BioSample {n_bs}",
     "khong cham (AO5 dat)" if AO6 is None else dat(AO6)),
]
for ma, so_lieu, kq in TK:
    print(f"  {ma}: {so_lieu} -> {kq}")
pd.DataFrame(TK, columns=["du_doan", "so_lieu", "phan_quyet"]).to_csv(OUT / "recheck_ao_du_doan.csv", index=False)

print("\nluat doc ket qua (chot truoc), ap may moc:")
if not AO1:
    print("  AO1 truot: theo ban chot truoc, so mau khong phai thu tu nhan theo lo gui va AO2 toi AO4 mat nghia.")
nhanh = 0
if AO1 and AO2 and AO3 and AO4:
    nhanh += 1
    print("  AO1, AO2, AO3, AO4 deu dat: cac chuoi la lo gui nhung cua NHIEU vung; cau hoi gui cho noi nhan va do.")
if not AO3:
    nhanh += 1
    dong = ", ".join(f"Region {VUNG[i]}" for i in np.where(r3["O"] == r3["O"].max())[0])
    print(f"  AO3 truot (don vung): hien tuong theo phong gui; vung dong nhat cua Z16 la {dong}.")
if (not AO5) and AO6 is not None:
    nhanh += 1
    print(f"  AO5 truot: AO6 cho {n_so} (so mau) so voi {n_bs} (BioSample); 'chieu ro' khong co nguong so trong ban "
          f"chot truoc, nguoi doc tu xet.")
if nhanh == 0:
    print("  khong roi vao nhanh nao co ten: 'moi truong hop khac: noi thang la khong tach duoc, kem bang'.")

print("\ncac cach doc em da chon o cho ban chot truoc khong noi ro (do nhay o phan hau nghiem):")
print("  (a) AO1: 'cap ngau nhien cung tien_to' = moi cap khong thu tu cung tien_to dang AM, gop lai.")
print("  (b) AO3: 'ky vong tu nen' = ky vong chinh xac cua phep rut phan tang theo tien_to.")
print("  (c) p hoan vi = (so lan >= quan sat + 1) / (so lan + 1).")
print("  (d) 'lien BioSample' khong doi cung tien_to; chi tinh bo gen tien to AM.")
print("  (e) moi cap (tap, nen) dung bo sinh so moi voi hat 20261209.")
print("  (f) nhanh phu 'moi bo gen cua nam' = moi bo gen cung tien_to.")

# ====================================================================== HAU NGHIEM
print("\n" + "#" * 100)
print("# HAU NGHIEM (post hoc): do nhay cua cac cach doc va cac phep doi chieu. KHONG phai du doan chot truoc.")
print("#" * 100)

tieu_de("H1 (HAU NGHIEM). AO1 voi cac cach doc khac cua 'cap ngau nhien'")
b_w = float((P1.cap_lien * (P1.cap_cung_vung / P1.cap)).sum() / P1.cap_lien.sum())
c_w = float((P1.cap_cung_vung.sum() - P1.cap_lien_cung_vung.sum()) / (P1.cap.sum() - P1.cap_lien.sum()))
P1k = dem_cap(TAT)
k_lien = P1k.cap_lien_cung_vung.sum() / P1k.cap_lien.sum(); k_nn = P1k.cap_cung_vung.sum() / P1k.cap.sum()
toan = float(sum(np.bincount(vcode, minlength=NV) * (np.bincount(vcode, minlength=NV) - 1)) / (N * (N - 1)))
print(f"  (a) chinh, moi cap cung tien_to AM gop: nen {ti_nn:.4f} -> ti so {ti_lien / ti_nn:.3f}")
print(f"  (b) nen can theo so cap lien cua tung tien_to: nen {b_w:.4f} -> ti so {ti_lien / b_w:.3f}")
print(f"  (c) nen chi gom cap KHONG lien so: nen {c_w:.4f} -> ti so {ti_lien / c_w:.3f}")
print(f"  (d) tinh ca 4 bo gen tien to K: lien {k_lien:.4f}, nen {k_nn:.4f} -> ti so {k_lien / k_nn:.3f}")
print(f"  (e) nen la cap bat ky cua ca cohort, khong doi cung tien_to: nen {toan:.4f} -> ti so {ti_lien / toan:.3f}")
print(f"  phan quyet AO1 doi theo cach doc: "
      f"{len({ti_lien / x >= 3 for x in (ti_nn, b_w, c_w, toan)} | {k_lien / k_nn >= 3}) > 1}")
# hoan vi vung trong tung tien_to: ti le cung vung cua cap lien so neu vung khong lien quan so mau
rng = np.random.default_rng(HAT)
ixs = {p: np.where(am & (pre == p))[0] for p in sorted(set(pre[am]))}
cap_lien_idx = []
for p, ix in ixs.items():
    iu = np.triu_indices(len(ix), k=1)
    lien = (np.abs(so[ix][:, None] - so[ix][None, :])[iu]) <= CUA_SO
    cap_lien_idx.append((ix[iu[0][lien]], ix[iu[1][lien]]))
A_ = np.concatenate([a for a, _ in cap_lien_idx]); B_ = np.concatenate([b for _, b in cap_lien_idx])
sim = []
for _ in range(N_HV):
    vv = vung.copy()
    for ix in ixs.values():
        vv[ix] = rng.permutation(vung[ix])
    sim.append(int((vv[A_] == vv[B_]).sum()))
sim = np.array(sim)
print(f"  hoan vi nhan vung trong tung tien_to ({N_HV} lan, hat {HAT}): so cap lien so cung vung quan sat {a_cung}, "
      f"ky vong {sim.mean():.2f} (p95 {np.percentile(sim, 95):.0f}, lon nhat {sim.max()}), "
      f"p mot phia = {(int((sim >= a_cung).sum()) + 1) / (N_HV + 1):.4f}")
print("  ti le cung vung theo do lech so mau (cap cung tien_to AM):")
rows = []
allp = []
for p, ix in ixs.items():
    iu = np.triu_indices(len(ix), k=1)
    allp.append(pd.DataFrame(dict(d=np.abs(so[ix][:, None] - so[ix][None, :])[iu],
                                  cung=(vung[ix][:, None] == vung[ix][None, :])[iu],
                                  dbs=np.abs(samn[ix][:, None] - samn[ix][None, :])[iu])))
allp = pd.concat(allp, ignore_index=True)
for lo, hi in ((1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, 50), (51, 100), (101, 10 ** 6)):
    mk = (allp.d >= lo) & (allp.d <= hi)
    rows.append(dict(lech_so_mau=f"{lo}" if lo == hi else (f"{lo}-{hi}" if hi < 10 ** 6 else f">={lo}"),
                     cap=int(mk.sum()), cung_vung=int(allp.cung[mk].sum()),
                     ti_le=round(float(allp.cung[mk].mean()), 4) if mk.sum() else np.nan))
print("  " + pd.DataFrame(rows).to_string(index=False).replace("\n", "\n  "))
print("  cung phep ay theo do lech so BioSample (cap cung tien_to AM):")
rows = []
for lo, hi in ((1, 2), (3, 5), (6, 10), (11, 20), (21, 50), (51, 100), (101, 1000), (1001, 10 ** 12)):
    mk = (allp.dbs >= lo) & (allp.dbs <= hi)
    rows.append(dict(lech_BioSample=f"{lo}-{hi}" if hi < 10 ** 12 else f">={lo}", cap=int(mk.sum()),
                     cung_vung=int(allp.cung[mk].sum()),
                     ti_le=round(float(allp.cung[mk].mean()), 4) if mk.sum() else np.nan))
print("  " + pd.DataFrame(rows).to_string(index=False).replace("\n", "\n  "))

tieu_de("H2 (HAU NGHIEM). AO3 voi cac cach doc khac va do on dinh cua p")


def rut_dem(mask_tap, mask_nen, tang=None, reps=N_HV, hat=HAT):
    """Chay lai phep rut phan tang, tra ve ma tran so dem theo vung cua tung lan rut.

    Cung hat va cung thu tu goi nhu hoan_vi() nen ra dung cac lan rut ay; nho vay thu duoc nhieu
    dang thong ke tren CUNG cac lan rut."""
    tang = pcode if tang is None else tang
    rng_ = np.random.default_rng(hat)
    strata = []
    for p in np.unique(tang[mask_tap]):
        n_p = int((mask_tap & (tang == p)).sum())
        pool = np.where(mask_nen & (tang == p))[0]
        strata.append((pool, n_p))
    C = np.zeros((reps, NV))
    for b in range(reps):
        idx = np.concatenate([rng_.choice(pool, n_p, replace=False) for pool, n_p in strata])
        C[b] = np.bincount(vcode[idx], minlength=NV)
    return C


def p_tu_dem(C, O, E):
    ok = E > 0
    c_obs = float((((O - E) ** 2)[ok] / E[ok]).sum())
    c_sim = (((C - E) ** 2)[:, ok] / E[ok]).sum(axis=1)
    ge = int((c_sim >= c_obs - 1e-9).sum())
    return c_obs, ge, (ge + 1) / (len(C) + 1)


print("  (b') ky vong = trung binh cua chinh 10.000 lan rut; (b'') ky vong tho khong phan tang; va thong ke 'vung dong nhat':")
for ten_tap, mk in (("Z16", Z16), ("S20", S20)):
    for ten_nen, mn in NEN.items():
        r = KQ[(ten_tap, ten_nen)]
        C = rut_dem(mk, mn)
        c0, ge0, p0 = p_tu_dem(C, r["O"], r["E"])
        assert abs(c0 - r["chi2"]) < 1e-9 and ge0 == r["ge_chi2"], "chay lai cung hat phai ra cung ket qua"
        c1, ge1, p1 = p_tu_dem(C, r["O"], C.mean(axis=0))
        E_tho = int(mk.sum()) * np.bincount(vcode[mn], minlength=NV) / int(mn.sum())
        c2, ge2, p2 = p_tu_dem(C, r["O"], E_tho)
        gmax = int((C.max(axis=1) >= r["O"].max()).sum())
        print(f"  {ten_tap} | {ten_nen}: chinh xac p {p0:.4f} (chay lai cung hat ra dung {ge0} lan) | ky vong = trung binh "
              f"hoan vi: chi2 {c1:.3f}, p {p1:.4f} | ky vong tho khong phan tang (co tap x ti le vung cua nen): "
              f"chi2 {c2:.3f}, p {p2:.4f} | thong ke 'vung dong nhat' {int(r['O'].max())}: p {(gmax + 1) / (len(C) + 1):.4f}")

print("\n  do on dinh cua p AO3 (Z16, nen chinh) theo hat va so lan rut:")
ps = []
for h in (HAT, 1, 2, 3, 4, 5):
    C = rut_dem(Z16, Z0, hat=h)
    _, ge, p = p_tu_dem(C, r3["O"], r3["E"])
    ps.append(p)
    print(f"    hat {h}: {ge} lan >= tren {len(C)} -> p {p:.4f}")
C = rut_dem(Z16, Z0, reps=200_000, hat=HAT + 1)
_, ge, p = p_tu_dem(C, r3["O"], r3["E"])
print(f"    200.000 lan (hat {HAT + 1}): {ge} lan >= -> p {p:.5f} | phan quyet AO3 khong doi theo hat: "
      f"{len({x > 0.05 for x in ps} | {p > 0.05}) == 1}")
C = rut_dem(Z16, TAT, reps=200_000, hat=HAT + 1)
_, ge, p = p_tu_dem(C, r3b["O"], r3b["E"])
print(f"    nhanh phu, 200.000 lan (hat {HAT + 1}): {ge} lan >= -> p {p:.5f}")

print("\n  (f') phan tang theo Data Year thay cho tien_to (lech 1 bo gen, va 4 bo gen tien to K nhap vao 2017):")
ycode = np.searchsorted(sorted(np.unique(nam)), nam)
for ten_tap, mk in (("Z16", Z16), ("S20", S20)):
    for ten_nen, mn in (("0 ho gene cung nam", Z0), ("moi bo gen cung nam", TAT)):
        rr = hoan_vi(mk, mn, tang=ycode, day_du=False)
        print(f"    {ten_tap} | {ten_nen}: chi2 {rr['chi2']:.3f}, p {rr['p_chi2']:.4f}")

print("\n  chi rieng 2015 va 2016 (noi nhom bat thuong nam), phan tang theo tien_to, nen 0 ho gene:")
for ten_tap, mk in (("Z16", Z16), ("S20", S20)):
    m2 = mk & (nam <= 2016)
    rr = hoan_vi(m2, Z0, day_du=False)
    print(f"    {ten_tap} trong 2015 va 2016: {int(m2.sum())} bo gen | quan sat {rr['O'].tolist()} | ky vong "
          f"{np.round(rr['E'], 2).tolist()} | chi2 {rr['chi2']:.3f}, p {rr['p_chi2']:.4f}")

tieu_de("H3 (HAU NGHIEM). AO5 va AO6 voi cac cach doc khac")
print("  Spearman(so mau, so BioSample) theo tung tien_to dang AM:")
rows = []
for p, ix in ixs.items():
    rows.append(dict(tien_to=p, n=len(ix), spearman=round(float(spearmanr(so[ix], samn[ix]).statistic), 4),
                     pearson=round(float(np.corrcoef(so[ix], samn[ix])[0, 1]), 4),
                     do_tre=str(dem(do_tre[ix]))))
print("  " + pd.DataFrame(rows).to_string(index=False).replace("\n", "\n  "))
for y in (2015, 2016):
    mk = (nam == y) & am
    for dt in sorted(set(do_tre[mk])):
        m3 = mk & (do_tre == dt)
        if m3.sum() >= 10:
            print(f"    nam {y}, do tre {dt}: {int(m3.sum())} bo gen, Spearman "
                  f"{float(spearmanr(so[m3], samn[m3]).statistic):.4f}")
print(f"  AO6 voi 'lien BioSample' doi them cung tien_to: S20 {T_bs(iS, True)} (khong doi: {n_bs}); "
      f"Z16 lien so mau {T_so(iZ)}, lien BioSample {T_bs(iZ)} (doi cung tien_to: {T_bs(iZ, True)})")
for (ten_tap, ten_nen), r in KQ.items():
    print(f"    {ten_tap} | nen {ten_nen}: lien BioSample cung tien_to T = {r['Tbs2_obs']} "
          f"(ky vong {r['tb_Tbs2']:.3f}, p = {r['p_Tbs2']:.4f})")
# --- ky vong CHINH XAC cua T (cong thuc sieu boi, khong mo phong): kiem bo may hoan vi cua muc 7b
from math import comb   # noqa: E402


def ky_vong_T(mask_tap, mask_nen, kieu):
    """Ky vong chinh xac cua T duoi phep rut phan tang theo tien_to.

    kieu: 'so' (lien so mau, cung tien_to) | 'bs' (lien BioSample, khong doi cung tien_to) |
          'bs2' (lien BioSample, cung tien_to).
    P(i duoc rut va co it nhat mot hang xom duoc rut) = (n_p / N_p) * (1 - P(khong hang xom nao duoc rut | i duoc rut))."""
    tangs = [int(p) for p in np.unique(pcode[mask_tap])]
    n = {p: int((mask_tap & (pcode == p)).sum()) for p in tangs}
    pool = {p: np.where(mask_nen & (pcode == p))[0] for p in tangs}
    v = so if kieu == "so" else samn
    tot = 0.0
    for p in tangs:
        assert am[pool[p]].all(), "cong thuc nay gia dinh moi tang co bo gen cua tap deu la tang AM"
        Np, k_rut = len(pool[p]), n[p]
        for i in pool[p]:
            q0 = 1.0
            for q in tangs:
                if q != p and kieu != "bs":
                    continue
                k = int((np.abs(v[pool[q]] - v[i]) <= CUA_SO).sum())
                if q == p:
                    k -= 1   # bo chinh no
                    q0 *= comb(Np - 1 - k, k_rut - 1) / comb(Np - 1, k_rut - 1)
                else:
                    q0 *= comb(len(pool[q]) - k, n[q]) / comb(len(pool[q]), n[q])
            tot += (k_rut / Np) * (1.0 - q0)
    return tot


print("  kiem bo may hoan vi: ky vong CHINH XAC cua T (cong thuc sieu boi) so voi trung binh 10.000 lan rut o muc 7b:")
for (ten_tap, ten_nen), r in KQ.items():
    mk = Z16 if ten_tap == "Z16" else S20
    mn = NEN[ten_nen]
    print(f"    {ten_tap} | {ten_nen}: lien so mau {ky_vong_T(mk, mn, 'so'):.4f} (mo phong {r['tb_Tso']:.4f}) | "
          f"lien BioSample {ky_vong_T(mk, mn, 'bs'):.4f} (mo phong {r['tb_Tbs']:.4f}) | "
          f"lien BioSample cung tien_to {ky_vong_T(mk, mn, 'bs2'):.4f} (mo phong {r['tb_Tbs2']:.4f})")

# --- cua so khac va phep so khong phu thuoc thang do (thu hang trong cohort)
hang_so = np.zeros(N, int)
hang_bs = np.zeros(N, int)
for p, ix in ixs.items():
    hang_so[ix] = np.argsort(np.argsort(so[ix]))
    hang_bs[ix] = np.argsort(np.argsort(samn[ix]))
ix_am = np.where(am)[0]
hang_bs_chung = np.zeros(N, int)
hang_bs_chung[ix_am] = np.argsort(np.argsort(samn[ix_am]))
W_SO = (1, 2, 5, 10, 20, 50)
W_BS = (2, 5, 10, 20, 50, 100, 1000)
K_HANG = (1, 2, 3, 5)
NHAN = ([f"so mau, lech <= {w}" for w in W_SO] + [f"BioSample, lech <= {w}" for w in W_BS]
        + [f"hang so mau trong tien_to, lech hang <= {k}" for k in K_HANG]
        + [f"hang BioSample trong tien_to, lech hang <= {k}" for k in K_HANG]
        + [f"hang BioSample ca cohort AM, lech hang <= {k}" for k in K_HANG])


def gan_nhat(idx, v, cung_tt):
    """Khoang cach tu moi bo gen trong idx toi bo gen khac gan nhat trong idx (vo cuc neu khong co)."""
    idx = idx[am[idx]]
    if len(idx) < 2:
        return np.full(len(idx), np.inf)
    D = np.abs(v[idx][:, None] - v[idx][None, :]).astype(float)
    if cung_tt:
        D[pcode[idx][:, None] != pcode[idx][None, :]] = np.inf
    np.fill_diagonal(D, np.inf)
    return D.min(axis=1)


def nhieu_T(idx):
    a = gan_nhat(idx, so, True); b = gan_nhat(idx, samn, False)
    c = gan_nhat(idx, hang_so, True); d = gan_nhat(idx, hang_bs, True); e = gan_nhat(idx, hang_bs_chung, False)
    return ([int((a <= w).sum()) for w in W_SO] + [int((b <= w).sum()) for w in W_BS]
            + [int((c <= k).sum()) for k in K_HANG] + [int((d <= k).sum()) for k in K_HANG]
            + [int((e <= k).sum()) for k in K_HANG])


def hv_nhieu(mask_tap, mask_nen, reps=N_HV, hat=HAT):
    rng_ = np.random.default_rng(hat)
    strata = [(np.where(mask_nen & (pcode == p))[0], int((mask_tap & (pcode == p)).sum()))
              for p in np.unique(pcode[mask_tap])]
    obs = np.array(nhieu_T(np.where(mask_tap)[0]))
    sims = np.array([nhieu_T(np.concatenate([rng_.choice(pool, n_p, replace=False) for pool, n_p in strata]))
                     for _ in range(reps)])
    return obs, sims.mean(axis=0), ((sims >= obs).sum(axis=0) + 1) / (reps + 1)


print("  cua so khac va thu hang (so bo gen cua tap co mot bo gen khac cua tap trong cua so), nen chinh 0 ho gene,")
print(f"  {N_HV} lan rut, hat {HAT}. 'hang' = thu tu cua bo gen trong cohort (xep theo so mau hoac so BioSample),")
print("  nen khong phu thuoc thang do cua hai loai so:")
bang_w = {}
for ten_tap, mk in (("S20", S20), ("Z16", Z16)):
    o_, tb_, p_ = hv_nhieu(mk, Z0)
    i2 = NHAN.index("so mau, lech <= 2")
    assert o_[i2] == KQ[(ten_tap, "0 ho gene cung tien_to (nen chinh)")]["Tso_obs"]
    assert abs(tb_[i2] - KQ[(ten_tap, "0 ho gene cung tien_to (nen chinh)")]["tb_Tso"]) < 1e-12, "cung hat phai ra cung lan rut"
    bang_w[f"{ten_tap}_quan_sat"] = o_
    bang_w[f"{ten_tap}_ky_vong"] = np.round(tb_, 3)
    bang_w[f"{ten_tap}_p"] = np.round(p_, 4)
BW = pd.DataFrame(bang_w, index=NHAN)
print("  " + BW.to_string().replace("\n", "\n  "))
BW.to_csv(OUT / "recheck_ao_cua_so.csv")
print("  (25 thong ke, khong hieu chinh boi; hai thu tu tuong quan duong voi nhau nen cum tho theo BioSample co the")
print("   chi la bong cua cum theo so mau. Phep tach: moi chuoi so mau chi giu MOT bo gen roi do lai theo BioSample.)")
i_bs = [i for i, x in enumerate(NHAN) if x.startswith("hang BioSample") or x.startswith("BioSample")]
for ten_tap, mk in (("S20", S20), ("Z16", Z16)):
    ch = thanh_phan(np.where(mk)[0])
    for giu, vt in (("dau", 0), ("cuoi", -1)):
        bo = [q for mem in ch for q in mem if q != mem[vt]]
        m1 = mk.copy()
        m1[bo] = False
        o_, tb_, p_ = hv_nhieu(m1, Z0)
        print(f"    {ten_tap}, giu bo gen {giu} cua moi chuoi ({int(m1.sum())} bo gen): " + " | ".join(
            f"{NHAN[i]}: {int(o_[i])} (ky vong {tb_[i]:.2f}, p {p_[i]:.4f})" for i in i_bs
            if NHAN[i] in ("BioSample, lech <= 2", "BioSample, lech <= 50", "hang BioSample ca cohort AM, lech hang <= 1",
                           "hang BioSample ca cohort AM, lech hang <= 3", "hang BioSample ca cohort AM, lech hang <= 5")))
print("  S20 xep theo so BioSample (hang = thu tu trong 1.163 bo gen AM cua cohort; cach = so hang toi bo gen S20 gan nhat):")
o_bs = iS[np.argsort(samn[iS])]
gn_hang = gan_nhat(o_bs, hang_bs_chung, False)
print("  " + pd.DataFrame(dict(so_mau=t["Specimen ID"].to_numpy()[o_bs], vung=vung[o_bs], BioSample=samn[o_bs],
                               hang_BioSample=hang_bs_chung[o_bs], cach_S20_gan_nhat=gn_hang.astype(int),
                               chuoi=[chuoi_cua.get(int(q), "-") for q in o_bs],
                               Z16=np.where(Z16[o_bs], "Z16", ""))).to_string(index=False).replace("\n", "\n  "))
print("  cac cap S20 lien BioSample (neu co):")
Ab = np.triu(ke_biosample(iS), 1)
for i, j in zip(*np.where(Ab)):
    a, b = iS[i], iS[j]
    print(f"    {t['Specimen ID'].iloc[a]} (SAMN{samn[a]}, vung {vung[a]}) va {t['Specimen ID'].iloc[b]} "
          f"(SAMN{samn[b]}, vung {vung[b]})")
if not Ab.any():
    print("    khong co cap nao")

tieu_de("H4 (HAU NGHIEM). cac cap lien so mau trong S20: vung, cum, khoang cach accessory")
tan = Xacc.mean(axis=0)
dai = np.where((tan >= 0.01) & (tan <= 0.99))[0]
Xb = Xacc[:, dai].astype(np.int32)
print(f"  cot accessory trong dai 1 toi 99 phan tram: {len(dai)} tren {Xacc.shape[1]}")
As = np.triu(ke_so_mau(iS), 1)
rows = []
for i, j in zip(*np.where(As)):
    a, b = iS[i], iS[j]
    xa, xb = Xb[vi_tri_npz[a]], Xb[vi_tri_npz[b]]
    rows.append(dict(a=t["Specimen ID"].iloc[a], b=t["Specimen ID"].iloc[b], vung_a=int(vung[a]), vung_b=int(vung[b]),
                     cung_vung=bool(vung[a] == vung[b]), kc_accessory=int((xa != xb).sum()),
                     cum_a=int(k150[a]), cum_b=int(k150[b]), cung_cum=bool(k150[a] == k150[b]),
                     lech_BioSample=int(abs(samn[a] - samn[b])),
                     kieu_hinh_a=t["Resistance Pattern"].iloc[a], kieu_hinh_b=t["Resistance Pattern"].iloc[b]))
BP = pd.DataFrame(rows)
print("  " + (BP.to_string(index=False).replace("\n", "\n  ") if len(BP) else "khong co cap nao"))
if len(BP):
    print(f"  {len(BP)} cap | cung vung {int(BP.cung_vung.sum())} | cung cum L150 {int(BP.cung_cum.sum())} | "
          f"khoang cach accessory khong qua 10: {int((BP.kc_accessory <= 10).sum())}")
print("  cohort quanh moi chuoi (so mau trong khoang chuoi, rong them 4 moi ben):")
for c, mem in enumerate(CHUOI, 1):
    p = pre[mem[0]]; lo = so[mem].min() - 4; hi = so[mem].max() + 4
    w = np.where((pre == p) & (so >= lo) & (so <= hi))[0]
    w = w[np.argsort(so[w])]
    b = pd.DataFrame(dict(so_mau=t["Specimen ID"].to_numpy()[w], vung=vung[w], BioSample=samn[w], do_tre=do_tre[w],
                          S20=np.where(S20[w], "S20", ""), Z16=np.where(Z16[w], "Z16", ""), n_ho=n_ho[w],
                          cum=k150[w], kieu_hinh=t["Resistance Pattern"].to_numpy()[w]))
    print(f"  -- C{c}:")
    print("  " + b.to_string(index=False).replace("\n", "\n  "))

tieu_de("H5 (HAU NGHIEM). doi chieu voi luat tra gene theo danh muc sua (go tay tu FAM_DRUG)")
sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon as CN  # noqa: E402  (chi de doc FAM_DRUG)

GOC = {d: list(v) for d, v in CN.FAM_DRUG.items()}
SUA = {d: list(v) for d, v in GOC.items()}
SUA["AXO"].remove("blaHERA")
SUA["CIP"].remove("gyrA")
SUA["GEN"].remove("aph")
SUA["GEN"].append("ant")
print(f"  danh muc sua khac goc o: AXO bo blaHERA, CIP bo gyrA, GEN bo aph va them ant | cac ho cua danh muc khong co "
      f"cot trong ma tran: {sorted({f for v in SUA.values() for f in v} - set(HO))}")
fn_sua = np.zeros(N, int)
for d in PRIMARY:
    cols = [f for f in SUA[d] if f in HO]
    luat = F[cols].to_numpy().max(axis=1) > 0
    fn_sua += (R[d] & ~luat).astype(int)
co_fn_sua = fn_sua > 0
print(f"  bo gen co it nhat mot o ma luat (danh muc sua, bay thuoc chinh, Concl == R) bo sot: {int(co_fn_sua.sum())} | "
      f"trong S20: {int((co_fn_sua & S20).sum())} | trong Z16: {int((co_fn_sua & Z16).sum())} "
      f"(Z16 phai nam tron trong tap nay: {bool((co_fn_sua | ~Z16).all())})")
print(f"  S20 khong co o bo sot theo danh muc sua: {sorted(t['Specimen ID'].to_numpy()[S20 & ~co_fn_sua])}")
print(f"  co o bo sot theo danh muc sua ma ngoai S20: {sorted(t['Specimen ID'].to_numpy()[co_fn_sua & ~S20])}")

tieu_de("H6 (HAU NGHIEM). vung cua nhom bat thuong so voi nen, noi bang so")
for ten_tap, mk in (("Z16", Z16), ("S20", S20)):
    r = KQ[(ten_tap, "0 ho gene cung tien_to (nen chinh)")]
    o = np.argsort(-(r["O"] - r["E"]))
    print(f"  {ten_tap}: vung thua nhieu nhat so voi ky vong: " + ", ".join(
        f"Region {VUNG[i]} ({int(r['O'][i])} so voi {r['E'][i]:.2f})" for i in o[:3]) +
        " | vung thieu nhieu nhat: " + ", ".join(
        f"Region {VUNG[i]} ({int(r['O'][i])} so voi {r['E'][i]:.2f})" for i in o[::-1][:3]))
    print(f"    so vung co it nhat mot bo gen: {int((r['O'] > 0).sum())} tren {NV}")

print("\n  tung vung cua Z16, nen chinh (KHONG hieu chinh cho 10 vung; chi de biet chi2 den tu dau):")
C = rut_dem(Z16, Z0)
rows = []
for i in range(NV):
    o_i, e_i = int(r3["O"][i]), float(r3["E"][i])
    rows.append(dict(vung=f"Region {VUNG[i]}", quan_sat=o_i, ky_vong=round(e_i, 3),
                     dong_gop_chi2=round((o_i - e_i) ** 2 / e_i, 3),
                     p_tu_quan_sat_tro_len=round((int((C[:, i] >= o_i).sum()) + 1) / (len(C) + 1), 4),
                     p_tu_quan_sat_tro_xuong=round((int((C[:, i] <= o_i).sum()) + 1) / (len(C) + 1), 4)))
print("  " + pd.DataFrame(rows).to_string(index=False).replace("\n", "\n  "))
i10 = np.where(Z16 & (vung == 10))[0]
print("  hai bo gen Z16 cua Region 10: " + "; ".join(
    f"{t['Specimen ID'].iloc[q]} (SAMN{samn[q]}, nam {nam[q]})" for q in i10) +
    f" | Region 10 nam 2015: {int(((vung == 10) & (nam == 2015)).sum())} bo gen, trong do 0 ho gene "
    f"{int(((vung == 10) & (nam == 2015) & Z0).sum())}")

print("\n  moi chuoi chi tinh MOT lan (vi AO1 cho thay hai so mau lien nhau gan nhu chac chan cung vung, nen cac bo gen")
print("  trong mot chuoi khong phai cac lan rut doc lap ve vung); giu bo gen dau cua moi chuoi, nen chinh 0 ho gene:")
for ten_tap, mk in (("Z16", Z16), ("S20", S20)):
    ch = thanh_phan(np.where(mk)[0])
    bo = [q for mem in ch for q in mem[1:]]
    m1 = mk.copy()
    m1[bo] = False
    rr = hoan_vi(m1, Z0, day_du=False)
    print(f"    {ten_tap}: {len(ch)} chuoi, bo {len(bo)} bo gen, con {int(m1.sum())} | quan sat {rr['O'].tolist()} | "
          f"ky vong {np.round(rr['E'], 2).tolist()} | chi2 {rr['chi2']:.3f}, p {rr['p_chi2']:.4f}")
print("\nxong.")
