"""Dot AO: nhom bat thuong di theo lo gui mau, lo do, hay lo giai trinh tu.

  python code/gr1_catalog/part_ao.py > results/gr1_catalog_20261208/part_ao_console.txt

Bang source_samples.csv co ba cot chua phep kiem nao dung chung voi nhau: Region Name (vung cua
noi GUI chung), Specimen ID (so hieu trong nam, doan la thu tu NHAN va DO) va so BioSample (thu tu
DANG KY giai trinh tu). Dot nay hoi: cac chuoi lien so mau cua nhom bat thuong co cung vung khong,
nhom bat thuong co don ve vai vung khong, va chung lien nhau theo thu tu do hay thu tu giai trinh tu.

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AO.md:
  tien_to, so   = hai nhom cua ^(\\d{4}[A-Z]+)-(\\d+) tren Specimen ID; phep lien so chi dung dang AM
  lien so mau   = cung tien_to va |so_a - so_b| <= 2;  lien BioSample = |samn_a - samn_b| <= 2
  S20           = bo gen co nFN > 0 trong C.genome_table(s) (tap phu)
  Z16           = bo gen khang it nhat mot trong bay thuoc chinh va mang 0 tren 30 ho (tap chinh)
  chuoi         = thanh phan lien thong cua do thi "lien so mau" tren S20, tu 2 bo gen tro len
  nen hoan vi   = trong tung tien_to, rut dung so bo gen ay trong cac bo gen mang 0 ho gene;
                  nhanh phu rut trong moi bo gen cua nam (o day: cua tien_to ay). 10.000 lan, hat 20261209
  don vung      = chi binh phuong Pearson cua so dem theo vung so voi ky vong tu nen
AO6 chi cham neu AO5 truot. Moi thu sau dong HAU NGHIEM la khong chot truoc.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
HAT, LAN, CUA_SO = 20261209, 10000, 2      # chot truoc, khong doi

# ---------------------------------------------------------------- nap du lieu
s, _, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
t_gen = C.genome_table(s)
N = len(s)

sid = s["Specimen ID"].astype(str)
m = sid.str.extract(r"^(\d{4}[A-Z]+)-(\d+)")
doc = m[0].notna().to_numpy()
tien_to = m[0].fillna("?").to_numpy()
so = pd.to_numeric(m[1]).fillna(-1).astype(int).to_numpy()
am = doc & pd.Series(tien_to).str.fullmatch(r"\d{4}AM").to_numpy()      # tien to dang AM
ttc = pd.factorize(tien_to)[0]
vung = s["Region Name"].str.extract(r"(\d+)")[0].astype(int).to_numpy()
VUNG = np.array(sorted(set(vung))); NV = len(VUNG)
vc = np.searchsorted(VUNG, vung)
samn = s.samn.to_numpy().astype(np.int64)
nam = s.year.to_numpy().astype(int)
tre = s.lag.to_numpy().astype(int)

S20 = t_gen.nFN.to_numpy() > 0
trong = Xfam.sum(axis=1).to_numpy() == 0                                  # mang 0 tren 30 ho
khang7 = (Y[K.PRIMARY].fillna(0).to_numpy() > 0).any(axis=1)              # Concl == R o it nhat mot thuoc
Z16 = khang7 & trong
TAT = np.ones(N, bool)

print(f"{N} bo gen noi bo | {Xfam.shape[1]} cot ho gene | Specimen ID doc duoc {int(doc.sum())} | "
      f"tien to dang AM {int(am.sum())}, dang khac {int((doc & ~am).sum())} "
      f"{sorted(set(tien_to[doc & ~am]))}")
print(f"S20 (nFN > 0): {int(S20.sum())} bo gen | mang 0 ho gene: {int(trong.sum())} | "
      f"khang it nhat mot trong bay thuoc chinh: {int(khang7.sum())} | Z16: {int(Z16.sum())} "
      f"(trong do thuoc S20: {int((Z16 & S20).sum())})")
if int(S20.sum()) != 20 or int(Z16.sum()) != 16:
    print("CANH BAO: kich thuoc S20 hoac Z16 khac voi ten goi trong ban chot truoc (20 va 16)")
lech = np.array([int(p[:4]) for p in tien_to]) != nam
print(f"nam trong tien to khac cot Data Year o {int(lech.sum())} bo gen: "
      f"{[(sid.iloc[i], int(nam[i])) for i in np.where(lech)[0]]}")
print(f"tien to cua S20: {pd.Series(tien_to[S20]).value_counts().sort_index().to_dict()} | "
      f"cua Z16: {pd.Series(tien_to[Z16]).value_counts().sort_index().to_dict()}")
print(f"hoan vi: {LAN} lan, hat {HAT}; moi phep (tap x nen) khoi dong lai bo sinh so tu hat ay, "
      f"ba thong ke (don vung, lien so mau, lien BioSample) tinh tren cung cac lan rut")
print("p hoan vi = (so lan thong ke gia >= quan sat + 1) / (so lan + 1), nhu phep A9 dem 06/12; "
      "p tho (khong cong 1) in kem")


# ---------------------------------------------------------------- cac thong ke chot truoc
def t_so_mau(idx):
    """So bo gen trong idx co mot bo gen KHAC trong idx lien so mau (cung tien_to dang AM, |so| <= 2)."""
    idx = idx[am[idx]]
    if len(idx) < 2:
        return 0
    a = (ttc[idx][:, None] == ttc[idx][None, :]) & (np.abs(so[idx][:, None] - so[idx][None, :]) <= CUA_SO)
    np.fill_diagonal(a, False)
    return int(a.any(axis=1).sum())


def t_biosample(idx):
    """So bo gen trong idx co mot bo gen KHAC trong idx lien BioSample (|samn| <= 2), chi dang AM."""
    idx = idx[am[idx]]
    if len(idx) < 2:
        return 0
    a = np.abs(samn[idx][:, None] - samn[idx][None, :]) <= CUA_SO
    np.fill_diagonal(a, False)
    return int(a.any(axis=1).sum())


def chi2(idx, E):
    """Chi binh phuong Pearson cua so dem theo vung so voi ky vong E (vung co E = 0 thi bo qua;
    neu quan sat > 0 o vung co E = 0 thi vo cuc)."""
    O = np.bincount(vc[idx], minlength=NV).astype(float)
    co = E > 0
    if O[~co].sum() > 0:
        return np.inf
    return float((((O - E) ** 2)[co] / E[co]).sum())


def p_tren(sim, obs):
    ge = int((sim >= obs - 1e-9).sum())
    return (ge + 1) / (len(sim) + 1), ge / len(sim)


TK = ["chi2", "so_mau", "biosample", "vung_max"]


def hoan_vi(tap, nhom, tang=None):
    """Nen chot truoc: trong tung tang (mac dinh tien_to), rut ngau nhien dung so bo gen cua tap
    trong tang ay tu nhom cho `nhom`. Ky vong theo vung tinh chinh xac tu thanh phan nhom cho."""
    tang = tien_to if tang is None else tang
    rng = np.random.default_rng(HAT)
    ix = np.where(tap)[0]
    lop = sorted(set(tang[ix]))
    dem = [int((tang[ix] == p).sum()) for p in lop]
    cho = [np.where(nhom & (tang == p))[0] for p in lop]
    for p, d, c in zip(lop, dem, cho):
        assert len(c) >= d, f"nhom cho cua {p} chi co {len(c)} bo gen, can {d}"
    E = np.zeros(NV)
    for d, c in zip(dem, cho):
        E += d * np.bincount(vc[c], minlength=NV) / len(c)
    O = np.bincount(vc[ix], minlength=NV)
    qs = dict(chi2=chi2(ix, E), so_mau=t_so_mau(ix), biosample=t_biosample(ix), vung_max=int(O.max()))
    sim = np.empty((LAN, len(TK))); tong = np.zeros(NV)
    for i in range(LAN):
        j = np.concatenate([rng.choice(c, d, replace=False) for d, c in zip(dem, cho)])
        o = np.bincount(vc[j], minlength=NV)
        tong += o
        sim[i] = (chi2(j, E), t_so_mau(j), t_biosample(j), o.max())
    return dict(E=E, O=O, qs=qs, sim=sim, tb=tong / LAN, lop=lop, dem=dem, n_cho=[len(c) for c in cho])


# ---------------------------------------------------------------- chuoi cua S20
i20 = np.where(S20)[0]
adj = ((ttc[i20][:, None] == ttc[i20][None, :])
       & (np.abs(so[i20][:, None] - so[i20][None, :]) <= CUA_SO)
       & am[i20][:, None] & am[i20][None, :])
np.fill_diagonal(adj, False)
_, lab = connected_components(csr_matrix(adj), directed=False)
CHUOI = [i20[lab == c] for c in np.unique(lab) if (lab == c).sum() >= 2]
CHUOI = sorted(CHUOI, key=lambda g: (tien_to[g[0]], so[g].min()))
chuoi_cua = np.array(["-"] * N, dtype=object)
rows = []
for k, g in enumerate(CHUOI, 1):
    g = g[np.argsort(so[g])]
    chuoi_cua[g] = f"C{k}"
    rows.append(dict(chuoi=f"C{k}", tien_to=tien_to[g[0]], n=len(g),
                     so_mau=" ".join(sid.iloc[g]), vung=" ".join(str(v) for v in vung[g]),
                     so_vung=len(set(vung[g])), mot_vung=len(set(vung[g])) == 1,
                     biosample=" ".join(str(v) for v in samn[g]),
                     n_Z16=int(Z16[g].sum())))
CH = pd.DataFrame(rows)
CH.to_csv(OUT / "ao_chuoi.csv", index=False)

co_so = np.zeros(N, bool); co_bs = np.zeros(N, bool)        # co ban S20 lien so mau, lien BioSample
co_so[i20] = adj.any(axis=1)
b20 = (np.abs(samn[i20][:, None] - samn[i20][None, :]) <= CUA_SO) & am[i20][:, None] & am[i20][None, :]
np.fill_diagonal(b20, False)
co_bs[i20] = b20.any(axis=1)

# ---------------------------------------------------------------- BANG 1
print("\n" + "=" * 30, "BANG 1 (phai bao): 20 bo gen cua S20")
o = i20[np.lexsort((so[i20], tien_to[i20]))]
T1 = pd.DataFrame(dict(genome=s.index[o], so_mau=sid.iloc[o].values, vung=vung[o], nam=nam[o],
                       biosample=samn[o], do_tre=tre[o], chuoi=chuoi_cua[o],
                       Z16=np.where(Z16[o], "co", "khong"),
                       ban_lien_so_mau=np.where(co_so[o], "co", "khong"),
                       ban_lien_biosample=np.where(co_bs[o], "co", "khong")))
T1.to_csv(OUT / "ao_s20.csv", index=False)
print(T1.drop(columns="genome").to_string(index=False))
print(f"(do_tre = cot lag cua C.load(); chuoi = thanh phan lien thong lien so mau tren S20; "
      f"hai cot cuoi = co mot bo gen S20 KHAC lien so mau / lien BioSample)")
print(f"\n{len(CH)} chuoi cua S20, gom {int(CH.n.sum()) if len(CH) else 0} bo gen:")
print(CH.to_string(index=False) if len(CH) else "  (khong co chuoi nao)")

# ---------------------------------------------------------------- BANG 2
print("\n" + "=" * 30, "BANG 2 (phai bao): so bo gen theo vung")


def dem(mask):
    return np.bincount(vc[mask], minlength=NV)


cu = (nam == 2015) | (nam == 2016)
T2 = pd.DataFrame({"vung": VUNG, "ca_cohort": dem(TAT), "nam_2015": dem(nam == 2015),
                   "nam_2016": dem(nam == 2016), "nam_2015_2016": dem(cu),
                   "mang_0_ho": dem(trong), "mang_0_ho_2015_2016": dem(trong & cu),
                   "Z16": dem(Z16), "S20": dem(S20)})
tong = T2.sum(numeric_only=True); tong["vung"] = -1
T2.to_csv(OUT / "ao_vung.csv", index=False)
T2p = pd.concat([T2, pd.DataFrame([tong])], ignore_index=True).astype(int).astype(object)
T2p.iloc[-1, 0] = "tong"
print(T2p.to_string(index=False))

# ---------------------------------------------------------------- AO1
print("\n" + "=" * 30, "AO1 cap lien so mau co cung vung nhieu hon cap ngau nhien cung tien_to khong")
rows, cap = [], []
for p in sorted(set(tien_to[am])):
    g = np.where(am & (tien_to == p))[0]
    ia, ib = np.triu_indices(len(g), k=1)
    a_, b_ = g[ia], g[ib]
    lien = np.abs(so[a_] - so[b_]) <= CUA_SO
    cv = vung[a_] == vung[b_]
    rows.append(dict(tien_to=p, n_bo_gen=len(g), cap_lien=int(lien.sum()),
                     cap_lien_cung_vung=int((lien & cv).sum()),
                     cap_cung_tien_to=int(len(a_)), cap_cung_tien_to_cung_vung=int(cv.sum())))
    for x, y_ in zip(a_[lien], b_[lien]):
        cap.append(dict(tien_to=p, so_mau_a=sid.iloc[x], so_mau_b=sid.iloc[y_], vung_a=int(vung[x]),
                        vung_b=int(vung[y_]), cung_vung=bool(vung[x] == vung[y_]),
                        biosample_a=int(samn[x]), biosample_b=int(samn[y_]),
                        lien_biosample=bool(abs(samn[x] - samn[y_]) <= CUA_SO),
                        ca_hai_S20=bool(S20[x] and S20[y_])))
A1 = pd.DataFrame(rows)
A1["ti_le_lien"] = (A1.cap_lien_cung_vung / A1.cap_lien.clip(lower=1)).round(4)
A1["ti_le_ngau_nhien"] = (A1.cap_cung_tien_to_cung_vung / A1.cap_cung_tien_to.clip(lower=1)).round(4)
A1.to_csv(OUT / "ao_cung_vung.csv", index=False)
CAP = pd.DataFrame(cap)
CAP.to_csv(OUT / "ao_cap_lien.csv", index=False)
print(A1.to_string(index=False))
n_l, k_l = int(A1.cap_lien.sum()), int(A1.cap_lien_cung_vung.sum())
n_r, k_r = int(A1.cap_cung_tien_to.sum()), int(A1.cap_cung_tien_to_cung_vung.sum())
r_l = k_l / n_l if n_l else np.nan
r_r = k_r / n_r if n_r else np.nan
gap = r_l / r_r if n_l and k_r else np.nan
lo_, hi_ = K.wilson(k_l, n_l)
print(f"\ncap lien so mau cua ca cohort (dang AM): {n_l} cap, cung vung {k_l} = {r_l:.4f} "
      f"[{lo_:.4f}; {hi_:.4f}]")
print(f"cap ngau nhien cung tien_to (dem het moi cap cung tien_to dang AM): {n_r} cap, "
      f"cung vung {k_r} = {r_r:.4f}")
print(f"ti so = {gap:.3f} lan")
if np.isnan(gap):
    v1 = "khong danh gia duoc"
else:
    v1 = "dat" if gap >= 3 else "TRUOT"
if v1 == "TRUOT":
    print("(ban chot truoc ghi: neu AO1 truot thi so mau khong phai thu tu nhan theo lo gui, "
          "va AO2 toi AO4 mat nghia; AO2 toi AO4 van duoc cham dung theo cau chu o duoi)")
print(f"AO1 du doan: ti le cung vung cua cap lien so mau gap it nhat ba lan cap ngau nhien cung tien_to "
      f"-> {r_l:.4f} so voi {r_r:.4f}, gap {gap:.3f} lan -> {v1}")

# ---------------------------------------------------------------- AO2
print("\n" + "=" * 30, "AO2 moi chuoi cua S20 co nam tron trong mot vung khong")
if len(CH):
    print(CH[["chuoi", "n", "so_mau", "vung", "so_vung", "mot_vung"]].to_string(index=False))
    k2 = int(CH.mot_vung.sum())
    v2 = "dat" if k2 == len(CH) else "TRUOT"
    print(f"AO2 du doan: moi chuoi cua S20 nam tron trong mot vung -> {k2} tren {len(CH)} chuoi nam tron "
          f"trong mot vung -> {v2}")
else:
    v2, k2 = "khong danh gia duoc", 0
    print("AO2 du doan: moi chuoi cua S20 nam tron trong mot vung -> khong co chuoi nao -> "
          "khong danh gia duoc")

# ---------------------------------------------------------------- AO3
print("\n" + "=" * 30, "AO3 (phep chinh) Z16 co don vung khong")
HV = {}
for ten, tap in (("Z16", Z16), ("S20", S20)):
    for nen, nh in (("0_ho", trong), ("moi_bo_gen", TAT)):
        HV[(ten, nen)] = hoan_vi(tap, nh)
NEN = {"0_ho": "nen chinh: rut trong bo gen mang 0 ho gene cua tien_to",
       "moi_bo_gen": "nhanh phu: rut trong moi bo gen cua tien_to (nam)"}
rows_dv, rows_tk = [], []
for (ten, nen), h in HV.items():
    for j, v in enumerate(VUNG):
        e = h["E"][j]; o_ = int(h["O"][j])
        rows_dv.append(dict(tap=ten, nen=nen, vung=int(v), quan_sat=o_, ky_vong=round(float(e), 4),
                            ky_vong_tu_hoan_vi=round(float(h["tb"][j]), 4),
                            dong_gop_chi2=round(float((o_ - e) ** 2 / e), 4) if e > 0 else np.nan))
    for j, tk in enumerate(TK):
        sim = h["sim"][:, j]; obs = h["qs"][tk]
        p, p_tho = p_tren(sim, obs)
        rows_tk.append(dict(tap=ten, nen=nen, thong_ke=tk, quan_sat=obs,
                            ky_vong_nen=round(float(sim[np.isfinite(sim)].mean()), 4),
                            p95_nen=round(float(np.percentile(sim, 95)), 4),
                            so_lan_ge=int((sim >= obs - 1e-9).sum()), p=p, p_tho=p_tho))
DV = pd.DataFrame(rows_dv); TKB = pd.DataFrame(rows_tk)
DV.to_csv(OUT / "ao_don_vung.csv", index=False)
TKB.to_csv(OUT / "ao_hoan_vi.csv", index=False)


def lay(ten, nen, tk):
    return TKB[(TKB.tap == ten) & (TKB.nen == nen) & (TKB.thong_ke == tk)].iloc[0]


def in_don_vung(ten, nen):
    h = HV[(ten, nen)]
    print(f"\n{ten}, {NEN[nen]}")
    print(f"  so rut moi tien_to: {dict(zip(h['lop'], h['dem']))} | co nhom cho: "
          f"{dict(zip(h['lop'], h['n_cho']))}")
    d = DV[(DV.tap == ten) & (DV.nen == nen)][["vung", "quan_sat", "ky_vong", "dong_gop_chi2"]]
    print("  " + d.to_string(index=False).replace("\n", "\n  "))
    print(f"  ky vong chinh xac so voi trung binh {LAN} lan rut: lech lon nhat "
          f"{float(np.abs(h['E'] - h['tb']).max()):.4f} bo gen")
    r = lay(ten, nen, "chi2")
    jm = int(np.argmax(h["O"]))
    dong = [int(VUNG[j]) for j in np.where(h["O"] == h["O"].max())[0]]
    print(f"  vung dong nhat: vung {dong} voi {int(h['O'].max())} tren {int(h['O'].sum())} bo gen "
          f"(ky vong {h['E'][jm]:.2f})")
    print(f"  chi binh phuong quan sat {r.quan_sat:.4f} | duoi nen: trung binh {r.ky_vong_nen:.4f}, "
          f"p95 {r.p95_nen:.4f} | {int(r.so_lan_ge)} tren {LAN} lan >= quan sat | "
          f"p = {r.p:.4f} (p tho {r.p_tho:.4f})")
    return r


r3 = in_don_vung("Z16", "0_ho")
p3 = float(r3.p)
v3 = "dat" if p3 > 0.05 else "TRUOT"
if v3 == "TRUOT":
    d = DV[(DV.tap == "Z16") & (DV.nen == "0_ho")].sort_values("dong_gop_chi2", ascending=False)
    print("  p duoi 0,05 nen phai goi ten vung: cac vung dong gop nhieu nhat vao chi binh phuong:")
    print("  " + d.head(3)[["vung", "quan_sat", "ky_vong", "dong_gop_chi2"]].to_string(index=False)
          .replace("\n", "\n  "))
print(f"AO3 du doan: Z16 KHONG don vung, p hoan vi tren 0,05 -> p = {p3:.4f} "
      f"(chi2 {r3.quan_sat:.3f}) -> {v3}")

print("\n" + "=" * 30, "NHANH PHU cua phep don vung (cung dinh nghia chot truoc, KHONG quyet dinh AO3): "
      "nhanh phu cua Z16, va tap phu S20")
for ten, nen in (("Z16", "moi_bo_gen"), ("S20", "0_ho"), ("S20", "moi_bo_gen")):
    in_don_vung(ten, nen)

# ---------------------------------------------------------------- AO4
print("\n" + "=" * 30, "AO4 cac chuoi cua S20 den tu bao nhieu vung")
if len(CH):
    trong_chuoi = np.where(chuoi_cua != "-")[0]
    vs = sorted(set(int(v) for v in vung[trong_chuoi]))
    print(f"vung cua {len(trong_chuoi)} bo gen nam trong chuoi: "
          f"{pd.Series(vung[trong_chuoi]).value_counts().sort_index().to_dict()}")
    v4 = "dat" if len(vs) >= 3 else "TRUOT"
    if not bool(CH.mot_vung.all()):
        print("(co chuoi trai qua nhieu vung: so vung o duoi la hop cac vung cua moi bo gen trong chuoi)")
    print(f"AO4 du doan: cac chuoi cua S20 den tu it nhat ba vung khac nhau -> {len(vs)} vung {vs} "
          f"-> {v4}")
else:
    vs, v4 = [], "khong danh gia duoc"
    print("AO4 du doan: cac chuoi cua S20 den tu it nhat ba vung khac nhau -> khong co chuoi nao -> "
          "khong danh gia duoc")

# ---------------------------------------------------------------- AO5
print("\n" + "=" * 30, "AO5 hai thu tu (so mau, so BioSample) co tach duoc khong")
rows, rho = [], {}
for y in (2015, 2016):
    mk = (nam == y) & am
    print(f"nam {y}: {int((nam == y).sum())} bo gen theo Data Year, tien to "
          f"{pd.Series(tien_to[nam == y]).value_counts().to_dict()}; dung {int(mk.sum())} bo gen dang AM")
    r_ = spearmanr(so[mk], samn[mk])
    rho[y] = float(r_.correlation)
    rows.append(dict(nam=y, n=int(mk.sum()), spearman=round(rho[y], 4), p=float(r_.pvalue),
                     so_min=int(so[mk].min()), so_max=int(so[mk].max()),
                     biosample_min=int(samn[mk].min()), biosample_max=int(samn[mk].max()),
                     biosample_khac_nhau=int(len(set(samn[mk])))))
SP = pd.DataFrame(rows)
SP.to_csv(OUT / "ao_spearman.csv", index=False)
print(SP.to_string(index=False))
ok5 = all(rho[y] >= 0.90 for y in (2015, 2016))
v5 = "dat" if ok5 else "TRUOT"
print(f"AO5 du doan: trong tung nam 2015 va 2016, Spearman giua so mau va so BioSample tu 0,90 tro len "
      f"-> 2015: {rho[2015]:.4f}, 2016: {rho[2016]:.4f} -> {v5}")

# ---------------------------------------------------------------- BANG 3
print("\n" + "=" * 30, "BANG 3 (phai bao): hai thong ke lien so (so mau, BioSample) voi p hoan vi")
print("thong ke = so bo gen cua tap co mot bo gen KHAC cua tap lien so mau (cung tien_to, |so| <= 2) "
      "hoac lien BioSample (|samn| <= 2)")
B3 = TKB[TKB.thong_ke.isin(["so_mau", "biosample"])].copy()
B3["n_tap"] = B3.tap.map({"Z16": int(Z16.sum()), "S20": int(S20.sum())})
B3["quan_sat"] = B3.quan_sat.astype(int)
B3 = B3[["tap", "n_tap", "nen", "thong_ke", "quan_sat", "ky_vong_nen", "p95_nen", "so_lan_ge", "p", "p_tho"]]
B3.to_csv(OUT / "ao_lien_so.csv", index=False)
print(B3.to_string(index=False, formatters={"p": "{:.4g}".format, "p_tho": "{:.4g}".format}))
print("(nen 0_ho = nen chinh chot truoc; moi_bo_gen = nhanh phu, cung nen voi phep A9 dem 06/12)")

# ---------------------------------------------------------------- AO6
print("\n" + "=" * 30, "AO6 S20 lien nhau theo so mau manh hon theo so BioSample khong (chi cham neu AO5 truot)")
T_so = int(lay("S20", "0_ho", "so_mau").quan_sat); T_bs = int(lay("S20", "0_ho", "biosample").quan_sat)
print(f"so bo gen S20 co mot bo gen S20 khac lien so mau: {T_so} tren {int(S20.sum())} "
      f"(p nen chinh {lay('S20', '0_ho', 'so_mau').p:.4g}, nhanh phu {lay('S20', 'moi_bo_gen', 'so_mau').p:.4g})")
print(f"so bo gen S20 co mot bo gen S20 khac lien BioSample: {T_bs} tren {int(S20.sum())} "
      f"(p nen chinh {lay('S20', '0_ho', 'biosample').p:.4g}, "
      f"nhanh phu {lay('S20', 'moi_bo_gen', 'biosample').p:.4g})")
if ok5:
    v6 = "khong danh gia duoc"
    print(f"AO6 du doan: so bo gen S20 lien so mau lon hon so bo gen S20 lien BioSample -> {T_so} so voi "
          f"{T_bs}, nhung AO5 dat nen theo ban chot truoc KHONG cham -> khong danh gia duoc")
else:
    v6 = "dat" if T_so > T_bs else "TRUOT"
    print(f"AO6 du doan: so bo gen S20 lien so mau lon hon so bo gen S20 lien BioSample -> {T_so} so voi "
          f"{T_bs} -> {v6}")

# ---------------------------------------------------------------- luat doc ket qua
print("\n" + "=" * 30, "LUAT DOC KET QUA (chot truoc), ap may moc")
ap = []
if v1 == v2 == v3 == v4 == "dat":
    ap.append("AO1, AO2, AO3, AO4 deu dat: cac chuoi la lo gui, nhung cua NHIEU vung; hien tuong lap lai o "
              "cac lo gui cua cac phong khac nhau nen xay ra SAU khi mau toi noi nhan. Cau hoi gui cho "
              "noi nhan va do.")
if v3 == "TRUOT":
    ap.append("AO3 truot (don vung): hien tuong theo phong gui. Cau hoi gui cho cac phong cua vung ay.")
if v5 == "TRUOT":
    chieu = "so mau > BioSample" if T_so > T_bs else ("BioSample > so mau" if T_bs > T_so else "bang nhau")
    ap.append(f"AO5 truot; AO6: {T_so} so voi {T_bs} ({chieu}). Luat: neu AO6 co chieu ro thi noi duoc buoc "
              f"nao (do hay giai trinh tu) mang dau vet lo. 'Chieu ro' khong co nguong so trong ban chot "
              f"truoc; xem hai p hoan vi o BANG 3.")
if not ap:
    ap.append("Khong roi vao dong nao trong ba dong dau: theo luat, noi thang la KHONG TACH DUOC, kem bang "
              "(BANG 1, 2, 3 o tren).")
for a in ap:
    print("  - " + a)

# ---------------------------------------------------------------- tom tat
print("\n" + "=" * 30, "TOM TAT DU DOAN")
TT = pd.DataFrame([
    dict(id="AO1", quan_sat=f"ti le cung vung {r_l:.4f} ({k_l}/{n_l}) so voi {r_r:.4f} ({k_r}/{n_r}); "
                            f"gap {gap:.3f} lan (nguong 3)", ket_qua=v1),
    dict(id="AO2", quan_sat=f"{k2} tren {len(CH)} chuoi nam tron trong mot vung", ket_qua=v2),
    dict(id="AO3", quan_sat=f"Z16 chi2 {r3.quan_sat:.3f}, p hoan vi {p3:.4f} (nguong tren 0,05)", ket_qua=v3),
    dict(id="AO4", quan_sat=f"cac chuoi den tu {len(vs)} vung {vs} (nguong 3)", ket_qua=v4),
    dict(id="AO5", quan_sat=f"Spearman 2015 {rho[2015]:.4f}, 2016 {rho[2016]:.4f} (nguong 0,90 ca hai)",
         ket_qua=v5),
    dict(id="AO6", quan_sat=f"S20 lien so mau {T_so} so voi lien BioSample {T_bs}"
                            + (" (AO5 dat nen khong cham)" if ok5 else ""), ket_qua=v6)])
TT.to_csv(OUT / "ao_du_doan.csv", index=False)
print(TT.to_string(index=False))
print("\nkhong duoc noi (chep tu ban chot truoc): vung la vung hanh chinh gom nhieu bang, khong phai mot "
      "phong thi nghiem; Specimen ID la thu tu nhan chi la phong doan, AO1 chi kiem gian tiep; 16 va 20 "
      "bo gen chia cho 10 vung la so rat nho, khong dat nguong khong co nghia la khong don.")

# ================================================================ HAU NGHIEM
print("\n" + "#" * 100)
print("HAU NGHIEM: moi thu tu day tro xuong KHONG chot truoc, chi de doc kem, khong doi ket qua nao o tren")
print("#" * 100)

# H1: AO1 doc cach khac
print("\n" + "=" * 30, "H1 AO1 theo cach doc khac cua 'cap ngau nhien cung tien_to'")
w = A1.cap_lien / max(n_l, 1)
r_r2 = float((w * (A1.cap_cung_tien_to_cung_vung / A1.cap_cung_tien_to.clip(lower=1))).sum())
print(f"muc nen can theo so cap lien cua tung tien_to (moi cap lien so voi mot cap ngau nhien cua CHINH "
      f"tien_to ay): {r_r2:.4f}; ti so {r_l / r_r2:.3f} lan (cach doc chinh: {r_r:.4f}, {gap:.3f} lan)")
rows = []
for cs in (1, 2, 3, 5, 10):
    n_ = k_ = 0
    for p in sorted(set(tien_to[am])):
        g = np.where(am & (tien_to == p))[0]
        ia, ib = np.triu_indices(len(g), k=1)
        l_ = np.abs(so[g[ia]] - so[g[ib]]) <= cs
        n_ += int(l_.sum()); k_ += int((l_ & (vung[g[ia]] == vung[g[ib]])).sum())
    rows.append(dict(cua_so=cs, cap=n_, cung_vung=k_, ti_le=round(k_ / max(n_, 1), 4),
                     ti_so=round(k_ / max(n_, 1) / r_r, 3)))
print("ti le cung vung theo do rong cua so (chot truoc la 2):")
print(pd.DataFrame(rows).to_string(index=False))
# lo gui dai bao nhieu so: ti le cung vung theo tung khoang cach so mau (khong cong don)
dso, dcv = [], []
for p in sorted(set(tien_to[am])):
    g = np.where(am & (tien_to == p))[0]
    ia, ib = np.triu_indices(len(g), k=1)
    dso.append(np.abs(so[g[ia]] - so[g[ib]])); dcv.append(vung[g[ia]] == vung[g[ib]])
dso = np.concatenate(dso); dcv = np.concatenate(dcv)
rows = []
for a_, b_ in ((1, 2), (3, 5), (6, 10), (11, 20), (21, 50), (51, 100), (101, 500), (501, 10 ** 6)):
    mk = (dso >= a_) & (dso <= b_)
    rows.append(dict(cach_so=f"{a_} toi {b_}" if b_ < 10 ** 6 else f"tu {a_}", cap=int(mk.sum()),
                     cung_vung=int(dcv[mk].sum()), ti_le=round(float(dcv[mk].mean()), 4) if mk.any() else np.nan))
H1 = pd.DataFrame(rows)
H1.to_csv(OUT / "ao_hn_cung_vung_theo_cach.csv", index=False)
print("ti le cung vung theo khoang cach so mau cua cap cung tien_to (tung khoang rieng, khong cong don):")
print(H1.to_string(index=False))
rng = np.random.default_rng(HAT)
la, lb, gr = [], [], []
for p in sorted(set(tien_to[am])):
    g = np.where(am & (tien_to == p))[0]
    gr.append(g)
    ia, ib = np.triu_indices(len(g), k=1)
    l_ = np.abs(so[g[ia]] - so[g[ib]]) <= CUA_SO
    la.append(g[ia][l_]); lb.append(g[ib][l_])
la = np.concatenate(la); lb = np.concatenate(lb)
sim1 = np.empty(LAN)
for i in range(LAN):
    vp = vung.copy()
    for g in gr:
        vp[g] = vung[rng.permutation(g)]
    sim1[i] = (vp[la] == vp[lb]).sum()
print(f"xao vung trong tung tien_to {LAN} lan: so cap lien cung vung quan sat {k_l}, duoi nen trung binh "
      f"{sim1.mean():.1f} (p95 {np.percentile(sim1, 95):.0f}, lon nhat {sim1.max():.0f}); "
      f"p = {(int((sim1 >= k_l).sum()) + 1) / (LAN + 1):.4g}")

# H2: cap lien BioSample co cung vung khong
print("\n" + "=" * 30, "H2 cap lien BioSample (|samn| <= 2) cua ca cohort co cung vung, cung tien_to khong")
ia, ib = np.triu_indices(N, k=1)
ca_am = am[ia] & am[ib]
lbs = ca_am & (np.abs(samn[ia] - samn[ib]) <= CUA_SO)
ctt = tien_to[ia] == tien_to[ib]
cvv = vung[ia] == vung[ib]
lsm = ca_am & ctt & (np.abs(so[ia] - so[ib]) <= CUA_SO)
print(f"cap lien BioSample: {int(lbs.sum())} | cung tien_to {int((lbs & ctt).sum())} | cung vung "
      f"{int((lbs & cvv).sum())} = {(lbs & cvv).sum() / max(lbs.sum(), 1):.4f} "
      f"(cap lien so mau: {k_l}/{n_l} = {r_l:.4f}; cap ngau nhien cung tien_to: {r_r:.4f})")
print(f"cap vua lien so mau vua lien BioSample: {int((lbs & lsm).sum())} | chi lien so mau "
      f"{int((lsm & ~lbs).sum())} | chi lien BioSample {int((lbs & ~lsm).sum())}")
rows = []
for p in sorted(set(tien_to[am])):
    mk = ca_am & ctt & (tien_to[ia] == p)
    a_ = lsm & mk; b_ = lbs & mk
    dsm = np.abs(samn[ia][a_] - samn[ib][a_])
    rows.append(dict(tien_to=p, cap_lien_so_mau=int(a_.sum()), cung_lien_biosample=int((a_ & b_).sum()),
                     trung_vi_cach_biosample=float(np.median(dsm)) if len(dsm) else np.nan,
                     cap_lien_biosample=int(b_.sum()),
                     cung_vung_lien_biosample=int((b_ & cvv).sum())))
H2 = pd.DataFrame(rows)
H2.to_csv(OUT / "ao_hn_hai_thu_tu.csv", index=False)
print(H2.to_string(index=False))

# H3: Spearman moi tien_to
print("\n" + "=" * 30, "H3 Spearman giua so mau va so BioSample, moi tien_to dang AM")
rows = []
for p in sorted(set(tien_to[am])):
    mk = am & (tien_to == p)
    r_ = spearmanr(so[mk], samn[mk])
    rows.append(dict(tien_to=p, n=int(mk.sum()), spearman=round(float(r_.correlation), 4),
                     do_tre_trung_vi=float(np.median(tre[mk]))))
H3 = pd.DataFrame(rows)
H3.to_csv(OUT / "ao_hn_spearman_tien_to.csv", index=False)
print(H3.to_string(index=False))
rows = []
for p in ("2015AM", "2016AM"):
    for l_ in sorted(set(tre[am & (tien_to == p)])):
        mk = am & (tien_to == p) & (tre == l_)
        if mk.sum() >= 5:
            rows.append(dict(tien_to=p, do_tre=int(l_), n=int(mk.sum()),
                             spearman=round(float(spearmanr(so[mk], samn[mk]).correlation), 4),
                             S20=int((mk & S20).sum())))
H3b = pd.DataFrame(rows)
H3b.to_csv(OUT / "ao_hn_spearman_do_tre.csv", index=False)
print("rieng 2015 va 2016, tach theo do tre giai trinh tu (nhom tu 5 bo gen):")
print(H3b.to_string(index=False))

# H4: cua so quanh tung chuoi
print("\n" + "=" * 30, "H4 cohort quanh tung chuoi cua S20 (so mau tu nho nhat - 5 toi lon nhat + 5)")
nho = Xfam.sum(axis=1).to_numpy().astype(int)
rows = []
for k, g in enumerate(CHUOI, 1):
    p = tien_to[g[0]]; a_, b_ = so[g].min() - 5, so[g].max() + 5
    w_ = np.where(am & (tien_to == p) & (so >= a_) & (so <= b_))[0]
    w_ = w_[np.argsort(so[w_])]
    for i in w_:
        rows.append(dict(chuoi=f"C{k}", so_mau=sid.iloc[i], vung=int(vung[i]), biosample=int(samn[i]),
                         do_tre=int(tre[i]), S20="co" if S20[i] else "", Z16="co" if Z16[i] else "",
                         n_ho=int(nho[i]), kieu_hinh=s["Resistance Pattern"].iloc[i]))
H4 = pd.DataFrame(rows)
H4.to_csv(OUT / "ao_hn_cua_so_chuoi.csv", index=False)
print(H4.to_string(index=False) if len(H4) else "  (khong co chuoi nao)")

# H5: cap S20 lien nhau theo thu tu nao
print("\n" + "=" * 30, "H5 cac cap S20 lien nhau: theo so mau, theo BioSample, hay ca hai")
rows = []
for x in range(len(i20)):
    for y_ in range(x + 1, len(i20)):
        a_, b_ = i20[x], i20[y_]
        if adj[x, y_] or b20[x, y_]:
            rows.append(dict(a=sid.iloc[a_], b=sid.iloc[b_], vung_a=int(vung[a_]), vung_b=int(vung[b_]),
                             lien_so_mau=bool(adj[x, y_]), lien_biosample=bool(b20[x, y_]),
                             cach_so=int(abs(so[a_] - so[b_])) if tien_to[a_] == tien_to[b_] else -1,
                             cach_biosample=int(abs(samn[a_] - samn[b_]))))
H5 = pd.DataFrame(rows)
H5.to_csv(OUT / "ao_hn_cap_s20.csv", index=False)
print(H5.to_string(index=False) if len(H5) else "  (khong co cap nao)")
if len(H5):
    print(f"cap S20 lien so mau: {int(H5.lien_so_mau.sum())} (cung vung "
          f"{int((H5.lien_so_mau & (H5.vung_a == H5.vung_b)).sum())}) | lien BioSample: "
          f"{int(H5.lien_biosample.sum())} | ca hai: {int((H5.lien_so_mau & H5.lien_biosample).sum())}")

# H6: thong ke vung dong nhat, va nen chia tang theo Data Year
print("\n" + "=" * 30, "H6 do nhay cua phep don vung: thong ke 'vung dong nhat', va chia tang theo Data Year")
print(TKB[TKB.thong_ke == "vung_max"][["tap", "nen", "quan_sat", "ky_vong_nen", "p95_nen", "p", "p_tho"]]
      .round(4).to_string(index=False))
nam_s = np.array([str(v) for v in nam], dtype=object)
rows = []
for ten, tap in (("Z16", Z16), ("S20", S20)):
    for nen, nh in (("0_ho", trong), ("moi_bo_gen", TAT)):
        h = hoan_vi(tap, nh, tang=nam_s)
        for j, tk in enumerate(TK[:3]):
            p, p_tho = p_tren(h["sim"][:, j], h["qs"][tk])
            rows.append(dict(tap=ten, nen=nen, thong_ke=tk, quan_sat=round(float(h["qs"][tk]), 4),
                             ky_vong_nen=round(float(h["sim"][:, j].mean()), 4), p=round(p, 4),
                             co_nhom_cho=" ".join(f"{a_}:{b_}" for a_, b_ in zip(h["lop"], h["n_cho"]))))
H6 = pd.DataFrame(rows)
H6.to_csv(OUT / "ao_hn_tang_data_year.csv", index=False)
print("\nchia tang theo Data Year thay cho tien_to (cach doc khac cua 'moi bo gen cua nam'):")
print(H6.to_string(index=False))

# H7: cua so 2 co cong bang giua hai thu tu khong
print("\n" + "=" * 30, "H7 hai thong ke lien so voi cua so khac (so BioSample thua hon so mau rat nhieu)")
ia, ib = np.triu_indices(N, k=1)
ca_am = am[ia] & am[ib]
dbs = np.sort(np.abs(samn[ia] - samn[ib])[ca_am])
W_khop = int(dbs[n_l - 1])       # cua so BioSample nho nhat cho so cap lien cua cohort >= so cap lien so mau
print(f"ca cohort co {n_l} cap lien so mau (cua so 2) nhung chi {int((dbs <= CUA_SO).sum())} cap lien "
      f"BioSample (cua so 2); cua so BioSample cho cung so cap: {W_khop}")
CS_SO = [1, 2, 5, 10, 20]
CS_BS = sorted(set([2, 20, 100, 1000, W_khop]))


def t_cua_so(idx, cs, kieu):
    idx = idx[am[idx]]
    if len(idx) < 2:
        return 0
    if kieu == "so_mau":
        a = (ttc[idx][:, None] == ttc[idx][None, :]) & (np.abs(so[idx][:, None] - so[idx][None, :]) <= cs)
    else:
        a = np.abs(samn[idx][:, None] - samn[idx][None, :]) <= cs
    np.fill_diagonal(a, False)
    return int(a.any(axis=1).sum())


rows = []
for ten, tap in (("Z16", Z16), ("S20", S20)):
    rng = np.random.default_rng(HAT)                    # cung cac lan rut voi nen chinh o tren
    ix = np.where(tap)[0]
    lop = sorted(set(tien_to[ix]))
    dem_ = [int((tien_to[ix] == p).sum()) for p in lop]
    cho_ = [np.where(trong & (tien_to == p))[0] for p in lop]
    cac = [("so_mau", c) for c in CS_SO] + [("biosample", c) for c in CS_BS]
    obs = np.array([t_cua_so(ix, c, k_) for k_, c in cac])
    sim = np.empty((LAN, len(cac)))
    for i in range(LAN):
        j = np.concatenate([rng.choice(c, d, replace=False) for d, c in zip(dem_, cho_)])
        sim[i] = [t_cua_so(j, c, k_) for k_, c in cac]
    for q, (k_, c) in enumerate(cac):
        rows.append(dict(tap=ten, thong_ke=k_, cua_so=c, quan_sat=int(obs[q]),
                         ky_vong_nen=round(float(sim[:, q].mean()), 4),
                         p=round((int((sim[:, q] >= obs[q]).sum()) + 1) / (LAN + 1), 5)))
H7 = pd.DataFrame(rows)
H7.to_csv(OUT / "ao_hn_cua_so.csv", index=False)
print("nen chinh (rut trong bo gen mang 0 ho gene cua tien_to), cung hat:")
print(H7.to_string(index=False))
