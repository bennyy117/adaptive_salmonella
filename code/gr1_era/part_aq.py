"""Dot AQ: lo Anatum nam 2016 la thoi gian hay la mot nguon nop khac.

  python code/gr1_era/part_aq.py > results/gr1_era_20261208/part_aq_console.txt

Dot AG chia cohort ngoai theo nam trong tung serovar va do duoc muc phat 0,2109. Thu pham la mot o:
Anatum khang tetracycline 67,9 phan tram o nua som va 0,77 phan tram o nua muon, ma nua muon gan
nhu toan bo gen cua rieng nam 2016. Dot nay hoi lo 2016 ay la "khac thoi" hay "khac nguon nop",
bang metadata chua tung dung cho cau nay: external_meta.csv (cot mlst, geo) va ban ghi tho cua
BV-BRC (phuong phap do, hang, chuan do, nam cua chuan, ma bai bao nguon).

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_AQ.md. Cho nao ban chot truoc de
ngo hai cach doc thi cham theo cach doc sat chu nhat va in con so cua cach doc kia ngay ben canh,
co ghi ro la cach doc khac. Phan tham do nam SAU moi con so chot truoc, duoi dong HAU NGHIEM.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
pd.set_option("display.max_colwidth", 120)

SIG = ["laboratory_typing_method", "vendor", "testing_standard", "testing_standard_year"]
TRONG, NHIEU, KHONG = "(trong)", "nhieu", "(khong ban ghi)"
PCT_CUNG, PCT_KHAC, PCT_NAM = 80, 20, 30      # nguong chot truoc (phan tram), khong doi
PCT_0HO_L, PCT_0HO_E, PCT_TRUNG = 80, 35, 98
N_GEO = 30                                    # cong kiem cua AQ3
N_MIN_NUA = 80                                # nguong chon serovar cua dot AG
DAT, TRUOT, KDG = "dat", "TRUOT", "khong danh gia duoc"
KQ = []                                       # bang cham, mot dong moi du doan


def tu(k, n, pct):
    """k/n tu pct phan tram tro len; so nguyen de khoi lech dau phay dong o dung nguong."""
    return n > 0 and 100 * k >= pct * n


def duoi(k, n, pct):
    return n > 0 and 100 * k < pct * n


def khong_qua(k, n, pct):
    return n > 0 and 100 * k <= pct * n


def tl(k, n):
    return k / n if n else float("nan")


def ten_nam(y):
    return "thieu" if pd.isna(y) else str(int(y))


def dong_nhat(v):
    """Gia tri dong nhat (bo o trong). Tra (gia tri, so dem, cac gia tri hoa nhau o dinh)."""
    vc = pd.Series(v).dropna().value_counts()
    if not len(vc):
        return None, 0, []
    hoa = sorted(vc.index[(vc == vc.iloc[0]).to_numpy()])
    return hoa[0], int(vc.iloc[0]), hoa


def cham(ma, loi, quan_sat, ket):
    print(f"{ma} du doan: {loi} -> {quan_sat} -> {ket}")
    KQ.append(dict(du_doan=ma, loi=loi, quan_sat=quan_sat, ket_qua=ket))
    return ket


def tai_lap(ten, co, mong):
    ok = co == mong
    print(f"  {ten}: {co} | da biet: {mong} -> {'khop' if ok else 'LECH'}")
    return ok


# ---------------------------------------------------------------- nap du lieu
X, Y, sv = K.load_external()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
meta_all = K.CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
assert meta_all.index.is_unique and X.index.is_unique
meta = meta_all.reindex(X.index)
nam = pd.to_numeric(meta.year, errors="coerce")
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
n_ho = X.sum(axis=1).astype(int)
print(f"{len(X)} bo gen ngoai | {X.shape[1]} cot ho gene | co nam {int(nam.notna().sum())} | "
      f"co geo {int(meta.geo.notna().sum())} | co mlst {int(meta.mlst.notna().sum())}")
print(f"bang tho BV-BRC: {len(raw)} ban ghi cua {raw.genome_id.nunique()} bo gen; "
      f"{int(raw.genome_id.isin(X.index).sum())} ban ghi thuoc "
      f"{raw.genome_id[raw.genome_id.isin(X.index)].nunique()} bo gen cua cohort (khoa doc bang chuoi)")
print("danh muc sua 08/12 so voi danh muc goc:")
print(K.fmt_cat_diff(K.CN.FAM_DRUG, cat_sua))

# ban ghi lab cua tetracycline va chu ky nguon (dinh nghia chot truoc)
lab_tet = raw[(raw.antibiotic == "tetracycline") & (raw.evidence == "Laboratory Method")].copy()
_n = lab_tet.testing_standard_year.nunique()
lab_tet["testing_standard_year"] = lab_tet.testing_standard_year.str.replace(r"\.0$", "", regex=True)
assert lab_tet.testing_standard_year.nunique() == _n      # bo duoi ".0" khong gop hai gia tri nao
lab_tet["bo_bon"] = lab_tet[SIG].fillna(TRONG).agg(" | ".join, axis=1)


def bang_chu_ky(ids):
    """Mot dong moi bo gen: so ban ghi lab tetracycline, chu ky nguon, cot source.

    chu_ky = bo bon cua ban ghi lab tetracycline; o trong cua mot cot giu lai lam mot gia tri
    '(trong)'; neu cac ban ghi cho hon mot bo bon khac nhau thi ghi 'nhieu'; khong co ban ghi lab
    tetracycline nao thi ghi '(khong ban ghi)' va bo gen ay khong co chu ky.
    """
    t = lab_tet[lab_tet.genome_id.isin(ids)]
    g = t.groupby("genome_id")
    o = pd.DataFrame(index=pd.Index(ids, name="genome_id"))
    o["n_ban_ghi"] = g.size().reindex(o.index).fillna(0).astype(int)
    o["n_bo_bon"] = g.bo_bon.nunique().reindex(o.index).fillna(0).astype(int)
    o["n_dong_khac"] = (t.drop_duplicates().groupby("genome_id").size()
                        .reindex(o.index).fillna(0).astype(int))
    mot = g.bo_bon.first().reindex(o.index)
    o["chu_ky"] = np.where(o.n_bo_bon == 0, KHONG, np.where(o.n_bo_bon == 1, mot, NHIEU))
    o["cac_bo_bon"] = (g.bo_bon.agg(lambda v: " || ".join(sorted(set(v))))
                       .reindex(o.index).fillna(KHONG))
    o["source"] = (g.source.agg(lambda v: "+".join(sorted(set(v.fillna(TRONG)))))
                   .reindex(o.index).fillna(KHONG))
    return o


def phuong_phap(chu_ky):
    return chu_ky.split(" | ")[0] if chu_ky not in (None, NHIEU, KHONG) else chu_ky


T = bang_chu_ky(X.index)


def so_chu_ky(a, b, nhieu_la_gia_tri=True):
    """Chu ky dong nhat cua nhom a (trong so bo gen co ban ghi lab) va so bo gen mang no o nhom b.

    nhieu_la_gia_tri=True la cach doc sat chu: dinh nghia bao GHI 'nhieu' vao o chu ky, nen
    'nhieu' la mot gia tri nhu moi gia tri khac. False: 'nhieu' khong duoc lam chu ky chung.
    """
    ca = T.chu_ky.reindex(a); cb = T.chu_ky.reindex(b)
    ung = ca[(ca != KHONG).to_numpy()]
    if not nhieu_la_gia_tri:
        ung = ung[(ung != NHIEU).to_numpy()]
    top, k, hoa = dong_nhat(ung)
    return dict(chu_ky=top, n_hoa=len(hoa), k_a=k, n_a=len(ca), n_a_lab=int((ca != KHONG).sum()),
                k_b=int((cb == top).sum()) if top is not None else 0,
                n_b=len(cb), n_b_lab=int((cb != KHONG).sum()))


# ---------------------------------------------------------------- Anatum, L va E
ana = sv.index[(sv == "Anatum").to_numpy()]
namA = nam.reindex(ana)
nhom = pd.Series(np.where(namA == 2016, "L", np.where(namA <= 2015, "E",
                 np.where(namA >= 2017, "ngoai_tu_2017", "ngoai_thieu_nam"))), index=ana)
NHOM = ["L", "E", "ngoai_tu_2017", "ngoai_thieu_nam"]
L = ana[(nhom == "L").to_numpy()]
E = ana[(nhom == "E").to_numpy()]
print("\n" + "=" * 30, "Anatum theo nam, lo muon L va nhom som E")
vn = namA.value_counts(dropna=False).sort_index()
N = pd.DataFrame(dict(nam=[ten_nam(y) for y in vn.index], n=vn.to_numpy(),
                      nhom=["ngoai (thieu nam)" if pd.isna(y) else
                            ("L" if y == 2016 else ("E" if y <= 2015 else "ngoai (tu 2017)"))
                            for y in vn.index]))
N.to_csv(OUT / "aq_anatum_nam.csv", index=False)
print(N.to_string(index=False))
print(f"Anatum {len(ana)} bo gen | L (nam 2016) {len(L)} | E (nam tu 2015 tro ve truoc) {len(E)} | "
      f"de ngoai: tu 2017 {int((nhom == 'ngoai_tu_2017').sum())}, "
      f"thieu nam {int((nhom == 'ngoai_thieu_nam').sum())}")

# bang tung bo gen Anatum
G = pd.DataFrame(dict(nam=namA, nhom=nhom)).join(T.reindex(ana))
G.index.name = "genome_id"
G["geo"] = meta.geo.reindex(ana); G["mlst"] = meta.mlst.reindex(ana)
G["n_ho"] = n_ho.reindex(ana)
G["ho"] = [" ".join(X.columns[X.loc[g].to_numpy() > 0]) for g in ana]
G["nhan_TET"] = Y.TET.reindex(ana)
G["luat_TET"] = K.rule_pred(X.loc[ana], cat_sua, "TET").astype(int)
G.to_csv(OUT / "aq_anatum_bo_gen.csv")

# ---------------------------------------------------------------- tai lap
print("\n" + "=" * 30, "tai lap nhung gi da biet truoc khi chay (muc 'Nhung gi em da biet')")
ok_tl = []
som = ana[(namA <= 2015).to_numpy()]; muon = ana[(namA > 2015).to_numpy()]
med = float(np.median(namA.dropna()))
ok_tl.append(tai_lap("dot AG, Anatum: moc, nua som, nua muon", (med, len(som), len(muon)),
                     (2015.0, 215, 132)))
ys = Y.TET.reindex(som).dropna(); ym = Y.TET.reindex(muon).dropna()
rs = K.rule_pred(X.loc[ys.index], cat_sua, "TET")
FN_SOM, R_SOM = int(((ys.to_numpy() > 0) & ~rs).sum()), int(ys.sum())
ok_tl.append(tai_lap("o khang tetracycline cua nua som va so o luat bo sot", (R_SOM, FN_SOM), (146, 4)))
ok_tl.append(tai_lap("ti le khang tetracycline nua som, nua muon (lam tron 4 so)",
                     (round(float(ys.mean()), 4), round(float(ym.mean()), 4)), (0.6791, 0.0077)))
print(f"    (nua som {int(ys.sum())} tren {len(ys)} o co nhan; nua muon {int(ym.sum())} tren {len(ym)})")
ok_tl.append(tai_lap("bo gen Anatum cua rieng nam 2016", len(L), 128))
vg = meta_all.geo.value_counts()
ok_tl.append(tai_lap("geo co gia tri, tren so dong cua external_meta.csv",
                     (int(meta_all.geo.notna().sum()), len(meta_all)), (1042, 2675)))
ok_tl.append(tai_lap("geo theo gia tri", {k: int(v) for k, v in vg.items()},
                     {"North America": 734, "Oceania": 265, "Europe": 32, "Asia": 11}))
vm = raw.laboratory_typing_method.value_counts()
ok_tl.append(tai_lap("laboratory_typing_method, ca bang tho",
                     {k: int(vm[k]) for k in ("Broth dilution", "Agar dilution", "Disk diffusion")},
                     {"Broth dilution": 30889, "Agar dilution": 3445, "Disk diffusion": 2482}))
vv = raw.vendor.value_counts()
ok_tl.append(tai_lap("vendor, ca bang tho",
                     {k: int(vv[k]) for k in ("Thermo Fisher Scientific", "Trek Diagnostic Systems",
                                              "Bio-Rad")},
                     {"Thermo Fisher Scientific": 23602, "Trek Diagnostic Systems": 7089,
                      "Bio-Rad": 1786}))
ok_tl.append(tai_lap("cot source: so ban ghi cua tung ma bai bao",
                     sorted((int(v) for v in raw.source.value_counts()), reverse=True), [6255, 155]))
print(f"phep tai lap: {sum(ok_tl)} tren {len(ok_tl)} dong khop"
      + ("" if all(ok_tl) else "  <-- CO DONG LECH, phai tim cho lech truoc khi doc tiep"))

# ---------------------------------------------------------------- chu ky nguon cua Anatum
print("\n" + "=" * 30, "chu ky nguon cua Anatum (bo bon: phuong phap | hang | chuan do | nam cua chuan)")
tA = lab_tet[lab_tet.genome_id.isin(ana)]
tetA = raw[raw.genome_id.isin(ana) & (raw.antibiotic == "tetracycline")]
print(f"ban ghi tetracycline cua Anatum: lab {len(tA)} (cua {tA.genome_id.nunique()} bo gen) | "
      f"may tinh {int((tetA.evidence == 'Computational Method').sum())} (khong dung) | "
      f"thieu cot evidence {int(tetA.evidence.isna().sum())} (khong dung)")
cl = (T.n_ban_ghi > 0)
for ten, ids in (("L", L), ("E", E), ("de ngoai", ana[(~nhom.isin(["L", "E"])).to_numpy()])):
    t_ = T.reindex(ids)
    print(f"  {ten}: {len(ids)} bo gen | co ban ghi lab tetracycline {int((t_.n_ban_ghi > 0).sum())} | "
          f"mot ban ghi {int((t_.n_ban_ghi == 1).sum())} | tu hai ban ghi {int((t_.n_ban_ghi > 1).sum())} | "
          f"ghi 'nhieu' {int((t_.chu_ky == NHIEU).sum())}")
khac_doc = int(((T.n_bo_bon > 1) != (T.n_dong_khac > 1)).sum())
print(f"hai cach doc 'nhieu ban ghi khac nhau' (khac o bo bon | khac o bat ky cot nao): lech nhau o "
      f"{khac_doc} bo gen tren ca cohort"
      f" ({int(((T.n_ban_ghi > 1) & (T.n_dong_khac == 1)).sum())} bo gen co ban ghi lap y het, giu chu ky)")
L_lab = L[cl.reindex(L).to_numpy()]; E_lab = E[cl.reindex(E).to_numpy()]
CK = pd.crosstab(G.chu_ky, G.nhom).reindex(columns=NHOM, fill_value=0)
CK["p_L_co_lab"] = (CK.L / len(L_lab)).where(CK.index != KHONG).round(4)
CK["p_E"] = (CK.E / len(E)).round(4)
CK["p_E_co_lab"] = (CK.E / len(E_lab)).where(CK.index != KHONG).round(4)
CK = CK.sort_values(["L", "E"], ascending=False)
CK.to_csv(OUT / "aq_1_chu_ky_theo_nhom.csv")
print(f"\nso bo gen theo chu ky va nhom (p_L_co_lab chia cho {len(L_lab)} bo gen L co ban ghi lab; "
      f"p_E chia cho {len(E)}; p_E_co_lab chia cho {len(E_lab)}):")
print(CK.to_string())
CS = (G.groupby(["chu_ky", "source", "nhom"]).size().unstack("nhom", fill_value=0)
      .reindex(columns=NHOM, fill_value=0).sort_values(["L", "E"], ascending=False))
CS.to_csv(OUT / "aq_1_chu_ky_va_source.csv")
print("\nbao them cot source (ma bai bao; '(trong)' la khong ghi; dau + la bo gen co ca hai loai ban ghi):")
print(CS.to_string())

# ---------------------------------------------------------------- AQ1
print("\n" + "=" * 30, "AQ1 phep chinh: lo muon co phai mot nguon nop khong")
r1 = so_chu_ky(L, E)
top1 = r1["chu_ky"]
lo, hi = K.wilson(r1["k_a"], r1["n_a_lab"])
print(f"chu ky dong nhat cua L: [{top1}]" + (f"  (HOA {r1['n_hoa']} chu ky o dinh)" if r1["n_hoa"] > 1 else ""))
print(f"  o L: {r1['k_a']} tren {r1['n_a_lab']} bo gen co ban ghi lab = {tl(r1['k_a'], r1['n_a_lab']):.4f} "
      f"[{lo:.4f}; {hi:.4f}]  (cach doc khac, chia cho ca {r1['n_a']} bo gen L: {tl(r1['k_a'], r1['n_a']):.4f})")
lo, hi = K.wilson(r1["k_b"], r1["n_b"])
print(f"  o E: {r1['k_b']} tren {r1['n_b']} bo gen = {tl(r1['k_b'], r1['n_b']):.4f} [{lo:.4f}; {hi:.4f}]  "
      f"(cach doc khac, chia cho {r1['n_b_lab']} bo gen E co ban ghi lab: {tl(r1['k_b'], r1['n_b_lab']):.4f})")
ok1 = tu(r1["k_a"], r1["n_a_lab"], PCT_CUNG) and duoi(r1["k_b"], r1["n_b"], PCT_KHAC)
ok1_khac = tu(r1["k_a"], r1["n_a_lab"], PCT_CUNG) and duoi(r1["k_b"], r1["n_b_lab"], PCT_KHAC)
r1b = so_chu_ky(L, E, nhieu_la_gia_tri=False)
ok1_b = tu(r1b["k_a"], r1b["n_a_lab"], PCT_CUNG) and duoi(r1b["k_b"], r1b["n_b"], PCT_KHAC)
print(f"  cach doc khac co doi ket qua khong: mau so E chi gom bo gen co ban ghi lab -> "
      f"{DAT if ok1_khac else TRUOT}; khong cho 'nhieu' lam chu ky chung -> {DAT if ok1_b else TRUOT}"
      + ("" if r1b["chu_ky"] == top1 else f" (chu ky dong nhat khi ay: [{r1b['chu_ky']}])"))
v1 = cham("AQ1", "tu 80 phan tram bo gen cua L (trong so co ban ghi lab tetracycline) mang cung mot "
          "chu ky nguon, va chu ky ay chiem duoi 20 phan tram bo gen cua E",
          f"L {r1['k_a']} tren {r1['n_a_lab']} = {tl(r1['k_a'], r1['n_a_lab']):.1%}; "
          f"E {r1['k_b']} tren {r1['n_b']} = {tl(r1['k_b'], r1['n_b']):.1%}",
          (DAT if ok1 else TRUOT) if r1["n_a_lab"] else KDG)

# ---------------------------------------------------------------- AQ2
print("\n" + "=" * 30, "AQ2 chu ky dong nhat cua L do bang phuong phap nao")
pp = phuong_phap(top1)
ppL = T.chu_ky.reindex(L_lab).map(phuong_phap).value_counts()
print("phuong phap cua chu ky, tren cac bo gen L co ban ghi lab:", {k: int(v) for k, v in ppL.items()})
v2 = cham("AQ2", "chu ky dong nhat cua L co phuong phap la Agar dilution", f"{pp}",
          (DAT if pp == "Agar dilution" else TRUOT) if top1 is not None else KDG)

# ---------------------------------------------------------------- AQ3
print("\n" + "=" * 30, "AQ3 geo cua L so voi E")
geoL = meta.geo.reindex(L); geoE = meta.geo.reindex(E)
GEO = pd.DataFrame(dict(L=geoL.fillna(TRONG).value_counts(), E=geoE.fillna(TRONG).value_counts())) \
    .fillna(0).astype(int).sort_values(["L", "E"], ascending=False)
GEO.index.name = "geo"
GEO.to_csv(OUT / "aq_3_geo.csv")
print(GEO.to_string())
nL3 = int(geoL.notna().sum()); nE3 = int(geoE.notna().sum())
gL, kL3, hoaL3 = dong_nhat(geoL); gE, kE3, hoaE3 = dong_nhat(geoE)
print(f"L co geo: {nL3} tren {len(L)} bo gen (cong kiem: tu {N_GEO}) | E co geo: {nE3} tren {len(E)} "
      f"(trong {len(E) - nE3})")
if nL3 < N_GEO:
    qs3, v3_ = f"L chi co {nL3} bo gen co geo, duoi cong kiem {N_GEO}", KDG
elif gE is None:
    qs3 = (f"L {kL3} tren {nL3} = {tl(kL3, nL3):.1%} la {gL}; E khong co bo gen nao co geo nen "
           f"khong co gia tri dong nhat de so")
    v3_ = KDG
else:
    print(f"gia tri dong nhat cua L: {gL}, {kL3} tren {nL3} = {tl(kL3, nL3):.4f}"
          + (f" (HOA: {hoaL3})" if len(hoaL3) > 1 else ""))
    print(f"gia tri dong nhat cua E: {gE}, {kE3} tren {nE3} = {tl(kE3, nE3):.4f}"
          + (f" (HOA: {hoaE3})" if len(hoaE3) > 1 else ""))
    qs3 = (f"L {kL3} tren {nL3} = {tl(kL3, nL3):.1%} la {gL}; gia tri dong nhat cua E la {gE} "
           f"({kE3} tren {nE3} bo gen E co geo, {len(E) - nE3} bo gen E trong geo)")
    v3_ = DAT if (tu(kL3, nL3, PCT_CUNG) and gL != gE) else TRUOT
v3 = cham("AQ3", "trong cac bo gen cua L co geo, tu 80 phan tram cung mot gia tri, va gia tri ay khac "
          "gia tri dong nhat cua E (chi cham neu L co tu 30 bo gen co geo)", qs3, v3_)

# ---------------------------------------------------------------- AQ4
print("\n" + "=" * 30, "AQ4 kieu MLST cua L so voi E")
mL = meta.mlst.reindex(L); mE = meta.mlst.reindex(E)
nL4 = int(mL.notna().sum()); nE4 = int(mE.notna().sum())
ML = pd.DataFrame(dict(L=mL.fillna(TRONG).value_counts(), E=mE.fillna(TRONG).value_counts())) \
    .fillna(0).astype(int).sort_values(["L", "E"], ascending=False)
ML.index.name = "mlst"
ML["p_L_co_mlst"] = (ML.L / max(nL4, 1)).where(ML.index != TRONG).round(4)
ML["p_E_co_mlst"] = (ML.E / max(nE4, 1)).where(ML.index != TRONG).round(4)
ML.to_csv(OUT / "aq_4_mlst.csv")
print(ML.to_string())
tL, kL4, hoaL4 = dong_nhat(mL); tE, kE4, hoaE4 = dong_nhat(mE)
print(f"L co mlst: {nL4} tren {len(L)} | E co mlst: {nE4} tren {len(E)}")
print(f"kieu dong nhat cua L: {tL}, {kL4} tren {nL4} = {tl(kL4, nL4):.4f}"
      + (f" (HOA: {hoaL4})" if len(hoaL4) > 1 else ""))
print(f"kieu dong nhat cua E: {tE}, {kE4} tren {nE4} = {tl(kE4, nE4):.4f}"
      + (f" (HOA: {hoaE4})" if len(hoaE4) > 1 else ""))
if tL is None or tE is None or len(hoaL4) > 1 or len(hoaE4) > 1:
    v4_ = KDG
else:
    v4_ = DAT if tL == tE else TRUOT
v4 = cham("AQ4", "kieu MLST dong nhat cua L trung kieu dong nhat cua E",
          f"L {tL} ({kL4} tren {nL4}) so voi E {tE} ({kE4} tren {nE4})", v4_)

# ---------------------------------------------------------------- AQ5
print("\n" + "=" * 30, "AQ5 L co ngheo gene AMR toan dien khong")
hL = n_ho.reindex(L); hE = n_ho.reindex(E)
SH = pd.DataFrame(dict(L=hL.value_counts(), E=hE.value_counts())).fillna(0).astype(int).sort_index()
SH.index.name = "so_ho_gene"
SH["p_L"] = (SH.L / len(L)).round(4); SH["p_E"] = (SH.E / len(E)).round(4)
SH.to_csv(OUT / "aq_5_so_ho.csv")
print("so bo gen theo so ho gene AMR mang (30 cot):")
print(SH.to_string())
HO = pd.DataFrame(dict(L=X.loc[L].sum(), E=X.loc[E].sum())).astype(int)
HO.index.name = "ho"
HO["p_L"] = (HO.L / len(L)).round(4); HO["p_E"] = (HO.E / len(E)).round(4)
HO.to_csv(OUT / "aq_5_ho_gene.csv")
print("\ntung ho gene (chi in ho co mat o it nhat mot nhom):")
print(HO[(HO.L + HO.E) > 0].sort_values("E", ascending=False).to_string())
zL = int((hL == 0).sum()); zE = int((hE == 0).sum())
lo, hi = K.wilson(zL, len(L)); lo2, hi2 = K.wilson(zE, len(E))
print(f"\nmang 0 ho gene: L {zL} tren {len(L)} = {tl(zL, len(L)):.4f} [{lo:.4f}; {hi:.4f}] | "
      f"E {zE} tren {len(E)} = {tl(zE, len(E)):.4f} [{lo2:.4f}; {hi2:.4f}]")
ok5 = tu(zL, len(L), PCT_0HO_L) and khong_qua(zE, len(E), PCT_0HO_E)
v5 = cham("AQ5", "tu 80 phan tram bo gen cua L mang 0 ho gene, trong khi o E khong qua 35 phan tram",
          f"L {zL} tren {len(L)} = {tl(zL, len(L)):.1%}; E {zE} tren {len(E)} = {tl(zE, len(E)):.1%}",
          DAT if ok5 else TRUOT)

# ---------------------------------------------------------------- AQ6
print("\n" + "=" * 30, "AQ6 tren L, luat va nhan co trung nhau o tetracycline khong")
rows = []
for ten, ids in (("L", L), ("E", E)):
    y = Y.TET.reindex(ids).dropna()
    yb = y.to_numpy() > 0
    r = K.rule_pred(X.loc[y.index], cat_sua, "TET")
    rows.append(dict(nhom=ten, bo_gen=len(ids), o_co_nhan=len(y), khang=int(yb.sum()),
                     luat_goi_khang=int(r.sum()), TP=int((yb & r).sum()), FN=int((yb & ~r).sum()),
                     FP=int((~yb & r).sum()), TN=int((~yb & ~r).sum()), trung=int((yb == r).sum())))
A6 = pd.DataFrame(rows)
A6["p_trung"] = (A6.trung / A6.o_co_nhan).round(4)
A6["p_khang"] = (A6.khang / A6.o_co_nhan).round(4)
A6.to_csv(OUT / "aq_6_tet.csv", index=False)
print(A6.to_string(index=False))
a6 = A6.iloc[0]
lo, hi = K.wilson(int(a6.trung), int(a6.o_co_nhan))
print(f"L: luat va nhan trung nhau {int(a6.trung)} tren {int(a6.o_co_nhan)} o = "
      f"{tl(a6.trung, a6.o_co_nhan):.4f} [{lo:.4f}; {hi:.4f}]; lech: bo sot {int(a6.FN)}, bao nham {int(a6.FP)}")
lech = G[(G.nhom == "L") & G.nhan_TET.notna() & (G.nhan_TET != G.luat_TET)]
if len(lech):
    print("cac o lech tren L:")
    print(lech[["nam", "chu_ky", "source", "n_ho", "ho", "nhan_TET", "luat_TET"]].to_string())
v6 = cham("AQ6", "tren L, luat va nhan trung nhau o tetracycline tu 98 phan tram so o",
          f"{int(a6.trung)} tren {int(a6.o_co_nhan)} o = {tl(a6.trung, a6.o_co_nhan):.1%} "
          f"(khang {int(a6.khang)}, luat goi khang {int(a6.luat_goi_khang)})",
          (DAT if tu(int(a6.trung), int(a6.o_co_nhan), PCT_TRUNG) else TRUOT) if a6.o_co_nhan else KDG)

# ---------------------------------------------------------------- AQ7
print("\n" + "=" * 30, "AQ7 sau serovar con lai cua dot AG co nam don le nao mang chu ky rieng khong")
chon = []
for s_ in sorted(sv.dropna().unique()):          # chep cach chon serovar cua part_ag.py
    ix = sv.index[((sv == s_) & nam.notna()).to_numpy()]
    if len(ix) < 2 * N_MIN_NUA:
        continue
    md = float(np.median(nam[ix]))
    n_s = int((nam[ix] <= md).sum()); n_m = int((nam[ix] > md).sum())
    if min(n_s, n_m) >= N_MIN_NUA:
        chon.append(dict(serovar=s_, moc=md, n_som=n_s, n_muon=n_m))
S = pd.DataFrame(chon)
ag = pd.read_csv(OUT / "ag_serovars.csv")
khop_ag = (S.serovar.tolist() == ag.serovar.tolist() and S.moc.tolist() == ag.moc.tolist()
           and S.n_som.tolist() == ag.n_som.tolist() and S.n_muon.tolist() == ag.n_muon.tolist())
print(f"bay serovar cua dot AG, chon lai bang dung luat cua part_ag.py: {S.serovar.tolist()} -> "
      f"{'khop' if khop_ag else 'LECH'} voi ag_serovars.csv")
SAU = [s_ for s_ in S.serovar if s_ != "Anatum"]
PHU = pd.DataFrame([dict(serovar=s_, bo_gen=int((sv == s_).sum()),
                         co_nam=int(((sv == s_) & nam.notna()).sum()),
                         co_ban_ghi_lab_tet=int(((sv == s_) & cl).sum()),
                         ghi_nhieu=int(((sv == s_) & (T.chu_ky == NHIEU)).sum()))
                    for s_ in SAU])
PHU.to_csv(OUT / "aq_7_do_phu.csv", index=False)
print("sau serovar con lai va do phu cua ban ghi lab tetracycline:")
print(PHU.to_string(index=False))


def bang_nam(s_):
    """Moi nam don le cua mot serovar: phan cua nam ay, chu ky dong nhat, phan o cac nam khac."""
    ix = sv.index[(sv == s_).to_numpy()]
    yr = nam.reindex(ix)
    out = []
    for y in sorted(yr.dropna().unique()):
        a = ix[(yr == y).to_numpy()]
        b = ix[(yr.notna() & (yr != y)).to_numpy()]
        r = so_chu_ky(a, b)
        r2 = so_chu_ky(a, b, nhieu_la_gia_tri=False)
        d = dict(serovar=s_, nam=int(y), n_nam=len(a), n_serovar=len(ix),
                 n_co_nam=int(yr.notna().sum()), n_nam_co_lab=r["n_a_lab"],
                 chu_ky=r["chu_ky"] if r["chu_ky"] is not None else KHONG, n_hoa=r["n_hoa"],
                 k_nam=r["k_a"], k_khac=r["k_b"], n_khac=r["n_b"], n_khac_co_lab=r["n_b_lab"])
        d["nam_lon"] = tu(d["n_nam"], d["n_serovar"], PCT_NAM)
        d["nam_lon_mau_co_nam"] = tu(d["n_nam"], d["n_co_nam"], PCT_NAM)
        # sat chu: ca hai mau so la moi bo gen cua nam ay / cua cac nam khac
        d["rieng"] = tu(r["k_a"], r["n_a"], PCT_CUNG) and duoi(r["k_b"], r["n_b"], PCT_KHAC)
        # nhu AQ1: mau so cua nam ay chi gom bo gen co ban ghi lab
        d["rieng_nhu_AQ1"] = tu(r["k_a"], r["n_a_lab"], PCT_CUNG) and duoi(r["k_b"], r["n_b"], PCT_KHAC)
        # ca hai mau so chi gom bo gen co ban ghi lab
        d["rieng_co_lab"] = tu(r["k_a"], r["n_a_lab"], PCT_CUNG) and duoi(r["k_b"], r["n_b_lab"], PCT_KHAC)
        # khong cho 'nhieu' lam chu ky chung (mau so nhu AQ1)
        d["rieng_bo_nhieu"] = tu(r2["k_a"], r2["n_a_lab"], PCT_CUNG) and duoi(r2["k_b"], r2["n_b"], PCT_KHAC)
        d["chu_ky_bo_nhieu"] = r2["chu_ky"] if r2["chu_ky"] is not None else KHONG
        out.append(d)
    o = pd.DataFrame(out)
    o["p_nam"] = (o.n_nam / o.n_serovar).round(4)
    o["p_nam_mau_co_nam"] = (o.n_nam / o.n_co_nam).round(4)
    o["p_cung"] = (o.k_nam / o.n_nam).round(4)
    o["p_cung_co_lab"] = (o.k_nam / o.n_nam_co_lab.where(o.n_nam_co_lab > 0)).round(4)
    o["p_khac"] = (o.k_khac / o.n_khac.where(o.n_khac > 0)).round(4)
    o["p_khac_co_lab"] = (o.k_khac / o.n_khac_co_lab.where(o.n_khac_co_lab > 0)).round(4)
    return o


B7 = pd.concat([bang_nam(s_) for s_ in SAU + ["Anatum"]], ignore_index=True)
B7["trong_AQ7"] = B7.serovar != "Anatum"
B7.to_csv(OUT / "aq_7_nam_chu_ky.csv", index=False)
Q = B7[B7.trong_AQ7]
COLS7 = ["serovar", "nam", "n_nam", "n_serovar", "p_nam", "n_nam_co_lab", "chu_ky", "k_nam",
         "p_cung", "p_cung_co_lab", "k_khac", "n_khac", "p_khac", "nam_lon", "rieng"]
print("\nba nam dong nhat cua moi serovar (p_nam chia cho moi bo gen cua serovar; p_cung chia cho moi "
      "bo gen cua nam ay, p_cung_co_lab chi cho bo gen co ban ghi lab; p_khac chia cho moi bo gen cua "
      "cac nam khac):")
top3 = Q.sort_values(["serovar", "n_nam"], ascending=[True, False]).groupby("serovar").head(3)
print(top3[COLS7].to_string(index=False))
lon = Q[Q.nam_lon]
print(f"\nnam don le chiem tu {PCT_NAM} phan tram so bo gen cua serovar: {len(lon)} cap (serovar, nam)")
if len(lon):
    print(lon[COLS7 + ["rieng_nhu_AQ1", "rieng_co_lab", "rieng_bo_nhieu"]].to_string(index=False))
dn = Q.sort_values("n_nam", ascending=False).groupby("serovar").head(1).sort_values("serovar")
print("nam dong nhat cua tung serovar: "
      + "; ".join(f"{r_.serovar} {r_.nam} ({r_.n_nam} tren {r_.n_serovar} = {r_.p_nam:.1%}; chia cho "
                  f"{r_.n_co_nam} bo gen co nam = {r_.p_nam_mau_co_nam:.1%})" for r_ in dn.itertuples()))
vp = Q[Q.nam_lon & Q.rieng]
vp_ds = [f"{r_.serovar} {r_.nam}" for r_ in vp.itertuples()]
print("cach doc khac (so cap vi pham): "
      + "; ".join(f"{ten} -> {int((Q[cn] & Q[cr]).sum())}" for ten, cn, cr in (
          ("mau so cua nam ay chi gom bo gen co ban ghi lab, nhu AQ1", "nam_lon", "rieng_nhu_AQ1"),
          ("ca hai mau so chi gom bo gen co ban ghi lab", "nam_lon", "rieng_co_lab"),
          ("khong cho 'nhieu' lam chu ky chung", "nam_lon", "rieng_bo_nhieu"),
          ("phan cua nam chia cho bo gen co nam", "nam_lon_mau_co_nam", "rieng"),
          ("phan cua nam chia cho bo gen co nam, mau so chu ky nhu AQ1", "nam_lon_mau_co_nam",
           "rieng_nhu_AQ1"))))
moi_khac = Q[(Q.nam_lon | Q.nam_lon_mau_co_nam)
             & (Q.rieng | Q.rieng_nhu_AQ1 | Q.rieng_co_lab | Q.rieng_bo_nhieu)]
if len(moi_khac) != len(vp):
    print("  LUU Y: co cach doc khac cho ket qua khac cach doc sat chu, cac cap ay:")
    print(moi_khac[COLS7 + ["nam_lon_mau_co_nam", "rieng_nhu_AQ1", "rieng_co_lab",
                            "rieng_bo_nhieu"]].to_string(index=False))
v7 = cham("AQ7", "trong sau serovar con lai cua dot AG, khong serovar nao co mot nam don le chiem tu "
          "30 phan tram so bo gen va mang mot chu ky nguon rieng (tu 80 phan tram bo gen cua nam ay "
          "cung chu ky, chu ky ay duoi 20 phan tram o cac nam khac)",
          f"{len(lon)} cap (serovar, nam) chiem tu 30 phan tram (nam lon nhat: {dn.sort_values('p_nam').iloc[-1].serovar} "
          f"{dn.sort_values('p_nam').iloc[-1].nam}, {dn.p_nam.max():.1%}); {len(vp)} cap vua chiem tu 30 phan "
          f"tram vua mang chu ky rieng{' ' + str(vp_ds) if vp_ds else ''}", DAT if not len(vp) else TRUOT)
ref = B7[(B7.serovar == "Anatum") & (B7.nam == 2016)]
print("de so, cung phep ay tren Anatum nam 2016 (khong thuoc AQ7; 'cac nam khac' o day gom ca tu 2017):")
print(ref[COLS7 + ["rieng_nhu_AQ1"]].to_string(index=False))

# ---------------------------------------------------------------- luat doc ket qua
print("\n" + "=" * 30, "bang cham va luat doc ket qua (chot truoc)")
D = pd.DataFrame(KQ)
D.to_csv(OUT / "aq_du_doan.csv", index=False)
for r_ in D.itertuples():
    print(f"  {r_.du_doan}: {r_.ket_qua}  | {r_.quan_sat}")
print(f"dat {int((D.ket_qua == DAT).sum())} | truot {int((D.ket_qua == TRUOT).sum())} | "
      f"khong danh gia duoc {int((D.ket_qua == KDG).sum())} | tren {len(D)} du doan")
if v1 == DAT:
    print("luat doc: AQ1 dat -> muc phat 0,2109 cua dot AG phai goi lai la KHAC NGUON NOP, khong phai khac "
          "thoi ky; phai sua cau chu o deck 61 va ban tom tat; dieu treo so 2 doi thanh ten nguon cu the.")
elif v1 == TRUOT and v4 == DAT:
    print("luat doc: AQ1 truot va AQ4 dat -> cung dong, nhieu nguon, van la dich theo thoi gian; dieu "
          "treo so 2 giu nguyen.")
else:
    print(f"luat doc: AQ1 {v1}, AQ4 {v4} -> ban chot truoc khong co dong nao cho to hop nay.")
if v6 == TRUOT:
    print("luat doc: AQ6 truot -> nhan cua lo ay co van de, la chuyen khac han, phai mo rieng.")
else:
    print(f"luat doc: AQ6 {v6} -> dong 'nhan cua lo ay co van de' khong kich hoat.")
print("khong duoc noi: chu ky nguon suy tu bon cot metadata, khong phai ten nguoi nop, hai nguon khac "
      "nhau co the trung chu ky; geo trong o hon nua cohort, khong suy tu cho trong; luat tra gene "
      f"khong bi anh huong (bo sot {FN_SOM} tren {R_SOM} o khang tetracycline cua nua som).")
print("ghi chu: PREREGISTRATION_AQ.md khong co muc 'Phai bao du ket qua the nao'. Hai thu ma muc dinh "
      "nghia bao phai bao (so dem Anatum de ngoai; cot source) nam o hai phan dau cua tep nay.")

# ================================================================ HAU NGHIEM
print("\n" + "#" * 100)
print("# HAU NGHIEM: moi thu duoi dong nay la tham do sau khi da thay ket qua, khong co du doan chot truoc")
print("#" * 100)

print("\n" + "=" * 30, "HN1 chu ky cua Anatum theo tung nam")
H1 = pd.crosstab(G.nam.map(ten_nam), G.chu_ky)
H1 = H1[H1.sum().sort_values(ascending=False).index]
H1.to_csv(OUT / "aq_hn1_chu_ky_theo_nam.csv")
MA = {c: f"c{i}" for i, c in enumerate(H1.columns)}
for c, m in MA.items():
    print(f"  cot {m} = [{c}]")
print(H1.rename(columns=MA).to_string())

print("\n" + "=" * 30, "HN2 cac bo gen ghi 'nhieu' gom nhung bo bon nao (Anatum)")
H2 = (G[G.chu_ky == NHIEU].groupby(["cac_bo_bon", "source", "nhom"]).size()
      .unstack("nhom", fill_value=0))
H2.to_csv(OUT / "aq_hn2_nhieu.csv")
print(H2.to_string())

print("\n" + "=" * 30, "HN3 khang tetracycline theo chu ky va nhom (Anatum): di theo nguon hay theo nam")
g3 = G[G.nhan_TET.notna() & G.nhom.isin(["L", "E"])]
H3 = g3.groupby(["nhom", "chu_ky"]).agg(o=("nhan_TET", "size"), khang=("nhan_TET", "sum"),
                                        mang_tet=("luat_TET", "sum"),
                                        khong_ho_nao=("n_ho", lambda v: int((v == 0).sum())))
H3["khang"] = H3.khang.astype(int)
H3["p_khang"] = (H3.khang / H3.o).round(4)
H3.to_csv(OUT / "aq_hn3_tet_theo_chu_ky.csv")
print(H3.to_string())
g3a = G[G.nhan_TET.notna()].copy()
g3a["nam_"] = g3a.nam.map(ten_nam)
kn = g3a.groupby(["chu_ky", "nam_"]).nhan_TET.agg(["sum", "size"])
kn["rn"] = kn["sum"].astype(int).astype(str) + "/" + kn["size"].astype(str)
H3c = kn.rn.unstack("nam_").fillna(".")
H3c.loc["moi chu ky"] = [f"{int(g3a.nhan_TET[g3a.nam_ == c].sum())}/{int((g3a.nam_ == c).sum())}"
                         for c in H3c.columns]
H3c.to_csv(OUT / "aq_hn3_tet_theo_chu_ky_va_nam.csv")
print("\nso o khang tetracycline / so o co nhan, theo chu ky (ma cot cua HN1) va nam:")
print(H3c.rename(index=MA).to_string())
g3E = g3[g3.nhom == "E"]
R_E = int(g3E.nhan_TET.sum())
loE = (g3E.groupby(["nam", "chu_ky"]).agg(o=("nhan_TET", "size"), khang=("nhan_TET", "sum")).reset_index())
loE = loE[loE.o >= 20].sort_values("o", ascending=False)
print(f"\ncac lo (nam, chu ky) tu 20 bo gen ben trong E, va phan cua chung trong {R_E} o khang "
      f"tetracycline cua E:")
for r_ in loE.itertuples():
    print(f"  nam {int(r_.nam)}, [{r_.chu_ky}]: {int(r_.khang)} khang tren {r_.o} o = {r_.khang / r_.o:.1%}")
k_lo, n_lo = int(loE.khang.sum()), int(loE.o.sum())
print(f"  cong: {k_lo} tren {R_E} o khang cua E ({tl(k_lo, R_E):.1%}) nam trong {n_lo} tren {len(g3E)} bo "
      f"gen; phan con lai cua E: {R_E - k_lo} khang tren {len(g3E) - n_lo} o = "
      f"{tl(R_E - k_lo, len(g3E) - n_lo):.1%}")

print("\n" + "=" * 30, "HN4 chu ky dong nhat cua L con xuat hien o dau trong ca cohort")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
rc = rc[rc.cohort == "external"].set_index("key").reindex(X.index)
samn = pd.to_numeric(rc.biosample_acc.where(rc.biosample_acc.str.startswith("SAMN", na=False))
                     .str.replace("SAMN", "", regex=False), errors="coerce")
co = T.index[(T.chu_ky == top1).to_numpy()]
H4 = pd.DataFrame(dict(serovar=sv.reindex(co), nam=nam.reindex(co).map(ten_nam)))
H4t = pd.crosstab(H4.serovar, H4.nam)
H4t["tong"] = H4t.sum(axis=1)
H4t["n_serovar"] = sv.value_counts().reindex(H4t.index)
print(f"[{top1}]: {len(co)} bo gen tren ca cohort, theo serovar va nam:")
print(H4t.to_string())
y4 = Y.TET.reindex(co)
t4 = pd.DataFrame(dict(serovar=sv.reindex(co), co_nhan=y4.notna().astype(int), khang=(y4 > 0).astype(int),
                       mang_tet=K.rule_pred(X.loc[co], cat_sua, "TET").astype(int),
                       khong_ho_nao=(n_ho.reindex(co) == 0).astype(int),
                       geo=meta.geo.reindex(co).fillna(TRONG), samn=samn.reindex(co)))
H4b = t4.groupby("serovar").agg(bo_gen=("khang", "size"), co_nhan_TET=("co_nhan", "sum"),
                                khang_TET=("khang", "sum"), mang_tet=("mang_tet", "sum"),
                                khong_ho_nao=("khong_ho_nao", "sum"),
                                geo=("geo", lambda v: "+".join(f"{k}:{n}" for k, n in v.value_counts().items())),
                                samn_nho_nhat=("samn", "min"), samn_lon_nhat=("samn", "max"))
for c in ("samn_nho_nhat", "samn_lon_nhat"):
    H4b[c] = H4b[c].map(lambda v: f"SAMN{int(v):08d}")
H4t.join(H4b.drop(columns="bo_gen")).to_csv(OUT / "aq_hn4_chu_ky_L_ca_cohort.csv")
print("\ncung cac bo gen ay: khang tetracycline, ho gene, geo, khoang so BioSample (bang chu giai 20/11):")
print(H4b.to_string())
# cac khoi so BioSample: cat chuoi so da xep o moi cho ho hon mot trieu
s_co = samn.reindex(co).dropna().sort_values()
khoi = np.r_[0, np.cumsum(np.diff(s_co.to_numpy()) > 1_000_000)]
rows = []
for b in np.unique(khoi):
    blk = s_co[khoi == b]
    lo_s, hi_s = int(blk.min()), int(blk.max())
    trong_k = samn.index[((samn >= lo_s) & (samn <= hi_s)).to_numpy()]
    con_lai = T.chu_ky.reindex(trong_k)[~trong_k.isin(co)]
    rows.append(dict(khoi=f"SAMN{lo_s:08d} toi SAMN{hi_s:08d}", mang_chu_ky=len(blk),
                     serovar=" ".join(f"{k}:{v}" for k, v in sv.reindex(blk.index).value_counts().items()),
                     bo_gen_cohort_trong_khoang=len(trong_k), khong_mang_chu_ky=len(con_lai),
                     chu_ky_cua_so_con_lai=" ; ".join(f"{k}: {v}" for k, v in con_lai.value_counts().items())))
H4k = pd.DataFrame(rows)
H4k.to_csv(OUT / "aq_hn4_khoi_biosample.csv", index=False)
print("\ncac khoi so BioSample cua nhung bo gen mang chu ky ay (cat o cho ho hon mot trieu so):")
print(H4k.to_string(index=False))
oce = meta.index[(meta.geo == "Oceania").to_numpy()]
print(f"geo = Oceania tren ca cohort: {len(oce)} bo gen; mang chu ky ay {int(pd.Index(oce).isin(co).sum())}; "
      f"nguoc lai, {len(co)} bo gen mang chu ky ay co geo: {meta.geo.reindex(co).fillna(TRONG).value_counts().to_dict()}")

print("\n" + "=" * 30, "HN5 noi voi muc D3 dem 06/12: ban ghi chloramphenicol do bang agar dilution")
chl = raw[(raw.antibiotic == "chloramphenicol") & (raw.evidence == "Laboratory Method")
          & (raw.laboratory_typing_method == "Agar dilution") & raw.genome_id.isin(ana)]
gch = pd.Index(chl.genome_id.unique())
print(f"Anatum: {len(chl)} ban ghi chloramphenicol agar dilution cua {len(gch)} bo gen; kieu hinh ghi: "
      f"{chl.resistant_phenotype.fillna(TRONG).value_counts().to_dict()}")
print(f"  thuoc L {int(gch.isin(L).sum())} | thuoc E {int(gch.isin(E).sum())} | de ngoai "
      f"{int((~gch.isin(L) & ~gch.isin(E)).sum())}; L co {len(L)} bo gen, trong do "
      f"{int(pd.Index(L).isin(gch).sum())} co ban ghi chloramphenicol agar dilution")
ag_all = raw[(raw.evidence == "Laboratory Method") & (raw.laboratory_typing_method == "Agar dilution")
             & raw.genome_id.isin(X.index)]
g_ag = pd.Index(ag_all.genome_id.unique())
H5 = pd.crosstab(sv.reindex(g_ag).rename("serovar"), nam.reindex(g_ag).map(ten_nam).rename("nam"))
H5["tong"] = H5.sum(axis=1)
H5.to_csv(OUT / "aq_hn5_agar_dilution.csv")
print("bo gen co it nhat mot ban ghi lab do bang agar dilution (moi thuoc), theo serovar va nam:")
print(H5.to_string())

print("\n" + "=" * 30, "HN6 nguon nhan va ban ghi lab tetracycline cua L (bang nguon nhan 06/12)")
src = K.CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                      numeric=False).reindex(X.index)
H6 = pd.crosstab(G.nhom, src.TET.reindex(ana).fillna("(khong nhan)").rename("nguon_nhan_TET"))
H6.to_csv(OUT / "aq_hn6_nguon_nhan.csv")
print(H6.to_string())
for ten, ids in (("L", L), ("E", E)):
    t_ = lab_tet[lab_tet.genome_id.isin(ids)]
    print(f"ban ghi lab tetracycline cua {ten} ({len(t_)} ban ghi): kieu hinh ghi "
          f"{t_.resistant_phenotype.fillna(TRONG).value_counts().to_dict()} | co gia tri do "
          f"{int(t_.measurement_value.notna().sum())} | khong co gia tri do {int(t_.measurement_value.isna().sum())}")

print("\n" + "=" * 30, "HN7 muoi thuoc, L so voi E: ti le khang va luat")
rows = []
for d in K.DRUGS:
    for ten, ids in (("L", L), ("E", E)):
        y = Y[d].reindex(ids).dropna()
        yb = y.to_numpy() > 0
        r = K.rule_pred(X.loc[y.index], cat_sua, d)
        rows.append(dict(thuoc=d, nhom=ten, o=len(y), khang=int(yb.sum()),
                         p_khang=round(float(yb.mean()), 4) if len(y) else np.nan,
                         luat_goi=int(r.sum()), FN=int((yb & ~r).sum()), FP=int((~yb & r).sum())))
H7 = pd.DataFrame(rows)
H7.to_csv(OUT / "aq_hn7_muoi_thuoc.csv", index=False)
print(H7.to_string(index=False))
h7L = H7[H7.nhom == "L"]
print(f"L: {int(h7L.o.sum())} o co nhan tren {int((h7L.o > 0).sum())} thuoc "
      f"({', '.join(h7L.thuoc[h7L.o > 0])}), khang {int(h7L.khang.sum())}; khong co nhan nao o "
      f"{', '.join(h7L.thuoc[h7L.o == 0])}")

print("\n" + "=" * 30, "HN8 bo cong 30 phan tram: nam nao (tu 20 bo gen) mang chu ky rieng, ca tam serovar")
B8 = pd.concat([bang_nam(s_) for s_ in sorted(sv.dropna().unique())], ignore_index=True)
B8["trong_dot_AG"] = B8.serovar.isin(S.serovar)
moc = S.set_index("serovar")
B8["n_nua_AG"] = [int(moc.at[r_.serovar, "n_som"] if r_.nam <= moc.at[r_.serovar, "moc"]
                      else moc.at[r_.serovar, "n_muon"]) if r_.serovar in moc.index else 0
                  for r_ in B8.itertuples()]
B8["p_trong_nua_AG"] = (B8.n_nam / B8.n_nua_AG.where(B8.n_nua_AG > 0)).round(4)
B8["nam_lon_trong_nua_AG"] = [tu(a_, b_, PCT_NAM) for a_, b_ in zip(B8.n_nam, B8.n_nua_AG)]
B8["cung_chu_ky_voi_L"] = B8.chu_ky == top1
B8.to_csv(OUT / "aq_hn8_moi_nam.csv", index=False)
h8 = B8[(B8.n_nam >= 20) & (B8.rieng | B8.rieng_nhu_AQ1)]
print(h8[["serovar", "nam", "n_nam", "n_serovar", "p_nam", "p_trong_nua_AG", "n_nam_co_lab", "chu_ky", "k_nam",
          "p_cung_co_lab", "k_khac", "n_khac", "p_khac", "rieng", "rieng_nhu_AQ1"]].to_string(index=False)
      if len(h8) else "  (khong nam nao)")
print(f"so nam tu 20 bo gen: {int((B8.n_nam >= 20).sum())}; mang chu ky rieng (sat chu) "
      f"{int(((B8.n_nam >= 20) & B8.rieng).sum())}; (mau so nhu AQ1) "
      f"{int(((B8.n_nam >= 20) & B8.rieng_nhu_AQ1).sum())}")
cung = h8[h8.cung_chu_ky_voi_L & (h8.serovar != "Anatum")]
print("nam mang chu ky rieng VA trung chu ky cua L, ngoai Anatum: "
      + ("; ".join(f"{r_.serovar} {r_.nam} ({r_.n_nam} bo gen = {r_.p_nam:.1%} cua serovar, "
                   f"{r_.p_trong_nua_AG:.1%} nua cua no o dot AG)" for r_ in cung.itertuples())
         if len(cung) else "khong co"))
print("(p_trong_nua_AG: phan cua nam ay trong nua som hoac nua muon cua serovar o dot AG; Kentucky "
      "khong thuoc dot AG)")
nua = B8[B8.serovar.isin(SAU) & B8.nam_lon_trong_nua_AG & B8.rieng]
print(f"neu doi mau so cua cong 30 phan tram tu 'so bo gen cua serovar' (cach doc sat chu, dung de cham AQ7) "
      f"sang 'so bo gen cua nua chua nam ay o dot AG' thi trong sau serovar co {len(nua)} cap vua vuot cong "
      f"vua mang chu ky rieng: "
      + ("; ".join(f"{r_.serovar} {r_.nam} ({r_.n_nam} tren {r_.n_nua_AG} = {r_.p_trong_nua_AG:.1%}, chu ky "
                   f"[{r_.chu_ky}])" for r_ in nua.itertuples()) if len(nua) else "khong co"))

print("\n" + "=" * 30, "HN9 MLST doc theo so ST (bo ten luoc do)")
st = meta.mlst.str.rsplit(".", n=1).str[-1]
H9 = pd.DataFrame(dict(L=st.reindex(L).fillna(TRONG).value_counts(),
                       E=st.reindex(E).fillna(TRONG).value_counts())).fillna(0).astype(int) \
    .sort_values(["L", "E"], ascending=False)
H9.index.name = "ST"
H9.to_csv(OUT / "aq_hn9_st.csv")
print(H9.to_string())
luoc_do = meta.mlst.map(lambda v: TRONG if pd.isna(v) else
                        (v.rsplit(".", 1)[0] if "." in v else "(chi co so ST)"))
print("cot mlst ghi theo ba kieu (ten luoc do truoc so ST); so bo gen Anatum theo kieu ghi va nhom:")
print(pd.crosstab(luoc_do.reindex(ana).rename("kieu_ghi_mlst"), nhom.rename("nhom"))
      .reindex(columns=NHOM, fill_value=0).to_string())

print("\n" + "=" * 30, "HN10 L co duoc chu giai that khong, va so BioSample cua L")
rows = []
for ten, ids in (("L", L), ("E", E)):
    r_ = rc.reindex(ids); s_ = samn.reindex(ids)
    gt = r_.AMR_genotypes.fillna(TRONG).str.strip('"')
    rows.append(dict(nhom=ten, bo_gen=len(ids), co_dong_chu_giai=int(r_.target_acc.notna().sum()),
                     chi_mdsA_mdsB=int((gt == "mdsA,mdsB").sum()),
                     amrfinder=" ".join(f"{k}:{v}" for k, v in r_.amrfinder_version.value_counts().items()),
                     kieu_chay=" ".join(f"{k}:{v}" for k, v in r_.amrfinder_analysis_type.value_counts().items()),
                     samn_nho_nhat=f"SAMN{int(s_.min()):08d}", samn_lon_nhat=f"SAMN{int(s_.max()):08d}",
                     tien_to_ma_bo_gen=" ".join(f"{k}:{v}" for k, v in
                                                pd.Series(ids.str.split(".").str[0]).value_counts().items())))
H10 = pd.DataFrame(rows)
H10.to_csv(OUT / "aq_hn10_chu_giai_va_biosample.csv", index=False)
print(H10.to_string(index=False))
print("chuoi AMR_genotypes tho cua L (AMRFinderPlus cua NCBI, bang chu giai thong nhat 20/11):",
      rc.reindex(L).AMR_genotypes.fillna(TRONG).str.strip('"').value_counts().to_dict())
