"""MO TA HAU NGHIEM: 16 bo gen bi bo sot ma trong gene co phai mot dong khong?

KHAI TRUOC, va vi sao day KHONG phai phep thu: console cua dot AH2 (dem thu tam,
results/gr1_catalog_20261208/part_ah2_console.txt) DA IN nhan cum k150 va k300 cua tung bo gen trong S20, va em da doc
bang ay hom nay (13/12/2026 gio that) truoc khi viet tep nay. Nhin bang ay thay ngay phan lon chung cung mot nhan.
Nen moi du doan ve "chung co dong nhau khong" deu da nua mu, va em khong dat du doan nao. Cai CHUA ai tinh, va la cai
tep nay tinh, la MAU SO: cum ay to bao nhieu trong cohort, va 12 tren 20 co hon co hoi khong.

Y nghia: neu cac bo gen bat thuong la MOT dong, thi chung co the la mot nhanh sinh hoc rieng (co che chua biet trong
mot dong), chu khong phai ket qua cua mot buoc xu ly. Neu chung trai khap cac dong, thi thu chung chia se la lo va
thoi ky, khong phai to tien.

  C:\\Python313\\python.exe -P code/gr1_era/part_ha_hau_nghiem.py > results/dong_cua_16_20270122/part_ha_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/dong_cua_16_20270122"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
LAN = 200_000
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU")
print("Khai: nhan cum k150/k300 cua tung bo gen da duoc in o part_ah2_console.txt (dem 8) va em da doc truoc khi viet tep nay.\n")

X, Y, s, nodet = K.load_internal()
F = pd.read_csv(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv").set_index("genome_id")
cum = F.reindex(X.index)[["cluster_L150", "cluster_L300"]]
print(f"bo gen noi bo: {len(X)} | co nhan cum: {int(cum.cluster_L150.notna().sum())}")

so_ho = X.to_numpy().sum(axis=1)
khang = np.zeros(len(X), bool)
for d in THUOC:
    khang |= (Y[d].to_numpy() == 1.0)
Z16 = X.index[(so_ho == 0) & khang]
print(f"Z16 (khang it nhat mot thuoc chinh va 0 ho gene): {len(Z16)} bo gen")
nam = s["year"].reindex(X.index)
som = nam.isin([2015, 2016])
print(f"trong do thuoc 2015 hoac 2016: {int(som.reindex(Z16).sum())}")


def do_mot(ten_cot, tap, ten_tap, nen_mask, ten_nen, rng):
    c = cum[ten_cot]
    nhan = c.reindex(tap).dropna().astype(int)
    if not len(nhan):
        print("  khong co nhan"); return
    vc = nhan.value_counts()
    lon_nhat = int(vc.iloc[0]); so_cum = int(nhan.nunique())
    co_nhan_nen = c[nen_mask].dropna().astype(int)
    kich_thuoc = co_nhan_nen.value_counts()
    print(f"\n--- {ten_cot} | {ten_tap} ({len(nhan)} bo gen co nhan) | nen: {ten_nen} ({len(co_nhan_nen)} bo gen)")
    print(f"  so cum rieng biet: {so_cum} | cum lon nhat chua: {lon_nhat} bo gen (cum {int(vc.index[0])})")
    print("  phan bo:", dict(vc.head(6)))
    print(f"  cum {int(vc.index[0])} trong nen: {int(kich_thuoc.get(vc.index[0], 0))} tren {len(co_nhan_nen)} "
          f"({100.0 * kich_thuoc.get(vc.index[0], 0) / max(len(co_nhan_nen), 1):.1f} phan tram)")
    # hoan vi: rut cung so bo gen tu nen, dem cum lon nhat va so cum rieng biet
    arr = co_nhan_nen.to_numpy()
    n = len(nhan)
    bang_lon = 0; bang_it = 0
    for _ in range(LAN):
        lay = rng.choice(arr, size=n, replace=False)
        u, ct = np.unique(lay, return_counts=True)
        if ct.max() >= lon_nhat:
            bang_lon += 1
        if len(u) <= so_cum:
            bang_it += 1
    print(f"  hoan vi {LAN} lan tu nen: p(cum lon nhat tu {lon_nhat} tro len) = {bang_lon / LAN:.5f} | "
          f"p(so cum tu {so_cum} tro xuong) = {bang_it / LAN:.5f}")


rng = np.random.default_rng(20270122)
co_nhan = cum.cluster_L150.notna().to_numpy()
for cot in ("cluster_L150", "cluster_L300"):
    do_mot(cot, Z16, "Z16", pd.Series(co_nhan, index=X.index), "ca cohort", rng)
    do_mot(cot, Z16, "Z16", (som.fillna(False) & co_nhan), "chi bo gen 2015 va 2016", rng)
    do_mot(cot, Z16, "Z16", (som.fillna(False) & khang & co_nhan), "bo gen 2015 va 2016 co nhan khang", rng)

# bang de luu
B = pd.DataFrame(dict(bo_gen=Z16, nam=nam.reindex(Z16).values,
                      k150=cum.cluster_L150.reindex(Z16).values, k300=cum.cluster_L300.reindex(Z16).values))
B.to_csv(OUT / "ha_z16_cum.csv", index=False)
print("\nbang Z16:")
print(B.to_string(index=False))
print("\nxong")

# ---- Phan quyet dinh: neu cum 90 mang mot co che chua biet thi ti le "khang ma trong gene" cua no phai cao o CA HAI
# thoi ky. Neu chi cao o 2015 va 2016 thi do la chuyen cua lo, khong phai cua dong.
print("\n=== Ti le 'co nhan khang ma 0 ho gene' theo cum va theo thoi ky (hau nghiem)")
rows = []
for cot, cum_lon in (("cluster_L150", 90), ("cluster_L300", 174)):
    c = cum[cot]
    for ten, mask in (("cum lon", c == cum_lon), ("cum khac", (c != cum_lon) & c.notna())):
        for ky, m_ky in (("2015-2016", som.fillna(False)), ("2017-2022", ~som.fillna(False))):
            m = mask.to_numpy() & m_ky.to_numpy() & khang
            n = int(m.sum())
            k = int((m & (so_ho == 0)).sum())
            rows.append(dict(muc=cot, nhom=ten, thoi_ky=ky, khang=n, trong_gene=k,
                             ti_le=round(k / n, 4) if n else float("nan")))
T = pd.DataFrame(rows)
print(T.to_string(index=False))
T.to_csv(OUT / "ha_cum_theo_thoi_ky.csv", index=False)
for cot in ("cluster_L150", "cluster_L300"):
    t = T[T.muc == cot].set_index(["nhom", "thoi_ky"])
    try:
        a = t.loc[("cum lon", "2015-2016")]; b = t.loc[("cum lon", "2017-2022")]
        print(f"\n{cot}: trong cum lon, thoi ky som {int(a.trong_gene)}/{int(a.khang)} so voi thoi ky muon "
              f"{int(b.trong_gene)}/{int(b.khang)}")
        c_ = t.loc[("cum khac", "2015-2016")]; d_ = t.loc[("cum khac", "2017-2022")]
        print(f"{cot}: ngoai cum lon, thoi ky som {int(c_.trong_gene)}/{int(c_.khang)} so voi thoi ky muon "
              f"{int(d_.trong_gene)}/{int(d_.khang)}")
    except KeyError:
        pass
print("\nxong phan thoi ky")

# ---- Fisher mot phia cho hai hieu ung, tu viet (khong dung thu vien)
from math import comb  # noqa: E402


def fisher_mot_phia(a, b, c, d):
    n = a + b + c + d; r1 = a + b; c1 = a + c
    tong = 0.0
    for k in range(max(0, c1 - (n - r1)), min(r1, c1) + 1):
        p = comb(r1, k) * comb(n - r1, c1 - k) / comb(n, c1)
        if k >= a:
            tong += p
    return tong


print("\n=== Hai hieu ung, moi cai mot phep Fisher mot phia (hau nghiem)")
for cot, cum_lon in (("cluster_L150", 90), ("cluster_L300", 174)):
    t = pd.read_csv(OUT / "ha_cum_theo_thoi_ky.csv")
    t = t[t.muc == cot].set_index(["nhom", "thoi_ky"])
    a1 = int(t.loc[("cum lon", "2015-2016")].trong_gene); n1 = int(t.loc[("cum lon", "2015-2016")].khang)
    a2 = int(t.loc[("cum khac", "2015-2016")].trong_gene); n2 = int(t.loc[("cum khac", "2015-2016")].khang)
    a3 = int(t.loc[("cum lon", "2017-2022")].trong_gene); n3 = int(t.loc[("cum lon", "2017-2022")].khang)
    print(f"\n{cot}, cum {cum_lon}:")
    print(f"  hieu ung DONG (chi trong 2015-2016): {a1}/{n1} so voi {a2}/{n2} ngoai cum | "
          f"p mot phia {fisher_mot_phia(a1, n1 - a1, a2, n2 - a2):.6f}")
    print(f"  hieu ung THOI KY (chi trong cum {cum_lon}): {a1}/{n1} so voi {a3}/{n3} o thoi ky muon | "
          f"p mot phia {fisher_mot_phia(a1, n1 - a1, a3, n3 - a3):.6f}")
print("\nxong phan Fisher")

# ---- Cum 90 la dong nao: giau hay ngheo nhan khang
print("\n=== Cum 90 giau hay ngheo nhan khang (hau nghiem)")
for cot, cl in (("cluster_L150", 90), ("cluster_L300", 174)):
    m = (cum[cot] == cl).to_numpy()
    for ten, sel in (("ca cohort", np.ones(len(X), bool)), ("2015-2016", som.fillna(False).to_numpy())):
        a = int((m & sel & khang).sum()); n = int((m & sel).sum())
        b = int((~m & sel & khang).sum()); n2 = int((~m & sel).sum())
        g = int((m & sel & (so_ho > 0)).sum()); g2 = int((~m & sel & (so_ho > 0)).sum())
        print(f"  {cot} cum {cl} | {ten}: trong cum nhan khang {a}/{n} ({100*a/max(n,1):.1f}%) | "
              f"ngoai {b}/{n2} ({100*b/max(n2,1):.1f}%) | mang gene trong cum {g}/{n} ({100*g/max(n,1):.1f}%) "
              f"ngoai {g2}/{n2} ({100*g2/max(n2,1):.1f}%)")
print("\nxong phan dong")

# ---- Doi chieu o cohort NGOAI: 13 bo gen khang ma trong gene co dồn vao dong khang khong
# Noi bo chi mot serovar nen "mot dong" de thay. Ngoai co tam serovar, nen cau hoi dung la: trong CHINH serovar cua no,
# ST cua bo gen ay co phai ST ma khang hay nam khong. Neu khong, do la bang chung nguoc voi "mot nhanh mang co che an".
print("\n=== Doi chieu cohort ngoai: ST cua bo gen khang ma trong gene (hau nghiem)")
Xe, Ye, sve = K.load_external()
khang_e = np.zeros(len(Xe), bool)
for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
    khang_e |= (Ye[d].to_numpy() == 1.0)
Ze = Xe.index[(Xe.to_numpy().sum(axis=1) == 0) & khang_e]
M = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")


def _st(x):
    if not isinstance(x, str) or not x:
        return None
    t = x.rsplit(".", 1)[-1]
    return t if t.isdigit() else None


M["st"] = M.mlst.map(_st)
allm = M.reindex(Xe.index)
sub = allm.reindex(Ze)
print(f"bo gen ngoai khang ma 0 ho gene: {len(Ze)} | co ST: {int(sub.st.notna().sum())} | "
      f"so serovar: {sub.serovar.nunique()} | so ST rieng: {sub.st.nunique()}")
rows = []
for g, r in sub.dropna(subset=["st"]).iterrows():
    same = allm[(allm.serovar == r.serovar) & khang_e]
    n = len(same); k = int((same.st == r.st).sum())
    rows.append(dict(bo_gen=g, serovar=r.serovar, st=r.st, cung_st_va_khang=k, khang_cung_serovar=n,
                     ti_le=round(k / n, 4) if n else float("nan")))
E = pd.DataFrame(rows).sort_values("ti_le")
E.to_csv(OUT / "ha_ngoai_st.csv", index=False)
print(E.to_string(index=False))
print(f"\n  trung vi ti le: {E.ti_le.median():.4f} | so bo gen o ST chiem duoi 10 phan tram so khang cung serovar: "
      f"{int((E.ti_le < 0.10).sum())}/{len(E)}")
# hoan vi: rut ngau nhien mot bo gen khang cung serovar, xem ti le ST cua no
rng2 = np.random.default_rng(20270122)
that = float(E.ti_le.median())
dem = 0
LAN2 = 200_000
nhom = {s: allm[(allm.serovar == s) & khang_e].st.dropna().to_numpy() for s in E.serovar.unique()}
tan = {s: pd.Series(v).value_counts(normalize=True).to_dict() for s, v in nhom.items()}
for _ in range(LAN2):
    v = [tan[r.serovar].get(rng2.choice(nhom[r.serovar]), 0.0) for r in E.itertuples()]
    if float(np.median(v)) <= that:
        dem += 1
print(f"  hoan vi {LAN2} lan (rut bo gen khang cung serovar): p(trung vi ti le thap bang hoac hon) = {dem / LAN2:.5f}")
print("\nxong phan ngoai")
