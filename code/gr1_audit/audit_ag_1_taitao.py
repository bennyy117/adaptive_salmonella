"""Kiem toan doc lap dot AG, phan 1: tinh lai C1 toi C5 bang ma moi, doi chieu tung o voi tep goc.

  /c/Python313/python.exe code/gr1_audit/audit_ag_1_taitao.py > results/gr1_audit_20261208/ag_1_taitao_console.txt

Duong doc lap: doc tep tho bang module csv (khong qua cat.py / cohort.py), tu viet vong cham diem.
Chi DOC cac tep goc; chi ghi vao results/gr1_audit_20261208/ag_*.
"""
import csv
from collections import Counter

import numpy as np

import audit_ag_lib as L

L.utf8()
D = L.Ngoai()
SUA = L.danh_muc_sua()
n = len(D.khoa)

print("=" * 100)
print("C1. so bo gen co nam")
print(f"  external_meta.csv: {D.meta_n_dong} dong, {D.meta_n_co_nam} dong co nam (ca tep, gom ca bo gen ngoai cohort)")
print(f"  cohort ngoai (dong external cua unified_family_amr.csv): {n} bo gen")
print(f"  trong cohort co nam: {int((~np.isnan(D.nam)).sum())} | khong nam: {int(np.isnan(D.nam).sum())}")
print(f"  nam nho nhat {int(np.nanmin(D.nam))} | lon nhat {int(np.nanmax(D.nam))}")
print(f"  nam khong nguyen: {int((D.nam[~np.isnan(D.nam)] % 1 != 0).sum())}")
trong = int(((D.nam >= 2002) & (D.nam <= 2016)).sum())
print(f"  khoi 2002 toi 2016: {trong} = {trong / (~np.isnan(D.nam)).sum():.1%} so bo gen co nam")
fl = Counter(float(k) for k in D.khoa)
print(f"  kiem khoa: {len(set(D.khoa))} khoa chuoi khac nhau; so cap khoa sap vao nhau neu doc bang float: "
      f"{sum(1 for v in fl.values() if v > 1)}")

print("\n" + "=" * 100)
print("Serovar du dieu kien (moi nua tu 80 bo gen, som = nam <= trung vi)")
H = L.chia_trung_vi(D)
_, goc_sv = L.doc_csv(L.ROOT / "results/gr1_era_20261208/ag_serovars.csv")
goc_sv = {r[0]: (float(r[1]), int(r[2]), int(r[3])) for r in goc_sv}
for sv, (moc, som, muon) in H.items():
    toi = (moc, len(som), len(muon))
    print(f"  {sv:12s} moc {moc:.0f} som {len(som):4d} muon {len(muon):4d} | goc {goc_sv.get(sv)} | "
          f"{'KHOP' if goc_sv.get(sv) == toi else 'LECH'}")
print(f"  so serovar: toi {len(H)} | goc {len(goc_sv)}")
print("  cac serovar bi loai va ly do:")
for sv in sorted(set(D.serovar)):
    if sv in H:
        continue
    ix = np.where((D.serovar == sv) & ~np.isnan(D.nam))[0]
    med = np.median(D.nam[ix])
    print(f"    {sv}: {len(ix)} bo gen co nam, trung vi {med:.0f}, som {int((D.nam[ix] <= med).sum())} muon {int((D.nam[ix] > med).sum())}")
print("  cat nao can nhat (|som - muon| nho nhat) cho tung serovar du dieu kien:")
for sv, (moc, som, muon) in H.items():
    ix = np.where((D.serovar == sv) & ~np.isnan(D.nam))[0]
    best = min(sorted(set(D.nam[ix]))[:-1], key=lambda c: abs((D.nam[ix] <= c).sum() - (D.nam[ix] > c).sum()))
    print(f"    {sv:12s} cat can nhat: som = nam <= {best:.0f} ({int((D.nam[ix] <= best).sum())} / {int((D.nam[ix] > best).sum())})"
          f" | ban goc dung <= {moc:.0f} -> {'trung' if best == moc else 'KHAC'}")

print("\n" + "=" * 100)
print("Chay lai 24 o x 2 hinh phat (ma cua nguoi kiem toan), doi chieu tung o voi ag_external_era.csv")
rows = L.chay(D, H, SUA)
ok_rows = [r for r in rows if r["bi_loai"] == ""]
loai = [r for r in rows if r["bi_loai"] != ""]
print(f"  so o tinh duoc: {len(ok_rows)} (L2 {sum(r['phat'] == 'L2' for r in ok_rows)}, L1 {sum(r['phat'] == 'L1' for r in ok_rows)})")
print(f"  o du dieu kien tap kiem nhung bi loai vi tap huan (dieu kien nay KHONG co trong ban chot truoc): {len(loai)}")
for r in loai:
    print("   ", {k: r[k] for k in ("phat", "serovar", "chieu", "thuoc", "n", "R", "n_tr", "R_tr")})

hg, goc = L.doc_csv(L.ROOT / "results/gr1_era_20261208/ag_external_era.csv")
goc = [dict(zip(hg, r)) for r in goc]
gA = {(g["phat"], g["serovar"], g["chieu"], g["thuoc"]): g for g in goc if g["nhan"].startswith("trong serovar")}
INT = ["n", "R", "n_tr", "FN_vuot", "FP_vuot", "FN_nn", "FP_nn", "FN_than_vuot", "FN_than_nn", "FN_luat",
       "FP_luat", "FN_khop", "FP_khop", "FN_pv"]
FLT = ["p_khang_kiem", "p_khang_huan", "p_goi_vuot"]
lech = Counter()
mine = {(r["phat"], r["serovar"], r["chieu"], r["thuoc"]): r for r in ok_rows}
print(f"  khoa o: toi {len(mine)} | goc {len(gA)} | chung {len(set(mine) & set(gA))} | chi toi {len(set(mine) - set(gA))} | chi goc {len(set(gA) - set(mine))}")
for k in sorted(set(mine) & set(gA)):
    for c in INT:
        if int(float(gA[k][c])) != mine[k][c]:
            lech[c] += 1
            print(f"    LECH {k} {c}: goc {gA[k][c]} toi {mine[k][c]}")
    for c in FLT:
        if abs(float(gA[k][c]) - round(mine[k][c], 4)) > 1.01e-4:
            lech[c] += 1
            print(f"    LECH {k} {c}: goc {gA[k][c]} toi {mine[k][c]:.4f}")
print(f"  tong so o lech theo cot: {dict(lech) if lech else 'KHONG LECH O NAO, moi cot nguyen va cot ti le deu trung'}")

with open(L.OUT / "ag_1_cells.csv", "w", newline="", encoding="utf-8") as f:
    cols = [c for c in ok_rows[0].keys() if not c.startswith("_")]
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    for r in ok_rows:
        w.writerow({c: (round(r[c], 6) if isinstance(r[c], float) else r[c]) for c in cols})

print("\n" + "=" * 100)
print("C2. gop (cong o roi chia), tung hinh phat va tung chieu")
CH = ("huan muon kiem som", "huan som kiem muon")
for phat in ("L2", "L1"):
    for ch in CH:
        R = L.gop(rows, phat, "R", ch)[0]
        s = {c: L.gop(rows, phat, c, ch)[0] for c in ("FN_vuot", "FN_nn", "FN_than_vuot", "FN_than_nn", "FN_thanhoa_vuot",
                                                       "FN_thanhoa_nn", "FN_luat", "FP_luat", "FN_khop", "FP_khop", "FN_pv")}
        k05 = (s["FN_vuot"] - s["FN_nn"]) / R
        kt = (s["FN_than_vuot"] - s["FN_than_nn"]) / R
        kth = (s["FN_thanhoa_vuot"] - s["FN_thanhoa_nn"]) / R
        print(f"  {phat} {ch}: R {R} | nn {s['FN_nn']} ({s['FN_nn'] / R:.4f}) | vuot {s['FN_vuot']} ({s['FN_vuot'] / R:.4f}) | "
              f"than nn {s['FN_than_nn']} ({s['FN_than_nn'] / R:.4f}) | than vuot {s['FN_than_vuot']} ({s['FN_than_vuot'] / R:.4f}) | "
              f"luat {s['FN_luat']} ({s['FN_luat'] / R:.4f}) FP {s['FP_luat']} | khop {s['FN_khop']} ({s['FN_khop'] / R:.4f}) FP {s['FP_khop']} | "
              f"pv {s['FN_pv']} ({s['FN_pv'] / R:.4f})")
        xoa = (lambda v: f"{1 - v / k05:.1%}") if abs(k05) > 1e-12 else (lambda v: "khong xac dinh (khoang cach 0)")
        print(f"       khoang cach 0,5 {k05:+.4f} | nguong than (cach goc) {kt:+.4f} xoa {xoa(kt)} | "
              f"nguong than de y hoa {kth:+.4f} xoa {xoa(kth)} "
              f"(than hoa: vuot {s['FN_thanhoa_vuot']}, nn {s['FN_thanhoa_nn']})")
    R = L.gop(rows, phat, "R")[0]
    fv, fn_ = L.gop(rows, phat, "FN_vuot")[0], L.gop(rows, phat, "FN_nn")[0]
    tv, tn = L.gop(rows, phat, "FN_than_vuot")[0], L.gop(rows, phat, "FN_than_nn")[0]
    hv, hn = L.gop(rows, phat, "FN_thanhoa_vuot")[0], L.gop(rows, phat, "FN_thanhoa_nn")[0]
    print(f"  {phat} GOP CA HAI CHIEU: R {R} | FN vuot {fv} | FN nn {fn_} | khoang cach 0,5 = ({fv} - {fn_}) / {R} = {(fv - fn_) / R:+.4f}")
    print(f"       nguong than (cach goc): ({tv} - {tn}) / {R} = {(tv - tn) / R:+.4f} -> xoa {1 - (tv - tn) / (fv - fn_):.1%}")
    print(f"       nguong than de y hoa : ({hv} - {hn}) / {R} = {(hv - hn) / R:+.4f} -> xoa {1 - (hv - hn) / (fv - fn_):.1%}")
print("  so o ma diem cat cua nguong than (cach goc) roi vao GIUA mot nhom diem hoa (khong nguong that nao lam duoc):")
for phat in ("L2", "L1"):
    a = sum(r["cat_giua_hoa_vuot"] for r in ok_rows if r["phat"] == phat)
    b = sum(r["cat_giua_hoa_nn"] for r in ok_rows if r["phat"] == phat)
    print(f"    {phat}: nhanh vuot {a} tren 24 o | nhanh ngau nhien {b} tren 24 o")
print("  so sanh voi noi bo (DOC tu results/gr1_era_20261208/y_pooled.csv, khong tinh lai):")
hy, ry = L.doc_csv(L.ROOT / "results/gr1_era_20261208/y_pooled.csv")
yp = {r[0]: dict(zip(hy, r)) for r in ry}
Rc, Rm = int(yp["cu"]["R"]), int(yp["moi"]["R"])
kc = (int(yp["cu"]["FN_kt"]) - int(yp["cu"]["FN_nn"])) / Rc
km = (int(yp["moi"]["FN_kt"]) - int(yp["moi"]["FN_nn"])) / Rm
kg = (int(yp["cu"]["FN_kt"]) + int(yp["moi"]["FN_kt"]) - int(yp["cu"]["FN_nn"]) - int(yp["moi"]["FN_nn"])) / (Rc + Rm)
print(f"    noi bo, accessory L2: kiem thoi ky cu {kc:+.4f} (R {Rc}) | kiem thoi ky moi {km:+.4f} (R {Rm}) | gop hai chieu {kg:+.4f}")
R = L.gop(rows, "L2", "R")[0]
g2 = (L.gop(rows, "L2", "FN_vuot")[0] - L.gop(rows, "L2", "FN_nn")[0]) / R
g_kho = (L.gop(rows, "L2", "FN_vuot", CH[0])[0] - L.gop(rows, "L2", "FN_nn", CH[0])[0]) / L.gop(rows, "L2", "R", CH[0])[0]
print(f"    ti so nhu ban viet (ngoai gop hai chieu / noi bo mot chieu): {g2:.4f} / {kc:.4f} = {g2 / kc:.2f}")
print(f"    cung loai, chieu kho voi chieu kho: {g_kho:.4f} / {kc:.4f} = {g_kho / kc:.2f}")
print(f"    cung loai, gop hai chieu voi gop hai chieu: {g2:.4f} / {kg:.4f} = {g2 / kg:.2f}")

print("\n" + "=" * 100)
print("C2 tiep. ai gop bao nhieu vao 0,2109 (L2)")
tu_tong = L.gop(rows, "L2", "FN_vuot")[0] - L.gop(rows, "L2", "FN_nn")[0]
for sv in H:
    fv, R_, k = L.gop(rows, "L2", "FN_vuot", bo_serovar=[s for s in H if s != sv])
    fnn = L.gop(rows, "L2", "FN_nn", bo_serovar=[s for s in H if s != sv])[0]
    if k == 0:
        print(f"  {sv:12s} khong co o nao du dieu kien")
        continue
    print(f"  {sv:12s} so o {k:2d} | R {R_:4d} | FN vuot {fv:3d} | FN nn {fnn:3d} | khoang cach rieng {(fv - fnn) / R_:+.4f} | "
          f"phan trong tu so gop {(fv - fnn) / tu_tong:.1%}")
print("  bo tung serovar ra roi gop lai (L2):")
for sv in H:
    fv, R_, k = L.gop(rows, "L2", "FN_vuot", bo_serovar=[sv])
    fnn = L.gop(rows, "L2", "FN_nn", bo_serovar=[sv])[0]
    tv = L.gop(rows, "L2", "FN_than_vuot", bo_serovar=[sv])[0]
    tn = L.gop(rows, "L2", "FN_than_nn", bo_serovar=[sv])[0]
    print(f"    bo {sv:12s}: ({fv} - {fnn}) / {R_} = {(fv - fnn) / R_:+.4f} | nguong than {(tv - tn) / R_:+.4f}")
o = [r for r in ok_rows if r["phat"] == "L2"]
dd = [(r["serovar"], r["chieu"], r["thuoc"]) for r in o]
axo = {(r["serovar"], r["chieu"]): r for r in o if r["thuoc"] == "AXO"}
fox = {(r["serovar"], r["chieu"]): r for r in o if r["thuoc"] == "FOX"}
for k in sorted(set(axo) & set(fox)):
    a, b = axo[k], fox[k]
    same = np.array_equal(D.Y[:, D.cot("AXO")][~np.isnan(D.Y[:, D.cot("AXO")])], D.Y[:, D.cot("AXO")][~np.isnan(D.Y[:, D.cot("AXO")])])
    print(f"  o AXO va FOX cua {k}: R {a['R']} / {b['R']}, FN vuot {a['FN_vuot']} / {b['FN_vuot']}, FN nn {a['FN_nn']} / {b['FN_nn']}")
jx, jf = D.cot("AXO"), D.cot("FOX")
hd = np.where(D.serovar == "Heidelberg")[0]
ca = ~np.isnan(D.Y[hd, jx]) & ~np.isnan(D.Y[hd, jf])
print(f"  Heidelberg: {int(ca.sum())} bo gen co ca nhan AXO va FOX; nhan trung nhau o {int((D.Y[hd, jx][ca] == D.Y[hd, jf][ca]).sum())} bo gen "
      f"(hai thuoc nay la CUNG mot o dem hai lan)")

print("\n" + "=" * 100)
print("C3. Anatum tetracycline theo nua va theo nam")
jt = D.cot("TET")
moc, som, muon = H["Anatum"]
tetcol = D.ho.index("tet")
for ten, ix in (("som", som), ("muon", muon)):
    co = ix[~np.isnan(D.Y[ix, jt])]
    y = D.Y[co, jt]
    print(f"  nua {ten}: {len(ix)} bo gen, co nhan TET {len(co)}, khang {int(y.sum())} = {y.mean():.4%} | nam {int(D.nam[ix].min())} toi {int(D.nam[ix].max())} | "
          f"mang tet {int(D.X[co, tetcol].sum())} | khang va mang tet {int(((y == 1) & (D.X[co, tetcol] == 1)).sum())} | "
          f"khang khong tet {int(((y == 1) & (D.X[co, tetcol] == 0)).sum())} | nhay ma mang tet {int(((y == 0) & (D.X[co, tetcol] == 1)).sum())}")
    print(f"       nguon nhan: {dict(Counter(D.nguon[co, jt]))} | dia ly: {dict(Counter(D.geo[co]))}")
an = np.where(D.serovar == "Anatum")[0]
print(f"  Anatum toan bo: {len(an)} bo gen, co nam {int((~np.isnan(D.nam[an])).sum())}")
print("  theo nam (so bo gen | co nhan TET | khang | mang tet | dia ly | nguon nhan):")
for yv in sorted(set(D.nam[an][~np.isnan(D.nam[an])])):
    ix = an[D.nam[an] == yv]
    co = ix[~np.isnan(D.Y[ix, jt])]
    print(f"    {int(yv)}: {len(ix):3d} | {len(co):3d} | {int(np.nansum(D.Y[ix, jt])):3d} | {int(D.X[ix, tetcol].sum()):3d} | "
          f"{dict(Counter(D.geo[ix]))} | {dict(Counter(D.nguon[co, jt]))}")
i16 = an[D.nam[an] == 2016]
print(f"  rieng lo 2016: {len(i16)} bo gen, khang TET {int(np.nansum(D.Y[i16, jt]))} tren {int((~np.isnan(D.Y[i16, jt])).sum())} co nhan "
      f"= {np.nanmean(D.Y[i16, jt]):.4%} (con so 0,77 phan tram = 1 tren 130 la cua ca nua muon, gom them mot bo gen 2017 va mot bo gen 2018)")
co_m = muon[~np.isnan(D.Y[muon, jt])]
khang_m = co_m[D.Y[co_m, jt] == 1]
print(f"  bo gen khang duy nhat cua nua muon: {[D.khoa[i] for i in khang_m]} nam {[int(D.nam[i]) for i in khang_m]} "
      f"mang tet {[int(D.X[i, tetcol]) for i in khang_m]} dia ly {[D.geo[i] for i in khang_m]}")
print(f"  so ho gene khang ma lo 2016 mang (tong moi cot): {int(D.X[i16].sum())} tren {len(i16)} bo gen x {D.X.shape[1]} cot")
for d in L.THUOC_CHINH:
    j = D.cot(d)
    co = i16[~np.isnan(D.Y[i16, j])]
    print(f"    lo 2016 thuoc {d}: co nhan {len(co)} khang {int(np.nansum(D.Y[i16, j]))}")
print("  moc 2016 co dinh (ban chot truoc ghi: Anatum 343 cu / 6 moi, Heidelberg 337 / 6, Saintpaul 328 / 10):")
for sv in ("Anatum", "Heidelberg", "Saintpaul"):
    ix = np.where(D.serovar == sv)[0]
    print(f"    {sv:11s} tong {len(ix)} | nam <= 2016: {int((D.nam[ix] <= 2016).sum())} | nam > 2016: {int((D.nam[ix] > 2016).sum())} | "
          f"KHONG co nam: {int(np.isnan(D.nam[ix]).sum())}")

print("\n" + "=" * 100)
print("C4. o Anatum TET, huan nua muon kiem nua som")
for phat in ("L2", "L1"):
    r = mine[(phat, "Anatum", "huan muon kiem som", "TET")]
    print(f"  {phat}: tap huan {r['n_tr']} bo gen ({r['R_tr']} khang) | tap kiem {r['n']} ({r['R']} khang) | xac suat lon nhat {r['p_max']:.4f} | "
          f"so bo gen goi khang o 0,5: {r['n_goi_vuot']} | FN {r['FN_vuot']} FP {r['FP_vuot']} | nguong than FN {r['FN_than_vuot']} "
          f"(de y hoa {r['FN_thanhoa_vuot']}) | khop ngan sach FN {r['FN_khop']} | luat FN {r['FN_luat']} FP {r['FP_luat']}")
r = mine[("L2", "Anatum", "huan muon kiem som", "AMP")]
print(f"  L2 Anatum AMP: tap huan {r['n_tr']} ({r['R_tr']} khang) | goi khang {r['n_goi_vuot']} | FN {r['FN_vuot']} tren {r['R']} | luat FN {r['FN_luat']}")
co_s = som[~np.isnan(D.Y[som, jt])]
ys = D.Y[co_s, jt]
rs = D.luat(SUA, "TET")[co_s]
rs_goc = D.luat(L.DANH_MUC_GOC, "TET")[co_s]
print(f"  luat (danh muc sua) tren nua som: goi khang {int(rs.sum())} | TP {int((rs & (ys == 1)).sum())} | FN {int((~rs & (ys == 1)).sum())} | "
      f"FP {int((rs & (ys == 0)).sum())} | danh muc goc cho cung ket qua: {bool(np.array_equal(rs, rs_goc))}")
print(f"  => so bo gen KHANG mang tet: {int((rs & (ys == 1)).sum())} tren {int(ys.sum())} (ban tom tat viet '143 trong 146 bo gen khang mang mot gene tet')")
miss = co_s[(~rs) & (ys == 1)]
for i in miss:
    print(f"     luat bo sot: {D.khoa[i]} nam {int(D.nam[i])} nguon {D.nguon[i, jt]} dia ly {D.geo[i]} so ho gene mang {int(D.X[i].sum())}")

print("\n" + "=" * 100)
print("C5. cham AG1 va AG3")
a = [r for r in ok_rows if r["phat"] == "L2"]
k_huan = k_kiem = k_hoa = 0
print("  serovar | chieu | thuoc | p huan | p kiem | p goi | gan huan hon")
for r in a:
    ch, ck = abs(r["p_goi_vuot"] - r["p_khang_huan"]), abs(r["p_goi_vuot"] - r["p_khang_kiem"])
    if abs(ch - ck) < 1e-12:
        k_hoa += 1
    elif ch < ck:
        k_huan += 1
    else:
        k_kiem += 1
    print(f"    {r['serovar']:11s} {r['chieu']:19s} {r['thuoc']} {r['p_khang_huan']:.4f} {r['p_khang_kiem']:.4f} {r['p_goi_vuot']:.4f} "
          f"{'HUAN' if ch < ck else ('hoa' if abs(ch - ck) < 1e-12 else 'kiem')} (|huan| {ch:.4f} |kiem| {ck:.4f})")
print(f"  AG1 (L2, 24 o serovar x chieu x thuoc): gan HUAN hon {k_huan} | gan KIEM hon {k_kiem} | hoa {k_hoa} -> can > {len(a) / 2:.0f} -> "
      f"{'dat' if k_huan > len(a) / 2 else 'TRUOT'}")
a1 = [r for r in ok_rows if r["phat"] == "L1"]
k1 = sum(abs(r["p_goi_vuot"] - r["p_khang_huan"]) < abs(r["p_goi_vuot"] - r["p_khang_kiem"]) for r in a1)
print(f"  (L1, nhanh phu: gan huan hon {k1} tren {len(a1)})")
# doc theo dung chu cua ban chot truoc: "O = mot cap (serovar, chieu)" -> gop cac thuoc trong tung cap
print("  doc theo chu ban chot truoc, 'O = mot cap (serovar, chieu)': gop cac thuoc du dieu kien trong tung cap")
cap = {}
for r in a:
    c = cap.setdefault((r["serovar"], r["chieu"]), dict(n=0, goi=0, R=0, ntr=0, Rtr=0))
    c["n"] += r["n"]; c["goi"] += r["n_goi_vuot"]; c["R"] += r["R"]; c["ntr"] += r["n_tr"]; c["Rtr"] += r["R_tr"]
kc_ = 0
for k, c in cap.items():
    pg, pk, ph = c["goi"] / c["n"], c["R"] / c["n"], c["Rtr"] / c["ntr"]
    gh = abs(pg - ph) < abs(pg - pk)
    kc_ += gh
    print(f"    {k[0]:11s} {k[1]:19s} p huan {ph:.4f} p kiem {pk:.4f} p goi {pg:.4f} -> {'HUAN' if gh else 'kiem'}")
print(f"  AG1 theo cap (serovar, chieu): gan huan hon {kc_} tren {len(cap)} -> {'dat' if kc_ > len(cap) / 2 else 'TRUOT'}")
big = [r for r in a if abs(r["p_khang_huan"] - r["p_khang_kiem"]) >= 0.05]
kb = sum(abs(r["p_goi_vuot"] - r["p_khang_huan"]) < abs(r["p_goi_vuot"] - r["p_khang_kiem"]) for r in big)
print(f"  chi cac o ma hai ti le nen cach nhau tu 0,05 (o con lai khong phan biet duoc): gan huan hon {kb} tren {len(big)}")
R = L.gop(rows, "L2", "R")[0]
g = (L.gop(rows, "L2", "FN_vuot")[0] - L.gop(rows, "L2", "FN_nn")[0]) / R
print(f"  AG3: khoang cach gop o 0,5 = {g:+.4f}; nguong chot truoc: duoi 0,05 -> {'dat' if g < 0.05 else 'TRUOT'}")
fv, R_, _ = L.gop(rows, "L2", "FN_vuot", bo_serovar=["Anatum"])
fnn = L.gop(rows, "L2", "FN_nn", bo_serovar=["Anatum"])[0]
print(f"  AG3 neu bo Anatum: {(fv - fnn) / R_:+.4f} -> {'dat' if (fv - fnn) / R_ < 0.05 else 'TRUOT'}")
g1 = (L.gop(rows, "L1", "FN_vuot")[0] - L.gop(rows, "L1", "FN_nn")[0]) / L.gop(rows, "L1", "R")[0]
print(f"  (L1, nhanh phu: {g1:+.4f})")

print("\n" + "=" * 100)
print("AG2, AG4, AG5 (khong nam trong danh sach nhung cung trang bao cao)")
for ch in CH:
    for phat in ("L2", "L1"):
        print(f"  AG4 {phat} {ch}: FN luat {L.gop(rows, phat, 'FN_luat', ch)[0]} | FN khop ngan sach {L.gop(rows, phat, 'FN_khop', ch)[0]} | "
              f"FP luat {L.gop(rows, phat, 'FP_luat', ch)[0]} | FP khop {L.gop(rows, phat, 'FP_khop', ch)[0]}")
q = {}
for r in a:
    c = q.setdefault(r["serovar"], dict(R=0, fv=0, fn=0, ch=[]))
    c["R"] += r["R"]; c["fv"] += r["FN_vuot"]; c["fn"] += r["FN_nn"]; c["ch"].append(abs(r["p_khang_huan"] - r["p_khang_kiem"]))
for sv, c in sorted(q.items(), key=lambda kv: -(kv[1]["fv"] - kv[1]["fn"]) / kv[1]["R"]):
    print(f"  AG5 {sv:11s} R {c['R']} FN vuot {c['fv']} FN nn {c['fn']} kc {(c['fv'] - c['fn']) / c['R']:.4f} chenh nen tb {np.mean(c['ch']):.4f}")

print("\n" + "=" * 100)
print("Danh muc: tu do lai tren cohort ngoai theo dung dinh nghia chot truoc (n_don >= 10; liet sai p_don <= 0,25; thieu p_don >= 0,75 va p_nen < 0,25)")
THUOC10 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
tu_do = {d: list(v) for d, v in L.DANH_MUC_GOC.items()}
for d in THUOC10:
    j = D.cot(d)
    co = np.where(~np.isnan(D.Y[:, j]))[0]
    y = D.Y[co, j]
    Xd = D.X[co]
    listed = [f for f in L.DANH_MUC_GOC[d] if f in D.ho]
    li = [D.ho.index(f) for f in listed]
    any_l = Xd[:, li].max(axis=1) > 0 if li else np.zeros(len(co), bool)
    p_nen = y[~any_l].mean() if (~any_l).sum() else np.nan
    for f in D.ho:
        oth = [D.ho.index(g) for g in listed if g != f]
        oh = Xd[:, oth].max(axis=1) > 0 if oth else np.zeros(len(co), bool)
        solo = (Xd[:, D.ho.index(f)] > 0) & ~oh
        nd = int(solo.sum())
        if nd < 10:
            continue
        pd_ = y[solo].mean()
        if f in L.DANH_MUC_GOC[d] and pd_ <= 0.25:
            print(f"  LIET SAI: {f} -> {d}: n_don {nd}, p_don {pd_:.4f}")
            tu_do[d].remove(f)
        if f not in L.DANH_MUC_GOC[d] and pd_ >= 0.75 and p_nen < 0.25:
            print(f"  THIEU   : {f} -> {d}: n_don {nd}, p_don {pd_:.4f}, p_nen {p_nen:.4f}")
            tu_do[d].append(f)
print(f"  danh muc tu do lai == danh muc sua cua de bai: {all(sorted(tu_do[d]) == sorted(SUA[d]) for d in THUOC10)}")
rows_goc = L.chay(D, H, L.DANH_MUC_GOC, phat_list=("L2",))
for ch in CH:
    print(f"  luat voi danh muc GOC, {ch}: FN {L.gop(rows_goc, 'L2', 'FN_luat', ch)[0]} FP {L.gop(rows_goc, 'L2', 'FP_luat', ch)[0]} | "
          f"voi danh muc SUA: FN {L.gop(rows, 'L2', 'FN_luat', ch)[0]} FP {L.gop(rows, 'L2', 'FP_luat', ch)[0]}")
print("  (danh muc sua duoc do tren CHINH cohort ngoai, gom ca nhan cua tap kiem; 24 o chi dung AMP, AXO, FIS, FOX, TET nen chi dong blaHERA->AXO co the dung toi)")

print("\n" + "=" * 100)
print("Nhanh phu: moc 2016 co dinh, moi serovar gop")
ix_all = np.where(~np.isnan(D.nam))[0]
HB = {"tat ca": (2016.0, ix_all[D.nam[ix_all] <= 2016], ix_all[D.nam[ix_all] > 2016])}
rb = L.chay(D, HB, SUA)
gB = {(g["phat"], g["serovar"], g["chieu"], g["thuoc"]): g for g in goc if g["nhan"].startswith("moc 2016")}
mB = {(r["phat"], r["serovar"], r["chieu"], r["thuoc"]): r for r in rb if r["bi_loai"] == ""}
lechB = 0
for k in sorted(set(mB) & set(gB)):
    for c in ["n", "R", "n_tr", "FN_vuot", "FP_vuot", "FN_nn", "FP_nn", "FN_luat", "FP_luat", "FN_than_vuot", "FN_than_nn", "FN_khop", "FP_khop", "FN_pv"]:
        if int(float(gB[k][c])) != mB[k][c]:
            lechB += 1
            print(f"    LECH {k} {c}: goc {gB[k][c]} toi {mB[k][c]}")
print(f"  khoa o: toi {len(mB)} | goc {len(gB)} | chung {len(set(mB) & set(gB))} | so cho lech: {lechB}")
for phat in ("L2", "L1"):
    for ch in CH:
        R_ = L.gop(rb, phat, "R", ch)[0]
        print(f"  {phat} {ch}: R {R_} | nn {L.gop(rb, phat, 'FN_nn', ch)[0] / R_:.4f} | vuot {L.gop(rb, phat, 'FN_vuot', ch)[0] / R_:.4f} | "
              f"than vuot {L.gop(rb, phat, 'FN_than_vuot', ch)[0] / R_:.4f} | luat {L.gop(rb, phat, 'FN_luat', ch)[0] / R_:.4f}")
