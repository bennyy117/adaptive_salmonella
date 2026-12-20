"""Kiem toan doc lap dot AG, phan 2: cac khang dinh co dung vung khi doi nhung lua chon khong duoc chot truoc khong.

  /c/Python313/python.exe code/gr1_audit/audit_ag_2_donhay.py > results/gr1_audit_20261208/ag_2_donhay_console.txt

(a) dia ly va nguon nhan cua tung nua: "thoi ky" co bi tron voi noi lay mau va phuong phap do khong
(b) hat cua nhanh ngau nhien
(c) nhanh ngau nhien cat co (cung co tap huan voi nhanh vuot thoi ky)
(d) dieu kien "tap huan tu 50 bo gen" khong co trong ban chot truoc
(e) nam trung vi thuoc nua nao (<= hay <)
(f) do manh cua hinh phat C: "muc nen" hay "mot ca khang duy nhat duoi C = 1"
(g) chi nhan MIC; bo chau Dai Duong
(h) nguong that tha (chon tren nua tap kiem, doc tren nua kia) thay cho nguong than
(i) bo mot bo gen khang duy nhat cua nua muon Anatum
"""
import csv
from collections import Counter, defaultdict

import numpy as np

import audit_ag_lib as L

L.utf8()
D = L.Ngoai()
SUA = L.danh_muc_sua()
H = L.chia_trung_vi(D)
CH = ("huan muon kiem som", "huan som kiem muon")


def kc(rows, phat="L2", bo=(), chieu=None, cot_v="FN_vuot", cot_n="FN_nn"):
    fv, R, k = L.gop(rows, phat, cot_v, chieu, bo)
    fn = L.gop(rows, phat, cot_n, chieu, bo)[0]
    return (fv - fn) / R if R else float("nan"), fv, fn, R, k


rows0 = L.chay(D, H, SUA, giu_p=True)
g0 = kc(rows0)
print(f"MOC: khoang cach gop L2 o 0,5 = ({g0[1]} - {g0[2]}) / {g0[3]} = {g0[0]:+.4f} tren {g0[4]} o")

# ---------------------------------------------------------------------------------------------- (a)
print("\n" + "=" * 100)
print("(a) dia ly va nguon nhan cua tung nua, 7 serovar du dieu kien")
hr, raw = L.doc_csv(L.ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv")
ci = {c: i for i, c in enumerate(hr)}
pp = defaultdict(Counter)      # (genome, thuoc) -> phuong phap lab
TEN = {"ampicillin": "AMP", "tetracycline": "TET", "ceftriaxone": "AXO", "cefoxitin": "FOX", "sulfisoxazole": "FIS",
       "chloramphenicol": "CHL", "amoxicillin/clavulanic acid": "AUG"}
for r in raw:
    if r[ci["evidence"]] == "Laboratory Method" and r[ci["antibiotic"]] in TEN:
        pp[(r[ci["genome_id"]], TEN[r[ci["antibiotic"]]])][r[ci["laboratory_typing_method"]] or "khong ghi"] += 1
for sv, (moc, som, muon) in H.items():
    print(f"  {sv} (moc {moc:.0f})")
    for ten, ix in (("som", som), ("muon", muon)):
        j = D.cot("TET")
        co = ix[~np.isnan(D.Y[ix, j])]
        meth = Counter()
        for i in co:
            m = pp.get((D.khoa[i], "TET"))
            meth["+".join(sorted(m)) if m else "khong co ban ghi lab"] += 1
        nam = Counter(int(v) for v in D.nam[ix])
        top = nam.most_common(1)[0]
        print(f"    nua {ten:4s} n {len(ix):3d} | nam {int(D.nam[ix].min())} toi {int(D.nam[ix].max())}, nam dong nhat {top[0]} ({top[1]} bo gen) | "
              f"dia ly {dict(Counter(D.geo[ix]))}")
        print(f"         TET: co nhan {len(co)}, khang {int(D.Y[co, j].sum()) if len(co) else 0} | nguon nhan {dict(Counter(D.nguon[co, j]))} | "
              f"phuong phap lab {dict(meth)}")
print("  chau Dai Duong trong ca cohort ngoai, theo serovar va nam:")
oc = np.where(D.geo == "Oceania")[0]
print(f"    {len(oc)} bo gen | serovar {dict(Counter(D.serovar[oc]))}")
print(f"    nam {dict(sorted(Counter(int(v) for v in D.nam[oc] if not np.isnan(v)).items()))}")
for d in L.THUOC_CHINH:
    j = D.cot(d)
    co = oc[~np.isnan(D.Y[oc, j])]
    print(f"    {d}: co nhan {len(co)}, khang {int(D.Y[co, j].sum()) if len(co) else 0}, nguon {dict(Counter(D.nguon[co, j]))}")
print(f"    tong so ho gene khang mang boi {len(oc)} bo gen nay: {int(D.X[oc].sum())}")
i16 = np.where((D.serovar == "Anatum") & (D.nam == 2016))[0]
rec = [r for r in raw if r[ci["genome_id"]] in set(D.khoa[i] for i in i16) and r[ci["evidence"]] == "Laboratory Method"]
print(f"  lo Anatum 2016 ({len(i16)} bo gen): {len(rec)} ban ghi 'Laboratory Method' | phuong phap {dict(Counter(r[ci['laboratory_typing_method']] for r in rec))} | "
      f"kieu hinh {dict(Counter(r[ci['resistant_phenotype']] for r in rec))} | so thuoc khac nhau {len(set(r[ci['antibiotic']] for r in rec))} | "
      f"ban ghi co gia tri MIC {sum(1 for r in rec if r[ci['measurement_value']] != '')}")
som_an = H["Anatum"][1]
rec_s = [r for r in raw if r[ci["genome_id"]] in set(D.khoa[i] for i in som_an) and r[ci["evidence"]] == "Laboratory Method"
         and r[ci["antibiotic"]] == "tetracycline"]
print(f"  nua som Anatum, ban ghi lab tetracycline: phuong phap {dict(Counter(r[ci['laboratory_typing_method']] for r in rec_s))} | "
      f"tieu chuan {dict(Counter(r[ci['testing_standard']] for r in rec_s))}")

# ---------------------------------------------------------------------------------------------- (b)
print("\n" + "=" * 100)
print("(b) hat cua nhanh ngau nhien (ban goc dung MOT hat 20261208 cho moi o)")
ds = []
for hat in range(20):
    rr = L.chay(D, H, SUA, phat_list=("L2",), hat_nn=1000 + hat)
    g = kc(rr)
    gt = kc(rr, cot_v="FN_than_vuot", cot_n="FN_than_nn")
    gh = kc(rr, cot_v="FN_thanhoa_vuot", cot_n="FN_thanhoa_nn")
    ds.append((g[2], g[0], gt[0], gh[0]))
a = np.array(ds)
print(f"  20 hat: FN nhanh ngau nhien tu {int(a[:, 0].min())} toi {int(a[:, 0].max())} (ban goc 45) | khoang cach 0,5 tu {a[:, 1].min():+.4f} toi {a[:, 1].max():+.4f}, "
      f"trung binh {a[:, 1].mean():+.4f}")
print(f"          khoang cach o nguong than (cach goc) tu {a[:, 2].min():+.4f} toi {a[:, 2].max():+.4f}, trung binh {a[:, 2].mean():+.4f} | "
      f"de y hoa tu {a[:, 3].min():+.4f} toi {a[:, 3].max():+.4f}, trung binh {a[:, 3].mean():+.4f}")
print(f"          phan nguong than xoa (cach goc): tu {(1 - a[:, 2] / a[:, 1]).min():.1%} toi {(1 - a[:, 2] / a[:, 1]).max():.1%} | "
      f"de y hoa: tu {(1 - a[:, 3] / a[:, 1]).min():.1%} toi {(1 - a[:, 3] / a[:, 1]).max():.1%}")

# ---------------------------------------------------------------------------------------------- (c)
print("\n" + "=" * 100)
print("(c) nhanh ngau nhien CAT CO: moi lop chi duoc huan luyen tren so bo gen bang tap huan cua nhanh vuot thoi ky")
o0 = [r for r in rows0 if r["phat"] == "L2" and r["bi_loai"] == ""]
tong = []
for hat in range(20):
    fn_cat = 0
    rng = np.random.default_rng(5000 + hat)
    for r in o0:
        j = D.cot(r["thuoc"])
        ins = np.sort(np.concatenate([r["_te"], r["_tr"]]))
        y_ins = D.Y[ins, j].astype(int)
        pr = L.nhanh_ngau_nhien(D, ins, y_ins, "L2", 1000 + hat, n_cat=r["n_tr"], rng_cat=rng)
        vt = {g: k for k, g in enumerate(ins)}
        pos = np.array([pr[vt[g]] for g in r["_te"]])
        fn_cat += int(((r["_yte"] == 1) & (pos < .5)).sum())
    tong.append(fn_cat)
tong = np.array(tong)
print(f"  20 hat: FN nhanh ngau nhien cat co tu {tong.min()} toi {tong.max()}, trung binh {tong.mean():.1f} (du co: 45)")
print(f"  khoang cach 0,5 so voi nhanh cat co: trung binh ({g0[1]} - {tong.mean():.1f}) / {g0[3]} = {(g0[1] - tong.mean()) / g0[3]:+.4f} "
      f"(tu {(g0[1] - tong.max()) / g0[3]:+.4f} toi {(g0[1] - tong.min()) / g0[3]:+.4f}); so voi nhanh du co la {g0[0]:+.4f}")
print(f"  => phan cua co tap huan trong 0,2109: {(tong.mean() - g0[2]) / g0[3]:+.4f}")
print("  co tap huan cua hai nhanh, tung o (vuot thoi ky / ngau nhien du co ~ 0,8 x ca serovar):")
for r in o0:
    n_all = len(r["_te"]) + len(r["_tr"])
    print(f"    {r['serovar']:11s} {r['chieu']:19s} {r['thuoc']}: {r['n_tr']:4d} / {int(round(0.8 * n_all)):4d}")

# ---------------------------------------------------------------------------------------------- (d)
print("\n" + "=" * 100)
print("(d) dieu kien 'tap huan tu 50 bo gen' (co trong ma, KHONG co trong ban chot truoc)")


def chay_khong_50(D, halves, danh_muc):
    """Giong L.chay nhung chi doi tap huan co du hai lop (bo dieu kien tu 50 bo gen)."""
    out = []
    for sv, (moc, som, muon) in halves.items():
        for chieu, tr_all, te_all in ((CH[0], muon, som), (CH[1], som, muon)):
            for d in L.THUOC_CHINH:
                j = D.cot(d)
                te = np.sort(te_all[~np.isnan(D.Y[te_all, j])])
                tr = np.sort(tr_all[~np.isnan(D.Y[tr_all, j])])
                yte = D.Y[te, j].astype(int)
                ytr = D.Y[tr, j].astype(int)
                if yte.sum() < 10 or (1 - yte).sum() < 10 or len(np.unique(ytr)) < 2:
                    continue
                p = L.mo_hinh("L2").fit(D.X[tr], ytr).predict_proba(D.X[te])[:, 1]
                ins = np.sort(np.concatenate([te, tr]))
                pr = L.nhanh_ngau_nhien(D, ins, D.Y[ins, j].astype(int), "L2", 20261208)
                vt = {g: k for k, g in enumerate(ins)}
                pos = np.array([pr[vt[g]] for g in te])
                t = yte == 1
                out.append(dict(serovar=sv, chieu=chieu, thuoc=d, n=len(te), R=int(t.sum()), n_tr=len(tr), R_tr=int(ytr.sum()),
                                FN_vuot=int((t & (p < .5)).sum()), FN_nn=int((t & (pos < .5)).sum()),
                                FN_than_vuot=L.than_co_hoa(yte, p)[0], FN_than_nn=L.than_co_hoa(yte, pos)[0]))
    return out


r50 = chay_khong_50(D, H, SUA)
them = [r for r in r50 if r["n_tr"] < 50]
for r in them:
    print(f"  o them vao: {r['serovar']} {r['chieu']} {r['thuoc']}: tap huan {r['n_tr']} ({r['R_tr']} khang), tap kiem {r['n']} ({r['R']} khang), "
          f"FN vuot {r['FN_vuot']}, FN nn {r['FN_nn']}, nguong than (de y hoa) vuot {r['FN_than_vuot']} nn {r['FN_than_nn']}")
fv = sum(r["FN_vuot"] for r in r50); fn = sum(r["FN_nn"] for r in r50); R = sum(r["R"] for r in r50)
tv = sum(r["FN_than_vuot"] for r in r50); tn = sum(r["FN_than_nn"] for r in r50)
print(f"  bo dieu kien 50: {len(r50)} o, khoang cach 0,5 = ({fv} - {fn}) / {R} = {(fv - fn) / R:+.4f} | nguong than de y hoa ({tv} - {tn}) / {R} = {(tv - tn) / R:+.4f} "
      f"-> xoa {1 - (tv - tn) / (fv - fn):.1%}")

# ---------------------------------------------------------------------------------------------- (e)
print("\n" + "=" * 100)
print("(e) nam trung vi thuoc nua nao: ban chot truoc chi viet 'o trung vi nam', ma dung som = nam <= trung vi")
H2 = L.chia_trung_vi(D, som_gom_trung_vi=False)
print("  cach kia (som = nam < trung vi, muon = nam >= trung vi):")
for sv, (moc, som, muon) in H2.items():
    print(f"    {sv:12s} moc {moc:.0f} som {len(som)} muon {len(muon)}")
print(f"    serovar roi khoi danh sach: {sorted(set(H) - set(H2))} | serovar moi vao: {sorted(set(H2) - set(H))}")
rows2 = L.chay(D, H2, SUA, phat_list=("L2",))
g2 = kc(rows2)
gt2 = kc(rows2, cot_v="FN_thanhoa_vuot", cot_n="FN_thanhoa_nn")
print(f"  khoang cach gop L2 o 0,5: ({g2[1]} - {g2[2]}) / {g2[3]} = {g2[0]:+.4f} tren {g2[4]} o | nguong than de y hoa {gt2[0]:+.4f}")
for ch in CH:
    x = kc(rows2, chieu=ch)
    print(f"    {ch}: ({x[1]} - {x[2]}) / {x[3]} = {x[0]:+.4f} ({x[4]} o)")
for sv in H2:
    x = kc(rows2, bo=[s for s in H2 if s != sv])
    if x[4]:
        print(f"    {sv:12s}: {x[4]} o, R {x[3]}, FN vuot {x[1]}, FN nn {x[2]}, khoang cach {x[0]:+.4f}")
for r in rows2:
    if r["bi_loai"] == "" and r["serovar"] == "Anatum":
        print(f"    Anatum {r['chieu']} {r['thuoc']}: tap huan {r['n_tr']} ({r['R_tr']} khang) | tap kiem {r['n']} ({r['R']} khang) | "
              f"goi khang {r['n_goi_vuot']} | FN vuot {r['FN_vuot']} | FN nn {r['FN_nn']} | luat FN {r['FN_luat']}")
print("  cach thu ba, cat CAN NHAT (|som - muon| nho nhat), dung voi chu 'de hai nua can nhau' cua ban chot truoc:")
H3 = {}
for sv in sorted(set(D.serovar)):
    ix = np.where((D.serovar == sv) & ~np.isnan(D.nam))[0]
    if len(ix) < 160:
        continue
    best = min(sorted(set(D.nam[ix]))[:-1], key=lambda c: abs((D.nam[ix] <= c).sum() - (D.nam[ix] > c).sum()))
    som, muon = ix[D.nam[ix] <= best], ix[D.nam[ix] > best]
    if min(len(som), len(muon)) >= 80:
        H3[sv] = (best, som, muon)
        print(f"    {sv:12s} som = nam <= {best:.0f}: {len(som)} / {len(muon)}")
rows3 = L.chay(D, H3, SUA, phat_list=("L2",))
g3 = kc(rows3)
gt3 = kc(rows3, cot_v="FN_thanhoa_vuot", cot_n="FN_thanhoa_nn")
print(f"  khoang cach gop L2 o 0,5: ({g3[1]} - {g3[2]}) / {g3[3]} = {g3[0]:+.4f} tren {g3[4]} o | nguong than de y hoa {gt3[0]:+.4f}")
for sv in H3:
    x = kc(rows3, bo=[s for s in H3 if s != sv])
    if x[4]:
        print(f"    {sv:12s}: {x[4]} o, R {x[3]}, FN vuot {x[1]}, FN nn {x[2]}, khoang cach {x[0]:+.4f}")

# ---------------------------------------------------------------------------------------------- (f)
print("\n" + "=" * 100)
print("(f) do manh hinh phat C (ban chot truoc co dinh C = 1): o Anatum TET va khoang cach gop")
moc, som, muon = H["Anatum"]
jt = D.cot("TET")
te = np.sort(som[~np.isnan(D.Y[som, jt])]); tr = np.sort(muon[~np.isnan(D.Y[muon, jt])])
yte = D.Y[te, jt].astype(int); ytr = D.Y[tr, jt].astype(int)
tetcol = D.ho.index("tet")
for C in (0.1, 1, 2, 5, 10, 20, 50, 100, 1000, 1e6):
    m = L.mo_hinh("L2", C).fit(D.X[tr], ytr)
    p = m.predict_proba(D.X[te])[:, 1]
    print(f"  Anatum TET, L2 C = {C:g}: he so tet {m.coef_[0][tetcol]:+.3f}, chan {m.intercept_[0]:+.3f} | p lon nhat {p.max():.4f} | goi khang {int((p >= .5).sum())} | "
          f"FN {int(((yte == 1) & (p < .5)).sum())} tren {int(yte.sum())} | FP {int(((yte == 0) & (p >= .5)).sum())}")
print("  nhan ban tap huan nua muon k lan (ti le khang GIU NGUYEN 0,77 phan tram, so ca khang = k), C = 1:")
for k in (1, 2, 5, 10, 20, 50):
    m = L.mo_hinh("L2", 1.0).fit(np.tile(D.X[tr], (k, 1)), np.tile(ytr, k))
    p = m.predict_proba(D.X[te])[:, 1]
    print(f"    k = {k:2d}: tap huan {k * len(tr)} bo gen, {k * int(ytr.sum())} ca khang, ti le {ytr.mean():.4f} | goi khang {int((p >= .5).sum())} | "
          f"FN {int(((yte == 1) & (p < .5)).sum())} tren {int(yte.sum())} | FP {int(((yte == 0) & (p >= .5)).sum())}")
print("  khoang cach gop L2 theo C (ca hai nhanh cung C):")
for C in (0.1, 1, 10, 100, 1000):
    rr = L.chay(D, H, SUA, phat_list=("L2",), C=C)
    x = kc(rr)
    xa = kc(rr, bo=["Anatum"])
    xt = kc(rr, cot_v="FN_thanhoa_vuot", cot_n="FN_thanhoa_nn")
    k_h = sum(abs(r["p_goi_vuot"] - r["p_khang_huan"]) < abs(r["p_goi_vuot"] - r["p_khang_kiem"]) for r in rr if r["bi_loai"] == "")
    print(f"    C = {C:g}: ({x[1]} - {x[2]}) / {x[3]} = {x[0]:+.4f} | bo Anatum {xa[0]:+.4f} | o nguong than de y hoa {xt[0]:+.4f} | AG1 gan huan hon {k_h} tren {x[4]}")

# ---------------------------------------------------------------------------------------------- (g)
print("\n" + "=" * 100)
print("(g) chi dung nhan co nguon MIC do that; va bo chau Dai Duong")
Ymic = np.where(D.nguon == "MIC", D.Y, np.nan)
rm = L.chay(D, H, SUA, phat_list=("L2",), Y=Ymic)
x = kc(rm)
xt = kc(rm, cot_v="FN_thanhoa_vuot", cot_n="FN_thanhoa_nn")
print(f"  chi nhan MIC (cung cach chia nua): {x[4]} o | ({x[1]} - {x[2]}) / {x[3]} = {x[0]:+.4f} | nguong than de y hoa {xt[0]:+.4f}")
for r in rm:
    if r["bi_loai"] == "":
        print(f"    {r['serovar']:11s} {r['chieu']:19s} {r['thuoc']}: tap huan {r['n_tr']} ({r['R_tr']} khang) kiem {r['n']} ({r['R']} khang) FN vuot {r['FN_vuot']} FN nn {r['FN_nn']} luat {r['FN_luat']}")
print(f"    o bi loai vi tap huan: {[(r['serovar'], r['chieu'], r['thuoc'], r['n_tr'], r['R_tr']) for r in rm if r['bi_loai'] != '']}")
Yph = np.where(D.nguon == "kieu_hinh", D.Y, np.nan)
rp = L.chay(D, H, SUA, phat_list=("L2",), Y=Yph)
x = kc(rp)
print(f"  chi nhan 'kieu_hinh' (cung cach chia nua): {x[4]} o | ({x[1]} - {x[2]}) / {x[3] if x[3] else 0} = {x[0]:+.4f}")
for r in rp:
    if r["bi_loai"] == "":
        print(f"    {r['serovar']:11s} {r['chieu']:19s} {r['thuoc']}: tap huan {r['n_tr']} ({r['R_tr']} khang) kiem {r['n']} ({r['R']} khang) FN vuot {r['FN_vuot']} FN nn {r['FN_nn']} luat {r['FN_luat']}")


class Con:
    """Cohort con: bo mot so bo gen, giu moi thu khac."""

    def __init__(self, D, giu):
        self.ho, self.thuoc = D.ho, D.thuoc
        self.khoa = [D.khoa[i] for i in giu]
        self.X, self.Y, self.nguon = D.X[giu], D.Y[giu], D.nguon[giu]
        self.serovar, self.geo, self.nam, self.mlst = D.serovar[giu], D.geo[giu], D.nam[giu], D.mlst[giu]

    cot = L.Ngoai.cot
    luat = L.Ngoai.luat


Dk = Con(D, np.where(D.geo != "Oceania")[0])
Hk = L.chia_trung_vi(Dk)
print(f"  bo {int((D.geo == 'Oceania').sum())} bo gen chau Dai Duong, chia lai o trung vi cua tung serovar:")
for sv, (moc, som, muon) in Hk.items():
    print(f"    {sv:12s} moc {moc:.0f} som {len(som)} muon {len(muon)}")
rk = L.chay(Dk, Hk, SUA, phat_list=("L2",))
x = kc(rk)
xt = kc(rk, cot_v="FN_thanhoa_vuot", cot_n="FN_thanhoa_nn")
print(f"  khoang cach gop L2 o 0,5: ({x[1]} - {x[2]}) / {x[3]} = {x[0]:+.4f} tren {x[4]} o | nguong than de y hoa {xt[0]:+.4f}")
for sv in Hk:
    y = kc(rk, bo=[s for s in Hk if s != sv])
    if y[4]:
        print(f"    {sv:12s}: {y[4]} o, R {y[3]}, FN vuot {y[1]}, FN nn {y[2]}, khoang cach {y[0]:+.4f}")
for r in rk:
    if r["bi_loai"] == "" and r["serovar"] == "Anatum":
        print(f"    Anatum {r['chieu']} {r['thuoc']}: tap huan {r['n_tr']} ({r['R_tr']} khang) | tap kiem {r['n']} ({r['R']} khang) | "
              f"goi khang {r['n_goi_vuot']} | FN vuot {r['FN_vuot']} | FN nn {r['FN_nn']} | luat FN {r['FN_luat']}")

# ---------------------------------------------------------------------------------------------- (h)
print("\n" + "=" * 100)
print("(h) nguong THAT THA: chon nguong F1 cao nhat tren mot nua tap kiem, doc FN tren nua kia (200 lan chia)")


def that_tha(y, p, rng):
    n = len(y)
    perm = rng.permutation(n)
    A, B = perm[: n // 2], perm[n // 2:]
    fn = 0
    for a, b in ((A, B), (B, A)):
        if y[a].sum() == 0:
            v = 0.5
        else:
            v = L.than_co_hoa(y[a], p[a])[2]
        fn += int(((y[b] == 1) & (np.round(p[b], 9) < v)).sum())
    return fn


res = []
rng = np.random.default_rng(77)
for rep in range(200):
    fv = fn = 0
    for r in o0:
        fv += that_tha(r["_yte"], r["_p"], rng)
        fn += that_tha(r["_yte"], r["_pos"], rng)
    res.append((fv, fn))
res = np.array(res, float)
kcs = (res[:, 0] - res[:, 1]) / g0[3]
print(f"  FN nhanh vuot voi nguong that tha: trung binh {res[:, 0].mean():.1f} (tu {res[:, 0].min():.0f} toi {res[:, 0].max():.0f}); nguong than cach goc 39, de y hoa 41; o 0,5 la 288")
print(f"  FN nhanh ngau nhien voi nguong that tha: trung binh {res[:, 1].mean():.1f} (tu {res[:, 1].min():.0f} toi {res[:, 1].max():.0f}); o 0,5 la 45")
print(f"  khoang cach voi nguong that tha o CA hai nhanh: trung binh {kcs.mean():+.4f} (phan vi 2,5 va 97,5: {np.percentile(kcs, 2.5):+.4f}; {np.percentile(kcs, 97.5):+.4f}) "
      f"-> xoa {1 - kcs.mean() / g0[0]:.1%}")
kc2 = (res[:, 0] - g0[2]) / g0[3]
print(f"  khoang cach neu chi nhanh vuot duoc sua nguong (so voi nhanh ngau nhien o 0,5): trung binh {kc2.mean():+.4f} -> xoa {1 - kc2.mean() / g0[0]:.1%}")

# ---------------------------------------------------------------------------------------------- (i)
print("\n" + "=" * 100)
print("(i) bo gen khang duy nhat cua nua muon Anatum")
jt = D.cot("TET")
muon_an = H["Anatum"][2]
duy = [i for i in muon_an if D.Y[i, jt] == 1]
print(f"  bo gen: {[D.khoa[i] for i in duy]} | nhan AMP {[D.Y[i, D.cot('AMP')] for i in duy]} TET {[D.Y[i, jt] for i in duy]} | ho gene mang: {[D.ho[c] for c in np.where(D.X[duy[0]] > 0)[0]]}")
Dd = Con(D, np.array([i for i in range(len(D.khoa)) if i not in duy]))
Hd = L.chia_trung_vi(Dd)
rd = L.chay(Dd, Hd, SUA, phat_list=("L2",))
x = kc(rd)
print(f"  bo no di (tap huan nua muon Anatum con mot lop -> hai o Anatum bi loai theo chinh quy tac cua ma): {x[4]} o | ({x[1]} - {x[2]}) / {x[3]} = {x[0]:+.4f}")
print(f"    o bi loai: {[(r['serovar'], r['chieu'], r['thuoc'], r['n_tr'], r['R_tr']) for r in rd if r['bi_loai'] != '' and r['serovar'] == 'Anatum']}")
print("  => 0,2109 hay 0,0920 la do MOT bo gen (nam 2017) quyet dinh")

# ---------------------------------------------------------------------------------------------- (j)
print("\n" + "=" * 100)
print("(j) AXO va FOX cua Heidelberg la cung mot o (nhan trung nhau 343 tren 343): dem mot lan")
x = kc([r for r in rows0 if not (r["serovar"] == "Heidelberg" and r["thuoc"] == "FOX")])
print(f"  bo o FOX cua Heidelberg: {x[4]} o | ({x[1]} - {x[2]}) / {x[3]} = {x[0]:+.4f}")

# ---------------------------------------------------------------------------------------------- khoa float
print("\n" + "=" * 100)
print("Cac cap khoa sap vao nhau neu doc bang float: co phai cung mot bo gen khong")
fl = defaultdict(list)
for i, k in enumerate(D.khoa):
    fl[float(k)].append(i)
for v, ii in fl.items():
    if len(ii) > 1:
        print(f"  {[D.khoa[i] for i in ii]} serovar {[D.serovar[i] for i in ii]} nam {[D.nam[i] for i in ii]} cung ho gene: {bool(np.array_equal(D.X[ii[0]], D.X[ii[1]]))}")
