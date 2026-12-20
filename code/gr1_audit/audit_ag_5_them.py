"""Kiem toan doc lap dot AG, phan 5: vai phep kiem bo sung.

  /c/Python313/python.exe code/gr1_audit/audit_ag_5_them.py > results/gr1_audit_20261208/ag_5_them_console.txt

(a) AG1 va AG3 duoi ba cach doc 'chia o trung vi nam', va khi bo chau Dai Duong, khi chi dung nhan MIC
(b) nhanh ngau nhien cat co, tach rieng Anatum
(c) AG4 neu ngan sach lay tu danh muc GOC (danh muc sua duoc do tren chinh cohort nay)
(d) bang o day du cua phep 'bo chau Dai Duong'
"""
import numpy as np

import audit_ag_lib as L

L.utf8()
D = L.Ngoai()
SUA = L.danh_muc_sua()
CH = ("huan muon kiem som", "huan som kiem muon")


def tom(rows, ten):
    o = [r for r in rows if r["bi_loai"] == "" and r["phat"] == "L2"]
    fv = sum(r["FN_vuot"] for r in o); fn = sum(r["FN_nn"] for r in o); R = sum(r["R"] for r in o)
    hv = sum(r["FN_thanhoa_vuot"] for r in o); hn = sum(r["FN_thanhoa_nn"] for r in o)
    kh = sum(abs(r["p_goi_vuot"] - r["p_khang_huan"]) < abs(r["p_goi_vuot"] - r["p_khang_kiem"]) for r in o)
    oa = [r for r in o if r["serovar"] != "Anatum"]
    fva = sum(r["FN_vuot"] for r in oa); fna = sum(r["FN_nn"] for r in oa); Ra = sum(r["R"] for r in oa)
    cap = {}
    for r in o:
        c = cap.setdefault((r["serovar"], r["chieu"]), [0, 0, 0, 0, 0])
        c[0] += r["n"]; c[1] += r["n_goi_vuot"]; c[2] += r["R"]; c[3] += r["n_tr"]; c[4] += r["R_tr"]
    kcap = sum(abs(c[1] / c[0] - c[4] / c[3]) < abs(c[1] / c[0] - c[2] / c[0]) for c in cap.values())
    fl = sum(r["FN_luat"] for r in o); fk = sum(r["FN_khop"] for r in o)
    print(f"  {ten}: {len(o)} o | AG3 khoang cach ({fv} - {fn}) / {R} = {(fv - fn) / R:+.4f} -> {'dat' if (fv - fn) / R < 0.05 else 'TRUOT'} | "
          f"bo Anatum {(fva - fna) / Ra:+.4f} | nguong than de y hoa xoa {1 - (hv - hn) / (fv - fn):.1%} | "
          f"AG1 theo o {kh} tren {len(o)} -> {'dat' if kh > len(o) / 2 else 'TRUOT'}; theo cap (serovar, chieu) {kcap} tren {len(cap)} -> "
          f"{'dat' if kcap > len(cap) / 2 else 'TRUOT'} | luat FN {fl}, khop ngan sach FN {fk}")
    return o


print("(a) AG1 va AG3 duoi cac cach chia va cac tap nhan khac nhau (L2, C = 1)")
H = L.chia_trung_vi(D)
r_goc = L.chay(D, H, SUA, phat_list=("L2",), giu_p=True)
o_goc = tom(r_goc, "nhu ban goc (som = nam <= trung vi)          ")
H2 = L.chia_trung_vi(D, som_gom_trung_vi=False)
tom(L.chay(D, H2, SUA, phat_list=("L2",)), "som = nam < trung vi                         ")
H3 = {}
for sv in sorted(set(D.serovar)):
    ix = np.where((D.serovar == sv) & ~np.isnan(D.nam))[0]
    if len(ix) < 160:
        continue
    best = min(sorted(set(D.nam[ix]))[:-1], key=lambda c: abs((D.nam[ix] <= c).sum() - (D.nam[ix] > c).sum()))
    som, muon = ix[D.nam[ix] <= best], ix[D.nam[ix] > best]
    if min(len(som), len(muon)) >= 80:
        H3[sv] = (best, som, muon)
tom(L.chay(D, H3, SUA, phat_list=("L2",)), "cat can nhat                                 ")
Ymic = np.where(D.nguon == "MIC", D.Y, np.nan)
tom(L.chay(D, H, SUA, phat_list=("L2",), Y=Ymic), "chi nhan MIC, cach chia goc                  ")


class Con:
    def __init__(self, D, giu):
        self.ho, self.thuoc = D.ho, D.thuoc
        self.khoa = [D.khoa[i] for i in giu]
        self.X, self.Y, self.nguon = D.X[giu], D.Y[giu], D.nguon[giu]
        self.serovar, self.geo, self.nam = D.serovar[giu], D.geo[giu], D.nam[giu]

    cot = L.Ngoai.cot
    luat = L.Ngoai.luat


Dk = Con(D, np.where(D.geo != "Oceania")[0])
Hk = L.chia_trung_vi(Dk)
rk = L.chay(Dk, Hk, SUA, phat_list=("L2",))
ok_ = tom(rk, "bo chau Dai Duong, chia lai o trung vi       ")
# giu cach chia goc, chi go cac bo gen chau Dai Duong khoi hai nua
Hg = {sv: (moc, som[D.geo[som] != "Oceania"], muon[D.geo[muon] != "Oceania"]) for sv, (moc, som, muon) in H.items()}
tom(L.chay(D, Hg, SUA, phat_list=("L2",)), "bo chau Dai Duong, GIU moc chia goc          ")

print("\n(d) bang o cua phep 'bo chau Dai Duong, chia lai'")
for r in ok_:
    print(f"    {r['serovar']:11s} {r['chieu']:19s} {r['thuoc']}: tap huan {r['n_tr']:3d} ({r['R_tr']:3d} khang) | kiem {r['n']:3d} ({r['R']:3d} khang) | "
          f"FN vuot {r['FN_vuot']:3d} | FN nn {r['FN_nn']:2d} | luat {r['FN_luat']}")

print("\n(b) nhanh ngau nhien cat co (20 hat), tach Anatum")
tong = []; tongA = []
for hat in range(20):
    rng = np.random.default_rng(5000 + hat)
    f_all = f_an = 0
    for r in o_goc:
        j = D.cot(r["thuoc"])
        ins = np.sort(np.concatenate([r["_te"], r["_tr"]]))
        pr = L.nhanh_ngau_nhien(D, ins, D.Y[ins, j].astype(int), "L2", 1000 + hat, n_cat=r["n_tr"], rng_cat=rng)
        vt = {g: k for k, g in enumerate(ins)}
        pos = np.array([pr[vt[g]] for g in r["_te"]])
        f = int(((r["_yte"] == 1) & (pos < .5)).sum())
        f_all += f
        if r["serovar"] == "Anatum":
            f_an += f
    tong.append(f_all); tongA.append(f_an)
tong = np.array(tong, float); tongA = np.array(tongA, float)
fv = sum(r["FN_vuot"] for r in o_goc); R = sum(r["R"] for r in o_goc)
fvA = sum(r["FN_vuot"] for r in o_goc if r["serovar"] == "Anatum"); RA = sum(r["R"] for r in o_goc if r["serovar"] == "Anatum")
print(f"  ca 24 o   : FN cat co trung binh {tong.mean():.1f} -> khoang cach ({fv} - {tong.mean():.1f}) / {R} = {(fv - tong.mean()) / R:+.4f}")
print(f"  rieng Anatum: FN cat co trung binh {tongA.mean():.1f} tren {RA} (du co: 11)")
print(f"  bo Anatum : FN cat co trung binh {(tong - tongA).mean():.1f} -> khoang cach ({fv - fvA} - {(tong - tongA).mean():.1f}) / {R - RA} = "
      f"{(fv - fvA - (tong - tongA).mean()) / (R - RA):+.4f} (tu {(fv - fvA - (tong - tongA).max()) / (R - RA):+.4f} toi {(fv - fvA - (tong - tongA).min()) / (R - RA):+.4f}); "
      f"so voi du co +0.0920")

print("\n(c) AG4 neu ngan sach goi khang lay tu danh muc GOC")
rg = [r for r in L.chay(D, H, L.DANH_MUC_GOC, phat_list=("L2", "L1")) if r["bi_loai"] == ""]
for phat in ("L2", "L1"):
    for ch in CH:
        s = [r for r in rg if r["phat"] == phat and r["chieu"] == ch]
        print(f"  {phat} {ch}: luat FN {sum(r['FN_luat'] for r in s)} FP {sum(r['FP_luat'] for r in s)} | khop ngan sach FN {sum(r['FN_khop'] for r in s)} FP {sum(r['FP_khop'] for r in s)}")

print("\n(e) khoang cach theo CHIEU duoi tung bien the, de so cung loai voi noi bo (noi bo DOC tu y_pooled.csv: chieu kho +0.1162, gop hai chieu +0.0532)")
hy, ry = L.doc_csv(L.ROOT / "results/gr1_era_20261208/y_pooled.csv")
yp = {r[0]: dict(zip(hy, r)) for r in ry}
nb_kho = (int(yp["cu"]["FN_kt"]) - int(yp["cu"]["FN_nn"])) / int(yp["cu"]["R"])
nb_gop = (int(yp["cu"]["FN_kt"]) + int(yp["moi"]["FN_kt"]) - int(yp["cu"]["FN_nn"]) - int(yp["moi"]["FN_nn"])) / (int(yp["cu"]["R"]) + int(yp["moi"]["R"]))


def theo_chieu(rows, ten):
    o = [r for r in rows if r["bi_loai"] == "" and r["phat"] == "L2"]
    out = []
    for ch in CH + (None,):
        s = [r for r in o if ch is None or r["chieu"] == ch]
        fv = sum(r["FN_vuot"] for r in s); fn = sum(r["FN_nn"] for r in s); R = sum(r["R"] for r in s)
        out.append((fv, fn, R, (fv - fn) / R if R else float("nan")))
    print(f"  {ten}: chieu kho ({out[0][0]} - {out[0][1]}) / {out[0][2]} = {out[0][3]:+.4f} = {out[0][3] / nb_kho:.2f} lan noi bo | "
          f"chieu de ({out[1][0]} - {out[1][1]}) / {out[1][2]} = {out[1][3]:+.4f} | gop {out[2][3]:+.4f} = {out[2][3] / nb_gop:.2f} lan noi bo gop; "
          f"so voi 0,1162 nhu ban viet: {out[2][3] / nb_kho:.2f} lan")


print(f"  noi bo (doc): chieu kho {nb_kho:+.4f} | gop hai chieu {nb_gop:+.4f}")
theo_chieu(r_goc, "nhu ban goc                          ")
theo_chieu(L.chay(D, H2, SUA, phat_list=("L2",)), "som = nam < trung vi                 ")
theo_chieu(L.chay(D, H3, SUA, phat_list=("L2",)), "cat can nhat                         ")
theo_chieu(L.chay(D, H, SUA, phat_list=("L2",), Y=Ymic), "chi nhan MIC                         ")
theo_chieu(rk, "bo chau Dai Duong, chia lai          ")
theo_chieu(L.chay(D, Hg, SUA, phat_list=("L2",)), "bo chau Dai Duong, giu moc goc       ")
theo_chieu([r for r in r_goc if r["serovar"] != "Anatum"], "bo hai o Anatum (hoac bo 1 bo gen)   ")
