"""Kiem toan doc lap dot AG, phan 3: khoang tin cay ma ban goc khong tinh, va "muc nen la thu pham" dung toi dau.

  /c/Python313/python.exe code/gr1_audit/audit_ag_3_khoang.py > results/gr1_audit_20261208/ag_3_khoang_console.txt

Ban chot truoc viet: "moi khoang se rong. Neu khoang chua so khong thi phai viet la khong do duoc".
part_ag.py khong tinh khoang nao. O day:
(1) bootstrap theo BO GEN (khong theo o), giu mo hinh co dinh: chi dao dong cua tap kiem
(2) bootstrap theo bo gen trong tung nua cua tung serovar, HUAN LUYEN LAI ca hai nhanh, ap lai dung quy tac nhan o
(3) tuong quan giua chenh muc nen va muc phat, tren 24 o va tren 5 serovar
(4) AG4: khop ngan sach phu thuoc cach pha hoa cua argsort toi dau
"""
import time

import numpy as np
from scipy.stats import spearmanr

import audit_ag_lib as L

L.utf8()
t0 = time.time()
D = L.Ngoai()
SUA = L.danh_muc_sua()
H = L.chia_trung_vi(D)
CH = ("huan muon kiem som", "huan som kiem muon")
rows0 = L.chay(D, H, SUA, phat_list=("L2",), giu_p=True)
o0 = [r for r in rows0 if r["bi_loai"] == ""]
fv0 = sum(r["FN_vuot"] for r in o0); fn0 = sum(r["FN_nn"] for r in o0); R0 = sum(r["R"] for r in o0)
print(f"MOC: ({fv0} - {fn0}) / {R0} = {(fv0 - fn0) / R0:+.4f} tren {len(o0)} o")

# ---------------------------------------------------------------------------------------------- (1)
print("\n" + "=" * 100)
print("(1) bootstrap theo bo gen cua tap kiem, mo hinh giu co dinh (5.000 lan)")
rng = np.random.default_rng(31)
B = 5000
kq = np.empty(B); kq_kA = np.empty(B)
nhom = {}
for r in o0:
    nhom.setdefault((r["serovar"], r["chieu"]), []).append(r)
for b in range(B):
    fv = fn = R = fvA = fnA = RA = 0.0
    for (sv, ch), cells in nhom.items():
        half = H[sv][1] if ch == CH[0] else H[sv][2]
        m = rng.multinomial(len(half), np.full(len(half), 1 / len(half)))
        w_of = dict(zip(half.tolist(), m.tolist()))
        for r in cells:
            w = np.array([w_of[g] for g in r["_te"]], float)
            t = r["_yte"] == 1
            a = float((w * (t & (r["_p"] < .5))).sum()); c = float((w * (t & (r["_pos"] < .5))).sum()); rr = float((w * t).sum())
            fv += a; fn += c; R += rr
            if sv != "Anatum":
                fvA += a; fnA += c; RA += rr
    kq[b] = (fv - fn) / R
    kq_kA[b] = (fvA - fnA) / RA
print(f"  khoang cach gop: trung binh {kq.mean():+.4f} | phan vi 2,5 va 97,5: [{np.percentile(kq, 2.5):+.4f}; {np.percentile(kq, 97.5):+.4f}] | "
      f"ti le lan duoi 0,05: {(kq < 0.05).mean():.4f}")
print(f"  bo Anatum     : trung binh {kq_kA.mean():+.4f} | phan vi 2,5 va 97,5: [{np.percentile(kq_kA, 2.5):+.4f}; {np.percentile(kq_kA, 97.5):+.4f}] | "
      f"ti le lan duoi 0,05: {(kq_kA < 0.05).mean():.4f}")
print("  (khoang nay hep vi coi mo hinh la co dinh; no KHONG tinh toi viec tap huan co the khong boc trung bo gen khang duy nhat)")

# ---------------------------------------------------------------------------------------------- (3)
print("\n" + "=" * 100)
print("(3) 'thu pham la muc nen': chenh muc nen giua hai nua co di cung muc phat khong")
ex = np.array([(r["FN_vuot"] - r["FN_nn"]) / r["R"] for r in o0])
miss = np.array([r["FN_vuot"] / r["R"] for r in o0])
gap = np.array([abs(r["p_khang_huan"] - r["p_khang_kiem"]) for r in o0])
sgap = np.array([r["p_khang_kiem"] - r["p_khang_huan"] for r in o0])
rtr = np.array([r["R_tr"] for r in o0], float)
ptr = np.array([r["p_khang_huan"] for r in o0])
an = np.array([r["serovar"] == "Anatum" for r in o0])
for ten, x in (("|chenh muc nen|", gap), ("chenh co dau (kiem - huan)", sgap), ("so ca khang trong tap huan", rtr), ("ti le khang trong tap huan", ptr)):
    a = spearmanr(x, ex); b = spearmanr(x[~an], ex[~an]); c = spearmanr(x, miss)
    print(f"  24 o, Spearman voi muc phat (FN vuot - FN nn) / R: {ten:28s} rho {a.statistic:+.3f} (p {a.pvalue:.3f}) | bo 2 o Anatum: rho {b.statistic:+.3f} (p {b.pvalue:.3f}) | "
          f"voi ti le bo sot cua nhanh vuot: rho {c.statistic:+.3f}")
q = {}
for r in o0:
    c = q.setdefault(r["serovar"], dict(R=0, fv=0, fn=0, ch=[]))
    c["R"] += r["R"]; c["fv"] += r["FN_vuot"]; c["fn"] += r["FN_nn"]; c["ch"].append(abs(r["p_khang_huan"] - r["p_khang_kiem"]))
svs = list(q)
kc_sv = np.array([(q[s]["fv"] - q[s]["fn"]) / q[s]["R"] for s in svs])
ch_sv = np.array([np.mean(q[s]["ch"]) for s in svs])
s5 = spearmanr(ch_sv, kc_sv)
print(f"  5 serovar (don vi cua AG5): {[(s, round(float(k), 4), round(float(c), 4)) for s, k, c in zip(svs, kc_sv, ch_sv)]}")
print(f"    Spearman giua chenh muc nen trung binh va khoang cach: rho {s5.statistic:+.3f} (p {s5.pvalue:.3f}, n = 5) | bo Anatum: "
      f"rho {spearmanr(ch_sv[np.array(svs) != 'Anatum'], kc_sv[np.array(svs) != 'Anatum']).statistic:+.3f} (n = 4)")
print("  o co duoi 10 ca khang trong tap huan:")
for r in o0:
    if r["R_tr"] < 10:
        print(f"    {r['serovar']} {r['chieu']} {r['thuoc']}: tap huan {r['n_tr']} ({r['R_tr']} khang) -> FN vuot {r['FN_vuot']} tren {r['R']}, FN nn {r['FN_nn']}")

# ---------------------------------------------------------------------------------------------- (4)
print("\n" + "=" * 100)
print("(4) AG4, khop ngan sach: top k cat giua nhom diem hoa thi FN phu thuoc thu tu argsort. Can tot nhat / xau nhat / ky vong cho mo hinh")
for ch in CH:
    lo = hi = exp_ = cur = luat = 0.0
    for r in o0:
        if r["chieu"] != ch:
            continue
        y = r["_yte"]; p = np.round(r["_p"], 9)
        k = (r["R"] - r["FN_luat"]) + r["FP_luat"]      # ngan sach = so o luat goi khang
        Rr = int(y.sum())
        if k <= 0:
            lo += Rr; hi += Rr; exp_ += Rr; cur += r["FN_khop"]; luat += r["FN_luat"]
            continue
        order = np.sort(p)[::-1]
        v = order[min(k, len(p)) - 1]             # diem cua vi tri thu k
        tren = p > v; bang = p == v
        can = k - int(tren.sum())                 # so cho con lai phai lay trong nhom hoa
        tp_tren = int((tren & (y == 1)).sum())
        r_bang = int((bang & (y == 1)).sum()); n_bang = int(bang.sum())
        tp_max = tp_tren + min(can, r_bang)
        tp_min = tp_tren + max(0, can - (n_bang - r_bang))
        tp_exp = tp_tren + can * r_bang / n_bang
        lo += Rr - tp_max; hi += Rr - tp_min; exp_ += Rr - tp_exp; cur += r["FN_khop"]; luat += r["FN_luat"]
    print(f"  L2 {ch}: FN luat {luat:.0f} | FN khop ngan sach nhu ban goc {cur:.0f} | pha hoa co loi nhat cho mo hinh {lo:.0f} | bat loi nhat {hi:.0f} | ky vong {exp_:.1f}")

# ---------------------------------------------------------------------------------------------- (2)
print("\n" + "=" * 100)
print("(2) bootstrap theo bo gen trong tung nua cua tung serovar, HUAN LUYEN LAI, ap lai quy tac nhan o (L2)")


class Ao:
    """Cohort ao: moi dong la mot ban sao cua mot bo gen goc."""

    def __init__(self, D, giu):
        self.ho, self.thuoc = D.ho, D.thuoc
        self.khoa = list(range(len(giu)))
        self.X, self.Y = D.X[giu], D.Y[giu]

    cot = L.Ngoai.cot
    luat = L.Ngoai.luat


rng = np.random.default_rng(2026)
B2 = 300
out = []
for b in range(B2):
    giu = []; halves = {}
    for sv, (moc, som, muon) in H.items():
        s_ = rng.choice(som, size=len(som), replace=True)
        m_ = rng.choice(muon, size=len(muon), replace=True)
        a0 = len(giu); giu.extend(s_.tolist()); a1 = len(giu); giu.extend(m_.tolist()); a2 = len(giu)
        halves[sv] = (moc, np.arange(a0, a1), np.arange(a1, a2))
    Db = Ao(D, np.array(giu))
    rb = [r for r in L.chay(Db, halves, SUA, phat_list=("L2",), hat_nn=10_000 + b) if r["bi_loai"] == ""]
    fv = sum(r["FN_vuot"] for r in rb); fn = sum(r["FN_nn"] for r in rb); R = sum(r["R"] for r in rb)
    tv = sum(r["FN_thanhoa_vuot"] for r in rb); tn = sum(r["FN_thanhoa_nn"] for r in rb)
    co_an = [r for r in rb if r["serovar"] == "Anatum"]
    an_tet = [r for r in co_an if r["thuoc"] == "TET" and r["chieu"] == CH[0]]
    kh = sum(abs(r["p_goi_vuot"] - r["p_khang_huan"]) < abs(r["p_goi_vuot"] - r["p_khang_kiem"]) for r in rb)
    jt = D.cot("TET")
    n_khang_muon = int(np.nansum(Db.Y[halves["Anatum"][2], jt]))
    out.append(((fv - fn) / R, (tv - tn) / R, len(rb), len(co_an), n_khang_muon,
                an_tet[0]["FN_vuot"] if an_tet else -1, an_tet[0]["R"] if an_tet else -1, kh))
    if b in (0, 49, 149, 299):
        print(f"  ... lan {b + 1}, da chay {time.time() - t0:.0f} giay", flush=True)
a = np.array(out, float)
k = a[:, 0]
print(f"  {B2} lan: khoang cach gop trung binh {k.mean():+.4f} | trung vi {np.median(k):+.4f} | phan vi 2,5 va 97,5: [{np.percentile(k, 2.5):+.4f}; {np.percentile(k, 97.5):+.4f}]")
print(f"  ti le lan khoang cach duoi 0,05 (AG3 se dat): {(k < 0.05).mean():.3f} | duoi 0,116 (khong vuot noi bo): {(k < 0.116).mean():.3f} | "
      f"tu 0,2 tro len: {(k >= 0.2).mean():.3f}")
mat = a[:, 3] == 0
print(f"  so lan nua muon Anatum KHONG boc trung bo gen khang nao (hai o Anatum bi loai): {int(mat.sum())} tren {B2} = {mat.mean():.3f} "
      f"(ly thuyet (1 - 1/132)^132 = {(1 - 1 / 132) ** 132:.3f})")
print(f"    khi mat o Anatum : khoang cach trung binh {k[mat].mean():+.4f} (tu {k[mat].min():+.4f} toi {k[mat].max():+.4f})")
print(f"    khi con o Anatum : khoang cach trung binh {k[~mat].mean():+.4f} (tu {k[~mat].min():+.4f} toi {k[~mat].max():+.4f})")
for nk in sorted(set(a[:, 4].astype(int))):
    sel = a[:, 4] == nk
    co = sel & (a[:, 5] >= 0)
    print(f"    so ban sao cua bo gen khang trong nua muon Anatum = {nk}: {int(sel.sum())} lan | "
          f"o Anatum TET bo sot trung binh {a[co, 5].mean() if co.any() else float('nan'):.1f} tren {a[co, 6].mean() if co.any() else float('nan'):.1f} ca khang | "
          f"khoang cach gop trung binh {k[sel].mean():+.4f}")
kt = a[:, 1]
print(f"  khoang cach o nguong than (de y hoa): trung binh {kt.mean():+.4f} | phan vi 2,5 va 97,5: [{np.percentile(kt, 2.5):+.4f}; {np.percentile(kt, 97.5):+.4f}] | "
      f"phan xoa duoc, trung vi {np.median(1 - kt / k):.1%}, phan vi 2,5: {np.percentile(1 - kt / k, 2.5):.1%}")
print(f"  AG1: so lan 'gan huan hon' vuot mot nua so o: {(a[:, 7] > a[:, 2] / 2).mean():.3f} | so o trung binh {a[:, 2].mean():.1f}")
print("  luu y: ban sao cua cung mot bo gen co the roi vao ca lop huan lan lop kiem cua nhanh ngau nhien, nen FN nhanh ngau nhien hoi lac quan.")
print(f"tong thoi gian {time.time() - t0:.0f} giay")
