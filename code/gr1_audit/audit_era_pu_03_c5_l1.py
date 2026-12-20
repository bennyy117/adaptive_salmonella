"""Kiem toan era_pu, C5: doi L2 sang L1 o C = 1 tren ma tran accessory 4.073 cot.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_03_c5_l1.py AC  > results/gr1_audit_20261208/era_pu_03_c5_AC_console.txt
  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_03_c5_l1.py BDE > results/gr1_audit_20261208/era_pu_03_c5_BDE_console.txt

Chia hai lan chay de moi lan duoi 15 phut (may dang chay nhieu tien trinh khac). Lan BDE chay lai hai muc dau
cua luoi (L2 va L1 C=1, cung dong so) vi phan D va E can chung.

Ban goc: code/gr1_era/part_u.py, results/gr1_era_20261208/part_u_console.txt, u_l1_pooled.csv, u_l1_sweep.csv;
cau trong SUMMARY_VI.md muc 11 va DEM_20261208_VI.md dong 34 toi 36.
Duong doc lap: bo nap rieng, vong cham diem tu viet.
  A. dung lai dung trinh tu rut so cua part_u (default_rng(20261208), luoi 5 muc phat theo thu tu) -> so voi console.
  B. nhanh ngau nhien cua L1 va L2 tren CUNG 10 cach chia (hat 1000..1009 cua part_s) va 10 cach chia tu viet.
  C. nhanh khac thoi ky cua L1 co phu thuoc random_state va tol cua liblinear khong (7 hay 8 o bao nham).
  D. "muc phat mat 81 phan tram": mot lan chia, 10 lan chia, chieu xuoi, va gop hai chieu.
  E. luat so voi L1 (F1 gop), va so cot khac 0.
"""
import sys
import time
import warnings
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_era_pu_load as L  # noqa: E402

L.utf8()
PARTS = sys.argv[1] if len(sys.argv) > 1 else "ACBDE"
D = L.load()
old = D["old"]; n = len(old)
M = D["X"][:, D["band"]].astype(np.float64)
ERA = {"cu": old, "moi": ~old}
OKM = {d: ~np.isnan(D["Y"][d]) for d in L.PRIMARY}
YI = {d: np.where(OKM[d], D["Y"][d], 0).astype(int) for d in L.PRIMARY}
t0 = time.time()
GRID = [("L2, C=1", dict(penalty="l2", C=1.0)),
        ("L1, C=1", dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)),
        ("L1, C=0,1", dict(penalty="l1", C=0.1, solver="liblinear", random_state=0)),
        ("L1, C=0,03", dict(penalty="l1", C=0.03, solver="liblinear", random_state=0)),
        ("L1, C=0,01", dict(penalty="l1", C=0.01, solver="liblinear", random_state=0))]
KW = dict(GRID)
TAGS = ("10 hat cua part_s (1000..1009)", "10 cach chia tu viet (7000..7009)")
print("cac phan chay lan nay:", PARTS)


def fit(kw, tr, te, y, max_iter=5000):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean())), 0
    m = LogisticRegression(max_iter=max_iter, **kw).fit(M[tr], y[tr])
    return m.predict_proba(M[te])[:, 1], int((m.coef_[0] != 0).sum())


def count(d, e, p):
    m = OKM[d] & ERA[e]
    assert not np.isnan(p[m]).any()
    t = YI[d] == 1; call = p >= 0.5
    return dict(R=int((m & t).sum()), FN=int((m & t & ~call).sum()), FP=int((m & ~t & call).sum()),
                TP=int((m & t & call).sum()))


def pool(cs):
    R = sum(c["R"] for c in cs); FN = sum(c["FN"] for c in cs); FP = sum(c["FP"] for c in cs); TP = sum(c["TP"] for c in cs)
    return dict(R=R, FN=FN, FP=FP, TP=TP, bo_sot=FN / R, f1=2 * TP / (2 * TP + FN + FP))


def cross(kw):
    P, NZ = {}, {"cu": [], "moi": []}
    for d in L.PRIMARY:
        p = np.full(n, np.nan)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p[te], nz = fit(kw, tr, te, YI[d])
            NZ[e].append(nz)
        P[d] = p
    return P, NZ


def random_cv(kw, d, perm):
    idx = np.sort(perm)
    p = np.full(n, np.nan); nz = []
    for f in range(5):
        te = perm[f::5]
        p[te], k = fit(kw, np.setdiff1d(idx, te), te, YI[d])
        nz.append(k)
    return p, float(np.mean(nz))


def my_perm(d, seed):
    """Cach chia tu viet: phan tang theo (nhan, thoi ky); perm[f::5] la phan f."""
    g = np.random.default_rng(seed)
    idx = np.where(OKM[d])[0]
    strata = YI[d][idx] * 2 + old[idx].astype(int)
    order = []
    for sv in np.unique(strata):
        order.extend(g.permutation(idx[strata == sv]).tolist())
    return np.array(order)


# ------------------------------------------------------------------ A
print("=" * 30, "A. dung lai trinh tu rut so cua part_u (mot dong so default_rng(20261208) chay xuyen ca luoi)")
rng = np.random.default_rng(20261208)
A = {}
for name, kw in (GRID if "A" in PARTS else GRID[:2]):
    Pr = {}; nzcv = []
    for d in L.PRIMARY:
        perm = rng.permutation(np.where(OKM[d])[0])
        Pr[d], k = random_cv(kw, d, perm)
        nzcv.append(k)
    Pc, NZ = cross(kw)
    for e in ("cu", "moi"):
        r = pool([count(d, e, Pr[d]) for d in L.PRIMARY]); c = pool([count(d, e, Pc[d]) for d in L.PRIMARY])
        A[(name, e)] = dict(r=r, c=c, cot=float(np.mean(NZ[e])), cot_cv=float(np.mean(nzcv)), cot_list=NZ[e])
        print(f"  {name:<11} {e:<3}: R {r['R']} | ngau nhien FN {r['FN']} FP {r['FP']} bo sot {r['bo_sot']:.4f} F1 {r['f1']:.4f} "
              f"| khac thoi ky FN {c['FN']} FP {c['FP']} bo sot {c['bo_sot']:.4f} F1 {c['f1']:.4f} "
              f"| khoang cach {c['bo_sot'] - r['bo_sot']:+.4f} | cot khac 0 tb {np.mean(NZ[e]):.1f} {NZ[e]} | cot khac 0 trong CV tb {np.mean(nzcv):.1f}")
    print(f"   [{time.time() - t0:.0f} giay]", flush=True)
print("  console ban goc (part_u_console.txt, 02:51): L2 cu 0.1477/0.2639 FP 24/19 cot 4066 | L1 C=1 cu 0.1041/0.1259 FP 11/8 F1 kt 0.9233 cot 60")
print("     L1 C=1 moi 0.1102/0.1634 FP 17/31 F1 kt 0.8817 cot 51 | L1 C=0,1 cu 0.2228/0.3099 | L1 C=0,03 cu 0.4625/0.6489 | L1 C=0,01 cu 0.4673/0.6392")
print("  bang trong SUMMARY_VI.md muc 11: L1 C=1 cu 0,1041/0,1259 F1 0,9245 cot 60, 'bao nham 7 o' | moi 0,1102/0,1614 +0,0512 F1 0,8838 cot 47")
print("     L1 C=0,1 cu 0,2252/0,3075 F1 0,8000 | L1 C=0,03 cu 0,4576/0,5254 F1 0,6144 | L1 C=0,01 cu 0,4770/0,6828 F1 0,4596")
c = A[("L1, C=1", "cu")]["c"]
print(f"  F1 khac thoi ky cua L1 neu FP = 7: {2 * c['TP'] / (2 * c['TP'] + c['FN'] + 7):.4f} | neu FP = 8: {2 * c['TP'] / (2 * c['TP'] + c['FN'] + 8):.4f}")

CROSS = {nm: cross(KW[nm])[0] for nm in ("L2, C=1", "L1, C=1")}
CR = {(nm, e): pool([count(d, e, CROSS[nm][d]) for d in L.PRIMARY]) for nm in CROSS for e in ("cu", "moi")}

# ------------------------------------------------------------------ B
RES = {}
if "B" in PARTS:
    print("=" * 30, "B. nhanh ngau nhien, L2 va L1 tren CUNG cach chia")
    for tag, seeds in zip(TAGS, (list(range(1000, 1010)), list(range(7000, 7010)))):
        for nm in ("L2, C=1", "L1, C=1"):
            rows = {"cu": [], "moi": []}
            for seed in seeds:
                if seed < 2000:
                    rng = np.random.default_rng(seed)
                    perms = {d: rng.permutation(np.where(OKM[d])[0]) for d in L.PRIMARY}
                else:
                    perms = {d: my_perm(d, seed * 10 + k) for k, d in enumerate(L.PRIMARY)}
                P = {d: random_cv(KW[nm], d, perms[d])[0] for d in L.PRIMARY}
                for e in ("cu", "moi"):
                    rows[e].append(pool([count(d, e, P[d]) for d in L.PRIMARY]))
            RES[(tag, nm)] = rows
            for e in ("cu", "moi"):
                ms = [r["bo_sot"] for r in rows[e]]; c = CR[(nm, e)]
                gap = [c["bo_sot"] - m for m in ms]
                print(f"  [{tag}] {nm} {e}: ngau nhien bo sot tb {np.mean(ms):.4f} ({min(ms):.4f} toi {max(ms):.4f}) FN {[r['FN'] for r in rows[e]]} "
                      f"FP tb {np.mean([r['FP'] for r in rows[e]]):.1f} F1 tb {np.mean([r['f1'] for r in rows[e]]):.4f} (lon nhat {max(r['f1'] for r in rows[e]):.4f}) "
                      f"| khac thoi ky {c['bo_sot']:.4f} (FN {c['FN']}, FP {c['FP']}, F1 {c['f1']:.4f}) | khoang cach tb {np.mean(gap):+.4f} "
                      f"({min(gap):+.4f} toi {max(gap):+.4f}), so hat <= 0: {int(sum(g <= 0 for g in gap))}")
            print(f"   [{time.time() - t0:.0f} giay]", flush=True)

# ------------------------------------------------------------------ C
if "C" in PARTS:
    print("=" * 30, "C. nhanh khac thoi ky cua L1, C=1: phu thuoc random_state va tol cua liblinear")
    for tol, n_rs in ((1e-4, 10), (1e-6, 5), (1e-8, 2)):
        res = []
        for rs in range(n_rs):
            kw = dict(penalty="l1", C=1.0, solver="liblinear", random_state=rs, tol=tol)
            Pc, NZ = cross(kw)
            c_cu = pool([count(d, "cu", Pc[d]) for d in L.PRIMARY]); c_moi = pool([count(d, "moi", Pc[d]) for d in L.PRIMARY])
            res.append((c_cu["FN"], c_cu["FP"], round(float(np.mean(NZ["cu"])), 1), c_moi["FN"], c_moi["FP"], round(float(np.mean(NZ["moi"])), 1)))
        print(f"  tol {tol:g}, random_state 0..{n_rs - 1} -> (FN cu, FP cu, cot cu, FN moi, FP moi, cot moi):")
        print("    ", res)
        a = np.array(res)
        print(f"     FN cu {int(a[:, 0].min())}..{int(a[:, 0].max())} | FP cu {int(a[:, 1].min())}..{int(a[:, 1].max())} | cot cu {a[:, 2].min():.1f}..{a[:, 2].max():.1f} "
              f"| FN moi {int(a[:, 3].min())}..{int(a[:, 3].max())} | FP moi {int(a[:, 4].min())}..{int(a[:, 4].max())} | cot moi {a[:, 5].min():.1f}..{a[:, 5].max():.1f}")
        print(f"   [{time.time() - t0:.0f} giay]", flush=True)
    # bao nham cua L1 o thoi ky cu, theo thuoc, random_state=0, kem diem so
    Pc0 = CROSS["L1, C=1"]
    print("  cac o bao nham cua L1 (random_state=0, tol mac dinh) khi kiem tren thoi ky cu:")
    for d in L.PRIMARY:
        m = OKM[d] & old & (YI[d] == 0) & (Pc0[d] >= 0.5)
        for i in np.where(m)[0]:
            print(f"    {d} {D['ids'][i]} nam {int(D['year'][i])} diem {Pc0[d][i]:.4f} | Concl goc {D['concl'][d][i]} MIC {D['mic'][d][i]} | luat goi khang {bool(L.rule_call(D, d)[i])}")
    print("  cac o cua L1 co diem trong [0,45; 0,55] khi kiem tren thoi ky cu (o de lat):")
    for d in L.PRIMARY:
        m = OKM[d] & old & (Pc0[d] >= 0.45) & (Pc0[d] <= 0.55)
        for i in np.where(m)[0]:
            print(f"    {d} {D['ids'][i]} y {int(YI[d][i])} diem {Pc0[d][i]:.4f}")

# ------------------------------------------------------------------ D
if "D" in PARTS:
    print("=" * 30, "D. 'muc phat mat 81 phan tram'")
    a2, a1 = A[("L2, C=1", "cu")], A[("L1, C=1", "cu")]
    g2 = a2["c"]["bo_sot"] - a2["r"]["bo_sot"]; g1 = a1["c"]["bo_sot"] - a1["r"]["bo_sot"]
    print(f"  mot lan chia cua part_u, thoi ky cu: L2 {g2:+.4f} -> L1 {g1:+.4f} | mat {1 - g1 / g2:.1%}")
    b2, b1 = A[("L2, C=1", "moi")], A[("L1, C=1", "moi")]
    h2 = b2["c"]["bo_sot"] - b2["r"]["bo_sot"]; h1 = b1["c"]["bo_sot"] - b1["r"]["bo_sot"]
    print(f"  mot lan chia cua part_u, thoi ky MOI (chieu xuoi): L2 {h2:+.4f} -> L1 {h1:+.4f}")
    tot2 = (a2["c"]["FN"] - a2["r"]["FN"]) + (b2["c"]["FN"] - b2["r"]["FN"]); tot1 = (a1["c"]["FN"] - a1["r"]["FN"]) + (b1["c"]["FN"] - b1["r"]["FN"])
    print(f"  gop hai chieu (o bo sot them tren 921 o khang): L2 {tot2} o ({tot2 / 921:+.4f}) -> L1 {tot1} o ({tot1 / 921:+.4f}) | mat {1 - tot1 / tot2:.1%}")
    for tag in TAGS:
        out = {}
        for nm in ("L2, C=1", "L1, C=1"):
            for e in ("cu", "moi"):
                out[(nm, e)] = CR[(nm, e)]["bo_sot"] - float(np.mean([r["bo_sot"] for r in RES[(tag, nm)][e]]))
        both2 = sum(CR[("L2, C=1", e)]["FN"] - np.mean([r["FN"] for r in RES[(tag, "L2, C=1")][e]]) for e in ("cu", "moi"))
        both1 = sum(CR[("L1, C=1", e)]["FN"] - np.mean([r["FN"] for r in RES[(tag, "L1, C=1")][e]]) for e in ("cu", "moi"))
        print(f"  [{tag}] cu: L2 {out[('L2, C=1', 'cu')]:+.4f} -> L1 {out[('L1, C=1', 'cu')]:+.4f} | mat {1 - out[('L1, C=1', 'cu')] / out[('L2, C=1', 'cu')]:.1%} "
              f"|| moi: L2 {out[('L2, C=1', 'moi')]:+.4f} -> L1 {out[('L1, C=1', 'moi')]:+.4f} "
              f"|| gop hai chieu: L2 {both2:.1f} o ({both2 / 921:+.4f}) -> L1 {both1:.1f} o ({both1 / 921:+.4f}) | mat {1 - both1 / both2:.1%}")
        # cap doi tung hat: L1 co bo sot it hon L2 tren cung cach chia khong
        for e in ("cu", "moi"):
            d_ = [a_["FN"] - b_["FN"] for a_, b_ in zip(RES[(tag, "L2, C=1")][e], RES[(tag, "L1, C=1")][e])]
            print(f"     [{tag}] ngau nhien {e}: FN cua L2 tru FN cua L1 tren cung cach chia: {d_} | tb {np.mean(d_):.1f}")

# ------------------------------------------------------------------ E
if "E" in PARTS:
    print("=" * 30, "E. luat so voi L1, va so cot")
    for e in ("cu", "moi"):
        rc = pool([count(d, e, L.rule_call(D, d).astype(float)) for d in L.PRIMARY])
        l1c = CR[("L1, C=1", e)]
        l1r = [r["f1"] for tag in TAGS for r in RES[(tag, "L1, C=1")][e]]
        l1r_ms = [r["bo_sot"] for tag in TAGS for r in RES[(tag, "L1, C=1")][e]]
        print(f"  {e}: luat FN {rc['FN']} FP {rc['FP']} bo sot {rc['bo_sot']:.4f} F1 {rc['f1']:.4f} | L1 khac thoi ky bo sot {l1c['bo_sot']:.4f} F1 {l1c['f1']:.4f} "
              f"| L1 ngau nhien, 20 cach chia: bo sot nho nhat {min(l1r_ms):.4f}, F1 lon nhat {max(l1r):.4f} | luat hon tat ca: "
              f"{rc['f1'] > l1c['f1'] and rc['f1'] > max(l1r) and rc['bo_sot'] < min(l1r_ms)}")
    print(f"  cot khac 0, mo hinh khac thoi ky: L2 cu {A[('L2, C=1', 'cu')]['cot_list']} tb {A[('L2, C=1', 'cu')]['cot']:.1f} | L1 cu "
          f"{A[('L1, C=1', 'cu')]['cot_list']} tb {A[('L1, C=1', 'cu')]['cot']:.1f} | L1 moi {A[('L1, C=1', 'moi')]['cot_list']} tb {A[('L1, C=1', 'moi')]['cot']:.1f}")
    print(f"  cot khac 0 trong CV ngau nhien (tb 5 phan, tb 7 thuoc): L2 {A[('L2, C=1', 'cu')]['cot_cv']:.1f} | L1 {A[('L1, C=1', 'cu')]['cot_cv']:.1f}")
    # so cot la hang so trong tap huan luyen thoi ky moi (ly do L2 ra 4.066 chu khong phai 4.073)
    tr = ~old
    const = int(((M[tr].min(axis=0) == M[tr].max(axis=0))).sum())
    print(f"  so cot la hang so trong 713 bo gen thoi ky moi: {const} tren {M.shape[1]}")
print(f"   [{time.time() - t0:.0f} giay]")
