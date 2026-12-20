"""Kiem toan era_pu, C2, C3, C4, C6: muc phat thoi ky, luat so voi cac nhanh hoc, 109 va 80 o.

  /c/Python313/python.exe code/gr1_audit/audit_era_pu_02_c2_c3_c4_c6.py > results/gr1_audit_20261208/era_pu_02_c2_c3_c4_c6_console.txt

Ban goc: code/gr1_era/part_p.py, part_p6.py, part_s.py (va console tuong ung).
Duong doc lap: bo nap rieng (audit_era_pu_load.py), vong cham diem tu viet, khong goi cat.py / common.py.
  A. nhanh khac thoi ky (tat dinh) cho ca hai khong gian dac trung, hai chieu.
  B. nhanh ngau nhien voi DUNG 10 hat cua part_s (1000..1009, cung cach rut hoan vi) -> phai ra dung bang S.
  C. nhanh ngau nhien voi 10 cach chia TU VIET (phan tang theo nhan va thoi ky, hat 7000..7009).
  D. doi chung cat co (tap huan luyen ngau nhien, cat xuong dung co cua thoi ky kia), 10 hat, GOP theo o.
  E. dung lai mot lan chia cua part_p (hat 20261208, cung trinh tu rut so) -> +0,1732 la thong ke nao.
  F. bootstrap theo BO GEN (cac o cua mot bo gen khong doc lap) cho khoang cach gop.
  G. luat tra gene theo thoi ky (C3), danh muc sua va danh muc goc, so voi tung nhanh hoc, gop va tung thuoc.
  H. 109 o mo hinh danh roi va luat bat duoc bao nhieu (C4), do nhay voi nguong va voi diem sat 0,5.
"""
import csv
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
D = L.load()
old = D["old"]; n = len(old)
FEATS = {"accessory 4.073 cot": D["X"][:, D["band"]].astype(np.float64), "ho gene 30 cot": D["F"].astype(np.float64)}
ERA = {"cu": old, "moi": ~old}
OKM = {d: ~np.isnan(D["Y"][d]) for d in L.PRIMARY}
YI = {d: np.where(OKM[d], D["Y"][d], 0).astype(int) for d in L.PRIMARY}
t0 = time.time()


def fitp(Xm, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(C=1.0, max_iter=3000).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]


def count(d, e, p, thr=0.5):
    """Dem tren tap kiem = bo gen co nhan cua thuoc d trong thoi ky e. p la mang do dai n."""
    m = OKM[d] & ERA[e]
    assert not np.isnan(p[m]).any(), (d, e)
    t = YI[d] == 1
    call = p >= thr
    return dict(n=int(m.sum()), R=int((m & t).sum()), FN=int((m & t & ~call).sum()),
                FP=int((m & ~t & call).sum()), TP=int((m & t & call).sum()))


def pooled(cs):
    R = sum(c["R"] for c in cs); FN = sum(c["FN"] for c in cs); FP = sum(c["FP"] for c in cs)
    TP = sum(c["TP"] for c in cs)
    return dict(R=R, FN=FN, FP=FP, TP=TP, bo_sot=FN / R, f1=2 * TP / (2 * TP + FN + FP),
                tb_thuoc=float(np.mean([c["FN"] / c["R"] for c in cs])),
                f1_tb_thuoc=float(np.mean([2 * c["TP"] / max(2 * c["TP"] + c["FN"] + c["FP"], 1) for c in cs])))


# ------------------------------------------------------------------ A
print("=" * 30, "A. nhanh khac thoi ky (khong co hat nao)")
P_CROSS = {}
for fname, Xm in FEATS.items():
    P_CROSS[fname] = {}
    for d in L.PRIMARY:
        p = np.full(n, np.nan)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p[te] = fitp(Xm, tr, te, YI[d])
        P_CROSS[fname][d] = p
CROSS = {}
for fname in FEATS:
    for e in ("cu", "moi"):
        cs = [count(d, e, P_CROSS[fname][d]) for d in L.PRIMARY]
        CROSS[(fname, e)] = pooled(cs)
        g = CROSS[(fname, e)]
        print(f"  {fname}, kiem tren {e}: R {g['R']} FN {g['FN']} FP {g['FP']} TP {g['TP']} | bo sot gop {g['bo_sot']:.4f} "
              f"| F1 gop {g['f1']:.4f} | bo sot tb 7 thuoc {g['tb_thuoc']:.4f} | FN tung thuoc {[c['FN'] for c in cs]}")
print("  ban goc (part_p/part_s): accessory cu 109/413 FP 19, moi 84/508 FP 87; ho gene cu 39/413, moi 32/508")
print(f"   [{time.time() - t0:.0f} giay]")


def random_cv(Xm, d, perm):
    """perm: hoan vi cac chi so co nhan; phan f = perm[f::5] (dung cach cua ban goc)."""
    idx = np.sort(perm)
    p = np.full(n, np.nan)
    for f in range(5):
        te = perm[f::5]; tr = np.setdiff1d(idx, te)
        p[te] = fitp(Xm, tr, te, YI[d])
    return p


def summarize(tag, P_RAND_SEEDS, fname):
    """P_RAND_SEEDS: danh sach dict thuoc -> du doan. In bang nhu part_s."""
    out = {}
    for e in ("cu", "moi"):
        rows = [pooled([count(d, e, P[d]) for d in L.PRIMARY]) for P in P_RAND_SEEDS]
        c = CROSS[(fname, e)]
        gap = [c["bo_sot"] - r["bo_sot"] for r in rows]
        gap_d = [c["tb_thuoc"] - r["tb_thuoc"] for r in rows]
        out[e] = dict(rows=rows, gap=gap, gap_d=gap_d)
        print(f"  [{tag}] {fname}, kiem tren {e}: bo sot ngau nhien tb {np.mean([r['bo_sot'] for r in rows]):.4f} "
              f"({min(r['bo_sot'] for r in rows):.4f} toi {max(r['bo_sot'] for r in rows):.4f}) | khac thoi ky {c['bo_sot']:.4f} "
              f"| khoang cach GOP {np.mean(gap):+.4f} ({min(gap):+.4f} toi {max(gap):+.4f}) "
              f"| khoang cach TB THEO THUOC {np.mean(gap_d):+.4f} ({min(gap_d):+.4f} toi {max(gap_d):+.4f}) "
              f"| so hat co khoang cach gop <= 0: {int(sum(g <= 0 for g in gap))} | FN ngau nhien tung hat {[r['FN'] for r in rows]}")
    return out


# ------------------------------------------------------------------ B
print("=" * 30, "B. nhanh ngau nhien, DUNG 10 hat cua part_s (default_rng(1000 + hat), hoan vi theo thu tu 7 thuoc)")
RAND_S = {}
for fname, Xm in FEATS.items():
    seeds = []
    for seed in range(10):
        rng = np.random.default_rng(1000 + seed)
        P = {}
        for d in L.PRIMARY:
            perm = rng.permutation(np.where(OKM[d])[0])
            P[d] = random_cv(Xm, d, perm)
        seeds.append(P)
    RAND_S[fname] = seeds
SUM_S = {fname: summarize("hat cua S", RAND_S[fname], fname) for fname in FEATS}
print("  ban goc (part_s_console): accessory cu +0.1150 (+0.0969 toi +0.1259), tb thuoc +0.1610 (+0.1298 toi +0.1811);")
print("     accessory moi +0.0057 (-0.0118 toi +0.0157); ho gene cu +0.0136 (+0.0121 toi +0.0145); ho gene moi +0.0238 (+0.0217 toi +0.0276)")
print(f"   [{time.time() - t0:.0f} giay]")


# ------------------------------------------------------------------ C
def my_perm(d, seed):
    """Cach chia TU VIET: phan tang theo (nhan, thoi ky). Tra 'hoan vi' sao cho perm[f::5] la phan f."""
    g = np.random.default_rng(seed)
    idx = np.where(OKM[d])[0]
    strata = YI[d][idx] * 2 + old[idx].astype(int)
    order = []
    for sv in np.unique(strata):
        order.extend(g.permutation(idx[strata == sv]).tolist())
    # xep lien tiep cac tang roi cat vong tron: moi phan nhan gan dung 1/5 cua moi tang
    return np.array(order)


print("=" * 30, "C. nhanh ngau nhien, 10 cach chia TU VIET (phan tang theo nhan x thoi ky, hat 7000..7009)")
RAND_M = {}
for fname, Xm in FEATS.items():
    seeds = []
    for seed in range(7000, 7010):
        P = {d: random_cv(Xm, d, my_perm(d, seed * 10 + k)) for k, d in enumerate(L.PRIMARY)}
        seeds.append(P)
    RAND_M[fname] = seeds
SUM_M = {fname: summarize("hat tu viet", RAND_M[fname], fname) for fname in FEATS}
print(f"   [{time.time() - t0:.0f} giay]")

# ------------------------------------------------------------------ D
print("=" * 30, "D. doi chung cat co, 10 hat (8000..8009), GOP theo o")
print("   (tap kiem = thoi ky E chia 5 phan; tap huan luyen = mau ngau nhien tu ca hai thoi ky, tru phan dang kiem,")
print("    cat xuong dung so bo gen cua thoi ky kia: 713 khi kiem tren cu, 454 khi kiem tren moi)")
for fname, Xm in FEATS.items():
    res = {e: [] for e in ("cu", "moi")}
    for seed in range(8000, 8010):
        g = np.random.default_rng(seed)
        P = {e: {} for e in ("cu", "moi")}
        for d in L.PRIMARY:
            idx = np.where(OKM[d])[0]
            for e in ("cu", "moi"):
                te = np.where(OKM[d] & ERA[e])[0]
                n_other = int((OKM[d] & ~ERA[e]).sum())
                p = np.full(n, np.nan)
                sub = g.permutation(te)
                for f in range(5):
                    te_f = sub[f::5]
                    pool = np.setdiff1d(idx, te_f)
                    tr_f = g.choice(pool, size=min(n_other, len(pool)), replace=False)
                    p[te_f] = fitp(Xm, tr_f, te_f, YI[d])
                P[e][d] = p
        for e in ("cu", "moi"):
            res[e].append(pooled([count(d, e, P[e][d]) for d in L.PRIMARY]))
    for e in ("cu", "moi"):
        c = CROSS[(fname, e)]
        ms = [r["bo_sot"] for r in res[e]]
        gap = [c["bo_sot"] - m for m in ms]
        full = np.mean([r["bo_sot"] for r in SUM_S[fname][e]["rows"]])
        print(f"  {fname}, kiem tren {e}: bo sot cat co tb {np.mean(ms):.4f} ({min(ms):.4f} toi {max(ms):.4f}) "
              f"| khac thoi ky {c['bo_sot']:.4f} | khoang cach GOP so voi cat co {np.mean(gap):+.4f} "
              f"({min(gap):+.4f} toi {max(gap):+.4f}) | phan do co tap huan luyen (cat co tru du co) {np.mean(ms) - full:+.4f} "
              f"| FN cat co tung hat {[r['FN'] for r in res[e]]}")
print(f"   [{time.time() - t0:.0f} giay]")

# ------------------------------------------------------------------ E
print("=" * 30, "E. dung lai MOT lan chia cua part_p (default_rng(20261208), cung trinh tu rut so), accessory")
rng = np.random.default_rng(20261208)
Xm = FEATS["accessory 4.073 cot"]
P_rand, P_match = {}, {"cu": {}, "moi": {}}
for d in L.PRIMARY:
    idx = np.where(OKM[d])[0]
    perm = rng.permutation(idx)
    P_rand[d] = random_cv(Xm, d, perm)
    for e in ("cu", "moi"):
        te = np.where(OKM[d] & ERA[e])[0]
        n_other = int((OKM[d] & ~ERA[e]).sum())
        p = np.full(n, np.nan)
        sub = rng.permutation(te)
        for f in range(5):
            te_f = sub[f::5]
            pool = np.setdiff1d(idx, te_f)
            tr_f = rng.choice(pool, size=min(n_other, len(pool)), replace=False)
            p[te_f] = fitp(Xm, tr_f, te_f, YI[d])
        P_match[e][d] = p
for e in ("cu", "moi"):
    r = pooled([count(d, e, P_rand[d]) for d in L.PRIMARY])
    m = pooled([count(d, e, P_match[e][d]) for d in L.PRIMARY])
    c = CROSS[("accessory 4.073 cot", e)]
    print(f"  kiem tren {e}: ngau nhien FN {r['FN']} gop {r['bo_sot']:.4f} tb thuoc {r['tb_thuoc']:.4f} | cat co FN {m['FN']} gop "
          f"{m['bo_sot']:.4f} tb thuoc {m['tb_thuoc']:.4f} | khac thoi ky FN {c['FN']} gop {c['bo_sot']:.4f} tb thuoc {c['tb_thuoc']:.4f}")
    print(f"     khoang cach so voi ngau nhien: TB THEO THUOC {c['tb_thuoc'] - r['tb_thuoc']:+.4f} | GOP {c['bo_sot'] - r['bo_sot']:+.4f}"
          f" || so voi cat co: tb theo thuoc {c['tb_thuoc'] - m['tb_thuoc']:+.4f} | gop {c['bo_sot'] - m['bo_sot']:+.4f}")
print("  ban goc (part_p_console): cu ngau nhien 56 (0.1356; tb thuoc 0.1497), cat co 74 (0.1792; 0.1814), khac thoi ky 109 (0.2639; 0.3229)")
print("     P1 +0.1732 va +0.1415 la TRUNG BINH THEO THUOC cua mot lan chia")
print(f"   [{time.time() - t0:.0f} giay]")

# ------------------------------------------------------------------ F
print("=" * 30, "F. bootstrap theo bo gen cho khoang cach gop (mo hinh giu nguyen, chi lay mau lai tap kiem)")
g = np.random.default_rng(99)
B = 4000
for fname in FEATS:
    for e in ("cu", "moi"):
        m_e = ERA[e]
        ids_e = np.where(m_e)[0]
        Rg = np.zeros(n); fn_c = np.zeros(n); fn_r = np.zeros(n)
        for d in L.PRIMARY:
            t = OKM[d] & (YI[d] == 1)
            Rg += t
            fn_c += t & (np.nan_to_num(P_CROSS[fname][d], nan=1.0) < 0.5)
            fn_r += np.mean([t & (np.nan_to_num(P[d], nan=1.0) < 0.5) for P in RAND_S[fname]], axis=0)
        Rg, fn_c, fn_r = Rg[ids_e], fn_c[ids_e], fn_r[ids_e]
        point = (fn_c.sum() - fn_r.sum()) / Rg.sum()
        draws = g.integers(0, len(ids_e), size=(B, len(ids_e)))
        stat = (fn_c[draws].sum(axis=1) - fn_r[draws].sum(axis=1)) / Rg[draws].sum(axis=1)
        lo, hi = np.percentile(stat, [2.5, 97.5])
        n_gen_R = int((Rg > 0).sum())
        worse = int((fn_c > fn_r + 1e-9).sum()); better = int((fn_c < fn_r - 1e-9).sum())
        print(f"  {fname}, kiem tren {e}: khoang cach gop {point:+.4f} | bootstrap 95% theo bo gen [{lo:+.4f}; {hi:+.4f}] "
              f"| {n_gen_R} bo gen co it nhat mot o khang (trung binh {Rg.sum() / max(n_gen_R, 1):.2f} o khang moi bo gen) "
              f"| bo gen bi bo sot nhieu hon khi vuot thoi ky {worse}, it hon {better}")
print(f"   [{time.time() - t0:.0f} giay]")

# ------------------------------------------------------------------ G
print("=" * 30, "G. luat tra gene theo thoi ky (C3)")
RULE = {}
for cname, cat in (("danh muc SUA", L.CAT_SUA), ("danh muc GOC", L.CAT_GOC)):
    for e in ("cu", "moi"):
        cs = [count(d, e, L.rule_call(D, d, cat).astype(float)) for d in L.PRIMARY]
        g_ = pooled(cs)
        RULE[(cname, e)] = (g_, cs)
        print(f"  luat, {cname}, {e}: R {g_['R']} FN {g_['FN']} FP {g_['FP']} TP {g_['TP']} | bo sot gop {g_['bo_sot']:.4f} "
              f"| F1 gop {g_['f1']:.4f} | F1 tb 7 thuoc {g_['f1_tb_thuoc']:.4f} | FN tung thuoc {[c['FN'] for c in cs]} "
              f"FP tung thuoc {[c['FP'] for c in cs]}")
print("  ban goc: luat cu FN 29 FP 4 F1 0.9588 | moi FN 9 FP 7 F1 0.9842")
print("  so voi tung nhanh hoc (F1 gop; nhanh ngau nhien = trung binh, nho nhat, lon nhat qua 10 hat cua S):")
for fname in FEATS:
    for e in ("cu", "moi"):
        rule_f1 = RULE[("danh muc SUA", e)][0]["f1"]
        c = CROSS[(fname, e)]
        rr = [r["f1"] for r in SUM_S[fname][e]["rows"]] + [r["f1"] for r in SUM_M[fname][e]["rows"]]
        print(f"    {fname}, {e}: luat {rule_f1:.4f} | khac thoi ky {c['f1']:.4f} | ngau nhien tb {np.mean(rr):.4f} "
              f"(20 cach chia, lon nhat {max(rr):.4f}) | luat hon ca hai: {rule_f1 > c['f1'] and rule_f1 > max(rr)}")
print("  tung thuoc, F1 cua luat so voi nhanh hoc tot nhat (trong: khac thoi ky va trung binh 10 hat ngau nhien, hai khong gian):")
n_lose = 0
for e in ("cu", "moi"):
    for k, d in enumerate(L.PRIMARY):
        c = RULE[("danh muc SUA", e)][1][k]
        f_rule = 2 * c["TP"] / max(2 * c["TP"] + c["FN"] + c["FP"], 1)
        best, who = -1, ""
        for fname in FEATS:
            cc = count(d, e, P_CROSS[fname][d])
            f_c = 2 * cc["TP"] / max(2 * cc["TP"] + cc["FN"] + cc["FP"], 1)
            f_r = float(np.mean([2 * x["TP"] / max(2 * x["TP"] + x["FN"] + x["FP"], 1)
                                 for x in (count(d, e, P[d]) for P in RAND_S[fname])]))
            for val, nm in ((f_c, fname + " khac thoi ky"), (f_r, fname + " ngau nhien")):
                if val > best:
                    best, who = val, nm
        flag = "LUAT THUA" if best > f_rule else "luat hon"
        n_lose += best > f_rule
        print(f"    {e} {d}: luat F1 {f_rule:.4f} (FN {c['FN']}, FP {c['FP']}) | nhanh hoc tot nhat {best:.4f} ({who}) -> {flag}")
print(f"  so o (thoi ky x thuoc) ma mot nhanh hoc hon luat ve F1: {n_lose} tren 14")
print(f"   [{time.time() - t0:.0f} giay]")

# ------------------------------------------------------------------ H
print("=" * 30, "H. 109 o mo hinh accessory danh roi khi doan nguoc ve thoi ky cu, luat bat duoc bao nhieu (C4)")
tot = dict(miss=0, caught=0, rule_miss=0, R=0, near=0, zero_fam=0)
rows_out = []
for d in L.PRIMARY:
    m = OKM[d] & old
    t = YI[d] == 1
    p = P_CROSS["accessory 4.073 cot"][d]
    rule = L.rule_call(D, d)
    miss = m & t & (p < 0.5)
    caught = miss & rule
    near = miss & (p >= 0.4)
    nfam = D["F"].sum(axis=1)
    tot["miss"] += int(miss.sum()); tot["caught"] += int(caught.sum()); tot["R"] += int((m & t).sum())
    tot["rule_miss"] += int((m & t & ~rule).sum()); tot["near"] += int(near.sum())
    tot["zero_fam"] += int((miss & (nfam == 0)).sum())
    print(f"  {d}: R {int((m & t).sum())} | mo hinh bo sot {int(miss.sum())} | trong do luat bat duoc {int(caught.sum())} "
          f"| luat bo sot {int((m & t & ~rule).sum())} | o bo sot co diem tu 0,4 toi 0,5: {int(near.sum())}")
    for i in np.where(m)[0]:
        rows_out.append([D["ids"][i], d, int(D["year"][i]), int(YI[d][i]), f"{p[i]:.6f}", int(rule[i])])
print(f"  gop: R {tot['R']} | mo hinh bo sot {tot['miss']} | luat bat duoc {tot['caught']} ({tot['caught'] / tot['miss']:.1%}) "
      f"| luat bo sot {tot['rule_miss']} | o bo sot ma bo gen khong mang ho gene nao {tot['zero_fam']} "
      f"| o bo sot co diem trong [0,4; 0,5): {tot['near']}")
print("  ban goc (part_p6_console): 109 o bo sot, luat goi dung khang o 80, tuc 73.4%; luat bo sot 29; 26 o trong ho gene")
# do nhay voi nguong
for thr in (0.3, 0.4, 0.5, 0.6):
    a = b = 0
    for d in L.PRIMARY:
        m = OKM[d] & old; t = YI[d] == 1
        miss = m & t & (P_CROSS["accessory 4.073 cot"][d] < thr)
        a += int(miss.sum()); b += int((miss & L.rule_call(D, d)).sum())
    print(f"  nguong {thr}: mo hinh bo sot {a} | luat bat duoc {b} ({b / max(a, 1):.1%})")
with open(L.OUT / "era_pu_02_cross_era_old_cells.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["genome_id", "thuoc", "nam", "y", "p_khac_thoi_ky_L2_accessory", "luat_goi_khang"])
    w.writerows(rows_out)
print(f"   [{time.time() - t0:.0f} giay]")
