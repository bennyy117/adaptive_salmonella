"""Dot FM va FN (dem thu ba muoi lam): lo hoi cuu, chuoi so hieu, va dong MLST cua nhom Z o cohort ngoai.

  /c/Python313/python.exe -P code/gr1_era/part_fm_fn.py > results/gr1_era_20261223/part_fm_fn_console.txt

Moi dinh nghia chep tu results/gr1_era_20261223/PREREGISTRATION_FM_FN.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261223"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 220)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
keys = [str(k) for k in Ye.index]
ix = {k: i for i, k in enumerate(keys)}
thuoc = [d for d in K.PRIMARY if d in Ye.columns]

# ---------- nhom Z, F, Q, P
coR = pd.Series(False, index=keys); coNhan = pd.Series(False, index=keys)
F = pd.Series(False, index=keys); Q = pd.Series(False, index=keys)
for d in thuoc:
    y = Ye[d].dropna()
    lu = K.rule_pred(Xe.loc[y.index], cat_noi, d)
    kk = [str(k) for k in y.index]; yv = y.to_numpy() > 0
    coNhan.loc[kk] = True
    coR.loc[[k for k, a in zip(kk, yv) if a]] = True
    F.loc[[k for k, a, b in zip(kk, yv, lu) if (not a) and b]] = True
    Q.loc[[k for k, a, b in zip(kk, yv, lu) if a and b]] = True
trong = pd.Series([ALS.get(k, "") == "" for k in keys], index=keys)
Z = trong & coR
P = trong & coNhan & ~coR
import os  # noqa: E402
if os.environ.get("CHAY_MU"):
    _r = np.random.default_rng(7)
    Z = pd.Series(_r.permutation(Z.to_numpy()), index=keys); F = pd.Series(_r.permutation(F.to_numpy()), index=keys)
    print("CHAY MU: nhan Z va F da bi xao tron, moi con so duoi day khong co nghia")
print(f"bo gen: {len(keys)} | Z (trong allele, co thuoc chinh khang): {int(Z.sum())} | F (co o bao nham): {int(F.sum())} | "
      f"Q: {int(Q.sum())} | P: {int(P.sum())}")

# ---------- do tre
BV = pd.read_csv(OUT / "fm_bvbrc_meta.csv", dtype=str)
EN = pd.read_csv(OUT / "fm_ena_run.tsv", sep="\t", dtype=str)
EN["nam_cb"] = pd.to_numeric(EN.first_public.str[:4], errors="coerce")
sm = EN.groupby("sample_accession").nam_cb.min()
BV = BV.drop_duplicates("genome_id").set_index("genome_id")
T = pd.DataFrame(index=keys)
T["serovar"] = [SV.get(k, "") for k in keys]
T["nam_thu"] = [nam.get(k, np.nan) for k in keys]
T["biosample"] = BV.biosample_accession.reindex(keys)
T["nam_gt"] = T.biosample.map(sm)
T["nam_cd"] = pd.to_numeric(BV.completion_date.reindex(keys).str[:4], errors="coerce")
T["nam_dung"] = T.nam_gt.fillna(T.nam_cd)
T["tre"] = T.nam_dung - T.nam_thu
T.loc[T.tre < 0, "tre"] = np.nan
T["hoi_cuu"] = T.tre >= 2
T["Z"] = Z; T["F"] = F
T.to_csv(OUT / ("fm_bo_gen_mu.csv" if os.environ.get("CHAY_MU") else "fm_bo_gen.csv"), index_label="bo_gen")
co = T[T.tre.notna()]
print(f"co do tre: {len(co)} | hoi cuu {int(co.hoi_cuu.sum())} | ngay {int((~co.hoi_cuu).sum())} | bo do tre am: "
      f"{int(((T.nam_dung - T.nam_thu) < 0).sum())}")


def mh(df, ket):
    """Mantel Haenszel tren cac tang nam co ca hai loai. Tra ve (OR, p mot phia, bang tang)."""
    rows = []; num = den = s_aE = s_v = 0.0
    for y, g in df.groupby("nam_thu"):
        a = int((g.hoi_cuu & g[ket]).sum()); b = int((g.hoi_cuu & ~g[ket]).sum())
        c = int((~g.hoi_cuu & g[ket]).sum()); d = int((~g.hoi_cuu & ~g[ket]).sum())
        n1, n0, m1, m0, n = a + b, c + d, a + c, b + d, a + b + c + d
        rows.append(dict(nam=int(y), hoi_cuu=n1, ngay=n0, ket_hoi_cuu=a, ket_ngay=c))
        if n1 == 0 or n0 == 0 or n < 2:
            continue
        num += a * d / n; den += b * c / n
        s_aE += a - n1 * m1 / n; s_v += n1 * n0 * m1 * m0 / (n * n * (n - 1))
    orr = num / den if den > 0 else (np.inf if num > 0 else np.nan)
    if s_v > 0:
        z = (abs(s_aE) - 0.5) / np.sqrt(s_v)
        p1 = norm.sf(z) if s_aE > 0 else 1 - norm.sf(z)
    else:
        p1 = np.nan
    return orr, p1, pd.DataFrame(rows)


tang = co[co.nam_thu.between(2013, 2018)]
dung = [y for y, g in tang.groupby("nam_thu") if g.hoi_cuu.any() and (~g.hoi_cuu).any()]
tang = tang[tang.nam_thu.isin(dung)]
print(f"\ntang dung duoc (2013 toi 2018, co ca hai loai): {dung} | hoi cuu {int(tang.hoi_cuu.sum())} | ngay {int((~tang.hoi_cuu).sum())}")
kq = {}
for ket in ("Z", "F"):
    orr, p1, bt = mh(tang, ket)
    kq[ket] = (orr, p1, int(tang[ket].sum()))
    print(f"\n== {ket}, Mantel Haenszel trong tang: OR {orr:.3f} | p mot phia {p1:.4f} | so bo gen {ket} trong tang {int(tang[ket].sum())}")
    print(bt.to_string(index=False))
    bt.to_csv(OUT / f"fm_tang_{ket}.csv", index=False)

a = int((co.hoi_cuu & co.Z).sum()); b = int((co.hoi_cuu & ~co.Z).sum())
c = int((~co.hoi_cuu & co.Z).sum()); d = int((~co.hoi_cuu & ~co.Z).sum())
or2, p2 = fisher_exact([[a, b], [c, d]], alternative="greater")
print(f"\n== FM2, Fisher tho moi nam: Z o hoi cuu {a} tren {a + b} ({a / max(a + b, 1):.4f}), o ngay {c} tren {c + d} "
      f"({c / max(c + d, 1):.4f}) | OR {or2:.3f} | p mot phia {p2:.6f}")
aF = int((co.hoi_cuu & co.F).sum()); cF = int((~co.hoi_cuu & co.F).sum())
print(f"   (mo ta) F o hoi cuu {aF} tren {a + b}, o ngay {cF} tren {c + d}")
print("   Z theo nam thu mau va loai (mo ta):")
print(pd.crosstab(co[co.Z].nam_thu.astype(int), co[co.Z].hoi_cuu).to_string())

# ---------- FM4, chuoi so hieu BioSample
bb = T[T.biosample.notna() & T.nam_thu.notna()].copy()
m = bb.biosample.str.extract(r"^(SAM[A-Z]+)(\d+)$")
bb["tien_to"] = m[0]; bb["so"] = pd.to_numeric(m[1], errors="coerce")
bb = bb[bb.so.notna()].reset_index().rename(columns={"index": "bo_gen"})
print(f"\nFM4: bo gen co BioSample va nam: {len(bb)} | tien to: {bb.tien_to.value_counts().to_dict()} | Z trong do: {int(bb.Z.sum())}")
p1l, p2l = [], []
for tt, g in bb.groupby("tien_to"):
    g = g.sort_values("so"); idx = g.index.to_numpy(); so = g.so.to_numpy()
    for i in range(len(g)):
        j = i + 1
        while j < len(g) and so[j] - so[i] <= 2:
            p1l += [idx[i], idx[j]]; p2l += [idx[j], idx[i]]; j += 1
P1 = np.array(p1l, dtype=int); P2 = np.array(p2l, dtype=int)
zm = bb.Z.to_numpy()


def dem_T(mask):
    if len(P1) == 0:
        return 0
    both = mask[P1] & mask[P2]
    return int(len(np.unique(P1[both])))


T_obs = dem_T(zm)
rng = np.random.default_rng(2026)
nhom_nam = [np.flatnonzero(bb.nam_thu.to_numpy() == y) for y in np.unique(bb.nam_thu.to_numpy())]
rong = np.empty(20000, dtype=int)
for r in range(20000):
    mk = np.zeros(len(bb), dtype=bool)
    for gi in nhom_nam:
        k = int(zm[gi].sum())
        if k:
            mk[rng.choice(gi, size=k, replace=False)] = True
    rong[r] = dem_T(mk)
p4 = float((rong >= T_obs).mean())
print(f"FM4: so cap lech khong qua 2 (hai chieu): {len(P1)} | T quan sat {T_obs} | rong trung binh {rong.mean():.3f}, phan vi 97,5 "
      f"{np.percentile(rong, 97.5):.0f} | p {p4:.4f}")
if T_obs:
    both = zm[P1] & zm[P2]
    print("   cap Z lien nhau:", sorted({tuple(sorted((bb.bo_gen[i], bb.bo_gen[j]))) for i, j in zip(P1[both], P2[both])}))

# ---------- FN, dong MLST
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
ST = dict(zip(meta.key, meta.mlst))
st = pd.Series([ST.get(k, np.nan) for k in keys], index=keys)
co_st = st.notna() & (st.astype(str).str.strip() != "")
L = (T.serovar + "|" + st.astype(str)).where(co_st)
print(f"\nFN: bo gen co MLST: {int(co_st.sum())} | D co MLST: {int((Z & co_st).sum())} | Q: {int((Q & co_st).sum())} | P: {int((P & co_st).sum())}")
Dk = [k for k in keys if Z[k] and co_st[k]]; Qk = [k for k in keys if Q[k] and co_st[k]]; Pk = [k for k in keys if P[k] and co_st[k]]
allk = [k for k in keys if co_st[k]]
f_l = L[allk].value_counts(normalize=True)
sv_of = T.serovar
f_ls = {s: L[[k for k in allk if sv_of[k] == s]].value_counts(normalize=True) for s in sv_of[allk].unique()}
GRID = np.round(np.arange(0, 1.0001, 0.01), 2)


def pi_mle(qv, pv):
    qv = np.asarray(qv); pv = np.asarray(pv)
    ll = [np.sum(np.log(g * qv + (1 - g) * pv)) for g in GRID]
    return float(GRID[int(np.argmax(ll))])


def phan_bo_gop(tap):
    c = L[tap].value_counts()
    return lambda l: (c.get(l, 0) + f_l.get(l, 0.0)) / (len(tap) + 1)


def phan_bo_trong(tapQ, tapP):
    cq = {s: L[[k for k in tapQ if sv_of[k] == s]].value_counts() for s in f_ls}
    cp = {s: L[[k for k in tapP if sv_of[k] == s]].value_counts() for s in f_ls}
    nq = {s: int(cq[s].sum()) for s in f_ls}; np_ = {s: int(cp[s].sum()) for s in f_ls}

    def q(l, s):
        if nq[s] == 0 or np_[s] == 0:
            return f_ls[s].get(l, 0.0)
        return (cq[s].get(l, 0) + f_ls[s].get(l, 0.0)) / (nq[s] + 1)

    def p(l, s):
        if nq[s] == 0 or np_[s] == 0:
            return f_ls[s].get(l, 0.0)
        return (cp[s].get(l, 0) + f_ls[s].get(l, 0.0)) / (np_[s] + 1)
    return q, p


def uoc(tapD, tapQ, tapP, ban):
    if ban == "gop":
        qf, pf = phan_bo_gop(tapQ), phan_bo_gop(tapP)
        return pi_mle([qf(L[k]) for k in tapD], [pf(L[k]) for k in tapD])
    qf, pf = phan_bo_trong(tapQ, tapP)
    return pi_mle([qf(L[k], sv_of[k]) for k in tapD], [pf(L[k], sv_of[k]) for k in tapD])


rngF = np.random.default_rng(2026)
ketqua = {}
for ban in ("trong", "gop"):
    pi = uoc(Dk, Qk, Pk, ban)
    bs = []
    for _ in range(2000):
        dd = list(rngF.choice(Dk, size=len(Dk), replace=True))
        bs.append(uoc(dd, Qk, Pk, ban))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    dq, dp = [], []
    for _ in range(200):
        if ban == "gop":
            rq = list(rngF.choice(Qk, size=len(Dk), replace=False)); rp = list(rngF.choice(Pk, size=len(Dk), replace=False))
        else:
            rq, rp = [], []
            for k in Dk:
                cq_ = [x for x in Qk if sv_of[x] == sv_of[k] and x not in rq]
                cp_ = [x for x in Pk if sv_of[x] == sv_of[k] and x not in rp]
                if cq_:
                    rq.append(str(rngF.choice(cq_)))
                if cp_:
                    rp.append(str(rngF.choice(cp_)))
        sq, sp = set(rq), set(rp)
        dq.append(uoc(rq, [x for x in Qk if x not in sq], Pk, ban))
        dp.append(uoc(rp, Qk, [x for x in Pk if x not in sp], ban))
    mq, mp = float(np.median(dq)), float(np.median(dp))
    hl = (mq >= 0.80) and (mp <= 0.20)
    ketqua[ban] = dict(pi=pi, lo=float(lo), hi=float(hi), mq=mq, mp=mp, hieu_luc=hl)
    print(f"FN {ban}: pi {pi:.2f} [{lo:.2f}; {hi:.2f}] | doi chung: trung vi rut tu Q {mq:.2f}, rut tu P {mp:.2f} | hieu luc {hl}")
pd.DataFrame(ketqua).T.to_csv(OUT / "fn_pi.csv", index_label="ban")
print("D theo serovar:", pd.Series([sv_of[k] for k in Dk]).value_counts().to_dict())
print("D theo dong (serovar|MLST):"); print(pd.Series([L[k] for k in Dk]).value_counts().to_string())

# ---------- cham
print("\n" + "=" * 30 + " cham du doan")
oZ, pZ, nZ = kq["Z"]; oF, pF, nF = kq["F"]
nh, nn = int(tang.hoi_cuu.sum()), int((~tang.hoi_cuu).sum())
rongFM = nh < 100 or nn < 100
if rongFM or nZ < 5:
    print(f"FM1 (tin 35): KHONG PHAI PHEP THU | hoi cuu {nh}, ngay {nn}, Z {nZ}")
else:
    print(f"FM1 (tin 35): {'DAT' if (oZ > 1 and pZ < 0.05) else 'TRUOT'} | OR {oZ:.3f}, p {pZ:.4f}")
nZco = int(co.Z.sum())
if nZco < 8:
    print(f"FM2 (tin 70): KHONG PHAI PHEP THU | Z co do tre {nZco}")
else:
    print(f"FM2 (tin 70): {'DAT' if (or2 > 1 and p2 < 0.05) else 'TRUOT'} | OR {or2:.3f}, p {p2:.6f}")
if rongFM or nF < 5:
    print(f"FM3 (tin 60): KHONG PHAI PHEP THU | hoi cuu {nh}, ngay {nn}, F {nF}")
else:
    print(f"FM3 (tin 60): {'DAT' if (oF <= 1.5 or pF >= 0.05) else 'TRUOT'} | OR {oF:.3f}, p {pF:.4f}")
if int(bb.Z.sum()) < 8:
    print(f"FM4 (tin 30): KHONG PHAI PHEP THU | Z co BioSample {int(bb.Z.sum())}")
else:
    print(f"FM4 (tin 30): {'DAT' if p4 < 0.05 else 'TRUOT'} | T {T_obs}, rong {rong.mean():.3f}, p {p4:.4f}")
if len(Dk) < 10:
    for m_ in ("FN1 (tin 40)", "FN2 (tin 55)", "FN3 (tin 75)", "FN4 (tin 70)"):
        print(f"{m_}: KHONG PHAI PHEP THU | D co MLST {len(Dk)}")
else:
    t, g = ketqua["trong"], ketqua["gop"]
    print(f"FN1 (tin 40): {'DAT' if t['hieu_luc'] else 'TRUOT'} | Q {t['mq']:.2f}, P {t['mp']:.2f}")
    print(f"FN2 (tin 55): " + (("DAT" if t["pi"] <= 0.50 else "TRUOT") + f" | pi {t['pi']:.2f}" if t["hieu_luc"] else "KHONG PHAI PHEP THU | doi chung khong dat"))
    print(f"FN3 (tin 75): {'DAT' if g['hieu_luc'] else 'TRUOT'} | Q {g['mq']:.2f}, P {g['mp']:.2f}")
    print(f"FN4 (tin 70): " + (("DAT" if g["pi"] <= 0.50 else "TRUOT") + f" | pi {g['pi']:.2f}" if g["hieu_luc"] else "KHONG PHAI PHEP THU | doi chung khong dat"))
