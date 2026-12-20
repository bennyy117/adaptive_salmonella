"""Dot AF: hai khuyen nghi cong lai (L1, va cat o phan vi) co doi ket luan trung tam khong.

  python code/gr1_era/part_af.py > results/gr1_era_20261208/part_af_console.txt

Dot AB da so mo hinh voi luat o ngan sach bang nhau, nhung bang L2. Day la L1, va them mot cau
chua ai hoi dem nay: luat CONG mo hinh, thay vi mo hinh THAY luat.

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_AF.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
PENS = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}

s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
Xe, Ye, serovar = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
print(f"{len(s)} bo gen noi bo | {M.shape[1]} cot | cu {int(old.sum())} | moi {int((~old).sum())}")


def top_k(p, k):
    """Mat na cho dung k diem cao nhat. Khong dung nhan nao."""
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


print("=" * 30, "AF1 va AF2 noi bo, chia theo thoi ky")
rows, extra = [], []
for pen, kw in PENS.items():
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            p = LogisticRegression(**kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
            r = K.rule_pred(Xfam, cat_sua, d)[te]
            t = y[te] == 1
            khop = top_k(p, int(r.sum()))                   # khop ngan sach cua luat
            pv = top_k(p, int(round(t.mean() * len(te))))    # cat o phan vi ti le khang that
            row = dict(phat=pen, thuoc=d, thoi_ky=e, n=len(te), R=int(t.sum()),
                       goi_luat=int(r.sum()),
                       FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                       FN_05=int((t & (p < .5)).sum()), FP_05=int((~t & (p >= .5)).sum()),
                       FN_khop=int((t & ~khop).sum()), FP_khop=int((~t & khop).sum()),
                       FN_pv=int((t & ~pv).sum()), FP_pv=int((~t & pv).sum()))
            # hop luat va mo hinh: giu moi o luat goi khang, them k o diem cao nhat trong nhom luat goi nhay
            for mult, lab in ((1, "k1"), (5, "k5")):
                k = mult * int((~t & r).sum())
                neg = np.where(~r)[0]
                add = neg[top_k(p[neg], k)] if len(neg) else np.array([], int)
                u = r.copy(); u[add] = True
                row[f"FN_hop_{lab}"] = int((t & ~u).sum()); row[f"FP_hop_{lab}"] = int((~t & u).sum())
                row[f"k_{lab}"] = k
                if pen == "L1" and mult == 5:
                    vot = t & ~r & u
                    extra.append(dict(thuoc=d, thoi_ky=e, k=k, vot=int(vot.sum()),
                                      luat_bo_sot=int((t & ~r).sum())))
            rows.append(row)
A = pd.DataFrame(rows)
A.to_csv(OUT / "af_internal.csv", index=False)
pd.DataFrame(extra).to_csv(OUT / "af_union_recovered.csv", index=False)
COLS = ["FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop", "FP_khop", "FN_pv", "FP_pv",
        "FN_hop_k1", "FP_hop_k1", "FN_hop_k5", "FP_hop_k5"]
g = A.groupby(["phat", "thoi_ky"]).agg(R=("R", "sum"), **{c: (c, "sum") for c in COLS})
for n in ("luat", "05", "khop", "pv", "hop_k1", "hop_k5"):
    g[f"bo_sot_{n}"] = (g[f"FN_{n}"] / g.R).round(4)
print(g[["R"] + [f"bo_sot_{n}" for n in ("luat", "05", "khop", "pv", "hop_k1", "hop_k5")]].to_string())
print("\nso o bao nham:")
print(g[["FP_luat", "FP_05", "FP_khop", "FP_pv", "FP_hop_k1", "FP_hop_k5"]].to_string())

ok1 = all(g.at[("L1", e), "FN_khop"] > g.at[("L1", e), "FN_luat"] for e in ("cu", "moi"))
print(f"\nAF1 du doan: L1 khop ngan sach van bo sot nhieu hon luat o ca hai chieu -> "
      f"cu {int(g.at[('L1','cu'),'FN_khop'])} so voi {int(g.at[('L1','cu'),'FN_luat'])}, "
      f"moi {int(g.at[('L1','moi'),'FN_khop'])} so voi {int(g.at[('L1','moi'),'FN_luat'])} -> "
      f"{'dat' if ok1 else 'TRUOT'}")
pv_cu = float(g.at[("L1", "cu"), "bo_sot_pv"])
print(f"AF2 du doan: L1 cat o phan vi o thoi ky cu cach 0,1041 khong qua 0,02 -> {pv_cu:.4f}, "
      f"lech {abs(pv_cu - 0.1041):.4f} -> {'dat' if abs(pv_cu - 0.1041) <= 0.02 else 'TRUOT'}")
vot_k1 = int(g.at[("L1", "cu"), "FN_luat"] - g.at[("L1", "cu"), "FN_hop_k1"])
print(f"AF3 du doan: hop o ngan sach k bang so bao nham cua luat vot duoi 8 tren "
      f"{int(g.at[('L1','cu'),'FN_luat'])} o -> vot {vot_k1} o -> {'dat' if vot_k1 < 8 else 'TRUOT'}")

print("=" * 30, "AF4 cac o cua 18 bo gen khang ma trong gene khong thay gi")
t_gen = C.genome_table(s)
khong_thay = t_gen.index[t_gen.nFN.values > 0]
print(f"{len(khong_thay)} bo gen | o thoi ky cu {int((s.year.reindex(khong_thay) <= 2016).sum())}")
rows2 = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        p = LogisticRegression(**PENS["L1"]).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        r = K.rule_pred(Xfam, cat_sua, d)[te]
        t = y[te] == 1
        la_kt = s.index[te].isin(khong_thay)
        k = 5 * int((~t & r).sum())
        neg = np.where(~r)[0]
        add = neg[top_k(p[neg], k)] if len(neg) else np.array([], int)
        u = r.copy(); u[add] = True
        rows2.append(dict(thuoc=d, thoi_ky=e, o_kt=int((t & la_kt).sum()),
                          luat_bo_sot_kt=int((t & la_kt & ~r).sum()),
                          hop_vot_kt=int((t & la_kt & ~r & u).sum()),
                          o_khac=int((t & ~la_kt).sum()),
                          luat_bo_sot_khac=int((t & ~la_kt & ~r).sum()),
                          hop_vot_khac=int((t & ~la_kt & ~r & u).sum())))
B = pd.DataFrame(rows2)
B.to_csv(OUT / "af_unexplained_cells.csv", index=False)
h = B.groupby("thoi_ky").sum(numeric_only=True)
print(h.to_string())
vot_kt = int(h.at["cu", "hop_vot_kt"]); bs_kt = int(h.at["cu", "luat_bo_sot_kt"])
print(f"AF4 du doan: hop o ngan sach gap nam vot duoi mot nua so o kháng cua 18 bo gen ay -> "
      f"vot {vot_kt} tren {bs_kt} o -> {'dat' if vot_kt < 0.5 * bs_kt else 'TRUOT'}")

print("=" * 30, "AF5 cohort ngoai, 30 cot ho gene, L1 so voi L2")
SEROVARS = sorted(serovar.dropna().unique())
rows3 = []
for pen, kw in PENS.items():
    for d in K.DRUGS:
        y_all = Ye[d].dropna()
        for held in SEROVARS:
            te = y_all.index[serovar.reindex(y_all.index) == held]
            if len(te) == 0:
                continue
            yte = y_all.loc[te].astype(int).to_numpy()
            if yte.sum() < 10 or (1 - yte).sum() < 10:
                continue
            tr = y_all.index[serovar.reindex(y_all.index) != held]
            ytr = y_all.loc[tr].astype(int).to_numpy()
            if len(np.unique(ytr)) < 2:
                continue
            p = LogisticRegression(**kw).fit(Xe.loc[tr], ytr).predict_proba(Xe.loc[te])[:, 1]
            r = K.rule_pred(Xe.loc[te], cat_sua, d)
            t = yte == 1
            khop = top_k(p, int(r.sum()))
            rows3.append(dict(phat=pen, thuoc=d, serovar=held, R=int(t.sum()),
                              FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                              FN_khop=int((t & ~khop).sum()), FP_khop=int((~t & khop).sum()),
                              FN_05=int((t & (p < .5)).sum())))
D = pd.DataFrame(rows3)
D.to_csv(OUT / "af_external.csv", index=False)
k = D.groupby("phat").agg(o=("R", "size"), R=("R", "sum"), FN_luat=("FN_luat", "sum"),
                          FN_khop=("FN_khop", "sum"), FP_khop=("FP_khop", "sum"),
                          FN_05=("FN_05", "sum"))
k["bo_sot_khop"] = (k.FN_khop / k.R).round(4); k["bo_sot_luat"] = (k.FN_luat / k.R).round(4)
print(k.to_string())
lech = abs(int(k.at["L1", "FN_khop"]) - int(k.at["L2", "FN_khop"]))
print(f"AF5 du doan: L1 va L2 khop ngan sach lech duoi 5 o -> {lech} o -> "
      f"{'dat' if lech < 5 else 'TRUOT'}")
