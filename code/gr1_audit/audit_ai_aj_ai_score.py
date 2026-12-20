"""Kiem toan doc lap dot AI, buoc 2: cham bon menh de C1 toi C4 tu cac dong da tinh lai.

  python code/gr1_audit/audit_ai_aj_ai_score.py > results/gr1_audit_20261208/ai_aj_ai_score_console.txt

Doc: results/gr1_audit_20261208/ai_aj_ai_rows_0_10.csv (10 hat chot truoc, tinh lai doc lap) va, neu
co, cac tep ai_aj_ai_rows_<a>_<b>.csv voi a >= 10 (hat phu, KHONG chot truoc, chi de xem phu thuoc hat).
So voi: ai_branches.csv, ai_precision_recall.csv, ai_by_drug.csv va part_ai_console.txt cua ban goc.
"""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import audit_ai_aj_common as A  # noqa: E402

A.utf8()
NHANH = ["du_co", "cat_co", "vuot"]
RECALLS = [50, 70, 80, 90, 95, 99]
DAI = [(0, 50), (50, 70), (70, 80), (80, 90), (90, 100)]

T = pd.read_csv(A.OUT / "ai_aj_ai_rows_0_10.csv")
G = pd.read_csv(A.ERA / "ai_branches.csv")
phu = sorted(f for f in A.OUT.glob("ai_aj_ai_rows_*_*.csv") if f.name != "ai_aj_ai_rows_0_10.csv")
P = pd.concat([pd.read_csv(f) for f in phu], ignore_index=True) if phu else None
if P is not None:
    assert not P.duplicated(["phat", "thuoc", "hat"]).any() and P.hat.min() >= 10
print(f"dong tinh lai: {len(T)} | dong ban goc: {len(G)} | hat phu: {0 if P is None else P.hat.nunique()}")

# ------------------------------------------------------------------ 0. so tung o voi ai_branches.csv
print("\n" + "=" * 100)
print("0. SO TUNG DONG voi ai_branches.csv (140 dong, 31 cot so)")
j = G.merge(T, on=["phat", "thuoc", "hat"], suffixes=("_goc", "_toi"), validate="one_to_one")
lech = {c: float(np.abs(j[c + "_goc"].to_numpy(float) - np.round(j[c + "_toi"].to_numpy(float), 4)).max())
        for c in G.columns if c not in ("phat", "thuoc", "hat")}
print(f"lech tuyet doi lon nhat tren moi cot, sau khi lam tron 4 chu so: {max(lech.values()):.6f}")
print("so cap diem trung nhau trong mot o (n - so gia tri khac nhau), lon nhat theo nhanh:",
      {nh: int(T[f'n_diem_trung_{nh}'].max()) for nh in NHANH})


def tb_hat(df, cols):
    """Trung binh theo thuoc trong tung hat (moi thuoc nang nhu nhau)."""
    return df.groupby("hat")[cols].mean()


def mo_ta(x):
    x = np.asarray(x, float)
    se = x.std(ddof=1) / np.sqrt(len(x))
    return (f"tb {x.mean():+.4f} | sd giua hat {x.std(ddof=1):.4f} | se cua tb {se:.4f} | "
            f"p10 {np.percentile(x, 10):+.4f} p90 {np.percentile(x, 90):+.4f} | "
            f"min {x.min():+.4f} max {x.max():+.4f} | so hat duong {int((x > 0).sum())}/{len(x)}")


# ------------------------------------------------------------------ C1
print("\n" + "=" * 100)
print("C1. AUC tut 0,0132, AP tut 0,0239, ti so 55 phan tram (L2, cat co tru vuot)")
for pen in ("L2", "L1"):
    m = tb_hat(T[T.phat == pen], [f"{k}_{b}" for k in ("ap", "auc") for b in NHANH])
    print(f"[{pen}] trung binh 10 hat:", {c: round(float(v), 4) for c, v in m.mean().items()})
    kc_ap = m.ap_cat_co - m.ap_vuot; kc_auc = m.auc_cat_co - m.auc_vuot
    print(f"   khoang cach AP : {mo_ta(kc_ap)}")
    print(f"   khoang cach AUC: {mo_ta(kc_auc)}")
    print(f"   ti so AUC/AP cua hai trung binh: {kc_auc.mean() / kc_ap.mean():.4f}")
    if pen == "L2":
        ts = (kc_auc / kc_ap).to_numpy()
        print(f"   ti so AUC/AP TUNG HAT: {np.round(ts, 2).tolist()}  (min {ts.min():.2f}, max {ts.max():.2f})")
        print(f"   so hat co ti so duoi 0,5 (tuc AI2 'dat' neu chi co hat ay): {int((ts < 0.5).sum())}/10")
        # bootstrap tren hat cho ti so cua hai trung binh
        rg = np.random.default_rng(1)
        a_, b_ = kc_auc.to_numpy(), kc_ap.to_numpy()
        i = rg.integers(0, 10, (20000, 10))
        r = a_[i].mean(1) / b_[i].mean(1)
        print(f"   bootstrap tren 10 hat cho ti so: khoang 95% [{np.percentile(r, 2.5):.3f}; "
              f"{np.percentile(r, 97.5):.3f}] | xac suat ti so duoi 0,5: {(r < 0.5).mean():.3f}")
print("   kiem tra: ba nhanh doc CUNG tap kiem (cung n, cung R moi thuoc), nen ti le khang cua tap kiem")
print("   giong het nhau giua cac nhanh:")
print("   " + T[T.phat == "L2"].groupby("thuoc")[["n", "R"]].agg(["min", "max"]).to_string().replace("\n", "\n   "))
if P is not None:
    for pen in ("L2", "L1"):
        allp = pd.concat([T[T.phat == pen], P[P.phat == pen]])
        m = tb_hat(allp, [f"{k}_{b}" for k in ("ap", "auc") for b in NHANH])
        kc_ap = m.ap_cat_co - m.ap_vuot; kc_auc = m.auc_cat_co - m.auc_vuot
        print(f"   [{pen}, {len(m)} hat = 10 chot truoc + {len(m) - 10} phu] AP {mo_ta(kc_ap)}")
        print(f"   [{pen}, {len(m)} hat] AUC {mo_ta(kc_auc)} | ti so {kc_auc.mean() / kc_ap.mean():.4f}")
        rg = np.random.default_rng(1)
        a_, b_ = kc_auc.to_numpy(), kc_ap.to_numpy()
        i = rg.integers(0, len(a_), (20000, len(a_)))
        r = a_[i].mean(1) / b_[i].mean(1)
        print(f"   [{pen}, {len(m)} hat] bootstrap tren hat cho ti so: 95% [{np.percentile(r, 2.5):.3f}; "
              f"{np.percentile(r, 97.5):.3f}] | P(ti so < 0,5) = {(r < 0.5).mean():.3f}")
        mp = tb_hat(P[P.phat == pen], [f"{k}_{b}" for k in ("ap", "auc") for b in NHANH])
        print(f"   [{pen}, chi {len(mp)} hat phu] AP {(mp.ap_cat_co - mp.ap_vuot).mean():+.4f} | "
              f"AUC {(mp.auc_cat_co - mp.auc_vuot).mean():+.4f} | ti so "
              f"{(mp.auc_cat_co - mp.auc_vuot).mean() / (mp.ap_cat_co - mp.ap_vuot).mean():.4f}")

# ------------------------------------------------------------------ C2
print("\n" + "=" * 100)
print("C2. 'Toan bo khoang cach nam o recall tu 0,9 tro len' (L2)")
G2 = pd.read_csv(A.ERA / "ai_precision_recall.csv")
for pen in ("L2", "L1"):
    sub = T[T.phat == pen]
    print(f"[{pen}] precision cao nhat tai recall >= r, trung binh 7 thuoc roi 10 hat:")
    print("   recall | du co  | cat co | vuot   | kc     | ban goc kc | kc tung hat: p10; p90 | so hat kc>0 | se cua tb")
    for rc in RECALLS:
        m = tb_hat(sub, [f"pr{rc}_{b}" for b in NHANH])
        kc = m[f"pr{rc}_cat_co"] - m[f"pr{rc}_vuot"]
        goc = float(G2[(G2.phat == pen) & (np.isclose(G2.recall, rc / 100))].kc.iloc[0])
        print(f"   {rc / 100:.2f}   | {m[f'pr{rc}_du_co'].mean():.4f} | {m[f'pr{rc}_cat_co'].mean():.4f} | "
              f"{m[f'pr{rc}_vuot'].mean():.4f} | {kc.mean():+.4f} | {goc:+.4f}    | "
              f"{np.percentile(kc, 10):+.4f}; {np.percentile(kc, 90):+.4f}      | {int((kc > 0).sum())}/10        | "
              f"{kc.std(ddof=1) / np.sqrt(10):.4f}")
    if pen == "L2":
        m = tb_hat(sub, [f"pr{rc}_{b}" for rc in (50, 95) for b in NHANH])
        k50 = float((m.pr50_cat_co - m.pr50_vuot).mean()); k95 = float((m.pr95_cat_co - m.pr95_vuot).mean())
        print(f"   kc tai 0,50 khong lam tron: {k50:.6f} | tai 0,95: {k95:.6f} | ti so khong lam tron: "
              f"{k95 / k50:.1f} lan (ban goc chia hai so da lam tron: 188,2)")
        kc50 = (m.pr50_cat_co - m.pr50_vuot).to_numpy()
        print(f"   kc tai 0,50 tung hat: {np.round(kc50, 4).tolist()}")

print("\n   TACH AP THEO DAI RECALL (tong cac dai = AP; phep tach chinh xac, khong xap xi):")
for pen in ("L2", "L1"):
    sub = T[T.phat == pen]
    cols = [f"apdai_{lo}_{hi}_{b}" for lo, hi in DAI for b in NHANH]
    m = tb_hat(sub, cols + [f"ap_{b}" for b in NHANH])
    # kiem tra tong cac dai = AP
    for b in NHANH:
        tong = sum(m[f"apdai_{lo}_{hi}_{b}"] for lo, hi in DAI)
        assert np.allclose(tong, m[f"ap_{b}"], atol=1e-9), "tong cac dai khac AP"
    tong_kc = float((m.ap_cat_co - m.ap_vuot).mean())
    print(f"[{pen}] khoang cach AP (cat co tru vuot) = {tong_kc:+.4f}, chia theo dai recall:")
    luy = 0.0
    for lo, hi in DAI:
        kc = m[f"apdai_{lo}_{hi}_cat_co"] - m[f"apdai_{lo}_{hi}_vuot"]
        luy += float(kc.mean())
        print(f"   recall ({lo / 100:.2f}; {hi / 100:.2f}]: {kc.mean():+.5f} = {kc.mean() / tong_kc:6.1%} cua khoang cach | "
              f"p10 {np.percentile(kc, 10):+.5f} p90 {np.percentile(kc, 90):+.5f} | hat duong {int((kc > 0).sum())}/10 | "
              f"kc precision trung binh trong dai {kc.mean() / ((hi - lo) / 100):+.4f}")
    d90 = m["apdai_90_100_cat_co"] - m["apdai_90_100_vuot"]
    duoi = (m.ap_cat_co - m.ap_vuot) - d90
    print(f"   => phan nam o recall TREN 0,9: {d90.mean() / tong_kc:.1%} | phan nam o recall TU 0,9 TRO XUONG: "
          f"{duoi.mean() / tong_kc:.1%} ({duoi.mean():+.5f}; tung hat p10 {np.percentile(duoi, 10):+.5f}, "
          f"p90 {np.percentile(duoi, 90):+.5f}, hat duong {int((duoi > 0).sum())}/10)")
    if P is not None:
        allp = pd.concat([sub, P[P.phat == pen]])
        m6 = tb_hat(allp, cols + [f"ap_{b}" for b in NHANH])
        t6 = float((m6.ap_cat_co - m6.ap_vuot).mean())
        ph = [float((m6[f"apdai_{lo}_{hi}_cat_co"] - m6[f"apdai_{lo}_{hi}_vuot"]).mean()) for lo, hi in DAI]
        print(f"   [{len(m6)} hat] khoang cach AP {t6:+.4f}; chia theo dai: " +
              " | ".join(f"({lo / 100:.1f};{hi / 100:.1f}] {v / t6:.1%}" for (lo, hi), v in zip(DAI, ph)))
        for rc in RECALLS:
            mm = tb_hat(allp, [f"pr{rc}_{b}" for b in NHANH])
            kc = mm[f"pr{rc}_cat_co"] - mm[f"pr{rc}_vuot"]
            print(f"   [{len(m6)} hat] kc precision tai recall {rc / 100:.2f}: {kc.mean():+.4f} "
                  f"(se {kc.std(ddof=1) / np.sqrt(len(kc)):.4f}, hat duong {int((kc > 0).sum())}/{len(kc)})")

print("\n   recall ma luat va mo hinh thuc su van hanh o thoi ky cu (gop 7 thuoc, 413 o khang):")
for pen in ("L2", "L1"):
    g = T[T.phat == pen].groupby("hat").agg(R=("R", "sum"), FN_luat=("FN_luat", "sum"),
                                             **{f"FN_khop_{b}": (f"FN_khop_{b}", "sum") for b in NHANH})
    print(f"   [{pen}] luat: recall {1 - g.FN_luat.mean() / g.R.mean():.4f} | o ngan sach bang luat: du co "
          f"{1 - g.FN_khop_du_co.mean() / g.R.mean():.4f}, cat co {1 - g.FN_khop_cat_co.mean() / g.R.mean():.4f}, "
          f"vuot {1 - g.FN_khop_vuot.mean() / g.R.mean():.4f}")

# ------------------------------------------------------------------ C3
print("\n" + "=" * 100)
print("C3. O ngan sach bang luat, voi L1, vuot thoi ky bo sot IT hon cat co 1,5 o")
for pen in ("L2", "L1"):
    sub = T[T.phat == pen]
    g = sub.groupby("hat").agg(R=("R", "sum"), FN_luat=("FN_luat", "sum"),
                               **{f"FN_khop_{b}": (f"FN_khop_{b}", "sum") for b in NHANH},
                               **{f"FN_khop_xau_{b}": (f"FN_khop_xau_{b}", "sum") for b in NHANH},
                               **{f"FN_khop_tot_{b}": (f"FN_khop_tot_{b}", "sum") for b in NHANH},
                               **{f"FN_khop_kv_{b}": (f"FN_khop_kv_{b}", "sum") for b in NHANH},
                               **{f"FN_khop_tunglop_{b}": (f"FN_khop_tunglop_{b}", "sum")
                                  for b in ("du_co", "cat_co")})
    print(f"[{pen}] luat {int(g.FN_luat.mean())} o | du co {g.FN_khop_du_co.mean():.1f} | cat co "
          f"{g.FN_khop_cat_co.mean():.1f} | vuot {g.FN_khop_vuot.mean():.1f} (tren {int(g.R.mean())} o khang)")
    kc = (g.FN_khop_vuot - g.FN_khop_cat_co)
    print(f"   vuot tru cat co, tung hat: {kc.astype(int).tolist()}")
    print(f"   {mo_ta(kc)}")
    se = kc.std(ddof=1) / np.sqrt(len(kc))
    print(f"   khoang t 95% cho trung binh tren 10 hat: [{kc.mean() - 2.262 * se:+.2f}; {kc.mean() + 2.262 * se:+.2f}] o")
    hoa = (g[[f"FN_khop_xau_{b}" for b in NHANH]].to_numpy() - g[[f"FN_khop_tot_{b}" for b in NHANH]].to_numpy())
    print(f"   pha hoa o bien ngan sach: chenh (xau nhat tru tot nhat) lon nhat tren moi hat va nhanh = {int(hoa.max())} o")
    kc_tl = g.FN_khop_vuot - g.FN_khop_tunglop_cat_co
    print(f"   do nhay, ngan sach chia theo TUNG LOP cho nhanh cat co (bo chenh hieu chinh giua 5 mo hinh): "
          f"cat co {g.FN_khop_tunglop_cat_co.mean():.1f} | du co {g.FN_khop_tunglop_du_co.mean():.1f} | "
          f"vuot tru cat co {kc_tl.mean():+.1f} (p10 {np.percentile(kc_tl, 10):+.1f}; p90 {np.percentile(kc_tl, 90):+.1f})")
    print("   theo thuoc (trung binh 10 hat): " + " | ".join(
        f"{d} {r.FN_khop_vuot - r.FN_khop_cat_co:+.1f}" for d, r in
        sub.groupby("thuoc")[["FN_khop_vuot", "FN_khop_cat_co"]].mean().iterrows()))
    if P is not None:
        allp = pd.concat([sub, P[P.phat == pen]])
        g6 = allp.groupby("hat").agg(**{f"FN_khop_{b}": (f"FN_khop_{b}", "sum") for b in NHANH})
        kc6 = g6.FN_khop_vuot - g6.FN_khop_cat_co
        se6 = kc6.std(ddof=1) / np.sqrt(len(kc6))
        print(f"   [{len(g6)} hat] du co {g6.FN_khop_du_co.mean():.1f} | cat co {g6.FN_khop_cat_co.mean():.1f} | "
              f"vuot {g6.FN_khop_vuot.mean():.1f} | vuot tru cat co {kc6.mean():+.2f} (se {se6:.2f}; "
              f"khoang 95% [{kc6.mean() - 1.96 * se6:+.2f}; {kc6.mean() + 1.96 * se6:+.2f}]; "
              f"hat co kc am {int((kc6 < 0).sum())}, bang khong {int((kc6 == 0).sum())}, duong {int((kc6 > 0).sum())})")
        gp = P[P.phat == pen].groupby("hat").agg(**{f"FN_khop_{b}": (f"FN_khop_{b}", "sum") for b in NHANH})
        print(f"   [chi {len(gp)} hat phu] vuot tru cat co {(gp.FN_khop_vuot - gp.FN_khop_cat_co).mean():+.2f}")

# ------------------------------------------------------------------ C4
print("\n" + "=" * 100)
print("C4. AI1: khoang bootstrap cua khoang cach AP voi L1 la [+0,0002; +0,0049], cham TRUOT")
# chep dung dong chay cua bo sinh so ban goc: default_rng(20261208); L2 ap, L2 auc, L1 ap, L1 auc;
# moi luot 2.000 lan goi integers(0, 70, 70); thu tu dong = thuoc (thu tu PRIMARY) roi hat
thu_tu = {d: i for i, d in enumerate(A.PRIMARY)}
rng = np.random.default_rng(20261208)
boot = {}
for pen in ("L2", "L1"):
    sub = T[T.phat == pen].copy()
    sub["o"] = sub.thuoc.map(thu_tu)
    sub = sub.sort_values(["o", "hat"]).reset_index(drop=True)
    for k in ("ap", "auc"):
        v = (sub[f"{k}_cat_co"] - sub[f"{k}_vuot"]).to_numpy()
        bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(2000)])
        boot[(pen, k)] = (v, bs)
        print(f"   {pen} {k.upper()}: {v.mean():+.4f} [{np.percentile(bs, 10):+.4f}; {np.percentile(bs, 90):+.4f}] "
              f"(95%: [{np.percentile(bs, 2.5):+.4f}; {np.percentile(bs, 97.5):+.4f}])")
v, bs = boot[("L1", "ap")]
lo, hi = np.percentile(bs, 10), np.percentile(bs, 90)
print(f"   => L1 AP, dung thong ke da chot (bootstrap tren cap, phan vi 10 va 90, hat 20261208): "
      f"[{lo:+.6f}; {hi:+.6f}] -> {'chua so khong' if lo <= 0 <= hi else 'KHONG chua so khong -> AI1 TRUOT'}")
print(f"   ban goc in: [+0.0002; +0.0049] -> TRUOT")

# (a) nhieu Monte Carlo cua chinh phep bootstrap: doi hat cua bo sinh so
los = []
for sd in range(1000):
    r2 = np.random.default_rng(sd)
    b2 = v[r2.integers(0, len(v), (2000, len(v)))].mean(1)
    los.append(np.percentile(b2, 10))
los = np.array(los)
print(f"   (a) doi hat bootstrap, 1.000 hat khac, moi hat 2.000 lan: can duoi tb {los.mean():+.6f}, "
      f"sd {los.std():.6f}, min {los.min():+.6f}, max {los.max():+.6f} | so hat cho can duoi <= 0: "
      f"{int((los <= 0).sum())}/1000")
r3 = np.random.default_rng(123)
big = np.concatenate([v[r3.integers(0, len(v), (100000, len(v)))].mean(1) for _ in range(10)])
print(f"   (a') bootstrap 1.000.000 lan (gan nhu khong con nhieu): [{np.percentile(big, 10):+.6f}; "
      f"{np.percentile(big, 90):+.6f}] | xap xi chuan: tb {v.mean():+.6f} -/+ 1,2816 x {v.std() / np.sqrt(len(v)):.6f} = "
      f"[{v.mean() - 1.2816 * v.std() / np.sqrt(len(v)):+.6f}; {v.mean() + 1.2816 * v.std() / np.sqrt(len(v)):+.6f}]")
# (b) tu so da lam tron trong ai_branches.csv
subg = G[G.phat == "L1"].copy(); subg["o"] = subg.thuoc.map(thu_tu)
subg = subg.sort_values(["o", "hat"]).reset_index(drop=True)
vg = (subg.ap_cat_co - subg.ap_vuot).to_numpy()
print(f"   (b) cung phep tinh tren ai_branches.csv (da lam tron 4 chu so): tb {vg.mean():+.6f}")
# (c) don vi lay mau khac: theo hat (10 cum), theo thuoc (7 cum)
W = T[T.phat == "L1"].assign(kc=lambda d: d.ap_cat_co - d.ap_vuot).pivot(index="hat", columns="thuoc", values="kc")
W = W[A.PRIMARY]
r4 = np.random.default_rng(7)
th = W.mean(axis=1).to_numpy(); tt = W.mean(axis=0).to_numpy()
bh = th[r4.integers(0, 10, (200000, 10))].mean(1)
bt = tt[r4.integers(0, 7, (200000, 7))].mean(1)
print(f"   (c1) khoang phan vi 10 va 90 GIUA 10 hat (cach dot AC that su dung): [{np.percentile(th, 10):+.4f}; "
      f"{np.percentile(th, 90):+.4f}]  <- do rai cua MOT hat, khong phai sai so cua trung binh")
print(f"   (c2) bootstrap theo CUM HAT (10 cum, moi cum 7 thuoc), phan vi 10 va 90 cua trung binh: "
      f"[{np.percentile(bh, 10):+.4f}; {np.percentile(bh, 90):+.4f}] | 95%: [{np.percentile(bh, 2.5):+.4f}; "
      f"{np.percentile(bh, 97.5):+.4f}]")
se_h = th.std(ddof=1) / np.sqrt(10)
print(f"        khoang t cho trung binh tren hat: 80% [{th.mean() - 1.383 * se_h:+.4f}; {th.mean() + 1.383 * se_h:+.4f}] | "
      f"95% [{th.mean() - 2.262 * se_h:+.4f}; {th.mean() + 2.262 * se_h:+.4f}]")
print(f"   (c3) bootstrap theo CUM THUOC (7 cum, moi cum 10 hat), phan vi 10 va 90: "
      f"[{np.percentile(bt, 10):+.4f}; {np.percentile(bt, 90):+.4f}] | 95%: [{np.percentile(bt, 2.5):+.4f}; "
      f"{np.percentile(bt, 97.5):+.4f}]")
print(f"        khoang cach AP theo thuoc (tb 10 hat): " + " | ".join(f"{d} {x:+.4f}" for d, x in zip(A.PRIMARY, tt)))
print(f"        so thuoc co khoang cach duong: {int((tt > 0).sum())}/7")
print(f"   (c4) phan ra phuong sai cua 70 gia tri: sd tong {v.std():.4f} | sd giua thuoc {tt.std():.4f} | "
      f"sd giua hat (cua tb theo thuoc) {th.std():.4f} | sd du trong thuoc (tb) "
      f"{np.sqrt(((W - W.mean(axis=0)) ** 2).to_numpy().mean()):.4f}")
if P is not None:
    allp = pd.concat([T[T.phat == "L1"], P[P.phat == "L1"]])
    m6 = allp.assign(kc=lambda d: d.ap_cat_co - d.ap_vuot).groupby("hat").kc.mean()
    se6 = m6.std(ddof=1) / np.sqrt(len(m6))
    print(f"   (d) them hat: L1 khoang cach AP tren {len(m6)} hat = {m6.mean():+.5f} (se {se6:.5f}; khoang 80% "
          f"[{m6.mean() - 1.2816 * se6:+.5f}; {m6.mean() + 1.2816 * se6:+.5f}]; 95% "
          f"[{m6.mean() - 1.96 * se6:+.5f}; {m6.mean() + 1.96 * se6:+.5f}])")
    mp = P[P.phat == "L1"].assign(kc=lambda d: d.ap_cat_co - d.ap_vuot).groupby("hat").kc.mean()
    sep = mp.std(ddof=1) / np.sqrt(len(mp))
    print(f"       chi {len(mp)} hat phu (doc lap voi 10 hat chot truoc): {mp.mean():+.5f} (se {sep:.5f}; 95% "
          f"[{mp.mean() - 1.96 * sep:+.5f}; {mp.mean() + 1.96 * sep:+.5f}])")
    # bootstrap tren cap (hat, thuoc) nhu da chot nhung voi 60 hat
    v6 = (allp.ap_cat_co - allp.ap_vuot).to_numpy()
    r5 = np.random.default_rng(20261208)
    b6 = v6[r5.integers(0, len(v6), (20000, len(v6)))].mean(1)
    print(f"       bootstrap tren cap (hat, thuoc) voi {len(m6)} hat: [{np.percentile(b6, 10):+.5f}; "
          f"{np.percentile(b6, 90):+.5f}] | 95% [{np.percentile(b6, 2.5):+.5f}; {np.percentile(b6, 97.5):+.5f}]")
