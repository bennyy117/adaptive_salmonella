"""Kiem toan doc lap dot AJ: C5 (Spearman giua so ca khang huan luyen va ti le bo sot) va C6 (luat
canh bao 288 -> 131, luon dung luat 28, no dung 2 tren 24 o, noi bo khong no).

  python code/gr1_audit/audit_ai_aj_aj.py > results/gr1_audit_20261208/ai_aj_aj_console.txt

Duong di doc lap: nap thang tep tho, tu chia nua theo trung vi nam, tu huan luyen, tu dem; Spearman
viet tay tren hang trung binh. Khong goi cat.py, common.py, cohort.py. Bootstrap cua ban goc duoc
chep dung dong chay bo sinh so (default_rng(20261208), cot n_duong di dau) de so tung con so, roi
them cac phep thu ma ban goc khong lam.
"""
import sys
import itertools
import warnings
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import audit_ai_aj_common as A  # noqa: E402

warnings.filterwarnings("ignore")
A.utf8()
N_MIN_NUA, N_MIN_R, K_CHOT = 80, 10, 10
KS = [5, 10, 20, 50]
PHAT = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}
CHIEU = ("huan muon kiem som", "huan som kiem muon")

F, Y, SRC, serovar, nam = A.nap_ngoai()
print(f"{len(F)} bo gen ngoai | {F.shape[1]} cot ho | co nam {int(nam.notna().sum())} | "
      f"khoa trung: {int(F.index.duplicated().sum())}")
assert (F.index == Y.index).all() and (F.index == serovar.index).all() and (F.index == nam.index).all()
Xn = F.to_numpy()
sv = serovar.to_numpy(); nm = nam.to_numpy()

# ---------------------------------------------------------------- chia nua trong tung serovar
nua = {}
print("\nserovar | n co nam | trung vi | nua som | nua muon | du dieu kien")
for s_ in sorted(pd.unique(serovar.dropna())):
    m = (sv == s_) & ~np.isnan(nm)
    if m.sum() < 2 * N_MIN_NUA:
        print(f"  {s_:12s} {int(m.sum()):4d}  (duoi {2 * N_MIN_NUA})"); continue
    med = float(np.median(nm[m]))
    som = m & (nm <= med); muon = m & (nm > med)
    du = min(som.sum(), muon.sum()) >= N_MIN_NUA
    print(f"  {s_:12s} {int(m.sum()):4d}  {med:.1f}  {int(som.sum()):4d}  {int(muon.sum()):4d}  {'co' if du else 'khong'}")
    if du:
        nua[s_] = (som, muon)
print(f"{len(nua)} serovar du dieu kien: {list(nua)}")


def o(pen, s_, chieu, d, loc_kiem=True, nhan_kiem=None, kw=None):
    """Cham mot o (serovar, chieu, thuoc). Tra dict hoac None neu khong qua bo loc cua ban goc.

    loc_kiem=False: bo bo loc phia tap kiem (10 khang va 10 nhay), giu moi o co tap kiem khac rong;
    mo hinh mot lop thi du doan hang so nhu fit_predict cua part_ai.py (goi khang neu ti le >= 0,5).
    nhan_kiem='MIC': chi cham tren o kiem co nhan do MIC.
    """
    som, muon = nua[s_]
    tr_m, te_m = (muon, som) if chieu == CHIEU[0] else (som, muon)
    co = Y[d].notna().to_numpy()
    tr = np.where(tr_m & co)[0]; te = np.where(te_m & co)[0]
    if nhan_kiem is not None:
        te = te[(SRC[d].to_numpy()[te] == nhan_kiem)]
    ytr = Y[d].to_numpy()[tr].astype(int); yte = Y[d].to_numpy()[te].astype(int)
    if loc_kiem:
        if yte.sum() < N_MIN_R or (1 - yte).sum() < N_MIN_R:
            return None
        if len(np.unique(ytr)) < 2 or len(tr) < 50:
            return None
    else:
        if len(te) == 0 or len(tr) == 0:
            return None
    if len(np.unique(ytr)) < 2:
        p = np.full(len(te), float(ytr.mean()))
    else:
        p = LogisticRegression(**(kw or PHAT[pen])).fit(Xn[tr], ytr).predict_proba(Xn[te])[:, 1]
    t = yte == 1
    r = A.luat(F.iloc[te], A.CAT_SUA, d)
    r_goc = A.luat(F.iloc[te], A.CAT_GOC, d)
    ntr = nm[tr]
    gt, dem = np.unique(ntr, return_counts=True)
    ngu = SRC[d].to_numpy()[te]
    return dict(phat=pen, serovar=s_, chieu=chieu, thuoc=d, n_tr=len(tr), n_te=len(te), R=int(t.sum()),
                n_duong=int(ytr.sum()), ti_le_huan=float(ytr.mean()), so_nam=len(gt),
                phan_nam_lon=float(dem.max() / dem.sum()), ti_le_kiem=float(t.mean()),
                FN_mh=int((t & (p < .5)).sum()), FN_luat=int((t & ~r).sum()),
                FP_mh=int((~t & (p >= .5)).sum()), FP_luat=int((~t & r).sum()),
                FN_luat_dmgoc=int((t & ~r_goc).sum()),
                R_MIC=int((t & (ngu == "MIC")).sum()), n_te_MIC=int((ngu == "MIC").sum()),
                FN_mh_MIC=int((t & (p < .5) & (ngu == "MIC")).sum()),
                FN_luat_MIC=int((t & ~r & (ngu == "MIC")).sum()),
                n_tr_MIC=int((SRC[d].to_numpy()[tr] == "MIC").sum()),
                n_goi_mh=int((p >= .5).sum()))


rows = [o(pen, s_, c, d) for pen in PHAT for s_ in nua for c in CHIEU for d in A.PRIMARY]
T = pd.DataFrame([r for r in rows if r is not None])
T["bo_sot_mh"] = T.FN_mh / T.R
T["bo_sot_luat"] = T.FN_luat / T.R
T.to_csv(A.OUT / "ai_aj_aj_cells.csv", index=False)
L2 = T[T.phat == "L2"].reset_index(drop=True)
L1 = T[T.phat == "L1"].reset_index(drop=True)
print(f"\n{len(L2)} o moi hinh phat (ban goc: 24)")

# ---------------------------------------------------------------- 0. so tung o voi ban goc
print("\n" + "=" * 100)
print("0. SO TUNG O voi aj_dau_hieu.csv va ag_external_era.csv")
G = pd.read_csv(A.ERA / "aj_dau_hieu.csv")
khoa = ["phat", "serovar", "chieu", "thuoc"]
j = G.merge(T, on=khoa, suffixes=("_goc", "_toi"), how="outer", indicator=True)
print("ghep:", j._merge.value_counts().to_dict())
for c in ["n_tr", "n_te", "R", "n_duong", "so_nam", "FN_mh", "FN_luat", "FP_mh", "FP_luat"]:
    print(f"   {c:8s} so o lech: {int((j[c + '_goc'] != j[c + '_toi']).sum())}")
for c in ["ti_le_huan", "phan_nam_lon", "ti_le_kiem", "bo_sot_mh", "bo_sot_luat"]:
    print(f"   {c:12s} lech lon nhat sau lam tron: {np.abs(j[c + '_goc'] - j[c + '_toi'].round(4)).max():.6f}")
AG = pd.read_csv(A.ERA / "ag_external_era.csv")
AG = AG[AG.nhan.str.startswith("trong serovar")]
j2 = AG.merge(T, on=khoa, how="outer", indicator=True)
print("ghep voi ag_external_era.csv:", j2._merge.value_counts().to_dict(),
      "| FN_vuot khac FN_mh:", int((j2.FN_vuot != j2.FN_mh).sum()),
      "| FN_luat khac:", int((j2.FN_luat_x != j2.FN_luat_y).sum()))
print(L2[["serovar", "chieu", "thuoc", "n_tr", "n_duong", "R", "FN_mh", "FN_luat", "bo_sot_mh",
          "R_MIC", "n_te_MIC", "n_te", "n_tr_MIC"]].round(4).to_string(index=False))

# ---------------------------------------------------------------- C5
print("\n" + "=" * 100)
print("C5. Spearman(n_duong, ti le bo sot cua mo hinh L2) tren 24 o = -0,7645 [-0,9085; -0,4891]")
x = L2.n_duong.to_numpy(float); yv = L2.bo_sot_mh.to_numpy(float); yv4 = np.round(yv, 4)
print(f"   Spearman viet tay, ti le chinh xac: {A.spearman_tay(x, yv):+.4f} | ti le lam tron 4 chu so nhu ban goc: "
      f"{A.spearman_tay(x, yv4):+.4f}")
# chep dung bootstrap cua ban goc (cot n_duong la cot dau tien trong dong chay)
rng = np.random.default_rng(20261208)
bs = []
for _ in range(2000):
    i = rng.integers(0, len(L2), len(L2))
    if x[i].std() > 0:
        bs.append(A.spearman_tay(x[i], yv4[i]))
bs = np.array(bs)
print(f"   bootstrap tren 24 o nhu ban goc (hat 20261208, 2.000 lan, {int(np.isnan(bs).sum())} lan khong xac dinh): "
      f"[{np.nanpercentile(bs, 2.5):+.4f}; {np.nanpercentile(bs, 97.5):+.4f}]")
print(f"   so cap hoa: n_duong co {len(x) - len(np.unique(x))} gia tri lap, ti le bo sot co {len(yv) - len(np.unique(yv))} "
      f"gia tri lap ({int((yv == 0).sum())} o co ti le bang 0)")

print("\n   (a) cac o KHONG doc lap: 24 o den tu", L2.serovar.nunique(), "serovar va",
      L2.groupby(["serovar", "chieu"]).ngroups, "cap (serovar, chieu); so o moi serovar:",
      L2.serovar.value_counts().to_dict())
dup = L2.duplicated(["serovar", "chieu", "n_tr", "n_duong", "R", "FN_mh"], keep=False)
print("       o trung nhau hoan toan ve (n_tr, n_duong, R, FN_mh) trong cung (serovar, chieu):")
print("       " + L2[dup][["serovar", "chieu", "thuoc", "n_tr", "n_duong", "R", "FN_mh"]].to_string(index=False).replace("\n", "\n       "))
# AXO va FOX cua Heidelberg: nhan co trung nhau tung bo gen khong
hm = (sv == "Heidelberg")
a_, f_ = Y["AXO"].to_numpy()[hm], Y["FOX"].to_numpy()[hm]
ca = ~np.isnan(a_) & ~np.isnan(f_)
print(f"       Heidelberg: nhan AXO va FOX giong nhau o {int((a_[ca] == f_[ca]).sum())}/{int(ca.sum())} bo gen co ca hai nhan")
kd = ~L2.duplicated(["serovar", "chieu", "n_tr", "n_duong", "R", "FN_mh"], keep="first")
print(f"       bo o trung (con {int(kd.sum())} o): Spearman {A.spearman_tay(x[kd], yv[kd]):+.4f}")

print("   (b) bo tung serovar:")
for s_ in L2.serovar.unique():
    m = (L2.serovar != s_).to_numpy()
    print(f"       bo {s_:12s} (con {int(m.sum())} o): Spearman {A.spearman_tay(x[m], yv[m]):+.4f}")
print("       chi trong tung serovar:")
for s_ in L2.serovar.unique():
    m = (L2.serovar == s_).to_numpy()
    if m.sum() >= 4:
        print(f"       chi {s_:12s} ({int(m.sum())} o): Spearman {A.spearman_tay(x[m], yv[m]):+.4f}")

# bootstrap theo cum
def boot_cum(nhom, B=20000, seed=11):
    g = np.random.default_rng(seed)
    ten = pd.unique(nhom); vt = [np.where(nhom == t_)[0] for t_ in ten]
    out = []
    for _ in range(B):
        ch = g.integers(0, len(ten), len(ten))
        i = np.concatenate([vt[c] for c in ch])
        out.append(A.spearman_tay(x[i], yv[i]) if (x[i].std() > 0 and yv[i].std() > 0) else np.nan)
    return np.array(out)

for ten, nhom in (("serovar (5 cum)", L2.serovar.to_numpy()),
                  ("serovar x chieu (8 cum)", (L2.serovar + " | " + L2.chieu).to_numpy())):
    b = boot_cum(nhom)
    print(f"   (c) bootstrap theo cum {ten}: 95% [{np.nanpercentile(b, 2.5):+.4f}; {np.nanpercentile(b, 97.5):+.4f}] | "
          f"lan khong xac dinh {np.isnan(b).mean():.1%} | ti le lan co rho > -0,5: {np.nanmean(b > -0.5):.3f} | rho >= 0: {np.nanmean(b >= 0):.3f}")
g2 = np.random.default_rng(5)
pm = np.array([A.spearman_tay(x, g2.permutation(yv)) for _ in range(20000)])
rho = A.spearman_tay(x, yv)
print(f"   (d) hoan vi 20.000 lan (coi 24 o la doi cho duoc): p hai phia = {(np.abs(pm) >= abs(rho)).mean():.5f}")
# hoan vi theo cum serovar x chieu la khong lam duoc gon; thay bang trung binh trong cum
gm = L2.groupby(["serovar", "chieu"]).agg(n_duong=("n_duong", "median"), FN=("FN_mh", "sum"), R=("R", "sum"))
gm["bs"] = gm.FN / gm.R
print(f"   (e) gop ve 8 cap (serovar, chieu): n_duong trung vi so voi ti le bo sot gop: Spearman "
      f"{A.spearman_tay(gm.n_duong, gm.bs):+.4f} (8 diem)")
print("       " + gm.round(4).to_string().replace("\n", "\n       "))
gs = L2.groupby("serovar").agg(n_duong=("n_duong", "median"), FN=("FN_mh", "sum"), R=("R", "sum"))
gs["bs"] = gs.FN / gs.R
print(f"       gop ve 5 serovar: Spearman {A.spearman_tay(gs.n_duong, gs.bs):+.4f} (5 diem)")

print("   (f) cac dau hieu va bien gay nhieu (Spearman voi ti le bo sot L2):")
L2["lech_ti_le"] = (L2.ti_le_kiem - L2.ti_le_huan)
L2["ti_so_ti_le"] = L2.ti_le_kiem / L2.ti_le_huan
for c in ["n_duong", "ti_le_huan", "n_tr", "so_nam", "phan_nam_lon", "lech_ti_le", "ti_so_ti_le", "R", "ti_le_kiem"]:
    print(f"       {c:14s} {A.spearman_tay(L2[c], yv):+.4f}   | voi n_duong: {A.spearman_tay(L2[c], x):+.4f}")


def rieng(a, b, c):
    rab, rac, rbc = A.spearman_tay(a, b), A.spearman_tay(a, c), A.spearman_tay(b, c)
    return (rab - rac * rbc) / np.sqrt((1 - rac ** 2) * (1 - rbc ** 2))

print(f"       Spearman rieng (n_duong, bo sot | ti_so_ti_le) = {rieng(x, yv, L2.ti_so_ti_le):+.4f} ; "
      f"(ti_so_ti_le, bo sot | n_duong) = {rieng(L2.ti_so_ti_le.to_numpy(), yv, x):+.4f}")
print(f"       Spearman rieng (n_duong, bo sot | ti_le_huan) = {rieng(x, yv, L2.ti_le_huan):+.4f}")
m22 = (L2.serovar != "Anatum").to_numpy()
print(f"       khong co Anatum (22 o): n_duong {A.spearman_tay(x[m22], yv[m22]):+.4f} | ti_so_ti_le "
      f"{A.spearman_tay(L2.ti_so_ti_le[m22], yv[m22]):+.4f} | ti_le_huan {A.spearman_tay(L2.ti_le_huan[m22], yv[m22]):+.4f}")

x1 = L1.n_duong.to_numpy(float); y1 = L1.bo_sot_mh.to_numpy(float)
print(f"   (g) cung phep tinh voi L1 (nhanh phu): Spearman {A.spearman_tay(x1, y1):+.4f} | khong co Anatum: "
      f"{A.spearman_tay(x1[m22], y1[m22]):+.4f} | so o L1 co ti le bo sot bang 0: {int((y1 == 0).sum())}/24")
g3 = np.random.default_rng(20261208)
b1 = []
for _ in range(2000):
    i = g3.integers(0, 24, 24)
    if x1[i].std() > 0 and y1[i].std() > 0:
        b1.append(A.spearman_tay(x1[i], y1[i]))
print(f"       L1 bootstrap tren o: [{np.percentile(b1, 2.5):+.4f}; {np.percentile(b1, 97.5):+.4f}]")

print("   (h) nguon nhan cua tap kiem trong 24 o (L2):")
print(f"       o khang kiem: {int(L2.R.sum())} | trong do nhan do MIC: {int(L2.R_MIC.sum())} "
      f"({L2.R_MIC.sum() / L2.R.sum():.1%}) | bo gen kiem co nhan MIC: {int(L2.n_te_MIC.sum())}/{int(L2.n_te.sum())}")
print("       theo serovar: " + " | ".join(
    f"{s_} R {int(r.R)} MIC {int(r.R_MIC)}" for s_, r in L2.groupby("serovar")[["R", "R_MIC"]].sum().iterrows()))
# cham lai chi tren nhan MIC, giu bo loc 10 khang 10 nhay tren chinh nhan MIC
rm = [o(pen, s_, c, d, nhan_kiem="MIC") for pen in PHAT for s_ in nua for c in CHIEU for d in A.PRIMARY]
TM = pd.DataFrame([r for r in rm if r is not None])
if len(TM):
    TM["bo_sot_mh"] = TM.FN_mh / TM.R
    M2 = TM[TM.phat == "L2"].reset_index(drop=True)
    print(f"       chi cham tren o kiem co nhan MIC (van loc 10 khang, 10 nhay): {len(M2)} o | Spearman "
          f"{A.spearman_tay(M2.n_duong, M2.bo_sot_mh):+.4f}")
    for pen in PHAT:
        sub = TM[TM.phat == pen]; no = sub.n_duong < K_CHOT
        print(f"       [{pen}, chi nhan MIC] R {int(sub.R.sum())} | luon mo hinh {int(sub.FN_mh.sum())} | canh bao k=10 "
              f"{int(sub.FN_luat[no].sum() + sub.FN_mh[~no].sum())} | luon luat {int(sub.FN_luat.sum())} | o no {int(no.sum())}/{len(sub)}")
    print("       " + M2[["serovar", "chieu", "thuoc", "n_tr", "n_duong", "n_te", "R", "FN_mh", "FN_luat"]].to_string(index=False).replace("\n", "\n       "))

# ---------------------------------------------------------------- C6
print("\n" + "=" * 100)
print("C6. Luat canh bao 'duoi 10 ca khang huan luyen thi dung luat': 288 -> 131, luon luat 28; no 2/24 o")
GC = pd.read_csv(A.ERA / "aj_canh_bao.csv")
for pen, sub in (("L2", L2), ("L1", L1)):
    R = int(sub.R.sum()); mh = int(sub.FN_mh.sum()); lu = int(sub.FN_luat.sum())
    s_ = f"   [{pen}] R {R} | luon mo hinh {mh} ({mh / R:.4f}) | luon luat {lu} ({lu / R:.4f})"
    for k in KS:
        no = sub.n_duong < k
        fn = int(sub.FN_luat[no].sum() + sub.FN_mh[~no].sum())
        s_ += f" | k={k}: {fn} (no {int(no.sum())} o)"
    print(s_)
    g = GC[GC.phat == pen].iloc[0]
    print(f"        ban goc: R {g.R} | luon mo hinh {g.luon_mh} | luon luat {g.luon_luat} | k=5 {g.canh_bao_k5} | "
          f"k=10 {g.canh_bao_k10} (no {g.no_k10}) | k=20 {g.canh_bao_k20} | k=50 {g.canh_bao_k50}")
    no = sub.n_duong < K_CHOT
    print(f"        bao nham (FP): luon mo hinh {int(sub.FP_mh.sum())} | canh bao k=10 "
          f"{int(sub.FP_luat[no].sum() + sub.FP_mh[~no].sum())} | luon luat {int(sub.FP_luat.sum())} "
          f"(tren {int((sub.n_te - sub.R).sum())} o nhay)")
    print(f"        luat voi danh muc GOC (chua sua): bo sot {int(sub.FN_luat_dmgoc.sum())} o")
no = L2.n_duong < K_CHOT
print("   cac o no o k=10:")
print("   " + L2[no][["serovar", "chieu", "thuoc", "n_tr", "n_duong", "R", "FN_mh", "FN_luat", "R_MIC", "n_te_MIC", "n_tr_MIC"]]
      .to_string(index=False).replace("\n", "\n   "))
an = L2[L2.serovar == "Anatum"]
print(f"   Anatum mang {int(an.FN_mh.sum())}/{int(L2.FN_mh.sum())} o mo hinh bo sot = {an.FN_mh.sum() / L2.FN_mh.sum():.1%}; "
      f"288 - {int(an.FN_mh.sum())} + {int(an.FN_luat.sum())} = {int(L2.FN_mh.sum() - an.FN_mh.sum() + an.FN_luat.sum())}")
print(f"   n_duong nho nhat tiep theo sau hai o Anatum: {int(np.sort(L2.n_duong.to_numpy())[2])} "
      f"(nen moi k tu 2 toi {int(np.sort(L2.n_duong.to_numpy())[2])} cho cung mot ket qua)")
print(f"   khong co Anatum: luon mo hinh {int(L2[m22].FN_mh.sum())} | luon luat {int(L2[m22].FN_luat.sum())} "
      f"(tren {int(L2[m22].R.sum())} o khang) -> canh bao k=10 khong doi gi")

# thong tin nay co san TRUOC khi chot truoc khong: dung lai chi tu ag_external_era.csv
a2 = AG[AG.phat == "L2"].copy()
a2["n_duong_ag"] = (a2.p_khang_huan * a2.n_tr).round().astype(int)
no2 = a2.n_duong_ag < K_CHOT
print(f"   CHI tu ag_external_era.csv (co tu dot AG, truoc ban chot truoc AJ): n_duong = p_khang_huan x n_tr; "
      f"luon mo hinh {int(a2.FN_vuot.sum())} | canh bao k=10 {int(a2.FN_luat[no2].sum() + a2.FN_vuot[~no2].sum())} | "
      f"luon luat {int(a2.FN_luat.sum())} | o no {int(no2.sum())} | Spearman(n_duong, FN_vuot/R) = "
      f"{A.spearman_tay(a2.n_duong_ag, a2.FN_vuot / a2.R):+.4f}")
print("       (p_khang_huan trong tep ay da lam tron 4 chu so; n_duong dung lai khop voi n_duong that o "
      f"{int((a2.n_duong_ag.to_numpy() == L2.n_duong.to_numpy()).sum())}/24 o)")

# mau so mo rong: bo bo loc phia tap kiem
print("\n   MAU SO MO RONG: moi o (serovar du dieu kien, chieu, thuoc) co tap kiem khac rong, KHONG loc theo nhan kiem")
re = [o(pen, s_, c, d, loc_kiem=False) for pen in PHAT for s_ in nua for c in CHIEU for d in A.PRIMARY]
E = pd.DataFrame([r for r in re if r is not None])
for pen in PHAT:
    sub = E[E.phat == pen]
    no = sub.n_duong < K_CHOT
    print(f"   [{pen}] {len(sub)} o | o khang kiem {int(sub.R.sum())} | luon mo hinh {int(sub.FN_mh.sum())} | canh bao k=10 "
          f"{int(sub.FN_luat[no].sum() + sub.FN_mh[~no].sum())} | luon luat {int(sub.FN_luat.sum())} | o no {int(no.sum())}/{len(sub)} "
          f"(trong do {int((sub.n_duong == 0).sum())} o khong co ca khang huan luyen nao) | o khang kiem nam trong cac o no: "
          f"{int(sub.R[no].sum())}")
    print(f"        bao nham: luon mo hinh {int(sub.FP_mh.sum())} | canh bao {int(sub.FP_luat[no].sum() + sub.FP_mh[~no].sum())} | "
          f"luon luat {int(sub.FP_luat.sum())}")
e2 = E[E.phat == "L2"]
print("   o no (n_duong < 10) theo serovar, L2: " + str(e2[e2.n_duong < K_CHOT].groupby("serovar").size().to_dict()))
print("   o no co tu 1 o khang kiem tro len:")
print("   " + e2[(e2.n_duong < K_CHOT) & (e2.R > 0)][["serovar", "chieu", "thuoc", "n_tr", "n_duong", "n_te", "R", "FN_mh", "FN_luat"]]
      .to_string(index=False).replace("\n", "\n   "))
x_e = e2.n_duong.to_numpy(float); ok_e = (e2.R > 0).to_numpy()
print(f"   Spearman(n_duong, bo sot L2) tren {int(ok_e.sum())} o co it nhat 1 o khang kiem: "
      f"{A.spearman_tay(x_e[ok_e], (e2.FN_mh / e2.R).to_numpy()[ok_e]):+.4f}; tren o co tu 5 o khang kiem "
      f"({int((e2.R >= 5).sum())} o): {A.spearman_tay(x_e[(e2.R >= 5).to_numpy()], (e2.FN_mh / e2.R).to_numpy()[(e2.R >= 5).to_numpy()]):+.4f}")

# cac tang mau so: bo loc nao la thu nguoi trien khai tu ap duoc ma khong can nhan cua noi trien khai
print("\n   CAC TANG MAU SO (L2 va L1), k = 10:")
print("   tang | dieu kien | so o | o khang kiem | luon mo hinh | canh bao | luon luat | o no | o khang kiem trong o no")
for pen in PHAT:
    sub0 = E[E.phat == pen]
    tang = {"A ban goc: loc ca phia kiem (10 khang, 10 nhay) va phia huan (2 lop, n_tr>=50)": T[T.phat == pen],
            "B bo loc phia kiem, giu phia huan (2 lop, n_tr>=50): mo hinh huan luyen duoc":
                sub0[(sub0.n_tr >= 50) & (sub0.n_duong >= 1) & (sub0.n_duong < sub0.n_tr)],
            "C bo loc phia kiem, n_tr>=50, cho phep huan luyen mot lop (du doan hang so)": sub0[sub0.n_tr >= 50],
            "D moi o co tap huan va tap kiem khac rong": sub0}
    for ten, sub in tang.items():
        no = sub.n_duong < K_CHOT
        print(f"   [{pen}] {ten}: {len(sub)} o | R {int(sub.R.sum())} | {int(sub.FN_mh.sum())} | "
              f"{int(sub.FN_luat[no].sum() + sub.FN_mh[~no].sum())} | {int(sub.FN_luat.sum())} | no {int(no.sum())} | "
              f"R trong o no {int(sub.R[no].sum())} (mo hinh bo sot {int(sub.FN_mh[no].sum())}, luat bo sot {int(sub.FN_luat[no].sum())})")

# tang B chi tiet: o nao no, o serovar nao, va dau hieu co con doc duoc voi L1 khong
for pen in PHAT:
    sub0 = E[E.phat == pen]
    Bt = sub0[(sub0.n_tr >= 50) & (sub0.n_duong >= 1) & (sub0.n_duong < sub0.n_tr)]
    noB = Bt.n_duong < K_CHOT
    co_R = (Bt.R >= 1).to_numpy()
    print(f"   [{pen}] tang B: o no theo serovar {Bt[noB].groupby('serovar').size().to_dict()} | trong do co o khang kiem: "
          f"{int((noB & (Bt.R > 0)).sum())} o | Spearman(n_duong, bo sot) tren {int(co_R.sum())} o co it nhat 1 o khang kiem: "
          f"{A.spearman_tay(Bt.n_duong[co_R], (Bt.FN_mh / Bt.R)[co_R]):+.4f}")
    for k in KS:
        nk = Bt.n_duong < k
        print(f"        k={k}: canh bao {int(Bt.FN_luat[nk].sum() + Bt.FN_mh[~nk].sum())} o | no {int(nk.sum())}/{len(Bt)} o | "
              f"trong o no: mo hinh bo sot {int(Bt.FN_mh[nk].sum())}/{int(Bt.R[nk].sum())}, luat {int(Bt.FN_luat[nk].sum())}")
    tren = Bt[~noB]
    print(f"        o KHONG no (n_duong >= 10): {len(tren)} o | mo hinh bo sot {int(tren.FN_mh.sum())}/{int(tren.R.sum())} | "
          f"luat {int(tren.FN_luat.sum())} | Spearman trong cac o nay (R>=1): "
          f"{A.spearman_tay(tren.n_duong[tren.R >= 1], (tren.FN_mh / tren.R)[tren.R >= 1]):+.4f}")

# do nhay voi do manh cua hinh phat L2: dau hieu la ve thoi ky hay ve viec L2 C=1 hoc thieu khi it ca khang
print("\n   DO NHAY VOI C CUA L2 (24 o cua ban goc, nguong 0,5):")
for C_ in (0.1, 1.0, 10.0, 100.0, 1e4):
    kw_ = dict(penalty="l2", C=C_, max_iter=5000, random_state=0)
    rc_ = [o("L2", s_, c, d, kw=kw_) for s_ in nua for c in CHIEU for d in A.PRIMARY]
    Tc = pd.DataFrame([r for r in rc_ if r is not None])
    bsc = (Tc.FN_mh / Tc.R).to_numpy(); xc = Tc.n_duong.to_numpy(float)
    khong_an = (Tc.serovar != "Anatum").to_numpy()
    no_ = Tc.n_duong < K_CHOT
    print(f"   C = {C_:g}: luon mo hinh {int(Tc.FN_mh.sum())} o (FP {int(Tc.FP_mh.sum())}) | canh bao k=10 "
          f"{int(Tc.FN_luat[no_].sum() + Tc.FN_mh[~no_].sum())} | Spearman(n_duong, bo sot) {A.spearman_tay(xc, bsc):+.4f} | "
          f"khong co Anatum {A.spearman_tay(xc[khong_an], bsc[khong_an]):+.4f} | bo sot ngoai Anatum "
          f"{int(Tc.FN_mh[khong_an].sum())}/{int(Tc.R[khong_an].sum())}")
print(f"   L1 C = 1 (nhanh phu cua ban goc): luon mo hinh {int(L1.FN_mh.sum())} | bo sot ngoai Anatum "
      f"{int(L1.FN_mh[m22].sum())}/{int(L1.R[m22].sum())} | luat ngoai Anatum {int(L1.FN_luat[m22].sum())}")

# nua muon cua Anatum: tap huan luyen cua hai o no
print("\n   NUA MUON CUA ANATUM (tap huan luyen cua ca hai o no):")
som_a, muon_a = nua["Anatum"]
for ten, m in (("nua som", som_a), ("nua muon", muon_a)):
    nam_dem = pd.Series(nm[m]).value_counts().sort_index()
    print(f"   {ten}: {int(m.sum())} bo gen | nam: " + ", ".join(f"{int(k)}: {v}" for k, v in nam_dem.items()))
    for d in ("AMP", "TET"):
        co = m & Y[d].notna().to_numpy()
        ngu = pd.Series(SRC[d].to_numpy()[co]).value_counts().to_dict()
        yy = Y[d].to_numpy()[co]
        lu = A.luat(F.iloc[np.where(co)[0]], A.CAT_SUA, d)
        print(f"      {d}: co nhan {int(co.sum())} | khang {int(yy.sum())} ({yy.mean():.4f}) | nguon nhan {ngu} | "
              f"luat goi khang {int(lu.sum())} ({lu.mean():.4f}) | khang ma luat goi {int((lu & (yy == 1)).sum())}")
ca = muon_a & Y["AMP"].notna().to_numpy() & Y["TET"].notna().to_numpy()
print(f"   bo gen khang AMP va bo gen khang TET trong nua muon co phai cung mot bo gen: "
      f"{int(((Y['AMP'].to_numpy() == 1) & (Y['TET'].to_numpy() == 1) & ca).sum())} bo gen khang ca hai")

# ---------------------------------------------------------------- noi bo
print("\n" + "=" * 100)
print("C6 (phan noi bo). 14 o noi bo: so ca khang trong tap huan luyen (thoi ky kia), nho nhat = 21")
s, X, nam_nb, Yi, Fi = A.nap_noi_bo()
cu = nam_nb <= 2016
ir = []
for d in A.PRIMARY:
    co = Yi[d].notna().to_numpy(); y = np.where(co, Yi[d].to_numpy(), 0).astype(int)
    for ten, m in (("cu", cu), ("moi", ~cu)):
        tr = co & ~m
        ir.append(dict(thuoc=d, thoi_ky_kiem=ten, n_tr=int(tr.sum()), n_duong=int(y[tr].sum()),
                       n_trung_gian_bi_bo=int((~co & ~m).sum())))
I = pd.DataFrame(ir)
print(I.to_string(index=False))
print(f"nho nhat: {int(I.n_duong.min())} ({I.loc[I.n_duong.idxmin(), 'thuoc']}, kiem thoi ky "
      f"{I.loc[I.n_duong.idxmin(), 'thoi_ky_kiem']}) | so o duoi 10: {int((I.n_duong < 10).sum())} | duoi 20: "
      f"{int((I.n_duong < 20).sum())} | duoi 50: {int((I.n_duong < 50).sum())}")
