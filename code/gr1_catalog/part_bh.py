"""Dot BH: phep do khoang cach toi nguong theo tung thuoc, thu tren du lieu moi (dem thu muoi mot).

  python code/gr1_catalog/part_bh.py > results/gr1_catalog_20261208/part_bh_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BH.md.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
import cat as K       # noqa: E402
import cohort as CO   # noqa: E402

K.utf8()
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
NEN = {"mdsA", "mdsB"}


def luat(k, d):
    return any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set()))


def gom(df):
    """df: key, thuoc, mic, khang. Them cot luat, bac thap nhat cua tung thuoc, nhom."""
    df = df.dropna(subset=["mic"]).copy()
    df = df[df.mic > 0]
    df["luat"] = [luat(k, d) for k, d in zip(df.key, df.thuoc)]
    df["bo_sot"] = (df.khang == 1) & ~df.luat
    df["bao_nham"] = (df.khang == 0) & df.luat
    R = df[df.khang == 1].copy()
    S = df[df.khang == 0].copy()
    R["bac_thap"] = R.groupby("thuoc").mic.transform("min")
    R["nhom"] = np.where(R.mic == R.bac_thap, "bac thap nhat", "bac cao hon")
    S["bac_cao"] = S.groupby("thuoc").mic.transform("max")
    S["nhom"] = np.where(S.mic == S.bac_cao, "bac nhay cao nhat", "bac thap hon")
    return df, R, S


def ti_so(R, ten):
    co = [d for d in R.thuoc.unique()
          if (R.thuoc == d).sum() and ((R.thuoc == d) & (R.nhom == "bac thap nhat")).sum()
          and ((R.thuoc == d) & (R.nhom == "bac cao hon")).sum()]
    q = R[R.thuoc.isin(co)]
    a = q[q.nhom == "bac thap nhat"]; b = q[q.nhom == "bac cao hon"]
    ra = a.bo_sot.mean() if len(a) else np.nan
    rb = b.bo_sot.mean() if len(b) else np.nan
    lo_a, hi_a = K.wilson(int(a.bo_sot.sum()), len(a)); lo_b, hi_b = K.wilson(int(b.bo_sot.sum()), len(b))
    print(f"\n{ten}: {len(co)} thuoc do duoc ca hai nhom ({' '.join(sorted(co))})")
    print(f"  bac thap nhat: {int(a.bo_sot.sum())}/{len(a)} = {ra:.4f} (Wilson {lo_a:.4f} toi {hi_a:.4f})")
    print(f"  bac cao hon:   {int(b.bo_sot.sum())}/{len(b)} = {rb:.4f} (Wilson {lo_b:.4f} toi {hi_b:.4f})")
    print(f"  ti so BH: {ra / rb if rb else float('nan'):.3f}")
    tab = R.groupby(["thuoc", "nhom"]).agg(o=("key", "size"), bo_sot=("bo_sot", "sum"))
    tab["ti_le"] = (tab.bo_sot / tab.o).round(4)
    print(tab.to_string())
    rieng = [(d, R[(R.thuoc == d) & (R.nhom == "bac thap nhat")].bo_sot.mean(),
              R[(R.thuoc == d) & (R.nhom == "bac cao hon")].bo_sot.mean()) for d in co]
    return ra, rb, (ra / rb if rb else np.nan), rieng, int(a.bo_sot.sum()), len(a), int(b.bo_sot.sum()), len(b)


# ------------------------------------------------------------------ noi bo
Xi, Yi, s_int, _ = K.load_internal()
rows = []
for d in K.PRIMARY:
    for k in Yi.index:
        c = s_int.at[k, f"{d}_c"]; m = s_int.at[k, f"{d}_mic"]
        if c in ("R", "S") and pd.notna(m):
            rows.append(dict(key=k, thuoc=d, mic=float(m), khang=int(c == "R")))
Nb = pd.DataFrame(rows)
print("=" * 30, "cohort NOI BO, bay thuoc co MIC tho")
print(f"o co MIC va lop: {len(Nb)} | o khang {int((Nb.khang == 1).sum())}")
dfN, RN, SN = gom(Nb)
print("bac khang thap nhat cua tung thuoc (mg/L): " +
      ", ".join(f"{d} {RN[RN.thuoc == d].bac_thap.iloc[0]:g}" for d in sorted(RN.thuoc.unique())))
raN, rbN, tsN, riengN, saN, naN, sbN, nbN = ti_so(RN, "noi bo, bay thuoc")

# ------------------------------------------------------------------ thuoc moi cua dot AW
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
TENM = {"TIO": "ceftiofur", "SXT": "trimethoprim/sulfamethoxazole", "AZM": "azithromycin",
        "KAN": "kanamycin", "STR": "streptomycin"}
rows = []
for d, ab in TENM.items():
    q = raw[(raw.antibiotic == ab) & (raw.evidence == "Laboratory Method") & (raw.measurement_unit == "mg/L")].copy()
    q["v"] = pd.to_numeric(q.measurement_value.str.split("/").str[0], errors="coerce")
    q = q[q.v.notna() & (q.v > 0)]
    for g, gr in q.groupby("genome_id"):
        if g not in AW.index or AW.at[g, f"{d}_nguon"] != "MIC" or pd.isna(pd.to_numeric(AW.at[g, d], errors="coerce")):
            continue
        if gr.v.nunique() > 1:
            continue
        rows.append(dict(key=g, thuoc=d, mic=float(gr.v.iloc[0]),
                         khang=int(float(AW.at[g, d]) > 0)))
Mo = pd.DataFrame(rows)
print("\n" + "=" * 30, "THUOC MOI cua dot AW, o nguon MIC")
print(f"o xet duoc: {len(Mo)} | o khang {int((Mo.khang == 1).sum())} | theo thuoc: "
      + ", ".join(f"{d} {int((Mo.thuoc == d).sum())}" for d in sorted(Mo.thuoc.unique())))
dfM, RM, SM = gom(Mo)
raM, rbM, tsM, riengM, saM, naM, sbM, nbM = ti_so(RM, "thuoc moi")

# ------------------------------------------------------------------ gop
G = pd.concat([RN.assign(tap="noi bo"), RM.assign(tap="thuoc moi")], ignore_index=True)
ag = G[G.nhom == "bac thap nhat"]; bg = G[G.nhom == "bac cao hon"]
tsG = ag.bo_sot.mean() / bg.bo_sot.mean() if bg.bo_sot.mean() else np.nan
print(f"\ngop noi bo va thuoc moi: bac thap nhat {int(ag.bo_sot.sum())}/{len(ag)} = {ag.bo_sot.mean():.4f} | "
      f"bac cao hon {int(bg.bo_sot.sum())}/{len(bg)} = {bg.bo_sot.mean():.4f} | ti so {tsG:.3f}")

# ------------------------------------------------------------------ cohort ngoai, de doi chieu
src = CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                    numeric=False)
# doc khoa thanh CHUOI: bay khoa so thuc cua dem thu sau lai xuat hien o day neu khong ep dtype
BF = pd.read_csv(OUT / "bf_o_mic.csv", dtype={"key": str})
BF["khang"] = BF.khang.astype(int); BF["mic"] = pd.to_numeric(BF.mic)
assert BF.key.isin(al_by).all(), "khoa cua bf_o_mic.csv khong khop bang goi allele"
dfX, RX, SX = gom(BF[["key", "thuoc", "mic", "khang"]])
raX, rbX, tsX, riengX, *_ = ti_so(RX, "cohort ngoai muoi thuoc cu (doi chieu, khong cham)")

# ------------------------------------------------------------------ chieu bao nham
def ti_so_nham(S, ten):
    co = [d for d in S.thuoc.unique() if ((S.thuoc == d) & (S.nhom == "bac nhay cao nhat")).sum()
          and ((S.thuoc == d) & (S.nhom == "bac thap hon")).sum()]
    q = S[S.thuoc.isin(co)]
    a = q[q.nhom == "bac nhay cao nhat"]; b = q[q.nhom == "bac thap hon"]
    ra = a.bao_nham.mean() if len(a) else np.nan
    rb = b.bao_nham.mean() if len(b) else np.nan
    print(f"\n{ten}: bac nhay cao nhat {int(a.bao_nham.sum())}/{len(a)} = {ra:.4f} | bac thap hon "
          f"{int(b.bao_nham.sum())}/{len(b)} = {rb:.4f} | ti so {ra / rb if rb else float('nan'):.3f}")
    return ra, rb


print("\n" + "=" * 30, "chieu bao nham")
naN_, nbN_ = ti_so_nham(SN, "noi bo")
ti_so_nham(SM, "thuoc moi")
ti_so_nham(SX, "cohort ngoai (doi chieu)")

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
print(f"BH1 du doan: noi bo, ti so BH tu 2,0 -> {tsN:.3f} -> {'dat' if tsN >= 2.0 else 'TRUOT'}")
print(f"BH2 du doan: thuoc moi, ti so BH tu 2,0 -> {tsM:.3f} -> {'dat' if tsM >= 2.0 else 'TRUOT'}")
print(f"BH3 du doan: gop hai tap, ti so BH tu 1,5 -> {tsG:.3f} -> {'dat' if tsG >= 1.5 else 'TRUOT'}")
print(f"BH4 du doan: noi bo, bao nham o bac nhay cao nhat tu 2 lan bac thap hon -> {naN_:.4f} so voi "
      f"{nbN_:.4f} -> {'dat' if naN_ >= 2 * nbN_ else 'TRUOT'}")
n5 = sum(1 for _, a, b in riengN if a > b)
print(f"BH5 du doan: it nhat 4 trong 7 thuoc noi bo cung huong -> {n5} tren {len(riengN)} "
      f"({', '.join(f'{d} {a:.3f} so voi {b:.3f}' for d, a, b in riengN)}) -> {'dat' if n5 >= 4 else 'TRUOT'}")
ty = RN[RN.nhom == "bac thap nhat"].bo_sot.sum() / max(RN.bo_sot.sum(), 1)
print(f"BH6 du doan: duoi mot nua o bo sot noi bo nam o bac khang thap nhat -> {ty:.4f} "
      f"({int(RN[RN.nhom == 'bac thap nhat'].bo_sot.sum())}/{int(RN.bo_sot.sum())}) -> "
      f"{'dat' if ty < 0.5 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print(f"(a) ti so BH cua ba tap: noi bo {tsN:.3f} | thuoc moi {tsM:.3f} | cohort ngoai {tsX:.3f}")
rcx = rc.set_index("key")
NEN2 = NEN
tr = {k: not (al_by.get(k, set()) - NEN2) for k in set(RN.key) | set(RM.key)}
for ten, Rq in (("noi bo", RN), ("thuoc moi", RM)):
    q = Rq[Rq.bo_sot]
    print(f"(b) {ten}: {len(q)} o bo sot, trong do {sum(1 for k in q.key if tr.get(k))} o o bo gen trong "
          f"allele; theo nhom: {dict(q.nhom.value_counts())}")
print("(c) so bac pha loang khac nhau quan sat duoc moi thuoc (o khang):")
print(pd.concat([RN.assign(tap="noi bo"), RM.assign(tap="thuoc moi"), RX.assign(tap="ngoai")])
      .groupby(["tap", "thuoc"]).mic.nunique().to_string())
print("\n" + "=" * 30, "VI SAO PHEP THU NOI BO KHONG CHAY DUOC (hau nghiem, khong cham)")
print("Bang NARMS cong khai ghi MIC da bi CHAN TREN o dinh dai do, va khong co dau lon hon de biet.")
print("Cac gia tri MIC khac nhau quan sat duoc o cohort noi bo, theo thuoc:")
for d in K.PRIMARY:
    vs = sorted(pd.to_numeric(s_int[f"{d}_mic"], errors="coerce").dropna().unique())
    r_ = sorted(pd.to_numeric(s_int.loc[s_int[f"{d}_c"] == "R", f"{d}_mic"], errors="coerce").dropna().unique())
    print(f"   {d}: toan bo {[f'{v:g}' for v in vs]} | o khang {[f'{v:g}' for v in r_]} | nguong {K.CLSI_R[d]}")
print("Nam trong bay thuoc chi co DUNG MOT bac khang (AMP, AUG, CHL, FIS, FOX), nen khong co nhom 'bac")
print("cao hon' de so. Phep thu chi chay duoc o AXO va TET, voi 6 o o bac thap nhat. Day khong phai")
print("ket qua am; day la cau hoi khong hoi duoc tren bang nay.")
print("Cung the o thuoc moi: chi streptomycin co hai nhom, va no cho ti so 18,8.")
