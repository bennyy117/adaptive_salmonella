"""Dot AW: luat tra gene tren chin thuoc chua tung dung (dem thu bay).

  python code/gr1_catalog/part_aw.py > results/gr1_catalog_20261208/part_aw_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AW.md. Bang allele va cach gan thuoc
lay tu dot AV (av_bang_allele.csv), khong sua gi.
Ghi chu cai dat (chot truoc khong noi): ten thuoc viet khac ("sulfamethoxazole/trimethoprim") gop vao
cung thuoc; nhieu ban ghi MIC cho mot o thi lay da so, hoa thi bo, giong luat cho chu.
"""
import re
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()

DR = {"TIO": ["ceftiofur"], "CTX": ["cefotaxime"], "MEM": ["meropenem"],
      "SXT": ["trimethoprim/sulfamethoxazole", "sulfamethoxazole/trimethoprim", "co_trimoxazole"],
      "TMP": ["trimethoprim", "trimotheprim"], "AZM": ["azithromycin"], "KAN": ["kanamycin"],
      "STR": ["streptomycin"], "SPT": ["spectinomycin"]}
TEN = {"TIO": "ceftiofur", "CTX": "cefotaxime", "MEM": "meropenem", "SXT": "trimethoprim/sulfamethoxazole",
       "TMP": "trimethoprim", "AZM": "azithromycin", "KAN": "kanamycin", "STR": "streptomycin",
       "SPT": "spectinomycin"}
BP = {"TIO": (2, 8), "CTX": (1, 4), "MEM": (1, 4), "SXT": (2, 4), "AZM": (16, 32), "KAN": (16, 64),
      "STR": (16, 32)}          # (nhay den, khang tu), mg/L, trang NARMS
MOI8 = [d for d in DR if d != "STR"]

# ------------------------------------------------------------------ allele va luat (tu dot AV)
B = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(B.allele, B.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tach(s):
    out = set()
    for tok in str(s if isinstance(s, str) else "").strip('"').split(","):
        tok = tok.strip().strip('"')
        if tok:
            out.add(re.sub(r"=.*$", "", tok))
    return out


al_by = dict(zip(rc.key, rc.AMR_genotypes.map(tach)))
assert rc.key.is_unique


def pred(keys, d):
    return np.array([any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set())) for k in keys])


def gay(k, d):
    return sorted(a for a in al_by.get(k, set()) if d in thuoc_of.get(a, set()))


print("allele duoc luat may tinh cho tung thuoc moi:")
for d in DR:
    al = sorted(a for a, t in thuoc_of.items() if d in t)
    print(f"  {d} ({TEN[d]}): {', '.join(al) if al else 'khong allele nao'}")

# ------------------------------------------------------------------ nhan
Xe, Ye, sv = K.load_external()
keys = Xe.index
print(f"\ncohort ngoai {len(keys)} bo gen | khoa khong co trong bang goi allele: {int((~keys.isin(rc.key)).sum())}")
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[raw.genome_id.isin(keys)]


def so(v):
    try:
        return float(str(v).split("/")[0])
    except ValueError:
        return np.nan


def lop1(sign, v, s_max, r_min):
    sg = sign.strip() if isinstance(sign, str) else ""
    if np.isnan(v):
        return None
    if sg in ("<=", "<"):
        return "S" if v <= s_max else None
    if sg == ">":
        return "R" if v >= r_min / 2 else None
    if sg == ">=":
        return "R" if v >= r_min else None
    if sg in ("", "=", "=="):
        return "S" if v <= s_max else ("R" if v >= r_min else "I")
    return None


def da_so(vals):
    c = Counter(vals).most_common()
    if len(c) > 1 and c[0][1] == c[1][1]:
        return None, "hoa"
    return c[0][0], ("nhieu ban ghi" if len(vals) > 1 else "")


thong_ke = []


def nhan(d):
    r = raw[raw.antibiotic.isin(DR[d])]
    chu = r[(r.evidence != "Computational Method") & r.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])]
    y, nguon = {}, {}
    n_hoa_chu = n_I_chu = 0
    for g, q in chu.groupby("genome_id"):
        nguon[g] = "chu"
        if (q.resistant_phenotype == "Intermediate").any():
            y[g] = np.nan; n_I_chu += 1; continue
        v, note = da_so(list(q.resistant_phenotype))
        if v is None:
            y[g] = np.nan; n_hoa_chu += 1; continue
        y[g] = 1.0 if v == "Resistant" else 0.0
    n_mic = n_I = n_hoa = n_khong_xep = 0
    mic_khong_nguong = 0
    m = r[(r.evidence == "Laboratory Method") & (r.measurement_unit == "mg/L") & ~r.genome_id.isin(list(nguon))]
    if d in BP:
        s_max, r_min = BP[d]
        for g, q in m.groupby("genome_id"):
            cls = [lop1(sg, so(v), s_max, r_min) for sg, v in zip(q.measurement_sign, q.measurement_value)]
            cls = [c for c in cls if c is not None]
            if not cls:
                n_khong_xep += 1; continue
            v, note = da_so(cls)
            nguon[g] = "MIC"
            if v is None:
                y[g] = np.nan; n_hoa += 1; continue
            if v == "I":
                y[g] = np.nan; n_I += 1; continue
            y[g] = 1.0 if v == "R" else 0.0; n_mic += 1
    else:
        mic_khong_nguong = m.genome_id.nunique()
    thong_ke.append(dict(thuoc=d, o_chu=sum(1 for g in nguon if nguon[g] == "chu"), chu_hoa=n_hoa_chu,
                         chu_I=n_I_chu, o_MIC=n_mic, MIC_trung_gian=n_I, MIC_hoa=n_hoa, MIC_khong_xep=n_khong_xep,
                         MIC_khong_co_nguong=mic_khong_nguong))
    return pd.Series(y, dtype=float).reindex(keys), pd.Series(nguon, dtype=object).reindex(keys)


L, S_ = {}, {}
for d in DR:
    L[d], S_[d] = nhan(d)
print("\nnguon nhan (o chu = bo gen co chu lab ghi; MIC chi dung khi khong co chu):")
print(pd.DataFrame(thong_ke).to_string(index=False))
pd.concat({**{d: L[d] for d in DR}, **{f"{d}_nguon": S_[d] for d in DR}}, axis=1).to_csv(OUT / "aw_nhan.csv")


def cham(y, p):
    t = y > 0
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum()); tn = int((~t & ~p).sum())
    return dict(n=len(t), R=tp + fn, S=fp + tn, TP=tp, FN=fn, FP=fp, TN=tn,
                bo_sot=fn / (tp + fn) if tp + fn else np.nan, bao_nham=fp / (fp + tn) if fp + tn else np.nan,
                f1=2 * tp / (2 * tp + fn + fp) if (2 * tp + fn + fp) else np.nan)


rows = []
for nh in ("ca hai", "chi chu", "chi MIC"):
    for d in DR:
        y = L[d].dropna()
        if nh == "chi chu":
            y = y[S_[d].reindex(y.index) == "chu"]
        elif nh == "chi MIC":
            y = y[S_[d].reindex(y.index) == "MIC"]
        if not len(y):
            continue
        c = cham(y.to_numpy(), pred(y.index, d))
        c.update(nhanh=nh, thuoc=d, o_chu=int((S_[d].reindex(y.index) == "chu").sum()),
                 o_MIC=int((S_[d].reindex(y.index) == "MIC").sum()))
        rows.append(c)
T = pd.DataFrame(rows)[["nhanh", "thuoc", "n", "o_chu", "o_MIC", "R", "S", "TP", "FN", "FP", "TN", "bo_sot", "bao_nham", "f1"]]
T.to_csv(OUT / "aw_cham.csv", index=False)
print("\n" + "=" * 30, "bang moi thuoc (bo sot = FN/R, bao nham = FP/S; cong: do nhay can R tu 10, bao nham can S tu 10)")
for nh in ("ca hai", "chi chu", "chi MIC"):
    print(f"\n-- nhanh nhan: {nh}")
    print(T[T.nhanh == nh].drop(columns="nhanh").round(4).to_string(index=False))

M = T[T.nhanh == "ca hai"].set_index("thuoc")
g8 = M.loc[MOI8]
bs8 = g8.FN.sum() / g8.R.sum(); bn8 = g8.FP.sum() / g8.S.sum()
print(f"\ngop tam thuoc (tru streptomycin): R {int(g8.R.sum())}, S {int(g8.S.sum())}, bo sot {int(g8.FN.sum())} "
      f"({bs8:.4f}), bao nham {int(g8.FP.sum())} ({bn8:.4f}), F1 {2 * g8.TP.sum() / (2 * g8.TP.sum() + g8.FN.sum() + g8.FP.sum()):.4f}")


def cong(d):
    r = M.loc[d]
    return (r.R >= 10), (r.S >= 10)


def ket(name, cond, chu):
    print(f"{name} du doan: {chu} -> {'dat' if cond else 'TRUOT'}")


print("\n" + "=" * 30, "cham du doan")
ket("AW1", bs8 <= 0.08 and bn8 <= 0.03, f"gop tam thuoc bo sot <= 0,08 va bao nham <= 0,03 -> {bs8:.4f}, {bn8:.4f}")
for name, d, a, b in (("AW2", "TIO", 0.05, 0.01), ("AW3", "SXT", 0.10, 0.05), ("AW4", "KAN", 0.15, 0.05)):
    r = M.loc[d]; cr, cs = cong(d)
    if not (cr and cs):
        print(f"{name} du doan: {d} khong qua cong (R {int(r.R)}, S {int(r.S)}) -> khong cham duoc")
        continue
    ket(name, r.bo_sot <= a and r.bao_nham <= b,
        f"{d} bo sot <= {a} va bao nham <= {b} -> {r.bo_sot:.4f} ({int(r.FN)}/{int(r.R)}), {r.bao_nham:.4f} ({int(r.FP)}/{int(r.S)})")
r = M.loc["AZM"]
c5 = r.R < 30 and (r.R < 10 or (1 - r.bo_sot) >= 0.5)
ket("AW5", c5, f"AZM duoi 30 o khang (va do nhay tu 0,5 neu tu 10 o) -> R {int(r.R)}, do nhay "
    f"{(1 - r.bo_sot) if r.R else float('nan'):.4f}")
r = M.loc["STR"]
ket("AW6 (khong phai phep thu moi)", r.bao_nham >= 0.05, f"STR bao nham >= 0,05 -> {r.bao_nham:.4f} ({int(r.FP)}/{int(r.S)})")

# ------------------------------------------------------------------ bo sot, bao nham theo allele va serovar
print("\n" + "=" * 30, "bao nham theo allele gay ra va serovar; bo sot theo serovar va allele mang")
NEN = {"mdsA", "mdsB"}
chi_tiet = []
for d in DR:
    y = L[d].dropna(); p = pred(y.index, d); t = y.to_numpy() > 0
    fp = y.index[~t & p]; fn = y.index[t & ~p]
    for k in fp:
        chi_tiet.append(dict(thuoc=d, loai="bao nham", key=k, serovar=sv.get(k), nguon=S_[d].get(k),
                             allele=" ".join(gay(k, d))))
    for k in fn:
        chi_tiet.append(dict(thuoc=d, loai="bo sot", key=k, serovar=sv.get(k), nguon=S_[d].get(k),
                             allele=" ".join(sorted(al_by.get(k, set()) - NEN)) or "khong allele"))
CT = pd.DataFrame(chi_tiet)
CT.to_csv(OUT / "aw_bo_sot_bao_nham.csv", index=False)
for d in DR:
    q = CT[CT.thuoc == d]
    if not len(q):
        continue
    print(f"\n-- {d} ({TEN[d]})")
    f = q[q.loai == "bao nham"]
    if len(f):
        print(f"  bao nham {len(f)}, theo allele gay ra:")
        print("   " + f.groupby("allele").size().sort_values(ascending=False).head(8).to_string().replace("\n", "\n   "))
        print("  theo serovar: " + ", ".join(f"{s} {n}" for s, n in f.serovar.value_counts().items()))
    n_ = q[q.loai == "bo sot"]
    if len(n_):
        print(f"  bo sot {len(n_)}, theo serovar: " + ", ".join(f"{s} {n}" for s, n in n_.serovar.value_counts().items()))
        cnt = Counter(a for s in n_.allele if s != "khong allele" for a in s.split())
        print("  allele hay gap nhat trong cac bo gen bi bo sot: " + ", ".join(f"{a} {c}" for a, c in cnt.most_common(10)))
        print(f"  bo gen bi bo sot khong mang allele nao ngoai mdsA, mdsB: {int((n_.allele == 'khong allele').sum())}")

# ------------------------------------------------------------------ AW7 noi bo
print("\n" + "=" * 30, "AW7 noi bo, ceftiofur (chu Tio trong kieu hinh)")
Xi, Yi, s_int, _ = K.load_internal()
co_tio = s_int.pat.map(lambda p: "Tio" in p)
nam = sorted(s_int.year[co_tio].unique())
mk = s_int.year.isin(nam)
yt = co_tio[mk].astype(float)
print(f"nam co chu Tio: {nam} | bo gen trong cac nam ay {int(mk.sum())} | mang chu Tio {int(yt.sum())} | "
      f"khoa khong co trong bang goi allele {int((~yt.index.isin(rc.key)).sum())}")
pt = pred(yt.index, "TIO"); tt = yt.to_numpy() > 0
fn7 = yt.index[tt & ~pt]; fp7 = yt.index[~tt & pt]
for k in yt.index[tt]:
    print(f"  Tio: {k} nam {s_int.year[k]} | luat {'bao' if k not in fn7 else 'BO SOT'} | allele: {' '.join(sorted(al_by.get(k, set()) - NEN))}")
for k in fp7:
    print(f"  bao nham: {k} nam {s_int.year[k]} | allele gay: {' '.join(gay(k, 'TIO'))} | kieu hinh: {''.join(s_int.pat[k]) or 'khong khang'}"
          f" | AXO Concl {s_int.get('AXO_c', pd.Series(dtype=object)).get(k)}")
ket("AW7", len(fn7) <= 1 and len(fp7) <= 3, f"bo sot <= 1 va bao nham <= 3 -> bo sot {len(fn7)}, bao nham {len(fp7)}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
g7 = M.loc[[d for d in MOI8 if d != "SPT"]]
print(f"(a) gop bay thuoc, bo ca spectinomycin: R {int(g7.R.sum())}, bo sot {int(g7.FN.sum())} "
      f"({g7.FN.sum() / g7.R.sum():.4f}), bao nham {int(g7.FP.sum())} ({g7.FP.sum() / g7.S.sum():.4f})")
y = L["SXT"].dropna(); t = y.to_numpy() > 0
pdfr = pred(y.index, "SXT"); psul = pred(y.index, "FIS")
cb = cham(y.to_numpy(), pdfr & psul)
print(f"(b) SXT voi luat 'dfr va sul': bo sot {cb['FN']}/{cb['R']}, bao nham {cb['FP']}/{cb['S']} "
      f"(luat chi dfr: {int(M.loc['SXT'].FN)}, {int(M.loc['SXT'].FP)}); bao nham cua luat chi dfr ma khong mang sul: "
      f"{int((~t & pdfr & ~psul).sum())}")
ten_cu = DR["SXT"]; DR["SXT"] = ["trimethoprim/sulfamethoxazole"]
yc, _ = nhan("SXT"); DR["SXT"] = ten_cu; yc = yc.dropna()
cc = cham(yc.to_numpy(), pred(yc.index, "SXT"))
print(f"(c) SXT chi ten chuan: {cc['n']} o, R {cc['R']}, bo sot {cc['FN']}, bao nham {cc['FP']}")
bsm = rc.set_index("key").biosample_acc.reindex(keys)
giu = keys[~bsm.duplicated(keep="first").to_numpy() | bsm.isna().to_numpy()]
tong = dict(R=0, S=0, FN=0, FP=0)
for d in MOI8:
    yy = L[d].reindex(giu).dropna()
    c = cham(yy.to_numpy(), pred(yy.index, d))
    for k_ in tong:
        tong[k_] += c[k_]
print(f"(d) bo ban trung BioSample ({len(keys) - len(giu)} khoa): gop tam thuoc bo sot {tong['FN']}/{tong['R']} "
      f"({tong['FN'] / tong['R']:.4f}), bao nham {tong['FP']}/{tong['S']} ({tong['FP'] / tong['S']:.4f})")
yk = L["KAN"].dropna(); tk = yk.to_numpy() > 0
co6 = np.array([any(a.startswith("aac(6')-Ib") for a in al_by.get(k, set())) for k in yk.index])
pk = pred(yk.index, "KAN"); pk2 = pk | co6
c0, c1 = cham(tk.astype(float), pk), cham(tk.astype(float), pk2)
print(f"(e) KAN neu aac(6')-Ib duoc tinh (gia tri thieu so trong bang NCBI la AMIKACIN/KANAMYCIN/TOBRAMYCIN): "
      f"bo sot {c0['FN']} -> {c1['FN']}, bao nham {c0['FP']} -> {c1['FP']}; o co nhan KAN mang aac(6')-Ib: {int(co6.sum())}")
q = CT[(CT.thuoc == "TIO") & (CT.loai == "bo sot")]
print("(f) hai bo gen bo sot ceftiofur:")
print(q.to_string(index=False))
