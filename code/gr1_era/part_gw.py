"""Dem thu sau muoi lam: cham GW1 toi GW4 theo PREREGISTRATION_GW.md.

  C:\\Python313\\python.exe -P code/gr1_era/part_gw.py > results/nhiem_sac_the_20270119/part_gw_console.txt
"""
import re
import sys
from math import comb
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/nhiem_sac_the_20270119"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 240)

# --- nguong CHOT TRUOC trong tien dang ky, khong doi
SAU_TOI_THIEU = 10.0      # do sau trung vi cua CDS
PHU_TOI_THIEU = 0.90      # ti le chieu dai CDS co do sau tu 4
DOC_SU_KIEN = 5           # so doc toi thieu cho indel hoac diem gay
TI_LE_SU_KIEN = 0.20      # va tu 20 phan tram do sau tai cho
GEN_LOF = ("ramR", "acrR", "marR", "soxR", "ompF", "ompC", "ompD")


def fisher_mot_phia(a, b, c, d):
    n = a + b + c + d; r1 = a + b; c1 = a + c
    tong = 0.0
    for k in range(max(0, c1 - (n - r1)), min(r1, c1) + 1):
        p = comb(r1, k) * comb(n - r1, c1 - k) / comb(n, c1)
        if k >= a:
            tong += p
    return tong


tep = sorted(p for p in (OUT / "ket_qua").glob("*.csv")
             if not p.stem.endswith("_dieu_hoa") and not p.stem.endswith("_su_kien"))
if not tep:
    print("chua co ket qua"); sys.exit(0)
D = pd.concat([pd.read_csv(f, dtype={"bo_gen": str}) for f in tep], ignore_index=True)
print(f"bo gen co ket qua: {D.bo_gen.nunique()} | nhom: {dict(D.drop_duplicates('bo_gen').nhom.value_counts())}")

D["soi_duoc"] = (D.do_sau_trung_vi >= SAU_TOI_THIEU) & (D.phu_tu_4 >= PHU_TOI_THIEU)
L = D[D.gen.isin(GEN_LOF)].copy()
sg = L.groupby("bo_gen").soi_duoc.sum()
print(f"\nGW1: so gene LOF soi duoc tren tung bo gen (tu {len(GEN_LOF)}):")
print(sg.value_counts().sort_index().to_string())
dat6 = sg[sg >= 6].index
ti = len(dat6) / max(D.bo_gen.nunique(), 1)
print(f"     bo gen co tu 6 tren 7 gene soi duoc: {len(dat6)}/{D.bo_gen.nunique()} = {ti:.4f}")
kq = {"GW1": "DAT" if ti >= 0.85 else "TRUOT"}


def co_lof(r):
    """Mat chuc nang theo dinh nghia da chot. Cot mat_chuc_nang do doc_tho_locus ghi san;
    o day loc lai theo nguong doc va ti le, va bo cac muc khong thuoc dinh nghia."""
    s = str(r.mat_chuc_nang or "")
    if not s or s == "nan":
        return False, ""
    ly_do = []
    for muc in s.split(";"):
        muc = muc.strip()
        if not muc:
            continue
        if muc.startswith("ma dung som") or muc.startswith("mat ma mo dau"):
            ly_do.append(muc)
        elif muc.startswith("lech khung") or muc.startswith("diem gay"):
            m = re.search(r"\((\d+) doc\)", muc)
            if m and int(m.group(1)) >= DOC_SU_KIEN:
                ly_do.append(muc)
        # "khoang trong do phu" khong nam trong dinh nghia da chot -> bo
    return bool(ly_do), ";".join(ly_do)


L[["lof", "ly_do"]] = L.apply(lambda r: pd.Series(co_lof(r)), axis=1)
L["lof"] = L.lof & L.soi_duoc
G = L.groupby(["bo_gen", "nhom"]).agg(lof=("lof", "max"), soi=("soi_duoc", "sum")).reset_index()
G = G[G.bo_gen.isin(dat6)]
G.to_csv(OUT / "gw_bo_gen.csv", index=False)
bs = G[G.nhom == "bo_sot"]; sd = G[G.nhom == "sinh_doi_khong_khang"]; dk = G[G.nhom == "dung_khang"]
print(f"\nso bo gen dung duoc (tu 6 tren 7 gene soi duoc): bo sot {len(bs)} | sinh doi {len(sd)} | dung khang {len(dk)}")

if len(bs) < 12 or len(sd) < 12:
    print("\nduoi 12 bo gen mot ben: theo luat rong, GW2 toi GW4 khong phai phep thu")
    kq.update({k: "KHONG PHAI PHEP THU" for k in ("GW2", "GW3", "GW4")})
else:
    a = int(bs.lof.sum()); c = int(sd.lof.sum())
    print(f"\nGW2: bo gen bo sot mang LOF: {a}/{len(bs)} (nguong: nhieu nhat 2)")
    kq["GW2"] = "DAT" if a <= 2 else "TRUOT"
    p = fisher_mot_phia(a, len(bs) - a, c, len(sd) - c)
    print(f"GW3: bo sot {a}/{len(bs)} so voi sinh doi {c}/{len(sd)} | Fisher mot phia p {p:.4f} (nguong: p tu 0,05)")
    kq["GW3"] = "DAT" if p >= 0.05 else "TRUOT"
    if a or c:
        print("\n  chi tiet LOF:")
        print(L[L.lof][["bo_gen", "nhom", "gen", "do_sau_trung_vi", "ly_do"]].to_string(index=False))

    # GW4: SNP vung dieu hoa co o bo sot ma khong o sinh doi nao
    td = sorted((OUT / "ket_qua").glob("*_dieu_hoa.csv"))
    H = pd.concat([pd.read_csv(f, dtype={"bo_gen": str}) for f in td], ignore_index=True) if td else pd.DataFrame()
    if len(H):
        H = H[H.bo_gen.isin(dat6)]
        def tap_snp(x):
            return set(str(x or "").split(";")) - {"", "nan"}
        H["snp_tap"] = H.snp.map(tap_snp)
        sd_snp = set().union(*H[H.nhom == "sinh_doi_khong_khang"].snp_tap) if (H.nhom == "sinh_doi_khong_khang").any() else set()
        rieng = []
        for g, d in H[H.nhom == "bo_sot"].groupby("bo_gen"):
            r = set().union(*d.snp_tap) - sd_snp
            if r:
                rieng.append((g, sorted(r)[:6]))
        print(f"\nGW4: bo gen bo sot mang SNP dieu hoa khong sinh doi nao mang: {len(rieng)}/{len(bs)} (nguong: nhieu nhat 3)")
        for g, r in rieng:
            print(f"     {g}: {r}")
        kq["GW4"] = "DAT" if len(rieng) <= 3 else "TRUOT"
    else:
        print("\nGW4: khong co tep vung dieu hoa"); kq["GW4"] = "KHONG PHAI PHEP THU"

print("\nmo ta kem (khong phai phep thu): do sau trung vi theo gene")
print(D.groupby("gen").do_sau_trung_vi.describe()[["count", "min", "50%", "max"]].round(1).to_string())
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gw_ket_qua.csv", header=["ket_qua"])
