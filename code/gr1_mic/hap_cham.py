"""Cham dot HAP theo chot truoc (results/mic_mlp_xac_nhan_20270222/PREREGISTRATION_HAP.md)."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_mlp_xac_nhan_20270222"
CO_NGUONG = ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "ciprofloxacin",
             "gentamicin", "nalidixic acid", "sulfisoxazole"]


def doc(mau):
    T = pd.concat([pd.read_csv(p, dtype={"genome_id": str}) for p in sorted(OUT.glob(mau))],
                  ignore_index=True)
    for c in ["chac_lin", "chac_mlp"]:
        T[c] = T[c].astype(str) == "True"
    return T


def tong(T, nhan=""):
    B = T[T.thuoc.isin(CO_NGUONG)]
    K = B[B.khang == 1]
    r = dict(nhom=nhan, quan_sat=len(B), khang=len(K))
    for nh in ["lin", "mlp"]:
        r[f"bo_sot_{nh}"] = int(K[f"chac_{nh}"].sum())
        r[f"ti_le_bo_sot_{nh}"] = float(K[f"chac_{nh}"].mean()) if len(K) else np.nan
        r[f"dam_quyet_{nh}"] = float(B[f"chac_{nh}"].mean())
    return r


def phu_theo_o(T):
    E = T[T.kind == 0]
    o = E.groupby(["nhom", "thuoc"]).agg(n=("phu_lin", "size"), phu_lin=("phu_lin", "mean"),
                                          phu_mlp=("phu_mlp", "mean"), rong_lin=("rong_lin", "mean"),
                                          rong_mlp=("rong_mlp", "mean")).reset_index()
    return o[o.n >= 20]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 220)
    T = doc("hap_ngoai_[ABC].csv")
    M = T[T.tap == "moi"]
    print(f"=== khung chinh: muoi serovar moi, {M.genome_id.nunique()} bo gen, {len(M)} quan sat ===")
    R = [tong(M, "moi, gop")]
    R.append(tong(M[M.nhom != "Typhimurium"], "moi, bo Typhimurium"))
    R.append(tong(M[M.thuoc != "sulfisoxazole"], "moi, bo sulfisoxazole"))
    for s, d in M.groupby("nhom"):
        R.append(tong(d, s))
    R.append(tong(T[T.tap == "doi_chung"], "doi chung"))
    G = pd.DataFrame(R)
    G.to_csv(OUT / "hap_tong.csv", index=False)
    print(G.round(4).to_string(index=False))
    th = []
    for ab, d in M[M.thuoc.isin(CO_NGUONG)].groupby("thuoc"):
        k = d[d.khang == 1]
        th.append(dict(thuoc=ab, khang=len(k), bo_sot_lin=int(k.chac_lin.sum()),
                       bo_sot_mlp=int(k.chac_mlp.sum()), dam_lin=round(float(d.chac_lin.mean()), 4),
                       dam_mlp=round(float(d.chac_mlp.mean()), 4)))
    TH = pd.DataFrame(th)
    TH.to_csv(OUT / "hap_theo_thuoc.csv", index=False)
    print("\n" + TH.to_string(index=False))
    O = phu_theo_o(M)
    O.to_csv(OUT / "hap_phu_theo_o.csv", index=False)
    print(f"\ndo phu theo o ({len(O)} o tu 20 quan sat chinh xac): lin {O.phu_lin.mean():.4f}, "
          f"mlp {O.phu_mlp.mean():.4f}; be rong lin {O.rong_lin.mean():.3f}, mlp {O.rong_mlp.mean():.3f}")
    g = G.set_index("nhom")
    bl, bm = int(g.loc["moi, gop", "bo_sot_lin"]), int(g.loc["moi, gop", "bo_sot_mlp"])
    dl, dm = float(g.loc["moi, gop", "dam_quyet_lin"]), float(g.loc["moi, gop", "dam_quyet_mlp"])
    pl, pm = float(O.phu_lin.mean()), float(O.phu_mlp.mean())
    nl, nm = int(g.loc["moi, bo Typhimurium", "bo_sot_lin"]), int(g.loc["moi, bo Typhimurium", "bo_sot_mlp"])
    sl, sm = int(g.loc["moi, bo sulfisoxazole", "bo_sot_lin"]), int(g.loc["moi, bo sulfisoxazole", "bo_sot_mlp"])
    print("\n=== CHAM ===")
    print(f"HAP1 mlp bo sot it hon lin, gop: {bm} so voi {bl} -> {'DAT' if bm < bl else 'TRUOT'}")
    print(f"HAP2 dam quyet mlp khong thap hon lin qua 0,02: {dm:.4f} so voi {dl:.4f} (hieu {dm - dl:+.4f})"
          f" -> {'DAT' if dm >= dl - 0.02 else 'TRUOT'}")
    print(f"HAP3 do phu theo o cach nhau khong qua 0,02: {pm:.4f} so voi {pl:.4f} (hieu {pm - pl:+.4f})"
          f" -> {'DAT' if abs(pm - pl) <= 0.02 else 'TRUOT'}")
    print(f"HAP4 ngoai Typhimurium mlp bo sot it hon: {nm} so voi {nl} -> {'DAT' if nm < nl else 'TRUOT'}")
    giam = 1 - bm / bl if bl else float("nan")
    print(f"HAP5 giam tuong doi tu 20 phan tram: {giam:.4f} -> {'DAT' if giam >= 0.20 else 'TRUOT'}")
    print(f"\nquy tac doc: bo sulfisoxazole thi mlp {sm}, lin {sl} "
          f"({'cung chieu' if (sm < sl) == (bm < bl) else 'DOI CHIEU'})")
    L = sorted(OUT.glob("hap_loso_*.csv"))
    if L:
        S = doc("hap_loso_*.csv")
        print(f"\n=== khung phu: bo mot serovar tren cohort, {len(S)} quan sat (mo ta, khong cham) ===")
        print(pd.DataFrame([tong(S, "cohort, bo mot serovar")]).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
