"""Vi du dung thu: mot phong thi nghiem nhan mot dong moi thi thuc te nhin thay gi.

Giu Kentucky ra ngoai, khop duong ong khuyen nghi tren bay dong con lai, roi in ra bang cho
chloramphenicol. Moi hang la mot bo gene that, voi gene no mang, tap du doan, can tren, loi goi
chac nhay, va MIC do duoc.

  /c/Python313/python.exe code/gr1_mic/vi_du_dung_thu.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import bo_du_doan_mic as BD                              # noqa: E402
import chay_hc as H                                      # noqa: E402

OUT = ROOT / "results/ban_thao_2_mic"
CAP = [("chloramphenicol", "Newport"), ("nalidixic acid", "Infantis")]


def mot_cap(lab, X, sv, AB, CHAM, ghi):
    smax, rmin = H.CLSI[AB]
    g = lab[lab.antibiotic == AB].drop_duplicates("genome_id").reset_index(drop=True)
    g["serovar"] = g.genome_id.map(sv)
    Xg = X.loc[g.genome_id]
    te = (g.serovar == CHAM).values
    itr, ite = np.flatnonzero(~te), np.flatnonzero(te)
    khang = (g.t >= np.log2(rmin)).astype(int).values

    m = BD.BoDuDoanMIC(alpha=0.10, can_bang=True, cheo_dong=True, trong_so=True)
    m.fit(Xg.values[itr], g.t.values[itr], g.sign.values[itr],
          g.serovar.values[itr], khang=khang[itr])
    Xte = Xg.values[ite]
    tap = m.tap_du_doan(Xte)
    ct = m.can_tren(Xte)
    chac = m.goi_chac_nhay(Xte, smax)
    mucs = m.muc_

    def khoang(v):
        k = np.flatnonzero(v)
        return (f"{2 ** mucs[k[0]]:g} to {2 ** mucs[k[-1]]:g}" if len(k) > 1
                else (f"{2 ** mucs[k[0]]:g}" if len(k) else "empty"))
    gen = Xg.columns[(Xg.values[ite].sum(axis=0) > 0)]
    r = pd.DataFrame({
        "genome": g.genome_id.values[ite],
        "genes": [", ".join(gen[Xg.values[ite][i][Xg.columns.isin(gen)] > 0]) or "none"
                  for i in range(len(ite))],
        "set_mg_L": [khoang(tap[i]) for i in range(len(ite))],
        "set_levels": tap.sum(axis=1),
        "upper_bound_mg_L": [f"{2 ** mucs[c]:g}" for c in ct],
        "confident_susceptible": chac,
        "measured": [f"{s if s != '=' else ''}{2 ** t:g}"
                     for s, t in zip(g.sign.values[ite], g.t.values[ite])],
        "truly_resistant": khang[ite].astype(bool),
    })
    r["outcome"] = np.where(r.confident_susceptible & r.truly_resistant, "MISSED",
                            np.where(r.confident_susceptible, "confident, correct",
                                     np.where(r.truly_resistant, "flagged, correct",
                                              "no confident call")))
    r.insert(0, "serovar", CHAM)
    r.insert(0, "drug", AB)
    print(f"=== {AB}, giu {CHAM} ra ngoai, {len(r)} bo gene ===")
    print(r.outcome.value_counts().to_string())
    print(f"\nngung nhay CLSI {smax} mg/L, ngung khang {rmin} mg/L, "
          f"luoi {[f'{2 ** v:g}' for v in mucs]}")
    print(f"\nti le dam quyet {chac.mean():.3f}, so muc trung binh {tap.sum(axis=1).mean():.3f}")
    sel = pd.concat([d.head(2) for _, d in r.groupby("outcome")])
    print("\n=== vai hang dai dien, moi ket cuc hai hang ===")
    print(sel[["genes", "set_mg_L", "upper_bound_mg_L", "confident_susceptible",
               "measured", "outcome"]].to_string(index=False))
    print()
    ghi.append(r)
    return sel


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    ghi, bang = [], []
    for ab, cham in CAP:
        bang.append(mot_cap(lab, X, sv, ab, cham, ghi))
    pd.concat(ghi).to_csv(OUT / "vi_du_dung_thu.csv", index=False)
    pd.concat(bang).to_csv(OUT / "bang_2.csv", index=False)
    print(f"da ghi {OUT / 'vi_du_dung_thu.csv'} va {OUT / 'bang_2.csv'}")


if __name__ == "__main__":
    main()
