"""Dot HAL, chan doan SAU KHI CHAM (khong chot truoc, gan nhan nhu vay o moi noi dung).

1. Ca R bo sot ma phep ghep bat: allele nao cua danh muc lam viec ay.
2. Ca phep ghep van bo sot (deu la ca khang khong mang allele): doc o dau, sat diem gay khong.
3. Ca khang khong mang allele: duong ong bat duoc bao nhieu, o serovar moi va doi chung.

  /c/Python313/python.exe code/gr1_mic/hal_chan_doan.py > results/mic_ghep_ngoai_20270222/hal_chan_doan.txt
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                      # noqa: E402
import hal_allele as AL                                  # noqa: E402

OUT = ROOT / "results/mic_ghep_ngoai_20270222"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    T = pd.read_csv(OUT / "hal_theo_bo_gen.csv", dtype={"genome_id": str})
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype=str)
    sp["ky"] = AL.ky_hieu(sp)
    r = [AL.gan_B(s if isinstance(s, str) else "", p) for s, p in zip(sp.ky, sp["product"])]
    sp["th"] = [x[0] for x in r]
    sp["nhan"] = sp.ky.where(sp.ky.notna(), "[san pham] " + sp["product"].fillna("").str.split("=> ").str[-1])
    F = pd.read_csv(HAG / "hag_dac_trung_P1a.csv", dtype={"genome_id": str}).set_index("genome_id")

    def allele(gid, ma):
        s = sp[(sp.genome_id == gid) & sp.th.map(lambda t: isinstance(t, set) and ma in t)]
        return ";".join(sorted(set(s.nhan)))

    print("== 1. ca R bo sot ma phep ghep bat (SAU KHI CHAM) ==")
    y = T.khang == 1
    bat = T[y & (T.chac_R == 1) & (T.chac_ghep == 0)].copy()
    bat["allele"] = [allele(g, AL.MA[a]) for g, a in zip(bat.genome_id, bat.thuoc)]
    bat["ho_dac_trung_aac_ant_aph"] = [int(F.loc[g, ["aac", "ant", "aph"]].sum()) for g in bat.genome_id]
    print(bat.groupby(["tap", "thuoc", "allele"]).size().to_string())
    g = bat[(bat.tap == "moi") & (bat.thuoc == "gentamicin")]
    print(f"\n  gentamicin, serovar moi: {len(g)} ca; mang grdA {int(g.allele.str.contains('grdA').sum())}, "
          f"armA {int(g.allele.str.contains('armA').sum())}; co ho aac, ant hay aph trong dac trung P1a: "
          f"{int((g.ho_dac_trung_aac_ant_aph > 0).sum())}")
    print("  grdA va armA co trong 30 ho dac trung cua duong ong khong:",
          [c for c in F.columns if c.lower().startswith(("grd", "arm"))] or "KHONG")

    print("\n== 2. ca phep ghep van bo sot (SAU KHI CHAM) ==")
    con = T[y & (T.chac_ghep == 1)].copy()
    con["log2_R"] = np.log2(con.thuoc.map(lambda a: H.CLSI[a][1]))
    con["cach_R"] = con.t - con.log2_R
    con["doc"] = con.sign.where(con.sign != "=", "") + (2.0 ** con.t).map(lambda v: f"{v:g}")
    print(con.groupby(["tap", "thuoc", "doc"]).size().to_string())
    for tap in ["moi", "doi_chung"]:
        c = con[con.tap == tap]
        sat = ((c.kind == 0) & (c.cach_R == 0)) | ((c.kind == 2) & (c.cach_R == -1))
        print(f"  [{tap}] {len(c)} ca; doc dung o diem gay R hoac '> R/2' (sat diem gay): {int(sat.sum())}")

    print("\n== 3. ca khang khong mang allele: duong ong bat duoc bao nhieu (SAU KHI CHAM) ==")
    for tap in ["moi", "doi_chung"]:
        k = T[(T.tap == tap) & y & (T.mang_allele == 0)]
        print(f"  [{tap}] {len(k)} ca; R bat {int((k.chac_R == 0).sum())}, R bo sot {int((k.chac_R == 1).sum())}")
        print(k.groupby("thuoc").apply(lambda d: f"{int((d.chac_R == 0).sum())}/{len(d)}",
                                       include_groups=False).to_string())
    bat.to_csv(OUT / "hal_chan_doan_bat.csv", index=False)
    con.to_csv(OUT / "hal_chan_doan_con.csv", index=False)


if __name__ == "__main__":
    main()
