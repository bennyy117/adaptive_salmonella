"""Dot HAI, buoc 1b: chot do phat lam cho tung nhanh tu ket qua chinh tren bon thuoc NGOAI nghien cuu.

Quy tac (viet truoc khi co so): log hop ly gop = tong (ll * n_te) / tong n_te tren moi o cua bon
thuoc; chon lam lon nhat trong cac lam co log hop ly gop cach muc tot nhat khong qua 1e-4.

  /c/Python313/python.exe code/gr1_mic/hai_chot_lam.py
"""
from pathlib import Path
import json
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_gcn_thu_tu_20270221"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 200)
    F = pd.concat([pd.read_csv(p) for p in sorted(OUT.glob("hai_chinh_phan*.csv"))],
                  ignore_index=True)
    F["lln"] = F.ll * F.n_te
    G = F.groupby(["nhanh", "lam"]).agg(lln=("lln", "sum"), n=("n_te", "sum"), so_o=("ll", "size"),
                                         buoc=("so_buoc", "mean"), grad=("grad", "median"))
    G["ll_gop"] = G.lln / G.n
    # theo tung thuoc, de xem chon co nhat quan giua cac thuoc khong
    D = F.groupby(["nhanh", "lam", "thuoc"]).apply(lambda d: (d.ll * d.n_te).sum() / d.n_te.sum(),
                                                    include_groups=False).unstack("thuoc")
    print("=== log hop ly gop tren bon thuoc ngoai nghien cuu ===")
    print(G[["so_o", "n", "ll_gop", "buoc", "grad"]].round(4).to_string())
    print("\n=== theo thuoc ===")
    print(D.round(4).to_string())
    chot = {}
    for nh, g in G.reset_index().groupby("nhanh"):
        if nh == "lin":
            continue
        tot = g.ll_gop.max()
        ung = g[g.ll_gop >= tot - 1e-4]
        chot[nh] = float(ung.lam.max())
    lin = float(G.loc[("lin", 1.0), "ll_gop"]) if ("lin", 1.0) in G.index else float("nan")
    print(f"\nCHOT lam: {chot}   (tuyen tinh lam 1: ll gop {lin:.4f})")
    for nh, v in chot.items():
        print(f"   {nh}: ll gop o lam chot {float(G.loc[(nh, v), 'll_gop']):.4f}  "
              f"so voi tuyen tinh {float(G.loc[(nh, v), 'll_gop']) - lin:+.4f}")
    (OUT / "hai_lam_chot.json").write_text(json.dumps(dict(
        lam=chot, quy_tac="lam lon nhat trong vong 1e-4 cua log hop ly gop tot nhat, "
                          "bo mot serovar, bon thuoc ngoai nghien cuu",
        ll_gop_tuyen_tinh=lin), ensure_ascii=False, indent=1), encoding="utf-8")
    G.reset_index().to_csv(OUT / "hai_chinh_tong.csv", index=False)


if __name__ == "__main__":
    main()
