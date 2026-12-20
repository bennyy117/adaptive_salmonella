"""Dot HAI, kiem phu MO TA: tran 1.500 buoc co giau mot GCN tot hon khong.

Chi tren thuoc NGOAI nghien cuu (ampicillin, tetracycline), lam da chot cho gcn, bo mot serovar,
khop voi toi da 1.500 (nhu chay chinh), 3.000 va 6.000 buoc.

  /c/Python313/python.exe code/gr1_mic/hai_hoi_tu.py > results/mic_gcn_thu_tu_20270221/hoi_tu_hai.txt
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
import hai_mo_hinh as HM                                # noqa: E402

OUT = ROOT / "results/mic_gcn_thu_tu_20270221"


def main(out=None):
    out = Path(out) if out else OUT
    sys.stdout.reconfigure(encoding="utf-8")
    hang = []
    torch.set_num_threads(1)
    lam = json.loads((OUT / "hai_lam_chot.json").read_text(encoding="utf-8"))["lam"]["gcn"]
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    lab["serovar"] = lab.genome_id.map(sv)
    print(f"gcn, lam {lam}, thuoc ngoai nghien cuu; log hop ly giu lai theo so buoc toi da")
    tong = {1500: [], 3000: [], 6000: []}
    for ab in ["ampicillin", "tetracycline"]:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        sero = g.serovar.values
        for cham in ["Infantis", "Kentucky", "Newport"]:
            itr, ite = np.flatnonzero(sero != cham), np.flatnonzero(sero == cham)
            A_mu = HM.chuan_hoa(HM.do_thi(Xg[itr]))
            dong = f"  {ab:13s} {cham:9s}"
            for mi in tong:
                th, f, info = HM.fit_hoc("gcn", Xg[itr], j[itr], kind[itr], len(lv), lam=lam,
                                         seed=HM.hat_giong(ab, cham, "chinh"), A_mu=A_mu, max_iter=mi)
                ll = HM.ll_tu_eta(th, f(Xg[ite]), j[ite], kind[ite])
                tong[mi].append(ll)
                hang.append(dict(thuoc=ab, cham=cham, toi_da=mi, so_buoc=info["so_buoc"],
                                 grad_max=info["grad_max"], ll=ll))
                dong += f"  {mi} buoc: {ll:.4f} ({info['so_buoc']} buoc, grad {info['grad_max']:.1e})"
            print(dong, flush=True)
    print("trung binh: " + "  ".join(f"{k} buoc {np.mean(v):.4f}" for k, v in tong.items()))
    pd.DataFrame(hang).to_csv(out / "hai_hoi_tu.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
