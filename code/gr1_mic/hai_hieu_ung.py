"""Dot HAI, phan tich phu MO TA, viet SAU chot truoc va KHONG cham: mo hinh hoc gi cho tung ho gene.

Hieu ung don cua ho f = eta(chi mang f) - eta(khong mang gi), tren thang logit tich luy. Voi lin day
chinh la beta_f. Khop tren TOAN BO bo gen cua moi thuoc (khong giu lai gi), vi day la mo ta mo hinh hoc
gi chu khong phai do du doan. Hoi: lan truyen tren do thi co lam hieu ung cua ho co che "ro" sang cac
ho dong xuat hien voi no khong.

  /c/Python313/python.exe code/gr1_mic/hai_hieu_ung.py > results/mic_gcn_thu_tu_20270221/hieu_ung_hai.txt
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
import mo_hinh_thu_tu as TT                             # noqa: E402
import hai_mo_hinh as HM                                # noqa: E402
from hai_chinh import ma_tran_ke, MAX_ITER              # noqa: E402

OUT = ROOT / "results/mic_gcn_thu_tu_20270221"


def main(out=None):
    out = Path(out) if out else OUT
    sys.stdout.reconfigure(encoding="utf-8")
    torch.set_num_threads(1)
    LAM = json.loads((OUT / "hai_lam_chot.json").read_text(encoding="utf-8"))["lam"]
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    ten = list(X.columns)
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    o = []
    for ab in THUOC:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id").reset_index(drop=True)
        Xg = X.loc[g.genome_id].values
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        j = np.searchsorted(lv, t)
        K = len(lv)
        co = Xg.sum(0) >= 5
        E = np.vstack([np.zeros(len(ten)), np.eye(len(ten))])
        th, be = TT.fit(Xg, j, kind, K, lam=1.0)
        hu = {"lin": be}
        for nh in ["mlp", "gcn", "xao", "don"]:
            A_mu, _ = ma_tran_ke(nh, Xg, HM.hat_giong(ab, "toan_bo", "do_thi"))
            _, f, _ = HM.fit_hoc("mlp" if nh == "mlp" else "gcn", Xg, j, kind, K, lam=LAM[nh],
                                 seed=HM.hat_giong(ab, "toan_bo"), A_mu=A_mu, max_iter=MAX_ITER)
            e = f(E)
            hu[nh] = e[1:] - e[0]
        A = HM.do_thi(Xg)
        # ho co che = ho co he so tuyen tinh lon nhat trong cac ho co it nhat 5 bo gen mang
        im = int(np.argmax(np.where(co, be, -np.inf)))
        m = ten[im]
        lang = [i for i in np.flatnonzero(A[im]) if co[i]]
        xa = [i for i in np.flatnonzero(~A[im]) if co[i] and i != im]
        for nh, h in hu.items():
            # ti le hieu ung cua lang gieng so voi hieu ung cua chinh ho co che
            r = dict(thuoc=ab, co_che=m, nhanh=nh, hieu_ung_co_che=float(h[im]),
                     tb_lang_gieng=float(np.mean(h[lang])) if lang else np.nan,
                     tb_khong_lang_gieng=float(np.mean(h[xa])) if xa else np.nan,
                     so_lang_gieng=len(lang))
            o.append(r)
        print(f"{ab:28s} co che {m:7s} lang gieng {[ten[i] for i in lang]}", flush=True)
    R = pd.DataFrame(o)
    R.to_csv(out / "hai_hieu_ung.csv", index=False)
    pd.set_option("display.width", 220)
    print("\n=== hieu ung don cua ho co che, va trung binh cua cac ho LANG GIENG no tren do thi that ===")
    print(R.pivot(index="thuoc", columns="nhanh", values="hieu_ung_co_che").round(2).to_string())
    print()
    print(R.pivot(index="thuoc", columns="nhanh", values="tb_lang_gieng").round(2).to_string())
    print()
    print(R.pivot(index="thuoc", columns="nhanh", values="tb_khong_lang_gieng").round(2).to_string())


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
