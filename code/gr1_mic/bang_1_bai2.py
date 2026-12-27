"""Bang 1 cua ban thao thu hai: tom tat theo tung thuoc. Moi con so doc tu tep ket qua.

  /c/Python313/python.exe code/gr1_mic/bang_1_bai2.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import chay_hi as I                                     # noqa: E402
from hah_kha_thi import nhan_khang                      # noqa: E402

OUT = ROOT / "results/ban_thao_2_mic"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)].copy()
    THUOC = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    DT = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                     index_col=0)
    HT = pd.read_csv(ROOT / "results/mic_trong_so_20270209/ht_theo_thuoc.csv", index_col=0)
    # Nhan khang dung theo CLSI (dot HAM, results/mic_nhan_dung_20270222/hs_theo_thuoc.csv)
    HS = pd.read_csv(ROOT / "results/mic_nhan_dung_20270222/hs_theo_thuoc.csv", index_col=0)
    o = []
    for ab in THUOC:
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        t, sign = g.t.values, g.sign.values
        kind = np.where(np.isin(sign, ["<=", "<"]), 1,
                        np.where(np.isin(sign, [">", ">="]), 2, 0))
        lv = I.luoi(t, kind)
        smax, rmin = H.CLSI.get(ab, (None, None))
        kh = float(nhan_khang(t, kind, rmin, "kiem_duyet").mean()) if rmin else np.nan
        o.append(dict(
            drug=ab, genomes=len(g), grid_levels=len(lv),
            censored=float((kind != 0).mean()),
            resistant=kh,
            essential_agreement=float(DT.EA[ab]) if ab in DT.index else np.nan,
            coverage_split=float(HT.phu_A_sach[ab]) if ab in HT.index else np.nan,
            coverage_best=float(HT.phu_D[ab]) if ab in HT.index else np.nan,
            levels_best=float(HT.rong_D[ab]) if ab in HT.index else np.nan,
            missed_baseline=float(HS.bo_sot_A[ab]) if ab in HS.index
            and pd.notna(HS.bo_sot_A.get(ab)) else np.nan,
            missed_weighted=float(HS.bo_sot_B[ab]) if ab in HS.index
            and pd.notna(HS.bo_sot_B.get(ab)) else np.nan))
    D = pd.DataFrame(o).set_index("drug")
    D.to_csv(OUT / "bang_1.csv")
    print(D.round(4).to_string())
    print(f"\nda ghi {OUT / 'bang_1.csv'}")


if __name__ == "__main__":
    main()
