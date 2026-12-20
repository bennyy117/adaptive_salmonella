"""AP bao hoa, con VME thi khong: duong cong theo chi so lam sang.

VME va F1 da duoc neu truoc trong ke hoach la chi so bao kem, khong gan gia
thuyet nao. Muc nay vi vay la quan sat co chi so neu truoc, khong phai phep thu
gia thuyet chot truoc.

  .venv-string/bin/python code/gr1_scaling/vme_curve.py
"""
from pathlib import Path
import sys
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
from summarise import boot_mean, perm_p, paired

OUT = CO.OUT
LEVELS = ["175", "350", "700", "1400", "all"]


def main():
    curve = pd.read_csv(OUT / "curve_family.csv")
    curve = curve[curve.drug.isin(CO.PRIMARY) & (curve.arm == "B")]
    per = {lv: curve[curve.budget.astype(str) == lv]
           .groupby(["drug", "serovar"])[["ap", "f1", "vme"]].mean() for lv in LEVELS}
    rows = []
    for lv in LEVELS:
        for metric in ("ap", "f1", "vme"):
            m, lo, hi = boot_mean(per[lv][metric].to_numpy())
            rows.append(dict(level=lv, metric=metric, mean=m, lo=lo, hi=hi))
    table = pd.DataFrame(rows).pivot(index="level", columns="metric",
                                     values=["mean", "lo", "hi"]).reindex(LEVELS)
    print("Duong cong nhanh B theo ba chi so")
    print(table.round(4).to_string())

    rows = []
    for metric in ("ap", "f1", "vme"):
        for lv in ["175", "700"]:
            _, d = paired(per["all"][metric], per[lv][metric])
            m, lo, hi = boot_mean(d)
            rows.append(dict(metric=metric, so_voi=lv, delta_tat_ca_tru_muc_nay=m,
                             lo=lo, hi=hi, p=perm_p(d)))
    diff = pd.DataFrame(rows)
    print("\nChenh giua dung tat ca du lieu va dung mot phan")
    print(diff.round(4).to_string(index=False))
    pd.DataFrame(rows).to_csv(OUT / "vme_curve_diff.csv", index=False)
    table.to_csv(OUT / "vme_curve.csv")


if __name__ == "__main__":
    main()
