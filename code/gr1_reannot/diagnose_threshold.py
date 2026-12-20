"""Mo vi sao VME chuyen vao Typhimurium van cao sau khi da va sul (R4 sai).

Chi mo ta: khong khop mo hinh moi nao ngoai dung mo hinh M2 da bao cao.

  .venv-string/bin/python code/gr1_reannot/diagnose_threshold.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E
CO, C, OUT = E.CO, E.C, E.OUT


def main():
    X, Xsul, Xall, R, labels, serovar, XI, lab_int, broth = E.load_all()
    rows = []
    for drug in ["FIS", "AMP"]:
        y = labels[drug].dropna()
        yi = lab_int[drug].dropna()
        model = LogisticRegression(C=1.0, max_iter=2000).fit(
            Xsul.loc[y.index].to_numpy(), y.to_numpy().astype(int))
        w = pd.Series(model.coef_[0], index=Xsul.columns)
        b = float(model.intercept_[0])
        truth = yi.to_numpy().astype(int)
        Xi = XI.loc[yi.index]
        ext_R = Xsul.loc[y.index[y == 1]]
        int_R = Xi[truth == 1]
        table = pd.DataFrame({"w": w, "mang_ngoai_tat_ca": Xsul.mean(),
                              "mang_noi_bo_tat_ca": XI.mean(),
                              "mang_ngoai_ca_R": ext_R.mean(),
                              "mang_noi_bo_ca_R": int_R.mean()})
        table["dong_gop_ngoai_R"] = table.w * table.mang_ngoai_ca_R
        table["dong_gop_noi_bo_R"] = table.w * table.mang_noi_bo_ca_R
        table = table.sort_values("dong_gop_ngoai_R", ascending=False)
        table.insert(0, "drug", drug)
        rows.append(table.reset_index(names="family"))
        print(f"\n===== {drug}: he so chan {b:.3f} =====")
        print(table[table.w.abs() > 0.3].round(3).to_string())
        logit_ext = ext_R.to_numpy() @ w.to_numpy() + b
        logit_int = int_R.to_numpy() @ w.to_numpy() + b
        print(f"logit trung vi ca R: ngoai {np.median(logit_ext):.2f}, "
              f"noi bo {np.median(logit_int):.2f}")
        print(f"so ho duong moi ca R: ngoai {ext_R.sum(axis=1).mean():.2f}, "
              f"noi bo {int_R.sum(axis=1).mean():.2f}")
        fams = [f for f in C.FAM_DRUG[drug] if f in Xsul.columns]
        causal_only = w[fams].max() + b
        print(f"logit cua mot bo gen CHI mang ho nhan qua manh nhat: {causal_only:.2f}")
        # ho so cua cac ca R noi bo bi bo sot
        missed = int_R[logit_int < 0]
        prof = missed.apply(lambda r: "+".join(c for c in missed.columns if r[c]), axis=1)
        print(f"ca R noi bo bi bo sot: {len(missed)}/{len(int_R)}; ho so pho bien:")
        print(prof.value_counts().head(8).to_string())
        hit = int_R[logit_int >= 0]
        prof2 = hit.apply(lambda r: "+".join(c for c in hit.columns if r[c]), axis=1)
        print("ca R noi bo bat duoc, ho so pho bien:")
        print(prof2.value_counts().head(5).to_string())
        prof3 = ext_R.apply(lambda r: "+".join(c for c in ext_R.columns if r[c]), axis=1)
        print("ca R ngoai, ho so pho bien:")
        print(prof3.value_counts().head(8).to_string())
    pd.concat(rows).to_csv(OUT / "threshold_diagnosis.csv", index=False)
    never = [f for f in XI.columns if XI[f].sum() == 0 and Xsul[f].sum() > 0]
    print("\nho co o ngoai nhung KHONG BAO GIO xuat hien noi bo:", never)
    print({f: round(float(Xsul[f].mean()), 4) for f in never})


if __name__ == "__main__":
    main()
