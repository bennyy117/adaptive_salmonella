"""Bo sung A12: gop cot + che cot (cm), va huan luyen chi tren nhan sach.

  .venv-string/bin/python code/gr1_reannot/run_a12.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_attack as A
import run_a10 as T
CO, C, OUT = T.CO, T.C, T.OUT
EXCLUSIVE = {("FIS", "sul"), ("TET", "tet"), ("AUG", "blaCMY"), ("FOX", "blaCMY"),
             ("AXO", "blaCMY")}


def fit_cm(Xtr, ytr, cm, seed=20261120, p=0.5, copies=20):
    Z = T.collapsed(Xtr, cm)
    mask = np.zeros(Z.shape[1], bool)
    mask[-1] = True                       # cot bat-ky la cot nhan qua duy nhat
    return A.fit("masked", Z, ytr, mask, seed=seed, p=p, copies=copies)[0]


def lofo(Xu, cols, lab):
    rows = []
    Xn = Xu.to_numpy()
    for drug in CO.PRIMARY:
        y = lab[drug].to_numpy()
        has = ~np.isnan(y)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        ncausal = Xn[:, cm].sum(axis=1)
        for j in np.where(cm)[0]:
            carrier = Xn[:, j] > 0
            te = has & carrier & (ncausal == 1) & (y == 1)
            tr = has & ~carrier
            if te.sum() < T.MIN_TEST:
                continue
            m = fit_cm(Xn[tr], y[tr].astype(int), cm)
            p = m.predict_proba(T.collapsed(Xn[te], cm))[:, 1]
            rows.append(dict(drug=drug, family=cols[j], n_test=int(te.sum()),
                             exclusive=(drug, cols[j]) in EXCLUSIVE,
                             miss=float((p < 0.5).mean())))
    return pd.DataFrame(rows)


def loso(Xu, cols, lab, ser, clean):
    cells = CO.eligible_cells(lab, ser, CO.PRIMARY)
    rows, pooled, skipped = [], [], []
    for _, cell in cells.iterrows():
        drug = cell.drug
        y = lab[drug]
        yc = clean[drug]
        te = y.index[y.notna() & (ser == cell.serovar)]
        tr = y.index[y.notna() & (ser != cell.serovar)]
        trc = yc.index[yc.notna() & (ser != cell.serovar)]
        truth = y.loc[te].to_numpy().astype(int)
        cm = np.array([c in C.FAM_DRUG[drug] for c in cols])
        Xte = Xu.loc[te].to_numpy()
        sc = {}
        m = fit_cm(Xu.loc[tr].to_numpy(), y.loc[tr].to_numpy().astype(int), cm)
        sc["cm"] = m.predict_proba(T.collapsed(Xte, cm))[:, 1]
        ytc = yc.loc[trc].to_numpy().astype(int)
        if ytc.sum() >= 10:
            Xc = Xu.loc[trc].to_numpy()
            m, s = A.fit("full", Xc, ytc, cm)
            sc["full_sach"] = A.proba(m, s, Xte)
            m, s = A.fit("full", T.collapsed(Xc, cm), ytc, cm)
            sc["collapsed_sach"] = A.proba(m, s, T.collapsed(Xte, cm))
        else:
            skipped.append((drug, cell.serovar, int(ytc.sum())))
        for arm, p in sc.items():
            rows.append(dict(drug=drug, serovar=cell.serovar, arm=arm, n_pos=int(truth.sum()),
                             n_train=len(trc) if arm.endswith("sach") else len(tr),
                             n_miss=int(((p < 0.5) & (truth == 1)).sum()), **A.rates(truth, p)))
            pooled.append(pd.DataFrame(dict(key=te, drug=drug, arm=arm, score=p)))
    pooled = pd.concat(pooled)
    out = []
    for (drug, arm), sub in pooled.groupby(["drug", "arm"]):
        t = clean.loc[sub.key, drug]
        keep = t.notna().to_numpy()
        truth = t.to_numpy()[keep].astype(int)
        out.append(dict(drug=drug, arm=arm, n=int(keep.sum()), n_pos=int(truth.sum()),
                        **A.rates(truth, sub.score.to_numpy()[keep])))
    return pd.DataFrame(rows), pd.DataFrame(out), skipped


def main():
    Xu, cols, lab, ser, clean = T.load()
    lf = lofo(Xu, cols, lab)
    lf.to_csv(OUT / "a12_lofo.csv", index=False)
    print("===== LOFO nhanh cm =====")
    print(lf.round(4).to_string(index=False))
    res, cl, skipped = loso(Xu, cols, lab, ser, clean)
    res.to_csv(OUT / "a12_loso.csv", index=False)
    old = pd.read_csv(OUT / "a10_clean.csv")
    cl = pd.concat([cl, old])
    cl.to_csv(OUT / "a12_clean.csv", index=False)
    print("o bi bo vi thieu ca khang sach:", skipped)
    print("so o moi nhanh:", res.groupby("arm").size().to_dict())
    print("\n===== LOSO moi nhan (chi nhanh moi) =====")
    print(res.groupby("arm")[["ap", "vme", "me"]].mean().round(4).to_string())
    cmn = cl.groupby("arm")[["ap", "vme", "me"]].mean()
    print("\n===== nhan sach, gom theo thuoc =====")
    print(cmn.round(4).to_string())
    for m in ("vme", "me", "ap"):
        print(m)
        print(cl.pivot(index="drug", columns="arm", values=m).round(4).to_string())
    print(cl[cl.arm.isin(["cm", "full_sach"])].pivot(index="drug", columns="arm",
                                                      values="n").to_string())
    hei = res[(res.serovar == "Heidelberg") & (res.drug == "AXO")].set_index("arm").n_miss
    print("\nHeidelberg AXO, so ca bo sot:", hei.to_dict())

    v = []
    def judge(code, value, ok, rule):
        v.append(dict(code=code, value=float(value), passed=bool(ok), rule=rule))
    judge("A12.1_vme", cmn.loc["cm", "vme"], cmn.loc["cm", "vme"] <= 0.040, "<= 0.040")
    judge("A12.1_ap", cmn.loc["cm", "ap"], cmn.loc["cm", "ap"] >= 0.9661, ">= 0.9661")
    open_ = lf[~lf.exclusive].miss.mean()
    judge("A12.2", open_, open_ <= 0.10, "<= 0.10 (sau o con ho khac)")
    judge("A12.2_doc_quyen", lf[lf.exclusive].miss.mean(), lf[lf.exclusive].miss.mean() >= 0.9,
          ">= 0.9 (du doan, khong phai tieu chi)")
    judge("A12.3", cmn.loc["full_sach", "vme"], cmn.loc["full_sach", "vme"] <= 0.050, "<= 0.050")
    judge("A12.4_sach", hei.get("collapsed_sach", np.nan), hei.get("collapsed_sach", 99) <= 3,
          "<= 3/36")
    judge("A12.4_cm", hei["cm"], hei["cm"] <= 3, "<= 3/36")
    v = pd.DataFrame(v)
    v.to_csv(OUT / "verdicts_A12.csv", index=False)
    print("\n===== phan xu A12 =====")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
