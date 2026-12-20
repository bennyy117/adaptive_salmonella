"""Dot HH: chay DU phep so mo hinh tren BON loai, chia fold theo dong.

Dot HE chi lap lai duoc phan mot tham so vi chua co dac trung bo gen cho ba loai kia.
Gio da co chu giai gene mac phai (NDARO) va kieu trinh tu, nen chay duoc het cac nhanh:

  B0  hang so, khop bang hop ly co kiem duyet
  B1  tra bang ho gene, tuc tran cua du an
  B2  hoi quy ridge tren gia tri thay the, TUC CACH LAM HIEN HANH CUA NGANH
  M1  hoi quy tuyen tinh Gauss co kiem duyet trong ham hop ly
  M2  mo hinh thu tu tren luoi pha loang, doc ra ca ky vong va MUC NANG NHAT

Chia fold theo kieu trinh tu: moi ST nam tron trong mot fold, giong vai tro serovar o Salmonella.
Bo gen khong co ST thi thanh mot nhom rieng mot phan tu, nen khong bao gio ro ri qua fold.

  /c/Python313/python.exe code/gr1_mic/hh_chay.py --out results/mic_bon_loai_20270127
"""
from pathlib import Path
import argparse
import json
import re
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import chay_hc as H                                     # noqa: E402
import mo_hinh_thu_tu as TT                             # noqa: E402

LOAI = {"573": "Klebsiella pneumoniae", "562": "Escherichia coli", "287": "Pseudomonas aeruginosa"}
CU = ROOT / "results/mic_kiem_duyet_20270124"
SO_FOLD = 8


def ho_gene(r):
    """Doc ho gene ra tu product. BAY: truong `gene` thuong RONG o bang nay."""
    p = (r.get("product") or "").strip()
    if "=>" in p:
        h = p.split("=>")[-1].strip()
        h = re.sub(r"\s*family$", "", h, flags=re.I).strip()
        if h:
            return h
    g = (r.get("gene") or "").strip()
    if g:
        return re.sub(r"-\d+$", "", g)
    return p[:60] if p else None


def doc_mic(tx):
    d = pd.DataFrame(json.loads((CU / f"he_mic_{tx}.json").read_text()))
    d["genome_id"] = d.genome_id.astype(str)
    m = d.measurement.map(lambda x: re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip())
                          if isinstance(x, str) else None)
    d["sign"] = [(x.group(1) or "=") if x is not None else None for x in m]
    d["v"] = [float(x.group(2)) if x is not None else np.nan for x in m]
    d = d[d.v.notna() & (d.measurement_unit == "mg/L")].copy()
    d["t"] = d.v.map(H.snap)
    return d


def chia_fold(ids, st):
    """Moi ST tron trong mot fold; bo gen khong ST thanh nhom mot phan tu."""
    nhom = {}
    for i in ids:
        nhom.setdefault(st.get(i) or f"__rieng__{i}", []).append(i)
    tai = [0] * SO_FOLD
    gan = {}
    for k in sorted(nhom, key=lambda k: (-len(nhom[k]), k)):
        f = int(np.argmin(tai))
        tai[f] += len(nhom[k])
        for i in nhom[k]:
            gan[i] = f
    return gan


def luoi(t, kind):
    lv = np.sort(np.unique(t))
    if (kind == 2).any() and t[kind == 2].max() >= lv[-1]:
        lv = np.append(lv, lv[-1] + 1.0)
    return lv


def mot_thuoc(sub, X, fold, cot):
    """Tra bang chi so cho mot thuoc, gop qua cac fold."""
    t = sub.t.values
    sign = sub.sign.values
    lo, hi = H.intervals(t, sign)
    kind = np.where(np.isin(sign, ["<=", "<"]), 1, np.where(np.isin(sign, [">", ">="]), 2, 0))
    lv = luoi(t, kind)
    j = np.searchsorted(lv, t)
    ra = {k: [] for k in ["B0", "B1", "B2", "M1", "M2", "M2b"]}
    ea = {k: [] for k in ra}
    eak = {k: [] for k in ra}
    for f in range(SO_FOLD):
        te = fold == f
        tr = ~te
        if te.sum() < 5 or tr.sum() < 40 or len(np.unique(t[tr])) < 2:
            continue
        # B0 hang so
        mu0, s0 = H.fit_const(lo[tr], hi[tr])
        p0 = np.full(te.sum(), mu0)
        # B1 tra bang ho gene: trung vi cua cac bo gen cung ho so trong tap huan luyen
        kh = [tuple(r) for r in (X > 0).astype(int)]
        bang = {}
        for i in np.flatnonzero(tr):
            bang.setdefault(kh[i], []).append(t[i])
        bang = {a: float(np.median(b)) for a, b in bang.items()}
        p1 = np.array([bang.get(kh[i], mu0) for i in np.flatnonzero(te)])
        # B2 ridge tren gia tri thay the, cach lam hien hanh cua nganh
        Xt = np.c_[np.ones(len(t)), X]
        A = Xt[tr].T @ Xt[tr] + 1.0 * np.eye(Xt.shape[1])
        w = np.linalg.solve(A, Xt[tr].T @ t[tr])
        p2 = Xt[te] @ w
        # M1 tuyen tinh co kiem duyet
        b1, s1 = H.fit_cens_lin(X[tr], lo[tr], hi[tr], 1.0)
        p3 = b1[0] + X[te] @ b1[1:]
        # M2 thu tu co kiem duyet
        th, be = TT.fit(X[tr], j[tr], kind[tr], len(lv), lam=1.0)
        p4, p5, P = TT.predict_grid(th, be, X[te], lv)
        for k, p, s in [("B0", p0, s0), ("B1", p1, s0), ("B2", p2, s0),
                        ("M1", p3, s1), ("M2", p4, s0), ("M2b", p5, s0)]:
            if k in ("M2", "M2b"):
                # hop ly RIENG cua M2: voi quan sat bi kiem duyet phai CONG ca khoang,
                # khong duoc lay xac suat mot muc.
                C = np.cumsum(P, axis=1)
                jj = np.clip(j[te], 0, len(lv) - 1)
                n_ = np.arange(te.sum())
                pr = np.where(kind[te] == 1, C[n_, jj],
                              np.where(kind[te] == 2, 1.0 - C[n_, jj], P[n_, jj]))
                ll = float(np.mean(np.log(np.clip(pr, 1e-12, None))))
            else:
                ll = float(np.mean(H.cens_ll(p, s, lo[te], hi[te])))
            ra[k].append(ll)
            ea[k].append(float(np.mean(np.abs(np.round(p) - t[te]) <= 1)))
            eak[k].append(float(np.mean([
                (abs(round(a) - b) <= 1) or (sg in ("<=", "<") and round(a) <= b + 1)
                or (sg in (">", ">=") and round(a) >= b - 1)
                for a, b, sg in zip(p, t[te], sign[te])])))
    if not ra["B0"]:
        return None
    r = {"n": len(t), "so_fold": len(ra["B0"]), "kiem_duyet": float(np.mean(kind > 0)),
         "so_muc": len(lv), "so_ho": int((X.sum(axis=0) > 0).sum())}
    for k in ra:
        r[f"ll_{k}"] = float(np.mean(ra[k]))
        r[f"EA_{k}"] = float(np.mean(ea[k]))
        r[f"EAk_{k}"] = float(np.mean(eak[k]))
    return r


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    tat = []
    for tx, ten in LOAI.items():
        t0 = time.time()
        d = doc_mic(tx)
        gen = json.loads((out / f"hh_gene_{tx}.json").read_text())
        ml = json.loads((out / f"hh_mlst_{tx}.json").read_text())
        st = {str(r["genome_id"]): (str(r.get("mlst") or "").split(".")[-1] or None) for r in ml}
        st = {k: (v if v and v not in ("", "None") else None) for k, v in st.items()}
        hg = {}
        for r in gen:
            h = ho_gene(r)
            if h:
                hg.setdefault(str(r["genome_id"]), set()).add(h)
        thuoc = json.loads((out / f"hh_thuoc_{tx}.json").read_text())
        ids = sorted(set(d[d.antibiotic.isin(thuoc)].genome_id) & set(hg))
        dem = pd.Series([h for i in ids for h in hg[i]]).value_counts()
        ho = sorted(dem[dem >= max(10, len(ids) // 200)].index)
        M = pd.DataFrame(0, index=ids, columns=ho, dtype=float)
        for i in ids:
            for h in hg[i] & set(ho):
                M.at[i, h] = 1.0
        gan = chia_fold(ids, st)
        print(f"\n=== {ten}: {len(ids)} bo gen co ca MIC va gene, {len(ho)} ho gene, "
              f"{len(set(st.get(i) for i in ids)) - 1} ST, {len(thuoc)} thuoc", flush=True)
        for ab in thuoc:
            s = d[(d.antibiotic == ab) & d.genome_id.isin(ids)].drop_duplicates("genome_id")
            if len(s) < 200:
                continue
            X = M.loc[s.genome_id].values
            fo = np.array([gan[i] for i in s.genome_id])
            r = mot_thuoc(s.reset_index(drop=True), X, fo, ho)
            if r:
                r.update(loai=ten, taxon=tx, thuoc=ab)
                tat.append(r)
                print(f"  {ab[:26]:26s} n={r['n']:5d} kd={r['kiem_duyet']:.2f} "
                      f"ll M1 {r['ll_M1']:+.3f} B2 {r['ll_B2']:+.3f} | "
                      f"EA B2 {r['EA_B2']:.3f} M1 {r['EA_M1']:.3f} M2b {r['EA_M2b']:.3f}", flush=True)
        print(f"  ({time.time() - t0:.0f}s)", flush=True)
    T = pd.DataFrame(tat)
    T.to_csv(out / "hh_theo_thuoc.csv", index=False)
    print(f"\nda ghi {out / 'hh_theo_thuoc.csv'}  ({len(T)} cap loai thuoc)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bon_loai_20270127")
    main(ap.parse_args())
