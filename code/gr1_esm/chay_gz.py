"""Dot GZ: bieu dien ESM-2 theo tung SNP cho khang quinolone, dung dung cach thay mo ta.

Cach dung (y thay, muc 1 va 2): lay protein chung goc LT2, thay tung axit amin tai vi tri SNP bang
residue cua chung dang xet, nen protein moi dai DUNG BANG protein goc; dua qua ESM-2 lay bieu dien
320 chieu moi residue. Roi tang cuong bieu dien tai vi tri dot bien bang nam cach (muc 3):

  V1  alpha * trung binh residue khong dot bien + (1-alpha) * trung binh residue dot bien   (muc 3.1)
  V2  moi SNP: alpha * tong co trong so attention tren residue khong dot bien
               + (1-alpha) * vector tai residue dot bien                                     (muc 3.2)
  V3  trung binh tren cua so +-N residue quanh SNP                                           (cua so N)
  V4  N residue co attention cao nhat voi vi tri dot bien                                    (top-N attention)
  V5  N residue gan nhat trong khong gian 3D voi vi tri dot bien                             (y AlphaFold)

Bon moc so sanh: B1 luat dem (thuc hanh chuan), B2 one-hot ho so thay the, B3 diem BLOSUM62 cua phep
thay the, B4 hieu tinh chat ly hoa.

Chot truoc o results/esm_qrdr_20270123/PREREGISTRATION_GZ.md. KHONG doi tep nay sau khi chay.

  /c/Python313/python.exe code/gr1_esm/chay_gz.py --out results/esm_qrdr_20270123
"""
from pathlib import Path
import argparse
import json
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
AF = ROOT / "data/alphafold_topo"
ESM_NAME = "facebook/esm2_t6_8M_UR50D"
# vi tri tui gan quinolone, danh so 1 (QRDR kinh dien)
TUI = {"gyrA": [83, 87], "parC": [80, 84]}
ALPHAS = [0.0, 0.3, 0.5, 0.7, 1.0]
NS = [4, 6, 8, 12, 16]

AA = "ACDEFGHIKLMNPQRSTVWY"
# tinh chat ly hoa: Kyte-Doolittle ky nuoc, the tich residue (A^3), dien tich
KD = dict(zip("AVLIPFMWGSTCYNQDEKRH",
              [1.8, 4.2, 3.8, 4.5, -1.6, 2.8, 1.9, -0.9, -0.4, -0.8,
               -0.7, 2.5, -1.3, -3.5, -3.5, -3.5, -3.5, -3.9, -4.5, -3.2]))
VOL = dict(zip("AVLIPFMWGSTCYNQDEKRH",
                [88.6, 140.0, 166.7, 166.7, 112.7, 189.9, 162.9, 227.8, 60.1, 89.0,
                 116.1, 108.5, 193.6, 114.1, 143.8, 111.1, 138.4, 168.6, 173.4, 153.2]))
CHG = {a: 0.0 for a in AA}
CHG.update({"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.5})


def blosum62():
    """BLOSUM62 tu Biopython neu co, neu khong thi bang rut gon nhung du cho 20 axit amin."""
    try:
        from Bio.Align import substitution_matrices
        m = substitution_matrices.load("BLOSUM62")
        return {(a, b): float(m[a, b]) for a in AA for b in AA}
    except Exception:                                      # noqa: BLE001
        txt = """A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4"""
        order = "ARNDCQEGHILKMFPSTWYV"
        out = {}
        for line in txt.strip().splitlines():
            p = line.split()
            for b, v in zip(order, p[1:]):
                out[(p[0], b)] = float(v)
        return out


def canon_mic(v, grid=np.array([2.0 ** k for k in range(-8, 8)])):
    if not np.isfinite(v) or v <= 0:
        return np.nan
    return float(grid[np.argmin(np.abs(np.log2(grid) - np.log2(v)))])


def ca_coords(pdb, n_res):
    """Toa do CA theo so thu tu residue (1-based)."""
    xyz = np.full((n_res + 1, 3), np.nan)
    for line in Path(pdb).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            i = int(line[22:26])
            if 1 <= i <= n_res:
                xyz[i] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
    return xyz


def load_data(out):
    ref = json.loads((out / "tham_chieu_lt2.json").read_text())
    snp = pd.read_csv(out / "topo_snp.csv", dtype={"key": str}).fillna({"snp": "", "snp_qrdr": ""})
    S = snp.pivot(index="key", columns="gene", values="snp")
    St = snp.pivot(index="key", columns="gene", values="trang_thai")
    ok = (St[["gyrA", "parC"]] == "so_duoc").all(axis=1)

    raw = pd.DataFrame(json.load(open(ROOT / "data/string_pilot/bvbrc_current/raw_ast.json")))
    raw["genome_id"] = raw.genome_id.astype(str)
    d = raw[raw.antibiotic == "ciprofloxacin"].copy()

    def pv(x):
        m = re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip()) if isinstance(x, str) else None
        return float(m.group(2)) if m else np.nan
    d["v"] = d.measurement.map(pv)
    d = d[d.v.notna()]
    d["c"] = d.v.map(canon_mic)
    mic = d.groupby("genome_id").c.median().map(canon_mic)

    m0 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    sv = m0.set_index(m0.columns[0]).serovar

    uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    X = uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric)
    pmqr = pd.Series((X[["qnr", "oqx", "aac6Ib-cr"]].to_numpy() > 0).sum(axis=1), index=X.index)

    idx = [k for k in S.index if ok.get(k, False)]
    D = pd.DataFrame(index=idx)
    for g in ["gyrA", "parC"]:
        D[g] = S.reindex(idx)[g].fillna("")
    D["serovar"] = sv.reindex(idx)
    D["mic"] = mic.reindex(idx)
    D["pmqr"] = pmqr.reindex(idx).fillna(0)
    D["qrdr"] = [" ".join(x for x in (
        " ".join(s for s in (D.gyrA[k], D.parC[k]) if s)).split()
        if int(x[1:-1]) in TUI["gyrA" if x in (D.gyrA[k] or "").split() else "parC"]) for k in idx]
    return ref, D


def qrdr_profile(row):
    out = []
    for g in ["gyrA", "parC"]:
        for s in (row[g] or "").split():
            if int(s[1:-1]) in TUI[g]:
                out.append(f"{g}:{s}")
    return "+".join(sorted(out)) if out else "WT"


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    ref, D = load_data(out)
    D["profile"] = D.apply(qrdr_profile, axis=1)
    D["n_qrdr"] = D.profile.map(lambda p: 0 if p == "WT" else len(p.split("+")))
    D = D[D.mic.notna() & D.serovar.notna()]
    D["y"] = np.log2(D.mic)
    print(f"bo gen dung duoc: {len(D)}  (dot bien QRDR: {int((D.n_qrdr>0).sum())})", flush=True)
    print("ho so:", D.profile.value_counts().to_dict(), flush=True)

    # ---------- ESM-2 ----------
    import torch
    from transformers import AutoTokenizer, AutoModel
    tok = AutoTokenizer.from_pretrained(ESM_NAME)
    mdl = AutoModel.from_pretrained(ESM_NAME, attn_implementation="eager")
    mdl.eval()
    DIM = mdl.config.hidden_size
    print(f"ESM-2 {ESM_NAME}: {DIM} chieu", flush=True)

    def protein_dot_bien(gene, snps):
        """Thay tung SNP vao protein chung goc -> protein cung chieu dai (muc 2 cua y thay)."""
        s = list(ref[gene])
        pos = []
        for x in (snps or "").split():
            p = int(x[1:-1])
            assert s[p - 1] == x[0], f"{gene} {x}: chung goc co {s[p-1]}"
            s[p - 1] = x[-1]
            pos.append(p)
        return "".join(s), pos

    cache = {}

    def embed(seq):
        if seq in cache:
            return cache[seq]
        enc = tok(seq, return_tensors="pt")
        with torch.no_grad():
            o = mdl(**enc, output_attentions=True)
        h = o.last_hidden_state[0, 1:-1].numpy()                       # bo <cls> va <eos>
        at = torch.stack(o.attentions).mean(dim=(0, 2))[0, 1:-1, 1:-1].numpy()
        cache[seq] = (h, at)
        return cache[seq]

    xyz = {"gyrA": ca_coords(AF / "AF-P37411.pdb", len(ref["gyrA"])),
           "parC": ca_coords(AF / "AF-P26973.pdb", len(ref["parC"]))}
    d3 = {}
    for g in ["gyrA", "parC"]:
        c = xyz[g]
        d3[g] = np.sqrt(((c[:, None, :] - c[None, :, :]) ** 2).sum(-1))
    print("khoang cach 3D da tinh:", {g: d3[g].shape for g in d3}, flush=True)

    B = blosum62()
    feats = {}

    def readouts(row):
        """Tra ve dict cach_doc -> vector, cho mot bo gen."""
        per = {}
        for gene in ["gyrA", "parC"]:
            seq, pos = protein_dot_bien(gene, row[gene])
            pos = [p for p in pos if p in TUI[gene]] or pos           # uu tien vi tri QRDR
            if not pos:
                continue
            h, at = embed(seq)
            n = len(seq)
            mut = np.array(pos) - 1
            non = np.setdiff1d(np.arange(n), mut)
            per.setdefault("V1_mut", []).append(h[mut].mean(axis=0))
            per.setdefault("V1_non", []).append(h[non].mean(axis=0))
            for p in mut:
                w = at[p, non]
                w = w / w.sum() if w.sum() > 0 else np.full(len(non), 1 / len(non))
                per.setdefault("V2_att", []).append(w @ h[non])
                per.setdefault("V2_mut", []).append(h[p])
                for N in NS:
                    lo, hi = max(0, p - N), min(n, p + N + 1)
                    per.setdefault(f"V3_{N}", []).append(h[lo:hi].mean(axis=0))
                    top = non[np.argsort(-at[p, non])[:N]]
                    per.setdefault(f"V4_{N}", []).append(h[top].mean(axis=0))
                    dd = d3[gene][p + 1, 1:n + 1].copy()
                    dd[p] = np.inf
                    near = np.argsort(dd)[:N]
                    per.setdefault(f"V5_{N}", []).append(h[near].mean(axis=0))
        return {k: np.mean(v, axis=0) for k, v in per.items()}

    mu = D[D.n_qrdr > 0]
    print(f"tinh bieu dien cho {len(mu)} bo gen mang dot bien QRDR...", flush=True)
    for i, (k, row) in enumerate(mu.iterrows()):
        feats[k] = readouts(row)
        if i % 50 == 0:
            print(f"  {i}/{len(mu)} (cache {len(cache)} protein)", flush=True)
    print(f"xong, {len(cache)} protein duy nhat qua ESM-2", flush=True)

    keys = list(mu.index)
    zero = np.zeros(DIM)

    def mat(name, alpha=None):
        if name == "V1":
            return np.array([alpha * feats[k].get("V1_non", zero)
                             + (1 - alpha) * feats[k].get("V1_mut", zero) for k in keys])
        if name == "V2":
            return np.array([alpha * feats[k].get("V2_att", zero)
                             + (1 - alpha) * feats[k].get("V2_mut", zero) for k in keys])
        return np.array([feats[k].get(name, zero) for k in keys])

    # ---------- moc so sanh ----------
    sub_of = {}
    for k in keys:
        for s in mu.profile[k].split("+"):
            sub_of.setdefault(k, []).append(s)
    all_subs = sorted({s for v in sub_of.values() for s in v})
    print("thay the rieng biet:", all_subs, flush=True)

    B1 = np.array([[min(mu.n_qrdr[k], 2) + mu.pmqr[k]] for k in keys], dtype=float)
    B2 = np.array([[1.0 if s in sub_of[k] else 0.0 for s in all_subs] for k in keys])
    def bl(k):
        v = [B.get((s.split(":")[1][0], s.split(":")[1][-1]), 0.0) for s in sub_of[k]]
        return [float(np.mean(v)), float(np.sum(v)), float(len(v))]
    B3 = np.array([bl(k) for k in keys])
    def ph(k):
        rows = []
        for s in sub_of[k]:
            a, b = s.split(":")[1][0], s.split(":")[1][-1]
            rows.append([KD[b] - KD[a], VOL[b] - VOL[a], CHG[b] - CHG[a]])
        return list(np.mean(rows, axis=0)) + [float(len(rows))]
    B4 = np.array([ph(k) for k in keys])

    Y = mu.y.to_numpy()
    SV = mu.serovar.to_numpy()

    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline

    def cv(Xm, groups, label):
        """RMSE gop qua cac lan bo mot nhom."""
        pred = np.full(len(Y), np.nan)
        for g in np.unique(groups):
            te = groups == g
            tr = ~te
            if tr.sum() < 5 or len(np.unique(Y[tr])) < 2:
                continue
            m = make_pipeline(StandardScaler(), Ridge(alpha=1.0)).fit(Xm[tr], Y[tr])
            pred[te] = m.predict(Xm[te])
        ok = np.isfinite(pred)
        if ok.sum() == 0:
            return np.nan, 0
        return float(np.sqrt(((pred[ok] - Y[ok]) ** 2).mean())), int(ok.sum())

    # nhom "bo mot thay the": moi bo gen gan vao thay the hiem nhat no mang
    rare = {s: sum(1 for k in keys if s in sub_of[k]) for s in all_subs}
    g_sub = np.array([min(sub_of[k], key=lambda s: rare[s]) for k in keys])

    rows = []
    cand = {"B1_luat_dem": B1, "B2_one_hot": B2, "B3_blosum62": B3, "B4_ly_hoa": B4}
    for a in ALPHAS:
        cand[f"V1_a{a}"] = mat("V1", a)
        cand[f"V2_a{a}"] = mat("V2", a)
    for N in NS:
        for v in ["V3", "V4", "V5"]:
            cand[f"{v}_N{N}"] = mat(f"{v}_{N}")
    for name, Xm in cand.items():
        r1, n1 = cv(Xm, SV, name)
        r2, n2 = cv(Xm, g_sub, name)
        rows.append(dict(cach_doc=name, chieu=Xm.shape[1],
                         rmse_bo_serovar=r1, n_serovar=n1,
                         rmse_bo_thay_the=r2, n_thay_the=n2))
    R = pd.DataFrame(rows)
    R.to_csv(out / "gz_ket_qua.csv", index=False)
    print("\n=== RMSE log2 MIC ciprofloxacin ===")
    print(R.sort_values("rmse_bo_thay_the").to_string(index=False))

    # GZ5: khoang cach 3D cua thay the ngoai QRDR toi tui gan thuoc
    dist = []
    for k in D.index:
        for gene in ["gyrA", "parC"]:
            for s in (D[gene][k] or "").split():
                p = int(s[1:-1])
                if p in TUI[gene]:
                    continue
                dd = min(d3[gene][p, q] for q in TUI[gene])
                dist.append(dict(key=k, gene=gene, snp=s, d_tui=dd))
    Dd = pd.DataFrame(dist)
    Dd.to_csv(out / "gz_khoang_cach_3d.csv", index=False)
    if len(Dd):
        print(f"\n=== GZ5: {len(Dd)} thay the ngoai QRDR, khoang cach toi tui gan thuoc ===")
        print(f"  trung vi {Dd.d_tui.median():.1f} A; phan tu 80 phan tram nho nhat tu "
              f"{Dd.d_tui.quantile(0.2):.1f} A; ty le tu 15 A tro len = {(Dd.d_tui>=15).mean():.3f}")
        print(Dd.groupby(["gene", "snp"]).d_tui.agg(["size", "min"]).sort_values("size", ascending=False).head(15).to_string())
    print("\nda ghi", out / "gz_ket_qua.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/esm_qrdr_20270123")
    main(ap.parse_args())
