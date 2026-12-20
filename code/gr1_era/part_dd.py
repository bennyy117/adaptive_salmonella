"""Dot DD: mo hinh hoc duoc ho gene nao gay thuoc nao khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_dd.py > results/gr1_era_20261209/part_dd_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DD.md.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_gcn")); sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import train as T              # noqa: E402
import train_identity as TI    # noqa: E402
import train_families as TF    # noqa: E402
import cat as K                # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
MIN_TRAIN = 5
REPS, HAT = 10000, 20261209
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
data = T.GraphDataset()
_, n_nodes = TI.node_ids(data)
Xfam, _, _, _ = K.load_internal()
HO = list(Xfam.columns)
fam = Xfam.reindex(data.ids).to_numpy() > 0
splits = json.loads((T.DATA / "splits.json").read_text())

cos_rows, probe_rows, du_dieu_kien = [], [], {}
for d in GD:
    train = np.asarray(splits[d]["train"], dtype=int)
    co_mat = fam[train].sum(axis=0)
    hop_le = [j for j in range(len(HO)) if co_mat[j] >= MIN_TRAIN]
    du_dieu_kien[d] = hop_le
    ck = torch.load(OUT / f"cx_ho_gene/{d}_best.pt", weights_only=False)
    model = TF.FamModel(n_nodes + len(HO)); model.load_state_dict(ck["state_dict"]); model.eval()
    E = model.e.weight.detach().numpy()[n_nodes:]
    N = E / np.linalg.norm(E, axis=1, keepdims=True)
    cos = N @ N.T
    trong = set(CAT[d])
    for a in range(len(hop_le)):
        for b in range(a + 1, len(hop_le)):
            i, j = hop_le[a], hop_le[b]
            cos_rows.append(dict(thuoc=d, ho_a=HO[i], ho_b=HO[j], cosin=float(cos[i, j]),
                                 cung_danh_muc=(HO[i] in trong) and (HO[j] in trong)))
    # phep do hai: bo gen tong hop chi mang dung mot ho
    data.prepare(train)
    mean = np.asarray(data.scaler["mean"]); scale = np.asarray(data.scaler["scale"])
    extra = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))
    B = TF.FamBatcher(np.eye(len(HO), dtype=bool), n_nodes, extra)
    with torch.no_grad():
        p = 1 / (1 + np.exp(-model(*B(np.arange(len(HO)))).numpy()))
    for j in range(len(HO)):
        probe_rows.append(dict(thuoc=d, ho=HO[j], xac_suat=float(p[j]), trong_danh_muc=HO[j] in trong,
                               so_bo_gen_huan_luyen=int(co_mat[j]), du_dieu_kien=j in hop_le))
C = pd.DataFrame(cos_rows); PR = pd.DataFrame(probe_rows)
C.round(4).to_csv(OUT / "dd_cosin_cap_ho.csv", index=False)
PR.round(4).to_csv(OUT / "dd_do_mot_ho.csv", index=False)
pd.set_option("display.width", 220)
print("ho du dieu kien (co mat o it nhat 5 bo gen huan luyen):",
      {d: [HO[j] for j in v] for d, v in du_dieu_kien.items()})

tt = []
for d in GD:
    c = C[C.thuoc == d]
    a = c[c.cung_danh_muc].cosin; b = c[~c.cung_danh_muc].cosin
    tt.append(dict(thuoc=d, n_cap=len(c), n_cung=len(a), cosin_cung=a.mean() if len(a) else np.nan,
                   cosin_khac=b.mean() if len(b) else np.nan,
                   cao_hon=bool(len(a) and a.mean() > b.mean())))
TT = pd.DataFrame(tt)
print("\ncosin cap ho:\n" + TT.round(4).to_string(index=False))

rng = np.random.default_rng(HAT)
def thong_ke(chon):
    sa = na = sb = nb = 0.0
    for d in GD:
        c = C[C.thuoc == d]
        if not len(c):
            continue
        tr = chon[d]
        m = np.array([(r.ho_a in tr) and (r.ho_b in tr) for r in c.itertuples()])
        sa += c.cosin[m].sum(); na += m.sum(); sb += c.cosin[~m].sum(); nb += (~m).sum()
    if na == 0 or nb == 0:
        return np.nan
    return sa / na - sb / nb
that = thong_ke({d: set(CAT[d]) for d in GD})
dem = 0
for _ in range(REPS):
    chon = {}
    for d in GD:
        hop = [HO[j] for j in du_dieu_kien[d]]
        k = len([h for h in hop if h in set(CAT[d])])
        chon[d] = set(rng.choice(hop, k, replace=False)) if k and k <= len(hop) else set()
    v = thong_ke(chon)
    if not np.isnan(v) and v >= that:
        dem += 1
p_hv = (dem + 1) / (REPS + 1)
print(f"\nthong ke that (cosin cung tru cosin khac, gop) {that:+.4f}, p hoan vi mot phia {p_hv:.4f} ({REPS} lan)")

print("\nphep do mot ho, nam ho cao nhat moi thuoc:")
for d in GD:
    q = PR[(PR.thuoc == d) & PR.du_dieu_kien].sort_values("xac_suat", ascending=False)
    print(f"  {d}: " + ", ".join(f"{r.ho} {r.xac_suat:.3f}{'*' if r.trong_danh_muc else ''}" for r in q.head(5).itertuples())
          + f"   | danh muc: {sorted(set(CAT[d]) & set(q.ho))}")
dinh = [(d, PR[(PR.thuoc == d) & PR.du_dieu_kien].sort_values("xac_suat", ascending=False).iloc[0]) for d in GD]
n3 = sum(bool(r.trong_danh_muc) for _, r in dinh)
trung = []
for d in GD:
    q = PR[(PR.thuoc == d) & PR.du_dieu_kien]
    a = q[q.trong_danh_muc].xac_suat; b = q[~q.trong_danh_muc].xac_suat
    trung.append(bool(len(a) and len(b) and a.median() > b.median()))
    print(f"  {d}: trung vi trong danh muc {a.median() if len(a) else float('nan'):.4f} ({len(a)} ho), "
          f"ngoai {b.median() if len(b) else float('nan'):.4f} ({len(b)} ho)")

print("\n" + "=" * 30, "cham du doan")
n1 = int(TT.cao_hon.sum())
print(f"DD1 du doan: it nhat 3 tren 5 mo hinh co cosin cung danh muc cao hon -> {n1}/5 -> {'dat' if n1 >= 3 else 'TRUOT'}")
print(f"DD2 du doan: p hoan vi gop duoi 0,05 -> {p_hv:.4f} -> {'dat' if p_hv < 0.05 else 'TRUOT'}")
print(f"DD3 du doan: it nhat 4 tren 5 thuoc co ho dinh nam trong danh muc -> {n3}/5 "
      f"({[(d, r.ho) for d, r in dinh]}) -> {'dat' if n3 >= 4 else 'TRUOT'}")
print(f"DD4 du doan: ca nam thuoc co trung vi trong danh muc cao hon -> {sum(trung)}/5 -> "
      f"{'dat' if all(trung) else 'TRUOT'}")
