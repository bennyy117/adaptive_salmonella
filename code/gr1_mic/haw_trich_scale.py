"""Buoc 0 dot HAW: trich xuat khong giam sat ESM-2 8M (esm2_t6_8M_UR50D, 320d)
va ESM-2 150M (esm2_t30_150M_UR50D, 640d) cho 179 protein NDARO that VA 179 chuoi xao tron AA
(cung seed MD5 voi HAU/HAV), luu kem SHA-256 provenance.

Chi in phan bo cosine khong giam sat tren 99 protein huan luyen (khong nhin nhan hay 48 protein moi)
truoc khi viet PREREGISTRATION_HAW.md.
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from transformers import AutoModel, AutoTokenizer

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hau_bpe as HB  # noqa: E402

HAU = ROOT / "results/mic_bpe_graph_20270224"
OUT = ROOT / "results/mic_prog_scale_20270226"
OUT.mkdir(parents=True, exist_ok=True)


def read_fasta(path: Path):
    seqs = {}
    cur, buf = None, []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur, buf = ln[1:].split()[0], []
        elif ln.strip():
            buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


@torch.no_grad()
def encode_mean_esm2(accs, seq_dict, model_name, batch_size=8):
    print(f"Loading {model_name}...", flush=True)
    tok = AutoTokenizer.from_pretrained(model_name)
    mod = AutoModel.from_pretrained(model_name)
    mod.eval()
    d = mod.config.hidden_size
    means = np.zeros((len(accs), d), dtype=np.float32)
    t0 = time.time()
    for start in range(0, len(accs), batch_size):
        chunk_ids = accs[start:start + batch_size]
        chunk_seqs = ["".join(HB.tokenize_protein_base(seq_dict[a])) for a in chunk_ids]
        enc = tok(chunk_seqs, return_tensors="pt", padding=True, truncation=False)
        out = mod(**enc).last_hidden_state.cpu().numpy()
        for bi, sq in enumerate(chunk_seqs):
            L = len(sq)
            means[start + bi] = out[bi, 1:1 + L, :].mean(axis=0)
        if (start // batch_size) % 6 == 0 or start + batch_size >= len(accs):
            print(f"  {model_name.split('/')[-1]} {min(start + batch_size, len(accs))}/{len(accs)} ({time.time() - t0:.1f}s)", flush=True)
    return means


def print_train99_cos(tag, E_real, E_shuf, tr_idx):
    def _cc(E):
        X = E[tr_idx].astype(np.float64)
        Xc = X - X.mean(axis=0, keepdims=True)
        Xn = Xc / np.maximum(np.linalg.norm(Xc, axis=1, keepdims=True), 1e-12)
        C = Xn @ Xn.T
        iu = np.triu_indices(len(tr_idx), k=1)
        return C[iu]
    vr, vs = _cc(E_real), _cc(E_shuf)
    print(f"\n=== UNSUPERVISED TRAIN-99 CENTERED COSINE: {tag} ===")
    for nm, v in [("real", vr), ("shuf", vs)]:
        qs = np.quantile(v, [0.50, 0.90, 0.95, 0.98, 0.99])
        print(f"  {nm:5s}: med={qs[0]:.4f} q90={qs[1]:.4f} q95={qs[2]:.4f} q98={qs[3]:.4f} q99={qs[4]:.4f} max={v.max():.4f}")
    for thr in [0.70, 0.75, 0.80, 0.85, 0.90]:
        print(f"  thr>={thr:.2f}: real={(vr>=thr).sum():4d}  shuf={(vs>=thr).sum():4d}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()
    torch.set_num_threads(min(4, torch.get_num_threads()))

    meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    seqs = read_fasta(HAU / "ndaro_179_proteins.fasta")
    accs = meta.source_id.tolist()
    tr_idx = meta.index[meta.n_train_1677 >= 1].values

    shuf_seqs = {}
    for a in accs:
        sd = int(hashlib.md5(a.encode()).hexdigest()[:8], 16)
        shuf_seqs[a] = HB.shuffle_sequence(seqs[a], sd)

    files = []
    for tag, mname, bs in [
        ("esm2_8m", "facebook/esm2_t6_8M_UR50D", 16),
        ("esm2_150m", "facebook/esm2_t30_150M_UR50D", 4),
    ]:
        er = encode_mean_esm2(accs, seqs, mname, batch_size=bs)
        es = encode_mean_esm2(accs, shuf_seqs, mname, batch_size=bs)
        f_r, f_s = f"{tag}_mean_real.npy", f"{tag}_mean_shuf.npy"
        np.save(OUT / f_r, er)
        np.save(OUT / f_s, es)
        files.extend([f_r, f_s])
        print_train99_cos(tag, er, es, tr_idx)

    prov = dict(
        timestamp=time.strftime("%Y-%m-%d %H:%M:%S %z"),
        models=["facebook/esm2_t6_8M_UR50D", "facebook/esm2_t30_150M_UR50D"],
        n_proteins=len(accs),
        elapsed_sec=round(time.time() - t_all, 1),
        sha256={f: hashlib.sha256((OUT / f).read_bytes()).hexdigest() for f in files},
    )
    (OUT / "provenance_haw_scale.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print(f"\nDone in {time.time() - t_all:.1f}s -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
