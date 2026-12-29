"""Buoc 0 dot HAV: trich xuat nhung tien huan luyen THUC TE (khong dung bat ky nhan MIC hay danh muc thuoc nao):
  1. Protein Language Model: facebook/esm2_t12_35M_UR50D (480 chieu, ca mean-pool va per-residue)
     cho 179 trinh tu protein RefSeq NDARO that VA 179 trinh tu xao tron AA (doi chung am nghiem ngat,
     cung seed MD5 voi dot HAU).
  2. Chemical Language Model: DeepChem/ChemBERTa-77M-MTR (384 chieu, ca mean-pool va per-token)
     cho 22 SMILES khang sinh tu PubChem (cung tep drug_smiles.csv cua dot HAU).

Luu kem SHA-256 provenance vao results/mic_esm2_homgraph_20270225/.
Chi in phan bo do tuong dong cosine KHONG GIAM SAT tren 99 protein huan luyen de chon nguong
truoc khi viet PREREGISTRATION_HAV.md (tuyet doi khong nhin nhan hay 48 protein moi).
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
OUT = ROOT / "results/mic_esm2_homgraph_20270225"
OUT.mkdir(parents=True, exist_ok=True)

ESM_MODEL = "facebook/esm2_t12_35M_UR50D"
CHEM_MODEL = "DeepChem/ChemBERTa-77M-MTR"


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
def encode_proteins_esm2(accs, seq_dict, model_name=ESM_MODEL, batch_size=8):
    print(f"Loading {model_name}...", flush=True)
    tok = AutoTokenizer.from_pretrained(model_name)
    mod = AutoModel.from_pretrained(model_name)
    mod.eval()
    d_model = mod.config.hidden_size

    means = np.zeros((len(accs), d_model), dtype=np.float32)
    cls_embs = np.zeros((len(accs), d_model), dtype=np.float32)
    res_dict = {}

    t0 = time.time()
    for start in range(0, len(accs), batch_size):
        chunk_ids = accs[start:start + batch_size]
        chunk_seqs = ["".join(HB.tokenize_protein_base(seq_dict[a])) for a in chunk_ids]
        # ESM-2 uses RoPE so lengths > 1022 work cleanly without truncation
        enc = tok(chunk_seqs, return_tensors="pt", padding=True, truncation=False)
        out = mod(**enc).last_hidden_state.cpu().numpy()  # (B, T, D)
        for bi, (acc, sq) in enumerate(zip(chunk_ids, chunk_seqs)):
            L = len(sq)
            # Token 0 is <cls>, tokens 1..L are amino acids, token L+1 is <eos>
            res = out[bi, 1:1 + L, :]  # (L, D)
            assert res.shape[0] == L, f"Length mismatch for {acc}: {res.shape[0]} vs {L}"
            idx = start + bi
            cls_embs[idx] = out[bi, 0, :]
            means[idx] = res.mean(axis=0)
            res_dict[acc] = res.astype(np.float16)
        if (start // batch_size) % 5 == 0 or start + batch_size >= len(accs):
            print(f"  ESM-2 encoded {min(start + batch_size, len(accs))}/{len(accs)} ({time.time() - t0:.1f}s)", flush=True)
    return means, cls_embs, res_dict


@torch.no_grad()
def encode_drugs_chemberta(smi_df, model_name=CHEM_MODEL):
    print(f"Loading {model_name}...", flush=True)
    tok = AutoTokenizer.from_pretrained(model_name)
    mod = AutoModel.from_pretrained(model_name)
    mod.eval()
    d_model = mod.config.hidden_size

    drugs = smi_df.drug.tolist()
    smiles = smi_df.smiles.tolist()
    means = np.zeros((len(drugs), d_model), dtype=np.float32)
    tok_dict = {}
    tok_str_dict = {}

    for i, (dr, sm) in enumerate(zip(drugs, smiles)):
        enc = tok(sm, return_tensors="pt", truncation=True, max_length=512)
        out = mod(**enc).last_hidden_state[0].cpu().numpy()  # (T, D)
        ids = enc["input_ids"][0].cpu().tolist()
        toks = tok.convert_ids_to_tokens(ids)
        # Exclude special tokens [CLS] (first) and [SEP] (last)
        inner = out[1:-1] if len(out) > 2 else out
        inner_toks = toks[1:-1] if len(toks) > 2 else toks
        means[i] = inner.mean(axis=0)
        tok_dict[dr] = inner.astype(np.float32)
        tok_str_dict[dr] = inner_toks
    print(f"  ChemBERTa encoded {len(drugs)} drugs, dim={d_model}", flush=True)
    return means, tok_dict, tok_str_dict


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    t_all = time.time()
    torch.set_num_threads(min(4, torch.get_num_threads()))

    meta = pd.read_csv(HAU / "ndaro_179_meta.csv")
    seqs = read_fasta(HAU / "ndaro_179_proteins.fasta")
    smi_df = pd.read_csv(HAU / "drug_smiles.csv")
    accs = meta.source_id.tolist()

    # Exact same deterministic MD5 shuffling as HAU
    shuf_seqs = {}
    for a in accs:
        sd = int(hashlib.md5(a.encode()).hexdigest()[:8], 16)
        shuf_seqs[a] = HB.shuffle_sequence(seqs[a], sd)

    # 1. ESM-2 real + shuffled
    m_real, c_real, r_real = encode_proteins_esm2(accs, seqs)
    m_shuf, c_shuf, r_shuf = encode_proteins_esm2(accs, shuf_seqs)

    np.save(OUT / "esm2_mean_real.npy", m_real)
    np.save(OUT / "esm2_cls_real.npy", c_real)
    np.save(OUT / "esm2_mean_shuf.npy", m_shuf)
    np.save(OUT / "esm2_cls_shuf.npy", c_shuf)
    np.savez_compressed(OUT / "esm2_res_real.npz", **r_real)
    np.savez_compressed(OUT / "esm2_res_shuf.npz", **r_shuf)

    # 2. ChemBERTa-77M-MTR
    ch_mean, ch_toks, ch_tok_strs = encode_drugs_chemberta(smi_df)
    np.save(OUT / "chemberta_mean.npy", ch_mean)
    np.savez_compressed(OUT / "chemberta_tok.npz", **ch_toks)
    (OUT / "chemberta_tok_strs.json").write_text(json.dumps(ch_tok_strs, indent=2), encoding="utf-8")

    # 3. Unsupervised cosine similarity distribution on 99 TRAINING proteins ONLY (no unseen proteins, no labels!)
    tr_idx = meta.index[meta.n_train_1677 >= 1].tolist()
    X_tr = m_real[tr_idx].astype(np.float64)
    X_tr_n = X_tr / np.maximum(np.linalg.norm(X_tr, axis=1, keepdims=True), 1e-12)
    C_tr = X_tr_n @ X_tr_n.T
    iu = np.triu_indices(len(tr_idx), k=1)
    vals_real = C_tr[iu]

    Xs_tr = m_shuf[tr_idx].astype(np.float64)
    Xs_tr_n = Xs_tr / np.maximum(np.linalg.norm(Xs_tr, axis=1, keepdims=True), 1e-12)
    Cs_tr = Xs_tr_n @ Xs_tr_n.T
    vals_shuf = Cs_tr[iu]

    # Also check centered cosine (after subtracting training mean embedding — standard for PLM anisotropy!)
    mu_tr = X_tr.mean(axis=0, keepdims=True)
    Xc_tr = X_tr - mu_tr
    Xc_tr_n = Xc_tr / np.maximum(np.linalg.norm(Xc_tr, axis=1, keepdims=True), 1e-12)
    Cc_tr = Xc_tr_n @ Xc_tr_n.T
    vals_cent = Cc_tr[iu]

    Xsc_tr = Xs_tr - Xs_tr.mean(axis=0, keepdims=True)
    Xsc_tr_n = Xsc_tr / np.maximum(np.linalg.norm(Xsc_tr, axis=1, keepdims=True), 1e-12)
    Csc_tr = Xsc_tr_n @ Xsc_tr_n.T
    vals_shuf_cent = Csc_tr[iu]

    print("\n=== UNSUPERVISED ESM-2 COSINE DISTRIBUTION ON 99 TRAIN PROTEINS (4,851 pairs) ===")
    for lbl, v in [("raw_real", vals_real), ("raw_shuf", vals_shuf),
                   ("centered_real", vals_cent), ("centered_shuf", vals_shuf_cent)]:
        qs = np.quantile(v, [0.50, 0.90, 0.95, 0.98, 0.99, 0.995])
        print(f"  {lbl:14s}: med={qs[0]:.4f} q90={qs[1]:.4f} q95={qs[2]:.4f} "
              f"q98={qs[3]:.4f} q99={qs[4]:.4f} q995={qs[5]:.4f} max={v.max():.4f}")

    # Check train-only nearest-neighbor centered cosine distribution (excluding self)
    np.fill_diagonal(Cc_tr, -1.0)
    nn_real = Cc_tr.max(axis=1)
    np.fill_diagonal(Csc_tr, -1.0)
    nn_shuf = Csc_tr.max(axis=1)
    print(f"  Train-99 1-NN centered cos (real): q25={np.quantile(nn_real,0.25):.3f} med={np.median(nn_real):.3f} q75={np.quantile(nn_real,0.75):.3f}")
    print(f"  Train-99 1-NN centered cos (shuf): q25={np.quantile(nn_shuf,0.25):.3f} med={np.median(nn_shuf):.3f} q75={np.quantile(nn_shuf,0.75):.3f}")
    for thr in [0.40, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90]:
        print(f"    centered_cos >= {thr:.2f}: real_edges={(vals_cent >= thr).sum():4d}  shuf_edges={(vals_shuf_cent >= thr).sum():4d}")

    # Save provenance
    files = [
        "esm2_mean_real.npy", "esm2_cls_real.npy",
        "esm2_mean_shuf.npy", "esm2_cls_shuf.npy",
        "esm2_res_real.npz", "esm2_res_shuf.npz",
        "chemberta_mean.npy", "chemberta_tok.npz", "chemberta_tok_strs.json",
    ]
    prov = dict(
        timestamp=time.strftime("%Y-%m-%d %H:%M:%S %z"),
        esm_model=ESM_MODEL,
        chem_model=CHEM_MODEL,
        n_proteins=len(accs),
        esm_dim=int(m_real.shape[1]),
        n_drugs=len(smi_df),
        chem_dim=int(ch_mean.shape[1]),
        elapsed_sec=round(time.time() - t_all, 1),
        sha256={f: hashlib.sha256((OUT / f).read_bytes()).hexdigest() for f in files},
    )
    (OUT / "provenance_hav.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print(f"\nDone in {time.time() - t_all:.1f}s -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
