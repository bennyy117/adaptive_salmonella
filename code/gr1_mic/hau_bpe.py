"""Bo tach tu BPE (Sennrich 2016) cho trinh tu protein & SMILES thuoc,
bo tach 3-mer co dinh, doi chung xao tron trinh tu, va bo dac trung hoa ly kieu iFeature.

Tat ca fit BPE / SVD / chuan hoa deu chay THUAN tren tap huan luyen (khong ro ri).
"""
from collections import Counter
import re

import numpy as np

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_SET = set(AA20)

# Bang tinh chat hoa ly chuan (Kyte-Doolittle, khoi luong, nhom CTDC theo iFeature / Dubchak)
KD_HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
AA_MW = {
    "A": 89.1, "R": 174.2, "N": 132.1, "D": 133.1, "C": 121.2,
    "Q": 146.2, "E": 147.1, "G": 75.1, "H": 155.2, "I": 131.2,
    "L": 131.2, "K": 146.2, "M": 149.2, "F": 165.2, "P": 115.1,
    "S": 105.1, "T": 119.1, "W": 204.2, "Y": 181.2, "V": 117.1,
}
# 7 nhom CTDC chuan (moi nhom chia 20 axit amin thanh 3 lop -> 21 dac trung CTDC)
CTDC_GROUPS = [
    ("RKEDQN", "GASTPHY", "CLVIMFW"),          # hydrophobicity (PRAM900101)
    ("GASTPDC", "NVEQIL", "MHKFRYW"),          # normalized van der Waals volume
    ("LIFWCMVY", "PATGS", "HQRKNED"),          # polarity
    ("GASDT", "CPNVEQIL", "KMHFRYW"),          # polarizability
    ("KR", "ANCQGHILMFPSTWYV", "DE"),          # charge
    ("EALMQKRH", "VIYCWFT", "GNPSD"),          # secondary structure propensity
    ("ALFCGIVW", "RKQEND", "MPSTHY"),          # solvent accessibility
]

# Regex tach nguyen tu/ky hieu co so cua SMILES (giu nguyen Cl, Br, [N+], [O-], ...)
SMILES_ATOM_RE = re.compile(r"(\[[^\]]+\]|Br|Cl|Si|Se|@@|@|==|!=|%\d\d|.)")


def tokenize_smiles_base(smiles: str):
    return SMILES_ATOM_RE.findall(smiles.strip())


def tokenize_protein_base(seq: str):
    return [c for c in seq.strip().upper() if c in AA_SET]


class BPETokenizer:
    """Byte-Pair Encoding chinh xac theo Sennrich et al. (2016)."""

    def __init__(self, target_vocab_size: int = 128, mode: str = "protein"):
        self.target_vocab_size = target_vocab_size
        self.mode = mode
        self.merges = []       # list of (tok_a, tok_b) -> merged_tok
        self.vocab = {}        # tok -> id
        self.id_to_tok = []

    def _base(self, s: str):
        return tokenize_protein_base(s) if self.mode == "protein" else tokenize_smiles_base(s)

    def fit(self, sequences):
        corpus = [self._base(s) for s in sequences if s]
        base_syms = sorted({tok for seq in corpus for tok in seq})
        self.merges = []
        cur_vocab = list(base_syms)
        while len(cur_vocab) < self.target_vocab_size:
            pairs = Counter()
            for seq in corpus:
                for a, b in zip(seq, seq[1:]):
                    pairs[(a, b)] += 1
            if not pairs:
                break
            # deterministic tie-break: (-freq, pair)
            best_pair, best_freq = min(pairs.items(), key=lambda kv: (-kv[1], kv[0]))
            if best_freq < 2:
                break
            merged = best_pair[0] + best_pair[1]
            self.merges.append((best_pair[0], best_pair[1], merged))
            if merged not in cur_vocab:
                cur_vocab.append(merged)
            # apply merge in-place
            a0, b0 = best_pair
            new_corpus = []
            for seq in corpus:
                out = []
                i, n = 0, len(seq)
                while i < n:
                    if i + 1 < n and seq[i] == a0 and seq[i + 1] == b0:
                        out.append(merged)
                        i += 2
                    else:
                        out.append(seq[i])
                        i += 1
                new_corpus.append(out)
            corpus = new_corpus
        self.id_to_tok = ["<UNK>"] + cur_vocab
        self.vocab = {t: i for i, t in enumerate(self.id_to_tok)}
        return self

    def encode_with_spans(self, s: str):
        """Tra ve (token_ids, tokens, spans) voi spans la (start_idx, end_idx) tren chuoi co so."""
        seq = self._base(s)
        spans = [(i, i + 1) for i in range(len(seq))]
        for a0, b0, merged in self.merges:
            out_tok, out_sp = [], []
            i, n = 0, len(seq)
            while i < n:
                if i + 1 < n and seq[i] == a0 and seq[i + 1] == b0:
                    out_tok.append(merged)
                    out_sp.append((spans[i][0], spans[i + 1][1]))
                    i += 2
                else:
                    out_tok.append(seq[i])
                    out_sp.append(spans[i])
                    i += 1
            seq, spans = out_tok, out_sp
        ids = np.array([self.vocab.get(t, 0) for t in seq], dtype=np.int32)
        return ids, seq, spans

    def encode(self, s: str):
        return self.encode_with_spans(s)[0]


class KmerTokenizer:
    """Bo tach k-mer co dinh (doi chung voi BPE)."""

    def __init__(self, k: int = 3, max_vocab: int = 512):
        self.k = k
        self.max_vocab = max_vocab
        self.vocab = {}
        self.id_to_tok = []

    def fit(self, sequences):
        cnt = Counter()
        for s in sequences:
            aa = "".join(tokenize_protein_base(s))
            for i in range(len(aa) - self.k + 1):
                cnt[aa[i:i + self.k]] += 1
        top = [tok for tok, _ in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[:self.max_vocab - 1]]
        self.id_to_tok = ["<UNK>"] + top
        self.vocab = {t: i for i, t in enumerate(self.id_to_tok)}
        return self

    def encode_with_spans(self, s: str):
        aa = "".join(tokenize_protein_base(s))
        toks = [aa[i:i + self.k] for i in range(max(0, len(aa) - self.k + 1))]
        spans = [(i, i + self.k) for i in range(len(toks))]
        ids = np.array([self.vocab.get(t, 0) for t in toks], dtype=np.int32)
        return ids, toks, spans

    def encode(self, s: str):
        return self.encode_with_spans(s)[0]


def shuffle_sequence(seq: str, seed: int) -> str:
    """Xao tron thu tu axit amin giu nguyen do dai va thanh phan AA."""
    rng = np.random.default_rng(seed)
    arr = np.array(list(seq))
    rng.shuffle(arr)
    return "".join(arr.tolist())


def ifeature_physicochemical(seq: str) -> np.ndarray:
    """46 dac trung hoa ly chuan kieu iFeature:
    20 AAC + 21 CTDC (7 nhom x 3 lop) + [log_len, mean_mw, gravy, aromaticity, net_charge_pH7].
    """
    aa = tokenize_protein_base(seq)
    n = max(len(aa), 1)
    cnt = Counter(aa)
    aac = [cnt[c] / n for c in AA20]
    ctdc = []
    for g1, g2, g3 in CTDC_GROUPS:
        ctdc.append(sum(cnt[c] for c in g1) / n)
        ctdc.append(sum(cnt[c] for c in g2) / n)
        ctdc.append(sum(cnt[c] for c in g3) / n)
    log_len = float(np.log1p(n))
    mean_mw = sum(AA_MW[c] * cnt[c] for c in AA20) / n
    gravy = sum(KD_HYDRO[c] * cnt[c] for c in AA20) / n
    arom = (cnt["F"] + cnt["W"] + cnt["Y"]) / n
    net_chg = (cnt["K"] + cnt["R"] + 0.1 * cnt["H"] - cnt["D"] - cnt["E"]) / n
    return np.array(aac + ctdc + [log_len, mean_mw, gravy, arom, net_chg], dtype=np.float64)


def build_protein_embeddings(train_seqs, all_seqs, bpe_prot: BPETokenizer,
                             kmer_tok: KmerTokenizer, n_bpe_svd: int = 16, n_kmer_svd: int = 16):
    """Tao ma tran dac trung protein Z_prot [N_all, D] (fit chuan hoa & SVD THUAN tren train_seqs)."""
    def _ifeat_mat(seqs):
        return np.vstack([ifeature_physicochemical(s) for s in seqs])

    def _bow_mat(seqs, tok, v_size):
        M = np.zeros((len(seqs), v_size), dtype=np.float64)
        for i, s in enumerate(seqs):
            ids = tok.encode(s)
            if len(ids):
                bc = np.bincount(ids, minlength=v_size).astype(np.float64)
                M[i] = bc / len(ids)
        return M

    # 1. iFeature physicochemical (46 dims)
    F_tr = _ifeat_mat(train_seqs)
    F_al = _ifeat_mat(all_seqs)
    mu_f = F_tr.mean(axis=0)
    sd_f = np.where(F_tr.std(axis=0) > 1e-8, F_tr.std(axis=0), 1.0)
    F_tr_z = (F_tr - mu_f) / sd_f
    F_al_z = (F_al - mu_f) / sd_f

    # 2. Protein BPE TF-IDF -> truncated SVD (fit on train_seqs)
    def _svd_proj(tr_M, al_M, k):
        df = (tr_M > 0).sum(axis=0)
        idf = np.log((len(tr_M) + 1.0) / (df + 1.0)) + 1.0
        A_tr = tr_M * idf
        A_al = al_M * idf
        mu = A_tr.mean(axis=0)
        A_tr_c = A_tr - mu
        A_al_c = A_al - mu
        _, _, Vt = np.linalg.svd(A_tr_c, full_matrices=False)
        kk = min(k, Vt.shape[0])
        P_tr = A_tr_c @ Vt[:kk].T
        P_al = A_al_c @ Vt[:kk].T
        sd = np.where(P_tr.std(axis=0) > 1e-8, P_tr.std(axis=0), 1.0)
        return P_al / sd

    B_tr = _bow_mat(train_seqs, bpe_prot, len(bpe_prot.id_to_tok))
    B_al = _bow_mat(all_seqs, bpe_prot, len(bpe_prot.id_to_tok))
    B_al_z = _svd_proj(B_tr, B_al, n_bpe_svd)

    K_tr = _bow_mat(train_seqs, kmer_tok, len(kmer_tok.id_to_tok))
    K_al = _bow_mat(all_seqs, kmer_tok, len(kmer_tok.id_to_tok))
    K_al_z = _svd_proj(K_tr, K_al, n_kmer_svd)

    # Return concatenated [iFeature(46) || BPE_SVD(16) || Kmer3_SVD(16)] = 78 dims
    Z = np.hstack([F_al_z, B_al_z, K_al_z])
    # Scale to unit RMS per feature block so no block dominates
    return Z / np.sqrt(Z.shape[1])
