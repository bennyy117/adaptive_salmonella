"""Tim gene khang trong doc tho o muc PROTEIN: dich sau khung doc moi doc, so khop 7-mer axit amin voi protein dich tu AMR_CDS.fa.

Vi sao: phep tim nucleotide 31-mer cua bai can khoang 95 phan tram dong nhat nucleotide moi thay mot gene. Mot bien the khac xa hon
(80 phan tram dong nhat axit amin, nucleotide con khoang 85 toi 90 phan tram) gan nhu vo hinh voi no. O muc protein, 7-mer axit
amin khop dung voi xac suat khoang 0,8 mu 7 = 0,21 o 80 phan tram dong nhat, nen mot doc 100 base (khoang 26 cua so 7-mer moi khung)
van co trung binh nam lan khop.

Mot doc "ung ho" mot ho gene o muc protein khi co it nhat NGUONG_P lan khop 7-mer cua ho ay trong mot khung doc bat ky.
Do phu tuong doi = (so doc ung ho ho f / do dai protein cua f) chia (so doc ung ho mdsA va mdsB / do dai protein cua chung).
"""
import gzip
import io
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import doc_tho_kmer as D  # noqa: E402

KP = 7
L = 100
NGUONG_P = 4
AA = "ACDEFGHIKLMNPQRSTVWY"
_MA_CODON = {}
_BANG = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I",
    "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P",
    "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TAT": "Y",
    "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R",
    "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"}
CODON = np.full(64, 20, dtype=np.int64)          # 20 = ma dung
for cod, a in _BANG.items():
    i = 16 * "ACGT".index(cod[0]) + 4 * "ACGT".index(cod[1]) + "ACGT".index(cod[2])
    CODON[i] = 20 if a == "*" else AA.index(a)
MU = np.array([20 ** (KP - 1 - j) for j in range(KP)], dtype=np.int64)


def dich(code):
    """code: mang (n, m) uint8 0..3, m chia het cho 3 hoac khong. Tra ve (n, m // 3) int64 axit amin 0..19, 20 la ma dung."""
    m = (code.shape[1] // 3) * 3
    c = code[:, :m].astype(np.int64).reshape(code.shape[0], -1, 3)
    return CODON[16 * c[:, :, 0] + 4 * c[:, :, 1] + c[:, :, 2]]


def kmer_p(aa):
    """aa: (n, w) int64. Tra ve (n, w-KP+1) int64 7-mer, -1 khi cua so chua ma dung."""
    n, w = aa.shape
    if w < KP:
        return np.full((n, 0), -1, dtype=np.int64)
    v = np.zeros((n, w - KP + 1), dtype=np.int64); dung = np.zeros((n, w - KP + 1), dtype=bool)
    for j in range(KP):
        s = aa[:, j:j + w - KP + 1]
        v += s * MU[j]; dung |= s == 20
    v[dung] = -1
    return v


def nap_csdl_p(thu_muc):
    """Giong doc_tho_kmer.nap_csdl nhung o muc protein. Moi 7-mer gan cho ho dau tien gap."""
    thu_muc = Path(thu_muc)
    cat = pd.read_csv(thu_muc / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
    giu = cat[(cat["type"] == "AMR") & (cat["class"].isin(D.LOP))]
    p2fam = {}
    for _, r in giu.iterrows():
        for acc in (r.get("genbank_protein_accession"), r.get("refseq_protein_accession")):
            if isinstance(acc, str) and acc:
                p2fam[acc] = (r["gene_family"], r["class"])
    for _, r in cat.iterrows():
        if isinstance(r.get("gene_family"), str) and r["gene_family"] in ("mdsA", "mdsB"):
            for acc in (r.get("genbank_protein_accession"), r.get("refseq_protein_accession")):
                if isinstance(acc, str) and acc:
                    p2fam[acc] = (r["gene_family"], "DOI_CHUNG")
    seqs, cur, name = [], [], None
    for line in open(thu_muc / "AMR_CDS.fa", encoding="ascii", errors="replace"):
        if line.startswith(">"):
            if name is not None:
                seqs.append((name, "".join(cur)))
            name, cur = line[1:].strip(), []
        else:
            cur.append(line.strip())
    if name is not None:
        seqs.append((name, "".join(cur)))
    ten, lop, do_dai, km_all, fa_all, fidx = [], [], {}, [], [], {}
    for name, sq in seqs:
        acc = name.split("|")[0]
        if acc not in p2fam:
            continue
        fam, lp = p2fam[acc]
        code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
        if (code == 255).any() or len(code) < 3 * KP:
            continue
        aa = dich(code[None, :])[0]
        if (aa[:-1] == 20).any():            # ma dung giua chuoi: khong phai CDS khung 0 sach, bo qua
            continue
        aa = aa[aa != 20][None, :]
        km = kmer_p(aa)[0]; km = km[km >= 0]
        if fam not in fidx:
            fidx[fam] = len(ten); ten.append(fam); lop.append(lp); do_dai[fam] = []
        do_dai[fam].append(aa.shape[1])
        km_all.append(np.unique(km)); fa_all.append(np.full(len(np.unique(km)), fidx[fam], dtype=np.int32))
    km = np.concatenate(km_all); fa = np.concatenate(fa_all)
    o = np.argsort(km, kind="stable"); km, fa = km[o], fa[o]
    dau = np.ones(len(km), bool); dau[1:] = km[1:] != km[:-1]
    km, fa = km[dau], fa[dau]
    return dict(km=km, fa=fa, ten=ten, lop=lop, do_dai=np.array([np.median(do_dai[f]) for f in ten]))


def dem_khoi(code, db, F, hist):
    """code: (n, L) uint8 doc da sach. Cong vao hist[F, 27] bieu do so lan khop toi da trong mot khung, moi doc moi ho."""
    n = code.shape[0]
    rc = (3 - code)[:, ::-1]
    khung = []
    for src in (code, rc):
        for f in range(3):
            khung.append(kmer_p(dich(src[:, f:])))
    w = min(k.shape[1] for k in khung)
    K6 = np.stack([k[:, :w] for k in khung], axis=1)            # (n, 6, w)
    flat = K6.reshape(-1)
    hop = flat >= 0
    pos = np.searchsorted(db["km"], flat); pos[pos >= len(db["km"])] = 0
    trung = hop & (db["km"][pos] == flat)
    idx = np.flatnonzero(trung)
    if not len(idx):
        return
    hang = idx // w                                              # chi so (doc, khung)
    fam = db["fa"][pos[idx]].astype(np.int64)
    khoa = hang * F + fam
    u, dem = np.unique(khoa, return_counts=True)
    doc = (u // F) // 6; fm = u % F
    khoa2 = doc * F + fm
    o = np.lexsort((-dem, khoa2))                                # moi (doc, ho): lay khung nhieu khop nhat
    khoa2, dem = khoa2[o], dem[o]
    dau = np.ones(len(khoa2), bool); dau[1:] = khoa2[1:] != khoa2[:-1]
    np.add.at(hist, ((khoa2[dau] % F).astype(np.int64), np.minimum(dem[dau], hist.shape[1] - 1)), 1)


def dem_mot_run_p(url_r1, db, toi_da=600_000, khoi=50_000):
    """Doc luong R1 (ben voi luong bi cat), tra ve hist[F, 27] va so doc dung."""
    F = len(db["ten"]); hist = np.zeros((F, 27), dtype=np.int64)
    st = {"dung": 0}
    buf = []

    def xu_ly(b):
        arr = np.frombuffer("".join(b).encode(), dtype=np.uint8).reshape(len(b), L)
        code = D.MA[arr]
        code = code[~(code == 255).any(axis=1)]
        if len(code):
            st["dung"] += len(code)
            dem_khoi(code, db, F, hist)
    du = b""
    i = 0
    xong = False
    dut = ""
    try:
        for khoi_byte in D._luong_noi_tiep(url_r1):
            du += khoi_byte
            dong = du.split(b"\n")
            du = dong.pop()
            for line in dong:
                if i % 4 == 1:
                    sq = line.decode("ascii", "replace").strip()
                    if len(sq) >= L:
                        buf.append(sq[:L])
                        if len(buf) >= khoi:
                            xu_ly(buf); buf = []
                    if (i // 4) + 1 >= toi_da:
                        xong = True
                        break
                i += 1
            if xong:
                break
    except (OSError, EOFError, TimeoutError, ValueError) as e:
        dut = type(e).__name__
    if buf:
        xu_ly(buf)
    return dict(hist=hist, so_doc_dung=st["dung"], so_doc_doc=(i // 4) + 1, dut_quang=dut)


def do_phu_p(hist, db, nguong=NGUONG_P):
    """Do phu tuong doi o muc protein cho moi ho, theo nguong so lan khop."""
    uh = hist[:, nguong:].sum(axis=1)
    ten = db["ten"]; dd = db["do_dai"]
    mds = [ten.index(x) for x in ("mdsA", "mdsB") if x in ten]
    chuan = np.mean([uh[j] / dd[j] for j in mds]) if mds else np.nan
    return pd.DataFrame(dict(ho=ten, lop=db["lop"], do_dai_aa=dd, doc_ung_ho=uh,
                             do_phu_tuong_doi=(uh / dd) / chuan if chuan and chuan > 0 else np.nan)), chuan
