"""Dem doc tho mang gene khang cua tung bo gen, chi bang numpy, khong luu doc tho xuong dia.

Cach lam:
- Co so du lieu: AMR_CDS.fa va ReferenceGeneCatalog.txt cua NCBI AMRFinderPlus (ban 2026-10-29.1), lay moi gene loai
  AMR thuoc bon nhom BETA-LACTAM, PHENICOL, SULFONAMIDE, TETRACYCLINE, cong mdsA va mdsB (gene noi tai mot ban sao tren
  nhiem sac the cua Salmonella) lam doi chung de chuan hoa do phu.
- K-mer chieu dai 31, dang chinh tac (nho hon giua chuoi xuoi va chuoi bu nguoc), ma 2 bit trong uint64.
- Doc tho: luong R1 tu ENA, giai nen tren duong truyen, khong ghi xuong dia; lay 100 base dau cua moi doc dai tu 100
  base, bo doc co N; dung o so doc toi da cho truoc.
- Mot doc "ung ho" mot ho gene khi co tu 15 trong 70 k-mer cua no roi vao ho ay.
- Do phu tuong doi cua ho f = (so doc ung ho f / do dai trung vi cua f) chia (so doc ung ho mdsA va mdsB / do dai cua
  chung).
"""
import gzip
import io
import ssl
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

K = 31
L = 100
NGUONG = 15
LOP = {"BETA-LACTAM", "PHENICOL", "SULFONAMIDE", "TETRACYCLINE"}
MA = np.full(256, 255, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    MA[c] = i
    MA[c + 32] = i


def _kmer_chinh_tac(codes):
    """codes: mang (n, m) uint8 gia tri 0..3. Tra ve (n, m-K+1) uint64 k-mer chinh tac."""
    n, m = codes.shape
    w = m - K + 1
    c = codes.astype(np.uint64)
    xuoi = np.zeros((n, w), dtype=np.uint64)
    nguoc = np.zeros((n, w), dtype=np.uint64)
    for j in range(K):
        xuoi = (xuoi << np.uint64(2)) | c[:, j:j + w]
        nguoc = (nguoc << np.uint64(2)) | (np.uint64(3) - c[:, K - 1 - j:K - 1 - j + w])
    return np.minimum(xuoi, nguoc)


def nap_csdl(thu_muc):
    thu_muc = Path(thu_muc)
    cat = pd.read_csv(thu_muc / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
    giu = cat[(cat["type"] == "AMR") & (cat["class"].isin(LOP))]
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
    fam_names, fam_lop, fam_len, km_all, fam_all = [], [], {}, [], []
    fidx = {}
    for name, sq in seqs:
        acc = name.split("|")[0]
        if acc not in p2fam:
            continue
        fam, lop = p2fam[acc]
        b = np.frombuffer(sq.upper().encode(), dtype=np.uint8)
        code = MA[b]
        if (code == 255).any() or len(code) < K:
            continue
        if fam not in fidx:
            fidx[fam] = len(fam_names); fam_names.append(fam); fam_lop.append(lop); fam_len[fam] = []
        fam_len[fam].append(len(code))
        km = _kmer_chinh_tac(code[None, :])[0]
        km_all.append(km); fam_all.append(np.full(len(km), fidx[fam], dtype=np.int32))
    km = np.concatenate(km_all); fa = np.concatenate(fam_all)
    o = np.argsort(km, kind="stable"); km, fa = km[o], fa[o]
    giu_dau = np.ones(len(km), bool); giu_dau[1:] = km[1:] != km[:-1]      # moi k-mer gan cho ho dau tien gap
    km, fa = km[giu_dau], fa[giu_dau]
    do_dai = np.array([np.median(fam_len[f]) for f in fam_names])
    return dict(km=km, fa=fa, ten=fam_names, lop=fam_lop, do_dai=do_dai)


def _ctx():
    ctx = ssl.create_default_context()
    ctx.verify_flags &= ~ssl.VERIFY_X509_STRICT   # van xac minh chung chi; chi bo co kiem tra chat cua Python 3.13
    return ctx


def dem_mot_run(url_r1, db, toi_da=800_000, khoi=100_000):
    """Doc luong R1, tra ve dict: so doc dung, so base, so doc ung ho moi ho."""
    req = urllib.request.Request("https://" + url_r1, headers={"User-Agent": "research-script"})
    resp = urllib.request.urlopen(req, timeout=300, context=_ctx())
    gz = gzip.GzipFile(fileobj=resp)
    txt = io.TextIOWrapper(gz, encoding="ascii", errors="replace")
    F = len(db["ten"]); ung_ho = np.zeros(F, dtype=np.int64)
    dung = tong_base = 0; buf = []
    def xu_ly(buf):
        nonlocal dung
        arr = np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(len(buf), L)
        code = MA[arr]
        tot = ~(code == 255).any(axis=1)
        code = code[tot]
        if not len(code):
            return
        dung += len(code)
        km = _kmer_chinh_tac(code)
        pos = np.searchsorted(db["km"], km)
        pos[pos >= len(db["km"])] = 0
        trung = db["km"][pos] == km
        r_idx, c_idx = np.nonzero(trung)
        if not len(r_idx):
            return
        fam = db["fa"][pos[r_idx, c_idx]]
        khoa = r_idx.astype(np.int64) * F + fam
        u, n = np.unique(khoa, return_counts=True)
        ok = n >= NGUONG
        np.add.at(ung_ho, (u[ok] % F).astype(np.int64), 1)
    i = 0
    dut = ""
    try:
        for line in txt:
            if i % 4 == 1:
                sq = line.strip()
                tong_base += len(sq)
                if len(sq) >= L:
                    buf.append(sq[:L])
                    if len(buf) >= khoi:
                        xu_ly(buf); buf = []
                if (i // 4) + 1 >= toi_da:
                    break
            i += 1
    except (OSError, EOFError, TimeoutError, ValueError) as e:
        # luong bi cat giua chung (tren Windows loi TLS co khi hien thanh errno 2); giu phan da doc
        dut = type(e).__name__
    if buf:
        xu_ly(buf)
    try:
        resp.close()
    except Exception:
        pass
    return dict(so_doc_dung=dung, so_doc_doc=(i // 4) + 1, tong_base=tong_base, ung_ho=ung_ho, dut_quang=dut)


def do_phu_tuong_doi(kq, db):
    ten = db["ten"]; dd = db["do_dai"]; uh = kq["ung_ho"]
    mds = [ten.index(x) for x in ("mdsA", "mdsB") if x in ten]
    chuan = np.mean([uh[j] / dd[j] for j in mds]) if mds else np.nan
    return pd.DataFrame(dict(ho=ten, lop=db["lop"], do_dai=dd, doc_ung_ho=uh,
                             do_phu_tuong_doi=(uh / dd) / chuan if chuan and chuan > 0 else np.nan)), chuan


def _luong_noi_tiep(url_r1, so_lan_noi=40, cua_so_giay=90, toi_thieu_byte=2_000_000):
    """Sinh ra tung khoi byte da giai nen cua tep fastq.gz; khi ket noi bi cat thi mo lai tu dung byte da doc (Range)
    va dua tiep vao cung bo giai nen. Xu ly ca tep gzip nhieu thanh vien.

    Them ngay 13/12/2026 (gio that): ENA co luc khong cat ket noi ma bo doi no, nho giot vai byte, nen thoi gian cho
    moi lan nhan khong bao gio het va phep mo lai khong bao gio chay (dem 60: bon socket 20 toi 50 phut tuoi, CPU dung yen).
    Nay doc bang read1 (tra ve ngay khi co du lieu) va tu do toc do: neu trong cua_so_giay giay nhan duoc it hon
    toi_thieu_byte byte thi coi nhu dut va mo lai tu dung byte pos. Dong byte dua vao bo giai nen y het nhu truoc, nen
    ket qua dem khong doi; chi do ben doi."""
    import http.client
    import time
    import zlib
    url = "https://" + url_r1
    ctx = _ctx()
    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    pos = 0
    lan = 0
    tong_byte = None   # kich thuoc that cua tep, lay tu Content-Length hoac Content-Range
    while True:
        hdr = {"User-Agent": "research-script"}
        if pos:
            hdr["Range"] = f"bytes={pos}-"
        try:
            resp = urllib.request.urlopen(urllib.request.Request(url, headers=hdr), timeout=60, context=ctx)
            if pos and resp.status != 206:
                raise OSError(f"may chu khong ho tro Range (ma {resp.status})")
            if tong_byte is None:
                cr = resp.headers.get("Content-Range")
                if cr and "/" in cr:
                    duoi = cr.rsplit("/", 1)[-1].strip()
                    if duoi.isdigit():
                        tong_byte = int(duoi)
                elif resp.headers.get("Content-Length", "").isdigit():
                    tong_byte = pos + int(resp.headers["Content-Length"])
            t_moc, b_moc = time.monotonic(), pos
            while True:
                chunk = resp.read1(1 << 20)
                if not chunk:
                    # 13/12/2026: mot khoi rong KHONG chac la het tep. ENA hay dong ket noi giua chung, va coi do la
                    # het tep thi doc bi cat ma khong ai biet (dot GW: 16 tren 27 luot chi lay duoc mot phan).
                    # Chi dung khi da doc du so byte ma may chu khai; neu chua du thi mo lai tu byte pos.
                    if tong_byte is None or pos >= tong_byte:
                        return
                    raise OSError(f"luong bi cat o byte {pos} tren {tong_byte}")
                pos += len(chunk)
                bay_gio = time.monotonic()
                if bay_gio - t_moc >= cua_so_giay:
                    if pos - b_moc < toi_thieu_byte:
                        raise TimeoutError(f"luong qua cham: {pos - b_moc} byte trong {bay_gio - t_moc:.0f} giay")
                    # cua so nay dat: coi nhu tien trien that, tra lai ngan sach mo lai
                    lan = 0
                    t_moc, b_moc = bay_gio, pos
                data = chunk
                while data:
                    out = dec.decompress(data)
                    if out:
                        yield out
                    if dec.eof:
                        data = dec.unused_data
                        dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
                    else:
                        data = b""
        except (OSError, TimeoutError, http.client.HTTPException, ValueError) as e:
            lan += 1
            if lan > so_lan_noi:
                raise
            # ENA bop bang thong cac ket noi song lau; mo lai thuong duoc toc do tot han, nen cho ngan
            time.sleep(min(15, 2 * lan))


def dem_mot_run_ben(url_r1, db, toi_da=800_000, khoi=100_000):
    """Nhu dem_mot_run nhung doc qua _luong_noi_tiep, nen ben voi luong bi cat."""
    F = len(db["ten"]); ung_ho = np.zeros(F, dtype=np.int64)
    st = {"dung": 0}
    tong_base = 0
    buf = []

    def xu_ly(buf):
        arr = np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(len(buf), L)
        code = MA[arr]
        code = code[~(code == 255).any(axis=1)]
        if not len(code):
            return
        st["dung"] += len(code)
        km = _kmer_chinh_tac(code)
        pos = np.searchsorted(db["km"], km)
        pos[pos >= len(db["km"])] = 0
        r_idx, c_idx = np.nonzero(db["km"][pos] == km)
        if not len(r_idx):
            return
        fam = db["fa"][pos[r_idx, c_idx]]
        u, n = np.unique(r_idx.astype(np.int64) * F + fam, return_counts=True)
        np.add.at(ung_ho, (u[n >= NGUONG] % F).astype(np.int64), 1)

    du = b""
    i = 0
    xong = False
    for khoi_byte in _luong_noi_tiep(url_r1):
        du += khoi_byte
        dong = du.split(b"\n")
        du = dong.pop()
        for line in dong:
            if i % 4 == 1:
                sq = line.decode("ascii", "replace").strip()
                tong_base += len(sq)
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
    if buf:
        xu_ly(buf)
    return dict(so_doc_dung=st["dung"], so_doc_doc=(i // 4) + 1, tong_base=tong_base, ung_ho=ung_ho, dut_quang="")
