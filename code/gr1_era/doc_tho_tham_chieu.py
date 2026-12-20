"""Dem doc tho hai viec trong mot luot (dem thu ba muoi bay): (1) ho gene khang nhu doc_tho_kmer.dem_mot_run_ben, (2) moi doc co bao nhieu
trong 70 k-mer roi vao bo gen tham chieu Salmonella Typhimurium LT2 (nhiem sac the cong pSLT). Ket qua (2) la mot bieu do 71 o (0 toi 70).
Doc 'la' = duoi 10 phan tram k-mer trung tham chieu (0 toi 6 trong 70)."""
import numpy as np

import doc_tho_kmer as D


def dem_ca_hai(url_r1, db, ref, toi_da=800_000, khoi=100_000):
    F = len(db["ten"]); ung_ho = np.zeros(F, dtype=np.int64)
    hist = np.zeros(71, dtype=np.int64)
    st = {"dung": 0}
    tong_base = 0
    buf = []

    def xu_ly(buf):
        arr = np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(len(buf), D.L)
        code = D.MA[arr]
        code = code[~(code == 255).any(axis=1)]
        if not len(code):
            return
        st["dung"] += len(code)
        km = D._kmer_chinh_tac(code)
        pos = np.searchsorted(db["km"], km)
        pos[pos >= len(db["km"])] = 0
        r_idx, c_idx = np.nonzero(db["km"][pos] == km)
        if len(r_idx):
            fam = db["fa"][pos[r_idx, c_idx]]
            u, n = np.unique(r_idx.astype(np.int64) * F + fam, return_counts=True)
            np.add.at(ung_ho, (u[n >= D.NGUONG] % F).astype(np.int64), 1)
        p2 = np.searchsorted(ref, km)
        p2[p2 >= len(ref)] = 0
        trung = (ref[p2] == km).sum(axis=1)
        hist[:] += np.bincount(trung, minlength=71)[:71]

    du = b""
    i = 0
    xong = False
    for khoi_byte in D._luong_noi_tiep(url_r1):
        du += khoi_byte
        dong = du.split(b"\n")
        du = dong.pop()
        for line in dong:
            if i % 4 == 1:
                sq = line.decode("ascii", "replace").strip()
                tong_base += len(sq)
                if len(sq) >= D.L:
                    buf.append(sq[:D.L])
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
    return dict(so_doc_dung=st["dung"], so_doc_doc=(i // 4) + 1, tong_base=tong_base, ung_ho=ung_ho, hist=hist, dut_quang="")
