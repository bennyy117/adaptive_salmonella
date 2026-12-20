"""Dung lai trinh tu cua bay locus nhiem sac the (ramR, acrR, marR, soxR, ompF, ompC, ompD, kem vung dieu hoa) tu doc tho,
de xem bo gen bi bo sot co mang dot bien mat chuc nang o bom day hay kenh porin ma sinh doi nhay cua no khong mang.

Cach lam (chi numpy, khong luu doc tho xuong dia):
- Tham chieu: LT2 (NC_003197.2). Moi cua so = CDS cong vung hai ben. K-mer K=21 chinh tac; chi giu k-mer xuat hien
  dung mot lan trong toan bo LT2 (nhiem sac the va plasmid), nen doc tu gene ho hang (ompC, ompF, ompD, ompN...) khong
  bi keo nham neu khong trung han 21 base.
- Moi doc (do dai that, khong cat) duoc dinh vi bang duong cheo co nhieu k-mer trung nhat (it nhat 3). Doc co hai
  duong cheo gan nhau (lech tu 1 toi 60) la bang chung indel; doc ma phan duoi dai tu 15 base sai khac tren 30 phan
  tram so voi tham chieu la bang chung diem gay (chen IS, xoa lon, sap xep lai).
- Chong doc: dem A, C, G, T o moi vi tri cua cua so tren doan loi cua doc (tu k-mer khop dau tien toi cuoi cung,
  ke ca khoang giua) va phan duoi ngan hon K neu co.
- Goi base dong thuan khi do sau tu 4 va base chiem tu 70 phan tram.

Dung: import doc_tho_locus as DL; T = DL.nap_tham_chieu(); kq = DL.doc_mot_run(url_r1, T); bang = DL.goi_bien_the(kq, T)
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

LT2 = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\tham_chieu\LT2.fa")
K = 21
TOI_THIEU_KMER = 3
LMAX = 301

# Toa do LT2 (NC_003197.2, 1-based, ca hai dau). KHONG lay thang tu truong start/end cua BV-BRC: truong ay lech 1 toi 3 base
# tuy gene (da kiem: ban dich khong co ma mo dau, co ma dung giua). Thay vao do em lay chinh trinh tu CDS qua
# /api/feature_sequence (md5 trong genome_feature cua 99287.12, ngay 12/12/2026) roi tim khop dung chuoi trong LT2.
# Moi CDS duoi day da kiem: mo dau ATG hoac GTG hoac TTG, khong ma dung giua, ma dung dung o cuoi.
CUA_SO = {
    "ram": (637900, 639600),
    "acr": (533500, 534650),
    "mar": (1596850, 1598200),
    "sox": (4503750, 4505050),
    "ompF": (1089530, 1091120),
    "ompC": (2365190, 2366830),
    "ompD": (1654920, 1656510),
}
CDS = [  # gene, cua so, bat dau, ket thuc, chieu, vai tro
    ("ramR", "ram", 638149, 638730, "-", "uc che"),
    ("ramA", "ram", 639019, 639360, "+", "hoat hoa"),
    ("acrR", "acr", 533757, 534410, "+", "uc che"),
    ("marR", "mar", 1597490, 1597924, "-", "uc che"),
    ("marA", "mar", 1597087, 1597470, "-", "hoat hoa"),
    ("soxR", "sox", 4504396, 4504854, "+", "cam bien"),
    ("soxS", "sox", 4503986, 4504309, "-", "hoat hoa"),
    ("ompF", "ompF", 1089784, 1090875, "-", "porin"),
    ("ompC", "ompC", 2365442, 2366578, "-", "porin"),
    ("ompD", "ompD", 1655166, 1656254, "+", "porin"),
]
GEN_LOF = ("ramR", "acrR", "marR", "soxR", "ompF", "ompC", "ompD")
VUNG_DIEU_HOA = [  # ten, cua so, bat dau, ket thuc
    ("ramR_ramA_giua", "ram", 638731, 639018),
    ("acrR_khoi_dong", "acr", 533500, 533756),
    ("marO", "mar", 1597925, 1598150),
    ("soxR_soxS_giua", "sox", 4504310, 4504395),
    ("ompF_khoi_dong", "ompF", 1090876, 1091120),
    ("ompC_khoi_dong", "ompC", 2366579, 2366830),
    ("ompD_khoi_dong", "ompD", 1654920, 1655165),
]
BU = bytes.maketrans(b"ACGTN", b"TGCAN")
MA_DI_TRUYEN = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b2 in enumerate(_b):
        for k, c in enumerate(_b):
            MA_DI_TRUYEN[a + b2 + c] = _aa[16 * i + 4 * j + k]


def bu_nguoc(s):
    return s.translate(BU)[::-1]


def dich(s):
    return "".join(MA_DI_TRUYEN.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3))


def _doc_fasta(p):
    rec, cur, name = {}, [], None
    for line in open(p, encoding="ascii"):
        if line.startswith(">"):
            if name:
                rec[name] = "".join(cur)
            name, cur = line[1:].split()[0], []
        else:
            cur.append(line.strip().upper())
    if name:
        rec[name] = "".join(cur)
    return rec


def kmer_hai_chieu(codes, k=K):
    """codes (n, m) uint8 0..3. Tra ve (xuoi, nguoc) uint64 (n, m-k+1)."""
    n, m = codes.shape
    w = m - k + 1
    c = codes.astype(np.uint64)
    xuoi = np.zeros((n, w), dtype=np.uint64)
    nguoc = np.zeros((n, w), dtype=np.uint64)
    for j in range(k):
        xuoi = (xuoi << np.uint64(2)) | c[:, j:j + w]
        nguoc = (nguoc << np.uint64(2)) | (np.uint64(3) - c[:, k - 1 - j:k - 1 - j + w])
    return xuoi, nguoc


def _ma(seq):
    return D.MA[np.frombuffer(seq.encode(), dtype=np.uint8)]


def nap_tham_chieu(lt2=LT2):
    g = _doc_fasta(lt2)
    chr_ = g["NC_003197.2"]
    # dem k-mer chinh tac toan bo LT2 (ca plasmid), de giu k-mer duy nhat
    tat_ca = []
    for s in g.values():
        code = _ma(s)
        bad = code == 255
        code = np.where(bad, 0, code).astype(np.uint8)
        x, y = kmer_hai_chieu(code[None, :])
        cs = np.concatenate([[0], np.cumsum(bad)])
        ok = (cs[K:] - cs[:-K]) == 0
        tat_ca.append(np.minimum(x[0], y[0])[ok])
    u, n = np.unique(np.concatenate(tat_ca), return_counts=True)
    duy_nhat = u[n == 1]
    ten, seqs, goc = [], [], []
    km_l, w_l, p_l, o_l = [], [], [], []
    for wi, (t, (a, b)) in enumerate(CUA_SO.items()):
        s = chr_[a - 1:b]
        ten.append(t); seqs.append(s); goc.append(a)
        x, y = kmer_hai_chieu(_ma(s)[None, :])
        x, y = x[0], y[0]
        c = np.minimum(x, y)
        giu = (x != y) & np.isin(c, duy_nhat)
        pos = np.flatnonzero(giu)
        km_l.append(c[giu]); w_l.append(np.full(len(pos), wi, np.int32)); p_l.append(pos.astype(np.int32))
        o_l.append((x[giu] < y[giu]))
    km = np.concatenate(km_l); o = np.argsort(km, kind="stable")
    T = dict(ten=ten, seq=seqs, goc=goc, km=km[o], w=np.concatenate(w_l)[o], p=np.concatenate(p_l)[o],
             xuoi=np.concatenate(o_l)[o], so_kmer=[len(x) for x in km_l])
    # kiem CDS: ma mo dau, khong ma dung giua, ma dung cuoi
    T["cds"] = []
    for gname, wn, a, b, chieu, vai in CDS:
        s = chr_[a - 1:b]
        if chieu == "-":
            s = bu_nguoc(s)
        pr = dich(s)
        T["cds"].append(dict(gen=gname, cua_so=wn, a=a, b=b, chieu=chieu, vai=vai, nt=s, aa=pr))
    return T


def kiem_tham_chieu(T):
    dong = []
    for c in T["cds"]:
        pr = c["aa"]
        dong.append(f"{c['gen']:5s} {c['a']}-{c['b']} {c['chieu']} {len(c['nt'])} nt, mo dau {c['nt'][:3]}, "
                    f"ma dung giua {pr[:-1].count('*')}, cuoi '{pr[-1]}', {len(pr) - 1} aa")
    for t, n in zip(T["ten"], T["so_kmer"]):
        dong.append(f"cua so {t}: {len(T['seq'][T['ten'].index(t)])} base, {n} k-mer duy nhat")
    return "\n".join(dong)


class BoChong:
    """Ket qua chong doc cua mot luot chay."""

    def __init__(self, T):
        self.dem = [np.zeros((len(s), 4), np.int32) for s in T["seq"]]
        self.indel = {}   # (cua so, vi tri, do lech) -> so doc
        self.cat = {}     # (cua so, vi tri, phia) -> so doc
        self.so_doc_vao = 0
        self.so_doc = 0


def _xu_ly_khoi(reads, T, B):
    n = len(reads)
    lens = np.array([len(r) for r in reads])
    m = min(LMAX, int(lens.max()))
    arr = np.full((n, m), ord("N"), dtype=np.uint8)
    for i, r in enumerate(reads):
        b = r[:m].encode()
        arr[i, :len(b)] = np.frombuffer(b, dtype=np.uint8)
    lens = np.minimum(lens, m)
    code = D.MA[arr]
    bad = code == 255
    code0 = np.where(bad, 0, code).astype(np.uint8)
    x, y = kmer_hai_chieu(code0)
    cs = np.concatenate([np.zeros((n, 1), np.int32), np.cumsum(bad, axis=1, dtype=np.int32)], axis=1)
    ok = (cs[:, K:] - cs[:, :-K]) == 0
    c = np.minimum(x, y)
    pos = np.searchsorted(T["km"], c)
    pos[pos >= len(T["km"])] = 0
    hit = (T["km"][pos] == c) & ok & (x != y)
    ri, qi = np.nonzero(hit)
    if not len(ri):
        return
    j = pos[ri, qi]
    w = T["w"][j]; p = T["p"][j]
    cung = T["xuoi"][j] == (x[ri, qi] < y[ri, qi])
    L = lens[ri]
    q_dinh = np.where(cung, qi, L - K - qi)
    d = p - q_dinh
    s = (~cung).astype(np.int64)
    khoa = (ri.astype(np.int64) * 16 + w * 2 + s)
    # gom theo doc
    o = np.lexsort((q_dinh, d, khoa))
    ri, w, s, d, q_dinh, khoa = ri[o], w[o], s[o], d[o], q_dinh[o], khoa[o]
    tach = np.flatnonzero(np.diff(ri)) + 1
    for g in np.split(np.arange(len(ri)), tach):
        r = int(ri[g[0]])
        # chon (cua so, chieu) nhieu hit nhat
        kh, kc = np.unique(khoa[g], return_counts=True)
        best = kh[np.argmax(kc)]
        gg = g[khoa[g] == best]
        if len(gg) < TOI_THIEU_KMER:
            continue
        wi = int(w[gg[0]]); si = int(s[gg[0]])
        dd, dc = np.unique(d[gg], return_counts=True)
        d1 = int(dd[np.argmax(dc)])
        if dc.max() < TOI_THIEU_KMER:
            continue
        B.so_doc_vao += 1
        seq = reads[r][:lens[r]]
        if si == 1:
            seq = bu_nguoc(seq)
        Lr = len(seq)
        sc = _ma(seq)
        ref = T["seq"][wi]
        q1 = q_dinh[gg][d[gg] == d1]
        a1, b1 = int(q1.min()), int(q1.max()) + K - 1
        # duong cheo thu hai (indel)
        doan = [(d1, a1, b1)]
        for d2, n2 in zip(dd, dc):
            d2 = int(d2)
            if d2 == d1 or n2 < TOI_THIEU_KMER or abs(d2 - d1) > 60:
                continue
            q2 = q_dinh[gg][d[gg] == d2]
            a2, b2 = int(q2.min()), int(q2.max()) + K - 1
            if a2 > b1 - 1 or b2 < a1 + 1:  # hai doan khong chong len nhau
                doan.append((d2, a2, b2))
        doan = sorted(doan[:2], key=lambda t: t[1])
        if len(doan) == 2:
            (dl, al, bl), (dr, ar, br) = doan
            # tim diem gay toi uu trong khoang [bl - K, ar + K]
            tot, xbest = None, None
            for xx in range(max(al, bl - K + 1), min(br, ar + K) + 1):
                mm = 0
                for qq in range(max(al, xx - 25), xx):
                    pp = qq + dl
                    mm += (0 <= pp < len(ref)) and seq[qq] != ref[pp]
                for qq in range(xx, min(br + 1, xx + 25)):
                    pp = qq + dr
                    mm += (0 <= pp < len(ref)) and seq[qq] != ref[pp]
                if tot is None or mm < tot:
                    tot, xbest = mm, xx
            vt = xbest + dl  # vi tri tren cua so cua base dau tien sau diem gay (theo duong cheo trai)
            k_ = (wi, vt, dr - dl)
            B.indel[k_] = B.indel.get(k_, 0) + 1
            khoang = [(dl, al, xbest - 1), (dr, xbest, br)]
        else:
            khoang = [(d1, a1, b1)]
            # phan duoi: noi vao chong doc neu ngan hon K, danh dau diem cat neu dai va sai khac nhieu
            for phia, (u, v) in (("trai", (0, a1 - 1)), ("phai", (b1 + 1, Lr - 1))):
                dai = v - u + 1
                if dai <= 0:
                    continue
                pp = np.arange(u, v + 1) + d1
                trong = (pp >= 0) & (pp < len(ref))
                if trong.sum() < min(dai, 15):
                    continue
                refb = np.frombuffer(ref.encode(), np.uint8)[pp[trong]]
                readb = np.frombuffer(seq.encode(), np.uint8)[np.arange(u, v + 1)[trong]]
                sai = float((refb != readb).mean())
                if dai >= 15 and sai > 0.3:
                    vt = (a1 + d1 - 1) if phia == "trai" else (b1 + d1 + 1)
                    k_ = (wi, vt, phia)
                    B.cat[k_] = B.cat.get(k_, 0) + 1
                elif dai < K:
                    if phia == "trai":
                        khoang[0] = (d1, 0, khoang[0][2])
                    else:
                        khoang[0] = (d1, khoang[0][1], Lr - 1)
        for (dk, u, v) in khoang:
            qq = np.arange(u, v + 1)
            pp = qq + dk
            giu = (pp >= 0) & (pp < len(ref)) & (sc[qq] != 255)
            np.add.at(B.dem[wi], (pp[giu], sc[qq[giu]].astype(np.int64)), 1)


def doc_mot_run(url_r1, T, toi_da=1_000_000, khoi=20_000, luong=None):
    """luong: ham sinh khoi byte (mac dinh D._luong_noi_tiep). Tra ve BoChong."""
    B = BoChong(T)
    nguon = luong if luong is not None else D._luong_noi_tiep(url_r1)
    du = b""
    i = 0
    buf = []
    xong = False
    for kb in nguon:
        du += kb
        dong = du.split(b"\n")
        du = dong.pop()
        for line in dong:
            if i % 4 == 1:
                sq = line.decode("ascii", "replace").strip().upper()
                if len(sq) >= 50:
                    buf.append(sq)
                    if len(buf) >= khoi:
                        _xu_ly_khoi(buf, T, B); B.so_doc += len(buf); buf = []
                if (i // 4) + 1 >= toi_da:
                    xong = True
                    break
            i += 1
        if xong:
            break
    if buf:
        _xu_ly_khoi(buf, T, B); B.so_doc += len(buf)
    return B


def dong_thuan(B, T, wi, toi_thieu=4, ti_le=0.7):
    dem = B.dem[wi]
    sau = dem.sum(axis=1)
    mx = dem.max(axis=1)
    b = np.array(list("ACGT"))[dem.argmax(axis=1)]
    ref = np.array(list(T["seq"][wi]))
    out = np.where(sau < toi_thieu, "N", np.where(mx >= ti_le * np.maximum(sau, 1), b, "n"))
    return out, sau, ref


def goi_bien_the(B, T, toi_thieu_doc=4, ti_le_su_kien=0.2):
    """Tra ve (danh sach dong cho tung CDS, danh sach dong cho tung vung dieu hoa, danh sach su kien)."""
    cw = {}
    for wi, t in enumerate(T["ten"]):
        cw[t] = dong_thuan(B, T, wi)
    su_kien = []
    for (wi, vt, lech), n in B.indel.items():
        su_kien.append(dict(loai="indel", cua_so=T["ten"][wi], vi_tri=T["goc"][wi] + vt, lech=lech, so_doc=n))
    for (wi, vt, phia), n in B.cat.items():
        su_kien.append(dict(loai="diem_gay", cua_so=T["ten"][wi], vi_tri=T["goc"][wi] + vt, lech=phia, so_doc=n))
    # gom su kien gan nhau (cung loai, cung lech, trong 5 base)
    gom = []
    for e in sorted(su_kien, key=lambda e: (e["loai"], e["cua_so"], str(e["lech"]), e["vi_tri"])):
        if gom and gom[-1]["loai"] == e["loai"] and gom[-1]["cua_so"] == e["cua_so"] and gom[-1]["lech"] == e["lech"] \
                and abs(e["vi_tri"] - gom[-1]["vi_tri_cuoi"]) <= 5:
            gom[-1]["so_doc"] += e["so_doc"]; gom[-1]["vi_tri_cuoi"] = e["vi_tri"]
        else:
            gom.append(dict(e, vi_tri_cuoi=e["vi_tri"]))
    goi = []
    for e in gom:
        out, sau, ref = cw[e["cua_so"]]
        wi = T["ten"].index(e["cua_so"])
        p = int(np.clip(e["vi_tri"] - T["goc"][wi], 0, len(sau) - 1))
        lan_can = sau[max(0, p - 30):p + 30]
        nen = float(np.median(lan_can)) if len(lan_can) else 0.0
        e["do_sau_quanh"] = nen
        e["dat"] = bool(e["so_doc"] >= toi_thieu_doc and e["so_doc"] >= ti_le_su_kien * max(nen, 1))
        goi.append(e)
    dat = [e for e in goi if e["dat"]]
    dong_cds = []
    for c in T["cds"]:
        out, sau, ref = cw[c["cua_so"]]
        wi = T["ten"].index(c["cua_so"])
        a0, b0 = c["a"] - T["goc"][wi], c["b"] - T["goc"][wi]
        s = "".join(out[a0:b0 + 1])
        sau_c = sau[a0:b0 + 1]
        if c["chieu"] == "-":
            s = bu_nguoc(s.replace("n", "N"))
            sau_c = sau_c[::-1]
        else:
            s = s.replace("n", "N")
        pr = dich(s)
        ref_pr = c["aa"]
        thay = []
        for i, (x, y) in enumerate(zip(ref_pr, pr)):
            if y not in ("X",) and x != y:
                thay.append(f"{x}{i + 1}{y}")
        so_x = pr.count("X")
        dung_som = None
        for i, a in enumerate(pr[:-1]):
            if a == "*":
                dung_som = i + 1
                break
        mat_mo_dau = s[:3] not in ("ATG", "GTG", "TTG") and "N" not in s[:3]
        # khoang trong do phu
        nen = float(np.median(sau[max(0, a0 - 200):b0 + 200]))
        thap = sau_c < 2
        dai_nhat, cur = 0, 0
        for v in thap:
            cur = cur + 1 if v else 0
            dai_nhat = max(dai_nhat, cur)
        trong_cds = [e for e in dat if e["cua_so"] == c["cua_so"] and c["a"] <= e["vi_tri"] <= c["b"]]
        lech_khung = [e for e in trong_cds if e["loai"] == "indel" and e["lech"] % 3 != 0]
        trong_khung = [e for e in trong_cds if e["loai"] == "indel" and e["lech"] % 3 == 0]
        gay = [e for e in trong_cds if e["loai"] == "diem_gay"]

        def codon(e):
            off = (e["vi_tri"] - c["a"]) if c["chieu"] == "+" else (c["b"] - e["vi_tri"])
            return off // 3 + 1

        lof = []
        if dung_som is not None and dung_som < 0.9 * (len(ref_pr) - 1):
            lof.append(f"ma dung som o codon {dung_som}")
        for e in lech_khung:
            lof.append(f"lech khung {e['lech']:+d} quanh codon {codon(e)} ({e['so_doc']} doc)")
        for e in gay:
            lof.append(f"diem gay {e['lech']} quanh codon {codon(e)} ({e['so_doc']} doc)")
        if mat_mo_dau:
            lof.append("mat ma mo dau")
        if dai_nhat >= 30 and nen >= 8:
            lof.append(f"khoang trong do phu {dai_nhat} base")
        dong_cds.append(dict(gen=c["gen"], vai=c["vai"], do_sau_trung_vi=float(np.median(sau_c)),
                             phu_tu_4=float((sau_c >= 4).mean()), so_aa_chua_goi=so_x,
                             thay_aa=";".join(thay), indel_trong_khung=";".join(
                                 f"{e['lech']:+d}@codon{codon(e)}" for e in trong_khung),
                             mat_chuc_nang=";".join(lof), protein=pr))
    dong_dh = []
    for ten, wn, a, b in VUNG_DIEU_HOA:
        out, sau, ref = cw[wn]
        wi = T["ten"].index(wn)
        a0, b0 = a - T["goc"][wi], b - T["goc"][wi]
        snp = [f"{a + i}{ref[a0 + i]}>{out[a0 + i]}" for i in range(b0 - a0 + 1)
               if out[a0 + i] not in ("N", "n") and out[a0 + i] != ref[a0 + i]]
        ev = [f"{e['loai']}{e['lech']}@{e['vi_tri']}" for e in dat if e["cua_so"] == wn and a <= e["vi_tri"] <= b]
        dong_dh.append(dict(vung=ten, do_sau_trung_vi=float(np.median(sau[a0:b0 + 1])),
                            phu_tu_4=float((sau[a0:b0 + 1] >= 4).mean()), snp=";".join(snp), su_kien=";".join(ev),
                            trinh_tu="".join(out[a0:b0 + 1])))
    return dong_cds, dong_dh, goi
