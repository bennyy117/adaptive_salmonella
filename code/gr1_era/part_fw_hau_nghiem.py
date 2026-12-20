"""Dem thu bon muoi mot, HAU NGHIEM: (1) chuoi ban ghi 590.12886 toi 590.12906, kieu bo gen theo MLST va k-mer, khop ban ghi n hay n cong 1;
(2) bo gen 36.600 k-mer co phai Salmonella phan loai IIIa (arizonae) khong: do chua k-mer cua tham chieu arizonae so voi LT2 va E. coli.

  /c/Python313/python.exe -P code/gr1_era/part_fw_hau_nghiem.py > results/lech_mot_20261229/part_fw_hau_nghiem_console.txt
"""
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_mot_20261229"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def lay(url):
    for i in range(6):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read().decode()
        except Exception as e:  # noqa: BLE001
            time.sleep(5 * (i + 1)); err = e
    raise RuntimeError(str(err))


def kmer_cua(seqs):
    kms = []
    for sq in seqs:
        code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
        bad = np.flatnonzero(code == 255); edges = np.concatenate([[-1], bad, [len(code)]])
        for a, b in zip(edges[:-1], edges[1:]):
            seg = code[a + 1:b]
            if len(seg) >= D.K:
                kms.append(D._kmer_chinh_tac(seg[None, :])[0])
    return np.unique(np.concatenate(kms))


# (2) tham chieu: arizonae RSK2980 va LT2 (nhiem sac the), xac nhan ten truoc
ref = {}
for acc in ("NC_010067.1", "NC_003197.2"):
    f = OUT / f"fz_kmer_{acc}.npy"
    if not f.exists():
        s = json.loads(lay(E + f"esummary.fcgi?db=nuccore&id={acc}&retmode=json")); uid = [k for k in s["result"] if k != "uids"][0]
        print(f"tham chieu {acc}: {s['result'][uid]['title']}")
        fa = lay(E + f"efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text")
        np.save(f, kmer_cua(["".join(l.strip() for l in fa.splitlines() if not l.startswith(">"))])); time.sleep(1)
    ref[acc] = np.load(f)
ref["NC_000913.3"] = np.load(OUT / "fz_kmer_NC_000913.3.npy")
print("\ndo chua k-mer tham chieu trong ban lap rap (ti le k-mer cua tham chieu co mat):")
for g in ("590.12643", "590.12896"):
    a = np.load(OUT / f"fz_kmer_{g}.npy")
    print(f"  {g}: arizonae RSK2980 {np.isin(ref['NC_010067.1'], a, assume_unique=True).mean():.4f} | LT2 {np.isin(ref['NC_003197.2'], a, assume_unique=True).mean():.4f} | "
          f"E. coli K-12 {np.isin(ref['NC_000913.3'], a, assume_unique=True).mean():.4f}")
print(f"  doi chung: LT2 chua {np.isin(ref['NC_010067.1'], ref['NC_003197.2'], assume_unique=True).mean():.4f} k-mer cua arizonae")

# (1) chuoi ban ghi
W = pd.read_csv(OUT / "fw_cua_so.csv", dtype=str)
W["so"] = W.bo_gen.str.split(".").str[1].astype(int); W["st"] = W.mlst.str.split(".").str[-1]
W = W[W.bo_gen != "590.12643"].sort_values("so").reset_index(drop=True)
X = pd.read_csv(OUT / "fx_mlst.csv", dtype=str)   # 2.518 bo gen cohort, co st va serovar ghi
CHUOI = range(12892, 12904)
ngoai_chuoi = W[~W.so.isin(CHUOI)][["st", "ghi"]]
ban_do = pd.concat([X[["st", "serovar"]].rename(columns={"serovar": "ghi"}), ngoai_chuoi])
ban_do = ban_do[ban_do.st.notna() & (ban_do.st != "")]
st_sv = {}
for s, g in ban_do.groupby("st"):
    vc = g.ghi.value_counts()
    if len(g) >= 2 and vc.iloc[0] / len(g) >= 0.7:
        st_sv[s] = vc.index[0]
print("\nST -> serovar (tu ban ghi ngoai chuoi, it nhat hai ban ghi, 70 phan tram):",
      {s: st_sv.get(s, "?") for s in sorted(set(W[W.so.isin(range(12886, 12907))].st.dropna()), key=lambda z: int(z) if z.isdigit() else 0)})


def kieu(r):
    if int(r.so_kmer) < 100_000:
        return "IIIa (k-mer)" if r.st == "869" else "ngoai enterica"
    return st_sv.get(r.st, f"ST{r.st}?") if r.st in st_sv else f"{r.da_so} (k-mer)"


V = W[W.so.between(12886, 12906)].copy()
V["kieu_bo_gen"] = V.apply(kieu, axis=1)
V["ghi_n_cong_1"] = V.so.map(lambda s: dict(zip(V.so, V.ghi)).get(s + 1, "(khong co ban ghi)"))
def khop(a, b):
    a = a.replace(" (k-mer)", ""); b = str(b)
    return a == b or (a.startswith("IIIa") and b.startswith("khac:IIIa"))
V["khop_n"] = [khop(k, g) for k, g in zip(V.kieu_bo_gen, V.ghi)]
V["khop_n_cong_1"] = [khop(k, g) for k, g in zip(V.kieu_bo_gen, V.ghi_n_cong_1)]
print("\nchuoi ban ghi (so SRR tang cung so hieu BV-BRC):")
print(V[["bo_gen", "strain", "ghi", "st", "so_kmer", "kieu_bo_gen", "ghi_n_cong_1", "khop_n", "khop_n_cong_1"]].to_string(index=False))
C = V[V.so.isin(CHUOI)]
print(f"\ntrong doan 590.12892 toi 590.12903 ({len(C)} ban ghi): bo gen khop ban ghi cua chinh no {int(C.khop_n.sum())}, khop ban ghi n cong 1 "
      f"{int(C.khop_n_cong_1.sum())} tren {int((C.ghi_n_cong_1 != '(khong co ban ghi)').sum())} co ban ghi ke tiep")
O = V[~V.so.isin(CHUOI)]
print(f"ngoai doan, trong 590.12886 toi 590.12906 ({len(O)} ban ghi): khop chinh no {int(O.khop_n.sum())}, khop n cong 1 {int(O.khop_n_cong_1.sum())}")
V.to_csv(OUT / "fw_chuoi.csv", index=False)
