"""Goi SNP protein cua gyrA, parC, gyrB, parE so voi chung goc LT2, tren CA chieu dai protein.

Khac bo trich cu (code/seqgraph_pipeline/qrdr_extract.py) o hai cho:
 1. Khong dung neo 8 residue. Bo trich cu doc vi tri 87 bang cach tim chuoi residue 79..86, ma cua
    so ay CHUA vi tri 83, nen mot dot bien o 83 lam mat luon vi tri 87. Do la ly do bang cu mat
    gyrA_87 o dung 119 bo gen dot bien gyrA_83 (119 tren 119) va mat parC_84 o dung 73 bo gen dot
    bien parC_80 (73 tren 73). O day so tung vi tri tren ca chuoi, nen khong co chuyen do.
 2. Bo ban ghi chu giai trung: BV-BRC tra nhieu dong cho cung mot gene (391 tren 409 bo gen gyrA
    nhieu dong co CUNG md5). Gop theo md5 truoc khi goi la nhieu ban sao.

Quy tac khi mot bo gen con nhieu md5 khac nhau sau khi gop: neu dung MOT md5 co chieu dai bang
chung goc thi lay md5 do (bo gen lap rap vo, gene nam tren nhieu contig); nguoc lai ghi trang thai
va khong goi SNP.

  /c/Python313/python.exe code/gr1_esm/goi_snp.py --out results/esm_qrdr_20270123
"""
from pathlib import Path
import argparse
import csv
import json
import sys
from collections import Counter

ROOT = Path(__file__).resolve().parents[2]
GENES = ["gyrA", "parC", "gyrB", "parE"]
# vi tri QRDR kinh dien, danh so 1
QRDR = {"gyrA": [83, 87], "parC": [80, 84], "gyrB": [464, 466], "parE": [420, 458]}


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    ref = json.loads((out / "tham_chieu_lt2.json").read_text())
    md5s = json.loads((out / "topo_md5.json").read_text())
    seqs = json.loads((out / "topo_seq.json").read_text())

    rows = []
    for gene in GENES:
        r = ref[gene]
        for g, recs in md5s[gene].items():
            uniq = sorted({m for m, _ in recs})
            if len(uniq) > 1:                     # giu md5 dung chieu dai chung goc, neu co dung mot
                full = [m for m in uniq if seqs.get(m) is not None and len(seqs[m]) == len(r)]
                if len(full) == 1:
                    uniq = full
                else:
                    rows.append(dict(key=g, gene=gene, trang_thai=f"vo_{len(uniq)}_manh",
                                     dai=None, n_snp=None, snp="", snp_qrdr=""))
                    continue
            s = seqs.get(uniq[0])
            if s is None:
                rows.append(dict(key=g, gene=gene, trang_thai="thieu_trinh_tu",
                                 dai=None, n_snp=None, snp="", snp_qrdr=""))
                continue
            if len(s) != len(r):
                rows.append(dict(key=g, gene=gene, trang_thai="lech_dai",
                                 dai=len(s), n_snp=None, snp="", snp_qrdr=""))
                continue
            d = [f"{r[i]}{i+1}{s[i]}" for i in range(len(r)) if s[i] != r[i]]
            qd = [x for x in d if int(x[1:-1]) in QRDR[gene]]
            rows.append(dict(key=g, gene=gene, trang_thai="so_duoc", dai=len(s),
                             n_snp=len(d), snp=" ".join(d), snp_qrdr=" ".join(qd)))

    with open(out / "topo_snp.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["key", "gene", "trang_thai", "dai", "n_snp", "snp", "snp_qrdr"])
        w.writeheader()
        w.writerows(rows)

    print("trang thai theo gene:")
    for gene in GENES:
        c = Counter(x["trang_thai"] for x in rows if x["gene"] == gene)
        print(f"  {gene}: {dict(c)}")
    print("\nthay doi o vi tri QRDR kinh dien (chi bo gen so duoc):")
    for gene in GENES:
        c = Counter()
        for x in rows:
            if x["gene"] == gene and x["trang_thai"] == "so_duoc":
                c[x["snp_qrdr"] or "khong"] += 1
        print(f"  {gene}: {dict(c)}")
    print("\nphan bo tong so SNP moi protein (so voi LT2):")
    for gene in GENES:
        v = sorted(x["n_snp"] for x in rows if x["gene"] == gene and x["trang_thai"] == "so_duoc")
        if v:
            print(f"  {gene}: n={len(v)} min={v[0]} trung_vi={v[len(v)//2]} max={v[-1]}")
    print("\nda ghi", out / "topo_snp.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/esm_qrdr_20270123")
    main(ap.parse_args())
