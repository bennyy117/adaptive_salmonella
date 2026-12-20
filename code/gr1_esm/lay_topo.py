"""Lay trinh tu protein topoisomerase (gyrA, parC, gyrB, parE) cho cohort ngoai tu BV-BRC.

Vi sao can: bang QRDR cu (results/seqgraph_data/external_qrdr_residues.csv) chi giu 4 residue, va
no mat gyrA_87 o DUNG 119 bo gen dot bien gyrA_83, mat parC_84 o DUNG 73 bo gen dot bien parC_80.
Nguyen nhan la bo trich cu neo bang 8 residue phia truoc vi tri can doc, ma cua so neo cua vi tri
87 (residue 79..86) CHUA vi tri 83, nen mot dot bien o 83 pha huy neo cua 87. Tuong tu parC 80/84.
Hau qua: moi phan tich dung n_qd (so dot bien QRDR) deu DEM THIEU o nhom mang hai dot bien, tuc
dung nhom khang manh nhat (Kentucky ST198 mang S83F cung S80I).

Cach lam o day khong dung neo: lay ca chuoi, so tung vi tri voi chuoi tham chieu LT2
(99287.protein.sequences.v12.0.fa.gz da co san tren dia), chi so sanh khi hai chuoi dung bang
chieu dai. LT2 la "chung goc" cua Salmonella, tuong duong 272620.protein.fasta cua nhanh Klebsiella.

  /c/Python313/python.exe code/gr1_esm/lay_topo.py --out results/esm_qrdr_20270123
"""
from pathlib import Path
import argparse
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
API = "https://www.bv-brc.org/api"
UA = {"Accept": "application/json", "User-Agent": "research-script",
      "Content-Type": "application/x-www-form-urlencoded"}

# ten san pham trong BV-BRC (khong dau ngoac don, vi dau ngoac pha RQL) -> id protein STRING cua LT2
GENES = {
    "gyrA": ("DNA gyrase subunit A", "99287.STM2272"),
    "parC": ("DNA topoisomerase IV subunit A", "99287.STM3174"),
    "gyrB": ("DNA gyrase subunit B", "99287.STM3835"),
    "parE": ("DNA topoisomerase IV subunit B", "99287.STM3181"),
}
STRING_FA = ROOT / "data/string_pilot/99287.protein.sequences.v12.0.fa.gz"


def post(ep, body, tries=4):
    for t in range(tries):
        try:
            rq = urllib.request.Request(f"{API}/{ep}/", data=body.encode(), headers=UA)
            with urllib.request.urlopen(rq, timeout=180) as r:
                return json.loads(r.read().decode())
        except Exception as e:                       # noqa: BLE001
            print(f"    lai {t} {type(e).__name__} {str(e)[:90]}", flush=True)
            time.sleep(2 + 3 * t)
    return []


def batches(seq, n):
    for i in range(0, len(seq), n):
        yield seq[i:i + n]


def reference_proteins():
    """Trinh tu tham chieu LT2 cho bon gene, doc tu tep STRING da co tren dia."""
    want = {sid: g for g, (_, sid) in GENES.items()}
    out, cur = {}, None
    with gzip.open(STRING_FA, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = want.get(line[1:].split()[0])
                if cur:
                    out[cur] = []
            elif cur:
                out[cur].append(line)
    return {g: "".join(v) for g, v in out.items()}


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)

    ref = reference_proteins()
    print("tham chieu LT2:", {g: len(s) for g, s in ref.items()}, flush=True)
    assert ref["gyrA"][82] == "S" and ref["gyrA"][86] == "D", "LT2 gyrA khong phai kieu dai"
    assert ref["parC"][79] == "S" and ref["parC"][83] == "E", "LT2 parC khong phai kieu dai"
    (out / "tham_chieu_lt2.json").write_text(json.dumps(ref, indent=1))

    # khoa bo gen: doc dang chuoi, khong de pandas doc thanh so thuc (bay da biet cua du an)
    keys = [l.split(",")[0] for l in
            (ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
            .read_text().splitlines()[1:]]
    keys = [k for k in keys if k]
    print("bo gen cohort ngoai:", len(keys), flush=True)

    # --- 1. genome_feature: genome_id -> md5 cho tung gene ---
    cache_f = out / "topo_md5.json"
    g2md5 = json.loads(cache_f.read_text()) if cache_f.exists() else {}
    for gene, (prod, _) in GENES.items():
        if gene in g2md5:
            print(f"{gene}: da co {len(g2md5[gene])} bo gen", flush=True)
            continue
        pe = urllib.parse.quote('"%s"' % prod)
        got = {}
        for i, bt in enumerate(batches(keys, 40)):
            js = post("genome_feature",
                      "and(in(genome_id,(%s)),eq(product,%s))"
                      "&select(genome_id,aa_sequence_md5,aa_length)&limit(20000)"
                      % (",".join(bt), pe))
            for x in js:
                m = x.get("aa_sequence_md5")
                if m:
                    got.setdefault(str(x["genome_id"]), []).append([m, x.get("aa_length")])
            if i % 10 == 0:
                print(f"  {gene} lo {i}: {len(got)} bo gen", flush=True)
        g2md5[gene] = got
        cache_f.write_text(json.dumps(g2md5))
        print(f"{gene}: {len(got)} bo gen co gene nay", flush=True)

    # --- 2. lay trinh tu duy nhat theo md5 ---
    seq_f = out / "topo_seq.json"
    md5seq = json.loads(seq_f.read_text()) if seq_f.exists() else {}
    need = sorted({m for gene in GENES for v in g2md5[gene].values() for m, _ in v} - set(md5seq))
    print("trinh tu duy nhat can lay:", len(need), flush=True)
    for i, bt in enumerate(batches(need, 50)):
        js = post("feature_sequence", "in(md5,(%s))&select(md5,sequence)&limit(5000)" % ",".join(bt))
        for x in js:
            md5seq[x["md5"]] = x["sequence"]
        if i % 5 == 0:
            print(f"  lo {i}: {len(md5seq)} trinh tu", flush=True)
            seq_f.write_text(json.dumps(md5seq))
    seq_f.write_text(json.dumps(md5seq))
    print("tong trinh tu:", len(md5seq), flush=True)

    # --- 3. goi SNP theo tung vi tri so voi LT2, khong dung neo ---
    rows = []
    for gene in GENES:
        r = ref[gene]
        for g, v in g2md5[gene].items():
            if len(v) != 1:                                   # nhieu ban sao: ghi lai, khong goi SNP
                rows.append(dict(key=g, gene=gene, trang_thai=f"{len(v)}_ban_sao", n_snp=None, snp=""))
                continue
            m = v[0][0]
            s = md5seq.get(m)
            if s is None:
                rows.append(dict(key=g, gene=gene, trang_thai="thieu_trinh_tu", n_snp=None, snp=""))
                continue
            if len(s) != len(r):
                rows.append(dict(key=g, gene=gene, trang_thai=f"lech_dai_{len(s)}", n_snp=None, snp=""))
                continue
            d = [f"{r[i]}{i+1}{s[i]}" for i in range(len(r)) if s[i] != r[i]]
            rows.append(dict(key=g, gene=gene, trang_thai="so_duoc", n_snp=len(d), snp=" ".join(d)))
    import csv
    with open(out / "topo_snp.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["key", "gene", "trang_thai", "n_snp", "snp"])
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("\ntrang thai theo gene:", flush=True)
    for gene in GENES:
        c = Counter(x["trang_thai"] for x in rows if x["gene"] == gene)
        print(f"  {gene}: {dict(c)}", flush=True)
    print("da ghi", out / "topo_snp.csv", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/esm_qrdr_20270123")
    main(ap.parse_args())
