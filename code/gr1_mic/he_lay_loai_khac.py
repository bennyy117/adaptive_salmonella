"""Dot HE: lay MIC do that cua ba loai khac tu BV-BRC, de kiem xem ket qua dem nay co lap lai khong.

Ket qua cua dot HC va HD deu do tren Salmonella. Mot phan bien se hoi ngay: co phai chuyen rieng cua
panel NARMS khong? Dot nay lay Klebsiella pneumoniae (573), Escherichia coli (562) va Pseudomonas
aeruginosa (287), chi dong `evidence = Laboratory Method`, de do lai ba thu KHONG can dac trung bo gen:

  1. ty le kiem duyet theo tung thuoc
  2. san hang so cua essential agreement
  3. chenh lech giua hang so chon theo HOP LY va hang so chon theo GIA TRI HAY GAP

Ba thu ay la lo i cua ket qua dem nay va deu khong can mo hinh nao.

  /c/Python313/python.exe code/gr1_mic/he_lay_loai_khac.py --out results/mic_kiem_duyet_20270124
"""
from pathlib import Path
import argparse
import json
import sys
import time
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
UA = {"Accept": "application/json", "User-Agent": "research-script",
      "Content-Type": "application/x-www-form-urlencoded"}
LOAI = {"573": "Klebsiella pneumoniae", "562": "Escherichia coli", "287": "Pseudomonas aeruginosa"}


def post(body, tries=4):
    for t in range(tries):
        try:
            rq = urllib.request.Request("https://www.bv-brc.org/api/genome_amr/",
                                        data=body.encode(), headers=UA)
            with urllib.request.urlopen(rq, timeout=240) as r:
                return json.loads(r.read().decode())
        except Exception as e:                        # noqa: BLE001
            print(f"    lai {t} {type(e).__name__} {str(e)[:80]}", flush=True)
            time.sleep(3 + 4 * t)
    return []


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    for tx, ten in LOAI.items():
        f = out / f"he_mic_{tx}.json"
        if f.exists():
            print(f"{ten}: da co", flush=True)
            continue
        rows, off = [], 0
        while True:
            js = post(f"and(eq(taxon_id,{tx}),eq(evidence,%22Laboratory%20Method%22))"
                      f"&select(genome_id,antibiotic,measurement,measurement_sign,measurement_unit,"
                      f"laboratory_typing_method)&limit(25000,{off})")
            if not js:
                break
            rows += js
            print(f"  {ten}: {len(rows)} dong", flush=True)
            if len(js) < 25000:
                break
            off += 25000
            if off > 400000:
                break
        f.write_text(json.dumps(rows))
        print(f"{ten}: xong, {len(rows)} dong -> {f.name}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_kiem_duyet_20270124")
    main(ap.parse_args())
