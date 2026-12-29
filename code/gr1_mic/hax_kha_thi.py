"""Buoc 0a dot HAX: dem kha thi chinh xac MIC do that (Laboratory Method, mg/L) cua
Escherichia coli (taxon 562) va Klebsiella pneumoniae (taxon 573) tren BV-BRC cho 7 thuoc CLSI,
cung phan bo nen tang xet nghiem / phuong phap / quoc gia (khong chay mo hinh nao).
"""
import sys
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hag_lay as L  # noqa: E402
import hal_dem as HD  # noqa: E402


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    drugs = list(HD.BAY)
    for sp_name, tid in [("E. coli (562)", 562), ("K. pneumoniae (573)", 573)]:
        print(f"=== {sp_name} ===")
        tot = 0
        for ab in drugs:
            ab_q = urllib.parse.quote('"' + ab + '"')
            q = (
                f"and(eq(taxon_id,{tid}),eq(evidence,%22Laboratory%20Method%22),"
                f"eq(measurement_unit,mg%2FL),eq(antibiotic,{ab_q}))"
            )
            n = L.dem("genome_amr", q)
            tot += n
            print(f"  {ab:30s}: {n:7,d}")
        print(f"  {'TOTAL (7 CLSI drugs)':30s}: {tot:7,d}\n")


if __name__ == "__main__":
    main()
