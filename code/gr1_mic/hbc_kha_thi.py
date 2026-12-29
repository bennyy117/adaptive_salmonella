"""Kiem tra tru luong MIC pha loang cua A. baumannii (470) va P. aeruginosa (287) qua hag_lay."""
import sys
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hag_lay as L  # noqa: E402


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    for nm, tid in [("A_baumannii (470)", 470), ("P_aeruginosa (287)", 287)]:
        print(f"=== {nm} ===", flush=True)
        for ab in ["gentamicin", "ciprofloxacin", "cefoxitin", "amoxicillin/clavulanic acid", "chloramphenicol"]:
            ab_q = urllib.parse.quote('"' + ab + '"', safe="")
            q = f"and(eq(taxon_id,{tid}),eq(evidence,%22Laboratory%20Method%22),eq(measurement_unit,mg%2FL),eq(antibiotic,{ab_q}))"
            print(f"  {ab:28s}: {L.dem('genome_amr', q):7,d}", flush=True)


if __name__ == "__main__":
    main()
