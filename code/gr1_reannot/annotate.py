"""Chay AMRFinderPlus tren protein ung vien, dung ma tran ho da chu giai lai.

Khong doc nhan. Dau ra:
  amrfinder_calls.tsv      lenh goi tho cua AMRFinderPlus, khoa la md5
  reannot_family.csv       genome x ho, chi cac ho AMRFinderPlus goi duoc
  coverage.csv             moi bo gen co bao nhieu ung vien, co folP noi tai khong

  /opt/anaconda3/bin/python code/gr1_reannot/annotate.py
"""
from pathlib import Path
import json
import subprocess
import sys
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_scaling"))
import cohort as CO
import canon as C

OUT = CO.ROOT / "results/gr1_reannot_20261120"
CACHE = OUT / "cache"
AMRFINDER = "/opt/anaconda3/envs/amr/bin/amrfinder"
DATABASE = "/opt/anaconda3/share/amrfinderplus/data/2026-08-07.1"
ACCEPT = {"EXACTP", "ALLELEP", "BLASTP", "PARTIALP"}      # chot truoc, muc 1.3
SUL = {"sul1", "sul2", "sul3", "sul4"}


def genome_md5():
    """genome_id -> tap md5 protein ung vien, gop moi nguon chu giai."""
    table = {}
    for line in open(CACHE / "features.jsonl"):
        block = json.loads(line)
        for gid in block["genomes"]:
            table.setdefault(gid, set())
        for row in block["rows"]:
            if row.get("aa_sequence_md5"):
                table[row["genome_id"]].add(row["aa_sequence_md5"])
    return table


def dhps_md5():
    """md5 cua cac feature co product chua Dihydropteroate (ung vien chinh)."""
    keep = set()
    for line in open(CACHE / "features.jsonl"):
        for row in json.loads(line)["rows"]:
            if "ihydropteroate" in (row.get("product") or "") and row.get("aa_sequence_md5"):
                keep.add(row["aa_sequence_md5"])
    return keep


def run_amrfinder():
    seqs = json.load(open(CACHE / "sequences.json"))
    fasta = CACHE / "candidates.faa"
    with open(fasta, "w") as fh:
        for md5, seq in sorted(seqs.items()):
            fh.write(f">{md5}\n{seq}\n")
    out = OUT / "amrfinder_calls.tsv"
    env = {"PATH": "/opt/anaconda3/envs/amr/bin:/usr/bin:/bin",
           "CONDA_PREFIX": "/opt/anaconda3/envs/amr"}
    subprocess.run([AMRFINDER, "-p", str(fasta), "-o", str(out), "--threads", "4",
                    "--database", DATABASE],
                   check=True, env=env)
    return pd.read_csv(out, sep="\t")


def main():
    calls = run_amrfinder()
    idcol = calls.columns[0]
    calls = calls.rename(columns={idcol: "md5", "Element symbol": "symbol"})
    print(f"AMRFinderPlus goi {len(calls)} protein tren "
          f"{len(json.load(open(CACHE / 'sequences.json')))} ung vien")
    print(calls.groupby(["symbol", "Method"]).size().to_string())
    good = calls[calls.Method.isin(ACCEPT)].copy()
    good["family"] = [("sul" if s in SUL else C.canon(s)) for s in good.symbol]
    # folP dot bien diem khong phai sul thu nhan: canon("folP") tra ve "sul", chan o day
    good.loc[~good.symbol.isin(SUL) & (good.family == "sul"), "family"] = None
    # PSE la ten cu cua CARB (blaPSE-1 = blaCARB-2); canon khong biet ten nay
    good.loc[good.symbol == "blaPSE", "family"] = "blaCARB"
    print("\nky hieu khong quy duoc ve ho nao:",
          sorted(good.symbol[good.family.isna()].unique()))
    fam_of = dict(zip(good.md5, good.family))
    sym_of = dict(zip(good.md5, good.symbol))

    table = genome_md5()
    dh = dhps_md5()
    fams = sorted({f for f in fam_of.values() if f})
    rows, cov = {}, []
    for gid, md5s in table.items():
        hit = {fam_of[m] for m in md5s if fam_of.get(m)}
        rows[gid] = {f: int(f in hit) for f in fams}
        n_dhps = len(md5s & dh)
        n_sul = sum(sym_of.get(m) in SUL for m in md5s)
        cov.append(dict(genome_id=gid, n_candidates=len(md5s), n_dhps=n_dhps,
                        n_sul_proteins=n_sul, has_native_dhps=int(n_dhps - n_sul > 0),
                        sul_symbols=";".join(sorted({sym_of[m] for m in md5s
                                                     if sym_of.get(m) in SUL}))))
    frame = pd.DataFrame.from_dict(rows, orient="index")
    frame.index.name = "genome_id"
    frame.to_csv(OUT / "reannot_family.csv")
    cov = pd.DataFrame(cov).set_index("genome_id")
    cov.to_csv(OUT / "coverage.csv")
    print(f"\n{len(frame)} bo gen, {(cov.n_candidates == 0).sum()} bo gen khong co ung "
          f"vien nao, {(cov.n_dhps == 0).sum()} bo gen khong co DHPS nao, "
          f"{(cov.has_native_dhps == 0).sum()} bo gen khong thay folP noi tai")
    print("ti le mang theo ho, sau chu giai lai:")
    print(frame.mean().round(4).to_string())


if __name__ == "__main__":
    main()
