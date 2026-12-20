"""Phan xu R1, R2, R3 cua PREREGISTRATION.md tu per_family/*.csv."""
import re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_reads_20261129"
EXPECT = {
    "A": r"^bla", "S": r"^aadA|^ant\(3''\)|^aph\(3''\)-I|^aph\(6\)-I",
    "Su": r"^sul", "T": r"^tet\(", "C": r"^floR|^cat|^cml",
    "Gen": r"^aac\(3\)|^ant\(2''\)",
}
ANY = "|".join(EXPECT.values())
toks = lambda x: [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)
# ten cu trong bang NARMS -> ten AMRFinderPlus
ALIAS = {"strA": "aph(3'')-Ib", "strB": "aph(6)-Id", "blaTEM-1A": "blaTEM-1", "blaTEM-1B": "blaTEM-1",
         "ARR-3": "arr-3", "aac(3)-IV": "aac(3)-IVa", "aph(3')-Ia": "aph(3')-Ia"}
# Sua 29/11 sau lan phan xu dau: ban dau so TEN ALLELE cua bang NARMS voi truong HO cua AMR_CDS bang
# phep bang chuoi, nen blaCMY-2 (ho blaCMY), blaCARB-2 (ho blaPSE), qnrB19 (ho qnrB)... bi tinh "vang"
# du read phu du gene. Chot truoc noi "ho gene", nen tra allele -> ho qua tieu de FASTA.
DB = Path("/opt/anaconda3/share/amrfinderplus/data/2026-08-07.1/AMR_CDS.fa")
A2F = {}
for line in DB.read_text().splitlines():
    if line.startswith(">"):
        f = line[1:].split("|")
        if len(f) > 5:
            A2F.setdefault(f[4], f[5])


def main():
    sel = pd.read_csv(OUT / "selection.csv", dtype=str).fillna("")
    rows, detail = [], []
    for r in sel.to_dict("records"):
        f = OUT / "per_family" / f"{r['run']}.csv"
        if not r["run"] or not f.exists():
            rows.append(dict(r, status="khong co du lieu")); continue
        d = pd.read_csv(f)
        full = set(d.family[d.call == "du"]); low = set(d.family[d.call == "thap"])
        pat = toks(r["pattern"])
        exp = [t for t in pat if t in EXPECT]
        hit_full = {t: sorted(x for x in full if re.search(EXPECT[t], x)) for t in exp}
        hit_low = {t: sorted(x for x in low if re.search(EXPECT[t], x)) for t in exp}
        acquired_full = sorted(x for x in full if re.search(ANY, x))
        rows.append(dict(group=r["group"], specimen=r["specimen"], year=r["year"], run=r["run"],
                         pattern=r["pattern"], determinants=r["determinants"],
                         reads=int(d.reads.iloc[0]), chrom_depth=float(d.chrom_depth.iloc[0]),
                         expected=",".join(exp),
                         n_expected_full=sum(bool(v) for v in hit_full.values()),
                         n_expected_low=sum(bool(hit_low[t]) and not hit_full[t] for t in exp),
                         acquired_full=";".join(acquired_full),
                         acquired_low=";".join(sorted(x for x in low if re.search(ANY, x))),
                         status="ok"))
        if r["group"] == "pos":
            for g in r["determinants"].split():
                g = ALIAS.get(g, g)
                if re.search(r"\(\d+\)$", g) and not g.startswith(("aa", "an", "ap", "te")):
                    continue  # dot bien diem (gyrA(87)...), khong danh gia bang co/vang
                fam = A2F.get(g)
                if fam is None:
                    detail.append(dict(specimen=r["specimen"], gene=g, family="", call="khong tra duoc ho", breadth=0.0, ratio=0.0)); continue
                row = d[d.family == fam]
                detail.append(dict(specimen=r["specimen"], gene=g, family=fam,
                                   call=row.call.iloc[0] if len(row) else "vang",
                                   breadth=row.breadth.iloc[0] if len(row) else 0.0,
                                   ratio=row.ratio.iloc[0] if len(row) else 0.0))
    res = pd.DataFrame(rows); res.to_csv(OUT / "per_genome.csv", index=False)
    det = pd.DataFrame(detail); det.to_csv(OUT / "pos_control_genes.csv", index=False)
    ok = res[res.status == "ok"]
    print("co du lieu:", ok.groupby("group").size().to_dict(), "| thieu:", (res.status != "ok").sum())
    print("do sau moc (trung vi):", ok.groupby("group").chrom_depth.median().round(1).to_dict())
    v = []
    # R1
    unk = det[det.call == "khong tra duoc ho"]; det = det[det.call != "khong tra duoc ho"]
    print("allele khong tra duoc ho (loai khoi mau so):", sorted(set(unk.gene)))
    rec = (det.call == "du").mean() if len(det) else float("nan")
    neg = ok[ok.group == "neg"]; neg_fp = int((neg.acquired_full != "").sum())
    v.append(("R1a doi chung duong: ti le gene bang NARMS duoc goi du", f"{(det.call=='du').sum()}/{len(det)} = {rec:.4f}", rec >= 0.95))
    v.append(("R1b doi chung am: so bo gen co ho thu nhan du", f"{neg_fp}/{len(neg)}", neg_fp == 0))
    case = ok[ok.group == "case"]
    stronly = case.pattern == "S"
    ev = case[~stronly & (case.expected != "")]
    k = int((ev.n_expected_full > 0).sum()); n = len(ev)
    v.append(("R2 ca danh gia duoc (khong tinh chi-STR): co ho ky vong du", f"{k}/{n} = {k/max(n,1):.4f}",
              "ung ho lap rap thieu" if k / max(n, 1) >= 0.5 else ("bac" if k / max(n, 1) <= 0.25 else "khong phan dinh")))
    so = case[stronly]; ks = int((so.n_expected_full > 0).sum())
    v.append(("R3 ca chi khang STR: co ho STR du", f"{ks}/{len(so)}", ks <= 2))
    v.append(("ca co ho ky vong o muc thap (bao rieng)", f"{int((case.n_expected_low > 0).sum())}/{len(case)}", ""))
    vd = pd.DataFrame(v, columns=["quy_tac", "gia_tri", "ket_qua"]); vd.to_csv(OUT / "verdicts.csv", index=False)
    print(vd.to_string(index=False))
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(case[["specimen", "year", "pattern", "chrom_depth", "expected", "n_expected_full", "acquired_full", "acquired_low"]].to_string(index=False))
    if len(det):
        print(det[det.call != "du"].to_string(index=False))
    print(neg[neg.acquired_full != ""][["specimen", "acquired_full"]].to_string(index=False))


if __name__ == "__main__":
    main()
