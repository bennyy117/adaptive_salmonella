"""Place the unnamed determinant columns on a named element. Amendments A3, A5.

`results/seqgraph_data/determ_allele.csv` holds 71 NAMED resistance alleles for
the same 1167 genomes, built in September 2026 by a sequence pipeline that never
saw the Roary matrix. A Roary column with no name can still be placed: ask which
named allele's carrier set contains it.

A3 asked for a two sided match and its control failed: the Roary column `floR`
sits entirely inside the named `floR` carriers, but those carriers are spread
over about a hundred Roary columns, so no column can ever match an allele one to
one. A5 corrects the direction to containment and adds a specificity control.
Rule 13 stands in both: containment places a column on an element, it does not
name a gene.

  .venv-string/bin/python code/gr1_lineage/annotate.py
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
SEQ = ROOT / "results/seqgraph_data"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CASSETTE = ["FKE51_24750", "EEK86_04735", "group_8256", "group_2239", "group_2238"]
CONTROL = "floR"
HIGH = 0.90                 # frozen in A3 rule 12, kept by A5 rule 1
MIN_CARRIERS = 20           # frozen in A5 rule 1
FRAG_MIN = 5                # the fragmentation count of A5 rule 4
TOP_PER_DRUG = 20

# which drug class each named allele belongs to, for the specificity control of
# A5 rule 3. Prefixes only, so the table stays readable and additions are cheap.
CLASS_BY_PREFIX = [
    ("bla", "beta_lactam"), ("aac", "aminoglycoside"), ("aad", "aminoglycoside"),
    ("ant", "aminoglycoside"), ("aph", "aminoglycoside"), ("str", "aminoglycoside"),
    ("cat", "phenicol"), ("cml", "phenicol"), ("flo", "phenicol"),
    ("dfr", "trimethoprim"), ("sul", "sulfonamide"), ("tet", "tetracycline"),
    ("qnr", "quinolone"), ("gyr", "quinolone"), ("par", "quinolone"),
    ("oqx", "quinolone"), ("acr", "efflux"), ("qac", "biocide"),
    ("mph", "macrolide"), ("msr", "macrolide"), ("ere", "macrolide"),
    ("lnu", "lincosamide"), ("fos", "fosfomycin"), ("ARR", "rifamycin"),
]


def drug_class(allele):
    for prefix, name in CLASS_BY_PREFIX:
        if allele.startswith(prefix):
            return name
    return "other"


def pair_stats(col, allele):
    both = int(np.sum(col & allele))
    union = int(np.sum(col | allele))
    return dict(shared=both, n_column=int(col.sum()), n_allele=int(allele.sum()),
                jaccard=both / union if union else 0.0,
                p_allele_given_column=both / col.sum() if col.sum() else 0.0,
                p_column_given_allele=both / allele.sum() if allele.sum() else 0.0)


def main():
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(bool)
    genes = [str(g) for g in archive["genes"]]
    genomes = [str(g) for g in archive["genomes"]]
    index = {g: j for j, g in enumerate(genes)}

    alleles = pd.read_csv(SEQ / "determ_allele.csv", index_col=0).reindex(genomes)
    if alleles.isna().all(axis=1).any():
        raise SystemExit("the allele table does not cover every cohort genome")
    allele_matrix = alleles.fillna(0).to_numpy().astype(bool)
    allele_names = list(alleles.columns)
    print(f"{len(genomes)} genomes, {len(allele_names)} named alleles, "
          f"{int(allele_matrix.any(axis=0).sum())} present in this cohort")

    weights = pd.read_csv(OUT / "lr18125_top_weights.csv")
    top = (weights[weights["rank"] <= TOP_PER_DRUG]
           .groupby("gene")["drug"].apply(lambda s: " ".join(sorted(set(s)))))
    targets = {g: "cassette" for g in CASSETTE}
    targets[CONTROL] = "control"
    for g, drugs in top.items():
        targets.setdefault(g, f"top20 {drugs}")

    rows = []
    for gene, role in targets.items():
        if gene not in index:
            print(f"  column {gene} absent from the accessory matrix, skipped")
            continue
        col = x[:, index[gene]]
        for name, allele in zip(allele_names, allele_matrix.T):
            if not allele.any():
                continue
            rows.append(dict(column=gene, role=role, allele=name,
                             allele_class=drug_class(name), **pair_stats(col, allele)))
    frame = pd.DataFrame(rows)
    frame["contained"] = ((frame.p_allele_given_column >= HIGH)
                          & (frame.n_column >= MIN_CARRIERS))
    frame.sort_values(["column", "p_allele_given_column", "n_allele"],
                      ascending=[True, False, True]).to_csv(
                          OUT / "annotation_cocarriage.csv", index=False)

    # A5 rule 2: a programming check only, the control is already known to pass
    c = frame[(frame.column == CONTROL) & (frame.allele == CONTROL)].iloc[0]
    print(f"\n===== A5 rule 2, one sided control =====\n"
          f"column floR inside allele floR: {c.shared} of {c.n_column} carriers, "
          f"P(allele|column) {c.p_allele_given_column:.4f}  "
          f"{'PASSED' if c.p_allele_given_column >= HIGH else 'FAILED'}")
    if c.p_allele_given_column < HIGH:
        raise SystemExit("the one sided control failed, nothing is reported")

    pd.set_option("display.width", 240)
    strong = frame[frame.contained].copy()
    print("\n===== every column, every allele whose carriers contain it =====")
    print(strong.sort_values(["role", "column", "p_allele_given_column"],
                             ascending=[True, True, False])
          [["column", "role", "allele", "allele_class", "n_column", "n_allele",
            "shared", "p_allele_given_column", "p_column_given_allele"]]
          .round(4).to_string(index=False))

    # A5 rule 3: how many unrelated drug classes contain each column
    spec = (strong.groupby(["column", "role"])
            .agg(n_alleles=("allele", "size"),
                 classes=("allele_class", lambda s: " ".join(sorted(set(s)))),
                 n_classes=("allele_class", lambda s: len(set(s))),
                 tightest=("allele", "first")).reset_index())
    spec["verdict"] = np.where(spec.n_classes >= 3, "multi_resistance_element",
                               "single_element")
    spec.to_csv(OUT / "annotation_specificity.csv", index=False)
    print("\n===== A5 rule 3, specificity of each column =====")
    print(spec.sort_values(["role", "column"]).to_string(index=False))

    # A5 rule 19: is the allele containing the cassette a beta lactamase
    cass = strong[strong.role == "cassette"]
    print("\n===== A5 rule 19, the falsifiable part =====")
    if cass.empty:
        print("no named allele contains any cassette column: the hypothesis is "
              "neither supported nor refuted by this measure")
    else:
        beta = sorted(set(cass[cass.allele_class == "beta_lactam"].allele))
        other = sorted(set(cass[cass.allele_class != "beta_lactam"].allele))
        print(f"beta lactamase alleles containing cassette columns: {beta or 'none'}")
        print(f"other classes containing cassette columns: {other or 'none'}")
        print("hypothesis SUPPORTED" if beta else
              "hypothesis NOT SUPPORTED, report it as a failure, do not reinterpret")

    # A5 rule 4: fragmentation of all 71 alleles, no selection
    cols = x.T
    n_col = cols.sum(axis=1)
    frag = []
    for name, allele in zip(allele_names, allele_matrix.T):
        if not allele.any():
            continue
        inside = (cols & allele).sum(axis=1)
        keep = (n_col >= FRAG_MIN) & (inside >= 1) & (inside / np.maximum(n_col, 1) >= HIGH)
        union = cols[keep].any(axis=0) if keep.any() else np.zeros(len(genomes), bool)
        # the quantity that explains the shape of the A2 parsimony curve: how
        # much of the allele the single best column already covers
        best = float(inside[keep].max() / allele.sum()) if keep.any() else 0.0
        frag.append(dict(allele=name, allele_class=drug_class(name),
                         n_carriers=int(allele.sum()), n_columns_inside=int(keep.sum()),
                         best_single_coverage=best,
                         union_covers=int((union & allele).sum()),
                         union_fraction=float((union & allele).sum() / allele.sum())))
    frag = pd.DataFrame(frag).sort_values("n_carriers", ascending=False)
    frag.to_csv(OUT / "annotation_fragmentation.csv", index=False)
    print(f"\n===== A5 rule 4, how many columns sit inside each named allele =====")
    print(frag[frag.n_carriers >= 20].round(4).to_string(index=False))
    print("\nby drug class, mean columns per allele (carriers >= 20):")
    print(frag[frag.n_carriers >= 20].groupby("allele_class")
          [["n_carriers", "n_columns_inside", "best_single_coverage", "union_fraction"]].mean()
          .round(2).to_string())
    print(f"\nwrote annotation_cocarriage.csv, annotation_specificity.csv and "
          f"annotation_fragmentation.csv in {OUT}")


if __name__ == "__main__":
    main()
