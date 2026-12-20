"""What are the baseline paper's own top features? Plan note A8.

Table S3 of the supplementary data of the baseline paper lists the five features
most correlated with resistance for each of the five drugs, together with a
functional annotation from the NCBI annotation pipeline. That table is a gift:
it names some of the very columns this project read out of a linear model, and
it lets the containment measurement of amendment A5 be checked against an
annotation produced by somebody else, from sequence, for the same cohort.

Nothing here fits a model, selects a hyperparameter or touches a split, so there
is nothing to pre-register. Two measurements per column:

  containment   P(named allele | column) over the whole cohort, as in A5
  marginal      precision and recall of the column used alone as a prediction

Together they sort the paper's features into determinants, passengers that ride
the same mobile element, and high-frequency genes with no marginal signal.

  .venv-string/bin/python code/gr1_lineage/annotate_paper.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]

# Transcribed by hand from Table S3 of the supplementary data file
# 1-s2.0-S209580992500030X-mmc1.docx, in the order the table prints them.
# The annotation column is the paper's wording, not this project's claim.
TABLE_S3 = [
    ("AMP", 1, "GXG79_15935", "Bacteriophage tail tape measure protein"),
    ("AMP", 2, "GXH02_05140", "Bacteriophage tail protein"),
    ("AMP", 3, "FKE51_24750", "C-class beta-lactamase CMY-2"),
    ("AMP", 4, "CKP39_24515", "A-class broad-spectrum beta-lactamase TEM-1"),
    ("AMP", 5, "GRX98_004990", "Recombinase family proteins"),
    ("AUG", 1, "GXG79_15935", "Bacteriophage tail tape measure protein"),
    ("AUG", 2, "GXH02_05140", "Bacteriophage tail protein"),
    ("AUG", 3, "FKE51_24750", "C-class beta-lactamase CMY-2"),
    ("AUG", 4, "EEK86_04735", "IS1380 like element ISEc9 family transposase"),
    ("AUG", 5, "snp581705", "not an accessory gene, a core SNP"),
    ("AXO", 1, "FKE51_24750", "C-class beta-lactamase CMY-2"),
    ("AXO", 2, "sugE", "Anti quaternary ammonium compound protein SugE"),
    ("AXO", 3, "merT", "Mercury transporter MerT"),
    ("AXO", 4, "merA", "Mercury (II) Reductase"),
    ("AXO", 5, "HF382_003898", "Endonuclease"),
    ("CHL", 1, "GXH02_05140", "Bacteriophage tail protein"),
    ("CHL", 2, "HF382_002470", "Assuming protein"),
    ("CHL", 3, "HF382_003966", "LysR family transcriptional regulators"),
    ("CHL", 4, "floR", "Chloramphenicol/Flufenicol efflux MFS transporter FloR"),
    ("CHL", 5, "GP118_004663", "DUF1367 Family Proteins"),
    ("FOX", 1, "FKE51_24750", "C-class beta-lactamase CMY-2"),
    ("FOX", 2, "sugE", "Anti quaternary ammonium compound protein SugE"),
    ("FOX", 3, "FER41_22475", "Transcriptional regulator"),
    ("FOX", 4, "CYN48_22375", "Hypothetical protein"),
    ("FOX", 5, "GY345_004353", "Adenosine phosphate reductase family proteins"),
]
CASSETTE = ["FKE51_24750", "EEK86_04735", "group_8256", "group_2239", "group_2238"]


def main():
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(bool)
    genes = [str(g) for g in archive["genes"]]
    column = {g: i for i, g in enumerate(genes)}
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], [str(d) for d in graphs["drugs"]]

    allele_frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    allele = allele_frame.to_numpy().astype(bool)
    allele_names = list(allele_frame.columns)
    folds = pd.read_csv(OUT / "folds.csv")
    clusters = folds.cluster_L150.to_numpy()
    n_lineage = len(np.unique(clusters))

    rows = []
    for drug, rank, gene, annotation in TABLE_S3:
        if gene not in column:
            rows.append(dict(drug=drug, rank=rank, column=gene,
                             paper_annotation=annotation, in_matrix=False))
            continue
        col = x[:, column[gene]]
        n_col = int(col.sum())
        shared = (col[:, None] & allele).sum(axis=0)
        conditional = shared / n_col
        order = np.argsort(-conditional)
        y = y_all[:, drug_order.index(drug)].astype(bool)
        counts = pd.Series(clusters[col]).value_counts()
        rows.append(dict(
            drug=drug, rank=rank, column=gene, paper_annotation=annotation,
            in_matrix=True, n_carriers=n_col,
            carrier_fraction=n_col / x.shape[0],
            lineages_with_a_carrier=int(len(counts)), lineages_total=n_lineage,
            biggest_lineage_share=float(counts.iloc[0] / n_col),
            top_allele=allele_names[order[0]],
            p_allele_given_column=float(conditional[order[0]]),
            second_allele=allele_names[order[1]],
            p_second=float(conditional[order[1]]),
            alleles_containing_it=int((conditional >= 0.90).sum()),
            precision_alone=float((col & y).sum() / n_col),
            recall_alone=float((col & y).sum() / y.sum()),
            in_this_projects_cassette=gene in CASSETTE))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "paper_s3_crosscheck.csv", index=False)

    carried = x[:, [column[g] for g in CASSETTE]].sum(axis=1)
    tally = {int(k): int(v) for k, v in zip(*np.unique(carried, return_counts=True))}

    pd.set_option("display.width", 240)
    print("===== Table S3 of the baseline paper, measured on the same cohort =====")
    show = frame[frame.in_matrix.fillna(False)][
        ["drug", "rank", "column", "n_carriers", "carrier_fraction", "top_allele",
         "p_allele_given_column", "precision_alone", "recall_alone",
         "biggest_lineage_share", "paper_annotation"]]
    print(show.round(4).to_string(index=False))
    print("\ncolumns of Table S3 that are not in the accessory matrix:")
    print(frame[~frame.in_matrix.fillna(False)][["drug", "rank", "column",
                                                 "paper_annotation"]].to_string(index=False))
    print(f"\nhow many of this project's five cassette columns a genome carries: {tally}")
    print("the paper names two of those five columns: "
          + ", ".join(sorted(set(frame[frame.in_this_projects_cassette == True].column))))
    print(f"\nwrote {OUT/'paper_s3_crosscheck.csv'}")


if __name__ == "__main__":
    main()
