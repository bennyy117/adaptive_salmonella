"""Report 46, part 4: the VME/ME table report 45 left open for the MIC branch.

Report 44 established that the CDC/NARMS criteria reproduce all 5835 S/I/R
conclusions of the source table from its numeric MIC values. Report 45 section 6
then declined to carry that into the regression branch, because a continuous
model output is not a measured doubling dilution and because 28 AXO predictions
are not positive.

This script applies the same verified rule to the predicted MIC under two stated
conventions, keeps the out-of-domain predictions in their own category instead of
folding them into S, and puts the result next to the classification branch's own
VME/ME on the same test samples.

No training and no new threshold search.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
RESULTS = ROOT / "results/gr1_gcn"
OUT = Path(__file__).resolve().parent
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
# CDC/NARMS criteria as recorded in reports/44_label_audit_20261110/LABEL_AUDIT.json
# (page dated 2025-02-27): susceptible at or below the first value, resistant at
# or above the second, intermediate strictly between them.
CRITERIA = {"AMP": (8, 32), "AUG": (8, 32), "AXO": (1, 4), "CHL": (8, 32), "FOX": (8, 32)}
# Classification branch VME R/S on the same 234 test samples, from report 44.
REPORT_44_CLASSIFIER = {"AMP": (31, 40), "AUG": (15, 15), "AXO": (14, 14),
                        "CHL": (22, 22), "FOX": (12, 12)}


def classify(value, drug):
    low, high = CRITERIA[drug]
    if not np.isfinite(value) or value <= 0:
        return "out_of_domain"
    if value <= low:
        return "S"
    if value >= high:
        return "R"
    return "I"


def to_dilution(value):
    """Nearest doubling dilution, the scale on which a measured MIC is reported."""
    if not np.isfinite(value) or value <= 0:
        return value
    return float(2.0 ** np.round(np.log2(value)))


def source_table():
    z = np.load(DATA / "graphs.npz", allow_pickle=False)
    genomes = list(z["genomes"])
    pairs = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str)
    lookup = dict(zip(pairs.iloc[:, 0], pairs.iloc[:, 1]))
    samples = pd.read_csv(DATA / "source_samples.csv")
    samples["genome_id"] = samples["NCBI Accession Number"].map(lookup)
    samples = samples.set_index("genome_id").reindex(genomes)
    concl = pd.DataFrame({d: samples[d + " Concl"].astype(str).str.strip() for d in DRUGS},
                         index=genomes)
    mic = pd.read_csv(DATA / "mic.csv", index_col=0).reindex(genomes)
    return concl, mic


def verify_rule(concl, mic):
    rows = []
    for drug in DRUGS:
        derived = np.array([classify(v, drug) for v in mic[drug].to_numpy()])
        mismatch = int((derived != concl[drug].to_numpy()).sum())
        rows.append(dict(drug=drug, n=len(derived), criteria=list(CRITERIA[drug]),
                         mismatches_vs_source_conclusion=mismatch))
    return rows


def confusion(reference, predicted):
    levels = ["S", "I", "R"]
    cells = {f"{a}_to_{b}": int(((reference == a) & (predicted == b)).sum())
             for a in levels for b in levels + ["out_of_domain"]}
    n_r = int((reference == "R").sum())
    n_s = int((reference == "S").sum())
    cells.update(n_S=n_s, n_I=int((reference == "I").sum()), n_R=n_r,
                 vme_RS=cells["R_to_S"] / n_r if n_r else None,
                 me_SR=cells["S_to_R"] / n_s if n_s else None,
                 exact_agreement=float(np.mean(reference == predicted)),
                 out_of_domain=int((predicted == "out_of_domain").sum()))
    return cells


def run():
    concl, mic = source_table()
    rule_check = verify_rule(concl, mic)
    if any(r["mismatches_vs_source_conclusion"] for r in rule_check):
        raise ValueError("breakpoint rule does not reproduce the source conclusions")
    rows = []
    for drug in DRUGS:
        frame = pd.read_csv(RESULTS / f"regression_{drug}_test_predictions.csv")
        reference = concl[drug].reindex(frame.genome_id).to_numpy()
        observed = np.array([classify(v, drug) for v in frame.MIC.to_numpy()])
        if (observed != reference).any():
            raise ValueError(f"{drug}: stored test MIC does not reproduce the source conclusion")
        for convention, values in [("continuous", frame.prediction_MIC.to_numpy()),
                                   ("dilution_rounded",
                                    np.array([to_dilution(v) for v in frame.prediction_MIC.to_numpy()]))]:
            predicted = np.array([classify(v, drug) for v in values])
            cells = confusion(reference, predicted)
            fn, n_r = REPORT_44_CLASSIFIER[drug]
            cells.update(drug=drug, convention=convention, n=len(frame),
                         min_prediction=float(np.nanmin(values)),
                         classifier_vme_RS=fn / n_r,
                         classifier_R_detected=n_r - fn,
                         mic_R_detected=cells["R_to_R"])
            rows.append(cells)
    frame = pd.DataFrame(rows)
    order = ["drug", "convention", "n", "n_S", "n_I", "n_R", "out_of_domain",
             "R_to_R", "R_to_I", "R_to_S", "S_to_R", "S_to_I", "S_to_S",
             "vme_RS", "me_SR", "exact_agreement", "classifier_vme_RS",
             "classifier_R_detected", "mic_R_detected", "min_prediction"]
    frame = frame[order]
    frame.to_csv(OUT / "mic_breakpoint_sir.csv", index=False)
    (OUT / "MIC_SIR_AUDIT.json").write_text(json.dumps(
        dict(criteria=CRITERIA, rule_verification=rule_check,
             conventions=["continuous model output compared directly with the criteria",
                          "model output first rounded to the nearest doubling dilution"],
             out_of_domain_rule="a prediction that is not finite and positive stays in its own "
                               "category and is never read as susceptible",
             rows=frame.to_dict(orient="records"),
             source_sha256={p: hashlib.sha256((DATA / p).read_bytes()).hexdigest()
                            for p in ["source_samples.csv", "mic.csv", "graphs.npz"]}),
        indent=2, default=str))
    print(pd.DataFrame(rule_check).to_string(index=False))
    print()
    print(frame.round(4).to_string(index=False))


if __name__ == "__main__":
    run()
