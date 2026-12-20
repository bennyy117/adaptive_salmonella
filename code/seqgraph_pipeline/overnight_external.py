"""Current-cohort external MIC audit and phenotype-blind acquired-sul recovery."""
from overnight_common import *
from overnight_threshold import strict_family_matrix
from overnight_mic import ordinal_probabilities, ea_decision
from overnight_joint import constrained_ea
from string_prepare import fasta_records, HIT_COLUMNS
from string_evaluate import best_threshold
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import StratifiedGroupKFold
from collections import defaultdict
import re
import subprocess
import time

DRUGS = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
         "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET"}


def parse_measurement(text):
    match = re.fullmatch(r"\s*(<=|>=|<|>|=)?\s*([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)\s*", str(text))
    if not match:
        return None
    operator, value = match.group(1) or "=", float(match.group(2))
    if value <= 0:
        return None
    point = np.log2(value)
    low, high = -np.inf, np.inf
    if operator == "=":
        low = high = point
    elif operator == ">":
        low = np.nextafter(point, np.inf)
    elif operator == ">=":
        low = point
    elif operator == "<":
        high = np.nextafter(point, -np.inf)
    elif operator == "<=":
        high = point
    return low, high, operator, point


def aggregate_ast(records):
    selected, audit = defaultdict(list), []
    for r in records:
        if r.get("antibiotic") not in DRUGS:
            continue
        reason = None
        if r.get("laboratory_typing_method") != "Broth dilution":
            reason = "not_broth_dilution"
        elif str(r.get("measurement_unit", "")).strip().lower() != "mg/l":
            reason = "unit_not_mg_per_L"
        parsed = parse_measurement(r.get("measurement"))
        if not reason and parsed is None:
            reason = "unparseable_measurement"
        if reason:
            audit.append(dict(genome_id=r.get("genome_id"), drug=DRUGS[r["antibiotic"]], reason=reason))
        else:
            selected[(str(r["genome_id"]), DRUGS[r["antibiotic"]])].append((parsed, r.get("resistant_phenotype")))
    rows = []
    for (genome, drug), values in selected.items():
        lower = max(v[0][0] for v in values)
        upper = min(v[0][1] for v in values)
        if lower > upper:
            audit.append(dict(genome_id=genome, drug=drug, reason="inconsistent_measurement_intervals"))
            continue
        phenotypes = {v[1] for v in values if v[1] in ["Resistant", "Susceptible", "Intermediate"]}
        phenotype = next(iter(phenotypes)) if len(phenotypes) == 1 else "ambiguous_or_missing"
        rows.append(dict(genome_id=genome, drug=drug, lower_log2=lower, upper_log2=upper,
                         exact=lower == upper, n_measurements=len(values), phenotype=phenotype,
                         naive_point_log2=float(np.median([v[0][3] for v in values])),
                         measurement_operators=";".join(sorted({v[0][2] for v in values}))))
    return pd.DataFrame(rows), pd.DataFrame(audit)


def interval_ea(prediction, lower, upper):
    prediction, lower, upper = np.asarray(prediction), np.asarray(lower), np.asarray(upper)
    # The true MIC is unknown somewhere in [lower, upper]. Strict endpoints have
    # already been represented with nextafter; equality must not turn > into >=.
    certain = (lower >= prediction - 1) & (upper <= prediction + 1)
    possible = (upper >= prediction - 1) & (lower <= prediction + 1)
    return certain, possible


def recover_sul():
    cache = DATA / "bvbrc_current"
    features = pd.DataFrame(json.loads((cache / "dhps_features.json").read_text()))
    sequences = json.loads((cache / "dhps_sequences.json").read_text())
    mapping = {}
    with (cache / "all_dhps.faa").open("w") as f:
        for i, row in enumerate(sequences):
            if not row.get("sequence"):
                continue
            q = f"dhps_{i:05d}"
            mapping[q] = row["md5"]
            f.write(f">{q}\n{row['sequence']}\n")
        # Negative-control native chromosomal folP from the existing structure study.
        for _, seq in fasta_records((ROOT / "structural/data/folp_consensus.fasta").read_text()):
            f.write(f">native_folP_control\n{seq}\n")
    references = {}
    source_text = (DATA / "AMRProt_current.fa").read_text()
    name, buffer = None, []
    def store(header, sequence):
        if header is None:
            return
        # Match explicit gene symbols in AMRFinder's pipe-delimited metadata.
        fields = header.split("|")
        genes = [field for field in fields if re.fullmatch(r"sul[0-9]+(?:[-_A-Za-z0-9.]*)?", field, re.I)]
        if genes:
            references[f"sulref_{len(references):05d}"] = (genes[0], sequence)
    for line in source_text.splitlines():
        if line.startswith(">"):
            store(name, "".join(buffer))
            name, buffer = line[1:], []
        else:
            buffer.append(line.strip())
    store(name, "".join(buffer))
    if not references:
        raise ValueError("No explicit sul reference symbols found; inspect FASTA format")
    with (cache / "sul_references.faa").open("w") as f:
        for reference, (_, seq) in references.items():
            f.write(f">{reference}\n{seq}\n")
    diamond = str(DATA / "bin/diamond")
    subprocess.run([diamond, "makedb", "--in", str(cache / "sul_references.faa"), "-d", str(cache / "sul"), "--threads", "1", "--quiet"], check=True)
    hit_file = OUT / "external_current/sul_sequence_hits.tsv"
    subprocess.run([diamond, "blastp", "-q", str(cache / "all_dhps.faa"), "-d", str(cache / "sul"),
                    "-o", str(hit_file), "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen",
                    "evalue", "bitscore", "qcovhsp", "scovhsp", "--very-sensitive", "--max-target-seqs", "10",
                    "--max-hsps", "1", "--evalue", "1e-10", "--threads", "1", "--quiet"], check=True)
    hits = pd.read_csv(hit_file, sep="\t", names=HIT_COLUMNS)
    passing = hits[(hits.identity >= 95) & (hits.query_coverage >= 90) & (hits.subject_coverage >= 90)]
    assert not (passing.query_id == "native_folP_control").any(), "Native folP negative control matched sul"
    passing = passing.sort_values("bitscore", ascending=False).drop_duplicates("query_id").copy()
    passing["aa_sequence_md5"] = passing.query_id.map(mapping)
    passing["sul_gene"] = passing.string_id.map(lambda s: references[s][0])
    calls = features.merge(passing, on="aa_sequence_md5", how="inner")
    calls.to_csv(OUT / "external_current/sul_calls.csv", index=False)
    metadata = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", index_col=0, dtype={0: str})
    recovered = pd.DataFrame(index=metadata.index)
    recovered["dhps_features"] = features.groupby("genome_id").size().reindex(recovered.index, fill_value=0)
    recovered["has_recovered_sul"] = recovered.index.isin(calls.genome_id.astype(str))
    recovered["n_unique_dhps_sequences"] = features.groupby("genome_id").aa_sequence_md5.nunique().reindex(recovered.index, fill_value=0)
    recovered.join(metadata[["serovar"]]).to_csv(OUT / "external_current/sul_recovery_by_genome.csv")
    return recovered


def run():
    dest = OUT / "external_current"
    dest.mkdir(exist_ok=True)
    raw = json.loads((DATA / "bvbrc_current/raw_ast.json").read_text())
    mic, audit = aggregate_ast(raw)
    mic.to_csv(dest / "mic_intervals.csv", index=False)
    audit.to_csv(dest / "ast_exclusions.csv", index=False)
    recovery = recover_sul()
    _, labels, determinants, source_groups, source_mic = mic_data()
    train = strict_family_matrix(determinants)
    external = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", index_col=0, dtype={0: str})
    test = strict_family_matrix(external, list(train.columns))
    recovered = test.copy()
    recovered.loc[recovery.index[recovery.has_recovered_sul], "sul"] = 1
    metadata = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", index_col=0, dtype={0: str})
    results, predictions = [], []
    start = time.time()
    for drug in source_mic:
        target_mic = mic[mic.drug == drug].set_index("genome_id")
        target_mic = target_mic.loc[target_mic.index.intersection(test.index)]
        ytr, xtr = source_mic[drug].to_numpy(), train.to_numpy(dtype=float)
        cutoff = ytr[labels[drug].to_numpy() == 1].min()
        group = source_groups.cluster_K100.to_numpy()
        stratum = (ytr > np.median(ytr)).astype(int)
        source_pr = np.full(len(ytr), np.nan)
        for it, iv in StratifiedGroupKFold(5, shuffle=True, random_state=20261017).split(xtr, stratum, group):
            assert set(group[it]).isdisjoint(group[iv])
            cls, probability = ordinal_probabilities(xtr[it], ytr[it], xtr[iv])
            source_pr[iv] = probability[:, cls >= cutoff].sum(axis=1)
        known = labels[drug].notna().to_numpy()
        source_threshold = best_threshold(labels.loc[known, drug].to_numpy(dtype=int), source_pr[known])
        forest_args = dict(n_estimators=200, min_samples_leaf=2, max_features="sqrt", n_jobs=1, random_state=20261017)
        reg = RandomForestRegressor(**forest_args).fit(xtr, ytr)
        forest = RandomForestClassifier(**forest_args).fit(xtr, ytr)
        for representation, frame in [("snapshot", test), ("recovered_sul", recovered)]:
            xt = frame.loc[target_mic.index].to_numpy(dtype=float)
            cls, probability = ordinal_probabilities(xtr, ytr, xt)
            pr = {"RF_regression": reg.predict(xt),
                  "RF_distribution_EA": ea_decision(forest.classes_, forest.predict_proba(xt)),
                  "ordinal_EA": ea_decision(cls, probability),
                  "EA_joint_half": constrained_ea(cls, probability, cutoff, .5)[0],
                  "EA_joint_sourceF1": constrained_ea(cls, probability, cutoff, source_threshold)[0]}
            for model, values in pr.items():
                rounded = np.rint(values)
                certain, possible = interval_ea(rounded, target_mic.lower_log2, target_mic.upper_log2)
                exact = target_mic.exact.to_numpy()
                observed = target_mic.lower_log2.to_numpy()
                metrics = dict(drug=drug, representation=representation, model=model, n=len(values),
                               n_exact=int(exact.sum()), censored_fraction=1-exact.mean(),
                               exact_subset_EA=np.mean(np.abs(rounded[exact]-observed[exact]) <= 1) if exact.any() else np.nan,
                               interval_EA_lower=certain.mean(), interval_EA_upper=possible.mean(),
                               invalid_naive_bound_EA=np.mean(np.abs(rounded-target_mic.naive_point_log2.to_numpy()) <= 1))
                sr_known = target_mic.phenotype.isin(["Susceptible", "Resistant"]).to_numpy()
                sr_y = (target_mic.phenotype.to_numpy()[sr_known] == "Resistant").astype(int)
                metrics.update({"SR_"+k: v for k, v in metric_counts(sr_y, rounded[sr_known] >= cutoff).items()})
                metrics["source_probability_threshold"] = source_threshold
                results.append(metrics)
                out = target_mic.copy()
                out["representation"], out["model"] = representation, model
                out["prediction"], out["EA_certain"], out["EA_possible"] = rounded, certain, possible
                out = out.join(metadata[["serovar", "mlst"]])
                predictions.append(out.reset_index())
        print(drug, "exact", int(target_mic.exact.sum()), "of", len(target_mic), f"{time.time()-start:.0f}s", flush=True)
    pd.DataFrame(results).to_csv(dest / "mic_metrics.csv", index=False)
    pd.concat(predictions, ignore_index=True).to_csv(dest / "predictions.csv.gz", index=False)
    print(pd.DataFrame(results).query("drug == 'FIS'").round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
