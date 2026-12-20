"""Re-derive every number quoted in report/Chapter/C_graph.tex from the frozen artifacts.

The thesis text is a separate file from the result tables, so it can drift. This test reads
the chapter source, extracts the figures it quotes, and recomputes each one from the CSV and
JSON outputs under results/gr1_gcn/. It changes nothing; it only fails if the text and the
data disagree.

Run with the environment that has pandas, e.g. .venv-string:
    .venv-string/bin/python -m unittest discover -s code/gr1_graphfilter -p "test_chapter_numbers.py"
"""
import json
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "gr1_gcn"
READOUT = RES / "readout_20261114"
FILTER = RES / "graphfilter_20261115"
CHAPTER = ROOT / "report" / "Chapter" / "C_graph.tex"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def flat(text):
    """Collapse LaTeX line wrapping so a substring check is not defeated by a newline."""
    return " ".join(text.split())


class ChapterNumbers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tex = flat(CHAPTER.read_text())

    def says(self, needle, label):
        """Assert a literal string appears in the whitespace-normalised chapter."""
        if needle not in self.tex:
            self.fail(f"chapter does not contain {label}: {needle!r}")

    def assertQuotes(self, value, places=4, label=""):
        """Assert the chapter text contains `value` rounded to `places` decimals."""
        s = f"{value:.{places}f}"
        if s not in self.tex:
            self.fail(f"chapter does not quote {label or 'value'} = {s}")

    # ---------- geometry of the graph input ----------

    def test_geometry_matches_collapse_measurements(self):
        g = json.loads((READOUT / "collapse_measurements.json").read_text())["geometry"]
        self.assertEqual(g["n_proteins"], 810)
        self.assertEqual(g["n_genomes"], 1167)
        for key, text in [("nodes_min", "663"), ("nodes_max", "757"),
                          ("proteins_ge_95pct", "660"), ("proteins_variable_5_95pct", "100")]:
            self.assertEqual(str(g[key]), text)
            self.says(text, f"geometry {key}")
        self.assertEqual(int(g["nodes_median"]), 744)
        self.says("27.87", "symmetric difference mean")
        self.assertAlmostEqual(g["symmetric_difference_mean"], 27.87, places=2)
        self.assertEqual(int(g["symmetric_difference_median"]), 26)
        self.assertEqual(int(g["symmetric_difference_p95"]), 53)
        self.assertQuotes(g["rho_uniform_pooling"], 4, "rho")

    # ---------- the collapse, before repair ----------

    def test_dead_units_and_ceiling_of_original_readout(self):
        ld = pd.read_csv(READOUT / "ladder_validation.csv")
        m0 = ld[(ld.config == "M0_native") & (ld.seed == 42)].set_index("drug")
        expected_dead = {"AMP": 41, "AUG": 36, "AXO": 39, "CHL": 38, "FOX": 39}
        for drug, dead in expected_dead.items():
            self.assertEqual(int(m0.loc[drug, "dead_head_units"]), dead)
            self.says(f"{dead} / 64", f"{drug} dead units")
            self.assertQuotes(m0.loc[drug, "max_prob_cohort"], 4, f"{drug} ceiling")
        # the three drugs with a ceiling below 0.5 are exactly the three with zero test F1
        te = pd.read_csv(READOUT / "test_evaluation.csv")
        zero_f1 = set(te[(te.rung == "M0_native") & (te.f1_050 == 0)].drug)
        below = set(m0.index[m0.max_prob_cohort < 0.5])
        self.assertEqual(zero_f1, below)
        self.assertEqual(zero_f1, {"AXO", "CHL", "FOX"})

    def test_parameter_counts(self):
        ld = pd.read_csv(READOUT / "ladder_validation.csv")
        base = ld[(ld.config == "M0_native") & (ld.seed == 42)].parameters.unique()
        self.assertEqual(list(base), [25345.0])
        self.says("25345", "parameter count")
        self.says("256", "parameters added by the standardised readout")  # the standardised readout adds 2*128 parameters

    # ---------- the repair, selection and the single test evaluation ----------

    def test_ladder_ranking_is_the_frozen_record(self):
        sel = json.loads((READOUT / "TEST_SELECTION.json").read_text())
        self.assertEqual(sel["selected"], "M1_norm")
        order = sorted(sel["mean_validation_bce"], key=sel["mean_validation_bce"].get)
        self.assertEqual(order[0], "M1_norm")
        for rung, bce in sel["mean_validation_bce"].items():
            self.assertQuotes(bce, 4, f"{rung} validation BCE")
        margin = sel["mean_validation_bce"]["M2_moments"] - sel["mean_validation_bce"]["M1_norm"]
        self.assertQuotes(margin, 4, "margin over three moments")

    def test_frozen_rule_agrees_with_the_checkpoint_files(self):
        sel = json.loads((READOUT / "TEST_SELECTION.json").read_text())
        for rung, recorded in sel["mean_validation_bce"].items():
            own = [json.loads((READOUT / f"{rung}_{d}.json").read_text())["validation"]["bce"]
                   for d in DRUGS]
            self.assertAlmostEqual(sum(own) / len(own), recorded, places=10)

    def test_test_split_means_before_and_after(self):
        te = pd.read_csv(READOUT / "test_evaluation.csv")
        means = te.groupby("rung")[["f1_050", "recall_050", "average_precision"]].mean()
        for rung in ["M0_native", "M1_norm"]:
            for col in means.columns:
                self.assertQuotes(means.loc[rung, col], 4, f"{rung} {col}")
        self.assertGreater(means.loc["M1_norm", "f1_050"], means.loc["M0_native", "f1_050"])

    def test_repaired_model_has_no_dead_units_and_a_high_ceiling(self):
        """Seed 42 checkpoints; the ladder CSV also carries the seed 7 rerun."""
        diag = {d: json.loads((READOUT / f"M1_norm_{d}.json").read_text())["diagnostics"]
                for d in DRUGS}
        dead = {d: diag[d]["units_dead_on_all_graphs"] for d in DRUGS}
        self.assertEqual(sum(1 for v in dead.values() if v == 0), 4)
        self.assertEqual(dead["FOX"], 1)
        ceilings = [diag[d]["max_probability_cohort"] for d in DRUGS]
        self.assertTrue(all(c > 0.97 for c in ceilings), ceilings)

    # ---------- does the topology carry information ----------

    def test_nested_selection_is_the_number_the_chapter_quotes(self):
        ns = pd.read_csv(FILTER / "nested_summary.csv")
        self.assertEqual(len(ns), 5)
        self.assertQuotes(ns.d_ap.mean(), 4, "nested mean delta AP")
        self.assertEqual(int((ns.t_p_holm < 0.05).sum()), 0)
        for _, row in ns.iterrows():
            self.assertQuotes(row.mean_ap_k0, 4, f"{row.drug} k=0 AP")
            self.assertQuotes(row.d_ap, 4, f"{row.drug} nested delta")
        self.assertQuotes(ns.modal_share.min(), 2, "lowest configuration stability")
        self.assertQuotes(ns.modal_share.max(), 2, "highest configuration stability")

    def test_rewiring_null_leaves_topology_undemonstrated(self):
        n = json.loads((FILTER / "NULL_REWIRE.json").read_text())
        self.assertEqual(n["null_draws"], 50)
        self.assertEqual(n["empirical_p"], 1.0)
        self.assertGreater(n["null_mean"], n["real_mean_d_ap"])
        for key in ["real_mean_d_ap", "null_mean", "null_max", "null_p95"]:
            self.assertQuotes(n[key], 4, key)
        self.assertEqual(n["n_edges"], 19461)
        self.says("19461", "edge count")

    # ---------- coverage is the binding constraint ----------

    def test_coverage_cost_and_holm_count(self):
        cs = pd.read_csv(FILTER / "coverage_summary.csv").set_index("feature_set")
        for fs in ["mapped810", "all18125", "unmapped"]:
            self.assertQuotes(cs.loc[fs, "mean_ap"], 4, f"{fs} mean AP")
        self.assertQuotes(cs.loc["all18125", "mean_d_ap"], 4, "mean coverage delta")
        self.assertEqual(int(cs.loc["all18125", "drugs_holm_sig"]), 5)
        cv = pd.read_csv(FILTER / "coverage.csv")
        per = cv[cv.feature_set == "all18125"]
        for _, row in per.iterrows():
            self.assertQuotes(row.d_ap_vs_mapped, 4, f"{row.drug} coverage delta")
        self.assertEqual(int((per.t_p_holm < 0.05).sum()), 5)
        # the discarded columns alone match the whole matrix
        self.assertAlmostEqual(cs.loc["unmapped", "mean_ap"],
                               cs.loc["all18125", "mean_ap"], places=3)

    def test_three_way_decomposition(self):
        ss = pd.read_csv(FILTER / "same_split_comparison.csv")
        means = ss.groupby("model").average_precision.mean()
        by_key = {}
        for name, value in means.items():
            key = ("gcn_fixed" if "sửa" in name else
                   "gcn_orig" if "GCN" in name else
                   "lr_full" if "18" in name else "lr_810")
            by_key[key] = value
        for value in by_key.values():
            self.assertQuotes(value, 4, "same-split mean AP")
        readout_gain = by_key["gcn_fixed"] - by_key["gcn_orig"]
        arch_gap = by_key["lr_810"] - by_key["gcn_fixed"]
        coverage_gap = by_key["lr_full"] - by_key["lr_810"]
        for value, label in [(readout_gain, "readout gain"), (arch_gap, "architecture gap"),
                             (coverage_gap, "coverage gap")]:
            self.assertQuotes(value, 4, label)
        self.assertGreater(coverage_gap, 3 * arch_gap)
        self.says("three times", "coverage vs architecture ratio")

    # ---------- the chapter must not quote a figure it cannot source ----------

    def test_chapter_claims_no_significant_graph_gain(self):
        for forbidden in ["the graph improves", "topology is demonstrated"]:
            if forbidden in self.tex:
                self.fail(f"chapter overclaims: {forbidden!r}")
        self.says("no measurable predictive information", "the negative conclusion")
        self.says("the topology is not demonstrated", "the pre-registered wording")


if __name__ == "__main__":
    unittest.main(verbosity=2)
