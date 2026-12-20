"""Checks for homology ambiguity and graph-feature edge cases that can bias AMR comparisons."""
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

from string_prepare import HIT_COLUMNS, resolve_hits, extract_queries
from string_evaluate import graph_features, best_threshold


class HomologyAuditTests(unittest.TestCase):
    def test_same_symbol_with_absent_roary_call_is_rejected(self):
        matrix = pd.DataFrame([[1, 0]], index=["GCA_000001.1_PDT1"], columns=["present", "absent"])
        gff = ("ctg\tNCBI\tCDS\t1\t90\t.\t+\t0\tgene=present;protein_id=p1\n"
               "ctg\tNCBI\tCDS\t91\t180\t.\t+\t0\tgene=absent;protein_id=p2\n")
        with TemporaryDirectory() as temp, patch("string_prepare.DATA", Path(temp)), patch("string_prepare.OUT", Path(temp)):
            q = extract_queries(matrix, [("GCA_000001.1", {"p1": "M" * 30, "p2": "A" * 30}, gff)])
            self.assertEqual(q.feature.tolist(), ["present"])
            rejected = pd.read_csv(Path(temp) / "query_join_rejections.csv")
            self.assertEqual(rejected.reason.tolist(), ["absent_in_source_matrix"])

    def test_paralogs_partial_hits_and_missing_sequences_are_not_accepted(self):
        meta = pd.DataFrame({"feature": ["good", "ambiguous", "partial"],
                             "query_id": ["q1", "q2", "q3"]})
        def hit(q, target, bits=100, qcov=100, scov=100):
            return [q, target, 99, 100, 100, 100, 1e-30, bits, qcov, scov]
        hits = pd.DataFrame([hit("q1", "A"), hit("q2", "B"), hit("q2", "C", bits=98),
                             hit("q3", "D", scov=40)], columns=HIT_COLUMNS)
        audit, accepted = resolve_hits(meta, hits, ["good", "ambiguous", "partial", "unknown"])
        self.assertEqual(accepted, {"good": "A"})
        self.assertEqual(audit.set_index("feature").status.to_dict(),
                         {"good": "accepted", "ambiguous": "ambiguous_homology",
                          "partial": "no_confident_hit", "unknown": "no_query_sequence"})

    def test_disagreeing_isolate_representatives_reject_feature(self):
        meta = pd.DataFrame({"feature": ["gene", "gene"], "query_id": ["q1", "q2"]})
        hits = pd.DataFrame([[q, target, 99, 100, 100, 100, 1e-30, 100, 100, 100]
                             for q, target in [("q1", "A"), ("q2", "B")]], columns=HIT_COLUMNS)
        audit, accepted = resolve_hits(meta, hits, ["gene"])
        self.assertFalse(accepted)
        self.assertEqual(audit.iloc[0].status, "discordant_across_isolates")


class BiologicalFeatureTests(unittest.TestCase):
    def test_present_nodes_do_not_create_nonexistent_interactions(self):
        g = nx.Graph()
        g.add_edge("a", "b", weight=.8)
        g.add_edge("b", "c", weight=.8)
        g.add_node("isolated")
        # a and c coexist without b: node coverage >0, no active edge.
        x = np.array([[1, 0, 1, 0], [1, 1, 1, 0], [0, 0, 0, 1]], dtype=float)
        f, _, _ = graph_features(x, g, ["a", "b", "c", "isolated"])
        np.testing.assert_allclose(f, [[2/3, 0], [1, 1], [0, 0]])

    def test_threshold_can_recover_rare_positives_without_test_labels(self):
        y = np.array([0, 0, 0, 1])
        p = np.array([.01, .02, .03, .2])
        t = best_threshold(y, p)
        np.testing.assert_array_equal(p >= t, y)


if __name__ == "__main__":
    unittest.main()
