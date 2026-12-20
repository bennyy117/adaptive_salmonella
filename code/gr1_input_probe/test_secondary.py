import unittest
import numpy as np
import pandas as pd
from secondary_probe import partition_masks


class PartitionTests(unittest.TestCase):
    def test_unmapped_blocks_partition_by_status_after_column_reordering(self):
        inventory = pd.DataFrame({"feature": ["a", "b", "c", "d"],
                                  "status": ["accepted", "no_query_sequence",
                                             "ambiguous_homology", "no_confident_hit"]})
        masks = partition_masks(np.array(["d", "a", "b", "c"]), inventory)
        self.assertEqual(masks["no_query_gene_presence"].tolist(), [False, False, True, False])
        self.assertEqual(masks["queried_unmapped_gene_presence"].tolist(), [True, False, False, True])

    def test_unknown_status_or_missing_gene_fails_closed(self):
        for status in ["unrecognized", "discordant_across_isolates"]:
            frame = pd.DataFrame({"feature": ["a"], "status": [status]})
            with self.assertRaises(ValueError):partition_masks(np.array(["a"]), frame)
        frame = pd.DataFrame({"feature": ["a"], "status": ["accepted"]})
        with self.assertRaises(ValueError):partition_masks(np.array(["missing"]), frame)


if __name__ == "__main__":
    unittest.main()
