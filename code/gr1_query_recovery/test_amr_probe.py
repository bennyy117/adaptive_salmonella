import unittest
import numpy as np
from amr_probe import block_permutations


class PermutationTests(unittest.TestCase):
    def test_shuffle_is_reproducible_and_stays_inside_each_partition(self):
        a, b = block_permutations(7, 3, 1, 2)
        aa, bb = block_permutations(7, 3, 1, 2)
        np.testing.assert_array_equal(a, aa)
        np.testing.assert_array_equal(b, bb)
        self.assertEqual(sorted(a), list(range(7)))
        self.assertEqual(sorted(b), list(range(3)))


if __name__ == '__main__':
    unittest.main()
