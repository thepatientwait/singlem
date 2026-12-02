#!/usr/bin/env python3
import unittest
import os
import sys

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

from singlem.metapackage import Metapackage


class Tests(unittest.TestCase):
    def test_one_genome_per_species_counts_its_sequences(self):
        packages = [['Root;s__a', 'Root;s__b'], ['Root;s__a']]
        self.assertEqual({'Root;s__a': 2, 'Root;s__b': 1}, Metapackage.markers_per_genome(packages))

    def test_species_with_several_genomes_is_not_multiplied(self):
        # 3 genomes of s__a, each with both markers (the third lacks marker 2): 3 + 2 sequences, 3 genomes
        packages = [['Root;s__a'] * 3, ['Root;s__a'] * 2 + ['Root;s__b']]
        self.assertEqual({'Root;s__a': 2, 'Root;s__b': 1}, Metapackage.markers_per_genome(packages))


if __name__ == "__main__":
    unittest.main()
