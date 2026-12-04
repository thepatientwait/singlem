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

    def test_every_rank_counts_the_markers_of_its_genomes(self):
        # genus g__a: species s__a1 (2 genomes, markers 1 and 2: 3 sequences) and s__a2 (1 genome, marker 1 only); genus g__b: one genome with 2 markers
        a1, a2, b = 'Root;d__E;g__a;s__a1', 'Root;d__E;g__a;s__a2', 'Root;d__E;g__b;s__b'
        packages = [[a1, a1, a2, b], [a1, b]]
        counts = Metapackage.markers_per_rank(packages)
        self.assertEqual({a1: 2, a2: 1, b: 2}, {t: counts[t] for t in (a1, a2, b)})
        self.assertEqual(round(4 / 3), counts['Root;d__E;g__a'])         # 4 sequences, 3 genomes
        self.assertEqual(2, counts['Root;d__E;g__b'])
        self.assertEqual(round(6 / 4), counts['Root'])                   # 6 sequences, 4 genomes
        self.assertEqual(counts['Root;d__E'], counts['Root'])
        self.assertEqual({a1: 2, a2: 1, b: 2}, Metapackage.markers_per_genome(packages))


if __name__ == "__main__":
    unittest.main()
