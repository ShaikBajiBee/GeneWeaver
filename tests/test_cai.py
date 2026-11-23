"""Unit tests for Codon Adaptation Index (CAI) analyzer."""

import unittest
from cai_analyzer import calculate_cai
from analyzer import SequenceError


class TestCAI(unittest.TestCase):

    def test_calculate_cai_optimal(self):
        # High expression codons in E. coli: GAA (Glu, 1.0), CTG (Leu, 1.0), ACC (Thr, 1.0)
        dna = "ATGGAACTGACC"
        res = calculate_cai(dna)
        self.assertGreaterEqual(res["cai_score"], 0.9)
        self.assertIn("High Expression", res["evaluation"])

    def test_calculate_cai_rare(self):
        # Rare codons in E. coli: AGG (Arg, 0.002), CTA (Leu, 0.007)
        dna = "ATGAGGCTA"
        res = calculate_cai(dna)
        self.assertLess(res["cai_score"], 0.2)
        self.assertIn("Low Expression", res["evaluation"])
        self.assertGreater(res["rare_codons_count"], 0)

    def test_calculate_cai_short(self):
        with self.assertRaises(SequenceError):
            calculate_cai("AT")


if __name__ == "__main__":
    unittest.main()
