"""Unit tests for the GeneWeaver CRISPR alignment and PAM scanning engine."""

import unittest
from analyzer import SequenceError
from crispr_engine import (
    _count_2bit_mismatches,
    _encode_2bit,
    align_sgrna_targets,
    get_acceleration_status,
    scan_crispr_targets,
)


class TestCrisprEngine(unittest.TestCase):

    def test_acceleration_status_shape(self):
        status = get_acceleration_status()
        self.assertIn("gpu_available", status)
        self.assertIn("backend", status)
        self.assertIn("device", status)
        self.assertIsInstance(status["gpu_available"], bool)

    def test_2bit_encoding_and_mismatch_count(self):
        code_a = _encode_2bit("ATGCATGC")
        code_b = _encode_2bit("ATGGATCC")
        self.assertEqual(_count_2bit_mismatches(code_a, code_a, 8), 0)
        self.assertEqual(_count_2bit_mismatches(code_a, code_b, 8), 2)

    def test_scan_spcas9_targets(self):
        # 20 nt protospacer + CGG (NGG PAM)
        dna = "ATGGCCATTGTAATGGGCCGCGG"
        report = scan_crispr_targets(dna, cas_system="SpCas9")
        self.assertEqual(report["cas_system"], "SpCas9")
        self.assertEqual(report["pam_pattern"], "NGG")
        self.assertGreaterEqual(report["total_targets"], 1)

        plus_hits = [
            t for t in report["targets"]
            if t["strand"] == "+" and t["protospacer"] == "ATGGCCATTGTAATGGGCCG"
        ]
        self.assertEqual(len(plus_hits), 1)
        hit = plus_hits[0]
        self.assertEqual(hit["pam"], "CGG")
        self.assertEqual(hit["start"], 1)
        self.assertEqual(hit["end"], 23)
        self.assertEqual(hit["cut_site"], 18)
        self.assertEqual(hit["sgrna"], "AUGGCCAUUGUAAUGGGCCG")

    def test_scan_sacas9_and_cas12a_targets(self):
        # SaCas9: 21 nt protospacer + NNGRRT PAM
        sa_dna = "ATGGCCATTGTAATGGGCCGCACGAAT"
        sa_report = scan_crispr_targets(sa_dna, cas_system="SaCas9")
        self.assertEqual(sa_report["cas_system"], "SaCas9")
        self.assertTrue(
            any(t["pam"] == "ACGAAT" and t["strand"] == "+" for t in sa_report["targets"])
        )

        # Cas12a: 5' TTTV PAM + 23 nt protospacer
        cas12_dna = "TTTAATGGCCATTGTAATGGGCCGCTG"
        cas12_report = scan_crispr_targets(cas12_dna, cas_system="Cas12a")
        self.assertEqual(cas12_report["cas_system"], "Cas12a")
        plus_hits = [t for t in cas12_report["targets"] if t["strand"] == "+"]
        self.assertEqual(len(plus_hits), 1)
        self.assertEqual(plus_hits[0]["pam"], "TTTA")
        self.assertEqual(plus_hits[0]["protospacer"], "ATGGCCATTGTAATGGGCCGCTG")
        self.assertEqual(plus_hits[0]["cut_site"], 23)

    def test_align_sgrna_on_target_and_rna_normalization(self):
        dna = "ATGGCCATTGTAATGGGCCGCGG"
        report = align_sgrna_targets(dna, "AUGGCCAUUGUAAUGGGCCG", cas_system="SpCas9")
        self.assertEqual(report["guide_dna"], "ATGGCCATTGTAATGGGCCG")
        self.assertEqual(report["on_target_hits"], 1)
        self.assertEqual(report["alignments"][0]["mismatches"], 0)
        self.assertEqual(report["alignments"][0]["specificity_score"], 100.0)
        self.assertEqual(report["alignments"][0]["risk_level"], "On-Target")

    def test_align_sgrna_seed_vs_distal_mismatch_penalty(self):
        dna = "ATGGCCATTGTAATGGGCCGCGG"
        distal = align_sgrna_targets(
            dna, "CTGGCCATTGTAATGGGCCG", cas_system="SpCas9", max_mismatches=2
        )
        seed = align_sgrna_targets(
            dna, "ATGGCCATTGTAATGGGCCT", cas_system="SpCas9", max_mismatches=2
        )
        self.assertEqual(distal["alignments"][0]["mismatches"], 1)
        self.assertEqual(distal["alignments"][0]["mismatch_positions"], [1])
        self.assertEqual(distal["alignments"][0]["specificity_score"], 92.0)

        self.assertEqual(seed["alignments"][0]["mismatches"], 1)
        self.assertEqual(seed["alignments"][0]["mismatch_positions"], [20])
        self.assertEqual(seed["alignments"][0]["specificity_score"], 74.0)

    def test_invalid_inputs_raise_sequence_error(self):
        with self.assertRaises(SequenceError):
            scan_crispr_targets("ATGGCCATTGTAATGGGCCGCGG", cas_system="Cas99")
        with self.assertRaises(SequenceError):
            align_sgrna_targets("ATGGCCATTGTAATGGGCCGCGG", "ATGCATGC", cas_system="SpCas9")
        with self.assertRaises(SequenceError):
            align_sgrna_targets(
                "ATGGCCATTGTAATGGGCCGCGG",
                "ATGGCCATTGTAATGGGCCG",
                cas_system="SpCas9",
                max_mismatches=-1,
            )


if __name__ == "__main__":
    unittest.main()
