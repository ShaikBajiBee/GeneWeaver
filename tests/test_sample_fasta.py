import unittest
from pathlib import Path


class TestSampleFasta(unittest.TestCase):

    def test_sample_file_exists(self):
        path = Path(__file__).parent.parent / "sample_crispr.fasta"
        self.assertTrue(path.exists())

    def test_fasta_header_and_sequence(self):
        path = Path(__file__).parent.parent / "sample_crispr.fasta"
        lines = path.read_text().splitlines()

        self.assertTrue(lines[0].startswith(">"))
        sequence = "".join(lines[1:]).upper()
        self.assertTrue(sequence)
        self.assertTrue(set(sequence).issubset(set("ATGC")))


if __name__ == "__main__":
    unittest.main()