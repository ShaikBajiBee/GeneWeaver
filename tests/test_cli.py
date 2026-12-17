"""End-to-end CLI tests for GeneWeaver cli.py and benchmark_crispr.py."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


class TestCLI(unittest.TestCase):

    def _run_script(self, script_name: str, *args: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [sys.executable, str(REPO_ROOT / script_name), *args],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )

    def test_cli_crispr_scan_json(self):
        proc = self._run_script(
            "cli.py", "-s", "ATGGCCATTGTAATGGGCCGCGG", "--crispr", "--cas", "SpCas9", "--json"
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        data = json.loads(proc.stdout)
        self.assertEqual(data["cas_system"], "SpCas9")
        self.assertGreaterEqual(data["total_targets"], 1)

    def test_cli_crispr_align_guide_json(self):
        proc = self._run_script(
            "cli.py",
            "-s",
            "ATGGCCATTGTAATGGGCCGCGG",
            "--guide",
            "AUGGCCAUUGUAAUGGGCCG",
            "--max-mm",
            "2",
            "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        data = json.loads(proc.stdout)
        self.assertEqual(data["on_target_hits"], 1)
        self.assertEqual(data["alignments"][0]["specificity_score"], 100.0)

    def test_cli_skew_and_batch_json(self):
        skew_proc = self._run_script("cli.py", "-f", "sample.fasta", "--skew", "--json")
        self.assertEqual(skew_proc.returncode, 0, skew_proc.stderr)
        skew_data = json.loads(skew_proc.stdout)
        self.assertIn("predicted_origin_bp", skew_data)

        batch_proc = self._run_script("cli.py", "-f", "sample_multi.fasta", "--batch", "--json")
        self.assertEqual(batch_proc.returncode, 0, batch_proc.stderr)
        batch_data = json.loads(batch_proc.stdout)
        self.assertGreaterEqual(batch_data["total_sequences"], 2)

    def test_cli_compare_and_validation_error(self):
        cmp_proc = self._run_script(
            "cli.py", "-s", "ATGGCCATTGTA", "--compare", "ATGGCCATGGTA", "--json"
        )
        self.assertEqual(cmp_proc.returncode, 0, cmp_proc.stderr)
        cmp_data = json.loads(cmp_proc.stdout)
        self.assertEqual(cmp_data["mutations_count"], 1)

        bad_proc = self._run_script("cli.py", "-s", "ATGCZ123")
        self.assertEqual(bad_proc.returncode, 2)
        self.assertIn("Validation Error", bad_proc.stderr)

    def test_benchmark_crispr_cli_json(self):
        proc = self._run_script("benchmark_crispr.py", "--sizes", "500", "--json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        data = json.loads(proc.stdout)
        self.assertEqual(data["results"][0]["sequence_length_bp"], 500)
        self.assertIn("scan_ms", data["results"][0])
        self.assertIn("align_ms", data["results"][0])


if __name__ == "__main__":
    unittest.main()
