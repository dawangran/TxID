"""Checks for helper scripts used by the transcript model benchmarks."""
import gzip
from pathlib import Path
import sys
import tempfile
import unittest

from workflows.publication_benchmark.scripts import benchmark_lib, make_gtf_identity_view


ROOT = Path(__file__).resolve().parents[1]


class BenchmarkHelperTests(unittest.TestCase):
    def test_clustered_ratio_bootstrap_is_deterministic_and_contains_point(self):
        strata = [(0, 10), (2, 10), (5, 10), (0, 0)]
        first = benchmark_lib.clustered_ratio_bootstrap(
            strata, replicates=500, seed=20260731
        )
        second = benchmark_lib.clustered_ratio_bootstrap(
            strata, replicates=500, seed=20260731
        )
        self.assertEqual(first, second)
        point = 7 / 30
        self.assertLessEqual(first["lower"], point)
        self.assertGreaterEqual(first["upper"], point)

    def test_transcript_bootstrap_is_deterministic_and_contains_point(self):
        first = benchmark_lib.binary_precision_recall_bootstrap(
            [True, True, False, True],
            [True, False, True],
            replicates=500,
            seed=20260731,
        )
        second = benchmark_lib.binary_precision_recall_bootstrap(
            [True, True, False, True],
            [True, False, True],
            replicates=500,
            seed=20260731,
        )
        self.assertEqual(first, second)
        self.assertLessEqual(first["recall_ci95_lower"], 0.75)
        self.assertGreaterEqual(first["recall_ci95_upper"], 0.75)
        self.assertLessEqual(first["precision_ci95_lower"], 2 / 3)
        self.assertGreaterEqual(first["precision_ci95_upper"], 2 / 3)

    def test_run_command_preserves_non_utf8_tool_diagnostics(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            record = benchmark_lib.run_command(
                [
                    sys.executable,
                    "-c",
                    "import sys; sys.stderr.buffer.write(bytes([255, 10]))",
                ],
                log_prefix=root / "binary-diagnostic",
            )
            self.assertEqual(record["returncode"], 0)
            diagnostic = (root / "binary-diagnostic.stderr.log").read_text(
                encoding="utf-8"
            )
            self.assertEqual(diagnostic, "\ufffd\n")

    def test_gtf_identity_view_audits_multivalued_nonidentity_attributes(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source.gtf"
            source.write_text(
                'chr1\tHAVANA\ttranscript\t101\t230\t.\t+\t.\t'
                'gene_id "g1"; transcript_id "tx1"; '
                'ont "PGO:1"; ont "PGO:2";\n'
                'chr1\tHAVANA\texon\t101\t130\t.\t+\t.\t'
                'gene_id "g1"; transcript_id "tx1"; '
                'tag "basic"; tag "MANE";\n'
                'chr1\tHAVANA\texon\t201\t230\t.\t+\t.\t'
                'gene_id "g1"; transcript_id "tx1";\n',
                encoding="utf-8",
            )
            first = root / "first.gtf.gz"
            second = root / "second.gtf.gz"
            record = make_gtf_identity_view.project(source, first, repo=ROOT)
            make_gtf_identity_view.project(source, second, repo=ROOT)
            self.assertEqual(first.read_bytes(), second.read_bytes())
            self.assertEqual(record["duplicate_attribute_occurrences"], 2)
            self.assertEqual(
                record["duplicate_attribute_occurrences_by_key"],
                {"ont": 1, "tag": 1},
            )
            with gzip.open(first, "rt", encoding="utf-8") as handle:
                output = handle.read()
            self.assertNotIn("PGO:", output)
            self.assertNotIn('tag "', output)
            self.assertEqual(output.count('gene_id "g1";'), 3)
            self.assertEqual(output.count('transcript_id "tx1";'), 3)

            conflict = root / "conflict.gtf"
            conflict.write_text(
                'chr1\tx\texon\t1\t2\t.\t+\t.\t'
                'gene_id "g1"; gene_id "g2"; transcript_id "tx";\n',
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "conflicting duplicate gene_id"):
                make_gtf_identity_view.project(
                    conflict, root / "conflict-view.gtf.gz", repo=ROOT
                )
