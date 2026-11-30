"""Synthetic integration checks for the fixed-source annotation case harness."""

import csv
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

from benchmarks.independent_identity import sha256_file
from benchmarks.run_annotation_release_case import (
    EvaluationError, REPOSITORY, _audit_database, _check_import_environment,
    _identities, evaluate_case,
)
from benchmarks.independent_identity import read_gtf_models


def _gtf(models):
    lines = []
    for identifier, exons in models:
        attributes = f'gene_id "G{exons[0][0]}"; transcript_id "{identifier}";'
        for feature, intervals in (("transcript", [(exons[0][0], exons[-1][1])]), ("exon", exons)):
            for start, end in intervals:
                lines.append(f"chr22\tfixture\t{feature}\t{start}\t{end}\t.\t+\t.\t{attributes}\n")
    return "".join(lines)


def _fixture(directory):
    fasta = directory / "reference.fa"
    fasta.write_text(">chr22\n" + "A" * 1200 + "\n")
    left, right = directory / "left.gtf", directory / "right.gtf"
    left.write_text(_gtf([
        ("ENST000001.1", [(100, 149), (200, 249)]),
        ("ENST000002.1", [(300, 349), (400, 449)]),
        ("ENST000003.1", [(600, 649)]),
    ]))
    right.write_text(_gtf([
        ("ENST000001.2", [(100, 149), (200, 249)]),
        ("ENST000004.1", [(300, 349), (400, 449)]),
        ("ENST000003.2", [(610, 659)]),
        ("ENST000005.1", [(100, 149), (200, 249)]),
    ]))
    protocol = directory / "protocol.md"
    protocol.write_text("Synthetic fixture only: exact coordinate and full/stable identifier comparisons.\n")
    return left, right, fasta, protocol


class AnnotationReleaseCaseTests(unittest.TestCase):
    def test_fixed_source_fresh_contexts_reverse_imports_and_complete_evidence(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            left, right, fasta, protocol = _fixture(directory)
            output = directory / "results"
            result = evaluate_case(left, right, fasta, REPOSITORY, output, protocol,
                                   evidence_kind="synthetic-fixture")
            self.assertTrue(result["valid"])
            self.assertEqual(result["evidence_kind"], "synthetic-fixture")
            self.assertEqual(result["software_version"], "0.1.3")
            self.assertEqual(result["protocol"]["sha256"], sha256_file(protocol))
            self.assertEqual(result["name_change_counts"]["version_only"], 1)
            self.assertEqual(result["name_change_counts"]["stable_accession_changed"], 2)
            self.assertEqual(result["name_change_counts"]["same_stable_id_different_structure"], 1)
            self.assertEqual(result["methods"]["full_id"]["all"]["false_split_pairs"], 3)
            self.assertEqual(result["methods"]["stable_id"]["all"]["false_merge_pairs"], 1)
            self.assertEqual(result["methods"]["stable_id"]["all"]["false_split_pairs"], 2)
            for method in ("coordinates", "txid"):
                self.assertEqual(result["methods"][method]["all"]["joined_pairs"], 3)
                self.assertEqual(result["methods"][method]["all"]["false_merge_pairs"], 0)
                self.assertEqual(result["methods"][method]["all"]["false_split_pairs"], 0)
                self.assertEqual(result["matrices"][method]["dimensions"], [2, 4])
                self.assertEqual(result["matrices"][method]["occupied_cells"], 6)
            self.assertEqual([stage["observations_checked"] for stage in result["stage_audits"]], [3, 7, 4, 7])
            for stage in result["stage_audits"]:
                self.assertTrue(stage["deterministic_catalog_export"])
                self.assertEqual(stage["existing_exact_observation_changes"], 0)
                self.assertEqual(stage["existing_canonical_or_digest_changes"], 0)
                self.assertEqual(stage["reference_models_checked"], stage["observations_checked"])
            environment = result["import_environment"]
            self.assertTrue(all(Path(path).is_relative_to(REPOSITORY / "src/txid")
                                for path in environment["module_paths"].values()))
            commands = json.loads((output / "commands.json").read_text())
            self.assertEqual(sum("annotation-add" in command["argv"] for command in commands), 2)
            for command in commands:
                self.assertEqual(command["cwd"], str(REPOSITORY))
                self.assertEqual(command["environment"]["PYTHONPATH"], str(REPOSITORY / "src"))
                self.assertEqual(command["environment"]["PYTHONNOUSERSITE"], "1")
                self.assertEqual(command["environment"]["PYTHONHASHSEED"], "0")
            with (output / "per-observation-evidence.tsv").open() as handle:
                evidence = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(evidence), 7)
            self.assertEqual({row["release"] for row in evidence}, {"GENCODE-v29", "GENCODE-v49"})
            self.assertIn("ENST000001.1", {row["original_transcript_id"] for row in evidence})
            self.assertIn("ENST000001.2", {row["original_transcript_id"] for row in evidence})
            self.assertTrue(all(row["initial_mapping_matches_oracle"] == "True" for row in evidence))
            for method in ("full_id", "stable_id", "coordinates", "txid"):
                with (output / f"release-by-{method}.tsv").open() as handle:
                    rows = list(csv.DictReader(handle, delimiter="\t"))
                self.assertEqual(len(rows), 2)
                self.assertTrue(all(value in ("0", "1") for row in rows for key, value in row.items() if key != "release"))
            for artifact in result["artifacts"]:
                self.assertEqual(artifact["sha256"], sha256_file(artifact["path"]))
            original_hash = sha256_file(output / "summary.json")
            with self.assertRaisesRegex(EvaluationError, "refusing to reuse"):
                evaluate_case(left, right, fasta, REPOSITORY, output, protocol, evidence_kind="synthetic-fixture")
            self.assertEqual(sha256_file(output / "summary.json"), original_hash)
            # An altered annotation provenance must be detected independently of TxID validate.
            database = output / "left-first/registry.sqlite"
            with sqlite3.connect(database) as connection:
                connection.execute("UPDATE import_manifest SET annotation_id=(SELECT id FROM annotation_context WHERE name='GENCODE-v49') WHERE sample='GENCODE-v29'")
            models = {"GENCODE-v29": read_gtf_models(left), "GENCODE-v49": read_gtf_models(right)}
            identities = {label: _identities(group, result["assembly_fingerprint"]) for label, group in models.items()}
            records = {"GENCODE-v29": {"sha256": sha256_file(left)}, "GENCODE-v49": {"sha256": sha256_file(right)}}
            with self.assertRaisesRegex(EvaluationError, "wrong import"):
                _audit_database(database, list(models), models, identities, records)

    def test_environment_rejects_wrong_version_and_source_escape(self):
        modules = {name: str(REPOSITORY / "src/txid" / filename) for name, filename in
                   (("txid", "__init__.py"), ("txid.cli", "cli.py"), ("txid.parser", "parser.py"), ("txid.registry", "registry.py"))}
        with self.assertRaisesRegex(EvaluationError, "version 0.1.3"):
            _check_import_environment({"software_version": "0.1.0", "module_paths": modules}, REPOSITORY)
        modules["txid.parser"] = "/tmp/unrelated-source/txid/parser.py"
        with self.assertRaisesRegex(EvaluationError, "escaped"):
            _check_import_environment({"software_version": "0.1.3", "module_paths": modules}, REPOSITORY)

    def test_duplicate_source_ids_preserve_failure_without_valid_summary(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            left, right, fasta, protocol = _fixture(directory)
            # Right input is independently read after a valid left initialization.
            with right.open("a") as handle:
                handle.write(right.read_text().splitlines()[0] + "\n")
            output = directory / "failed"
            with self.assertRaisesRegex(ValueError, "duplicate transcript"):
                evaluate_case(left, right, fasta, REPOSITORY, output, protocol, evidence_kind="synthetic-fixture")
            self.assertFalse((output / "summary.json").exists())
            failure = json.loads((output / "failure.json").read_text())
            self.assertFalse(failure["valid"])
            self.assertGreater(failure["completed_commands"], 0)
            self.assertTrue((output / "input-provenance.json").is_file())

    def test_invalid_labels_or_missing_protocol_do_not_create_results(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            left, right, fasta, protocol = _fixture(directory)
            output = directory / "results"
            with self.assertRaisesRegex(EvaluationError, "distinct"):
                evaluate_case(left, right, fasta, REPOSITORY, output, protocol, left_label="same", right_label="same")
            self.assertFalse(output.exists())
            with self.assertRaisesRegex(EvaluationError, "required input"):
                evaluate_case(left, right, fasta, REPOSITORY, output, directory / "missing.md")
            self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
