"""Hand-calculated counterexamples for annotation-release equality scoring."""

from __future__ import annotations

import ast
from dataclasses import replace
import json
from pathlib import Path
import tempfile
import unittest

from benchmarks.annotation_release_metrics import (
    AnnotationReleaseMetricsError,
    coordinate,
    evaluate_release_models,
    stable_accession,
)
from benchmarks.independent_identity import IndependentIdentityError, IndependentTranscript, read_gtf_models


def model(identifier, exons=((100, 199), (300, 399)), strand="+", contig="chr22", gene="g"):
    return IndependentTranscript(identifier, gene, contig, strand, exons)


def forms(models):
    # A transparent coordinate label avoids assuming the correctness of TxID.
    return {name: repr(coordinate(value)) for name, value in models.items()}


def evaluate(left, right):
    return evaluate_release_models(left, right, forms(left), forms(right))


class AnnotationReleaseMetricsTests(unittest.TestCase):
    def test_stable_accession_only_removes_the_declared_version_pattern(self):
        expected = {"ENST123.4": "ENST123", "ENST001.01": "ENST001",
                    "ENST123": "ENST123", "custom.4": "custom.4",
                    "ENST123.4_PAR_Y": "ENST123.4_PAR_Y", "ENST123.x": "ENST123.x",
                    "ENST123.4.5": "ENST123.4.5", "xENST123.4": "xENST123.4",
                    "ENST１２３.4": "ENST１２３.4"}
        for original, stable in expected.items():
            with self.subTest(original=original):
                self.assertEqual(stable_accession(original), stable)
        for invalid in ("", " ", "ENST123.4\n", None):
            with self.subTest(invalid=invalid), self.assertRaises(AnnotationReleaseMetricsError):
                stable_accession(invalid)

    def test_hand_calculated_name_and_structure_counterexamples(self):
        # a: suffix-only change; b: changed accession; c: stable name but changed
        # structure; d: exactly retained name/structure; e: same full name but
        # a change from one exon to two. Only a, b and d are true coordinate pairs.
        left = {
            "ENST1.1": model("ENST1.1"),
            "ENST2.1": model("ENST2.1", ((500, 599),)),
            "ENST3.1": model("ENST3.1", ((700, 799), (900, 999))),
            "ENST4.1": model("ENST4.1", ((1100, 1199), (1300, 1399))),
            "ENST5.1": model("ENST5.1", ((1500, 1799),)),
        }
        right = {
            "ENST1.2": model("ENST1.2"),
            "ENST20.1": model("ENST20.1", ((500, 599),)),
            "ENST3.2": model("ENST3.2", ((701, 799), (900, 999))),
            "ENST4.1": model("ENST4.1", ((1100, 1199), (1300, 1399))),
            "ENST5.1": model("ENST5.1", ((1500, 1599), (1700, 1799))),
        }
        result = evaluate(left, right)
        self.assertEqual(result["name_change_counts"], {
            "exact_full_id": 1, "version_only": 1, "stable_accession_changed": 1,
            "same_full_id_different_structure": 1, "same_stable_id_different_structure": 2})
        expected = {"full_id": (2, 1, 1, 2), "stable_id": (4, 2, 2, 1),
                    "coordinates": (3, 3, 0, 0), "txid": (3, 3, 0, 0)}
        for method, (joined, correct, false_merge, false_split) in expected.items():
            scores = result["methods"][method]["all"]
            self.assertEqual(scores, {
                "equal_coordinate_pairs": 3, "joined_pairs": joined,
                "correctly_joined_pairs": correct, "false_merge_pairs": false_merge,
                "false_split_pairs": false_split, "false_merge_denominator": joined,
                "false_split_denominator": 3, "false_merge_rate": false_merge / joined,
                "false_split_rate": false_split / 3})
            for key in ("equal_coordinate_pairs", "joined_pairs", "correctly_joined_pairs",
                        "false_merge_pairs", "false_split_pairs", "false_merge_denominator", "false_split_denominator"):
                self.assertEqual(scores[key], sum(result["methods"][method][s][key]
                                                 for s in ("multi_exon", "single_exon", "cross_family")))
        self.assertEqual(result["methods"]["full_id"]["cross_family"]["false_merge_pairs"], 1)
        self.assertIsNone(result["methods"]["full_id"]["cross_family"]["false_split_rate"])
        self.assertEqual(len(result["pairs"]), 5)
        self.assertEqual(result["matrices"]["coordinates"]["dimensions"], [2, 7])
        self.assertEqual(result["matrices"]["coordinates"]["occupied_cells"], 10)
        self.assertEqual(result["matrices"]["full_id"]["shared_columns"], 2)
        self.assertEqual(result["matrices"]["stable_id"]["shared_columns"], 4)

    def test_duplicate_structures_generate_all_pairs_but_one_matrix_column(self):
        left = {name: model(name) for name in ("ENST1.1", "ENST2.1")}
        right = {name: model(name) for name in ("ENST1.2", "ENST3.1", "ENST4.1")}
        result = evaluate(left, right)
        self.assertEqual(result["methods"]["coordinates"]["all"]["joined_pairs"], 6)
        self.assertEqual(result["methods"]["stable_id"]["all"]["correctly_joined_pairs"], 1)
        self.assertEqual(result["methods"]["stable_id"]["all"]["false_split_pairs"], 5)
        self.assertEqual(result["name_change_counts"]["version_only"], 1)
        self.assertEqual(result["name_change_counts"]["stable_accession_changed"], 5)
        self.assertEqual(len(result["pairs"]), 6)
        matrix = result["matrices"]["coordinates"]
        self.assertEqual(matrix["dimensions"], [2, 1])
        self.assertEqual(matrix["occupied_cells"], 2)
        self.assertEqual(matrix["rows"], [{"release": "left", "values": [1]}, {"release": "right", "values": [1]}])

    def test_stable_id_many_to_many_and_bare_ids_are_preserved(self):
        left = {name: model(name) for name in ("ENST1.1", "ENST1.2")}
        right = {name: model(name) for name in ("ENST1", "ENST1.3", "ENST1.4")}
        result = evaluate(left, right)
        self.assertEqual(result["methods"]["stable_id"]["all"]["joined_pairs"], 6)
        self.assertEqual(result["observations"]["right"]["nonmatching_stable_id_pattern"], 1)
        self.assertEqual({pair["right_id"] for pair in result["pairs"]}, set(right))
        self.assertEqual(result["matrices"]["full_id"]["dimensions"], [2, 5])

    def test_strand_contig_and_complete_ends_are_part_of_coordinate_truth(self):
        original = model("t")
        for changed in (replace(original, strand="-"), replace(original, contig="chr1"),
                        replace(original, exons=((90, 199), (300, 399))),
                        replace(original, exons=((100, 200), (300, 399)))):
            with self.subTest(changed=changed):
                result = evaluate({"t": original}, {"t": changed})
                self.assertEqual(result["methods"]["coordinates"]["all"]["joined_pairs"], 0)
                self.assertEqual(result["methods"]["full_id"]["all"]["false_merge_pairs"], 1)
        result = evaluate({"t": original}, {"t": replace(original, gene_id="other")})
        self.assertEqual(result["methods"]["coordinates"]["all"]["joined_pairs"], 1)
        self.assertEqual(coordinate(original), coordinate(replace(original, exons=original.exons[::-1])))

    def test_empty_denominators_and_absent_release(self):
        result = evaluate({}, {})
        for methods in result["methods"].values():
            for scores in methods.values():
                self.assertIsNone(scores["false_merge_rate"])
                self.assertIsNone(scores["false_split_rate"])
                self.assertEqual(scores["false_merge_denominator"], 0)
                self.assertEqual(scores["false_split_denominator"], 0)
        self.assertEqual(result["pairs"], [])
        self.assertEqual(result["matrices"]["txid"]["dimensions"], [2, 0])
        result = evaluate({"t": model("t")}, {})
        self.assertEqual(result["matrices"]["coordinates"]["rows"][1]["values"], [0])
        self.assertEqual(result["matrices"]["coordinates"]["left_only_columns"], 1)

    def test_wrong_txids_are_scored_and_all_false_join_pairs_are_exported(self):
        left = {"a": model("a"), "b": model("b", ((500, 599),))}
        right = {"c": model("c"), "d": model("d", ((800, 899),))}
        result = evaluate_release_models(left, right, {"a": "wrong-a", "b": "collision"},
                                        {"c": "wrong-c", "d": "collision"})
        scores = result["methods"]["txid"]["all"]
        self.assertEqual((scores["false_merge_pairs"], scores["false_split_pairs"]), (1, 1))
        self.assertEqual([(p["left_id"], p["right_id"]) for p in result["pairs"]], [("a", "c"), ("b", "d")])
        self.assertEqual(result["pairs"][1]["category"], "txid_only_different_structure")

    def test_mapping_keys_and_missing_or_empty_form_ids_are_rejected(self):
        good = {"t": model("t")}
        for bad in ({"": model("")}, {"x": model("t")}, {"t": model("t", ())}):
            with self.subTest(bad=bad), self.assertRaises(AnnotationReleaseMetricsError):
                evaluate_release_models(bad, good, {key: "f" for key in bad}, {"t": "f"})
        for bad_forms in ({}, {"t": ""}, {"t": "f", "extra": "g"}, {"x": "f"}):
            with self.subTest(bad_forms=bad_forms), self.assertRaises(AnnotationReleaseMetricsError):
                evaluate_release_models(good, good, bad_forms, {"t": "f"})
        for exons in (((0, 10),), ((1, 10), (1, 10)), ((1, 10), (10, 20)),
                      ((1, 10), (11, 20)), ((True, 10),), ((1.5, 10),)):
            with self.subTest(exons=exons), self.assertRaises(AnnotationReleaseMetricsError):
                coordinate(model("t", exons))

    def test_ambiguous_repeated_input_name_is_rejected_by_independent_reader(self):
        text = ('chr22\ttest\ttranscript\t100\t199\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                'chr22\ttest\texon\t100\t199\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                'chr22\ttest\ttranscript\t300\t399\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                'chr22\ttest\texon\t300\t399\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ambiguous.gtf"
            path.write_text(text)
            with self.assertRaises(IndependentIdentityError):
                read_gtf_models(path)

    def test_input_order_does_not_change_serialized_result(self):
        left = {name: model(name) for name in ("z", "ENST2.1", "a")}
        right = {name: model(name) for name in ("z", "ENST2.2", "b")}
        baseline = json.dumps(evaluate(left, right), sort_keys=True)
        reordered = json.dumps(evaluate(dict(reversed(list(left.items()))), dict(reversed(list(right.items())))), sort_keys=True)
        self.assertEqual(baseline, reordered)
        self.assertEqual(list(left), ["z", "ENST2.1", "a"])
        self.assertEqual(list(right), ["z", "ENST2.2", "b"])

    def test_scorer_does_not_import_production_txid(self):
        path = Path(__file__).resolve().parents[1] / "benchmarks/annotation_release_metrics.py"
        names = []
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Import):
                names.extend(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                names.append(node.module or "")
        self.assertFalse(any(name == "txid" or name.startswith("txid.") for name in names))


if __name__ == "__main__":
    unittest.main()
