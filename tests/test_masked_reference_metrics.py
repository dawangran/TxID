"""Synthetic, hand-counted tests; no real caller experiment is executed."""

from dataclasses import replace
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from benchmarks.evaluate_real_interop import evaluate_case
from benchmarks.independent_identity import IndependentTranscript, read_gtf_models, sha256_file
from benchmarks.masked_reference_metrics import (
    CALLERS, CONDITIONS, REPOSITORY, MaskedReferenceMetricsError,
    carried_reference_aliases, chain_coordinate, evaluate_condition_models,
    evaluate_masked_case, form_coordinate, read_raw_alias_attributes,
    _validate_mask_provenance,
)
from benchmarks.run_masked_reference_case import file_record, mask_annotation


A = ((100, 149), (200, 249))
B = ((500, 549),)
C = ((300, 349), (400, 449))
D = ((700, 749),)


def model(name, exons=A, strand="+", contig="chr22"):
    return IndependentTranscript(name, "g", contig, strand, exons)


def fixture_scores(left, right, *, reference=None, held_out=None, extra_full=None, attributes=None, ids=None):
    reference = reference or {}
    held_out = held_out or {}
    full = {**reference, **held_out, **(extra_full or {})}
    models = dict(zip(CALLERS, (left, right)))
    form_ids = {caller: {name: "form:" + repr(form_coordinate(value)) for name, value in models[caller].items()} for caller in CALLERS}
    chain_ids = {caller: {name: "chain:" + repr(chain_coordinate(value)) if chain_coordinate(value) else ""
                          for name, value in models[caller].items()} for caller in CALLERS}
    if ids is not None:
        form_ids = ids
    raw = {caller: {name: {"transcript_id": [name]} for name in models[caller]} for caller in CALLERS}
    for caller, values in (attributes or {}).items():
        for name, attrs in values.items():
            raw[caller][name].update(attrs)
    return evaluate_condition_models(models, form_ids, chain_ids, raw, reference, full, held_out)


def write_gtf(path, models, attributes=None):
    rows = []
    for name, value in models.items():
        attrs = [("gene_id", value.gene_id), ("transcript_id", name)]
        attrs.extend((key, val) for key, values in (attributes or {}).get(name, {}).items() for val in values)
        attribute_text = " ".join(key + " " + json.dumps(val) + ";" for key, val in attrs)
        exons = sorted(value.exons)
        for feature, start, end in [("transcript", exons[0][0], exons[-1][1]), *[("exon", *exon) for exon in exons]]:
            rows.append(f"{value.contig}\tfixture\t{feature}\t{start}\t{end}\t.\t{value.strand}\t.\t{attribute_text}\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(rows), encoding="utf-8")


def retained_fixture(case):
    # Two hidden records alias the same form; a second hidden form is never
    # observed, so the recovery denominator must remain two, not one or three.
    reference = {"R": model("R")}
    held_out = {"H1": model("H1", C), "H2": model("H2", C), "HSE": model("HSE", D)}
    full = {**reference, **held_out}
    fasta = case / "reference.fa"
    fasta.write_text(">chr22\n" + "A" * 1000 + "\n", encoding="utf-8")
    for condition in CONDITIONS:
        directory = case / "conditions" / condition
        write_gtf(directory / "inputs/gencode-v29.identity.chr22.gtf", full if condition == "unmasked" else reference)
        callers = {"isoquant": {"q1": model("q1", C), "q2": model("q2", C)},
                   "stringtie": {"s": model("s", C), "extra": model("extra", B)}}
        for caller, models in callers.items():
            # H1 is a usable alias only in the full-reference condition. It must
            # be retained as raw evidence but excluded from masked alias joins.
            write_gtf(directory / "callers" / f"{caller}.gtf", models,
                      {name: {"reference_id": ["H1"]} for name in models if name != "extra"})
        evaluate_case(directory, fasta, sample="synthetic_only", evidence_kind="synthetic-fixture")
    write_gtf(case / "inputs/held-out-transcripts.gtf", held_out)
    (case / "inputs/mask-manifest.tsv").write_text("canonical_group_json\trank_sha256\tmasked\ttranscript_ids_json\n", encoding="utf-8")
    (case / "inputs/mask-summary.json").write_text('{"evidence_kind":"synthetic-fixture"}\n', encoding="utf-8")
    (case / "plan").mkdir()
    (case / "plan/experiment-protocol.md").write_text("Synthetic test protocol, not real data.\n", encoding="utf-8")
    return fasta


class MaskedReferenceScorerTests(unittest.TestCase):
    def test_duplicate_reference_aliases_and_cartesian_pairs_are_not_forms(self):
        left = {name: model(name, C) for name in ("q1", "q2")}
        right = {name: model(name, C) for name in ("s1", "s2", "s3")}
        result = fixture_scores(left, right, reference={"R": model("R")},
                                held_out={"H1": model("H1", C), "H2": model("H2", C)})
        primary = result["summary"]["primary_endpoint"]
        self.assertEqual(primary["shared_exact_forms_absent"], 1)
        self.assertEqual(primary["shared_absent_by_family"], {"TF1": 1, "SE1": 0})
        self.assertEqual(primary["shared_absent_observation_pairs"], 6)
        self.assertEqual(primary["shared_absent_forms_without_any_common_reference_alias"], 1)
        self.assertEqual(primary["shared_absent_pairs_without_common_reference_alias"], 6)
        self.assertEqual(primary["shared_absent_forms_in_held_out_reference"], 1)
        row = result["shared_forms"][0]
        self.assertEqual(json.loads(row["held_out_transcript_ids_json"]), ["H1", "H2"])
        self.assertEqual(row["cross_caller_observation_pairs"], 6)
        self.assertEqual(result["matrices"]["form"]["dimensions"], [2, 1])
        self.assertEqual(result["matrices"]["form"]["occupied_cells"], 2)
        self.assertEqual(result["summary"]["pair_metrics"]["form"]["txid"]["both_absent"]["correctly_joined_pairs"], 6)

    def test_missing_aliases_never_join_and_unknown_full_is_separate(self):
        left = {"a": model("a", C), "b": model("b", D)}
        right = {"c": model("c", C), "d": model("d", D), "e": model("e", B)}
        result = fixture_scores(left, right, reference={"R": model("R")}, held_out={"H": model("H", C)})
        metrics = result["summary"]["pair_metrics"]["form"]["carried_reference_alias"]["all"]
        self.assertEqual(metrics["joined_pairs"], 0)
        self.assertEqual(metrics["false_split_pairs"], 2)
        self.assertIsNone(metrics["false_merge_rate"])
        self.assertEqual(metrics["false_split_rate"], 1)
        primary = result["summary"]["primary_endpoint"]
        self.assertEqual(primary["shared_absent_by_family"], {"TF1": 1, "SE1": 1})
        self.assertEqual(primary["shared_absent_forms_in_full_reference"], 1)
        self.assertEqual(primary["shared_absent_forms_not_in_full_reference"], 1)
        self.assertEqual(result["summary"]["forms"]["absent_but_present_in_full_reference"]["shared_distinct"], 1)
        self.assertEqual(result["summary"]["forms"]["absent_not_in_full_reference"]["shared_distinct"], 1)

    def test_multiple_aliases_count_one_pair_and_wrong_aliases_are_scored(self):
        result = fixture_scores(
            {"a": model("a", C), "known": model("known", A)},
            {"b": model("b", D), "c": model("c", C)},
            reference={"R1": model("R1", A), "R2": model("R2", B)},
            attributes={"isoquant": {"a": {"reference_id": ["R1", "R2"]}, "known": {"reference_id": ["R1"]}},
                        "stringtie": {"b": {"ref_transcript_id": ["R1", "R2"]}}})
        metrics = result["summary"]["pair_metrics"]["form"]["carried_reference_alias"]
        self.assertEqual(metrics["all"]["joined_pairs"], 2)
        self.assertEqual(metrics["all"]["false_merge_pairs"], 2)
        self.assertEqual(metrics["all"]["false_split_pairs"], 1)
        self.assertEqual(metrics["both_absent"]["joined_pairs"], 1)
        self.assertEqual(metrics["mixed_reference_status"]["false_merge_pairs"], 1)
        self.assertIsNone(metrics["mixed_reference_status"]["false_split_rate"])

    def test_form_level_no_alias_requires_disjoint_caller_alias_unions(self):
        result = fixture_scores(
            {"a1": model("a1", C), "a2": model("a2", C)},
            {"b1": model("b1", C), "b2": model("b2", C)},
            reference={"R": model("R")},
            attributes={"isoquant": {"a1": {"reference_id": ["R"]}},
                        "stringtie": {"b1": {"reference_transcript_id": ["R"]}}})
        primary = result["summary"]["primary_endpoint"]
        self.assertEqual(primary["shared_absent_forms_without_any_common_reference_alias"], 0)
        self.assertEqual(primary["shared_absent_pairs_without_common_reference_alias"], 3)
        self.assertTrue(result["shared_forms"][0]["any_pair_has_common_reference_alias"])

    def test_chain_absence_is_independent_of_form_absence_and_ends(self):
        left = {"a": model("a", ((90, 149), (200, 260)), strand="-")}
        right = {"b": model("b", ((80, 149), (200, 270)), strand="-")}
        reference = {"R": model("R", A, strand="-")}
        result = fixture_scores(left, right, reference=reference)
        self.assertEqual(result["summary"]["primary_endpoint"]["shared_exact_forms_absent"], 0)
        self.assertEqual(result["summary"]["chains"]["known"]["shared_distinct"], 1)
        self.assertEqual(result["summary"]["chains"]["absent"]["shared_distinct"], 0)
        self.assertEqual(result["summary"]["same_chain_different_form_pairs"], 1)
        row = result["shared_chains"][0]
        self.assertEqual(row["equal_form_pairs"], 0)
        self.assertEqual(row["different_form_pairs"], 1)
        self.assertEqual(result["summary"]["pair_metrics"]["chain"]["txid"]["both_known"]["correctly_joined_pairs"], 1)
        result_absent = fixture_scores(left, right, reference={"other": model("other", C)})
        self.assertEqual(result_absent["summary"]["chains"]["absent"]["shared_distinct"], 1)

    def test_zero_overlap_and_empty_inputs_have_null_zero_denominators(self):
        for left, right in (({"a": model("a", C)}, {"b": model("b", D)}), ({}, {})):
            with self.subTest(left=left):
                result = fixture_scores(left, right)
                self.assertEqual(result["summary"]["primary_endpoint"]["shared_exact_forms_absent"], 0)
                self.assertEqual(result["shared_forms"], [])
                for layer in result["summary"]["pair_metrics"].values():
                    for method in layer.values():
                        self.assertIsNone(method["all"]["false_merge_rate"])
                        self.assertIsNone(method["all"]["false_split_rate"])

    def test_raw_name_false_merge_and_supplied_key_errors_are_not_corrected(self):
        result = fixture_scores({"same": model("same", C)}, {"same": model("same", D)},
                                ids={"isoquant": {"same": "wrong-key"}, "stringtie": {"same": "wrong-key"}})
        for method in ("raw_transcript_id", "txid"):
            metrics = result["summary"]["pair_metrics"]["form"][method]["all"]
            self.assertEqual(metrics["false_merge_pairs"], 1)
            self.assertEqual(metrics["false_merge_rate"], 1)
            self.assertIsNone(metrics["false_split_rate"])

    def test_raw_alias_parser_uses_only_actual_whole_reference_attribute_values(self):
        attrs = {"transcript_id": ["R.1"], "reference_id": ["R.2", "R.1,R.2", ""],
                 "ref_transcript_id": ["R"], "reference_transcript_id": ["R.3"],
                 "original_transcript_id": ["R.4"]}
        self.assertEqual(carried_reference_aliases(attrs, {"R.1", "R.2", "R.3", "R.4"}), {"R.1", "R.2", "R.3"})
        with self.assertRaisesRegex(MaskedReferenceMetricsError, "lists"):
            carried_reference_aliases({"reference_id": "R.1"}, {"R.1"})
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "raw.gtf"
            models = {"local": model("local", C)}
            write_gtf(path, models, {"local": {"reference_id": ["R.1", "R.2"], "original_transcript_id": ["R.4"]}})
            parsed = read_raw_alias_attributes(path, models)
            self.assertEqual(parsed["local"], {"reference_id": ["R.1", "R.2"], "transcript_id": ["local"]})

    def test_score_determinism_under_input_and_exon_order(self):
        left = {"a": model("a", C), "b": model("b", C)}
        right = {"c": model("c", C), "d": model("d", D)}
        first = fixture_scores(left, right)
        second = fixture_scores({key: replace(value, exons=value.exons[::-1]) for key, value in reversed(list(left.items()))},
                                dict(reversed(list(right.items()))))
        self.assertEqual(first, second)


class MaskedReferenceRetainedOutputTests(unittest.TestCase):
    def test_fixed_mask_provenance_checks_actual_runner_manifest_and_rejects_changed_ranking(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            full = {f"R{i}": model(f"R{i}", ((10 + 30 * i, 20 + 30 * i),)) for i in range(10)}
            full["duplicate"] = model("duplicate", full["R0"].exons)
            original = case / "original.gtf"
            write_gtf(original, full)
            mask = mask_annotation(original, case / "inputs")
            for condition, source in (("unmasked", original), ("masked", case / "inputs/masked.gtf")):
                target = case / "conditions" / condition / "inputs/gencode-v29.identity.chr22.gtf"
                target.parent.mkdir(parents=True)
                shutil.copyfile(source, target)
            (case / "plan").mkdir()
            protocol = case / "plan/experiment-protocol.md"
            protocol.write_text("synthetic fixed-mask gate test\n")
            prepared = {"protocol": file_record(protocol), "mask": mask, "accession": "synthetic",
                        "reads": 1, "reference": {"sha256": "f" * 64}}
            (case / "inputs/prepared.json").write_text(json.dumps(prepared))
            (case / "inputs/caller-plan.json").write_text(json.dumps({"protocol": prepared["protocol"], "mask_manifest": mask["manifest"]}))
            (case / "alignment").mkdir()
            (case / "alignment/selection.json").write_text(json.dumps({"chr22_bam_sha256": "a" * 64,
                "chr22_primary_alignments": 1, "bam": {"sha256": "a" * 64}}))
            references = {condition: read_gtf_models(case / "conditions" / condition / "inputs/gencode-v29.identity.chr22.gtf") for condition in CONDITIONS}
            held_out = read_gtf_models(case / "inputs/held-out-transcripts.gtf")
            retained = {condition: {"caller_provenance": {"shared_alignment_sha256": "a" * 64, "chr22_primary_alignments": 1,
                        "input_accession": "synthetic", "selected_reads": 1}, "inputs": [{"role": "reference_fasta", "sha256": "f" * 64}]}
                        for condition in CONDITIONS}
            validation, _ = _validate_mask_provenance(case, references, held_out, retained)
            self.assertTrue(validation["valid"])
            self.assertEqual(validation["mask_groups_checked"], 10)
            self.assertEqual(validation["held_out_forms"], 2)
            wrong_retained = json.loads(json.dumps(retained))
            wrong_retained["masked"]["caller_provenance"]["shared_alignment_sha256"] = "b" * 64
            with self.assertRaisesRegex(MaskedReferenceMetricsError, "common-alignment locks"):
                _validate_mask_provenance(case, references, held_out, wrong_retained)
            # Even a self-consistent edit of the manifest hash and three JSON
            # records cannot replace the independent fixed-salt ranking check.
            manifest = case / "inputs/mask-manifest.tsv"
            with manifest.open() as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows, columns = list(reader), reader.fieldnames
            rows[0]["rank_sha256"] = "0" * 64
            with manifest.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            mask["manifest"] = file_record(manifest)
            prepared["mask"] = mask
            (case / "inputs/prepared.json").write_text(json.dumps(prepared))
            (case / "inputs/mask-summary.json").write_text(json.dumps(mask))
            (case / "inputs/caller-plan.json").write_text(json.dumps({"protocol": prepared["protocol"], "mask_manifest": mask["manifest"]}))
            with self.assertRaisesRegex(MaskedReferenceMetricsError, "independent ranking"):
                _validate_mask_provenance(case, references, held_out, retained)

    def test_actual_synthetic_registry_outputs_cli_recovery_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            retained_fixture(case)
            command = [sys.executable, str(REPOSITORY / "benchmarks/masked_reference_metrics.py"), "--case-dir", str(case)]
            result = subprocess.run(command, text=True, capture_output=True, check=False)
            self.assertEqual(result.returncode, 0, result.stderr)
            output = case / "masked-reference-metrics"
            summary = json.loads((output / "summary.json").read_text())
            self.assertTrue(summary["valid"])
            self.assertEqual(summary["primary_endpoint"]["shared_exact_forms_absent"], 1)
            self.assertEqual(summary["primary_endpoint"]["shared_absent_observation_pairs"], 2)
            self.assertEqual(summary["primary_endpoint"]["shared_absent_forms_without_any_common_reference_alias"], 1)
            self.assertEqual(summary["conditions"]["unmasked"]["primary_endpoint"]["shared_exact_forms_absent"], 0)
            self.assertEqual(summary["held_out_recovery"]["denominator"], 2)
            self.assertEqual(summary["held_out_recovery"]["conditions"]["masked"]["shared"], 1)
            with (output / "held-out-presence.tsv").open() as handle:
                presence = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(presence), 2)
            self.assertEqual(sum(int(row["masked_isoquant"]) for row in presence), 1)
            self.assertEqual(sum(int(row["held_out_annotation_records"]) for row in presence), 3)
            for artifact in summary["artifacts"]:
                self.assertEqual(sha256_file(artifact["path"]), artifact["sha256"])
            second_output = case / "metrics-repeat"
            evaluate_masked_case(case, output=second_output)
            for path in output.rglob("*.tsv"):
                self.assertEqual(path.read_bytes(), (second_output / path.relative_to(output)).read_bytes())
            original_hash = sha256_file(output / "summary.json")
            with self.assertRaisesRegex(MaskedReferenceMetricsError, "refusing to reuse"):
                evaluate_masked_case(case)
            self.assertEqual(sha256_file(output / "summary.json"), original_hash)

    def test_stale_or_corrupt_retained_evidence_fails_before_output_creation(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            retained_fixture(case)
            raw = case / "conditions/masked/callers/isoquant.gtf"
            raw.write_text(raw.read_text() + "# changed after audit\n")
            with self.assertRaisesRegex(MaskedReferenceMetricsError, "checksum"):
                evaluate_masked_case(case)
            self.assertFalse((case / "masked-reference-metrics").exists())

    def test_duplicate_reference_form_cannot_leak_into_masked_annotation(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            retained_fixture(case)
            # Move H2 to the retained partition while H1 still holds its exact
            # same coordinates. The ID partition passes but form masking fails.
            write_gtf(case / "conditions/masked/inputs/gencode-v29.identity.chr22.gtf", {"R": model("R"), "H2": model("H2", C)})
            write_gtf(case / "inputs/held-out-transcripts.gtf", {"H1": model("H1", C), "HSE": model("HSE", D)})
            with self.assertRaisesRegex(MaskedReferenceMetricsError, "duplicate reference aliases"):
                evaluate_masked_case(case)
            self.assertFalse((case / "masked-reference-metrics").exists())

    def test_changed_mapping_canonical_evidence_and_missing_stage_audit_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary)
            retained_fixture(case)
            evaluation = case / "conditions/masked/interop-evaluation"
            changes = [
                (evaluation / "isoquant-first/01-isoquant.mapping.tsv", lambda text: text.replace("txid:TF1.", "txid:SE1."), "production identifiers"),
                (evaluation / "per-observation-evidence.tsv", lambda text: text.replace("True", "False", 1), "canonical/coordinate"),
                (evaluation / "summary.json", lambda text: json.dumps({**json.loads(text), "stage_audits": []}), "four completed"),
            ]
            for path, mutate, expected in changes:
                with self.subTest(path=path.name):
                    original = path.read_text()
                    path.write_text(mutate(original))
                    with self.assertRaisesRegex(MaskedReferenceMetricsError, expected):
                        evaluate_masked_case(case)
                    self.assertFalse((case / "masked-reference-metrics").exists())
                    path.write_text(original)


if __name__ == "__main__":
    unittest.main()
