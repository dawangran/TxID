"""Small genuine CLI imports exercise cohort identity auditing and fault detection."""
import copy
import csv
import json
from pathlib import Path
import shutil
import sqlite3
import tempfile
import unittest

from benchmarks.audit_cross_sample_registry import (
    REPOSITORY, CohortAuditError, audit_cohort, audit_database, check_prefix,
    exact_pair, file_record, read_mapping, recount_gtf, recount_metrics, reference_context,
)
from benchmarks.evaluate_real_interop import evaluate_case
from benchmarks.independent_identity import read_gtf_models


def write_gtf(path, records):
    rows = []
    for name, strand, exons in records:
        for start, end in exons:
            rows.append(f'chr22\tfixture\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_id "g"; transcript_id "{name}";\n')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(rows))


class CohortAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.base = Path(cls.temp.name)
        cls.fasta = cls.base / "reference.fa"
        cls.fasta.write_text(">chr22\n" + "A" * 1000 + "\n")
        cls.reference = [("R", "+", ((100, 149), (200, 249)))]
        cls.records = {
            ("s1", "isoquant"): [("a", "+", ((100, 149), (200, 249))), ("ends", "+", ((90, 149), (200, 260)))],
            ("s1", "stringtie"): [("b", "+", ((100, 149), (200, 249))), ("se", "+", ((500, 549),))],
            ("s2", "isoquant"): [("same", "+", ((100, 149), (200, 249))), ("negative", "-", ((100, 149), (200, 249)))],
            ("s2", "stringtie"): [("c", "+", ((100, 149), (200, 249))), ("se_renamed", "+", ((500, 549),))],
        }
        datasets = []
        for sample in ("s1", "s2"):
            case = cls.base / sample
            write_gtf(case / "inputs/gencode-v29.identity.chr22.gtf", cls.reference)
            for caller in ("isoquant", "stringtie"):
                write_gtf(case / "callers" / (caller + ".gtf"), cls.records[sample, caller])
            evaluate_case(case, cls.fasta, sample=sample, evidence_kind="synthetic-fixture")
            for caller in ("isoquant", "stringtie"):
                first = case / "interop-evaluation" / (caller + "-first")
                datasets.append(dict(sample=sample, caller=caller, gtf=str(case / "callers" / (caller + ".gtf")), mapping=str(first / ("01-" + caller + ".mapping.tsv")), baseline_database=str(first / "registry.sqlite")))
        cls.manifest = dict(runtime=str(REPOSITORY), reference=str(cls.fasta), annotation=str(cls.base / "s1/inputs/gencode-v29.identity.chr22.gtf"), annotation_name="GENCODE-v29-chr22", datasets=datasets)
        cls.summary = audit_cohort(cls.manifest, cls.base / "cohort")

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def test_three_orders_twelve_prefixes_preserve_ids_and_distinctions(self):
        result = self.summary
        self.assertTrue(result["valid"])
        self.assertEqual(result["prefixes_checked"], 12)
        self.assertEqual(result["final_observations"], 8)
        self.assertEqual(result["final_distinct_forms"], 4)
        self.assertEqual(result["final_distinct_chains"], 2)
        self.assertEqual(result["existing_identity_changes_or_disappearances"], 0)
        self.assertEqual([row["observations"] for row in result["stage_audits"]], [2,4,6,8]*3)
        hashes = list(result["final_output_sha256"].values())
        self.assertEqual(hashes[0], hashes[1])
        self.assertEqual(hashes[0], hashes[2])
        self.assertEqual(len(hashes[0]), 6)
        self.assertTrue(result["final_outputs_byte_identical"])

    def test_exact_end_strand_and_single_exon_distinctions(self):
        ds = self.manifest["datasets"]
        fingerprint = self.summary["assembly_fingerprint"]
        a = read_gtf_models(ds[0]["gtf"])
        b = read_gtf_models(ds[2]["gtf"])
        c = read_gtf_models(ds[1]["gtf"])
        self.assertNotEqual(exact_pair(a["a"], fingerprint)[0], exact_pair(a["ends"], fingerprint)[0])
        self.assertEqual(exact_pair(a["a"], fingerprint)[1], exact_pair(a["ends"], fingerprint)[1])
        self.assertNotEqual(exact_pair(a["a"], fingerprint), exact_pair(b["negative"], fingerprint))
        self.assertEqual(exact_pair(c["se"], fingerprint)[1], "")
        self.assertTrue(exact_pair(c["se"], fingerprint)[0].startswith("txid:SE1."))

    def test_prefix_mutation_or_disappearance_is_detected(self):
        old = {("s", "c", "a"): ("form", "chain")}
        objects = {"form": {"full_digest": "123"}}
        check_prefix(old, {**old, ("s", "c", "b"): ("other", "chain")}, objects, objects)
        for new, new_objects in (({}, objects), ({("s", "c", "a"): ("wrong", "chain")}, objects), (old, {}), (old, {"form": {"full_digest": "tampered"}})):
            with self.subTest(new=new, objects=new_objects), self.assertRaises(CohortAuditError):
                check_prefix(old, new, objects, new_objects)

    def test_tampered_mapping_fails_before_new_cohort_creation(self):
        manifest = copy.deepcopy(self.manifest)
        path = self.base / "tampered.mapping.tsv"
        source = Path(manifest["datasets"][0]["mapping"])
        with source.open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fields, rows = reader.fieldnames, list(reader)
        rows[0]["txid_form"] = "txid:TF1." + "0"*24
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
            writer.writeheader();writer.writerows(rows)
        manifest["datasets"][0]["mapping"] = str(path)
        output = self.base / "tampered-output"
        with self.assertRaisesRegex(CohortAuditError, "mapping identity"):
            audit_cohort(manifest, output)
        self.assertFalse(output.exists())

    def test_tampered_database_digest_and_coordinates_are_detected(self):
        first = self.manifest["datasets"][0]
        original = Path(first["baseline_database"])
        context = reference_context(original)
        models = {}
        for item in self.manifest["datasets"][:2]:
            models.update({(item["sample"], item["caller"], name): value for name, value in read_gtf_models(item["gtf"]).items()})
        reference = read_gtf_models(self.manifest["annotation"])
        audit_database(original, models, reference, context["fingerprint"])
        for name, statement, message in (
            ("digest", "UPDATE structural_object SET full_digest='tampered' WHERE public_id=(SELECT public_id FROM structural_object LIMIT 1)", "canonical objects/full digests"),
            ("coordinates", "UPDATE observation SET strand='-' WHERE original_transcript_id='a'", "coordinates differ"),
        ):
            path = self.base / (name + ".sqlite")
            shutil.copyfile(original, path)
            with sqlite3.connect(path) as connection:
                connection.execute(statement)
            with self.assertRaisesRegex(CohortAuditError, message):
                audit_database(path, models, reference, context["fingerprint"])

    def test_reference_context_tampering_is_detected(self):
        path = self.base / "context-tampered.sqlite"
        shutil.copyfile(self.manifest["datasets"][0]["baseline_database"], path)
        with sqlite3.connect(path) as connection:
            connection.execute("UPDATE contig SET length=length+1")
        with self.assertRaisesRegex(CohortAuditError, "reference fingerprint"):
            reference_context(path)

    def test_existing_results_are_never_overwritten(self):
        with self.assertRaisesRegex(CohortAuditError, "refusing to reuse"):
            audit_cohort(self.manifest, self.base / "cohort")

    def test_independent_metric_recount_checks_cells_and_detects_changed_denominator(self):
        from benchmarks.cross_sample_metrics import evaluate
        manifest = {"assembly_fingerprint": self.summary["assembly_fingerprint"],
                    "annotation": file_record(Path(self.manifest["annotation"])), "inputs": []}
        for item in self.manifest["datasets"]:
            manifest["inputs"].append(dict(sample=item["sample"], caller=item["caller"], registry_sample=item["sample"],
                gtf=file_record(Path(item["gtf"])), mapping=file_record(Path(item["mapping"]))))
        path = self.base / "compact-manifest.json"
        path.write_text(json.dumps(manifest))
        metrics = self.base / "metrics"
        evaluate(path, metrics)
        recount = recount_metrics(path, metrics, self.base / "recount.json")
        self.assertTrue(recount["valid"])
        self.assertEqual(recount["observations"], 8)
        self.assertEqual(recount["mismatches"], 0)
        self.assertGreater(recount["checks"], 400)
        summary = json.loads((metrics / "summary.json").read_text())
        summary["pair_metrics"][0]["false_split_denominator"] += 1
        (metrics / "summary.json").write_text(json.dumps(summary))
        with self.assertRaisesRegex(CohortAuditError, "1 differences"):
            recount_metrics(path, metrics, self.base / "recount-failure.json")

    def test_second_gtf_reader_collects_actual_aliases_and_normalizes_exon_order(self):
        path = self.base / "second-reader.gtf"
        path.write_text('chr22\ttest\texon\t200\t249\t.\t-\t.\tgene_id "g"; transcript_id "local"; reference_id "R1";\n'
                        'chr22\ttest\texon\t100\t149\t.\t-\t.\tgene_id "g"; transcript_id "local"; reference_id "R2";\n')
        result = recount_gtf(path)["local"]
        self.assertEqual(result["form"], ("chr22", "-", ((100,149),(200,249))))
        self.assertEqual(result["chain"], ("chr22", "-", ((150,199),)))
        self.assertEqual(result["attributes"]["reference_id"], {"R1", "R2"})


if __name__ == "__main__":
    unittest.main()
