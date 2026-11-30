#!/usr/bin/env python3
"""Audit fresh cohort registries and every import prefix with an independent oracle.

The JSON manifest supplies runtime, reference, annotation, annotation_name and four
datasets. Each dataset has sample, caller, gtf, mapping and baseline_database paths.
Only exact SC1/TF1/SE1 objects and observation identities are compared; stateful
gene/locus accessions are deliberately outside the import-order assertion.
"""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import closing
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
import sqlite3
import subprocess
import sys
from typing import Mapping

REPOSITORY = Path(__file__).resolve().parents[1]
if str(REPOSITORY) not in sys.path:
    sys.path.insert(0, str(REPOSITORY))
from benchmarks.independent_identity import IndependentTranscript, read_gtf_models, sha256_file


class CohortAuditError(ValueError):
    pass


def write_json(path: Path, value: object) -> None:
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def write_tsv(path: Path, fields: list[str], rows) -> None:
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def file_record(path: Path) -> dict:
    return {"path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def connect(path: Path):
    connection = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    connection.row_factory = sqlite3.Row
    return connection


def reference_context(database: Path) -> dict:
    with closing(connect(database)) as connection:
        reference = connection.execute("SELECT fingerprint, fasta_checksum, alias_checksum FROM reference_context").fetchall()
        if len(reference) != 1:
            raise CohortAuditError("expected exactly one reference context")
        contigs = [tuple(row) for row in connection.execute("SELECT name, length, sequence_digest FROM contig ORDER BY name")]
        annotations = [tuple(row) for row in connection.execute("SELECT name, fingerprint, input_checksum FROM annotation_context ORDER BY name")]
        aliases = dict(connection.execute("SELECT alias, primary_name FROM contig_alias ORDER BY alias"))
    fingerprint = "sha256:" + hashlib.sha256("".join(f"{name}\t{length}\t{digest}\n" for name, length, digest in contigs).encode()).hexdigest()
    if fingerprint != reference[0]["fingerprint"]:
        raise CohortAuditError("registered reference fingerprint disagrees with contig metadata")
    return {**dict(reference[0]), "contigs": contigs, "aliases": aliases, "annotations": annotations}


def expected_objects(models, fingerprint: str) -> dict:
    result = {}
    for model in models:
        for identity in model.identity(fingerprint).values():
            if identity is not None:
                previous = result.setdefault(identity["public_id"], identity)
                if previous != identity:
                    raise CohortAuditError("independent public-digest collision")
    return result


def exact_pair(model: IndependentTranscript, fingerprint: str) -> tuple[str, str]:
    identities = model.identity(fingerprint)
    return identities["form"]["public_id"], identities["splice_chain"]["public_id"] if identities["splice_chain"] else ""


def read_mapping(path: Path, sample: str, caller: str, models: Mapping[str, IndependentTranscript], fingerprint: str) -> dict:
    result = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["original_transcript_id"]
            key = sample, caller, name
            if key in result or name not in models or row["sample"] != sample or row["tool"] != caller:
                raise CohortAuditError(f"mapping provenance or multiplicity mismatch: {key}")
            pair = row["txid_form"], row["txid_sc"]
            if pair != exact_pair(models[name], fingerprint):
                raise CohortAuditError(f"mapping identity differs from independent oracle: {key}")
            result[key] = pair
    if {key[2] for key in result} != set(models):
        raise CohortAuditError("mapping omits observations")
    return result


def audit_database(database: Path, models: dict, reference_models: dict, fingerprint: str) -> tuple[dict, dict]:
    expected = expected_objects([*reference_models.values(), *models.values()], fingerprint)
    with closing(connect(database)) as connection:
        objects = {row["public_id"]: dict(row) for row in connection.execute("SELECT public_id, canonical_json, full_digest FROM structural_object")}
        records = connection.execute("SELECT m.sample, m.upstream_tool, o.original_transcript_id, o.contig, o.strand, o.exons_json, o.form_id, o.splice_chain_id FROM observation o JOIN import_manifest m ON m.id=o.import_id").fetchall()
    if objects != expected:
        raise CohortAuditError("stored canonical objects/full digests disagree with independent oracle")
    observed = {}
    for row in records:
        key = row["sample"], row["upstream_tool"], row["original_transcript_id"]
        if key not in models or key in observed:
            raise CohortAuditError(f"unknown or repeated database observation: {key}")
        model = models[key]
        coordinates = tuple(tuple(pair) for pair in json.loads(row["exons_json"]))
        if (row["contig"], row["strand"], coordinates) != (model.contig, model.strand, model.exons):
            raise CohortAuditError(f"database coordinates differ from independent GTF reader: {key}")
        pair = row["form_id"], row["splice_chain_id"] or ""
        if pair != exact_pair(model, fingerprint):
            raise CohortAuditError(f"database identity differs from independent oracle: {key}")
        observed[key] = pair
    if set(observed) != set(models):
        raise CohortAuditError("database observation set differs from input prefix")
    return observed, objects


def check_prefix(previous: dict, current: dict, previous_objects: dict, current_objects: dict) -> None:
    if any(current.get(key) != value for key, value in previous.items()):
        raise CohortAuditError("prefix import changed or removed an existing exact observation")
    if any(current_objects.get(key) != value for key, value in previous_objects.items()):
        raise CohortAuditError("prefix import changed or removed an existing canonical object")


def write_snapshot(directory: Path, observations: dict, models: dict, objects: dict) -> list[Path]:
    directory.mkdir()
    rows = []
    for key, pair in sorted(observations.items()):
        model = models[key]
        rows.append(dict(zip(("sample", "caller", "original_transcript_id", "form_id", "splice_chain_id", "contig", "strand", "exons_json"), (*key, *pair, model.contig, model.strand, json.dumps(model.exons, separators=(",", ":"))))))
    fields = ["sample", "caller", "original_transcript_id", "form_id", "splice_chain_id", "contig", "strand", "exons_json"]
    write_tsv(directory / "exact-observations.tsv", fields, rows)
    write_tsv(directory / "canonical-objects.tsv", ["public_id", "canonical_json", "full_digest"], [objects[key] for key in sorted(objects)])
    for index, layer in enumerate(("form", "chain")):
        columns = sorted({pair[index] for pair in observations.values() if pair[index]})
        dataset_sets = {key[:2]: set() for key in observations}
        sample_sets = {key[0]: set() for key in observations}
        for key, pair in observations.items():
            if pair[index]:
                dataset_sets[key[:2]].add(pair[index])
                sample_sets[key[0]].add(pair[index])
        write_tsv(directory / f"sample-caller-by-{layer}.tsv", ["sample", "caller", *columns],
                  [{"sample": key[0], "caller": key[1], **{column: int(column in values) for column in columns}} for key, values in sorted(dataset_sets.items())])
        write_tsv(directory / f"sample-union-by-{layer}.tsv", ["sample", *columns],
                  [{"sample": key, **{column: int(column in values) for column in columns}} for key, values in sorted(sample_sets.items())])
    return sorted(directory.glob("*.tsv"))


def audit_catalog(path: Path, observations: dict) -> None:
    expected = Counter(pair[0] for pair in observations.values())
    actual = Counter()
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            actual[row["form_id"]] += int(row["observation_count"])
            if not any(pair == (row["form_id"], row["splice_chain_id"]) for pair in observations.values()):
                raise CohortAuditError("catalog emitted an unknown exact form/chain pair")
    if expected != actual:
        raise CohortAuditError("exported catalog observation counts differ from audited prefix")


class Commands:
    def __init__(self, output: Path, runtime: Path):
        self.directory = output / "commands"
        self.directory.mkdir()
        self.runtime = runtime
        self.records = []

    def run(self, label: str, *args, text: bool = False):
        command = [sys.executable, "-m", "txid", *map(str, args)]
        environment = dict(os.environ, PYTHONPATH=str(self.runtime / "src"))
        result = subprocess.run(command, cwd=self.runtime, env=environment, text=True, capture_output=True, check=False)
        prefix = self.directory / f"{len(self.records):02d}-{label}"
        prefix.with_suffix(".stdout.log").write_text(result.stdout)
        prefix.with_suffix(".stderr.log").write_text(result.stderr)
        record = {"argv": command, "cwd": str(self.runtime), "returncode": result.returncode,
                  "stdout": file_record(prefix.with_suffix(".stdout.log")), "stderr": file_record(prefix.with_suffix(".stderr.log"))}
        self.records.append(record)
        write_json(prefix.with_suffix(".json"), record)
        if result.returncode:
            raise CohortAuditError(f"command failed: {label}; see {prefix}.stderr.log")
        return result.stdout.strip() if text else json.loads(result.stdout)


def audit_cohort(manifest: dict, output: Path) -> dict:
    if output.exists():
        raise CohortAuditError(f"refusing to reuse output directory: {output}")
    runtime, reference, annotation = (Path(manifest[key]).resolve() for key in ("runtime", "reference", "annotation"))
    datasets = manifest["datasets"]
    keys = [(item["sample"], item["caller"]) for item in datasets]
    if len(keys) != 4 or len(set(keys)) != 4 or len({key[0] for key in keys}) != 2 or {key[1] for key in keys} != {"isoquant", "stringtie"}:
        raise CohortAuditError("expected exactly two samples by two callers")
    source_paths = [*sorted((runtime / "src/txid").glob("*.py")), runtime / "schemas/registry-v1.sql", runtime / "docs/spec/identity-v1.md"]
    if not source_paths or any(not path.is_file() for path in source_paths):
        raise CohortAuditError("missing frozen runtime source")
    sources = [file_record(path) for path in source_paths]
    input_records = {"reference": file_record(reference), "annotation": file_record(annotation)}
    context = None
    all_models, baseline = {}, {}
    for item in datasets:
        loaded = reference_context(Path(item["baseline_database"]))
        if context is None:
            context = loaded
        elif loaded != context:
            raise CohortAuditError("independently assigned inputs use different reference or annotation contexts")
        if loaded["fasta_checksum"].removeprefix("sha256:") != input_records["reference"]["sha256"]:
            raise CohortAuditError("baseline registry FASTA checksum differs from supplied FASTA")
        if loaded["annotations"] != [(manifest["annotation_name"], loaded["annotations"][0][1], "sha256:" + input_records["annotation"]["sha256"])]:
            raise CohortAuditError("baseline registry annotation context differs from selected annotation")
        lengths = {row[0]: row[1] for row in context["contigs"]}
        models = read_gtf_models(item["gtf"], contig_aliases=context["aliases"], contig_lengths=lengths)
        baseline.update(read_mapping(Path(item["mapping"]), item["sample"], item["caller"], models, context["fingerprint"]))
        all_models.update({(item["sample"], item["caller"], name): model for name, model in models.items()})
        input_records["/".join((item["sample"], item["caller"]))] = {key: file_record(Path(item[key])) for key in ("gtf", "mapping", "baseline_database")}
    reference_models = read_gtf_models(annotation, contig_aliases=context["aliases"], contig_lengths=lengths)
    output.mkdir(parents=True)
    commands = Commands(output, runtime)
    write_json(output / "input-provenance.json", {"manifest": manifest, "files": input_records, "sources": sources,
               "auditor": [file_record(Path(__file__)), file_record(REPOSITORY / "benchmarks/independent_identity.py")]})
    write_json(output / "reference-context.json", context)
    order0 = list(range(4))
    # Manifest order is prespecified sample-major, not filesystem/annotation order.
    if keys != sorted(keys):
        raise CohortAuditError("manifest datasets must use sorted sample-major/caller order")
    shuffled = order0.copy()
    random.Random(20261014).shuffle(shuffled)
    orders = {"sample-major": order0, "reverse": order0[::-1], "shuffled-20261014": shuffled}
    stages, final_hashes, final_states = [], {}, []
    try:
        version = commands.run("version", "--version", text=True)
        for order_name, order in orders.items():
            directory = output / order_name
            directory.mkdir()
            database = directory / "registry.sqlite"
            init = commands.run(order_name + "-init", "init", "--db", database, "--fasta", reference, "--assembly", "GRCh38-selected-full-reference", "--annotation", annotation, "--annotation-name", manifest["annotation_name"])
            if reference_context(database) != context or init["assembly_fingerprint"] != context["fingerprint"]:
                raise CohortAuditError("fresh cohort context differs from independently initialized baselines")
            accumulated, previous, previous_objects = {}, {}, expected_objects(reference_models.values(), context["fingerprint"])
            for step, index in enumerate(order, 1):
                item = datasets[index]
                label = f"{step:02d}-{item['sample']}-{item['caller']}"
                prefix = directory / label
                mapping = directory / (label + ".mapping.tsv")
                result = commands.run(order_name + "-" + label + "-add", "add", "--db", database, "--input", item["gtf"], "--sample", item["sample"], "--tool", item["caller"], "--annotation-name", manifest["annotation_name"], "--output-gtf", directory / (label + ".txid.gtf"), "--mapping", mapping)
                if not result["created"]:
                    raise CohortAuditError("fresh cohort unexpectedly reused an import")
                selected = {key: model for key, model in all_models.items() if key[:2] == (item["sample"], item["caller"])}
                accumulated.update(selected)
                current_mapping = read_mapping(mapping, item["sample"], item["caller"], {key[2]: model for key, model in selected.items()}, context["fingerprint"])
                if current_mapping != {key: baseline[key] for key in selected}:
                    raise CohortAuditError("cohort assignments differ from independent first-import mappings")
                observations, objects = audit_database(database, accumulated, reference_models, context["fingerprint"])
                check_prefix(previous, observations, previous_objects, objects)
                if reference_context(database) != context:
                    raise CohortAuditError("incremental import changed reference or annotation context")
                validation = commands.run(order_name + "-" + label + "-validate", "validate", "--db", database)
                if not validation["valid"]:
                    raise CohortAuditError("TxID validate rejected cohort prefix")
                catalog = directory / (label + ".catalog.tsv")
                commands.run(order_name + "-" + label + "-export", "export", "--db", database, "--catalog", catalog)
                audit_catalog(catalog, observations)
                snapshot_paths = write_snapshot(prefix, observations, accumulated, objects)
                stages.append({"order": order_name, "step": step, "sample": item["sample"], "caller": item["caller"], "observations": len(observations), "existing_observations_rechecked": len(previous), "structural_objects": len(objects), "existing_objects_rechecked": len(previous_objects), "existing_identity_changes_or_disappearances": 0, "canonical_or_full_digest_mismatches": 0, "valid": True, "snapshots": [file_record(path) for path in snapshot_paths]})
                previous, previous_objects = observations, objects
            final_hashes[order_name] = {path.name: sha256_file(path) for path in snapshot_paths}
            final_states.append((observations, objects))
        if any(state != final_states[0] for state in final_states[1:]) or any(hashes != next(iter(final_hashes.values())) for hashes in final_hashes.values()):
            raise CohortAuditError("final exact outputs differ across import orders")
        if any(file_record(Path(record["path"])) != record for record in sources):
            raise CohortAuditError("frozen runtime changed during audit")
        summary = {"schema": "txid.cross-sample-cohort-audit.v1", "valid": True, "software_version": version, "python_version": sys.version.split()[0], "scope": "Four fixed caller outputs from two samples; exact identities, canonical objects and sample presence only. GL1/FC1 and database byte identity excluded.", "assembly_fingerprint": context["fingerprint"], "orders": {name: [keys[i] for i in order] for name, order in orders.items()}, "prefixes_checked": len(stages), "final_observations": len(observations), "final_distinct_forms": len({pair[0] for pair in observations.values()}), "final_distinct_chains": len({pair[1] for pair in observations.values() if pair[1]}), "final_structural_objects_including_reference": len(objects), "independent_baseline_observations_checked": len(baseline), "stage_audits": stages, "final_output_sha256": final_hashes, "final_outputs_byte_identical": True, "existing_identity_changes_or_disappearances": 0, "canonical_or_full_digest_mismatches": 0, "command_count": len(commands.records)}
        write_json(output / "commands.json", commands.records)
        write_json(output / "summary.json", summary)
        return summary
    except Exception as error:
        write_json(output / "failure.json", {"valid": False, "error": str(error), "error_type": type(error).__name__, "completed_commands": len(commands.records), "completed_prefixes": len(stages)})
        raise


def recount_gtf(path: Path) -> dict:
    """Small second GTF reader for metric recounts; no shared scorer/parser calls.

    Transcript/exon attributes are collected, exon coordinates alone determine
    structure. This deliberately narrow parser is checked against all observed
    records, not offered as a general-purpose replacement for a GTF parser.
    """
    records = {}
    token = re.compile(r'\s*([^\s;]+)\s+"((?:\\.|[^"\\])*)"\s*;')
    with path.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise CohortAuditError(f"recount GTF columns: {path}:{number}")
            if fields[2] not in ("exon", "transcript"):
                continue
            attrs, end = {}, 0
            for match in token.finditer(fields[8]):
                if fields[8][end:match.start()].strip():
                    raise CohortAuditError("unsupported recount attribute syntax")
                value = re.sub(r'\\(.)', lambda item: "\n" if item[1] == "n" else item[1], match[2])
                attrs.setdefault(match[1], set()).add(value)
                end = match.end()
            if fields[8][end:].strip() or len(attrs.get("transcript_id", [])) != 1:
                raise CohortAuditError("recount GTF requires one transcript_id")
            name = next(iter(attrs["transcript_id"]))
            item = records.setdefault(name, {"contig": fields[0], "strand": fields[6], "exons": [], "attributes": {}})
            if (item["contig"], item["strand"]) != (fields[0], fields[6]):
                raise CohortAuditError("recount transcript mixes contig or strand")
            if fields[2] == "exon":
                item["exons"].append((int(fields[3]), int(fields[4])))
            for key, values in attrs.items():
                item["attributes"].setdefault(key, set()).update(values)
    for item in records.values():
        exons = tuple(sorted(item.pop("exons")))
        if not exons or len(set(exons)) != len(exons):
            raise CohortAuditError("recount GTF missing or duplicate exons")
        item["form"] = item["contig"], item["strand"], exons
        introns = tuple((a[1] + 1, b[0] - 1) for a, b in zip(exons, exons[1:]))
        item["chain"] = (item["contig"], item["strand"], introns if item["strand"] == "+" else introns[::-1]) if introns else None
    return records


def recount_metrics(manifest_path: Path, metrics: Path, report_path: Path) -> dict:
    """Independently recount all matrices/pair metrics from GTF and checked IDs."""
    manifest_path = manifest_path.resolve()
    manifest = json.loads(manifest_path.read_text())
    def checked(record):
        path = (manifest_path.parent / record["path"]).resolve()
        if sha256_file(path) != record["sha256"]:
            raise CohortAuditError("recount input checksum mismatch")
        return path
    compact = lambda value: json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    reference = recount_gtf(checked(manifest["annotation"]))
    records = []
    for item in manifest["inputs"]:
        models = recount_gtf(checked(item["gtf"]))
        with checked(item["mapping"]).open(newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        mapping = {row["original_transcript_id"]: row for row in rows}
        if len(mapping) != len(rows) or set(mapping) != set(models):
            raise CohortAuditError("recount mapping multiplicity mismatch")
        for name, model in models.items():
            aliases = set().union(*(model["attributes"].get(key, set()) for key in ("transcript_id", "reference_id", "ref_transcript_id", "reference_transcript_id"))) & set(reference)
            records.append({"sample": item["sample"], "caller": item["caller"], "name": name,
                            "form": model["form"], "chain": model["chain"], "aliases": aliases,
                            "form_id": mapping[name]["txid_form"], "chain_id": mapping[name]["txid_sc"]})
    samples = sorted({item["sample"] for item in manifest["inputs"]})
    groups = sorted({(item["sample"], item["caller"]) for item in manifest["inputs"]})
    if len(samples) != 2 or len(groups) != 4:
        raise CohortAuditError("recount expects two samples by two callers")
    source = json.loads((metrics / "summary.json").read_text())
    failures, checks = [], 0
    def compare(name, observed, expected):
        nonlocal checks
        checks += 1
        if observed != expected:
            failures.append({"check": name, "observed": observed, "expected": expected})
    def key(row, policy, layer):
        if policy == "coordinate":
            return row[layer]
        if policy == "txid":
            return row[layer + "_id"]
        if policy == "raw_name":
            return row["name"]
        provenance = row["sample"], row["caller"], row["name"]
        if policy == "qualified_name":
            return provenance
        if policy == "reference_alias_set":
            return ("aliases", tuple(sorted(row["aliases"]))) if row["aliases"] else ("unaliased", provenance)
        raise CohortAuditError("unknown recount policy")
    def matrix(selected, row_labels, row_func, policy, layer, path, metadata=None):
        values = {row: set() for row in row_labels}
        for record in selected:
            values[row_func(record)].add(key(record, policy, layer))
        columns = set().union(*values.values())
        labels = {column: column if policy == "txid" else compact(column) for column in columns}
        with path.open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            actual_fields, actual_rows = reader.fieldnames, list(reader)
        identifiers = ["sample", "caller"] if isinstance(row_labels[0], tuple) else ["sample"]
        compare(str(path.name) + ":columns", set(actual_fields), {*identifiers, *labels.values()})
        expected_rows = {}
        for row, present in values.items():
            identity = row if isinstance(row, tuple) else (row,)
            expected_rows[identity] = {labels[column]: str(int(column in present)) for column in columns}
        observed_rows = {tuple(row[field] for field in identifiers): {field: value for field, value in row.items() if field not in identifiers} for row in actual_rows}
        compare(path.name + ":rows", len(actual_rows), len(expected_rows))
        compare(path.name + ":cells", observed_rows, expected_rows)
        if metadata is not None:
            occupied = sum(len(value) for value in values.values())
            expected_metric = {"rows": len(row_labels), "columns": len(columns), "occupied_cells": occupied,
                               "shared_columns": len(set.intersection(*values.values())),
                               "sparsity": 1 - occupied / (len(row_labels) * len(columns)) if columns else None}
            for name, value in expected_metric.items():
                compare(path.name + ":" + name, metadata[name], value)
    for group in ("isoquant", "stringtie", "union_of_callers"):
        for layer in ("form", "chain"):
            selected = [row for row in records if (group == "union_of_callers" or row["caller"] == group) and row[layer] is not None]
            sides = [[row for row in selected if row["sample"] == sample] for sample in samples]
            by_coordinate = []
            for side in sides:
                index = {}
                for row in side:
                    index.setdefault(row[layer], []).append(row)
                by_coordinate.append(index)
            common = by_coordinate[0].keys() & by_coordinate[1].keys()
            known = {row[layer] for row in reference.values() if row[layer] is not None}
            absent = common - known
            no_alias = sum(not (set().union(*(row["aliases"] for row in by_coordinate[0][value])) & set().union(*(row["aliases"] for row in by_coordinate[1][value]))) for value in absent)
            expected_group = dict(left_observations=len(sides[0]), right_observations=len(sides[1]), left_distinct=len(by_coordinate[0]), right_distinct=len(by_coordinate[1]), shared_distinct=len(common), union_distinct=len(by_coordinate[0].keys() | by_coordinate[1].keys()), shared_reference_absent=len(absent), shared_reference_absent_no_common_alias=no_alias)
            summary = next(row for row in source["groups"] if (row["grouping"], row["layer"]) == (group, layer))
            for field, expected in expected_group.items():
                compare(group + "." + layer + "." + field, summary[field], expected)
            policies = ("raw_name", "qualified_name", "reference_alias_set", "coordinate", "txid", "any_reference_alias") if layer == "form" else ("coordinate", "txid")
            for policy in policies:
                truth = sum(len(left) * len(by_coordinate[1].get(value, [])) for value, left in by_coordinate[0].items())
                if policy == "any_reference_alias":
                    predicted = correct = 0
                    for left in sides[0]:
                        for right in sides[1]:
                            if left["aliases"] & right["aliases"]:
                                predicted += 1
                                correct += left[layer] == right[layer]
                else:
                    frequencies = [Counter(key(row, policy, layer) for row in side) for side in sides]
                    joints = [Counter((key(row, policy, layer), row[layer]) for row in side) for side in sides]
                    predicted = sum(count * frequencies[1][value] for value, count in frequencies[0].items())
                    correct = sum(count * joints[1][value] for value, count in joints[0].items())
                expected_pair = dict(equal_coordinate_pairs=truth, joined_pairs=predicted, correctly_joined_pairs=correct,
                    false_merge_pairs=predicted-correct, false_split_pairs=truth-correct, false_merge_denominator=predicted,
                    false_split_denominator=truth, false_merge_rate=(predicted-correct)/predicted if predicted else None,
                    false_split_rate=(truth-correct)/truth if truth else None)
                actual_pair = next(row for row in source["pair_metrics"] if (row["grouping"],row["layer"],row["policy"]) == (group,layer,policy))
                for field, expected in expected_pair.items():
                    compare(group + "." + layer + "." + policy + "." + field, actual_pair[field], expected)
                if policy != "any_reference_alias":
                    actual_matrix = next(row for row in source["matrix_metrics"] if (row["grouping"],row["layer"],row["policy"]) == (group,layer,policy))
                    matrix(selected, samples, lambda row: row["sample"], policy, layer, metrics / f"{group}.{layer}.{policy}.matrix.tsv", actual_matrix)
    for layer in ("form", "chain"):
        matrix([row for row in records if row[layer] is not None], groups, lambda row: (row["sample"], row["caller"]), "txid", layer, metrics / f"sample-caller.{layer}.txid.matrix.tsv")
    report = dict(schema="txid.independent-cross-sample-recount.v1", valid=not failures, observations=len(records), checks=checks,
                  mismatches=len(failures), failures=failures, parser="Separately written GTF attribute/exon reader in audit_cross_sample_registry.py; no main scorer or TxID imports.",
                  scope="All summary structural counts, pair metrics and every matrix cell independently recounted. Coordinate truth computed from raw GTF; production IDs read from checked first-import mappings.",
                  manifest=file_record(manifest_path), metrics_summary=file_record(metrics / "summary.json"), auditor=file_record(Path(__file__)))
    write_json(report_path, report)
    if failures:
        raise CohortAuditError(f"independent metric recount found {len(failures)} differences; see {report_path}")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--recount-metrics", type=Path, help="recount compact metrics instead of running registries; --output is a new JSON report")
    args = parser.parse_args()
    try:
        if args.recount_metrics:
            summary = recount_metrics(args.manifest, args.recount_metrics, args.output)
            print(json.dumps({key: summary[key] for key in ("valid", "observations", "checks", "mismatches")}, sort_keys=True))
            return 0
        summary = audit_cohort(json.loads(args.manifest.read_text()), args.output.resolve())
        print(json.dumps({key: summary[key] for key in ("valid", "prefixes_checked", "final_observations", "final_distinct_forms", "final_distinct_chains", "final_outputs_byte_identical")}, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error) as error:
        print(f"cohort-audit: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
