#!/usr/bin/env python3
"""Run the locked annotation-release case with an explicitly supplied TxID source.

The harness and its coordinate/identity oracle never import production TxID.
Production commands run in subprocesses with an isolated, recorded source path.
Existing input files and result directories are never overwritten.
"""

from __future__ import annotations

import argparse
from contextlib import closing
import csv
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import time
from typing import Iterable, Mapping

REPOSITORY = Path(__file__).resolve().parents[1]
if str(REPOSITORY) not in sys.path:
    sys.path.insert(0, str(REPOSITORY))

from benchmarks.annotation_release_metrics import evaluate_release_models, stable_accession
from benchmarks.independent_identity import IndependentTranscript, read_gtf_models, sha256_file


class EvaluationError(ValueError):
    """The retained evidence does not satisfy the locked experiment contract."""


def _json(path: Path, value: object) -> None:
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(value, handle, indent=2, sort_keys=True, ensure_ascii=False)
        handle.write("\n")


def _tsv(path: Path, columns: list[str], rows: Iterable[Mapping[str, object]]) -> None:
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _file(path: Path, role: str) -> dict[str, object]:
    return {"role": role, "path": str(path.resolve()), "bytes": path.stat().st_size,
            "sha256": sha256_file(path)}


def _check_import_environment(record: Mapping[str, object], source: Path) -> None:
    if record.get("software_version") != "0.1.3":
        raise EvaluationError("the supplied TxID source must report version 0.1.3")
    modules = record.get("module_paths", {})
    if not isinstance(modules, dict) or not {"txid", "txid.cli", "txid.parser", "txid.registry"}.issubset(modules):
        raise EvaluationError("incomplete production module-path evidence")
    expected = (source / "src/txid").resolve()
    for name, path in modules.items():
        if not Path(str(path)).resolve().is_relative_to(expected):
            raise EvaluationError(f"production module escaped the supplied source: {name}")


class _Commands:
    def __init__(self, output: Path, source: Path):
        self.directory = output / "commands"
        self.directory.mkdir()
        self.source = source
        self.environment = dict(os.environ)
        self.environment.update(PYTHONPATH=str(source / "src"), PYTHONNOUSERSITE="1",
                                PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0")
        self.records: list[dict[str, object]] = []

    def execute(self, name: str, argv: list[str], *, raw: bool = False):
        started = time.time()
        result = subprocess.run(argv, cwd=self.source, env=self.environment, text=True,
                                encoding="utf-8", capture_output=True, check=False)
        prefix = self.directory / f"{len(self.records):02d}-{name}"
        stdout, stderr = prefix.with_suffix(".stdout.log"), prefix.with_suffix(".stderr.log")
        with stdout.open("x", encoding="utf-8") as handle:
            handle.write(result.stdout)
        with stderr.open("x", encoding="utf-8") as handle:
            handle.write(result.stderr)
        record = {"argv": argv, "cwd": str(self.source), "returncode": result.returncode,
                  "started_unix": started, "elapsed_seconds": time.time() - started,
                  "environment": {key: self.environment[key] for key in
                                  ("PYTHONPATH", "PYTHONNOUSERSITE", "PYTHONDONTWRITEBYTECODE", "PYTHONHASHSEED")},
                  "stdout": _file(stdout, "stdout"), "stderr": _file(stderr, "stderr")}
        self.records.append(record)
        _json(prefix.with_suffix(".json"), record)
        if result.returncode:
            raise EvaluationError(f"TxID command {name} failed; inspect {stderr}")
        return result.stdout.strip() if raw else json.loads(result.stdout)

    def run(self, name: str, *arguments: object, raw: bool = False):
        return self.execute(name, [sys.executable, "-m", "txid", *map(str, arguments)], raw=raw)

    def inspect_environment(self):
        program = (
            "import json,sys,sqlite3,txid,txid.cli; "
            "print(json.dumps({'software_version':txid.__version__,"
            "'python_version':sys.version,'python_executable':sys.executable,"
            "'sqlite_version':sqlite3.sqlite_version,'module_paths':"
            "{name:module.__file__ for name,module in sys.modules.items() "
            "if (name=='txid' or name.startswith('txid.')) and getattr(module,'__file__',None)}}))"
        )
        return self.execute("import-environment", [sys.executable, "-c", program])


def _connect(database: Path) -> sqlite3.Connection:
    connection = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    connection.row_factory = sqlite3.Row
    return connection


def _reference_context(database: Path):
    with closing(_connect(database)) as connection:
        contexts = connection.execute("SELECT fingerprint,fasta_checksum FROM reference_context").fetchall()
        if len(contexts) != 1:
            raise EvaluationError("expected exactly one reference sequence collection")
        contigs = [tuple(row) for row in connection.execute(
            "SELECT name,length,sequence_digest FROM contig ORDER BY name")]
        aliases = dict(connection.execute("SELECT alias,primary_name FROM contig_alias"))
    return {"fingerprint": contexts[0]["fingerprint"], "fasta_checksum": contexts[0]["fasta_checksum"],
            "contigs": contigs, "aliases": aliases}


def _identities(models: Mapping[str, IndependentTranscript], fingerprint: str):
    return {name: model.identity(fingerprint) for name, model in models.items()}


def _check_mapping(path: Path, label: str, models, identities):
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    result = {}
    for row in rows:
        name = row["original_transcript_id"]
        if name not in models or name in result:
            raise EvaluationError(f"duplicate or unexpected mapping observation: {label}/{name}")
        identity = identities[name]
        chain = identity["splice_chain"]
        if (row["sample"] != label or row["tool"] != "GENCODE" or row["annotation_name"] != label
                or row["original_gene_id"] != (models[name].gene_id or "")
                or row["txid_form"] != identity["form"]["public_id"]
                or row["txid_sc"] != (chain["public_id"] if chain else "")):
            raise EvaluationError(f"mapping identity or provenance mismatch: {label}/{name}")
        result[name] = row
    if set(result) != set(models):
        raise EvaluationError(f"mapping omitted observations from {label}")
    return result


def _audit_database(database: Path, included: list[str], models, identities, input_records):
    expected = {(label, name): model for label in included for name, model in models[label].items()}
    objects = {}
    for label, name in expected:
        for identity in identities[label][name].values():
            if identity is not None:
                if objects.setdefault(identity["public_id"], identity) != identity:
                    raise EvaluationError("independent public-digest collision")
    with closing(_connect(database)) as connection:
        integrity = [row[0] for row in connection.execute("PRAGMA integrity_check")]
        foreign_keys = list(connection.execute("PRAGMA foreign_key_check"))
        if integrity != ["ok"] or foreign_keys:
            raise EvaluationError("registry SQLite integrity or foreign-key audit failed")
        stored = {row["public_id"]: dict(row) for row in connection.execute(
            "SELECT public_id,canonical_json,full_digest FROM structural_object")}
        contexts = {row["name"]: dict(row) for row in connection.execute(
            "SELECT name,fingerprint,input_checksum FROM annotation_context")}
        observed_rows = connection.execute(
            "SELECT m.sample AS release,m.upstream_tool,m.software_version,m.input_checksum,"
            "a.name AS annotation,o.original_transcript_id AS transcript_id,o.original_gene_id AS gene_id,"
            "o.contig,o.strand,o.exons_json,o.form_id,o.splice_chain_id FROM observation o "
            "JOIN import_manifest m ON m.id=o.import_id JOIN annotation_context a ON a.id=m.annotation_id"
        ).fetchall()
        reference_rows = connection.execute(
            "SELECT a.name AS release,r.reference_transcript_id AS transcript_id,r.reference_gene_id AS gene_id,"
            "r.contig,r.strand,r.exons_json,r.form_id,r.splice_chain_id FROM reference_transcript r "
            "JOIN annotation_context a ON a.id=r.annotation_id"
        ).fetchall()
        import_count = connection.execute("SELECT COUNT(*) FROM import_manifest").fetchone()[0]
    if stored != objects:
        raise EvaluationError("stored public IDs, canonical JSON or full digests differ from the independent oracle")
    if set(contexts) != set(included) or import_count != len(included):
        raise EvaluationError("unexpected annotation context or import count")
    for label in included:
        if contexts[label]["input_checksum"].removeprefix("sha256:") != input_records[label]["sha256"]:
            raise EvaluationError(f"annotation context input checksum differs for {label}")
    observations = {}
    for kind, rows in (("observation", observed_rows), ("reference", reference_rows)):
        checked = {}
        for row in rows:
            key = row["release"], row["transcript_id"]
            if key not in expected or key in checked:
                raise EvaluationError(f"unexpected or duplicate {kind}: {key}")
            model = expected[key]
            identity = identities[key[0]][key[1]]
            chain = identity["splice_chain"]
            pair = identity["form"]["public_id"], chain["public_id"] if chain else ""
            observed_pair = row["form_id"], row["splice_chain_id"] or ""
            if (observed_pair != pair or row["gene_id"] != model.gene_id or row["contig"] != model.contig
                    or row["strand"] != model.strand
                    or tuple(tuple(exon) for exon in json.loads(row["exons_json"])) != model.exons):
                raise EvaluationError(f"independent coordinate/identity/provenance mismatch in {kind}: {key}")
            if kind == "observation" and (row["upstream_tool"] != "GENCODE"
                    or row["software_version"] != "0.1.3" or row["annotation"] != key[0]
                    or row["input_checksum"].removeprefix("sha256:") != input_records[key[0]]["sha256"]):
                raise EvaluationError(f"wrong import software, source or annotation context: {key}")
            checked[key] = observed_pair
        if set(checked) != set(expected):
            raise EvaluationError(f"incomplete {kind} model coverage")
        if kind == "observation":
            observations = checked
    audit = {"observations_checked": len(observations), "reference_models_checked": len(reference_rows),
             "structural_objects_checked": len(stored), "annotation_contexts": contexts,
             "sqlite_integrity": integrity, "foreign_key_violations": 0,
             "canonical_or_full_digest_mismatches": 0, "observation_coordinate_or_identity_mismatches": 0}
    return audit, observations, stored


def evaluate_case(left: Path, right: Path, reference: Path, txid_source: Path, output: Path,
                  protocol: Path, *, left_label: str = "GENCODE-v29", right_label: str = "GENCODE-v49",
                  evidence_kind: str = "real-reference-annotation-case") -> dict[str, object]:
    left, right, reference, txid_source, output, protocol = (
        Path(path).resolve() for path in (left, right, reference, txid_source, output, protocol))
    if output.exists():
        raise EvaluationError(f"refusing to reuse an evaluation directory: {output}")
    if left_label == right_label or any(not label or any(char in label for char in "\t\n\r")
                                      for label in (left_label, right_label)):
        raise EvaluationError("release labels must be distinct nonempty single-line values")
    if evidence_kind not in ("real-reference-annotation-case", "synthetic-fixture"):
        raise EvaluationError("unknown evidence kind")
    input_paths = {left_label: left, right_label: right}
    labels = (left_label, right_label)
    for path in (left, right, reference, protocol, txid_source / "src/txid/__init__.py",
                 txid_source / "schemas/registry-v1.sql"):
        if not path.is_file():
            raise EvaluationError(f"required input/source file is absent: {path}")
        if path.is_relative_to(output):
            raise EvaluationError("output directory must not contain a source input")
    input_records = {label: _file(path, "annotation_" + label) for label, path in input_paths.items()}
    reference_record = _file(reference, "reference_fasta")
    protocol_record = _file(protocol, "locked_protocol")
    sources = [_file(path, "evaluation_source") for path in
               (Path(__file__), REPOSITORY / "benchmarks/annotation_release_metrics.py",
                REPOSITORY / "benchmarks/independent_identity.py")]
    frozen_sources = [_file(path, "supplied_txid_source") for path in
                      sorted((txid_source / "src/txid").rglob("*.py"))]
    frozen_sources += [_file(path, "supplied_txid_schema") for path in
                       sorted((txid_source / "schemas").rglob("*.sql"))]
    if (txid_source / "pyproject.toml").is_file():
        frozen_sources.append(_file(txid_source / "pyproject.toml", "supplied_txid_package_metadata"))
    output.mkdir(parents=True, exist_ok=False)
    commands = _Commands(output, txid_source)
    provenance = {"inputs": [reference_record, *input_records.values()], "protocol": protocol_record,
                  "evaluation_sources": sources, "txid_sources": frozen_sources,
                  "txid_source_directory": str(txid_source), "evidence_kind": evidence_kind}
    _json(output / "input-provenance.json", provenance)
    try:
        environment = commands.inspect_environment()
        _check_import_environment(environment, txid_source)
        _json(output / "import-environment.json", environment)
        if commands.run("version", "--version", raw=True) != "txid 0.1.3":
            raise EvaluationError("CLI version differs from the frozen import environment")
        context = None
        models, identities, initial_mappings = {}, {}, {}
        audits, final_states = [], []
        for order_name, order in (("left-first", labels), ("right-first", labels[::-1])):
            directory = output / order_name
            directory.mkdir()
            database = directory / "registry.sqlite"
            init = commands.run(order_name + "-init", "init", "--db", database, "--fasta", reference,
                                "--assembly", "GRCh38-selected-full-reference", "--annotation", input_paths[order[0]],
                                "--annotation-name", order[0])
            loaded = _reference_context(database)
            if loaded["fasta_checksum"].removeprefix("sha256:") != reference_record["sha256"]:
                raise EvaluationError("registered reference checksum differs from the supplied FASTA")
            if context is None:
                context = loaded
                lengths = {name: length for name, length, digest in context["contigs"]}
                models = {label: read_gtf_models(path, contig_lengths=lengths, contig_aliases=context["aliases"])
                          for label, path in input_paths.items()}
                identities = {label: _identities(group, context["fingerprint"]) for label, group in models.items()}
            elif loaded != context:
                raise EvaluationError("independent registries have different reference collections")
            if init["assembly_fingerprint"] != context["fingerprint"]:
                raise EvaluationError("CLI and stored reference fingerprints differ")
            previous_observations, previous_objects = {}, {}
            for step, label in enumerate(order, 1):
                if step == 2:
                    commands.run(order_name + "-annotation-add", "annotation-add", "--db", database,
                                 "--annotation", input_paths[label], "--annotation-name", label)
                prefix = directory / f"{step:02d}"
                mapping = prefix.with_suffix(".mapping.tsv")
                imported = commands.run(order_name + f"-{step}-add", "add", "--db", database,
                    "--input", input_paths[label], "--sample", label, "--tool", "GENCODE",
                    "--annotation-name", label, "--output-gtf", prefix.with_suffix(".txid.gtf"), "--mapping", mapping)
                if imported.get("created") is not True or imported.get("transcripts") != len(models[label]):
                    raise EvaluationError("fresh import reused prior state or changed the observation count")
                assigned = _check_mapping(mapping, label, models[label], identities[label])
                if step == 1:
                    initial_mappings[label] = assigned
                audit, observations, objects = _audit_database(
                    database, list(order[:step]), models, identities, input_records)
                validation = commands.run(order_name + f"-{step}-validate", "validate", "--db", database)
                if validation.get("valid") is not True:
                    raise EvaluationError("TxID validation failed")
                changes = sum(observations.get(key) != pair for key, pair in previous_observations.items())
                changed_objects = sum(objects.get(key) != obj for key, obj in previous_objects.items())
                if changes or changed_objects:
                    raise EvaluationError("incremental import changed an existing exact object or form-to-chain association")
                catalogs = [prefix.with_suffix(suffix) for suffix in (".catalog.tsv", ".repeat.catalog.tsv")]
                for repeat, catalog in enumerate(catalogs):
                    commands.run(order_name + f"-{step}-export-{repeat}", "export", "--db", database, "--catalog", catalog)
                if catalogs[0].read_bytes() != catalogs[1].read_bytes():
                    raise EvaluationError("repeated catalog exports differ byte for byte")
                audit.update(registry=order_name, step=step, imported_release=label,
                             mapping_observations_checked=len(assigned), existing_exact_observation_changes=changes,
                             existing_canonical_or_digest_changes=changed_objects,
                             deterministic_catalog_export=True, catalog_sha256=sha256_file(catalogs[0]))
                audits.append(audit)
                previous_observations, previous_objects = observations, objects
            final_states.append((observations, objects))
        if final_states[0] != final_states[1]:
            raise EvaluationError("opposite import orders changed exact observations or structural objects")
        form_ids = {label: {name: row["txid_form"] for name, row in rows.items()}
                    for label, rows in initial_mappings.items()}
        scored = evaluate_release_models(models[left_label], models[right_label],
                                         form_ids[left_label], form_ids[right_label])
        for method in ("coordinates", "txid"):
            for stratum in scored["methods"][method].values():
                if stratum["false_merge_pairs"] or stratum["false_split_pairs"]:
                    raise EvaluationError(f"{method} does not reproduce direct structural equality")
        evidence = []
        for label in labels:
            for name, model in sorted(models[label].items()):
                identity = identities[label][name]
                form, chain = identity["form"], identity["splice_chain"]
                evidence.append({"release": label, "original_transcript_id": name, "stable_transcript_id": stable_accession(name),
                    "original_gene_id": model.gene_id or "", "contig": model.contig, "strand": model.strand,
                    "exons": json.dumps(model.exons, separators=(",", ":")), "form_id": form["public_id"],
                    "splice_chain_id": chain["public_id"] if chain else "", "form_full_digest": form["full_digest"],
                    "form_canonical_json": form["canonical_json"], "splice_full_digest": chain["full_digest"] if chain else "",
                    "splice_canonical_json": chain["canonical_json"] if chain else "", "initial_mapping_matches_oracle": True,
                    "both_final_registries_match_oracle": True})
        _tsv(output / "per-observation-evidence.tsv", list(evidence[0]), evidence)
        pair_columns = ["left_id", "right_id", "left_form_id", "right_form_id", "same_coordinates", "same_full_id",
                        "same_stable_id", "same_txid", "stratum", "category"]
        _tsv(output / "all-relevant-pairs.tsv", pair_columns, scored["pairs"])
        matrix_metrics = {}
        for method, matrix in scored["matrices"].items():
            columns = matrix["columns"]
            rows = [{"release": {"left": left_label, "right": right_label}[row["release"]],
                     **dict(zip(columns, row["values"]))} for row in matrix["rows"]]
            _tsv(output / f"release-by-{method}.tsv", ["release", *columns], rows)
            matrix_metrics[method] = {key: value for key, value in matrix.items() if key not in ("columns", "rows")}
        metrics = [{"method": method, "stratum": stratum, "metric": name,
                    "value": "NA" if value is None else value,
                    "unit": "fraction" if name.endswith("rate") else "cross-release record pairs"}
                   for method, strata in scored["methods"].items() for stratum, values in strata.items()
                   for name, value in values.items()]
        _tsv(output / "metric.tsv", ["method", "stratum", "metric", "value", "unit"], metrics)
        examples = {}
        for pair in sorted(scored["pairs"], key=lambda row: (row["left_id"], row["right_id"])):
            examples.setdefault(pair["category"], pair)
            if pair["same_full_id"] and not pair["same_coordinates"]:
                examples.setdefault("same_full_id_different_structure", pair)
            if pair["same_stable_id"] and not pair["same_coordinates"]:
                examples.setdefault("same_stable_id_different_structure", pair)
        _json(output / "examples.json", {"selection": "lexicographically first left/right ID pair per category", "pairs": examples})
        _json(output / "commands.json", commands.records)
        # Recheck exact inputs and both code sets before declaring a successful run.
        for record in [reference_record, *input_records.values(), protocol_record, *sources, *frozen_sources]:
            if sha256_file(record["path"]) != record["sha256"]:
                raise EvaluationError(f"input or source changed during execution: {record['path']}")
        summary = {"schema": "txid.annotation-release-case.v1", "evidence_kind": evidence_kind, "valid": True,
            "software_version": "0.1.3", "txid_source_directory": str(txid_source), "import_environment": environment,
            "source_labels": {"left": left_label, "right": right_label}, "assembly_fingerprint": context["fingerprint"],
            "reference_scope": "Full supplied FASTA sequence collection; fingerprint read from both validated registries, not independently recalculated by the oracle.",
            "scope": "Complete-form equality on supplied reference annotations; coordinates independently parsed. No gene assignment, CDS, sequence, expression or biological accuracy claim.",
            "independent_initial_registries": 2, "import_orders": [list(labels), list(labels[::-1])],
            "observations": scored["observations"], "methods": scored["methods"], "name_change_counts": scored["name_change_counts"],
            "matrices": matrix_metrics, "relevant_pairs": len(scored["pairs"]), "stage_audits": audits,
            "reverse_order_exact_observation_changes": 0, "reverse_order_canonical_or_digest_changes": 0,
            "input_and_source_checksums_unchanged": True, "protocol": protocol_record,
            "inputs": [reference_record, *input_records.values()]}
        summary["artifacts"] = [_file(path, "evidence_artifact") for path in sorted(output.rglob("*"))
                                if path.is_file() and not any(part.startswith("registry.sqlite") for part in path.parts)]
        _json(output / "summary.json", summary)
        return summary
    except Exception as error:
        _json(output / "failure.json", {"valid": False, "error_type": type(error).__name__, "error": str(error),
              "completed_commands": len(commands.records), "note": "Partial artifacts retained; this is not a successful evaluation."})
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("left", "right", "reference", "txid-source", "output", "protocol"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--left-label", default="GENCODE-v29")
    parser.add_argument("--right-label", default="GENCODE-v49")
    parser.add_argument("--evidence-kind", choices=("real-reference-annotation-case", "synthetic-fixture"),
                        default="real-reference-annotation-case")
    args = parser.parse_args(argv)
    try:
        result = evaluate_case(args.left, args.right, args.reference, args.txid_source, args.output, args.protocol,
                               left_label=args.left_label, right_label=args.right_label, evidence_kind=args.evidence_kind)
        print(json.dumps({key: result[key] for key in ("valid", "evidence_kind", "observations", "name_change_counts", "matrices")}, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error) as error:
        print(f"annotation-release-case: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
