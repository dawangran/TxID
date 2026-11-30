#!/usr/bin/env python3
"""Score a locked reference-mask experiment from retained caller/TxID outputs.

Truth is exact coordinate equality from the separate GTF reader, never an
annotation name or a TxID. Reference absence is annotation-relative and does not
establish biological novelty. This program runs no callers and mutates no inputs.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from collections.abc import Iterable, Mapping
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys
from typing import Hashable

REPOSITORY = Path(__file__).resolve().parents[1]
if str(REPOSITORY) not in sys.path:
    sys.path.insert(0, str(REPOSITORY))

from benchmarks.independent_identity import (
    IndependentTranscript, _attributes, _exon_intervals, read_gtf_models, sha256_file,
)

CALLERS = ("isoquant", "stringtie")
CONDITIONS = ("unmasked", "masked")
ALIAS_ATTRIBUTES = ("transcript_id", "reference_id", "ref_transcript_id", "reference_transcript_id")
MASK_SALT = b"txid-reference-mask-v1:20261013\n"
Coordinate = tuple[str, str, tuple[tuple[int, int], ...]]
Pair = tuple[str, str]
OBSERVATION_COLUMNS = [
    "caller", "original_transcript_id", "original_gene_id", "family", "contig", "strand", "exons_json",
    "form_id", "splice_chain_id", "condition_reference_status", "condition_reference_transcript_ids_json",
    "full_reference_transcript_ids_json", "held_out_transcript_ids_json", "in_full_reference",
    "in_held_out_reference", "chain_condition_reference_status", "raw_alias_attributes_json",
    "carried_reference_aliases_json",
]
SHARED_COLUMNS = [
    "contig", "strand", "coordinates_json", "condition_reference_status", "condition_reference_transcript_ids_json",
    "full_reference_transcript_ids_json", "held_out_transcript_ids_json", "in_full_reference", "in_held_out_reference",
    "isoquant_transcript_ids_json", "stringtie_transcript_ids_json", "isoquant_observations", "stringtie_observations",
    "cross_caller_observation_pairs", "pairs_with_common_reference_alias", "pairs_without_common_reference_alias",
    "common_reference_aliases_json", "any_pair_has_common_reference_alias",
]
PAIR_COLUMNS = [
    "identity_layer", "isoquant_transcript_id", "stringtie_transcript_id", "reference_stratum", "equal_coordinates",
    "raw_name_join", "carried_reference_alias_join", "txid_join", "common_carried_aliases_json",
]


class MaskedReferenceMetricsError(ValueError):
    """A retained experiment is incomplete or inconsistent with its inputs."""


def _compact(value: object) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def form_coordinate(model: IndependentTranscript) -> Coordinate:
    if not isinstance(model, IndependentTranscript) or model.strand not in ("+", "-"):
        raise MaskedReferenceMetricsError("expected a stranded independent transcript model")
    if not model.contig or any(character.isspace() for character in model.contig):
        raise MaskedReferenceMetricsError("invalid primary contig name")
    return model.contig, model.strand, _exon_intervals(model.exons)


def chain_coordinate(model: IndependentTranscript) -> Coordinate | None:
    contig, strand, exons = form_coordinate(model)
    if len(exons) == 1:
        return None
    gaps = tuple((left[1] + 1, right[0] - 1) for left, right in zip(exons, exons[1:]))
    return contig, strand, gaps if strand == "+" else gaps[::-1]


def _models(values: Mapping[str, IndependentTranscript], label: str) -> dict[str, IndependentTranscript]:
    result = dict(values)
    for name, model in result.items():
        if not isinstance(name, str) or not name or model.transcript_id != name:
            raise MaskedReferenceMetricsError(f"{label}: inconsistent model identifier {name!r}")
        form_coordinate(model)
    return result


def read_raw_alias_attributes(path: Path, models: Mapping[str, IndependentTranscript]) -> dict:
    """Retain actual attribute values; no suffix removal or comma splitting.

    Repeated attributes across exon/transcript rows are deduplicated. Values not
    in the condition annotation remain in this evidence but cannot join records.
    """
    result = {name: defaultdict(set) for name in models}
    with path.open("rb") as handle:
        opener = gzip.open if handle.read(2) == b"\x1f\x8b" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for number, raw in enumerate(handle, 1):
            if not raw.strip() or raw.lstrip().startswith("#"):
                continue
            columns = raw.rstrip("\n").split("\t")
            if len(columns) != 9:
                raise MaskedReferenceMetricsError(f"{path}:{number}: expected nine GTF columns")
            attributes = _attributes(columns[8])
            identifiers = [value for key, value in attributes if key == "transcript_id"]
            if not identifiers:
                continue
            name = identifiers[0]
            if name not in models:
                raise MaskedReferenceMetricsError(f"{path}:{number}: unknown transcript attribute {name!r}")
            for key, value in attributes:
                if key in ALIAS_ATTRIBUTES:
                    result[name][key].add(value)
    return {name: {key: sorted(values) for key, values in sorted(attributes.items())}
            for name, attributes in sorted(result.items())}


def carried_reference_aliases(attributes: Mapping[str, Iterable[str]], reference_ids: set[str]) -> set[str]:
    aliases = set()
    for key in ALIAS_ATTRIBUTES:
        values = attributes.get(key, ())
        if isinstance(values, str):
            raise MaskedReferenceMetricsError("raw attribute evidence must contain lists of whole values")
        for value in values:
            if not isinstance(value, str):
                raise MaskedReferenceMetricsError("raw attribute values must be strings")
            if value and value in reference_ids:
                aliases.add(value)
    return aliases


def _groups(keys: Mapping[str, Hashable]) -> dict[Hashable, list[str]]:
    result = defaultdict(list)
    for name, key in sorted(keys.items()):
        result[key].append(name)
    return dict(result)


def _join(left: Mapping[str, Iterable[Hashable]], right: Mapping[str, Iterable[Hashable]]) -> set[Pair]:
    groups = []
    for records in (left, right):
        index = defaultdict(set)
        for name, keys in records.items():
            for key in keys:
                if key != "" and key is not None:
                    index[key].add(name)
        groups.append(index)
    return {(a, b) for key in groups[0].keys() & groups[1].keys()
            for a in groups[0][key] for b in groups[1][key]}


def _scores(joined: set[Pair], truth: set[Pair]) -> dict:
    correct = len(joined & truth)
    return {
        "equal_coordinate_pairs": len(truth), "joined_pairs": len(joined),
        "correctly_joined_pairs": correct,
        "false_merge_pairs": len(joined) - correct, "false_split_pairs": len(truth) - correct,
        "false_merge_denominator": len(joined), "false_split_denominator": len(truth),
        "false_merge_rate": (len(joined) - correct) / len(joined) if joined else None,
        "false_split_rate": (len(truth) - correct) / len(truth) if truth else None,
    }


def _matrix(keys: Mapping[str, Mapping[str, str]]) -> dict:
    sets = {caller: set(keys[caller].values()) - {""} for caller in CALLERS}
    columns = sorted(set.union(*sets.values()))
    occupied = sum(map(len, sets.values()))
    return {"columns": columns,
            "rows": [{"caller": caller, "values": [int(key in sets[caller]) for key in columns]} for caller in CALLERS],
            "dimensions": [2, len(columns)], "occupied_cells": occupied,
            "shared_columns": len(set.intersection(*sets.values())),
            "sparsity": 1 - occupied / (2 * len(columns)) if columns else None,
            "row_unit": "caller outputs from one biological input; not biological samples",
            "cell_unit": "binary presence; not abundance"}


def evaluate_condition_models(
    models: Mapping[str, Mapping[str, IndependentTranscript]],
    form_ids: Mapping[str, Mapping[str, str]],
    chain_ids: Mapping[str, Mapping[str, str]],
    raw_attributes: Mapping[str, Mapping[str, Mapping[str, Iterable[str]]]],
    reference_models: Mapping[str, IndependentTranscript],
    full_reference_models: Mapping[str, IndependentTranscript],
    held_out_models: Mapping[str, IndependentTranscript],
) -> dict:
    """Pure scorer; report wrong supplied exact keys rather than correcting them.

    Pair strata partition observations by membership in the condition annotation.
    Both-absent metrics use only pairs whose two observations are reference absent;
    mixed-status pairs are retained separately so boundary-crossing errors remain
    visible. SC membership is evaluated independently of complete-form membership.
    """
    refs = [_models(value, label) for value, label in (
        (reference_models, "condition reference"), (full_reference_models, "full reference"),
        (held_out_models, "held-out reference"))]
    by_caller = {caller: _models(models[caller], caller) for caller in CALLERS}
    coordinates = {caller: {name: form_coordinate(model) for name, model in values.items()}
                   for caller, values in by_caller.items()}
    chains = {caller: {name: key for name, model in values.items() if (key := chain_coordinate(model)) is not None}
              for caller, values in by_caller.items()}
    for caller in CALLERS:
        for label, mapping, names in (("form", form_ids[caller], coordinates[caller]),
                                      ("chain", chain_ids[caller], coordinates[caller])):
            if set(mapping) != set(names):
                raise MaskedReferenceMetricsError(f"{caller}: incomplete {label} map")
            for name, identifier in mapping.items():
                if not isinstance(identifier, str) or (not identifier and (label == "form" or name in chains[caller])):
                    raise MaskedReferenceMetricsError(f"{caller}/{name}: missing {label} ID")
                if label == "chain" and name not in chains[caller] and identifier:
                    raise MaskedReferenceMetricsError(f"{caller}/{name}: single-exon model has a chain ID")
        if set(raw_attributes[caller]) != set(coordinates[caller]):
            raise MaskedReferenceMetricsError(f"{caller}: incomplete raw attribute evidence")
    aliases = {caller: {name: carried_reference_aliases(raw_attributes[caller][name], set(refs[0]))
                        for name in values} for caller, values in coordinates.items()}
    reference_groups = [_groups({name: form_coordinate(model) for name, model in values.items()}) for values in refs]
    reference_chains = [_groups({name: key for name, model in values.items()
                                if (key := chain_coordinate(model)) is not None}) for values in refs]
    observation_rows = []
    for caller in CALLERS:
        for name, key in sorted(coordinates[caller].items()):
            chain = chains[caller].get(name)
            observation_rows.append({
                "caller": caller, "original_transcript_id": name,
                "original_gene_id": by_caller[caller][name].gene_id or "",
                "family": "TF1" if chain is not None else "SE1", "contig": key[0], "strand": key[1],
                "exons_json": _compact(key[2]), "form_id": form_ids[caller][name],
                "splice_chain_id": chain_ids[caller][name],
                "condition_reference_status": "known" if key in reference_groups[0] else "absent",
                "condition_reference_transcript_ids_json": _compact(reference_groups[0].get(key, [])),
                "full_reference_transcript_ids_json": _compact(reference_groups[1].get(key, [])),
                "held_out_transcript_ids_json": _compact(reference_groups[2].get(key, [])),
                "in_full_reference": key in reference_groups[1], "in_held_out_reference": key in reference_groups[2],
                "chain_condition_reference_status": ("known" if chain in reference_chains[0] else "absent") if chain else "not_applicable",
                "raw_alias_attributes_json": _compact({field: sorted(set(values)) for field, values in raw_attributes[caller][name].items()}),
                "carried_reference_aliases_json": _compact(sorted(aliases[caller][name])),
            })

    metrics, pair_rows, matrices, layers = {}, [], {}, {}
    for layer, keys, refs_for_layer, predictions in (
        ("form", coordinates, reference_groups, form_ids), ("chain", chains, reference_chains, chain_ids),
    ):
        grouped = {caller: _groups(keys[caller]) for caller in CALLERS}
        union = set.union(*(set(groups) for groups in grouped.values()))
        shared = set.intersection(*(set(groups) for groups in grouped.values()))
        absent = union - set(refs_for_layer[0])
        key_sets = {"all": union, "known": union - absent, "absent": absent,
                    "absent_but_present_in_full_reference": absent & set(refs_for_layer[1]),
                    "absent_not_in_full_reference": absent - set(refs_for_layer[1]),
                    "held_out": union & set(refs_for_layer[2])}
        layers[layer] = {}
        for stratum, selected in key_sets.items():
            report = {"union_distinct": len(selected), "shared_distinct": len(shared & selected),
                      "callers": {caller: {"distinct": len(set(grouped[caller]) & selected),
                                            "observations": sum(len(names) for key, names in grouped[caller].items() if key in selected),
                                            "caller_only_distinct": len((set(grouped[caller]) - shared) & selected)}
                                  for caller in CALLERS},
                      "shared_observation_pairs": sum(len(grouped[CALLERS[0]][key]) * len(grouped[CALLERS[1]][key])
                                                       for key in shared & selected)}
            if layer == "form":
                report["shared_by_family"] = {family: sum((len(key[2]) > 1) == (family == "TF1") for key in shared & selected)
                                              for family in ("TF1", "SE1")}
                report["shared_pairs_by_family"] = {
                    family: sum(len(grouped[CALLERS[0]][key]) * len(grouped[CALLERS[1]][key])
                                for key in shared & selected if (len(key[2]) > 1) == (family == "TF1"))
                    for family in ("TF1", "SE1")}
                report["union_by_family"] = {family: sum((len(key[2]) > 1) == (family == "TF1") for key in selected)
                                             for family in ("TF1", "SE1")}
            elif stratum == "held_out":
                report["scope"] = "chains associated with held-out forms; a chain may still be represented by a retained form in the masked annotation"
            layers[layer][stratum] = report
        for suffix, selected in (("", union), ("-absent", absent)):
            matrices[layer + suffix] = _matrix({caller: {name: predictions[caller][name] for name, key in keys[caller].items() if key in selected}
                                               for caller in CALLERS})
        truth = _join({name: [key] for name, key in keys[CALLERS[0]].items()},
                      {name: [key] for name, key in keys[CALLERS[1]].items()})
        joins = {}
        for method in ("raw_transcript_id", "carried_reference_alias", "txid"):
            inputs = []
            for caller in CALLERS:
                inputs.append({name: aliases[caller][name] if method == "carried_reference_alias" else
                               [name if method == "raw_transcript_id" else predictions[caller][name]] for name in keys[caller]})
            joins[method] = _join(*inputs)
        relevant = set.union(truth, *joins.values())
        strata = {"all": relevant, "both_known": set(), "both_absent": set(), "mixed_reference_status": set()}
        for pair in relevant:
            known = [keys[caller][name] in refs_for_layer[0] for caller, name in zip(CALLERS, pair)]
            stratum = "both_known" if all(known) else "both_absent" if not any(known) else "mixed_reference_status"
            strata[stratum].add(pair)
            pair_rows.append({"identity_layer": layer, "isoquant_transcript_id": pair[0], "stringtie_transcript_id": pair[1],
                              "reference_stratum": stratum, "equal_coordinates": pair in truth,
                              "raw_name_join": pair in joins["raw_transcript_id"],
                              "carried_reference_alias_join": pair in joins["carried_reference_alias"],
                              "txid_join": pair in joins["txid"],
                              "common_carried_aliases_json": _compact(sorted(aliases[CALLERS[0]][pair[0]] & aliases[CALLERS[1]][pair[1]]))})
        metrics[layer] = {method: {stratum: _scores(joined & selected, truth & selected) for stratum, selected in strata.items()}
                          for method, joined in joins.items()}

    shared_forms, shared_chains = [], []
    for layer, keys, ref_groups, records in (("form", coordinates, reference_groups, shared_forms),
                                             ("chain", chains, reference_chains, shared_chains)):
        groups = {caller: _groups(keys[caller]) for caller in CALLERS}
        for key in sorted(set(groups[CALLERS[0]]) & set(groups[CALLERS[1]])):
            names = {caller: groups[caller][key] for caller in CALLERS}
            pairs = {(a, b) for a in names[CALLERS[0]] for b in names[CALLERS[1]]}
            alias_pairs = {(a, b) for a, b in pairs if aliases[CALLERS[0]][a] & aliases[CALLERS[1]][b]}
            common_aliases = set.union(*(aliases[CALLERS[0]][a] & aliases[CALLERS[1]][b] for a, b in alias_pairs)) if alias_pairs else set()
            row = {"contig": key[0], "strand": key[1], "coordinates_json": _compact(key[2]),
                   "condition_reference_status": "known" if key in ref_groups[0] else "absent",
                   "condition_reference_transcript_ids_json": _compact(ref_groups[0].get(key, [])),
                   "full_reference_transcript_ids_json": _compact(ref_groups[1].get(key, [])),
                   "held_out_transcript_ids_json": _compact(ref_groups[2].get(key, [])),
                   "in_full_reference": key in ref_groups[1], "in_held_out_reference": key in ref_groups[2],
                   "isoquant_transcript_ids_json": _compact(names[CALLERS[0]]), "stringtie_transcript_ids_json": _compact(names[CALLERS[1]]),
                   "isoquant_observations": len(names[CALLERS[0]]), "stringtie_observations": len(names[CALLERS[1]]),
                   "cross_caller_observation_pairs": len(pairs), "pairs_with_common_reference_alias": len(alias_pairs),
                   "pairs_without_common_reference_alias": len(pairs - alias_pairs),
                   "common_reference_aliases_json": _compact(sorted(common_aliases)),
                   "any_pair_has_common_reference_alias": bool(alias_pairs)}
            if layer == "form":
                ids = {form_ids[caller][name] for caller in CALLERS for name in names[caller]}
                row.update({"form_id": next(iter(ids)) if len(ids) == 1 else "", "form_ids_json": _compact(sorted(ids)),
                            "family": "TF1" if len(key[2]) > 1 else "SE1"})
            else:
                ids = {chain_ids[caller][name] for caller in CALLERS for name in names[caller]}
                equal_form_pairs = sum(coordinates[CALLERS[0]][a] == coordinates[CALLERS[1]][b] for a, b in pairs)
                row.update({"splice_chain_id": next(iter(ids)) if len(ids) == 1 else "", "splice_chain_ids_json": _compact(sorted(ids)),
                            "equal_form_pairs": equal_form_pairs, "different_form_pairs": len(pairs) - equal_form_pairs,
                            **{caller + "_form_ids_json": _compact(sorted({form_ids[caller][name] for name in names[caller]})) for caller in CALLERS}})
            records.append(row)
    absent_shared = [row for row in shared_forms if row["condition_reference_status"] == "absent"]
    primary = {
        "shared_exact_forms_absent": len(absent_shared),
        "shared_absent_by_family": {family: sum(row["family"] == family for row in absent_shared) for family in ("TF1", "SE1")},
        "shared_absent_observation_pairs": sum(row["cross_caller_observation_pairs"] for row in absent_shared),
        "shared_absent_forms_without_any_common_reference_alias": sum(not row["any_pair_has_common_reference_alias"] for row in absent_shared),
        "shared_absent_pairs_without_common_reference_alias": sum(row["pairs_without_common_reference_alias"] for row in absent_shared),
        "shared_absent_forms_in_full_reference": sum(row["in_full_reference"] for row in absent_shared),
        "shared_absent_forms_not_in_full_reference": sum(not row["in_full_reference"] for row in absent_shared),
        "shared_absent_forms_in_held_out_reference": sum(row["in_held_out_reference"] for row in absent_shared),
    }
    for label, count_field in (
        ("shared_absent_observation_pairs_by_family", "cross_caller_observation_pairs"),
        ("shared_absent_pairs_without_common_reference_alias_by_family", "pairs_without_common_reference_alias"),
    ):
        primary[label] = {family: sum(row[count_field] for row in absent_shared if row["family"] == family)
                          for family in ("TF1", "SE1")}
    primary["shared_absent_forms_without_any_common_reference_alias_by_family"] = {
        family: sum(row["family"] == family and not row["any_pair_has_common_reference_alias"] for row in absent_shared)
        for family in ("TF1", "SE1")}
    summary = {"primary_endpoint": primary, "forms": layers["form"], "chains": layers["chain"],
               "pair_metrics": metrics, "reference_records": len(refs[0]), "reference_distinct_forms": len(reference_groups[0]),
               "shared_chains_with_different_form_pairs": sum(bool(row["different_form_pairs"]) for row in shared_chains),
               "same_chain_different_form_pairs": sum(row["different_form_pairs"] for row in shared_chains),
               "same_chain_different_form_pairs_by_reference_status": {status: sum(row["different_form_pairs"] for row in shared_chains if row["condition_reference_status"] == status)
                                                                        for status in ("known", "absent")}}
    return {"summary": summary, "observations": observation_rows, "shared_forms": shared_forms,
            "shared_chains": shared_chains, "pairs": sorted(pair_rows, key=lambda row: (row["identity_layer"], row["isoquant_transcript_id"], row["stringtie_transcript_id"])),
            "matrices": matrices}


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise MaskedReferenceMetricsError(f"malformed TSV: {path}")
    return rows


def _file(path: Path, role: str) -> dict:
    return {"role": role, "path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def _check_retained(condition: Path, models: dict, annotation: Path) -> tuple[dict, dict, dict, list[dict]]:
    directory = condition / "interop-evaluation"
    summary_path = directory / "summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    if summary.get("valid") is not True or summary.get("independent_initial_registries") != 2:
        raise MaskedReferenceMetricsError(f"{directory}: missing successful independent-registry audit")
    if len(summary.get("stage_audits", [])) != 4:
        raise MaskedReferenceMetricsError(f"{directory}: expected four completed import-stage audits")
    for stage in summary["stage_audits"]:
        for key in ("canonical_or_full_digest_mismatches", "observation_coordinate_or_identity_mismatches",
                    "existing_exact_observation_changes", "existing_exact_observation_disappearances",
                    "existing_canonical_or_digest_changes"):
            if stage.get(key) != 0:
                raise MaskedReferenceMetricsError(f"{directory}: missing/failed stage audit {key}")
    for key in ("reverse_order_exact_observation_changes", "reverse_order_canonical_or_digest_changes"):
        if summary.get(key) != 0:
            raise MaskedReferenceMetricsError(f"{directory}: missing/failed reverse-order check {key}")
    fingerprint = summary["assembly_fingerprint"]
    recorded_inputs = {row["role"]: row for row in summary["inputs"]}
    actual = [(annotation, "reference_annotation"), *[(condition / "callers" / f"{caller}.gtf", caller + "_gtf") for caller in CALLERS]]
    for path, role in actual:
        if recorded_inputs.get(role, {}).get("sha256") != sha256_file(path):
            raise MaskedReferenceMetricsError(f"{directory}: stale or mismatched input checksum: {role}")
    forms, chains, evidence_by_key = {}, {}, {}
    evidence_path = directory / "per-observation-evidence.tsv"
    for row in _read_tsv(evidence_path):
        key = row["caller"], row["original_transcript_id"]
        if key in evidence_by_key:
            raise MaskedReferenceMetricsError(f"duplicate evidence observation: {key}")
        evidence_by_key[key] = row
    expected_keys = {(caller, name) for caller in CALLERS for name in models[caller]}
    if set(evidence_by_key) != expected_keys:
        raise MaskedReferenceMetricsError("per-observation evidence omits/adds caller models")
    inputs = [_file(summary_path, "interop_summary"), _file(evidence_path, "interop_evidence")]
    for caller in CALLERS:
        path = directory / f"{caller}-first" / f"01-{caller}.mapping.tsv"
        rows = _read_tsv(path)
        mappings = {row["original_transcript_id"]: row for row in rows}
        if len(mappings) != len(rows) or set(mappings) != set(models[caller]):
            raise MaskedReferenceMetricsError(f"{path}: incomplete/duplicate first-import mapping")
        forms[caller], chains[caller] = {}, {}
        inputs.append(_file(path, "independent_first_import_mapping"))
        for name, model in models[caller].items():
            mapping, evidence = mappings[name], evidence_by_key[(caller, name)]
            expected = model.identity(fingerprint)
            form, chain = expected["form"], expected["splice_chain"]
            if mapping["tool"] != caller or mapping["sample"] != summary["sample"]:
                raise MaskedReferenceMetricsError(f"mapping provenance mismatch: {caller}/{name}")
            wanted_chain = chain["public_id"] if chain else ""
            if (mapping["txid_form"], mapping["txid_sc"]) != (form["public_id"], wanted_chain):
                raise MaskedReferenceMetricsError(f"production identifiers differ from independent oracle: {caller}/{name}")
            wanted = {"contig": model.contig, "strand": model.strand, "form_id": form["public_id"], "splice_chain_id": wanted_chain,
                      "form_canonical_json": form["canonical_json"], "form_full_digest": form["full_digest"],
                      "splice_canonical_json": chain["canonical_json"] if chain else "", "splice_full_digest": chain["full_digest"] if chain else "",
                      "initial_mapping_matches_oracle": "True", "both_final_registries_match_oracle": "True"}
            if any(evidence.get(key) != value for key, value in wanted.items()) or json.loads(evidence["exons"]) != [list(exon) for exon in model.exons]:
                raise MaskedReferenceMetricsError(f"retained canonical/coordinate evidence mismatch: {caller}/{name}")
            forms[caller][name], chains[caller][name] = mapping["txid_form"], mapping["txid_sc"]
    return forms, chains, summary, inputs


def _tsv(path: Path, columns: list[str], rows: Iterable[Mapping]) -> None:
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _json(path: Path, payload: object) -> None:
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True, ensure_ascii=False)
        handle.write("\n")


def _validate_mask_provenance(case: Path, references: dict, held_out: dict, interop: dict) -> tuple[dict, list[dict]]:
    """Recheck the predeclared mask independently of the experiment runner.

    Compact retained files are hashed here. Large read/BAM/FASTA bytes were
    checked by the runner/evaluator; this audit binds their retained checksums
    rather than requiring those large files in a compact manuscript archive.
    """
    prepared_path = case / "inputs/prepared.json"
    prepared = json.loads(prepared_path.read_text(encoding="utf-8"))
    mask_summary_path = case / "inputs/mask-summary.json"
    mask = json.loads(mask_summary_path.read_text(encoding="utf-8"))
    if mask != prepared["mask"] or mask.get("salt") != MASK_SALT.decode():
        raise MaskedReferenceMetricsError("mask summary differs from prepared lock or fixed mask salt")
    paths = [(case / "plan/experiment-protocol.md", prepared["protocol"]),
             (case / "inputs/mask-manifest.tsv", mask["manifest"]),
             (case / "inputs/held-out-transcripts.gtf", mask["held_out"]),
             (case / "inputs/masked.gtf", mask["reduced"]),
             (case / "conditions/unmasked/inputs/gencode-v29.identity.chr22.gtf", mask["input"]),
             (case / "conditions/masked/inputs/gencode-v29.identity.chr22.gtf", mask["reduced"])]
    for path, recorded in paths:
        if sha256_file(path) != recorded["sha256"]:
            raise MaskedReferenceMetricsError(f"prepared compact file checksum changed: {path}")
    groups = _groups({name: _compact({"contig": model.contig, "strand": model.strand, "exons": form_coordinate(model)[2]})
                      for name, model in references["unmasked"].items()})
    ranked = sorted(groups, key=lambda key: (hashlib.sha256(MASK_SALT + key.encode("utf-8")).hexdigest(), key))
    selected = set(ranked[:len(ranked) // 5])
    selected_ids = {name for key in selected for name in groups[key]}
    if set(held_out) != selected_ids:
        raise MaskedReferenceMetricsError("held-out forms differ from fixed-salt floor-20-percent selection")
    manifest = _read_tsv(case / "inputs/mask-manifest.tsv")
    if len(manifest) != len(ranked):
        raise MaskedReferenceMetricsError("mask manifest does not contain every exact reference group")
    for rank, (key, row) in enumerate(zip(ranked, manifest), 1):
        expected = {"rank": str(rank), "canonical_group_json": key,
                    "rank_sha256": hashlib.sha256(MASK_SALT + key.encode("utf-8")).hexdigest(),
                    "masked": str(int(key in selected)), "transcript_ids_json": _compact(groups[key])}
        if any(row.get(field) != value for field, value in expected.items()):
            raise MaskedReferenceMetricsError(f"mask manifest differs from independent ranking at row {rank}")
    expected_counts = {"original_records": len(references["unmasked"]), "original_forms": len(groups),
                       "held_out_records": len(held_out), "held_out_forms": len(selected),
                       "retained_records": len(references["masked"]), "retained_forms": len(groups) - len(selected)}
    if any(mask.get(key) != value for key, value in expected_counts.items()):
        raise MaskedReferenceMetricsError("mask summary counts disagree with the independently reconstructed partition")
    alignment_path = case / "alignment/selection.json"
    alignment = json.loads(alignment_path.read_text(encoding="utf-8"))
    for retained in interop.values():
        provenance = retained["caller_provenance"]
        expected = {"shared_alignment_sha256": alignment["chr22_bam_sha256"],
                    "chr22_primary_alignments": alignment["chr22_primary_alignments"],
                    "input_accession": prepared["accession"], "selected_reads": prepared["reads"]}
        if any(provenance.get(key) != value for key, value in expected.items()):
            raise MaskedReferenceMetricsError("caller provenance differs from the prepared read/common-alignment locks")
        fasta = [record for record in retained["inputs"] if record["role"] == "reference_fasta"]
        if len(fasta) != 1 or fasta[0]["sha256"] != prepared["reference"]["sha256"]:
            raise MaskedReferenceMetricsError("caller reference FASTA differs from the prepared lock")
    if alignment.get("bam", {}).get("sha256") != alignment["chr22_bam_sha256"]:
        raise MaskedReferenceMetricsError("alignment selection has inconsistent BAM checksums")
    caller_plan_path = case / "inputs/caller-plan.json"
    caller_plan = json.loads(caller_plan_path.read_text(encoding="utf-8"))
    if caller_plan.get("protocol") != prepared["protocol"] or caller_plan.get("mask_manifest") != mask["manifest"]:
        raise MaskedReferenceMetricsError("caller plan is not bound to the prepared protocol and mask")
    return ({"valid": True, "mask_groups_checked": len(groups), "held_out_forms": len(selected),
             "mask_rule": "SHA-256 of fixed salt plus canonical group bytes; ascending hash/canonical tie break; floor(N/5)",
             "large_file_scope": "retained runner/evaluator checksums; large read/BAM/FASTA bytes not rehashed here"},
            [_file(path, "prepared_provenance") for path in (prepared_path, alignment_path, caller_plan_path)])


def evaluate_masked_case(case_dir: Path, *, output: Path | None = None) -> dict:
    """Validate retained experiment inputs, then create a new metrics directory."""
    case = case_dir.resolve()
    destination = (case / "masked-reference-metrics") if output is None else output.resolve()
    if destination.exists():
        raise MaskedReferenceMetricsError(f"refusing to reuse metrics output: {destination}")
    annotation_paths = {condition: case / "conditions" / condition / "inputs/gencode-v29.identity.chr22.gtf" for condition in CONDITIONS}
    references = {condition: read_gtf_models(path) for condition, path in annotation_paths.items()}
    held_out_path = case / "inputs/held-out-transcripts.gtf"
    held_out = read_gtf_models(held_out_path)
    full = references["unmasked"]
    masked = references["masked"]
    if set(held_out) & set(masked) or set(held_out) | set(masked) != set(full):
        raise MaskedReferenceMetricsError("held-out and masked transcript IDs do not partition the full annotation")
    for name, model in {**held_out, **masked}.items():
        if form_coordinate(model) != form_coordinate(full[name]) or model.gene_id != full[name].gene_id:
            raise MaskedReferenceMetricsError(f"annotation intervention changed a retained model: {name}")
    held_out_groups = _groups({name: form_coordinate(model) for name, model in held_out.items()})
    masked_forms = {form_coordinate(model) for model in masked.values()}
    if set(held_out_groups) & masked_forms:
        raise MaskedReferenceMetricsError("held-out exact forms remain through duplicate reference aliases")
    inputs = [_file(path, "condition_annotation") for path in annotation_paths.values()]
    inputs.extend(_file(case / relative, role) for relative, role in (
        ("inputs/held-out-transcripts.gtf", "held_out_annotation"), ("inputs/mask-manifest.tsv", "mask_manifest"),
        ("inputs/mask-summary.json", "mask_summary"), ("plan/experiment-protocol.md", "locked_protocol")))
    evaluations, interop, all_models, fingerprints, fasta_checksums = {}, {}, {}, set(), set()
    for condition in CONDITIONS:
        directory = case / "conditions" / condition
        models = {caller: read_gtf_models(directory / "callers" / f"{caller}.gtf") for caller in CALLERS}
        attributes = {caller: read_raw_alias_attributes(directory / "callers" / f"{caller}.gtf", models[caller]) for caller in CALLERS}
        forms, chains, retained, provenance = _check_retained(directory, models, annotation_paths[condition])
        fingerprints.add(retained["assembly_fingerprint"])
        fasta = [row for row in retained["inputs"] if row["role"] == "reference_fasta"]
        if len(fasta) != 1:
            raise MaskedReferenceMetricsError("missing unique reference FASTA provenance")
        fasta_checksums.add(fasta[0]["sha256"])
        inputs.extend(provenance)
        inputs.extend(_file(directory / "callers" / f"{caller}.gtf", caller + "_gtf") for caller in CALLERS)
        evaluations[condition] = evaluate_condition_models(models, forms, chains, attributes, references[condition], full, held_out)
        interop[condition], all_models[condition] = retained, models
    if len(fingerprints) != 1 or len(fasta_checksums) != 1:
        raise MaskedReferenceMetricsError("conditions use different reference sequence contexts")
    kinds = {retained.get("evidence_kind") for retained in interop.values()}
    if len(kinds) != 1 or not kinds <= {"real-read-case", "synthetic-fixture"}:
        raise MaskedReferenceMetricsError("conditions have different/unsupported evidence kinds")
    if len({retained.get("software_version") for retained in interop.values()}) != 1:
        raise MaskedReferenceMetricsError("conditions use different TxID versions")
    if kinds == {"real-read-case"}:
        provenance = [retained["caller_provenance"] for retained in interop.values()]
        for key in ("shared_alignment_sha256", "input_accession", "selected_reads", "chr22_primary_alignments"):
            values = [record.get(key) for record in provenance]
            if any(value is None or value == "" for value in values) or values[0] != values[1]:
                raise MaskedReferenceMetricsError(f"conditions do not share the locked input: {key}")
        for caller in CALLERS:
            versions = [record["callers"][caller].get("version") for record in provenance]
            if not all(versions) or versions[0] != versions[1]:
                raise MaskedReferenceMetricsError(f"conditions use different/missing {caller} versions")
        mask_validation, prepared_inputs = _validate_mask_provenance(case, references, held_out, interop)
        inputs.extend(prepared_inputs)
    else:
        mask_validation = {"scope": "synthetic fixture: reference partition checked; real experiment fixed-salt/provenance gate not applied"}
    fingerprint = next(iter(fingerprints))
    presence = []
    observed_coordinates = {condition: {caller: {form_coordinate(model) for model in all_models[condition][caller].values()}
                                       for caller in CALLERS} for condition in CONDITIONS}
    masked_chains = {chain_coordinate(model) for model in masked.values()} - {None}
    for key, names in sorted(held_out_groups.items()):
        example = held_out[names[0]]
        identity = example.identity(fingerprint)
        row = {"form_id": identity["form"]["public_id"], "family": "TF1" if len(key[2]) > 1 else "SE1",
               "contig": key[0], "strand": key[1], "exons_json": _compact(key[2]),
               "held_out_transcript_ids_json": _compact(names), "held_out_annotation_records": len(names),
               "splice_chain_id": identity["splice_chain"]["public_id"] if identity["splice_chain"] else "",
               "chain_retained_in_masked_reference": chain_coordinate(example) in masked_chains if len(key[2]) > 1 else "not_applicable"}
        row.update({condition + "_" + caller: int(key in observed_coordinates[condition][caller]) for condition in CONDITIONS for caller in CALLERS})
        presence.append(row)
    recovery = {"denominator": len(held_out_groups), "denominator_unit": "all held-out distinct exact forms, regardless of expression",
                "conditions": {condition: {"callers": {caller: sum(row[condition + "_" + caller] for row in presence) for caller in CALLERS},
                                            "shared": sum(all(row[condition + "_" + caller] for caller in CALLERS) for row in presence),
                                            "either": sum(any(row[condition + "_" + caller] for caller in CALLERS) for row in presence)}
                               for condition in CONDITIONS}}
    summary = {"schema": "txid.reference-masked-metrics.v1", "valid": True,
               "evidence_kind": next(iter(kinds)),
               "assembly_fingerprint": fingerprint, "reference_fasta_sha256": next(iter(fasta_checksums)),
               "scope": "Two caller outputs from one biological input under two reference conditions; exact computational identity. Annotation absence and held-out recovery do not establish biological novelty or discovery accuracy.",
               "pair_definition": "Cartesian cross-caller observation pairs; multiple shared aliases join a pair only once; empty aliases never join",
               "absent_pair_stratum": "both observations absent from the condition reference at the specified identity layer; mixed status reported separately",
               "alias_attributes": list(ALIAS_ATTRIBUTES), "alias_rule": "whole raw attribute value must be a transcript ID in that condition's reference; no version stripping or comma splitting",
               "matrix_rows": "caller outputs, not biological samples", "held_out_recovery": recovery,
               "mask_provenance_validation": mask_validation,
               "conditions": {condition: evaluations[condition]["summary"] for condition in CONDITIONS},
               "primary_endpoint": evaluations["masked"]["summary"]["primary_endpoint"],
               "independent_audits": {condition: {key: interop[condition][key] for key in (
                   "independent_initial_registries", "stage_audits", "reverse_order_exact_observation_changes", "reverse_order_canonical_or_digest_changes")}
                                      for condition in CONDITIONS}, "inputs": inputs,
               "sources": [_file(path, "analysis_source") for path in (Path(__file__), REPOSITORY / "benchmarks/independent_identity.py")]}
    # All input validation/scoring completes before any output directory is made.
    destination.mkdir(parents=True, exist_ok=False)
    artifact_paths = []
    for condition, evaluation in evaluations.items():
        directory = destination / condition
        directory.mkdir()
        for label, filename, columns in (
            ("observations", "per-observation.tsv", OBSERVATION_COLUMNS),
            ("shared_forms", "per-shared-form.tsv", SHARED_COLUMNS + ["form_id", "form_ids_json", "family"]),
            ("shared_chains", "per-shared-chain.tsv", SHARED_COLUMNS + ["splice_chain_id", "splice_chain_ids_json", "equal_form_pairs", "different_form_pairs", "isoquant_form_ids_json", "stringtie_form_ids_json"]),
            ("pairs", "per-pair.tsv", PAIR_COLUMNS),
        ):
            rows = evaluation[label]
            path = directory / filename
            _tsv(path, columns, rows)
            artifact_paths.append(path)
        for layer, matrix in evaluation["matrices"].items():
            path = directory / ("caller-by-" + layer + ".tsv")
            _tsv(path, ["caller", *matrix["columns"]],
                 ({"caller": row["caller"], **dict(zip(matrix["columns"], row["values"]))} for row in matrix["rows"]))
            artifact_paths.append(path)
        evaluation["summary"]["matrices"] = {layer: {key: value for key, value in matrix.items() if key not in ("columns", "rows")}
                                               for layer, matrix in evaluation["matrices"].items()}
    held_out_output = destination / "held-out-presence.tsv"
    _tsv(held_out_output, list(presence[0]) if presence else ["form_id", *[c + "_" + t for c in CONDITIONS for t in CALLERS]], presence)
    artifact_paths.append(held_out_output)
    summary["artifacts"] = [_file(path, "metrics_evidence") for path in artifact_paths]
    _json(destination / "summary.json", summary)
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, help="new directory; default CASE/masked-reference-metrics")
    args = parser.parse_args(argv)
    try:
        result = evaluate_masked_case(args.case_dir, output=args.output)
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f"masked-reference-metrics: {error}", file=sys.stderr)
        return 2
    print(json.dumps({"valid": result["valid"], "primary_endpoint": result["primary_endpoint"],
                      "held_out_recovery": result["held_out_recovery"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
