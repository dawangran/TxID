"""Name and structure equality joins for two independently parsed annotations.

This scorer imports no production TxID code. Its truth relation is direct exon
coordinate equality, not an identifier or a digest. ``left`` and ``right`` are
release labels, not biological samples. All metrics count cross-release record
pairs; matrices instead count distinct columns under each equality relation.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping
import json
import re
from typing import Hashable

from benchmarks.independent_identity import IndependentTranscript


SCHEMA_VERSION = "annotation-release-metrics-1"
METHODS = ("full_id", "stable_id", "coordinates", "txid")
STRATA = ("all", "multi_exon", "single_exon", "cross_family")
_STABLE_ID = re.compile(r"(ENST[0-9]+)\.([0-9]+)")
Coordinate = tuple[str, str, tuple[tuple[int, int], ...]]
Pair = tuple[str, str]


class AnnotationReleaseMetricsError(ValueError):
    """The supplied observations or identifier maps are incomplete or invalid."""


def _identifier(value: object, description: str) -> str:
    if (not isinstance(value, str) or not value or value.isspace()
            or any(ord(character) < 32 or ord(character) == 127 for character in value)):
        raise AnnotationReleaseMetricsError(f"{description} must be a nonempty, control-free string")
    return value


def stable_accession(identifier: str) -> str:
    """Strip only the terminal decimal version of an exactly matching ENST ID.

    Names outside ``^(ENST[0-9]+)\\.([0-9]+)$`` remain unchanged. In particular,
    arbitrary dotted names, bare ENST accessions and suffixed names are retained.
    """
    _identifier(identifier, "transcript identifier")
    match = _STABLE_ID.fullmatch(identifier)
    return match.group(1) if match is not None else identifier


def coordinate(model: IndependentTranscript) -> Coordinate:
    """Return a validated, genomic-order full-exon coordinate equality key."""
    if not isinstance(model, IndependentTranscript):
        raise AnnotationReleaseMetricsError("models must be IndependentTranscript instances")
    contig = _identifier(model.contig, "contig")
    if any(character.isspace() for character in contig):
        raise AnnotationReleaseMetricsError("contig must be whitespace-free")
    if model.strand not in ("+", "-"):
        raise AnnotationReleaseMetricsError("strand must be + or -")
    intervals: list[tuple[int, int]] = []
    for exon in model.exons:
        if (len(exon) != 2 or any(type(value) is not int for value in exon)
                or exon[0] < 1 or exon[1] < exon[0]):
            raise AnnotationReleaseMetricsError("exons must be positive 1-based closed integer intervals")
        intervals.append((exon[0], exon[1]))
    if not intervals:
        raise AnnotationReleaseMetricsError("transcript has no exons")
    intervals.sort()
    if any(right[0] <= left[1] + 1 for left, right in zip(intervals, intervals[1:])):
        raise AnnotationReleaseMetricsError("duplicate, overlapping or adjacent exons are invalid")
    return contig, model.strand, tuple(intervals)


def _validate_models(models: Mapping[str, IndependentTranscript], release: str) -> dict[str, Coordinate]:
    if not isinstance(models, Mapping):
        raise AnnotationReleaseMetricsError(f"{release} models must be an identifier-keyed mapping")
    coordinates: dict[str, Coordinate] = {}
    for identifier, model in models.items():
        _identifier(identifier, f"{release} transcript identifier")
        if identifier in coordinates:
            raise AnnotationReleaseMetricsError(f"duplicate {release} transcript identifier: {identifier!r}")
        if not isinstance(model, IndependentTranscript) or model.transcript_id != identifier:
            raise AnnotationReleaseMetricsError(f"inconsistent {release} transcript key: {identifier!r}")
        coordinates[identifier] = coordinate(model)
    return coordinates


def _validate_forms(forms: Mapping[str, str], coordinates: Mapping[str, Coordinate], release: str) -> dict[str, str]:
    if not isinstance(forms, Mapping):
        raise AnnotationReleaseMetricsError(f"{release} form IDs must be an identifier-keyed mapping")
    checked: dict[str, str] = {}
    for identifier, form in forms.items():
        _identifier(identifier, f"{release} form-map transcript identifier")
        if identifier in checked:
            raise AnnotationReleaseMetricsError(f"duplicate {release} form-map transcript identifier: {identifier!r}")
        checked[identifier] = _identifier(form, f"{release} form ID for {identifier!r}")
    if set(checked) != set(coordinates):
        raise AnnotationReleaseMetricsError(
            f"{release} form map must contain exactly all models: "
            f"missing={len(set(coordinates) - set(checked))}, extra={len(set(checked) - set(coordinates))}"
        )
    return checked


def _joined_pairs(left: Mapping[str, Hashable], right: Mapping[str, Hashable]) -> set[Pair]:
    left_groups: dict[Hashable, list[str]] = defaultdict(list)
    right_groups: dict[Hashable, list[str]] = defaultdict(list)
    for identifier, key in left.items():
        left_groups[key].append(identifier)
    for identifier, key in right.items():
        right_groups[key].append(identifier)
    return {(left_id, right_id)
            for key in left_groups.keys() & right_groups.keys()
            for left_id in left_groups[key] for right_id in right_groups[key]}


def _stratum(pair: Pair, left: Mapping[str, Coordinate], right: Mapping[str, Coordinate]) -> str:
    left_multi = len(left[pair[0]][2]) > 1
    right_multi = len(right[pair[1]][2]) > 1
    if left_multi != right_multi:
        return "cross_family"
    return "multi_exon" if left_multi else "single_exon"


def _metrics(joined: set[Pair], truth: set[Pair]) -> dict[str, int | float | None]:
    correct = len(joined & truth)
    false_merge = len(joined) - correct
    false_split = len(truth) - correct
    return {
        "equal_coordinate_pairs": len(truth),
        "joined_pairs": len(joined),
        "correctly_joined_pairs": correct,
        "false_merge_pairs": false_merge,
        "false_split_pairs": false_split,
        "false_merge_denominator": len(joined),
        "false_split_denominator": len(truth),
        "false_merge_rate": false_merge / len(joined) if joined else None,
        "false_split_rate": false_split / len(truth) if truth else None,
    }


def _matrix(left: Mapping[str, str], right: Mapping[str, str]) -> dict:
    left_columns, right_columns = set(left.values()), set(right.values())
    columns = sorted(left_columns | right_columns)
    return {
        "columns": columns,
        "rows": [{"release": release, "values": [int(column in occupied) for column in columns]}
                 for release, occupied in (("left", left_columns), ("right", right_columns))],
        "dimensions": [2, len(columns)],
        "occupied_cells": len(left_columns) + len(right_columns),
        "total_cells": 2 * len(columns),
        "row_occupied_cells": {"left": len(left_columns), "right": len(right_columns)},
        "shared_columns": len(left_columns & right_columns),
        "left_only_columns": len(left_columns - right_columns),
        "right_only_columns": len(right_columns - left_columns),
    }


def evaluate_release_models(
    left: Mapping[str, IndependentTranscript],
    right: Mapping[str, IndependentTranscript],
    left_form_ids: Mapping[str, str],
    right_form_ids: Mapping[str, str],
) -> dict:
    """Score four equality joins without expanding unrelated record pairs.

    Every input model needs one nonempty form ID. Wrong-but-present form IDs are
    scored as errors rather than silently corrected. Exact ID syntax, reference
    contexts and digests are verified by the experiment harness, not this scorer.
    Repeated structures with distinct names are retained, giving all many-to-many
    cross-release pairs. A name mapping cannot represent duplicate input keys;
    the independent GTF reader must reject conflicting names before this call.
    """
    left_coordinates = _validate_models(left, "left")
    right_coordinates = _validate_models(right, "right")
    left_forms = _validate_forms(left_form_ids, left_coordinates, "left")
    right_forms = _validate_forms(right_form_ids, right_coordinates, "right")
    left_keys = {
        "full_id": {identifier: identifier for identifier in left_coordinates},
        "stable_id": {identifier: stable_accession(identifier) for identifier in left_coordinates},
        "coordinates": left_coordinates,
        "txid": left_forms,
    }
    right_keys = {
        "full_id": {identifier: identifier for identifier in right_coordinates},
        "stable_id": {identifier: stable_accession(identifier) for identifier in right_coordinates},
        "coordinates": right_coordinates,
        "txid": right_forms,
    }
    joined = {method: _joined_pairs(left_keys[method], right_keys[method]) for method in METHODS}
    truth = joined["coordinates"]
    strata = {pair: _stratum(pair, left_coordinates, right_coordinates)
              for pair in set().union(*joined.values())}
    truth_by_stratum = {stratum: {pair for pair in truth if strata[pair] == stratum}
                        for stratum in STRATA[1:]}
    methods = {}
    for method in METHODS:
        methods[method] = {"all": _metrics(joined[method], truth)}
        for stratum in STRATA[1:]:
            selected = {pair for pair in joined[method] if strata[pair] == stratum}
            methods[method][stratum] = _metrics(selected, truth_by_stratum[stratum])
    name_change_counts = {
        "exact_full_id": len(truth & joined["full_id"]),
        "version_only": len((truth & joined["stable_id"]) - joined["full_id"]),
        "stable_accession_changed": len(truth - joined["stable_id"]),
        "same_full_id_different_structure": len(joined["full_id"] - truth),
        "same_stable_id_different_structure": len(joined["stable_id"] - truth),
    }
    pairs = []
    for pair in sorted(strata):
        same_coordinates = pair in truth
        same_full = pair in joined["full_id"]
        same_stable = pair in joined["stable_id"]
        if same_coordinates:
            category = "exact_full_id" if same_full else "version_only" if same_stable else "stable_accession_changed"
        else:
            category = ("same_full_id_different_structure" if same_full else
                        "same_stable_id_different_structure" if same_stable else
                        "txid_only_different_structure")
        pairs.append({
            "left_id": pair[0], "right_id": pair[1],
            "left_form_id": left_forms[pair[0]], "right_form_id": right_forms[pair[1]],
            "same_coordinates": same_coordinates, "same_full_id": same_full,
            "same_stable_id": same_stable, "same_txid": pair in joined["txid"],
            "stratum": strata[pair], "category": category,
        })
    observations = {}
    for release, coordinates in (("left", left_coordinates), ("right", right_coordinates)):
        multi = sum(len(key[2]) > 1 for key in coordinates.values())
        observations[release] = {
            "records": len(coordinates), "multi_exon": multi,
            "single_exon": len(coordinates) - multi,
            "nonmatching_stable_id_pattern": sum(_STABLE_ID.fullmatch(identifier) is None for identifier in coordinates),
            "missing_form_ids": 0,
        }
    matrices = {}
    for method in METHODS:
        if method == "coordinates":
            columns_left = {identifier: json.dumps(key, ensure_ascii=False, separators=(",", ":"))
                            for identifier, key in left_coordinates.items()}
            columns_right = {identifier: json.dumps(key, ensure_ascii=False, separators=(",", ":"))
                             for identifier, key in right_coordinates.items()}
        else:
            columns_left, columns_right = left_keys[method], right_keys[method]
        matrices[method] = _matrix(columns_left, columns_right)
    return {
        "schema_version": SCHEMA_VERSION, "observations": observations,
        "methods": methods, "name_change_counts": name_change_counts,
        "pairs": pairs, "matrices": matrices,
    }
