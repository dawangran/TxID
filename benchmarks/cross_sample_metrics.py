#!/usr/bin/env python3
"""Replay two-sample presence and join metrics from compact, checked inputs.

Coordinates are the truth; production IDs are verified against a separately
implemented oracle. Missing aliases never join. No abundance is estimated.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from benchmarks.independent_identity import IndependentTranscript, read_gtf_models, sha256_file
from benchmarks.masked_reference_metrics import (
    form_coordinate, chain_coordinate, read_raw_alias_attributes, carried_reference_aliases,
)


def compact(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def write_tsv(path, fields, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


@dataclass(frozen=True)
class Observation:
    sample: str
    caller: str
    model: IndependentTranscript
    aliases: frozenset[str]
    form_id: str
    chain_id: str

    @property
    def name(self):
        return self.model.transcript_id

    @property
    def provenance(self):
        return self.sample, self.caller, self.name


def keys(obs, policy, layer="form"):
    if policy == "coordinate":
        return form_coordinate(obs.model) if layer == "form" else chain_coordinate(obs.model)
    if policy == "txid":
        return obs.form_id if layer == "form" else obs.chain_id
    if policy == "raw_name":
        return obs.name
    if policy == "qualified_name":
        return obs.provenance
    if policy == "reference_alias_set":
        return ("aliases", tuple(sorted(obs.aliases))) if obs.aliases else ("unaliased", obs.provenance)
    raise ValueError(f"unknown key policy {policy}")


def pair_scores(left, right, policy, layer="form"):
    """Every Cartesian observation pair counted once, including multi-alias joins."""
    if layer == "chain" and any(not o.chain_id for o in [*left, *right]):
        raise ValueError("single-exon observations have no multi-exon chain identity")
    counts = dict(equal_coordinate_pairs=0, joined_pairs=0, correctly_joined_pairs=0)
    for a in left:
        for b in right:
            equal = keys(a, "coordinate", layer) == keys(b, "coordinate", layer)
            joined = bool(a.aliases & b.aliases) if policy == "any_reference_alias" else keys(a, policy, layer) == keys(b, policy, layer)
            counts["equal_coordinate_pairs"] += equal
            counts["joined_pairs"] += joined
            counts["correctly_joined_pairs"] += equal and joined
    counts["false_merge_pairs"] = counts["joined_pairs"] - counts["correctly_joined_pairs"]
    counts["false_split_pairs"] = counts["equal_coordinate_pairs"] - counts["correctly_joined_pairs"]
    counts["false_merge_denominator"] = counts["joined_pairs"]
    counts["false_split_denominator"] = counts["equal_coordinate_pairs"]
    for kind in ("merge", "split"):
        den = counts[f"false_{kind}_denominator"]
        counts[f"false_{kind}_rate"] = counts[f"false_{kind}_pairs"] / den if den else None
    return counts


def matrix_data(observations, samples, policy, layer="form", *, row_kind="sample", row_domain=None):
    rows = sorted(samples) if row_kind == "sample" else sorted(row_domain if row_domain is not None else {(o.sample, o.caller) for o in observations})
    sets = {r: set() for r in rows}
    for obs in observations:
        row = obs.sample if row_kind == "sample" else (obs.sample, obs.caller)
        value = keys(obs, policy, layer)
        if value is None or value == "":
            raise ValueError("empty structural key in selected identity layer")
        sets[row].add(value)
    columns = sorted(set().union(*sets.values()), key=compact)
    occupied = sum(len(v) for v in sets.values())
    metric = dict(rows=len(rows), columns=len(columns), occupied_cells=occupied,
                  shared_columns=len(set.intersection(*sets.values())) if sets else 0,
                  sparsity=1 - occupied / (len(rows)*len(columns)) if rows and columns else None)
    return rows, columns, sets, metric


def load_observations(manifest_path):
    manifest_path = Path(manifest_path).resolve()
    manifest = json.loads(manifest_path.read_text())
    def checked(record):
        path = (manifest_path.parent / record["path"]).resolve()
        if sha256_file(path) != record["sha256"]:
            raise ValueError(f"input checksum differs: {record['path']}")
        return path
    reference = read_gtf_models(checked(manifest["annotation"]))
    fingerprint = manifest["assembly_fingerprint"]
    observations, seen = [], set()
    inputs = manifest["inputs"]
    if len(inputs) != 4 or len({r["sample"] for r in inputs}) != 2 or {r["caller"] for r in inputs} != {"isoquant", "stringtie"}:
        raise ValueError("expected two biological samples by two callers")
    for entry in inputs:
        group = entry["sample"], entry["caller"]
        if group in seen:
            raise ValueError("duplicate sample/caller input")
        seen.add(group)
        gtf = checked(entry["gtf"])
        models = read_gtf_models(gtf)
        raw = read_raw_alias_attributes(gtf, models)
        with checked(entry["mapping"]).open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        mappings = {r["original_transcript_id"]: r for r in rows}
        if len(mappings) != len(rows) or set(mappings) != set(models):
            raise ValueError("production mapping observation set differs from GTF")
        for name, model in sorted(models.items()):
            row = mappings[name]
            identity = model.identity(fingerprint)
            form = identity["form"]["public_id"]
            chain = identity["splice_chain"]["public_id"] if identity["splice_chain"] else ""
            if row["txid_form"] != form or row["txid_sc"] != chain:
                raise ValueError("production mapping differs from independent exact identity")
            if row["sample"] != entry["registry_sample"] or row["tool"] != entry["caller"]:
                raise ValueError("production mapping provenance mismatch")
            observations.append(Observation(*group, model,
                frozenset(carried_reference_aliases(raw[name], set(reference))), form, chain))
    return manifest, reference, sorted(observations, key=lambda o:o.provenance)


def evaluate(manifest_path, output):
    manifest, reference, obs = load_observations(manifest_path)
    output = Path(output)
    if output.exists():
        raise ValueError("refusing to overwrite existing metrics")
    output.mkdir(parents=True)
    samples = sorted({o.sample for o in obs})
    reference_forms = {form_coordinate(m) for m in reference.values()}
    reference_chains = {chain_coordinate(m) for m in reference.values() if len(m.exons)>1}
    evidence = []
    for o in obs:
        ident = o.model.identity(manifest["assembly_fingerprint"])
        evidence.append(dict(sample=o.sample, caller=o.caller, original_transcript_id=o.name,
            contig=o.model.contig, strand=o.model.strand, exons_json=compact(o.model.exons),
            form_id=o.form_id, splice_chain_id=o.chain_id, aliases_json=compact(sorted(o.aliases)),
            in_reference=int(form_coordinate(o.model) in reference_forms),
            form_canonical_json=ident["form"]["canonical_json"], form_full_digest=ident["form"]["full_digest"],
            chain_canonical_json=ident["splice_chain"]["canonical_json"] if ident["splice_chain"] else "",
            chain_full_digest=ident["splice_chain"]["full_digest"] if ident["splice_chain"] else ""))
    write_tsv(output/"observation-evidence.tsv", list(evidence[0]), evidence)
    pairs, matrices, shared, group_counts = [], [], [], []
    policies = ["raw_name", "qualified_name", "reference_alias_set", "coordinate", "txid"]
    for grouping in ("isoquant", "stringtie", "union_of_callers"):
        for layer in ("form", "chain"):
            selected = [o for o in obs if (grouping == "union_of_callers" or o.caller == grouping)
                        and (layer == "form" or o.chain_id)]
            sides = [[o for o in selected if o.sample == s] for s in samples]
            for policy in (policies if layer == "form" else ["coordinate", "txid"]):
                scores = pair_scores(*sides, policy, layer)
                if policy in ("txid", "coordinate") and (scores["false_merge_pairs"] or scores["false_split_pairs"]):
                    raise ValueError("exact structural key fails coordinate truth")
                pairs.append(dict(grouping=grouping, layer=layer, policy=policy, **scores))
                row_labels, cols, sets, metric = matrix_data(selected, samples, policy, layer)
                labels = {c: c if policy == "txid" else compact(c) for c in cols}
                write_tsv(output/f"{grouping}.{layer}.{policy}.matrix.tsv", ["sample", *labels.values()],
                    [{"sample": r, **{labels[c]:int(c in sets[r]) for c in cols}} for r in row_labels])
                matrices.append(dict(grouping=grouping, layer=layer, policy=policy, **metric))
            if layer == "form":
                pairs.append(dict(grouping=grouping, layer=layer, policy="any_reference_alias", **pair_scores(*sides,"any_reference_alias",layer)))
            grouped = []
            for side in sides:
                index = defaultdict(list)
                for o in side:
                    index[keys(o,"coordinate",layer)].append(o)
                grouped.append(index)
            common = set(grouped[0]) & set(grouped[1])
            refkeys = reference_forms if layer == "form" else reference_chains
            unannotated = common-refkeys
            no_alias = 0
            for key in sorted(common, key=compact):
                a, b = (index[key] for index in grouped)
                aliases = [set().union(*(o.aliases for o in side)) for side in (a,b)]
                common_alias = aliases[0] & aliases[1]
                no_alias += int(key in unannotated and not common_alias)
                shared.append(dict(grouping=grouping,layer=layer,coordinate_json=compact(key),
                    in_reference=int(key in refkeys), no_common_alias=int(not common_alias),
                    left_observations=len(a),right_observations=len(b),record_pairs=len(a)*len(b),
                    common_aliases_json=compact(sorted(common_alias)),
                    left_records_json=compact([o.provenance for o in a]),right_records_json=compact([o.provenance for o in b])))
            group_counts.append(dict(grouping=grouping,layer=layer,left_observations=len(sides[0]),
                right_observations=len(sides[1]),left_distinct=len(grouped[0]),right_distinct=len(grouped[1]),
                shared_distinct=len(common),union_distinct=len(set(grouped[0])|set(grouped[1])),
                shared_reference_absent=len(unannotated),shared_reference_absent_no_common_alias=no_alias))
    # Expose all four caller outputs without treating them as biological replicates.
    for layer in ("form","chain"):
        selected = [o for o in obs if layer == "form" or o.chain_id]
        rows, cols, sets, metric = matrix_data(selected,samples,"txid",layer,row_kind="sample_caller",
            row_domain={(o.sample,o.caller) for o in obs})
        write_tsv(output/f"sample-caller.{layer}.txid.matrix.tsv",["sample","caller",*cols],
            [dict(sample=r[0],caller=r[1],**{c:int(c in sets[r]) for c in cols}) for r in rows])
    shared_fields = ["grouping","layer","coordinate_json","in_reference","no_common_alias",
                     "left_observations","right_observations","record_pairs","common_aliases_json",
                     "left_records_json","right_records_json"]
    for name,data in [("pair_metrics",pairs),("matrix_metrics",matrices),("shared_structures",shared),("structural_summary",group_counts)]:
        clean = [{k:"NA" if v is None else v for k,v in r.items()} for r in data]
        write_tsv(output/f"{name}.tsv",list(data[0]) if data else shared_fields,clean)
    result = dict(schema="txid.cross-sample-metrics.v1",valid=True,assembly_fingerprint=manifest["assembly_fingerprint"],
        samples=samples,observations=len(obs),groups=group_counts,pair_metrics=pairs,matrix_metrics=matrices,
        scope="Two biological replicates of WTC11, two callers, chr22, first one million reads each. Binary emitted-model presence; no abundance/discovery/biological-truth inference.",
        baseline_policy="Reference-alias-set matrices use the full carried nonempty set or an observation-unique missing-alias fallback. Any-common-alias pair joins are reported separately; no transitive grouping.",
        artifacts={p.name:sha256_file(p) for p in sorted(output.glob("*.tsv"))})
    with (output/"summary.json").open("x") as handle:
        json.dump(result,handle,sort_keys=True,indent=2);handle.write("\n")
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    result=evaluate(args.manifest,args.output)
    print(json.dumps({"valid":result["valid"],"observations":result["observations"],"groups":result["groups"]},sort_keys=True))


if __name__ == "__main__":
    main()
