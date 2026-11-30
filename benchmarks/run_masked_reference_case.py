#!/usr/bin/env python3
"""Prelocked full/masked annotation case; preserves all prior experiment outputs."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from benchmarks.independent_identity import _attributes, read_gtf_models, sha256_file

SALT = b"txid-reference-mask-v1:20261013\n"
SOURCE_SHA = "a335dc75d3356e6e16dc1097f856a050b1f3d978732935ab5b6b0f14848a3427"
ANNOTATION_SHA = "3b20a34e6b9d708ba6f3056c042768270e6b8fc6cc236d9ad7a3c164b14c3b07"
REFERENCE_SHA = "9cce8b926416dd96b152deea85188495b75f7ac8d634cc723a017067be8702b7"
CONDITIONS = ("unmasked", "masked")
CALLERS = ("isoquant", "stringtie")


def write_json(path, data):
    with Path(path).open("x", encoding="utf-8") as handle:
        json.dump(data, handle, ensure_ascii=False, sort_keys=True, indent=2)
        handle.write("\n")


def file_record(path):
    path = Path(path).resolve()
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def canonical_group(model):
    return json.dumps(dict(contig=model.contig, strand=model.strand, exons=model.exons),
                      sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def mask_annotation(annotation, output):
    """Select whole exact-form equivalence classes, independently of all reads."""
    annotation, output = Path(annotation), Path(output)
    if output.exists():
        raise ValueError(f"refusing to reuse mask directory: {output}")
    models = read_gtf_models(annotation)
    groups = defaultdict(list)
    for name, model in models.items():
        groups[canonical_group(model)].append(name)
    ranked = sorted(groups, key=lambda key: (hashlib.sha256(SALT + key.encode()).hexdigest(), key))
    hidden = set(ranked[:len(ranked) // 5])
    hidden_ids = {name for key in hidden for name in groups[key]}
    # Validate the complete identity projection before creating any output.
    retained_lines, hidden_lines = [], []
    for raw in annotation.read_text(encoding="utf-8").splitlines(keepends=True):
        if not raw.strip() or raw.startswith("#"):
            retained_lines.append(raw)
            hidden_lines.append(raw)
            continue
        fields = raw.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[2] not in ("transcript", "exon"):
            raise ValueError("mask requires a transcript/exon-only identity projection")
        attrs = dict(_attributes(fields[8]))
        name = attrs.get("transcript_id")
        if name not in models:
            raise ValueError("projection row has no valid transcript model")
        (hidden_lines if name in hidden_ids else retained_lines).append(raw)
    output.mkdir(parents=True, exist_ok=False)
    reduced = output / "masked.gtf"
    held = output / "held-out-transcripts.gtf"
    reduced.write_text("".join(retained_lines), encoding="utf-8")
    held.write_text("".join(hidden_lines), encoding="utf-8")
    manifest = output / "mask-manifest.tsv"
    with manifest.open("x", encoding="utf-8", newline="") as handle:
        columns = ["rank", "canonical_group_json", "rank_sha256", "masked", "transcript_ids_json"]
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for rank, key in enumerate(ranked, 1):
            writer.writerow(dict(rank=rank, canonical_group_json=key,
                rank_sha256=hashlib.sha256(SALT + key.encode()).hexdigest(), masked=int(key in hidden),
                transcript_ids_json=json.dumps(sorted(groups[key]), separators=(",", ":"))))
    reduced_models, held_models = read_gtf_models(reduced), read_gtf_models(held)
    if (set(reduced_models) & set(held_models)
        or set(reduced_models) | set(held_models) != set(models)
        or {canonical_group(m) for m in reduced_models.values()} & hidden):
        raise ValueError("mask partition/alias closure failed")
    result = dict(schema="txid.annotation-mask.v1", salt=SALT.decode(),
        original_records=len(models), original_forms=len(groups),
        held_out_records=len(hidden_ids), held_out_forms=len(hidden),
        retained_records=len(reduced_models), retained_forms=len(groups)-len(hidden),
        input=file_record(annotation), reduced=file_record(reduced), held_out=file_record(held),
        manifest=file_record(manifest))
    write_json(output / "mask-summary.json", result)
    return result


def select_reads(source, target, count):
    """Copy complete first N records to a deterministic gzip; fail on truncation."""
    if count < 1:
        raise ValueError("read count must be positive")
    bases = 0
    with gzip.open(source, "rb") as handle, Path(target).open("xb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
            for number in range(1, count + 1):
                lines = [handle.readline() for _ in range(4)]
                if (not lines[0].startswith(b"@") or not lines[2].startswith(b"+")
                    or not all(line.endswith(b"\n") for line in lines)
                    or len(lines[1].rstrip(b"\r\n")) != len(lines[3].rstrip(b"\r\n"))):
                    raise ValueError(f"invalid/incomplete FASTQ record {number}")
                out.writelines(lines)
                bases += len(lines[1].rstrip(b"\r\n"))
    return bases


def prepare(args):
    out = args.output.resolve()
    protocol = out / "plan/experiment-protocol.md"
    if not protocol.is_file():
        raise ValueError("write and review the experiment protocol before preparation")
    if (out / "inputs").exists() or (out / "source/runtime").exists():
        raise ValueError("refusing to reuse a prepared experiment")
    for path, expected in ((args.reads, SOURCE_SHA), (args.reference, REFERENCE_SHA),
                           (args.annotation, ANNOTATION_SHA)):
        if sha256_file(path) != expected:
            raise ValueError(f"locked source checksum differs: {path}")
    mask = mask_annotation(args.annotation, out / "inputs")
    runtime = out / "source/runtime"
    files = [ROOT / "pyproject.toml", *sorted((ROOT / "src/txid").rglob("*.py")),
             *sorted((ROOT / "schemas").glob("*")), ROOT / "docs/spec/identity-v1.md",
             *[ROOT / "benchmarks" / name for name in
               ("independent_identity.py", "evaluate_real_interop.py", Path(__file__).name)],
             *sorted((ROOT / "workflows/publication_benchmark/scripts").glob("*.py"))]
    snapshots = []
    for path in files:
        if path.is_file():
            target = runtime / path.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
            snapshots.append(file_record(target))
    selected = out / "inputs/ENCFF105WIJ.first1000000.fastq.gz"
    bases = select_reads(args.reads, selected, 1000000)
    selection = dict(accession="ENCFF105WIJ", source=file_record(args.reads),
        url="https://www.encodeproject.org/files/ENCFF105WIJ/@@download/ENCFF105WIJ.fastq.gz",
        selection="first 1000000 complete FASTQ records in file order", reads=1000000,
        bases=bases, selected=file_record(selected), reference=file_record(args.reference),
        reference_sha256=REFERENCE_SHA, region="chr22", primary_alignment_exclusion_mask=2308,
        protocol=file_record(protocol), mask=mask, frozen_sources=snapshots,
        prepared_unix=time.time())
    write_json(out / "inputs/prepared.json", selection)
    for condition in CONDITIONS:
        directory = out / "conditions" / condition
        (directory / "inputs").mkdir(parents=True, exist_ok=False)
        source = args.annotation if condition == "unmasked" else out / "inputs/masked.gtf"
        shutil.copyfile(source, directory / "inputs/gencode-v29.identity.chr22.gtf")
    print(json.dumps({"prepared": True, "held_out_forms": mask["held_out_forms"], "reads": 1000000}))


def verify_prepared(out):
    record = json.loads((out / "inputs/prepared.json").read_text())
    for item in [record["protocol"], record["selected"], record["reference"],
                 record["mask"]["reduced"], record["mask"]["held_out"],
                 record["mask"]["manifest"], *record["frozen_sources"]]:
        if sha256_file(item["path"]) != item["sha256"]:
            raise ValueError(f"prepared file changed: {item['path']}")
    for condition in CONDITIONS:
        path = out / "conditions" / condition / "inputs/gencode-v29.identity.chr22.gtf"
        expected = record["mask"]["input" if condition == "unmasked" else "reduced"]["sha256"]
        if sha256_file(path) != expected:
            raise ValueError(f"condition annotation changed: {condition}")
    return record


def run_logged(argv, prefix):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    started = time.time()
    with prefix.with_suffix(".stdout.log").open("xb") as stdout, prefix.with_suffix(".stderr.log").open("xb") as stderr:
        result = subprocess.run(list(map(str, argv)), stdout=stdout, stderr=stderr, check=False)
    write_json(prefix.with_suffix(".json"), dict(argv=list(map(str, argv)), returncode=result.returncode,
        started_unix=started, elapsed_seconds=time.time()-started))
    return result.returncode


def align(args):
    out = args.output.resolve()
    record = verify_prepared(out)
    directory = out / "alignment"
    directory.mkdir(exist_ok=False)
    bam = directory / "whole-genome.bam"
    argv = [sys.executable, out / "source/runtime/workflows/publication_benchmark/scripts/align_reads.py",
            "--reference", record["reference"]["path"], "--reads", record["selected"]["path"],
            "--read-type", "pacbio_ccs", "--bam", bam, "--bai", str(bam)+".bai",
            "--flagstat", directory / "flagstat.txt", "--run-json", directory / "run.json", "--threads", "8"]
    if run_logged(argv, out / "logs/alignment"):
        raise ValueError("alignment failed; retained logs")
    chr_bam = directory / "chr22.primary.bam"
    for name, command in [("select-chr22", ["samtools", "view", "-bh", "-F", "2308", "-o", chr_bam, bam, "chr22"]),
                          ("index-chr22", ["samtools", "index", chr_bam])]:
        if run_logged(command, out / "logs" / name):
            raise ValueError(f"{name} failed")
    count = int(subprocess.check_output(["samtools", "view", "-c", str(chr_bam)], text=True).strip())
    write_json(directory / "selection.json", dict(chr22_primary_alignments=count,
        chr22_bam_sha256=sha256_file(chr_bam), bam=file_record(chr_bam)))
    print(json.dumps({"aligned": True, "chr22_primary_alignments": count}))


def call(args):
    out = args.output.resolve()
    record = verify_prepared(out)
    alignment = json.loads((out / "alignment/selection.json").read_text())
    if sha256_file(alignment["bam"]["path"]) != alignment["chr22_bam_sha256"]:
        raise ValueError("common BAM checksum changed")
    tasks = []
    for condition in CONDITIONS:
        directory = out / "conditions" / condition
        (directory / "callers").mkdir(exist_ok=False)
        annotation = directory / "inputs/gencode-v29.identity.chr22.gtf"
        for caller in CALLERS:
            argv = [sys.executable, out / "source/runtime/workflows/publication_benchmark/scripts/run_caller.py",
                "--caller", caller, "--dataset", "ENCFF105WIJ_first1000000_chr22", "--reference", record["reference"]["path"],
                "--annotation", annotation, "--bam", alignment["bam"]["path"], "--read-type", "pacbio_ccs",
                "--output-gtf", directory / f"callers/{caller}.gtf", "--work-dir", directory / f"callers/{caller}",
                "--run-json", directory / f"callers/{caller}.run.json", "--threads", "4"]
            if caller == "isoquant":
                argv.append("--infer-annotation-meta-features")
            tasks.append((condition, caller, argv))
    write_json(out / "inputs/caller-plan.json", dict(protocol=record["protocol"],
        mask_manifest=record["mask"]["manifest"], planned_unix=time.time(),
        tasks=[dict(condition=c, caller=t, argv=list(map(str, a))) for c,t,a in tasks]))
    with ThreadPoolExecutor(max_workers=4) as pool:
        exits = list(pool.map(lambda item: run_logged(item[2], out / "logs" / (item[0]+"-"+item[1])), tasks))
    for condition in CONDITIONS:
        directory = out / "conditions" / condition
        selection = {key: record[key] for key in ("accession", "selection", "reads", "region", "primary_alignment_exclusion_mask", "reference_sha256")}
        selection.update(alignment, condition=condition,
            annotation_sha256=sha256_file(directory / "inputs/gencode-v29.identity.chr22.gtf"),
            caller_exit_codes={caller: code for (c,caller,_),code in zip(tasks,exits) if c == condition})
        write_json(directory / "inputs/selection.json", selection)
    if any(exits):
        raise ValueError(f"caller failures {exits}; logs preserved; do not tune parameters")
    print(json.dumps({"caller_exit_codes": exits}))


def evaluate(args):
    out = args.output.resolve()
    record = verify_prepared(out)
    for condition in CONDITIONS:
        argv = [sys.executable, out / "source/runtime/benchmarks/evaluate_real_interop.py",
                "--case-dir", out / "conditions" / condition, "--reference", record["reference"]["path"],
                "--sample", "ENCFF105WIJ_first1000000_chr22"]
        if run_logged(argv, out / "logs" / (condition+"-evaluation")):
            raise ValueError(f"{condition} evaluation failed; inspect retained logs")
    print(json.dumps({"evaluated": True}))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["prepare", "align", "call", "evaluate"])
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--reads", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--annotation", type=Path)
    args = p.parse_args()
    if args.stage == "prepare" and not all((args.reads, args.reference, args.annotation)):
        p.error("prepare requires --reads, --reference and --annotation")
    globals()[args.stage](args)


if __name__ == "__main__":
    main()
