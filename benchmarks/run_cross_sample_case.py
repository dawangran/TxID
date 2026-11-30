#!/usr/bin/env python3
"""Execute the predeclared second biological replicate without changing old runs.

The complete FASTQ must already be downloaded; official size and MD5 are checked
before the first million records are selected. Stages create new files only.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from benchmarks.run_masked_reference_case import (
    ANNOTATION_SHA, REFERENCE_SHA, file_record, run_logged, select_reads, write_json,
)
from benchmarks.independent_identity import sha256_file

ACCESSION = "ENCFF212HLP"
SOURCE_BYTES = 632603601
SOURCE_MD5 = "136a37a9502ce98d722b23891322e523"
READS = 1000000


def validate_replicates(first, second):
    """Check declared biology before processing reads, without inspecting outcomes."""
    rows = []
    for expected, number, data in (("ENCFF105WIJ", 1, first), (ACCESSION, 2, second)):
        rep = data["replicate"]
        lib = rep["library"]
        if (data["accession"] != expected or data["biological_replicates"] != [number]
                or rep["biological_replicate_number"] != number
                or data["dataset"] != "/experiments/ENCSR309IKK/"
                or data["file_format"] != "fastq" or data["output_type"] != "reads"):
            raise ValueError("unexpected accession/biological replicate/dataset/read format")
        rows.append(dict(accession=expected, biological_replicate=number,
                         technical_replicate=rep["technical_replicate_number"],
                         library=lib["accession"], biosample=lib["biosample"],
                         dataset=data["dataset"], bytes=data["file_size"], md5=data["md5sum"]))
    if rows[0]["library"] == rows[1]["library"] or rows[0]["biosample"] == rows[1]["biosample"]:
        raise ValueError("distinct libraries and biosamples are required")
    if rows[1]["bytes"] != SOURCE_BYTES or rows[1]["md5"] != SOURCE_MD5:
        raise ValueError("official second-file checksum/size differs from the locked input")
    return rows


def verify_source(path, expected_size=SOURCE_BYTES, expected_md5=SOURCE_MD5):
    """Reject truncated or substituted source FASTQ before any read selection."""
    path = Path(path)
    if path.stat().st_size != expected_size:
        raise ValueError("complete source byte count differs")
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != expected_md5:
        raise ValueError("complete source MD5 differs")
    return dict(file_record(path), md5=digest.hexdigest())


def prepare(args):
    out = args.output.resolve()
    protocol = out.parent / "plan/experiment-protocol.md"
    if not protocol.is_file():
        raise ValueError("write and lock protocol before preparation")
    if (out / "inputs/prepared.json").exists() or (out / "source").exists():
        raise ValueError("refusing to overwrite a prepared run")
    rows = validate_replicates(*[json.loads(p.read_text()) for p in args.metadata])
    source = verify_source(args.reads)
    prior = json.loads(args.prior.read_text())
    for entry in [prior["reference"], prior["mask"]["input"], *prior["frozen_sources"]]:
        if sha256_file(entry["path"]) != entry["sha256"]:
            raise ValueError(f"prior frozen input changed: {entry['path']}")
    if prior["reference"]["sha256"] != REFERENCE_SHA or prior["mask"]["input"]["sha256"] != ANNOTATION_SHA:
        raise ValueError("reference or annotation does not match the locked protocol")
    runtime = out / "source/runtime"
    old_root = args.prior.resolve().parent.parent / "source/runtime"
    snapshots = []
    for item in prior["frozen_sources"]:
        original = Path(item["path"])
        target = runtime / original.relative_to(old_root)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(original, target)
        snapshots.append(file_record(target))
    for path in (Path(__file__), ROOT / "tests/test_cross_sample_case.py"):
        target = runtime / path.relative_to(ROOT)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        snapshots.append(file_record(target))
    inputs = out / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    annotation = inputs / "gencode-v29.identity.chr22.gtf"
    with annotation.open("xb") as destination, Path(prior["mask"]["input"]["path"]).open("rb") as handle:
        shutil.copyfileobj(handle, destination)
    selected = inputs / f"{ACCESSION}.first{READS}.fastq.gz"
    bases = select_reads(args.reads, selected, READS)
    record = dict(schema="txid.cross-sample-preparation.v1", accession=ACCESSION,
        selection=f"first {READS} complete FASTQ records in file order", reads=READS,
        bases=bases, region="chr22", primary_alignment_exclusion_mask=2308,
        reference_sha256=REFERENCE_SHA, source=source, selected=file_record(selected),
        reference=prior["reference"], annotation=file_record(annotation),
        protocol=file_record(protocol), frozen_sources=snapshots,
        metadata=[file_record(p) for p in args.metadata], biological_replicates=rows,
        biological_scope="two isogenic WTC11 biological replicates, not different donors",
        environment={"python":sys.executable, "python_version":sys.version})
    write_json(inputs / "prepared.json", record)
    print(json.dumps(dict(prepared=True, reads=READS, bases=bases)))


def verified(out):
    record = json.loads((out / "inputs/prepared.json").read_text())
    for item in [record["protocol"], record["selected"], record["reference"], record["annotation"],
                 *record["metadata"], *record["frozen_sources"]]:
        if sha256_file(item["path"]) != item["sha256"]:
            raise ValueError(f"frozen file changed: {item['path']}")
    return record


def align(args):
    out = args.output.resolve()
    record = verified(out)
    directory = out / "alignment"
    directory.mkdir(exist_ok=False)
    bam = directory / "whole-genome.bam"
    argv = [sys.executable, out / "source/runtime/workflows/publication_benchmark/scripts/align_reads.py",
            "--reference", record["reference"]["path"], "--reads", record["selected"]["path"],
            "--read-type", "pacbio_ccs", "--bam", bam, "--bai", str(bam)+".bai",
            "--flagstat", directory / "flagstat.txt", "--run-json", directory / "run.json", "--threads", "8"]
    if run_logged(argv, out / "logs/alignment"):
        raise ValueError("alignment failed; logs retained")
    chr_bam = directory / "chr22.primary.bam"
    for name, command in [("select-chr22", ["samtools", "view", "-bh", "-F", "2308", "-o", chr_bam, bam, "chr22"]),
                          ("index-chr22", ["samtools", "index", chr_bam])]:
        if run_logged(command, out / "logs" / name):
            raise ValueError(f"{name} failed")
    count = int(subprocess.check_output(["samtools", "view", "-c", str(chr_bam)], text=True).strip())
    write_json(directory / "selection.json", dict(chr22_primary_alignments=count,
        chr22_bam_sha256=sha256_file(chr_bam), bam=file_record(chr_bam)))
    print(json.dumps(dict(aligned=True, chr22_primary_alignments=count)))


def call(args):
    out = args.output.resolve()
    record = verified(out)
    alignment = json.loads((out / "alignment/selection.json").read_text())
    if sha256_file(alignment["bam"]["path"]) != alignment["chr22_bam_sha256"]:
        raise ValueError("alignment BAM changed")
    (out / "callers").mkdir(exist_ok=False)
    tasks = []
    for caller in ("isoquant", "stringtie"):
        argv = [sys.executable, out / "source/runtime/workflows/publication_benchmark/scripts/run_caller.py",
                "--caller", caller, "--dataset", f"{ACCESSION}_first{READS}_chr22",
                "--reference", record["reference"]["path"], "--annotation", record["annotation"]["path"],
                "--bam", alignment["bam"]["path"], "--read-type", "pacbio_ccs",
                "--output-gtf", out / f"callers/{caller}.gtf", "--work-dir", out / f"callers/{caller}",
                "--run-json", out / f"callers/{caller}.run.json", "--threads", "4"]
        if caller == "isoquant":
            argv.append("--infer-annotation-meta-features")
        tasks.append((caller, argv))
    write_json(out / "inputs/caller-plan.json", dict(protocol=record["protocol"],
        tasks=[dict(caller=c, argv=list(map(str,a))) for c,a in tasks]))
    with ThreadPoolExecutor(max_workers=2) as pool:
        exits = list(pool.map(lambda item: run_logged(item[1], out / "logs" / item[0]), tasks))
    selection = {key:record[key] for key in ("accession", "selection", "reads", "region",
                 "primary_alignment_exclusion_mask", "reference_sha256")}
    selection.update(alignment, annotation_sha256=record["annotation"]["sha256"],
                     caller_exit_codes=dict(zip([x[0] for x in tasks], exits)))
    write_json(out / "inputs/selection.json", selection)
    if any(exits):
        raise ValueError(f"caller failures {exits}; logs retained; do not retune")
    print(json.dumps(dict(caller_exit_codes=exits)))


def evaluate(args):
    out = args.output.resolve()
    record = verified(out)
    argv = [sys.executable, out / "source/runtime/benchmarks/evaluate_real_interop.py",
            "--case-dir", out, "--reference", record["reference"]["path"],
            "--sample", f"{ACCESSION}_first{READS}_chr22"]
    if run_logged(argv, out / "logs/evaluation"):
        raise ValueError("evaluation failed; retained logs")
    print(json.dumps(dict(evaluated=True)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "align", "call", "evaluate"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reads", type=Path)
    parser.add_argument("--prior", type=Path)
    parser.add_argument("--metadata", type=Path, nargs=2)
    args = parser.parse_args()
    if args.stage == "prepare" and not all((args.reads, args.prior, args.metadata)):
        parser.error("prepare requires --reads, --prior and two --metadata files")
    globals()[args.stage](args)


if __name__ == "__main__":
    main()
