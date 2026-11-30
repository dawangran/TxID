# Historical benchmark comparisons

For the 0.1.3 two-replicate catalog comparison, see the [current benchmark guide](../benchmark.md).

## Structural simulation

The [recorded summary](../../benchmarks/results/simulation-summary.json) identifies
the original run as TxID 0.1.0. To repeat the simulation with the current
checkout, run from the repository root and write results to a fresh directory.

```sh
simulation_root=$(mktemp -d)
PYTHONPATH=src python benchmarks/run_simulation.py \
  --seed 20260730 --transcripts 120 --samples 6 --tools 4 \
  --artifact-rate 0.05 --output-dir "$simulation_root/results" \
  --work-dir "$simulation_root/work"
```

The simulation serialized known structures in caller-like GTF and GFF3 formats.
One-base boundary perturbations were applied with probability 0.05. The
2,511 observations yielded 190 exact forms. Grouping by emitted structure gave
22,720 eligible pairs for false splits, and grouping by assigned form gave
22,720 for false merges. Both error counts were zero. The original upstream
names split all same-structure pairs. Grouping by those names produced 2,511
matrix columns, compared with 190 after grouping by exact form. Under the two
simulated annotation contexts, 109 observations retained their exact TxIDs and
22 changed classification. The TxID 0.1.3 rerun in the compendium reports
the same structural counts.

The original 0.1.0 run took approximately 3.5 s with 5.47 MiB peak Python-traced
memory on the development host. Its identity-only throughput measurements reused
the same models at different input sizes to measure scaling.

Identity-only resampling covered 120, 240 and 480 models at approximately 11,191, 11,422 and 11,368 models per second, respectively.

## Fixed-model external comparison

The 31 July 2026 comparison used TxID 0.1.0, gffcompare 0.12.10,
isoSeQL 1.0.1 (revision `25d9366d8b236d3b912e62dcd2c267fe6df31a4c`)
and TALON 6.0.1 with PyRanges 0.0.129 and Python 3.7.12. The 24
truth-labelled datasets contained 2,511 observations, 190 complete emitted
forms and 162 multi-exon splice chains. The caller-like names describe
synthetic input serializations.

Start in the repository root using Bash on Linux with GNU time. Supply the
absolute executable path in `TXID_GFFCOMPARE`, the isoSeQL source directory
in `TXID_ISOSEQL_SOURCE` and the interpreter for that tool in
`TXID_ISOSEQL_PYTHON`. The three TALON commands must be available on `PATH`.
Run the Python benchmark scripts with Python 3.10 or later. The commands use a
fresh workspace and an archived 0.1.0 checkout because the historical evaluator
labels its results with the original software versions and execution date.

```bash
comparison_root=$(mktemp -d)
TXID_EXTERNAL_INPUTS="$comparison_root/inputs"
TXID_EXTERNAL_RUNS="$comparison_root/runs"
mkdir "$comparison_root/source"
git archive 5fd9429 src benchmarks schemas | tar -x -C "$comparison_root/source"
cd "$comparison_root/source"

PYTHONPATH=src python benchmarks/prepare_external_comparison.py \
  --output-dir "$TXID_EXTERNAL_INPUTS" --work-dir "$comparison_root/work"
(cd "$TXID_EXTERNAL_INPUTS" && sha256sum --check SHA256SUMS)
```

### gffcompare

Compare all 24 query GTFs with the same reference, once in sorted order and
once after a seeded permutation. The evaluator also reads a GNU time report
for the gffcompare executable. The timing invocation repeats the sorted
command with its own output prefix.

```bash
for order in sorted shuffled; do
  python benchmarks/run_gffcompare_comparison.py \
    --bundle "$TXID_EXTERNAL_INPUTS" --gffcompare "$TXID_GFFCOMPARE" \
    --output "$TXID_EXTERNAL_RUNS/gffcompare/replicate-$order" --order "$order"
done

python - "$TXID_EXTERNAL_RUNS/gffcompare" <<'PYTIME'
import json
import os
from pathlib import Path
import subprocess
import sys

run = Path(sys.argv[1])
command = json.loads((run / "replicate-sorted/run.json").read_text())["command"]
command[command.index("-o") + 1] = str(run / "timed")
subprocess.run(["/usr/bin/time", "-v", "-o", str(run / "time.txt"), *command],
               env={**os.environ, "LC_ALL": "C"}, check=True)
PYTIME
```

### isoSeQL

Ingest one set of SQANTI3-format classification and genePred fixtures per
dataset into a shared database. Each import order gets a fresh database. The
test measures ingestion of the fixtures and excludes SQANTI3 processing.

```bash
for order in sorted shuffled; do
  python benchmarks/run_isoseql_comparison.py \
    --bundle "$TXID_EXTERNAL_INPUTS" --isoseql-source "$TXID_ISOSEQL_SOURCE" \
    --python "$TXID_ISOSEQL_PYTHON" --output "$TXID_EXTERNAL_RUNS/isoseql/$order" \
    --order "$order"
done
```

### TALON

Initialize one shared database per order and annotate the 24 oriented
exact-match SAM inputs. The evaluator reads separate timings for initialization,
annotation and abundance export.

```bash
for order in sorted shuffled; do
  TXID_TALON_RUN="$TXID_EXTERNAL_RUNS/talon/$order-real"
  mkdir -p "$TXID_TALON_RUN"
  config="$TXID_EXTERNAL_INPUTS/talon-config.csv"
  if [ "$order" = shuffled ]; then
    config="$TXID_EXTERNAL_INPUTS/talon-config-shuffled.csv"
  fi

  LC_ALL=C /usr/bin/time -v -o "$TXID_TALON_RUN/init.time" talon_initialize_database \
    --f "$TXID_EXTERNAL_INPUTS/reference.gtf" \
    --g TxID-simulation-v1 --a ref-v1 --idprefix TXSIM \
    --o "$TXID_TALON_RUN/shared"

  LC_ALL=C /usr/bin/time -v -o "$TXID_TALON_RUN/run.time" talon \
    --f "$config" --db "$TXID_TALON_RUN/shared.db" \
    --build TxID-simulation-v1 --threads 4 \
    --cov 0.9 --identity 0.8 --nsg \
    --tmpDir "$TXID_TALON_RUN/tmp" --verbosity 1 \
    --o "$TXID_TALON_RUN/run"

  LC_ALL=C /usr/bin/time -v -o "$TXID_TALON_RUN/abundance.time" talon_abundance \
    --db "$TXID_TALON_RUN/shared.db" \
    -a ref-v1 -b TxID-simulation-v1 \
    --o "$TXID_TALON_RUN/abundance"
done
```

### Evaluate the partitions

```bash
python benchmarks/evaluate_external_comparison.py \
  --bundle "$TXID_EXTERNAL_INPUTS" --runs "$TXID_EXTERNAL_RUNS" \
  --output "$comparison_root/results"
```

The recorded July comparisons used the exact emitted form as their target.

| Workflow | Exact-form columns | False-split rate | False-merge rate | Partition stable after shuffle |
|---|---:|---:|---:|---|
| TxID | 190 | 0 | 0 | yes |
| gffcompare | 180 | 0 | 0.015043 | yes |
| isoSeQL | 190 | 0 | 0 | yes |
| TALON | 180 | 0 | 0.015043 | yes |

gffcompare and TALON merged exact-end variants under their tested semantics. All
three external workflows recovered the 162 multi-exon splice-chain partition
without false splits or merges. Core-stage wall time and peak RSS were 0.03 s and
8.68 MiB for gffcompare, 1.23 s and 13.31 MiB for isoSeQL ingestion, and 2.68 s
and 87.94 MiB for TALON annotation. Each timing covers the work of its respective stage.

The TALON measurements cover annotation, with initialization and abundance
export timed separately. The isoSeQL ingestion measurement used prepared
fixtures and excluded SQANTI3 processing.

## Synthetic read workflow, July 2026

The [Snakemake workflow](../../workflows/publication_benchmark/README.md) implements
the separate [benchmark protocol](../design/benchmark-protocol.md). Its Tier-0
integration run invoked IsoQuant, FLAIR, StringTie, TALON, gffcompare, SQANTI3,
isoSeQL and TxID 0.1.0 on sequence-backed synthetic reads. The public WTC11
triplicate template in that workflow is disabled and requires separate input
staging. Execution details and the scope of those results are in the
[Tier-0 report](publication-smoke-2026-07-31.md).
