<p align="center">
  <img src="docs/assets/txid-logo.svg" width="360" alt="TxID — transcript identity">
</p>

# TxID

**Deterministic identities for transcript models.**

[![Tests](https://github.com/dawangran/TxID/actions/workflows/tests.yml/badge.svg)](https://github.com/dawangran/TxID/actions/workflows/tests.yml)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-315D80)](pyproject.toml)
[![Research alpha](https://img.shields.io/badge/version-0.1.3%20%7C%20research%20alpha-54766E)](pyproject.toml)
[![BSD 3-Clause](https://img.shields.io/badge/license-BSD--3--Clause-54766E)](LICENSE)

TxID gives the same transcript structure the same identifier across GTF and GFF3
files on the same reference sequence collection. You can process samples in
separate SQLite registries, then join their mapping tables using the exact form
or splice-chain identifier. The mappings retain each model’s sample, caller and
original transcript name.

## Install

From a clone of this repository, install TxID with Python 3.10 or later. The
runtime uses only the standard library.

```bash
git clone https://github.com/dawangran/TxID.git
cd TxID
python -m venv .venv
source .venv/bin/activate
python -m pip install .
txid --version
```

## Quick start

Run these commands from the checkout using the bundled synthetic reference and
caller models. The outputs go into a new temporary directory.

```bash
out=$(mktemp -d)
txid init --db "$out/cohort.sqlite" --fasta examples/minimal/reference.fa \
  --assembly demo --annotation examples/minimal/reference.gtf --annotation-name demo-v1
txid add --db "$out/cohort.sqlite" --input examples/minimal/caller.gtf \
  --sample sample1 --tool demo --annotation-name demo-v1 \
  --output-gtf "$out/models.txid.gtf" --mapping "$out/mapping.tsv"
txid export --db "$out/cohort.sqlite" --catalog "$out/catalog.tsv"
txid validate --db "$out/cohort.sqlite"
head -n 2 "$out/mapping.tsv"
```

This example imports nine transcript models. The rewritten GTF preserves matching
reference names. The mapping TSV connects each original transcript to its exact
keys, and the catalog TSV counts model observations by form. The automated
example also checks repeated imports and plots the models. [Example and expected outputs](examples/minimal/README.md)

## Choose a join key

| Mapping column | What a shared key means |
| --- | --- |
| `txid_form` | Same complete multi-exon form, including both ends (TF1), or the same single-exon interval (SE1). |
| `txid_sc` | Same complete multi-exon intron chain (SC1). Ends can differ. Single-exon models have no splice-chain key. |

Exact keys include the reference fingerprint, contig and strand. Annotation
releases can change a model’s classification while its exact key stays the same.
[Identity specification](docs/spec/identity-v1.md) · [Schemas](schemas/README.md)

## Documentation

- [Installation](docs/installation.md) covers Windows, Conda and the container.
- [Tutorial](docs/tutorial.md) and [CLI reference](docs/cli.md) cover your own files, batch imports, exports and plots.
- [WDL workflows](workflows/README.md) run TxID on multiple annotations.
- [Study and reproduction guide](docs/benchmark.md) documents the two-replicate catalog exchange and its validation.
- [Contributing](CONTRIBUTING.md) explains development, testing and independent conformance checks.

TxID is distributed under the [BSD 3-Clause license](LICENSE). For citation,
record the software version and source commit. [Citation metadata](CITATION.cff)
