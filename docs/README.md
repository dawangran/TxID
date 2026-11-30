# TxID documentation

TxID assigns exact structural identifiers to GTF/GFF3 transcript models within a
validated reference context. Start with installation and the tutorial. Consult
the specification when implementing or checking identifier compatibility.

## Using TxID

| Guide | Contents |
| --- | --- |
| [Installation](installation.md) | Python environment, Conda recipe and container setup. |
| [Minimal example](../examples/minimal/README.md) | A runnable synthetic example with bundled inputs. |
| [Tutorial](tutorial.md) | Initialize a registry, import models, export a catalog and add an annotation release. |
| [CLI reference](cli.md) | Commands, input formats and output fields. |
| [Identity and reference context](identity.md) | Identifier families, reference matching, provenance and interpretation limits. |
| [Multi-add WDL guide (中文)](txid-multi-add-wdl-guide.zh-CN.md) | Import multiple inputs from one tool and annotation context. |
| [Batch WDL guide (中文)](txid-batch-wdl-guide.zh-CN.md) | Import a cohort with per-input provenance. |

## Specification and implementation

- [Identity v1 specification](spec/identity-v1.md): normative draft 1.0.1 for
  SC1, TF1 and SE1; also defines registry and fuzzy-grouping requirements.
- [Machine-readable schemas](../schemas/): canonical objects, mappings and the
  SQLite registry schema.
- [Conformance vectors](../tests/conformance/exact-v1.json): expected canonical
  bytes, digests and exact identifiers.
- [Independent identity calculator](independent-identity.md): a separately coded
  structural verifier, its supported input domain and its limitations.

The specification version, identity algorithm families and software release
number are distinct. A software update does not change an existing identifier
family's meaning.

## Study and reproducibility

The TxID 0.1.3 study compares the presence matrices produced from two WTC11
sample catalogs using TxIDs and complete coordinate keys.

- [Catalog exchange study](benchmark.md) — inputs, findings, scope and research compendium replay.
- [Reproducibility checklist](reproducibility.md) — software conformance, reference context and release information.
- [Archived benchmark documentation](https://github.com/dawangran/TxID/tree/9210b1a8329b08b204880a194f239e92fb7cab6e/docs/benchmark) — earlier comparisons, integration checks and ENCODE audits.
