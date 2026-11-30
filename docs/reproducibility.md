# Reproducibility checklist

## GigaByte manuscript evaluation

The TxID 0.1.3 catalog exchange uses four chromosome 22 model files from two
WTC11 replicates (ENCODE experiment `ENCSR309IKK`, read files `ENCFF105WIJ`
and `ENCFF212HLP`). IsoQuant and StringTie used the GENCODE v29 chromosome 22
guide. Identity calculation uses the full GRCh38 no-alt FASTA.

| Check | What to reproduce |
| --- | --- |
| Sample catalogs | Import each replicate into a separate registry. Map the TxID and complete-coordinate column keys one to one and compare all 1,639 record assignments and all 1,628 binary presence cells. |
| Independent calculation | Run the compendium's full-reference replay to verify 3,199 identifier assignments from the four GTFs and FASTA. |
| Reduced guide | Withhold 922 of 4,613 distinct v29 forms and their aliases, then compare both callers on the first replicate's primary chromosome 22 alignments. |
| Annotation releases | Compare the chromosome 22 models from v29 and v49 in one sequence context. Count shared structures and equal-coordinate record pairs separately because a structure can have multiple annotation records. |

The release-specific research compendium contains the saved models, mappings,
matrices, expected results and input checksums. The full FASTA is a separate
input for verifying the reference fingerprint. See the
[benchmark guide](benchmark.md) and the [independent calculator guide](independent-identity.md).

## Software and conformance

- Identity specification: [normative draft 1.0.1](spec/identity-v1.md);
  the 2026-09-23 clarification records existing fuzzy bridge behavior without
  changing identity algorithms or cluster memberships.
- Registry schema: `schemas/registry-v1.sql`.
- Machine-readable canonical and mapping schemas: `schemas/*.schema.json`.
- Golden vectors: `tests/conformance/exact-v1.json`.
- Test command: `PYTHONPATH=src python -m unittest discover -s tests -v`.
- Runtime dependencies: Python standard library only; Python >=3.10.
- License: BSD-3-Clause.
- Conda recipe: `conda-recipe/meta.yaml`, aligned with the current 0.1.3 package.
  `tests/test_packaging.py` checks recipe, project and runtime version consistency.

## Historical evaluations

The structure-only simulation and fixed-model comparator runs have their own
inputs, versions, and seeds. The [benchmark scripts](../benchmarks/README.md)
and [checked reports](../benchmarks/results/) retain their provenance. The
external evaluator used order seed 20260731. The synthetic isoSeQL evaluation
used generated SQANTI3-compatible fixtures.

## Release records

Before a publication release, record the software and benchmark archive identifiers,
source commit, input checksums, and external comparator versions. Record the
immutable digest of the published final container for an archival run. The
Dockerfile pins an existing TxID/JupyterLab
base image by digest and installs the current TxID wheel on top; that base digest
does not identify the final image. The WDL defaults to the current image tag and
accepts an explicit `docker_image` value, which should use the final published
image digest for archival execution. Historical benchmark results labelled TxID
0.1.0 retain that version and are not relabelled by packaging updates.
