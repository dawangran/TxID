# Reproducibility checklist

## Reproduce the TxID 0.1.3 study

Choose the check that corresponds to the claim you want to verify.

| Check | Required inputs | What it verifies |
| --- | --- | --- |
| Exact v1 conformance | The calculator and golden vectors in this repository | Canonical serialization, full digests and public IDs for the supplied example objects and reference fingerprint. |
| Compact study replay | The release-specific research compendium and Python 3.10+ | Checksums, independent parsing of the saved model evidence and agreement of the TxID and coordinate-key matrices. |
| Full-reference replay | The compendium and the exact uncompressed GRCh38 no-alt FASTA | Independent calculation of the fingerprint and real-model assignments from sequence and exon records. The bundled wheel also enables a fresh run of the two sample registries. |
| Reconstruct the caller GTFs | The original ENCODE reads, complete FASTA, GENCODE guide and recorded aligner and caller environments | Upstream alignment and reconstruction of the models used in the exchange. The compendium methods specify the original commands and input selections. |

The study guide gives the frozen software revision, input accessions, expected
counts, archive and FASTA checksums, and replay entry points. The independent
calculator guide specifies the supported inputs for the verifier in this
checkout. [Study guide](benchmark.md) · [Independent calculator](independent-identity.md)

## Validate the software

Run the test suite from the repository root using Python 3.10 or later.

```sh
PYTHONPATH=src python -m unittest discover -s tests -v
```

- Check the [identity specification](spec/identity-v1.md) and [golden vectors](../tests/conformance/exact-v1.json) when implementing an exact ID family.
- Verify stored objects and mapping fields against the [machine-readable schemas](../schemas/).
- Record the source revision, distribution version and options with each run. The [Conda recipe](../conda-recipe/meta.yaml) specifies the package version and [packaging tests](../tests/test_packaging.py) check its consistency.
- Record the reference fingerprint, annotation fingerprint, exact input checksums and upstream tool versions. For stochastic data generation, also record the seed.
- For containerized runs, record the published image digest and pass it to WDL through `docker_image`. The [Dockerfile](../Dockerfile) specifies the base image used to build the final image.

Earlier simulation and external-comparison reports retain their original inputs,
seeds and software versions in the [archived evaluation snapshot](https://github.com/dawangran/TxID/tree/9210b1a8329b08b204880a194f239e92fb7cab6e/benchmarks).
