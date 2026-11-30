# Benchmarks and verification

These scripts check the identities that TxID assigns to reported transcript
models. The [benchmark guide](../docs/benchmark.md) describes the datasets,
expected results, and replay from saved models.

| Task | Entry point |
| --- | --- |
| Defined synthetic structures and boundary perturbations | `run_simulation.py` |
| Independent exact-ID calculation and conformance | [independent_identity.py](independent_identity.py), [guide](../docs/independent-identity.md) |
| Compare records from IsoQuant and StringTie | [evaluate_real_interop.py](evaluate_real_interop.py) |
| Same-assembly GENCODE release comparison | `run_annotation_release_case.py` uses `annotation_release_metrics.py` |
| Full and masked reference annotations on the same reads | `run_masked_reference_case.py`, `masked_reference_metrics.py` |
| Independent biological replicates, presence matrices and registry import order | `run_cross_sample_case.py`, `cross_sample_metrics.py`, `audit_cross_sample_registry.py` |

Run the independent conformance check from the repository root:

```bash
python -I benchmarks/independent_identity.py conformance --vectors tests/conformance/exact-v1.json
```

## Run an experiment from a source checkout

Run the commands below from the repository root. Use a fresh working directory
outside the checkout for `RUN`. The examples use shell variables for the input
paths you supply. To exercise the scoring and registry workflows on synthetic
fixtures first, install the test dependencies and run:

```sh
python -m pip install -e '.[test]'
python -m pytest -q tests/test_annotation_release*.py tests/test_masked_reference*.py tests/test_cross_sample*.py
```

**Two annotation releases.** Supply two GTFs on one assembly, the corresponding
FASTA and a written experiment protocol. For the recorded case, the GTFs contain
the GENCODE v29 and v49 chr22 transcript models and the FASTA is the complete
GRCh38 no-alt analysis set. The harness uses a TxID 0.1.3 source tree and checks
both import orders. Its `summary.json` includes name, coordinate and TxID pair
counts and matrices.

```sh
python benchmarks/run_annotation_release_case.py \
  --left "$GTF_V29" --right "$GTF_V49" --reference "$FASTA" \
  --protocol "$PROTOCOL" --txid-source . --output "$RUN/releases"
```

**Masked annotation and second replicate.** These runners check input
checksums. Supply the complete public FASTQs for ENCFF105WIJ and ENCFF212HLP,
the complete FASTA and the original chr22 GENCODE v29 identity-view GTF. For the
second replicate also supply the two ENCODE file metadata JSONs with embedded
replicate and library information. The prepare steps look for your written
protocols at `$RUN/mask/plan/experiment-protocol.md` and
`$RUN/plan/experiment-protocol.md`, respectively. The align and call stages
require minimap2, samtools, IsoQuant and StringTie. The compendium records
versions and parameters.

```sh
set -e
python benchmarks/run_masked_reference_case.py prepare --output "$RUN/mask" \
  --reads "$FASTQ_R1" --reference "$FASTA" --annotation "$GTF_V29"
for stage in align call evaluate; do
  python benchmarks/run_masked_reference_case.py "$stage" --output "$RUN/mask"
done
python benchmarks/masked_reference_metrics.py --case-dir "$RUN/mask"

python benchmarks/run_cross_sample_case.py prepare --output "$RUN/replicate2" \
  --reads "$FASTQ_R2" --prior "$RUN/mask/inputs/prepared.json" \
  --metadata "$METADATA_R1" "$METADATA_R2"
for stage in align call evaluate; do
  python benchmarks/run_cross_sample_case.py "$stage" --output "$RUN/replicate2"
done
```

For cross-sample metrics, supply a compact JSON manifest with the assembly
fingerprint, annotation, and four sample/caller inputs. Each input identifies
the sample, registry sample, caller, GTF and initial mapping. File records carry
a path relative to the manifest (or an absolute path) and a SHA-256. The tests
show a complete [synthetic manifest](../tests/test_cross_sample_metrics.py).

```sh
python benchmarks/cross_sample_metrics.py --manifest "$MANIFEST" --output "$RUN/metrics"
python benchmarks/audit_cross_sample_registry.py --manifest "$MANIFEST" \
  --recount-metrics "$RUN/metrics" --output "$RUN/recount.json"
```

The full import-order audit takes a separate manifest that also identifies the
runtime source, FASTA and four baseline SQLite registries. See the
[registry audit fixture](../tests/test_cross_sample_registry.py). Execution
records, including command logs and prepared manifests, contain absolute paths
to support verification on the run machine. Keep those working directories local.

The earlier comparator scripts and recorded outputs are available in the
[archived benchmark tree](https://github.com/dawangran/TxID/tree/9210b1a8329b08b204880a194f239e92fb7cab6e/benchmarks).
