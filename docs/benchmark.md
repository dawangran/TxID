# Benchmark guide

## TxID 0.1.3 catalog exchange

The GigaByte Technical Release evaluates whether two independently built catalogs
can exchange exact transcript-form identifiers and produce the same presence
matrix as a complete coordinate key. The evaluation used TxID 0.1.3 at
[frozen revision `c617ebb`](https://github.com/dawangran/TxID/tree/c617ebb0a63d2c3788788ca4d65048fb99dc9386).

IsoQuant 3.13.0 and StringTie 3.0.3 each reconstructed models from two WTC11
biological replicates (ENCFF105WIJ and ENCFF212HLP). The first million reads
from each file were aligned to the full GRCh38 no-alt reference. The analysis
used primary chromosome 22 alignments and the GENCODE v29 chromosome 22 guide.
The catalog exchange started from those four GTFs. [ENCODE experiment ENCSR309IKK](https://www.encodeproject.org/experiments/ENCSR309IKK/)

Each sample had its own registry. Within a sample, a form was present if either
caller reported it. Both producers supplied a reference fingerprint, sample,
caller, original transcript name and form key. The same receiver used these
tables to construct a binary sample-by-form matrix.

| Quantity | First replicate | Second replicate | Shared | Union |
| --- | ---: | ---: | ---: | ---: |
| Source records from both callers | 861 | 778 | — | — |
| Distinct complete forms (TF1 or SE1) | 604 | 545 | 335 | 814 |
| Distinct multi-exon splice chains (SC1) | 548 | 496 | 335 | 709 |

The complete-coordinate and TxID routes agreed on all 1,639 record assignments
and all 1,628 cells in the 2 × 814 matrix. The two counts of 335 refer to
different structural units. Among the 335 shared chains, 24 had disjoint sets
of complete forms across the two samples. Differences in reported endpoints
can therefore change a form column while preserving a splice-chain column.

| Further check | Result on the evaluated inputs |
| --- | --- |
| Independent calculation within the project | A separate implementation read the complete FASTA and four GTFs. All 3,199 assignments (1,560 SC1, 1,560 TF1 and 79 SE1) agreed. The 1,523 distinct observed objects also matched on canonical JSON, full digest and public identifier. |
| Simulated GFF3 records | A separate reader reproduced 2,347 assignments from 1,269 records in 12 files. The files contained no multi-parent exons or adjacent exons with empty introns. |
| Fixed annotation mask | With 922 of 4,613 distinct guide forms withheld, the two callers shared 216 complete forms in the first replicate. Five shared multi-exon forms lacked an exact match in the full guide and lacked a recognized reference transcript alias. |
| Annotation releases | Under one reference fingerprint, the primary chr22 projections of GENCODE v29 and v49 shared 3,763 distinct forms. Multiple records for some forms gave 3,766 equal-coordinate record pairs. |

These results measure agreement on reported coordinates. Transcript discovery
accuracy, abundance and biological interpretation of endpoints require separate
evidence.

### Reproduce the comparisons

**From this checkout**, run the independent calculation on the versioned
conformance vectors. It uses only Python and the files in the repository.

```sh
python -I benchmarks/independent_identity.py conformance --vectors tests/conformance/exact-v1.json
```

**From the research compendium** (`TxID_0.1.3_research_compendium.zip`), extract
the archive and follow its `QUICKSTART.md`. The archive SHA-256 is
`3d20d962278bb6039a2bfb3294aafebcaa38a8f694e99e915d38f727aadad008`.
A public deposit link is pending. In the extracted directory, run the
compact replay with Python 3.10 or later and a new working directory.

```sh
python -B scripts/check_compendium.py --work compact-replay
```

The compact replay reconstructs both matrices from the retained evidence and
checks all 1,628 cells per representation. For a fresh two-registry production
run and verification of all 3,199 real-model assignments, follow the full replay
in the same quickstart. It uses the wheel in the archive and the complete
uncompressed [reference FASTA from ENCODE](https://www.encodeproject.org/files/GRCh38_no_alt_analysis_set_GCA_000001405.15/).
The real-data FASTA SHA-256 is
`9cce8b926416dd96b152deea85188495b75f7ac8d634cc723a017067be8702b7`.

## Historical evaluations

The [historical benchmark guide](benchmark/historical-comparisons.md) records
the 0.1.0 structural simulation, the fixed-model gffcompare, isoSeQL and TALON
comparisons, and the synthetic read integration workflow. It includes the
original tool versions, parameters and commands for replaying them in fresh
working directories.
