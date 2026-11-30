"""Synthetic tests of pre-result mask selection and strict read selection."""
import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from benchmarks.run_masked_reference_case import canonical_group, mask_annotation, select_reads
from benchmarks.independent_identity import read_gtf_models


def fixture(rows):
    return "".join(f'chr22\tx\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id "g"; transcript_id "{name}";\n'
                   for name,start,end in rows for feature in ("transcript", "exon"))


class MaskedReferenceCaseTests(unittest.TestCase):
    def test_order_invariant_groups_and_alias_closure(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            rows = [(f"t{i}", i*30+1, i*30+10) for i in range(10)]
            first = root / "first.gtf"
            first.write_text(fixture(rows))
            initial = mask_annotation(first, root / "mask1")
            self.assertEqual(initial["held_out_forms"], 2)
            hidden = read_gtf_models(root / "mask1/held-out-transcripts.gtf")
            chosen = next(iter(hidden.values()))
            rows.append(("duplicate-alias", chosen.exons[0][0], chosen.exons[0][1]))
            second = root / "second.gtf"
            second.write_text(fixture(rows[::-1]))
            result = mask_annotation(second, root / "mask2")
            self.assertEqual(result["original_records"], 11)
            self.assertEqual(result["original_forms"], 10)
            self.assertEqual(result["held_out_records"], 3)
            held2 = read_gtf_models(root / "mask2/held-out-transcripts.gtf")
            self.assertIn("duplicate-alias", held2)
            self.assertEqual({canonical_group(m) for m in hidden.values()},
                             {canonical_group(m) for m in held2.values()})
            retained = read_gtf_models(root / "mask2/masked.gtf")
            self.assertNotIn("duplicate-alias", retained)
            with self.assertRaisesRegex(ValueError, "refusing"):
                mask_annotation(first, root / "mask1")

    def test_unsupported_meta_features_fail_before_output(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            path = root / "input.gtf"
            path.write_text(fixture([("t1",1,10)]) + 'chr22\tx\tgene\t1\t10\t.\t+\t.\tgene_id "g";\n')
            with self.assertRaisesRegex(ValueError, "projection"):
                mask_annotation(path, root / "out")
            self.assertFalse((root / "out").exists())

    def test_read_selection_byte_deterministic_and_eof_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = root / "reads.gz"
            with gzip.open(source, "wb") as f:
                f.write(b"@a\nACGT\n+\nIIII\n@b\nAAA\n+\nIII\n")
            for name in ("a.gz", "b.gz"):
                self.assertEqual(select_reads(source, root / name, 1), 4)
            self.assertEqual((root / "a.gz").read_bytes(), (root / "b.gz").read_bytes())
            with self.assertRaisesRegex(ValueError, "record 3"):
                select_reads(source, root / "short.gz", 3)
            with self.assertRaises(FileExistsError):
                select_reads(source, root / "a.gz", 1)


if __name__ == "__main__":
    unittest.main()
