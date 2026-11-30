"""Checks for preregistered independent-replicate input validation."""
import copy
import hashlib
from pathlib import Path
import tempfile
import unittest

from benchmarks.run_cross_sample_case import SOURCE_BYTES, SOURCE_MD5, validate_replicates, verify_source


def metadata(accession, number):
    return dict(accession=accession, biological_replicates=[number],
        dataset="/experiments/ENCSR309IKK/", file_format="fastq", output_type="reads",
        file_size=SOURCE_BYTES, md5sum=SOURCE_MD5,
        replicate=dict(biological_replicate_number=number, technical_replicate_number=1,
                       library=dict(accession=f"lib{number}", biosample=f"bio{number}")))


class CrossSampleCaseTests(unittest.TestCase):
    def test_distinct_biological_replicates_required(self):
        a, b = metadata("ENCFF105WIJ",1), metadata("ENCFF212HLP",2)
        self.assertEqual([r["biological_replicate"] for r in validate_replicates(a,b)], [1,2])
        for key in ("accession", "biosample"):
            changed = copy.deepcopy(b)
            changed["replicate"]["library"][key] = a["replicate"]["library"][key]
            with self.assertRaisesRegex(ValueError, "distinct"):
                validate_replicates(a, changed)
        changed = copy.deepcopy(b)
        changed["biological_replicates"] = [1]
        with self.assertRaisesRegex(ValueError, "biological"):
            validate_replicates(a, changed)

    def test_official_locked_checksum_required(self):
        a, b = metadata("ENCFF105WIJ",1), metadata("ENCFF212HLP",2)
        b["md5sum"] = "0"*32
        with self.assertRaisesRegex(ValueError, "checksum"):
            validate_replicates(a,b)

    def test_incomplete_or_substituted_source_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"source.gz"
            path.write_bytes(b"complete synthetic bytes")
            expected = hashlib.md5(path.read_bytes()).hexdigest()
            result = verify_source(path, path.stat().st_size, expected)
            self.assertEqual(result["md5"], expected)
            with self.assertRaisesRegex(ValueError, "byte count"):
                verify_source(path, path.stat().st_size+1, expected)
            with self.assertRaisesRegex(ValueError, "MD5"):
                verify_source(path, path.stat().st_size, "0"*32)


if __name__ == "__main__":
    unittest.main()
