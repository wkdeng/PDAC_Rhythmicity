import csv
import json
import hashlib
import shutil
import tempfile
import unittest
from pathlib import Path

from scripts.pdac150_cohort import (
    MANIFEST, RNA_PRODUCTS, _manifest_hash_matches, cohort, validate_tcga_ids,
    verify_prepared_data, write_product_provenance,
)


ROOT = Path(__file__).resolve().parents[1]


class CohortTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        shutil.copytree(ROOT / "config", self.root / "config")
        self.rows = cohort(self.root)

    def tearDown(self):
        self.temp.cleanup()

    def prepare(self):
        paths = []
        for name, sep in [("GTEx_TCGA_GEO_merged_meta.csv", ","), ("GTEx_TCGA_merged_meta.csv", "\t")]:
            path = self.root / "data/Merged" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("w") as handle:
                writer = csv.DictWriter(handle, fieldnames=["Sample", "Info"], delimiter=sep)
                writer.writeheader()
                writer.writerows({"Sample": r["sample_id"], "Info": "TCGA-PAAD_Tumor"} for r in self.rows)
            paths.append(path)
        for relative in RNA_PRODUCTS:
            path = self.root / "data" / relative
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("Group\tGene\tENSG\nTCGA-PAAD_Tumor\tENSG00000133794\tENSG00000133794\n"
                                if relative == "Merged/regression_periodic_12h_geo.txt" else "fixture product\n")
                paths.append(path)
        write_product_provenance(self.root, "rna", paths)

    def test_exact_cohort(self):
        self.assertEqual(len(validate_tcga_ids([r["sample_id"] for r in self.rows], self.root)), 150)

    def test_excluded_sample_rejected(self):
        with self.assertRaisesRegex(ValueError, "outside"):
            validate_tcga_ids(["TCGA-HZ-7918-01A"], self.root, allow_subset=True)

    def test_other_aliquot_and_duplicate_patient_rejected(self):
        sample = self.rows[0]["sample_id"]
        with self.assertRaises(ValueError):
            validate_tcga_ids([sample[:13] + "11A"], self.root, allow_subset=True)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            validate_tcga_ids([sample, sample], self.root, allow_subset=True)

    def test_missing_or_stale_product_rejected(self):
        with self.assertRaises(FileNotFoundError):
            verify_prepared_data(self.root)
        self.prepare()
        verify_prepared_data(self.root)
        (self.root / "data/Merged/GTEx_TCGA_merged_meta.csv").write_text("stale\n")
        with self.assertRaisesRegex(ValueError, "changed"):
            verify_prepared_data(self.root)

    def test_events_require_current_rna_provenance(self):
        self.prepare()
        event = self.root / "data/event.tsv"
        event.write_text("event\tp\na\t0.02\n")
        write_product_provenance(self.root, "events", [event])
        verify_prepared_data(self.root, require_events=True)
        proof = self.root / "data/pdac150_preparation/rna_provenance.json"
        d = json.loads(proof.read_text()); d["new_run"] = True; proof.write_text(json.dumps(d))
        with self.assertRaisesRegex(ValueError, "current RNA"):
            verify_prepared_data(self.root, require_events=True)

    def test_manifest_hash_accepts_only_lossless_lf_crlf_counterpart(self):
        content = b"patient_id\tsample_id\nTCGA-AA-0001\tTCGA-AA-0001-01A\n"
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = root / MANIFEST
            path.parent.mkdir(parents=True)
            path.write_bytes(content)
            lf_hash = hashlib.sha256(content).hexdigest()
            crlf = content.replace(b"\n", b"\r\n")
            crlf_hash = hashlib.sha256(crlf).hexdigest()
            self.assertTrue(_manifest_hash_matches(root, lf_hash))
            self.assertTrue(_manifest_hash_matches(root, crlf_hash))
            path.write_bytes(crlf)
            self.assertTrue(_manifest_hash_matches(root, lf_hash))
            self.assertTrue(_manifest_hash_matches(root, crlf_hash))
            path.write_bytes(content.replace(b"0001", b"0002", 1))
            self.assertFalse(_manifest_hash_matches(root, lf_hash))
            self.assertFalse(_manifest_hash_matches(root, crlf_hash))
            path.write_bytes(content.replace(b"\n", b" \n", 1))
            self.assertFalse(_manifest_hash_matches(root, lf_hash))
            self.assertFalse(_manifest_hash_matches(root, crlf_hash))


if __name__ == "__main__":
    unittest.main()
