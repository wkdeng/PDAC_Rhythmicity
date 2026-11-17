import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from scripts.pdac150_legacy_coverage import load_fig03


@unittest.skipUnless(importlib.util.find_spec("pandas"), "requires the notebook pandas environment")
class LegacyCoverageTests(unittest.TestCase):
    def test_real_filename_contract_and_tampered_bundle(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "config").mkdir()
            manifest = root / "config/tcga_pdac_150.tsv"
            manifest.write_text("patient_id\tsample_id\nTCGA-AA-0001\tTCGA-AA-0001-01A\n")
            original = manifest.read_bytes()
            base = root / "data/ref/legacy_coverage/fig03"
            base.mkdir(parents=True)
            hashes = {}
            for key in ("coverage", "junctions", "qc", "exons", "samples"):
                name = f"Figure3E_SLK_bam_{key}.tsv"
                content = "sample_id\tphase_h\tpsi\nTCGA-FB-A7DR-01A\t17.8\t0.46\n"
                (base / name).write_text(content)
                hashes[name] = hashlib.sha256(content.encode()).hexdigest()
            (base / "Figure3E_SLK_bam_provenance.json").write_text(json.dumps({"table_sha256": hashes, "settings": {"gene": "SLK"}}))
            loaded = load_fig03(root)
            self.assertTrue(loaded["samples"].excluded_from_primary_cohort.iloc[0])
            self.assertEqual(loaded["samples"].phase_h.iloc[0], 17.8)
            self.assertTrue(loaded["provenance"]["legacy_illustration_only"])
            self.assertEqual(manifest.read_bytes(), original)
            (base / "Figure3E_SLK_bam_coverage.tsv").write_text("tampered\n")
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                load_fig03(root)


if __name__ == "__main__":
    unittest.main()
