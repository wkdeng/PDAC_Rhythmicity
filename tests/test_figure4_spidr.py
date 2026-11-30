"""Static input-contract checks for the current S10D SPIDR evidence bundle."""
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]


class Figure4SpidrInputContractTests(unittest.TestCase):
    def test_spidr_bundle_and_historical_tmem_are_isolated(self):
        requirements = json.loads((ROOT / "config/input_requirements.json").read_text())
        items = {item["name"]: item for item in requirements["items"]}
        spidr = items["Validated SPIDR S10D BAM-derived coverage bundle"]
        self.assertFalse(spidr["required"])
        self.assertEqual(spidr["source_prefix"], "pdac150_s10d_spidr/bam")
        self.assertEqual(spidr["destination_prefix"], "ref/coverage/s10d_spidr")
        self.assertEqual(set(spidr["patterns"]), {
            "pdac150_s10d_spidr/bam/S10D_SPIDR_source_provenance.json",
            "pdac150_s10d_spidr/bam/S10D_SPIDR_coverage_manifest.tsv",
            "pdac150_s10d_spidr/bam/S10D_SPIDR_per_base_coverage.tsv",
            "pdac150_s10d_spidr/bam/S10D_SPIDR_gene_model.tsv",
            "pdac150_s10d_spidr/bam/S10D_SPIDR_per_case_qc.tsv",
            "pdac150_s10d_spidr/bam/indexes/*.bam.bai",
        })
        historical = items["User-authorized legacy TMEM183A coverage illustration"]
        self.assertFalse(historical["required"])
        self.assertEqual(historical["destination_prefix"], "ref/coverage/s10d_tmem183a_historical")
        self.assertNotIn("fit", " ".join(spidr["patterns"]).lower())

        external = next(item for item in requirements["external_requirements"]
                        if item["name"] == "Figure 4 SPIDR coverage")
        self.assertFalse(external["required"])
        self.assertEqual(external["env_var"], "CHRONO_SPIDR_BAM_DIR")
        self.assertEqual(external["default_path"], "data/ref/coverage/s10d_spidr")
        self.assertEqual(set(external["alternatives"][0]), {
            "S10D_SPIDR_source_provenance.json", "S10D_SPIDR_coverage_manifest.tsv",
            "S10D_SPIDR_per_base_coverage.tsv", "S10D_SPIDR_gene_model.tsv",
            "S10D_SPIDR_per_case_qc.tsv",
        })


if __name__ == "__main__":
    unittest.main()
