import unittest

from scripts.prepare_pdac150_enrichment import GO_COLUMNS, GO_PARAMS


class EnrichmentContractTests(unittest.TestCase):
    def test_legacy_go_contract_is_explicit(self):
        self.assertEqual(GO_COLUMNS, ["Group", "ID", "GO_Term", "Term", "m", "M", "n", "N", "E_ratio", "P_value"])
        self.assertEqual(GO_PARAMS["tail"], "P(X>m)")
        self.assertEqual(GO_PARAMS["floor"], 1e-22)
        self.assertEqual(GO_PARAMS["logcap"], 22)
