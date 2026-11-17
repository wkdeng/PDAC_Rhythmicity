import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.pdac150_events import (
    export_apa_products,
    export_as_products,
    export_mirna_site_triads,
    selected_event_is_eligible,
)


class SelectedEventEligibilityTests(unittest.TestCase):
    def test_excluded_samples_do_not_control_eligibility(self):
        # Retained samples are variable and well covered; excluded samples are
        # flat and must not make the curated cohort fail its variance filter.
        self.assertTrue(selected_event_is_eligible(
            [0.1, 0.9, 0.2, 0.8, 0.3, 0.7, 0.4, 0.6, 0.45, 0.55, 0.2, 0.2, 0.2], [30] * 13, list(range(10)),
            prevalence=0.5, min_reads=10, min_variance=0.01, min_range=0.1,
        ))

    def test_excluded_samples_do_not_rescue_eligibility(self):
        # Conversely, variability exclusive to removed samples cannot rescue an event.
        self.assertFalse(selected_event_is_eligible(
            [0.2] * 10 + [0.1, 0.9, 0.3], [30] * 13, list(range(10)),
            prevalence=0.5, min_reads=10, min_variance=0.01, min_range=0.1,
        ))

    @unittest.skipUnless(__import__("importlib").util.find_spec("pandas"), "requires the notebook pandas environment")
    def test_bridge_exports_figure5_schema(self):
        import pandas as pd
        events = {cohort: pd.DataFrame([{
            "event_id": "E1", "gene_id": "ENSG1", "gene_symbol": "G", "event_type": "SE",
            "p": 0.01, "q": 0.02, "amplitude": 0.2,
        }]) for cohort in ("TCGA_Tumor", "CPTAC_Tumor", "GTEx_Normal")}
        variable = {cohort: pd.DataFrame([{"ID": "E1", "GeneID": "ENSG1", "IncLevel1": "0.2,0.8"}])
                    for cohort in events}
        fit = pd.DataFrame({"p": [0.01], "phase": [4.0], "amplitude": [0.2]}, index=["ENST1|G"])
        meta = pd.DataFrame({"gene": ["G"], "ensg": ["ENSG1"]}, index=fit.index)
        expression = pd.DataFrame({"ensg": ["ENSG1"], "gene": ["G"], "event": ["ENST1|G"], "transcript": ["ENST1"],
                                   "cohort": ["TCGA"], "set": ["shared"], "phase": [4.0], "gene_phase": [6.0],
                                   "gene_amplitude": [0.3], "gene_p": [0.02], "gene_q": [0.03], "lag_h": [-2.0], "p": [0.01]})
        overlap = {"TCGA_GTEx": {"expression": expression, "gene_sets": {"tumor_only": set(), "shared": {"ENSG1"}, "normal_only": set()}},
                   "CPTAC_GTEx": {"expression": expression.assign(cohort="CPTAC"), "gene_sets": {"tumor_only": set(), "shared": {"ENSG1"}, "normal_only": set()}}}
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            export_as_products(root, events, variable)
            export_apa_products(root, {c: fit for c in ("TCGA", "CPTAC", "GTEx")},
                                {c: pd.DataFrame({"S1": [0.2]}, index=fit.index) for c in ("TCGA", "CPTAC", "GTEx")},
                                {c: meta for c in ("TCGA", "CPTAC", "GTEx")}, overlap)
            se = pd.read_csv(root / "AS/TCGA/rhythmic_results/TCGA_Tumor/SE/all_results.csv")
            apa = pd.read_csv(root / "polyAPA/TCGA/rhythmic_results/TCGA_apa_rhythmic_all.csv")
            lag = pd.read_csv(root / "polyAPA/comparison/apa_expression_phase_lag_tcga_vs_gtex.tsv", sep="\t")
            membership = pd.read_csv(root / "polyAPA/comparison/apa_host_gene_set_membership_tcga_vs_gtex.tsv", sep="\t")
            self.assertTrue({"event_id", "p_value", "qvalue", "fdr"}.issubset(se.columns))
            self.assertTrue({"transcript_id", "p_value"}.issubset(apa.columns))
            self.assertTrue({"host_ensg", "phase_lag_hours", "apa_set", "apa_set_label", "expr_amplitude", "expr_p", "expr_q"}.issubset(lag.columns))
            self.assertTrue({"host_ensg", "host_gene_symbol", "apa_set", "apa_set_label", "TCGA_apa_rhythmic", "GTEx_apa_rhythmic"}.issubset(membership.columns))

    @unittest.skipUnless(__import__("importlib").util.find_spec("pandas"), "requires the notebook pandas environment")
    def test_mirna_site_triads_use_nominal_pairs_and_fresh_targetscan_mapping(self):
        import pandas as pd

        def canonical(value):
            return str(value).lower().replace("-5p", "").replace("-3p", "")

        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            tables = root / "publication" / "fig04"
            targets = root / "miRNA" / "targets"
            tables.mkdir(parents=True)
            targets.mkdir(parents=True)
            # The strict Figure 4 membership flag is deliberately false: the
            # historical triad contract uses nominal miRNA/gene p-values.
            pd.DataFrame([
                {"cohort": cohort, "matrix_mirna_id": "hsa-mir-1-5p", "ensg": "ENSG1.2", "mirna_p": 0.01, "gene_p": 0.01, "both_rhythmic": False}
                for cohort in ("TCGA", "CPTAC", "GTEx")
            ]).to_csv(tables / "fig4_mirna_target_phase_pairs.tsv", sep="\t", index=False)
            # TargetScan's ENSG is intentionally blank; fresh exact-symbol
            # mapping must supply the usable identifier.
            pd.DataFrame([{
                "mirna_id": "hsa-mir-1-5p", "target_gene_symbol": "GENE1", "target_gene_ensg": "",
                "seed_family": "seed-1", "n_targetscan_transcripts": 2,
                "targetscan_total_conserved_sites": 3, "targetscan_total_nonconserved_sites": 4,
            }]).to_csv(targets / "predicted_targets.tsv", sep="\t", index=False)
            pd.DataFrame([{"mirna_key": "hsa-mir-1", "gene": "GENE1", "ensg": "ENSG1"}]).to_csv(
                tables / "mirna_target_ensg_mapping.tsv", sep="\t", index=False)

            # GTEx is present in both comparisons.  Equal p-values exercise
            # the deterministic lexical source-file tie-break (CPTAC first).
            tcga_gtex = pd.DataFrame([
                {"cohort": "TCGA", "event": "E_TCGA", "ensg": "ENSG1", "gene": "GENE1", "p": 0.01, "gene_p": 0.01},
                {"cohort": "GTEx", "event": "E_GTEX", "ensg": "ENSG1", "gene": "SECOND", "p": 0.01, "gene_p": 0.01},
            ])
            cptac_gtex = pd.DataFrame([
                {"cohort": "CPTAC", "event": "E_CPTAC", "ensg": "ENSG1", "gene": "GENE1", "p": 0.01, "gene_p": 0.01},
                {"cohort": "GTEx", "event": "E_GTEX", "ensg": "ENSG1", "gene": "FIRST", "p": 0.01, "gene_p": 0.01},
            ])
            tcga_gtex.to_csv(tables / "apa_expression_phase_pairs_tcga_vs_gtex.tsv", sep="\t", index=False)
            cptac_gtex.to_csv(tables / "apa_expression_phase_pairs_cptac_vs_gtex.tsv", sep="\t", index=False)

            output = export_mirna_site_triads(root, tables, canonical)
            triads = pd.read_csv(output, sep="\t")
            self.assertEqual(set(triads["cohort"]), {"TCGA", "CPTAC", "GTEx"})
            self.assertEqual(set(triads["host_gene_symbol"]), {"GENE1", "FIRST"})
            self.assertTrue((triads["mirna_id_target_db"] == "hsa-mir-1-5p").all())
            self.assertTrue((triads["targetscan_total_conserved_sites"] == 3).all())
            self.assertTrue((triads["targetscan_total_nonconserved_sites"] == 4).all())


if __name__ == "__main__":
    unittest.main()
