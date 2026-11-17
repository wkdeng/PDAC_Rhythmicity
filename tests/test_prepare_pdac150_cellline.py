import hashlib
import importlib.util
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory


HAS_PANDAS = importlib.util.find_spec("pandas") is not None and importlib.util.find_spec("scipy") is not None


@unittest.skipUnless(HAS_PANDAS, "requires the notebook pandas/scipy environment")
class CorrectedCelllineSummaryTests(unittest.TestCase):
    def _write_fixture(self, root: Path):
        import pandas as pd
        from scripts.prepare_pdac150_cellline import LINES

        event = root / "cellline_validation" / "biocycle_events"
        refs = root / "ref" / "rbp_rna_processing_links"
        (root / "biocycle_analysis").mkdir(parents=True)
        event.mkdir(parents=True)
        refs.mkdir(parents=True)
        genes = [f"G{i}" for i in range(12)]
        rows = []
        for line in LINES:
            rhythmic = 3 if line == "CAPAN1_Dx" else len(genes)
            for i, gene in enumerate(genes):
                # Keep the intentionally weaker Capan-1 Dx calls outside the
                # clock-coupled/RBP fixture sets so the duplicate selector is
                # exercised rather than decided by a fixture artifact.
                is_rhythmic = i >= len(genes) - rhythmic if line == "CAPAN1_Dx" else i < rhythmic
                lag = {9: 0., 10: 8., 11: 16.}.get(i, float(i * 2)) if line == "CAPAN1_Dx" else float(i * 2)
                rows.append({"gene": gene, "cell_line": line, "P_VALUE": .01 if is_rhythmic else .8,
                             "Q_VALUE": .02, "PERIOD": 24., "LAG": lag,
                             "AMPLITUDE": 1., "OFFSET": 2.})
        pd.DataFrame(rows).to_csv(root / "biocycle_analysis" / "biocycle_all_results.csv", index=False)
        se = []
        for line in LINES:
            for i, lag in enumerate((1., 9., 17.)):
                se.append({"CELL_LINE": line, "LAG": lag, "P_VALUE": .01})
        pd.DataFrame(se).to_csv(event / "biocycle_se_all.csv", index=False)
        for line in LINES:
            pd.DataFrame({"gene": genes, "acrophase": [float(i * 2) for i in range(12)],
                          "amplitude": [1.] * 12, "p_value": [.01] * 12,
                          "is_rhythmic": [True] * 12}).to_csv(event / f"biocycle_apa_{line}.csv", index=False)
        pd.DataFrame({"gene_name": genes, "clock_coupled": [True] * 6 + [False] * 6}).to_csv(
            root / "cellline_validation" / "clock_coupled_genes.tsv", sep="\t", index=False)
        pd.DataFrame({"gene_symbol": ["G0"], "clip_available": [True]}).to_csv(refs / "rbp_catalog.tsv", sep="\t", index=False)
        pd.DataFrame({"rbp_symbol": ["G0"] * 6, "target_gene_symbol": genes[:6]}).to_csv(
            refs / "clip_supported_rbp_target_links_consensus.tsv", sep="\t", index=False)

    def test_corrected_tables_are_source_read_only_and_provenanced(self):
        from scripts.prepare_pdac150_cellline import EXPECTED_RETAINED, compute_tables, source_paths, verify_outputs, write_outputs

        with TemporaryDirectory() as temporary:
            cmo = Path(temporary) / "cmo"
            self._write_fixture(cmo)
            before = {role: hashlib.sha256(path.read_bytes()).hexdigest() for role, path in source_paths(cmo).items()}
            tables, proof = compute_tables(cmo)
            after = {role: hashlib.sha256(path.read_bytes()).hexdigest() for role, path in source_paths(cmo).items()}
            self.assertEqual(before, after)
            self.assertEqual(tuple(tables["perline_metric_matrix.tsv"]["line"]), EXPECTED_RETAINED)
            self.assertEqual(proof["capan1_keep"], "CAPAN1_Dexa")
            self.assertEqual(proof["direct_rna_rhythmic_gene_counts_all_11"]["CAPAN1_Dx"], 3)
            self.assertEqual(proof["direct_rna_rhythmic_gene_counts_all_11"]["HS766T_Dexa"], 12)
            self.assertEqual(list(tables["overall_alignment_to_cohort.tsv"].columns), [
                "axis", "cohort_result", "cellline_readout", "support_lines", "n_lines",
                "support_fraction", "alignment_call", "meta_summary", "best_aligned_lines",
                "weakest_lines", "limitation",
            ])
            out = Path(temporary) / "pdac150_output"
            verified = write_outputs(cmo, out, tables, proof)
            self.assertEqual(verified["retained_line_keys"], list(EXPECTED_RETAINED))
            self.assertEqual({path.name for path in out.iterdir()}, {
                "perline_metric_matrix.tsv", "overall_alignment_to_cohort.tsv",
                "driver_panel_with_metrics.tsv", "corrected_current_provenance.json"})
            with (out / "perline_metric_matrix.tsv").open("a") as handle:
                handle.write("\n")
            with self.assertRaisesRegex(ValueError, "product was modified"):
                verify_outputs(cmo, out)

    def test_write_rejects_cmo_destination_and_changed_inputs(self):
        from scripts.prepare_pdac150_cellline import compute_tables, source_paths, verify_outputs, write_outputs

        with TemporaryDirectory() as temporary:
            cmo = Path(temporary) / "cmo"
            self._write_fixture(cmo)
            tables, proof = compute_tables(cmo)
            with self.assertRaisesRegex(ValueError, "inside CMO data"):
                write_outputs(cmo, cmo / "cellline_validation" / "corrected", tables, proof)
            out = Path(temporary) / "pdac150_output"
            write_outputs(cmo, out, tables, proof)
            rna = source_paths(cmo)["rna_biocycle_aggregate_current"]
            with rna.open("a") as handle:
                handle.write("\n")
            with self.assertRaisesRegex(ValueError, "source input changed"):
                verify_outputs(cmo, out)


if __name__ == "__main__":
    unittest.main()
