"""Tests for the symlink-only historical Figure 6 CMO view."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).parents[1] / "scripts" / "prepare_pdac150_historical_cellline.py"
SPEC = importlib.util.spec_from_file_location("historical_cellline", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


LINES = ["ASPC1_Dx", "PANC1_Dx", "MP2_Dx", "CAPAN1_Dx", "CAPAN1_Dexa", "CAPAN2_Dexa",
         "BXPC3_Dexa", "HS766T_Dexa", "PANC0327_Dexa", "PANC0813_Dexa", "PANC1005_Dexa"]
RETAINED = [line for line in LINES if line != "CAPAN1_Dx"]


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write(path: Path, text: str = "fixture\n") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _fixture(tmp_path: Path) -> tuple[Path, Path, Path]:
    cmo = tmp_path / "cmo"
    archive = "logs/archive/biocycle_analysis"
    summary = "cellline_validation/historical_summary"
    rows = ["gene,cell_line,P_VALUE"] + [f"G{i},{line},0.01" for i, line in enumerate(LINES)]
    _write(cmo / archive / "biocycle_all_results.csv", "\n".join(rows) + "\n")
    for line in LINES:
        _write(cmo / archive / "inputs" / f"input_{line}.txt")
    for line in RETAINED:
        _write(cmo / "cellline_validation/biocycle_events" / f"biocycle_apa_{line}.csv")
    summaries = {}
    for name in ("perline_metric_matrix.tsv", "overall_alignment_to_cohort.tsv", "driver_panel_with_metrics.tsv"):
        source = _write(cmo / summary / name, f"{name}\n")
        summaries[name] = _sha(source)
    static = [
        "cellline_validation/1708_comprehensive/perline_metric_matrix.tsv",
        "cellline_validation/clock_coupled_genes.tsv",
        "cellline_validation/biocycle_events/biocycle_se_all.csv",
        "ref/rbp_rna_processing_links/rbp_catalog.tsv",
        "ref/rbp_rna_processing_links/clip_supported_rbp_target_links_consensus.tsv",
    ]
    for relative in static:
        _write(cmo / relative)
    config = {
        "schema_version": 1, "archive_biocycle_root": archive, "historical_summary_root": summary,
        "historical_summary_sha256": summaries, "rna_lines_all_11": LINES,
        "retained_lines_10": RETAINED, "expected_rhythmic_counts": {line: 1 for line in LINES},
        "static_files": static,
    }
    config_path = tmp_path / "historical.json"
    config_path.write_text(json.dumps(config))
    return cmo, tmp_path / "view", config_path


class HistoricalCelllineViewTests(unittest.TestCase):
    def test_prepare_and_verify_symlink_only_historical_view(self) -> None:
        with TemporaryDirectory() as temporary:
            cmo, view, config = _fixture(Path(temporary))
            source_hash = _sha(cmo / "logs/archive/biocycle_analysis/biocycle_all_results.csv")
            proof = MODULE.prepare(cmo, view, config_path=config)
            self.assertEqual(proof["kind"], "pdac150_figure6_historical_input_view")
            self.assertEqual(proof["expected_rhythmic_counts_all_11"]["HS766T_Dexa"], 1)
            self.assertEqual(len(proof["inputs"]), 1 + len(LINES) + 3 + 5 + len(RETAINED))
            self.assertTrue((view / "biocycle_analysis/biocycle_all_results.csv").is_symlink())
            self.assertTrue((view / "historical_view_provenance.json").is_file())
            self.assertEqual(_sha(cmo / "logs/archive/biocycle_analysis/biocycle_all_results.csv"), source_hash)
            self.assertEqual(MODULE.verify_view(cmo, view, config_path=config), proof)

    def test_verify_rejects_changed_source_and_view_inside_cmo(self) -> None:
        with TemporaryDirectory() as temporary:
            cmo, view, config = _fixture(Path(temporary))
            MODULE.prepare(cmo, view, config_path=config)
            _write(cmo / "logs/archive/biocycle_analysis/biocycle_all_results.csv", "gene,cell_line,P_VALUE\nG,HS766T_Dexa,0.9\n")
            with self.assertRaisesRegex(ValueError, "Archived RNA rhythmic counts"):
                MODULE.verify_view(cmo, view, config_path=config)
            with self.assertRaisesRegex(ValueError, "inside CMO"):
                MODULE.prepare(cmo, cmo / "unsafe_view", config_path=config)


if __name__ == "__main__":
    unittest.main()
