"""Contract tests for the standalone Figure 3 EPB41 replacement evidence."""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).parents[1]
NOTEBOOK = ROOT / "notebook_publication/03_figure3_rhythmic_alternative_splicing.ipynb"


def notebook_function(name: str, namespace: dict):
    """Compile one notebook helper through its AST, without executing cells."""
    payload = json.loads(NOTEBOOK.read_text())
    source = "\n".join("".join(cell.get("source", [])) for cell in payload["cells"]
                       if cell.get("cell_type") == "code")
    tree = ast.parse(source)
    node = next(item for item in tree.body if isinstance(item, ast.FunctionDef) and item.name == name)
    exec(compile(ast.Module(body=[node], type_ignores=[]), str(NOTEBOOK), "exec"), namespace)
    return namespace[name]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Figure3Epb41ContractTests(unittest.TestCase):
    def test_ast_cigar_gate_requires_odd_m_n_alternation(self):
        cigar_ok = notebook_function("_rmats_cigar_ok", {})

        class Read:
            def __init__(self, cigartuples):
                self.cigartuples = cigartuples

        self.assertTrue(cigar_ok(Read([(0, 44), (3, 5276), (0, 4)])))
        self.assertTrue(cigar_ok(Read([(0, 48)])))
        self.assertFalse(cigar_ok(Read([])))
        self.assertFalse(cigar_ok(Read([(3, 10), (0, 38)])))
        self.assertFalse(cigar_ok(Read([(0, 44), (3, 5276), (1, 4)])))
        self.assertFalse(cigar_ok(Read([(0, 44), (4, 4)])))

    def test_input_contract_stages_only_portable_epb41_evidence(self):
        requirements = json.loads((ROOT / "config/input_requirements.json").read_text())
        legacy = next(x for x in requirements["items"] if x["name"] == "User-authorized legacy SLK coverage illustration")
        epb41 = next(x for x in requirements["items"] if x["name"] == "Validated EPB41 Figure 3 BAM-derived coverage bundle")
        self.assertFalse(legacy["required"])
        self.assertEqual(legacy["source_prefix"], "publication/fig03_rhythmic_alternative_splicing")
        self.assertEqual(legacy["destination_prefix"], "ref/coverage/fig03_slk_historical")
        self.assertFalse(epb41["required"])
        self.assertEqual(epb41["source_prefix"], "pdac150_splicing_example/bam")
        self.assertEqual(epb41["destination_prefix"], "ref/coverage/fig03_epb41")
        self.assertIn("pdac150_splicing_example/bam/indexes/*.bam.bai", epb41["patterns"])
        self.assertNotIn("fit", " ".join(epb41["patterns"]).lower())
        external = next(x for x in requirements["external_requirements"] if x["name"] == "Figure 3 EPB41 coverage")
        self.assertFalse(external["required"])
        self.assertEqual(external["env_var"], "CHRONO_EPB41_BAM_DIR")
        self.assertEqual(external["default_path"], "data/ref/coverage/fig03_epb41")
        self.assertEqual(set(external["alternatives"][0]), {
            "Figure3E_EPB41_bam_provenance.json", "Figure3E_EPB41_bam_coverage.tsv",
            "Figure3E_EPB41_bam_junctions.tsv", "Figure3E_EPB41_bam_qc.tsv",
            "Figure3E_EPB41_bam_exons.tsv", "Figure3E_EPB41_bam_samples.tsv",
            "Figure3E_EPB41_bam_alignment_diagnostics.tsv",
            "Figure3E_EPB41_bam_junctions_broad_filter.tsv",
        })
        module = ROOT / "scripts/stage_pdac150_inputs.py"
        spec = importlib.util.spec_from_file_location("stage_epb41", module)
        stage = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(stage)
        with tempfile.TemporaryDirectory() as temporary:
            top = Path(temporary); source = top / "source"; project = top / "project"
            bundle = source / epb41["source_prefix"]; (bundle / "indexes").mkdir(parents=True)
            for pattern in epb41["patterns"]:
                if "*" in pattern:
                    (bundle / "indexes/TCGA-AA-0001-01A.bam.bai").write_bytes(b"index")
                else:
                    (source / pattern).parent.mkdir(parents=True, exist_ok=True)
                    (source / pattern).write_text("portable evidence\n")
            (bundle / "final_chrono_fit_cache.tsv").write_text("forbidden\n")
            (project / "config").mkdir(parents=True)
            (project / "config/input_requirements.json").write_text(json.dumps({
                "items": [epb41], "upstream_rna_requirements": [], "external_requirements": [],
                "forbidden_destination_prefixes": ["publication"], "allowed_destination_paths": []
            }))
            plan = stage.build_plan(project, source)
            destinations = {row["destination"] for row in plan["staged_files"]}
            self.assertIn("data/ref/coverage/fig03_epb41/Figure3E_EPB41_bam_provenance.json", destinations)
            self.assertIn("data/ref/coverage/fig03_epb41/indexes/TCGA-AA-0001-01A.bam.bai", destinations)
            self.assertFalse(any("fit_cache" in value for value in destinations))

    def test_ast_selection_prioritizes_fit_residual_before_depth(self):
        select = notebook_function("_select_epb41", {"np": np, "pd": pd, "itertools": itertools})
        rows = []
        for index, phase in enumerate((0, 6, 12, 18), 1):
            base = dict(phase_h=phase, phase_rad=phase * np.pi / 12, valid_psi=True,
                        total_jc=30, UTC=1, TDC=1, UDC=1)
            rows.extend([
                {**base, "sample_id": f"best_{index}", "psi": 0.55, "total_jc": 30},
                {**base, "sample_id": f"deep_{index}", "psi": 0.65, "total_jc": 100},
            ])
        selected, candidates = select(pd.DataFrame(rows), 0.0, [0.5, 0.0, 0.0])
        self.assertEqual(selected.sample_id.tolist(), [f"best_{i}" for i in range(1, 5)])
        self.assertEqual(selected.representative_order.tolist(), [1, 2, 3, 4])
        self.assertEqual(len(candidates), 8)

    def test_ast_bundle_validator_rejects_tampering_case_phase_and_counts(self):
        settings = {"event_id": "72967", "gene": "EPB41", "contig": "chr1", "genome": "GRCh38",
                    "flank_bp": 100, "read_length": 48, "intron_scale": 5,
                    "exons": [[29053103, 29053312], [29058588, 29058645], [29064981, 29065158]]}
        validate = notebook_function("_validate_epb41_bundle", {
            "Path": Path, "json": json, "np": np, "pd": pd, "_sha256": sha256,
            "EPB41_BAM_SETTINGS": settings,
        })
        representatives = pd.DataFrame({
            "representative_order": [1, 2, 3, 4],
            "sample_id": ["TCGA-IB-A5SP-01A", "TCGA-IB-7891-01A", "TCGA-IB-7645-01A", "TCGA-HZ-7926-01A"],
            "phase_h": [0.0, 6.0, 12.0, 18.0], "psi": [.2, .3, .4, .5],
            "UTC": [1, 2, 3, 4], "TDC": [5, 6, 7, 8], "UDC": [9, 10, 11, 12],
        })
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            samples = representatives[["sample_id", "phase_h", "psi"]]
            coverage_positions = np.arange(29053103 - 100, 29065158 + 100)
            tables = {
                "coverage": pd.concat([
                    pd.DataFrame({"sample_id": sample, "position_0based": coverage_positions,
                                  "depth": np.zeros(len(coverage_positions), dtype=int)})
                    for sample in samples.sample_id
                ], ignore_index=True),
                "junctions": pd.DataFrame([{"sample_id": row.sample_id, "junction": key,
                                               "bam_read_count": int(getattr(row, key))}
                                              for row in representatives.itertuples() for key in ("UTC", "TDC", "UDC")]),
                "qc": pd.DataFrame({"sample_id": samples.sample_id}),
                "exons": pd.DataFrame(settings["exons"], columns=["start_0based", "end_0based"]),
                "samples": samples,
                "alignment_diagnostics": pd.DataFrame({"sample_id": samples.sample_id}),
                "junctions_broad_filter": pd.DataFrame({"sample_id": samples.sample_id, "junction": ["UTC", "TDC", "UDC", "UTC"],
                                                          "bam_read_count": [14, 1, 1, 1]}),
            }
            for key, frame in tables.items():
                frame.to_csv(directory / f"Figure3E_EPB41_bam_{key}.tsv", sep="\t", index=False)
            hashes = {path.name: sha256(path) for path in directory.glob("Figure3E_EPB41_bam_*.tsv")}
            manifest = {"table_sha256": hashes, "settings": settings,
                        "coordinates": {"chrom": "chr1", "strand": "+", "exons_0based_half_open": settings["exons"]}}
            (directory / "Figure3E_EPB41_bam_provenance.json").write_text(json.dumps(manifest))
            self.assertEqual(len(validate(directory, representatives)["junctions"]), 12)
            for filename, mutate, error in (
                ("Figure3E_EPB41_bam_samples.tsv", lambda d: d.assign(phase_h=d.phase_h + 1), "checksum mismatch"),
                ("Figure3E_EPB41_bam_junctions.tsv", lambda d: d.assign(bam_read_count=d.bam_read_count + 1), "checksum mismatch"),
            ):
                path = directory / filename
                original = pd.read_csv(path, sep="\t"); mutate(original).to_csv(path, sep="\t", index=False)
                with self.assertRaisesRegex(ValueError, error):
                    validate(directory, representatives)
                original.to_csv(path, sep="\t", index=False)
            phase_path = directory / "Figure3E_EPB41_bam_samples.tsv"
            phase_changed = pd.read_csv(phase_path, sep="\t")
            phase_changed.loc[0, "phase_h"] += .25
            phase_changed.to_csv(phase_path, sep="\t", index=False)
            hashes[phase_path.name] = sha256(phase_path)
            manifest["table_sha256"] = hashes
            (directory / "Figure3E_EPB41_bam_provenance.json").write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "selected cases/phases/PSI"):
                validate(directory, representatives)
            samples.to_csv(phase_path, sep="\t", index=False)
            hashes[phase_path.name] = sha256(phase_path)
            count_path = directory / "Figure3E_EPB41_bam_junctions.tsv"
            count_changed = pd.read_csv(count_path, sep="\t")
            count_changed.loc[0, "bam_read_count"] += 1
            count_changed.to_csv(count_path, sep="\t", index=False)
            hashes[count_path.name] = sha256(count_path)
            manifest["table_sha256"] = hashes
            (directory / "Figure3E_EPB41_bam_provenance.json").write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "counts differ"):
                validate(directory, representatives)
            tables["junctions"].to_csv(count_path, sep="\t", index=False)
            hashes[count_path.name] = sha256(count_path)
            coverage_path = directory / "Figure3E_EPB41_bam_coverage.tsv"
            coverage_changed = pd.read_csv(coverage_path, sep="\t")
            coverage_changed.loc[0, "position_0based"] = 29065158 + 100
            coverage_changed.to_csv(coverage_path, sep="\t", index=False)
            hashes[coverage_path.name] = sha256(coverage_path)
            manifest["table_sha256"] = hashes
            (directory / "Figure3E_EPB41_bam_provenance.json").write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "Incomplete EPB41 depth coordinates"):
                validate(directory, representatives)
            tables["coverage"].to_csv(coverage_path, sep="\t", index=False)
            hashes[coverage_path.name] = sha256(coverage_path)
            changed = pd.read_csv(directory / "Figure3E_EPB41_bam_samples.tsv", sep="\t")
            changed.loc[0, "sample_id"] = "TCGA-AA-9999-01A"
            changed.to_csv(directory / "Figure3E_EPB41_bam_samples.tsv", sep="\t", index=False)
            hashes["Figure3E_EPB41_bam_samples.tsv"] = sha256(directory / "Figure3E_EPB41_bam_samples.tsv")
            manifest["table_sha256"] = hashes
            (directory / "Figure3E_EPB41_bam_provenance.json").write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "exactly the four .* selected"):
                validate(directory, representatives)


if __name__ == "__main__":
    unittest.main()
