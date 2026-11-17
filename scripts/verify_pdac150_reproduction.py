#!/usr/bin/env python3
"""Verify all six executed notebooks, cohort proofs and declared figure exports."""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.pdac150_cohort import cohort, sha256, verify_prepared_data
from scripts.prepare_pdac150_cellline import verify_outputs

SLUGS = ["fig01_chiral_benchmark", "fig02_cohort_clock_organization",
         "fig03_rhythmic_alternative_splicing", "fig04_apa_mirna_coordination",
         "fig05_rbp_processing", "fig06_cellline_biocycle_validation"]


def code_cells(notebook):
    return ["".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "code"]


def verify(root: Path, cmo_data: Path, cellline_mode: str = "historical") -> dict:
    cohort(root)
    verify_prepared_data(root, require_events=True, require_enrichment=True)
    if cellline_mode == "historical":
        from scripts.prepare_pdac150_historical_cellline import PROVENANCE_NAME, verify_view
        view = root / "data/ref/cellline_historical"
        verify_view(cmo_data, view)
        cellline_proof = view / PROVENANCE_NAME
    else:
        verify_outputs(cmo_data, root / "data/pdac150_preparation/cellline_corrected")
        cellline_proof = root / "data/pdac150_preparation/cellline_corrected/corrected_current_provenance.json"
    figures = []
    for number, slug in enumerate(SLUGS, 1):
        if number == 6 and cellline_mode == "historical":
            slug += "_historical"
        source, = (root / "notebook_publication").glob(f"{number:02d}_*.ipynb")
        executed = root / "data/logs/publication/executed_notebooks" / source.name
        original = json.loads(source.read_text())
        result = json.loads(executed.read_text())
        if number == 6 and result.get("metadata", {}).get("pdac150_cellline_mode") != cellline_mode:
            raise ValueError("Figure 6: executed input mode differs from requested validation mode")
        if code_cells(original) != code_cells(result):
            raise ValueError(f"Figure {number}: executed code differs from current notebook")
        for index, cell in enumerate(result["cells"]):
            if cell["cell_type"] != "code" or not "".join(cell["source"]).strip():
                continue
            if cell.get("execution_count") is None:
                raise ValueError(f"Figure {number}, cell {index}: not executed")
            if any(output.get("output_type") == "error" for output in cell.get("outputs", [])):
                raise ValueError(f"Figure {number}, cell {index}: execution failed")
        manifest_name = ("figure5_s14_s15_export_manifest.tsv" if number == 5 else
                         "publication_export_manifest.tsv" if number == 4 else "publication_export_manifest.csv")
        manifest = root / "data/publication" / slug / manifest_name
        with manifest.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t" if manifest.suffix == ".tsv" else ","))
        if not rows:
            raise ValueError(f"Figure {number}: empty export manifest")
        products = {}
        for row in rows:
            for kind in ("png", "pdf"):
                path = (root / row[kind]) if number == 4 else root / "data/figures/publication" / slug / row[kind]
                if path.is_symlink() or not path.is_file() or not path.stat().st_size or not path.resolve().is_relative_to(root):
                    raise ValueError(f"Figure {number}: missing, empty or external export: {path}")
                products[str(path.relative_to(root))] = sha256(path)
        figures.append({"figure": number, "executed_notebook": str(executed.relative_to(root)),
                        "code_sha256": hashlib.sha256("\n".join(code_cells(result)).encode()).hexdigest(),
                        "export_manifest_sha256": sha256(manifest), "export_pairs": len(rows), "products": products})
    proof_paths = [root / f"data/pdac150_preparation/{kind}_provenance.json" for kind in ("rna", "events", "enrichment")]
    proof_paths.append(cellline_proof)
    return {"kind": "pdac150_publication_validation", "checked_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "all_six_notebooks_complete": True, "tcga_specimens": 150,
            "cellline_mode": cellline_mode,
            "manifest_sha256": sha256(root / "config/tcga_pdac_150.tsv"),
            "preparation_proofs": {str(path.relative_to(root)): sha256(path) for path in proof_paths},
            "note": "Validated separate notebook invocations; runtime snapshots record Docker and native validation environments.",
            "figures": figures}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=ROOT)
    parser.add_argument("--cmo-data", type=Path)
    parser.add_argument("--cellline-mode", choices=["historical", "corrected"], default="historical")
    parser.add_argument("--write-report", action="store_true")
    args = parser.parse_args()
    root = args.project_root.resolve()
    cmo = args.cmo_data.resolve() if args.cmo_data else root.parent / "CircadianMultiOmics/data"
    report = verify(root, cmo, args.cellline_mode)
    if args.write_report:
        path = root / "data/logs/pdac150_reproduction/publication_validation.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(report, indent=2) + "\n")
        print(f"Validation report: {path}")
    print(f"Verified all six notebooks and {sum(figure['export_pairs'] for figure in report['figures'])} declared PNG/PDF export pairs.")
