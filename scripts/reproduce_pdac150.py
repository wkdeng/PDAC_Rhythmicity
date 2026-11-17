#!/usr/bin/env python3
"""Run the publication pipeline with an isolated, pathology-curated TCGA150 cohort.

Run inside the existing Docker Jupyter environment. Input staging never copies
the original TCGA phases, normalized matrices, or cohort-derived fit caches.
"""
from __future__ import annotations

import argparse
import datetime as dt
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.pdac150_cohort import cohort, sha256, verify_prepared_data


def command(args, environment, log):
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        result = subprocess.run([str(a) for a in args], cwd=ROOT, env=environment,
                                stdout=handle, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        tail = log.read_text(errors="replace").splitlines()[-12:]
        print("\n".join(tail), file=sys.stderr)
        raise RuntimeError(f"Stage failed ({result.returncode}); see {log}")


def execute_figure(number, environment, timeout):
    import nbformat
    from nbclient import NotebookClient

    if number == 1:
        command([environment["CHRONO_ASSEMBLY_PYTHON"], ROOT / "scripts/prepare_pdac150_artwork.py",
                 "--project-root", ROOT], environment,
                ROOT / "data/logs/pdac150_reproduction/prepare_artwork.log")
    if number == 6 and environment["PDAC150_CELLLINE_MODE"] == "corrected":
        from scripts.prepare_pdac150_cellline import verify_outputs
        cmo = Path(environment.get("CHRONO_CELLLINE_DATA_DIR", str(ROOT.parent / "CircadianMultiOmics/data")))
        override = environment.get("CHRONO_CELLLINE_SUMMARY_DIR", "").strip()
        summary = Path(override) if override else ROOT / "data/pdac150_preparation/cellline_corrected"
        if not override:
            command([sys.executable, ROOT / "scripts/prepare_pdac150_cellline.py", "--cmo-data", cmo,
                     "--out-dir", summary], environment,
                    ROOT / "data/logs/pdac150_reproduction/prepare_cellline.log")
        verify_outputs(cmo, summary)
        environment["CHRONO_CELLLINE_SUMMARY_DIR"] = str(summary.resolve())
    if number == 6 and environment["PDAC150_CELLLINE_MODE"] == "historical":
        if not environment.get("CHRONO_CELLLINE_DATA_DIR", "").strip():
            source = ROOT.parent / "CircadianMultiOmics/data"
            view = ROOT / "data/ref/cellline_historical"
            command([sys.executable, ROOT / "scripts/prepare_pdac150_historical_cellline.py",
                     "--cmo-data", source, "--out-dir", view], environment,
                    ROOT / "data/logs/pdac150_reproduction/prepare_historical_cellline.log")
            environment["CHRONO_CELLLINE_DATA_DIR"] = str(view)

    paths = sorted((ROOT / "notebook_publication").glob(f"{number:02d}_*.ipynb"))
    if len(paths) != 1:
        raise ValueError(f"Expected one Figure {number} entry point, found {paths}")
    notebook = nbformat.read(paths[0], as_version=4)
    if number == 6:
        notebook.metadata["pdac150_cellline_mode"] = environment["PDAC150_CELLLINE_MODE"]
    kernel = notebook.metadata.get("kernelspec", {}).get("name", "ir" if number < 3 else "python3")
    output = ROOT / "data/logs/publication/executed_notebooks" / paths[0].name
    output.parent.mkdir(parents=True, exist_ok=True)
    # The kernel inherits these variables. Outputs always belong to the new repo.
    os.environ.update(environment)
    client = NotebookClient(notebook, timeout=timeout, kernel_name=kernel,
                            resources={"metadata": {"path": str(ROOT)}}, allow_errors=False,
                            on_cell_start=lambda cell, cell_index: print(
                                f"Figure {number}: cell {cell_index + 1}/{len(notebook.cells)}", flush=True))
    try:
        client.execute()
    finally:
        nbformat.write(notebook, output)
    return str(output.relative_to(ROOT))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["check", "stage-inputs", "rna", "enrichment", "figures", "all"])
    parser.add_argument("--source-data", type=Path, default=ROOT.parent / "ChronoTherapy/data")
    parser.add_argument("--cores", type=int, default=2)
    parser.add_argument("--figures", type=int, nargs="+", default=list(range(1, 7)))
    parser.add_argument("--cell-timeout", type=int, default=7200)
    parser.add_argument("--mode", choices=["symlink", "copy"], default="symlink")
    parser.add_argument("--cellline-mode", choices=["corrected", "historical"],
                        default=os.environ.get("PDAC150_CELLLINE_MODE", "historical"),
                        help="labeled matching historical inputs (default, user choice), or corrected current RNA with regenerated summaries")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--reuse-prepared", action="store_true",
                        help="reuse only this cohort's hash-verified RNA/enrichment products")
    args = parser.parse_args()
    if args.cores < 1 or any(n not in range(1, 7) for n in args.figures):
        parser.error("Use positive cores and figure numbers 1–6")
    cohort(ROOT)
    environment = dict(os.environ)
    environment.update(CHRONO_PROJECT_ROOT=str(ROOT), CHRONO_DATA_DIR=str(ROOT / "data"),
                       CHRONO_RECOMPUTE_AS="true", PDAC150_PYTHON=sys.executable,
                       PDAC150_CORES=str(args.cores), PDAC150_CELLLINE_MODE=args.cellline_mode)
    assembly_python = ROOT / ".venv/bin/python"
    environment["CHRONO_ASSEMBLY_PYTHON"] = os.environ.get(
        "CHRONO_ASSEMBLY_PYTHON", str(assembly_python) if assembly_python.exists() else sys.executable)
    for variable in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"]:
        environment[variable] = str(args.cores)
    # A missing preparation is an explicit failure; never accept a baseline root.
    source_data = args.source_data.resolve()
    if source_data == (ROOT / "data").resolve():
        parser.error("--source-data must be the original input-data tree, not this repo's output tree")
    logs = ROOT / "data/logs/pdac150_reproduction"
    status = {"started_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
              "source_data": str(source_data), "manifest_sha256": sha256(ROOT / "config/tcga_pdac_150.tsv"),
              "cellline_mode": args.cellline_mode,
              "stages": [], "complete": False}
    run_id = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S") + f"_{os.getpid()}"
    status["run_id"] = run_id

    def save_status():
        logs.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(status, indent=2) + "\n"
        for destination in [logs / f"run_status_{run_id}.json", logs / "run_status.json"]:
            temporary = destination.with_name(destination.name + f".{os.getpid()}.tmp")
            temporary.write_text(payload)
            temporary.replace(destination)

    def run_step(name, action):
        print(f"Running {name}", flush=True)
        record = {"stage": name, "status": "running"}
        status["stages"].append(record); save_status()
        try:
            result = action()
        except Exception as error:
            record.update(status="failed", error=str(error)); save_status()
            raise
        record.update(status="complete", result=result); save_status()

    if args.stage == "check" or args.dry_run:
        from scripts.stage_pdac150_inputs import build_plan
        plan = build_plan(ROOT, source_data)
        report = {"cohort_samples": 150, "source_data_exists": source_data.is_dir(),
                  "Rscript": shutil.which("Rscript"),
                  "nbclient": importlib.util.find_spec("nbclient") is not None,
                  "input_plan": {k: v for k, v in plan.items() if k not in {"staged_files", "planned_actions"}},
                  "permitted_input_files": len(plan.get("staged_files", []))}
        print(json.dumps(report, indent=2, default=str))
        missing = (plan.get("missing_or_blocking", []) or plan.get("unavailable_external_requirements", [])
                   or any(not item["exists"] for item in plan.get("upstream_rna_preflight", [])))
        return 0 if source_data.is_dir() and not missing and report["Rscript"] and report["nbclient"] else 1

    if args.stage in {"stage-inputs", "all"}:
        run_step("stage-inputs", lambda: command(
            [sys.executable, ROOT / "scripts/stage_pdac150_inputs.py", "--project-root", ROOT,
             "--source-data", source_data, "--mode", args.mode], environment, logs / "stage_inputs.log"))
    if args.stage in {"rna", "all"}:
        reuse_rna = args.reuse_prepared and (ROOT / "data/pdac150_preparation/rna_provenance.json").exists()
        if reuse_rna:
            run_step("rna", lambda: (verify_prepared_data(ROOT), "reused verified PDAC150 RNA")[1])
        else:
            rscript = shutil.which("Rscript")
            if not rscript:
                raise RuntimeError("Rscript unavailable; run this command inside the project's Docker Jupyter environment")
            run_step("rna", lambda: command(
                [rscript, ROOT / "scripts/prepare_pdac150_rna.R", "--project-root", ROOT,
                 "--source-data", source_data, "--cores", args.cores], environment, logs / "prepare_rna.log"))
        verify_prepared_data(ROOT)
    if args.stage in {"enrichment", "all"}:
        if args.reuse_prepared and (ROOT / "data/pdac150_preparation/enrichment_provenance.json").exists():
            run_step("enrichment", lambda: (verify_prepared_data(ROOT, require_enrichment=True), "reused verified enrichment")[1])
        else:
            run_step("enrichment", lambda: command(
                [sys.executable, ROOT / "scripts/prepare_pdac150_enrichment.py", "--project-root", ROOT],
                environment, logs / "prepare_enrichment.log"))
    if args.stage in {"figures", "all"}:
        for number in sorted(set(args.figures)):
            if number != 1:
                verify_prepared_data(ROOT, require_events=number == 5, require_enrichment=number == 3)
            run_step(f"figure-{number}", lambda n=number: execute_figure(n, environment, args.cell_timeout))
    status["complete"] = args.stage == "all" and set(args.figures) == set(range(1, 7))
    status["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
    save_status()
    print(f"Completed requested stages. Run status: {logs / 'run_status.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
