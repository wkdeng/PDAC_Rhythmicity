#!/usr/bin/env python3
"""Stage a read-only, provenance-checked historical Figure 6 CMO input view.

The historical RNA aggregate and the ten retained BioCycle input matrices are
linked from the explicitly archived duplicate-ZT bundle.  All other Figure 6
inputs are linked only from the exact CMO paths recorded by the successful
publication input manifest.  Nothing under ``--cmo-data`` is modified.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from typing import Any


P_VALUE = 0.05
PROVENANCE = "historical_view_provenance.json"
# Public name used by the Figure 6 integration verifier.
PROVENANCE_NAME = PROVENANCE
CONFIG = Path(__file__).resolve().parents[1] / "config" / "cellline_historical_inputs.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _within(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


def _safe_relative(value: str) -> Path:
    path = Path(value)
    if path.is_absolute() or ".." in path.parts:
        raise ValueError(f"Unsafe relative path: {value!r}")
    return path


def _load_config(config_path: Path = CONFIG) -> dict[str, Any]:
    raw = json.loads(config_path.read_text())
    required = {"schema_version", "archive_biocycle_root", "historical_summary_root",
                "historical_summary_sha256", "rna_lines_all_11", "retained_lines_10",
                "expected_rhythmic_counts", "static_files"}
    missing = required.difference(raw)
    if missing or raw["schema_version"] != 1:
        raise ValueError(f"Invalid historical-cellline config; missing={sorted(missing)}")
    for key in ("archive_biocycle_root", "historical_summary_root"):
        _safe_relative(raw[key])
    for value in raw["static_files"]:
        _safe_relative(value)
    lines = raw["rna_lines_all_11"]
    retained = raw["retained_lines_10"]
    if len(lines) != 11 or len(set(lines)) != 11 or len(retained) != 10 or not set(retained).issubset(lines):
        raise ValueError("Historical config must describe 11 raw RNA series and 10 retained series")
    if set(raw["expected_rhythmic_counts"]) != set(lines):
        raise ValueError("Historical config count keys must exactly match all 11 RNA series")
    return raw


def _sources(cmo_data: Path, config: dict[str, Any]) -> dict[str, Path]:
    archive = _safe_relative(config["archive_biocycle_root"])
    summary = _safe_relative(config["historical_summary_root"])
    sources: dict[str, Path] = {
        "biocycle_analysis/biocycle_all_results.csv": cmo_data / archive / "biocycle_all_results.csv",
    }
    # Preserve all 11 archived RNA matrices for inspection, even though the
    # publication panels retain ten lines after the documented exclusion.
    for line in config["rna_lines_all_11"]:
        name = f"input_{line}.txt"
        sources[f"biocycle_analysis/inputs/{name}"] = cmo_data / archive / "inputs" / name
    for name in config["historical_summary_sha256"]:
        sources[f"cellline_validation/1708_comprehensive_biocycle/{name}"] = cmo_data / summary / name
    for relative in config["static_files"]:
        sources[relative] = cmo_data / _safe_relative(relative)
    event_root = "cellline_validation/biocycle_events"
    for line in config["retained_lines_10"]:
        relative = f"{event_root}/biocycle_apa_{line}.csv"
        sources[relative] = cmo_data / relative
    return sources


def _safe_view(cmo_data: Path, view_dir: Path) -> tuple[Path, Path]:
    cmo = cmo_data.resolve()
    if not cmo.is_dir():
        raise FileNotFoundError(f"CMO data directory does not exist: {cmo}")
    if view_dir.exists() and (view_dir.is_symlink() or not view_dir.is_dir()):
        raise ValueError(f"Historical view must be a real directory: {view_dir}")
    view = view_dir.resolve()
    if _within(view, cmo):
        raise ValueError(f"Refusing to write an input view inside CMO data: {view}")
    return cmo, view


def _count_rhythmic(aggregate: Path, lines: list[str]) -> dict[str, int]:
    counts = {line: 0 for line in lines}
    with aggregate.open(newline="") as handle:
        for row in csv.DictReader(handle):
            line = row.get("cell_line")
            if line in counts and float(row["P_VALUE"]) < P_VALUE:
                counts[line] += 1
    return counts


def _proof(cmo: Path, view: Path, config: dict[str, Any], sources: dict[str, Path], config_path: Path) -> dict[str, Any]:
    records = []
    for relative, source in sorted(sources.items()):
        target = view / _safe_relative(relative)
        if not target.is_symlink() or target.resolve() != source.resolve():
            raise ValueError(f"Historical view target is not the expected symlink: {target}")
        digest = sha256(source)
        records.append({"view_relative_path": relative,
                        "source_relative_path": source.relative_to(cmo).as_posix(),
                        "bytes": source.stat().st_size, "sha256": digest})
    counts = _count_rhythmic(sources["biocycle_analysis/biocycle_all_results.csv"], config["rna_lines_all_11"])
    expected = {key: int(value) for key, value in config["expected_rhythmic_counts"].items()}
    if counts != expected:
        raise ValueError(f"Archived RNA rhythmic counts do not match pinned historical values: {counts}")
    frozen = {}
    for name, expected_hash in config["historical_summary_sha256"].items():
        relative = f"cellline_validation/1708_comprehensive_biocycle/{name}"
        observed = sha256(sources[relative])
        if observed != expected_hash:
            raise ValueError(f"Frozen historical summary hash mismatch: {name}")
        frozen[name] = observed
    return {"schema_version": 1, "kind": "pdac150_figure6_historical_input_view",
            "p_value_threshold": P_VALUE, "config_sha256": sha256(config_path),
            "archive_biocycle_root": config["archive_biocycle_root"],
            "historical_summary_root": config["historical_summary_root"],
            "rna_lines_all_11": config["rna_lines_all_11"], "retained_lines_10": config["retained_lines_10"],
            "expected_rhythmic_counts_all_11": expected,
            "frozen_historical_summary_sha256": frozen, "inputs": records}


def prepare(cmo_data: Path, out_dir: Path, *, config_path: Path = CONFIG) -> dict[str, Any]:
    """Create the local symlink-only historical view and return its proof."""
    config = _load_config(config_path)
    cmo, view = _safe_view(Path(cmo_data), Path(out_dir))
    view.mkdir(parents=True, exist_ok=True)
    sources = _sources(cmo, config)
    missing = [str(source) for source in sources.values() if not source.is_file()]
    if missing:
        raise FileNotFoundError("Missing historical Figure 6 source(s): " + ", ".join(missing))
    if any(view.iterdir()):
        proof_path = view / PROVENANCE
        if proof_path.is_symlink() or not proof_path.is_file():
            raise ValueError(f"Existing historical view lacks safe provenance: {proof_path}")
        prior = json.loads(proof_path.read_text())
        if prior.get("kind") != "pdac150_figure6_historical_input_view":
            raise ValueError("Refusing to update a directory not created as a historical input view")
    for relative, source in sources.items():
        target = view / _safe_relative(relative)
        if target.exists() or target.is_symlink():
            if not target.is_symlink() or target.resolve() != source.resolve():
                raise ValueError(f"Existing view target conflicts with expected source: {target}")
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(os.path.relpath(source, target.parent), target)
    proof = _proof(cmo, view, config, sources, config_path)
    (view / PROVENANCE).write_text(json.dumps(proof, indent=2) + "\n")
    return verify_view(cmo, view, config_path=config_path)


def verify_view(cmo_data: Path, view_dir: Path, *, config_path: Path = CONFIG) -> dict[str, Any]:
    """Verify source hashes, view symlinks, pinned counts, and frozen summaries."""
    config = _load_config(config_path)
    cmo, view = _safe_view(Path(cmo_data), Path(view_dir))
    proof_path = view / PROVENANCE
    if proof_path.is_symlink() or not proof_path.is_file():
        raise ValueError(f"Missing or unsafe historical-view provenance: {proof_path}")
    proof = json.loads(proof_path.read_text())
    if proof.get("kind") != "pdac150_figure6_historical_input_view" or proof.get("config_sha256") != sha256(config_path):
        raise ValueError("Historical-view provenance does not match this configuration")
    sources = _sources(cmo, config)
    expected_records = _proof(cmo, view, config, sources, config_path)
    for key in ("archive_biocycle_root", "historical_summary_root", "rna_lines_all_11", "retained_lines_10",
                "expected_rhythmic_counts_all_11", "frozen_historical_summary_sha256", "inputs"):
        if proof.get(key) != expected_records.get(key):
            raise ValueError(f"Historical-view provenance mismatch for {key}")
    return proof


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cmo-data", type=Path, default=Path(__file__).resolve().parents[2] / "CircadianMultiOmics" / "data")
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parents[1] / "data" / "ref" / "cellline_historical")
    parser.add_argument("--check", action="store_true", help="verify an existing view without writing")
    args = parser.parse_args()
    proof = verify_view(args.cmo_data, args.out_dir) if args.check else prepare(args.cmo_data, args.out_dir)
    print(json.dumps({"kind": proof["kind"], "inputs": len(proof["inputs"]),
                      "retained_lines": len(proof["retained_lines_10"])}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
