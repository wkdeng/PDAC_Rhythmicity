#!/usr/bin/env python3
"""Stage only original PDAC150 inputs; never import cohort-derived analysis products."""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import shutil
import sys
from collections import Counter
from pathlib import Path


def brace_expand(pattern: str) -> list[str]:
    """Expand the small comma-list syntax used by the checked-in manifest."""
    start = pattern.find("{")
    if start < 0:
        return [pattern]
    end = pattern.find("}", start)
    if end < 0:
        raise ValueError(f"unclosed brace in manifest pattern: {pattern}")
    return [expanded for option in pattern[start + 1:end].split(",")
            for expanded in brace_expand(pattern[:start] + option + pattern[end + 1:])]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def relative_link(source: Path, destination: Path) -> None:
    destination.symlink_to(os.path.relpath(source, destination.parent))


def load_manifest(project_root: Path) -> dict:
    path = project_root / "config" / "input_requirements.json"
    with path.open() as handle:
        return json.load(handle)


def expand_inputs(source_data: Path, requirements: dict) -> tuple[list[tuple[Path, str]], list[str]]:
    inputs, missing = [], []
    for item in requirements["items"]:
        found = []
        for pattern in item["patterns"]:
            for expanded in brace_expand(pattern):
                found.extend(Path(value) for value in glob.glob(str(source_data / expanded), recursive=True))
        found = sorted({path for path in found if path.is_file()})
        if item.get("required"):
            for pattern in item["patterns"]:
                pattern_found = []
                for expanded in brace_expand(pattern):
                    pattern_found.extend(glob.glob(str(source_data / expanded), recursive=True))
                if not any(Path(path).is_file() for path in pattern_found):
                    missing.append(f"required input missing: {item['name']} ({pattern})")
        inputs.extend((path, item["name"]) for path in found)
    return sorted(inputs, key=lambda pair: str(pair[0])), missing


def is_forbidden(relative: Path, requirements: dict) -> bool:
    text = relative.as_posix()
    allowed = requirements.get("allowed_destination_paths", [])
    if any(text == path or text.startswith(path + "/") for path in allowed):
        return False
    return any(text == prefix or text.startswith(prefix + "/") for prefix in requirements["forbidden_destination_prefixes"])


def build_plan(project_root: Path, source_data: Path) -> dict:
    """Return a JSON-serializable, non-mutating staging plan.

    ``source_path`` and every planned destination are relative so this plan can be
    saved or compared without embedding a workstation-specific source path.
    """
    requirements = load_manifest(project_root)
    inputs, missing = expand_inputs(source_data, requirements)
    data_root = project_root / "data"
    item_by_name = {item["name"]: item for item in requirements["items"]}
    actions, records = [], []
    for source, category in inputs:
        source_relative = source.relative_to(source_data)
        item = item_by_name[category]
        if item.get("destination_prefix"):
            relative = Path(item["destination_prefix"]) / source_relative.relative_to(item["source_prefix"])
        else:
            relative = source_relative
        if relative.is_absolute() or ".." in relative.parts or is_forbidden(relative, requirements):
            raise RuntimeError(f"manifest selected forbidden derived destination: {relative}")
        destination = data_root / relative
        source_hash = sha256(source)
        record = {"destination": str(Path("data") / relative), "source_path": str(source_relative),
                  "sha256": source_hash, "bytes": source.stat().st_size, "category": category}
        records.append(record)
        if destination.exists() or destination.is_symlink():
            same = destination.is_symlink() and destination.resolve() == source.resolve()
            if not same and destination.is_file():
                same = sha256(destination) == source_hash
            if not same:
                missing.append(f"destination collision: {destination.relative_to(project_root)}")
            continue
        actions.append((source, destination))
    external = []
    for item in requirements.get("external_requirements", []):
        configured = os.environ.get(item.get("env_var", ""), item["default_path"])
        candidate = Path(configured)
        if not candidate.is_absolute():
            candidate = project_root / candidate
        candidate = candidate.resolve()
        required_paths = item.get("required_paths", [])
        alternatives = item.get("alternatives", [])
        missing_paths = [path for path in required_paths if not (candidate / path).exists()]
        bundle_roots = [candidate] + [project_root / path for path in item.get("bundle_paths", [])]
        alternative_complete = (not alternatives or
                                any(all((base / path).is_file() for path in bundle)
                                    for base in bundle_roots for bundle in alternatives))
        indexed_bams = any(p.with_suffix(p.suffix + ".bai").is_file() or p.with_suffix(".bai").is_file()
                           for p in candidate.glob("*.bam")) if item.get("accept_indexed_bams") else False
        exists = not missing_paths and ((candidate.is_dir() and not alternatives) or alternative_complete or indexed_bams)
        external.append({"name": item["name"], "path": configured, "exists": exists,
                         "required": item["required"], "missing_paths": missing_paths,
                         "coverage_bundle_present": alternative_complete, "note": item["note"]})
    upstream_rna = [{"path": path, "exists": (source_data / path).is_file()}
                    for path in requirements.get("upstream_rna_requirements", [])]
    source_counts = dict(sorted(Counter(category for _, category in inputs).items()))
    return {"source_data": ".", "source_counts": source_counts, "staged_files": records,
              "planned_actions": [{"source": str(source.relative_to(source_data)),
                                   "destination": str(destination.relative_to(project_root))} for source, destination in actions],
              "missing_or_blocking": missing, "external_requirements": external,
              "unavailable_external_requirements": [item for item in external if item["required"] and not item["exists"]],
              "upstream_rna_preflight": upstream_rna}


def stage(project_root: Path, source_data: Path, mode: str, check: bool, dry_run: bool) -> int:
    report = build_plan(project_root, source_data)
    data_root = project_root / "data"
    report["mode"] = mode
    print(json.dumps(report, indent=2, sort_keys=True))
    if check or dry_run:
        return 1 if report["missing_or_blocking"] or report["unavailable_external_requirements"] else 0
    if report["missing_or_blocking"]:
        return 1
    for action in report["planned_actions"]:
        source = source_data / action["source"]
        destination = project_root / action["destination"]
        destination.parent.mkdir(parents=True, exist_ok=True)
        if mode == "symlink":
            relative_link(source, destination)
        else:
            shutil.copy2(source, destination)
    provenance = data_root / "pdac150_preparation" / "staged_inputs.json"
    provenance.parent.mkdir(parents=True, exist_ok=True)
    provenance.write_text(json.dumps({"schema_version": 1, "source_data": ".",
                                      "mode": mode, "inputs": report["staged_files"],
                                      "external_requirements": report["external_requirements"]}, indent=2) + "\n")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--source-data", type=Path, default=Path(__file__).resolve().parents[2] / "ChronoTherapy" / "data")
    parser.add_argument("--mode", choices=("symlink", "copy"), default="symlink")
    parser.add_argument("--check", action="store_true", help="report coverage and collisions without writing")
    parser.add_argument("--dry-run", action="store_true", help="report planned staging actions without writing")
    args = parser.parse_args()
    return stage(args.project_root.resolve(), args.source_data.resolve(), args.mode, args.check, args.dry_run)


if __name__ == "__main__":
    sys.exit(main())
