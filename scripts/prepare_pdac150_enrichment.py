"""Regenerate PDAC-150 pathway tables; never copy 178-sample enrichment output.

GO intentionally preserves the historical strict upper-tail implementation
``P(X > m)`` (rather than the conventional ``P(X >= m)``), including the
1e-22 floor and -log10 cap of 22, so regenerated figures are method-compatible.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


GO_COLUMNS = ["Group", "ID", "GO_Term", "Term", "m", "M", "n", "N", "E_ratio", "P_value"]
GO_PARAMS = {"process_only": True, "term_size": 5, "enrichment_ratio": ">1", "tail": "P(X>m)", "floor": 1e-22, "logcap": 22}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def required_resources(root: Path) -> list[Path]:
    return [root / "data/enrichment/human_info.txt", root / "data/enrichment/go_name.txt", root / "data/enrichment/goa_human.gpa",
            root / "data/Ref/Reactome_anno_HS.txt", root / "scripts/reactome_enrichment_analysis.R", root / "scripts/kegg_enrichment_analysis.R"]


def _go(root: Path) -> Path:
    import pandas as pd
    from scipy.stats import hypergeom

    enrichment = root / "data/enrichment"; mapping = {}
    for line in (enrichment / "human_info.txt").read_text().splitlines():
        fields = line.strip()[1:].split("|")
        if len(fields) == 3:
            mapping[fields[0]] = mapping[fields[1]] = fields[2]
    names = {}
    for line in (enrichment / "go_name.txt").read_text().splitlines():
        fields = line.split("\t")
        if len(fields) >= 3: names[fields[0]] = (fields[1], fields[2])
    annotations, background = {}, set()
    for line in (enrichment / "goa_human.gpa").open():
        if line.startswith("!"): continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) > 3:
            background.add(fields[1]); annotations.setdefault(fields[3], set()).add(fields[1])
    rows = []
    for source in sorted((root / "data/Merged/regression").glob("sig_genes_regression_periodic_12h_*.txt")):
        genes = pd.read_csv(source, sep="\t").get("ENSG", pd.Series(dtype=str)).astype(str).str.split(".").str[0]
        query = {mapping[g] for g in genes if g in mapping}; annotated = query & background
        M, N = len(annotated), len(background)
        if not M: continue
        for term, members in annotations.items():
            m, n = len(annotated & members), len(members)
            ratio = (m * N / (M * n)) if m and n else 0
            name, namespace = names.get(term, ("N/A", "N/A"))
            if not (m and ratio > 1 and namespace == "biological process" and n >= 5): continue
            # Deliberate legacy strict tail: sf(m) == P[X > m].
            score = min(22.0, -__import__("math").log10(max(1e-22, float(hypergeom.sf(m, N, M, n)))))
            rows.append([source.name, term, name, namespace, m, M, n, N, ratio, score])
    out = enrichment / "full_term_GO_Regression_CHIRAL_12h.txt"
    pd.DataFrame(rows, columns=GO_COLUMNS).to_csv(out, sep="\t", index=False)
    return out


def _r(root: Path, script: str) -> None:
    subprocess.run(["Rscript", str(root / "scripts" / script)], cwd=root, check=True)


def _copies(root: Path, originals: list[Path]) -> list[Path]:
    outputs = []
    for original in originals:
        for suffix in ("_12h_geo.txt", "_12h_plus_geo.txt"):
            target = original.with_name(original.name.replace("_12h.txt", suffix))
            shutil.copyfile(original, target); outputs.append(target)
    return outputs


def _link(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    target.symlink_to(source.resolve(), target_is_directory=source.is_dir())


def _validate_table(path: Path) -> None:
    import pandas as pd
    observed = list(pd.read_csv(path, sep="\t", nrows=0).columns)
    if observed != GO_COLUMNS:
        raise ValueError(f"{path} has incompatible enrichment schema: {observed}")


def _fresh_outputs(root: Path) -> list[Path]:
    """Run all generators in a disposable working tree, then atomically promote tables."""
    with tempfile.TemporaryDirectory(prefix="pdac150_enrichment_") as temp:
        work = Path(temp)
        for relative in ("data/Merged/regression", "data/Ref/Reactome_anno_HS.txt",
                         "data/enrichment/human_info.txt", "data/enrichment/go_name.txt", "data/enrichment/goa_human.gpa"):
            _link(root / relative, work / relative)
        (work / "data/enrichment").mkdir(parents=True, exist_ok=True)
        go = _go(work)
        _r(work, str(root / "scripts/reactome_enrichment_analysis.R"))
        _r(work, str(root / "scripts/kegg_enrichment_analysis.R"))
        originals = [go, work / "data/enrichment/full_term_Reactome_Regression_CHIRAL_12h.txt",
                     work / "data/enrichment/full_term_KEGG_Regression_CHIRAL_12h.txt"]
        if any(not p.is_file() for p in originals):
            raise FileNotFoundError("A fresh enrichment helper did not produce its canonical output")
        generated = originals + _copies(work, originals)
        for path in generated: _validate_table(path)
        promoted = []
        destination = root / "data/enrichment"
        for path in generated:
            target = destination / path.name
            temporary_target = target.with_suffix(target.suffix + ".tmp")
            shutil.copyfile(path, temporary_target)
            temporary_target.replace(target)
            promoted.append(target)
        return promoted


def main() -> int:
    parser = argparse.ArgumentParser(); parser.add_argument("--root", "--project-root", dest="root", type=Path, default=Path.cwd()); parser.add_argument("--check", action="store_true"); args = parser.parse_args(); root = args.root.resolve()
    missing = [str(p) for p in required_resources(root) if not p.is_file()]
    if missing: raise FileNotFoundError("Missing immutable enrichment resources: " + ", ".join(missing))
    if str(root) not in sys.path: sys.path.insert(0, str(root))
    from scripts.pdac150_cohort import verify_prepared_data, write_product_provenance
    verify_prepared_data(root)
    if args.check:
        subprocess.run(["Rscript", "-e", "stopifnot(requireNamespace('dplyr'),requireNamespace('readr'),requireNamespace('clusterProfiler'),requireNamespace('org.Hs.eg.db'))"], check=True)
        return 0
    outputs = _fresh_outputs(root)
    write_product_provenance(root, "enrichment", outputs, extra={"rna_provenance_sha256": sha256(root / "data/pdac150_preparation/rna_provenance.json"), "go_params": GO_PARAMS})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
