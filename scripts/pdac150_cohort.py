"""Cohort identity and provenance checks shared by the PDAC150 entry points."""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path


TCGA = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}(?:-[0-9]{2}[A-Z])?")
MANIFEST = "config/tcga_pdac_150.tsv"
COHORTS = ("GTEx_Normal", "TCGA-PAAD_Tumor", "CPTAC-3_Tumor")
RNA_PRODUCTS = {
    "Merged/GTEx_TCGA_GEO_merged_meta.csv", "Merged/GTEx_TCGA_merged_meta.csv",
    "Merged/CHIRAL_dual_penalty_phi_12h_geo.csv", "Merged/CHIRAL_dual_penalty_phi_12h.csv",
    "Merged/GTEx_TCGA_GEO_merged_TMM_unfiltered_expression.csv",
    "Merged/GTEx_TCGA_merged_TMM_unfiltered_expression.csv",
    "Merged/regression_periodic_12h_geo.txt", "Merged/Group_TPM_TCGA-PAAD_Tumor.csv",
    *(f"Merged/regression/{kind}_genes_regression_periodic_12h_{group}.txt"
      for kind in ("all", "sig") for group in COHORTS),
    *(f"Merged/regression_windowed/all_genes_regression_periodic_{group}.txt" for group in COHORTS),
}


def sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _manifest_hash_matches(root: str | Path, expected: object) -> bool:
    """Accept an exact manifest hash or its lossless LF/CRLF counterpart only."""
    if not isinstance(expected, str):
        return False
    payload = (Path(root) / MANIFEST).read_bytes()
    if hashlib.sha256(payload).hexdigest() == expected:
        return True
    # Do not erase whitespace or reorder records: only a complete CRLF <-> LF
    # conversion is equivalent. A bare carriage return cannot be newline-normalized.
    if b"\r" in payload and b"\r\n" not in payload:
        return False
    canonical = payload.replace(b"\r\n", b"\n")
    if b"\r" in canonical:
        return False
    alternate = canonical.replace(b"\n", b"\r\n")
    return hashlib.sha256(canonical).hexdigest() == expected or hashlib.sha256(alternate).hexdigest() == expected


def cohort(root: str | Path) -> list[dict[str, str]]:
    root = Path(root)
    with (root / MANIFEST).open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with (root / "config/tcga_excluded_28.tsv").open() as handle:
        excluded = list(csv.DictReader(handle, delimiter="\t"))
    samples = [r["sample_id"] for r in rows]
    patients = [r["patient_id"] for r in rows]
    if len(rows) != 150 or len(set(samples)) != 150 or len(set(patients)) != 150:
        raise ValueError("The locked manifest must contain 150 unique samples and patients")
    if any(s[:12] != p or not re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]", s)
           for s, p in zip(samples, patients)):
        raise ValueError("Manifest must specify primary-01 TCGA samples with matching patient IDs")
    excluded_patients = {r["patient_id"] for r in excluded}
    if len(excluded) != 28 or len(excluded_patients) != 28 or set(patients) & excluded_patients:
        raise ValueError("The 28 exclusions must be unique and disjoint from the retained 150")
    return rows


def validate_tcga_ids(ids, root: str | Path, allow_subset: bool = False) -> list[str]:
    """Validate TCGA IDs in a mixed-cohort collection; do not silently filter it.

    Full aliquot IDs may carry suffixes after the manifest's specimen barcode.
    Patient IDs are also supported for patient-level annotation tables.
    """
    rows = cohort(root)
    allowed = {r["sample_id"] for r in rows}
    allowed_patients = {r["patient_id"] for r in rows}
    observed, seen_patients = [], set()
    for value in ids:
        matches = TCGA.findall(str(value).upper())
        if not matches:
            if "TCGA-" in str(value).upper():
                raise ValueError(f"Malformed TCGA identifier: {value!r}")
            continue
        for sample in matches:
            if sample not in allowed and sample not in allowed_patients:
                raise ValueError(f"TCGA identifier outside the curated 150: {sample}")
            patient = sample[:12]
            if patient in seen_patients:
                raise ValueError(f"Duplicate TCGA patient/sample alias: {patient}")
            seen_patients.add(patient)
            observed.append(sample)
    if not allow_subset and seen_patients != allowed_patients:
        raise ValueError(f"Expected exactly 150 curated TCGA patients; found {len(seen_patients)}")
    return observed


def _data_root(root: str | Path, data_dir=None) -> tuple[Path, Path]:
    root = Path(root).resolve()
    data = Path(data_dir).resolve() if data_dir is not None else root / "data"
    if data != (root / "data").resolve() or (root / "data").is_symlink():
        raise ValueError("PDAC150 must use its own real data/ directory; external whole-data overrides are unsafe")
    return root, data


def _verify_proof(root: Path, data: Path, kind: str) -> dict:
    path = data / "pdac150_preparation" / f"{kind}_provenance.json"
    if not path.exists():
        raise FileNotFoundError(f"Missing fresh PDAC150 {kind} provenance: {path}. Run the preparation stages first.")
    proof = json.loads(path.read_text())
    if not _manifest_hash_matches(root, proof.get("manifest_sha256")):
        raise ValueError(f"{kind}: products belong to a different cohort manifest")
    products = proof.get("products")
    if not isinstance(products, dict) or not products:
        raise ValueError(f"{kind}: provenance must hash every generated product")
    if kind == "rna" and not RNA_PRODUCTS.issubset(products):
        raise ValueError(f"RNA provenance omits required products: {sorted(RNA_PRODUCTS - products.keys())}")
    for relative, expected in products.items():
        product = data / relative
        if Path(relative).is_absolute() or ".." in Path(relative).parts or product.is_symlink():
            raise ValueError(f"Unsafe generated-product path: {relative}")
        if not product.is_file() or not product.resolve().is_relative_to(data.resolve()):
            raise ValueError(f"Missing or externally linked generated product: {product}")
        if sha256(product) != expected:
            raise ValueError(f"{kind}: generated product changed after fitting: {relative}")
    return proof


def verify_prepared_data(project_root: str | Path, data_dir=None, require_events: bool = False,
                         require_enrichment: bool = False) -> dict:
    root, data = _data_root(project_root, data_dir)
    cohort(root)
    proof = _verify_proof(root, data, "rna")
    # The aggregate legacy interface uses Gene as an ENSG ID; individual
    # per-cohort tables use Gene symbols plus an explicit ENSG column.
    aggregate = data / "Merged/regression_periodic_12h_geo.txt"
    with aggregate.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"Gene", "ENSG", "Group"}.issubset(reader.fieldnames or []):
            raise ValueError("Aggregate RNA regression requires Gene, ENSG, and Group columns")
        for row in reader:
            if row["Gene"] != row["ENSG"] or not row["Gene"].startswith("ENSG"):
                raise ValueError("Aggregate Gene identifiers must be versionless ENSG IDs")
    for name, separator in [("GTEx_TCGA_GEO_merged_meta.csv", ","),
                            ("GTEx_TCGA_merged_meta.csv", "\t")]:
        path = data / "Merged" / name
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter=separator)
            metadata = list(reader)
        if not metadata or "Sample" not in metadata[0] or "Info" not in metadata[0]:
            raise ValueError(f"Metadata must have Sample and Info columns: {path}")
        validate_tcga_ids([r["Sample"] for r in metadata if r["Info"] == "TCGA-PAAD_Tumor"], root)
    for kind, required in [("events", require_events), ("enrichment", require_enrichment)]:
        if required:
            derived = _verify_proof(root, data, kind)
            if derived.get("rna_provenance_sha256") != sha256(data / "pdac150_preparation/rna_provenance.json"):
                raise ValueError(f"{kind} fits do not belong to the current RNA phases and normalization")
    return proof


def write_product_provenance(root: str | Path, kind: str, paths, extra: dict | None = None) -> Path:
    root, data = _data_root(root)
    if kind not in {"rna", "events", "enrichment"}:
        raise ValueError("Unknown product provenance kind")
    products = {}
    for path in paths:
        path = Path(path)
        if not path.is_absolute():
            path = data / path
        if path.is_symlink() or not path.resolve().is_relative_to(data.resolve()):
            raise ValueError(f"Generated products must be local files: {path}")
        path = path.resolve()
        relative = path.relative_to(data).as_posix()
        products[relative] = sha256(path)
    proof = {"manifest_sha256": sha256(root / MANIFEST), "products": products, **(extra or {})}
    if kind in {"events", "enrichment"}:
        proof["rna_provenance_sha256"] = sha256(data / "pdac150_preparation/rna_provenance.json")
    output = data / "pdac150_preparation" / f"{kind}_provenance.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(proof, indent=2) + "\n")
    return output
