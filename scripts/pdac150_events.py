"""Fresh event-product bridges for the curated PDAC-150 rerun.

These helpers deliberately write the legacy filenames consumed by Figure 5,
but only from objects freshly constructed by Figures 3 and 4.  They do not
read or validate the legacy 178-sample event caches.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Iterable, Mapping


def selected_event_is_eligible(
    psi: Iterable[object],
    coverage: Iterable[object],
    positions: Iterable[int],
    *,
    prevalence: float,
    min_reads: float,
    min_variance: float,
    min_range: float,
) -> bool:
    """Apply every AS eligibility filter after subsetting to retained samples."""
    import math

    subset = list(positions)
    values = [float(psi[i]) for i in subset]
    depths = [float(coverage[i]) for i in subset]
    finite = [(x, d) for x, d in zip(values, depths) if math.isfinite(x)]
    if len(finite) < max(10, math.ceil(len(subset) * prevalence)):
        return False
    if not any(d > min_reads for _, d in finite):
        return False
    x = [value for value, _ in finite]
    mean = sum(x) / len(x)
    variance = sum((value - mean) ** 2 for value in x) / len(x)
    return variance >= min_variance and (max(x) - min(x)) >= min_range


def export_as_products(data_dir: str | Path, events: Mapping[str, object], variable_se: Mapping[str, object]) -> list[Path]:
    """Write refit canonical AS results and variable-SE source matrices."""
    import pandas as pd

    root = Path(data_dir)
    cohort_dirs = {"TCGA_Tumor": "TCGA", "CPTAC_Tumor": "CPTAC", "GTEx_Normal": "GTEx"}
    written: list[Path] = []
    for cohort, directory in cohort_dirs.items():
        frame = events[cohort].copy()
        groups = ((event_type, frame.loc[frame["event_type"].eq(event_type)].copy()
                   if "event_type" in frame else pd.DataFrame(columns=frame.columns))
                  for event_type in ("SE", "A3SS", "A5SS", "MXE", "RI"))
        for event_type, part in groups:
            out = root / "AS" / directory / "rhythmic_results" / cohort / str(event_type) / "all_results.csv"
            out.parent.mkdir(parents=True, exist_ok=True)
            part = part.copy().rename(columns={"p": "p_value", "q": "qvalue"})
            # The established AS contract stores radians in ``acrophase`` and
            # hours separately; Fig3's fit object already carries both.
            if "acrophase_rad" in part:
                part["acrophase"] = part["acrophase_rad"]
            if "n_samples" in part and "n" not in part:
                part["n"] = part["n_samples"]
            if "relative_amplitude" not in part:
                if "sd" in part:
                    part["relative_amplitude"] = part["amplitude"] / part["sd"].replace(0, float("nan"))
                else:
                    part["relative_amplitude"] = float("nan")
            for column in ("event_id", "gene_id", "gene_symbol", "p_value", "qvalue", "amplitude"):
                if column not in part:
                    part[column] = float("nan")
            # Figure 5 accepts fdr or qvalue; write both to make the contract explicit.
            if "fdr" not in part and "qvalue" in part:
                part["fdr"] = part["qvalue"]
            part.to_csv(out, index=False)
            written.append(out)
        if cohort in variable_se:
            out = root / "AS" / directory / "filtered_events" / f"{directory}_SE_variable_AS.csv"
            out.parent.mkdir(parents=True, exist_ok=True)
            variable = variable_se[cohort]
            if variable.empty:
                variable = pd.DataFrame(columns=["ID", "GeneID", "geneSymbol", "chr", "strand", "IncLevel1"])
            variable.to_csv(out, index=False)
            written.append(out)
    return written


def export_apa_products(data_dir: str | Path, apa: Mapping[str, object], pdui: Mapping[str, object], metadata: Mapping[str, object], overlap: Mapping[str, object]) -> list[Path]:
    """Write the parent Figure 5 contract from fresh DaPars fits.

    Membership is the union of rhythmic hosts, as in the parent source tables.
    It is a conditional comparison pool, not all tested APA host genes.
    """
    import pandas as pd

    root = Path(data_dir)
    written: list[Path] = []
    for cohort in ("TCGA", "CPTAC", "GTEx"):
        fit = apa[cohort].copy()
        meta = metadata[cohort].copy()
        out_fit = fit.join(meta, how="left").rename_axis("transcript_id").reset_index()
        out_fit = out_fit.rename(columns={"p": "p_value", "q": "fdr"})
        if "fdr" not in out_fit:
            out_fit["fdr"] = float("nan")
        fit_path = root / "polyAPA" / cohort / "rhythmic_results" / f"{cohort}_apa_rhythmic_all.csv"
        fit_path.parent.mkdir(parents=True, exist_ok=True)
        out_fit.to_csv(fit_path, index=False)
        written.append(fit_path)
        matrix_path = root / "polyAPA" / cohort / "filtered_apa" / f"{cohort}_variable_apa_events.csv"
        matrix_path.parent.mkdir(parents=True, exist_ok=True)
        pdui[cohort].rename_axis("event_id").reset_index().to_csv(matrix_path, index=False)
        written.append(matrix_path)
    comparison_root = root / "polyAPA" / "comparison"
    comparison_root.mkdir(parents=True, exist_ok=True)
    for tumor in ("TCGA", "CPTAC"):
        item = overlap[f"{tumor}_GTEx"]
        expression = item["expression"].copy()
        expression = expression.rename(columns={"ensg": "host_ensg", "gene": "host_gene_symbol",
                                                "event": "apa_event_id", "transcript": "transcript_id",
                                                "phase": "apa_acrophase_hours", "gene_phase": "expr_acrophase_hours",
                                                "lag_h": "phase_lag_hours", "p": "p_value", "q": "fdr",
                                                "gene_q": "expr_q", "gene_amplitude": "expr_amplitude",
                                                "gene_p": "expr_p"})
        expression["apa_gene_symbol"] = expression.get("apa_gene_symbol", expression.get("host_gene_symbol", ""))
        expression["expr_gene_symbol"] = expression.get("expr_gene_symbol", expression.get("host_gene_symbol", ""))
        expression["apa_set"] = expression.get("apa_set", expression.get("set", ""))
        expression["apa_set_label"] = expression["apa_set"].map({"tumor_only": "Tumor only", "shared": "Shared", "normal_only": "Normal only"}).fillna(expression["apa_set"])
        lag_path = comparison_root / f"apa_expression_phase_lag_{tumor.lower()}_vs_gtex.tsv"
        expression.to_csv(lag_path, sep="\t", index=False)
        written.append(lag_path)
        symbols = {}
        for cohort in (tumor, "GTEx"):
            source = metadata[cohort]
            symbols.update(source.dropna(subset=["ensg", "gene"]).drop_duplicates("ensg").set_index("ensg")["gene"].to_dict())
        rows = []
        for apa_set, hosts in item["gene_sets"].items():
            for host in sorted(hosts):
                rows.append({"host_ensg": host, "host_gene_symbol": symbols.get(host, ""), "apa_set": apa_set,
                             "apa_set_label": {"tumor_only": "Tumor only", "shared": "Shared", "normal_only": "Normal only"}.get(apa_set, apa_set),
                             f"{tumor}_apa_rhythmic": host in item["gene_sets"]["tumor_only"] or host in item["gene_sets"]["shared"],
                             "GTEx_apa_rhythmic": host in item["gene_sets"]["normal_only"] or host in item["gene_sets"]["shared"]})
        membership = pd.DataFrame(rows, columns=["host_ensg", "host_gene_symbol", "apa_set", "apa_set_label", f"{tumor}_apa_rhythmic", "GTEx_apa_rhythmic"]).drop_duplicates("host_ensg")
        membership_path = comparison_root / f"apa_host_gene_set_membership_{tumor.lower()}_vs_gtex.tsv"
        membership.to_csv(membership_path, sep="\t", index=False)
        written.append(membership_path)
    return written


def export_mirna_site_triads(
    data_dir: str | Path,
    fig04_table_dir: str | Path,
    canonical_mirna_key: Callable[[object], object],
) -> Path:
    """Bridge fresh Figure 4 pair/APA tables to Figure 5 site-burden input.

    This intentionally writes only the static TargetScan fields consumed by
    Figure 5.  Rhythmic membership follows the historical triad definition's
    nominal p-value thresholds, while every fit and pair comes from the active
    Figure 4 execution.  The caller supplies Figure 4's canonical miRNA-key
    function so the bridge cannot quietly use a divergent identifier rule.
    """
    import pandas as pd

    root = Path(data_dir)
    table_dir = Path(fig04_table_dir)
    pair_path = table_dir / "fig4_mirna_target_phase_pairs.tsv"
    mapping_path = table_dir / "mirna_target_ensg_mapping.tsv"
    apa_paths = [
        table_dir / "apa_expression_phase_pairs_tcga_vs_gtex.tsv",
        table_dir / "apa_expression_phase_pairs_cptac_vs_gtex.tsv",
    ]
    targetscan_path = root / "miRNA" / "targets" / "predicted_targets.tsv"
    required_paths = [pair_path, mapping_path, *apa_paths, targetscan_path]
    missing = [str(path) for path in required_paths if not path.is_file()]
    if missing:
        raise FileNotFoundError("Fresh Figure 4 triad bridge inputs are missing: " + ", ".join(missing))

    pairs = pd.read_csv(pair_path, sep="\t", low_memory=False)
    required_pairs = {"cohort", "matrix_mirna_id", "ensg", "mirna_p", "gene_p"}
    if not required_pairs.issubset(pairs.columns):
        raise ValueError(f"Figure 4 pair table lacks columns: {sorted(required_pairs - set(pairs.columns))}")
    pairs["mirna_p"] = pd.to_numeric(pairs["mirna_p"], errors="coerce")
    pairs["gene_p"] = pd.to_numeric(pairs["gene_p"], errors="coerce")
    pairs["ensg"] = pairs["ensg"].astype("string").str.replace(r"\..*$", "", regex=True)
    pairs["mirna_key"] = pairs["matrix_mirna_id"].map(canonical_mirna_key)
    pairs = pairs.loc[
        pairs["cohort"].isin(["TCGA", "CPTAC", "GTEx"])
        & pairs["mirna_p"].lt(0.05)
        & pairs["gene_p"].lt(0.05)
        & pairs["mirna_key"].notna()
        & pairs["ensg"].notna()
        & pairs["ensg"].ne("")
    , ["cohort", "mirna_key", "ensg"]].copy()

    apa_parts = []
    required_apa = {"cohort", "event", "ensg", "gene", "p", "gene_p"}
    for path in apa_paths:
        frame = pd.read_csv(path, sep="\t", low_memory=False)
        if not required_apa.issubset(frame.columns):
            raise ValueError(f"{path.name} lacks columns: {sorted(required_apa - set(frame.columns))}")
        frame["p"] = pd.to_numeric(frame["p"], errors="coerce")
        frame["gene_p"] = pd.to_numeric(frame["gene_p"], errors="coerce")
        frame["ensg"] = frame["ensg"].astype("string").str.replace(r"\..*$", "", regex=True)
        frame["source_file"] = path.name
        apa_parts.append(frame.loc[
            frame["cohort"].isin(["TCGA", "CPTAC", "GTEx"])
            & frame["p"].lt(0.05)
            & frame["gene_p"].lt(0.05)
            & frame["ensg"].notna()
            & frame["ensg"].ne("")
        , ["cohort", "event", "ensg", "gene", "p", "source_file"]])
    apa = pd.concat(apa_parts, ignore_index=True)
    # Match the original comparison-table rule: stable order after the p-value
    # and source-file tie-break, then one cohort/event/host row.
    apa = (apa.sort_values(["cohort", "event", "ensg", "p", "source_file"], kind="mergesort")
              .drop_duplicates(["cohort", "event", "ensg"], keep="first"))

    targetscan = pd.read_csv(targetscan_path, sep="\t", low_memory=False)
    mapping = pd.read_csv(mapping_path, sep="\t", low_memory=False)
    required_targetscan = {
        "mirna_id", "target_gene_symbol", "seed_family", "n_targetscan_transcripts",
        "targetscan_total_conserved_sites", "targetscan_total_nonconserved_sites",
    }
    required_mapping = {"mirna_key", "gene", "ensg"}
    if not required_targetscan.issubset(targetscan.columns):
        raise ValueError("TargetScan reference lacks fields required for Figure 5 site burden")
    if not required_mapping.issubset(mapping.columns):
        raise ValueError("Fresh Figure 4 TargetScan ENSG mapping lacks required fields")
    targetscan["mirna_key"] = targetscan["mirna_id"].map(canonical_mirna_key)
    targetscan["gene"] = targetscan["target_gene_symbol"].astype("string").str.strip().str.upper()
    mapping["gene"] = mapping["gene"].astype("string").str.strip().str.upper()
    mapping["ensg"] = mapping["ensg"].astype("string").str.replace(r"\..*$", "", regex=True)
    mapping = mapping.dropna(subset=["mirna_key", "gene", "ensg"]).drop_duplicates(["mirna_key", "gene"], keep="first")
    targetscan = targetscan.merge(mapping[["mirna_key", "gene", "ensg"]], on=["mirna_key", "gene"], how="left", validate="many_to_one")
    targetscan = targetscan.dropna(subset=["mirna_key", "ensg"]).drop_duplicates(["mirna_key", "ensg"], keep="first")
    static_columns = [
        "mirna_key", "ensg", "mirna_id", "seed_family", "n_targetscan_transcripts",
        "targetscan_total_conserved_sites", "targetscan_total_nonconserved_sites",
    ]

    triads = pairs.merge(targetscan[static_columns], on=["mirna_key", "ensg"], how="inner", validate="many_to_one")
    triads = triads.merge(apa[["cohort", "event", "ensg", "gene"]], on=["cohort", "ensg"], how="inner", validate="many_to_many")
    if triads.empty:
        raise ValueError("No current nominal-p APA-miRNA triads remain after static TargetScan mapping")
    missing_cohorts = {"TCGA", "CPTAC", "GTEx"} - set(triads["cohort"])
    if missing_cohorts:
        raise ValueError(f"Current triad bridge has no rows for cohorts: {sorted(missing_cohorts)}")
    triads = triads.rename(columns={
        "event": "apa_event_id", "gene": "host_gene_symbol", "mirna_id": "mirna_id_target_db",
    })
    triads["transcript_id"] = triads["apa_event_id"]
    output_columns = [
        "cohort", "apa_event_id", "transcript_id", "host_gene_symbol", "mirna_id_target_db", "seed_family",
        "n_targetscan_transcripts", "targetscan_total_conserved_sites", "targetscan_total_nonconserved_sites",
    ]
    output = root / "apa_mirna_rhythmic_connection" / "apa_mirna_gene_triads.tsv"
    output.parent.mkdir(parents=True, exist_ok=True)
    triads.loc[:, output_columns].to_csv(output, sep="\t", index=False)
    return output
