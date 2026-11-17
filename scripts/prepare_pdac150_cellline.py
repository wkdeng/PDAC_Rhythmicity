#!/usr/bin/env python3
"""Build Figure 6 corrected-current cell-line summaries without changing CMO.

This is deliberately a small, read-only consumer of the external
CircadianMultiOmics ``data`` tree.  It reproduces the table calculations in
CellLines/26_cellline_1708_biocycle.ipynb, but writes only the three tables
used by PDAC150 Figure 6 and an input-hash provenance record to ``--out-dir``.

RNA calls come from the current BioCycle aggregate.  AS and APA remain the
separately dated BioCycle event snapshots supplied by CMO; this tool never
refits them or substitutes harmonic calls.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm, t


PVAL = 0.05
LINES = [
    "ASPC1_Dx", "PANC1_Dx", "MP2_Dx", "CAPAN1_Dx", "CAPAN1_Dexa",
    "CAPAN2_Dexa", "BXPC3_Dexa", "HS766T_Dexa", "PANC0327_Dexa",
    "PANC0813_Dexa", "PANC1005_Dexa",
]
EXPECTED_RETAINED = tuple(line for line in LINES if line != "CAPAN1_Dx")
CORE_CLOCK = {"ARNTL", "BMAL1", "CLOCK", "NPAS2", "CRY1", "CRY2", "PER1", "PER2", "PER3", "NR1D1", "NR1D2", "DBP", "TEF", "NFIL3"}
PANEL = {
    "ASPC1_Dx": dict(cell="AsPC-1", KRAS="mut(G12D)", TP53="mut", SMAD4="null", CDKN2A="del", src="COSMIC/CCLE"),
    "PANC1_Dx": dict(cell="PANC-1", KRAS="mut(G12D)", TP53="mut(R273H)", SMAD4="WT", CDKN2A="del", src="COSMIC/CCLE"),
    "MP2_Dx": dict(cell="MIA PaCa-2", KRAS="mut(G12C)", TP53="mut(R248W)", SMAD4="WT", CDKN2A="del", src="COSMIC/CCLE"),
    "CAPAN1_Dx": dict(cell="Capan-1", KRAS="mut(G12V)", TP53="mut", SMAD4="null", CDKN2A="loss", src="COSMIC/CCLE"),
    "CAPAN1_Dexa": dict(cell="Capan-1", KRAS="mut(G12V)", TP53="mut", SMAD4="null", CDKN2A="loss", src="COSMIC/CCLE"),
    "CAPAN2_Dexa": dict(cell="Capan-2", KRAS="mut(G12V)", TP53="WT", SMAD4="WT", CDKN2A="WT", src="COSMIC/CCLE"),
    "BXPC3_Dexa": dict(cell="BxPC-3", KRAS="WT", TP53="mut(Y220C)", SMAD4="null", CDKN2A="del", src="COSMIC/CCLE"),
    "HS766T_Dexa": dict(cell="Hs 766T", KRAS="mut(Q61H)", TP53="WT", SMAD4="null", CDKN2A="nd", src="Cellosaurus CVCL_0334"),
    "PANC0327_Dexa": dict(cell="Panc 03.27", KRAS="mut(G12V)", TP53="mut(splice)", SMAD4="nd", CDKN2A="nd", src="Cellosaurus CVCL_1635"),
    "PANC0813_Dexa": dict(cell="Panc 08.13", KRAS="nd", TP53="nd", SMAD4="nd", CDKN2A="nd", src="uncertain"),
    "PANC1005_Dexa": dict(cell="Panc 10.05", KRAS="mut(G12D)", TP53="mut(I255N)", SMAD4="WT", CDKN2A="nd", src="Cellosaurus CVCL_1639"),
}
MANUSCRIPT_AXES = [
    dict(axis="Core oscillator retained", cohort_result="Core clock genes remain phase organized in PDAC", readout="Core-clock BioCycle hits and rhythmic-gene polarization"),
    dict(axis="Downstream transcription rewired/polarized", cohort_result="Tumor rhythmic genes are reorganized into narrower temporal windows", readout="Rhythmic-gene axial R2 and per-line support"),
    dict(axis="Clock-coupling altered", cohort_result="Tumor rhythmic genes show reduced direct canonical clock connectivity versus normal", readout="Residual clock-TF enrichment; tumor-only cell lines cannot test weakening versus normal"),
    dict(axis="Rhythmic AS phase organized", cohort_result="Rhythmic skipped-exon events are phase organized in tumor", readout="SE axial R2 and AS-expression phase proximity"),
    dict(axis="Rhythmic APA coordinated with host timing", cohort_result="Tumor APA has larger amplitudes and coordinated APA-mRNA phase lags", readout="APA median amplitude and APA-mRNA lag concentration"),
    dict(axis="RBP/CLIP processing modules", cohort_result="RBP-linked APA modules reproduce across tumor cohorts better than SE modules", readout="Rhythmic RBP timing and CLIP-supported APA enrichment"),
]
PRODUCT_NAMES = (
    "perline_metric_matrix.tsv",
    "overall_alignment_to_cohort.tsv",
    "driver_panel_with_metrics.tsv",
)
PROVENANCE_NAME = "corrected_current_provenance.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def polarization(phases: np.ndarray, bootstrap: int = 1000, seed: int = 1) -> dict[str, float]:
    values = np.asarray(phases, dtype=float)
    values = values[np.isfinite(values)] % 24.0
    if len(values) < 3:
        return {"n": float(len(values)), "R2": np.nan, "p_unif": np.nan}
    theta = values * 2 * np.pi / 24.0
    observed = float(abs(np.mean(np.exp(2j * theta))))
    rng = np.random.default_rng(seed)
    null = rng.uniform(0.0, 24.0, size=(bootstrap, len(values)))
    null_r2 = abs(np.mean(np.exp(2j * null * 2 * np.pi / 24.0), axis=1))
    return {"n": float(len(values)), "R2": observed, "p_unif": float((null_r2 >= observed).mean())}


def bh_fdr(p_values: list[float]) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    order = np.argsort(values)
    result = np.empty(len(values))
    result[order] = np.minimum.accumulate((values[order] * len(values) / np.arange(1, len(values) + 1))[::-1])[::-1]
    return np.clip(result, 0, 1)


def series_label(line: str) -> str:
    cell = PANEL[line]["cell"]
    return f"{cell} [{line.replace('CAPAN1_', '')}]" if cell == "Capan-1" else cell


def source_paths(cmo_data: Path) -> dict[str, Path]:
    event_dir = cmo_data / "cellline_validation" / "biocycle_events"
    paths = {
        "rna_biocycle_aggregate_current": cmo_data / "biocycle_analysis" / "biocycle_all_results.csv",
        "as_biocycle_snapshot": event_dir / "biocycle_se_all.csv",
        "clock_coupling_static_reference": cmo_data / "cellline_validation" / "clock_coupled_genes.tsv",
        "rbp_catalog_static_reference": cmo_data / "ref" / "rbp_rna_processing_links" / "rbp_catalog.tsv",
        "clip_links_static_reference": cmo_data / "ref" / "rbp_rna_processing_links" / "clip_supported_rbp_target_links_consensus.tsv",
    }
    paths.update({f"apa_biocycle_snapshot_{line}": event_dir / f"biocycle_apa_{line}.csv" for line in LINES})
    return paths


def _is_within(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


def _safe_output_dir(cmo_data: Path, out_dir: Path) -> Path:
    """Resolve and reject destinations that could modify external CMO inputs."""
    cmo_root = cmo_data.resolve()
    if out_dir.exists() and (out_dir.is_symlink() or not out_dir.is_dir()):
        raise ValueError(f"Output directory must be a real directory, not a file or symlink: {out_dir}")
    resolved = out_dir.resolve()
    if _is_within(resolved, cmo_root):
        raise ValueError(f"Refusing to write corrected products inside CMO data: {resolved}")
    if any(resolved == path.resolve() for path in source_paths(cmo_root).values()):
        raise ValueError(f"Refusing to write over a CMO source input: {resolved}")
    return resolved


def _read_inputs(cmo_data: Path) -> tuple[dict[str, pd.DataFrame], list[dict[str, object]]]:
    paths = source_paths(cmo_data)
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing CMO Figure 6 input(s): " + ", ".join(missing))
    provenance = []
    for role, path in paths.items():
        stat = path.stat()
        provenance.append({"role": role, "path": str(path.relative_to(cmo_data)), "bytes": stat.st_size,
                           "modified_utc": datetime.fromtimestamp(stat.st_mtime, tz=timezone.utc).isoformat(),
                           "sha256": sha256(path)})
    data = {
        "rna": pd.read_csv(paths["rna_biocycle_aggregate_current"]),
        "se": pd.read_csv(paths["as_biocycle_snapshot"]),
        "clock": pd.read_csv(paths["clock_coupling_static_reference"], sep="\t"),
        "rbp": pd.read_csv(paths["rbp_catalog_static_reference"], sep="\t"),
        "clip": pd.read_csv(paths["clip_links_static_reference"], sep="\t"),
    }
    data["apa"] = {line: pd.read_csv(paths[f"apa_biocycle_snapshot_{line}"]) for line in LINES}
    return data, provenance


def _validate_inputs(data: dict[str, pd.DataFrame]) -> None:
    required = {
        "rna": {"gene", "cell_line", "P_VALUE", "LAG", "AMPLITUDE", "OFFSET"},
        "se": {"CELL_LINE", "LAG", "P_VALUE"},
        "clock": {"gene_name", "clock_coupled"},
        "rbp": {"gene_symbol", "clip_available"},
        "clip": {"rbp_symbol", "target_gene_symbol"},
    }
    for name, columns in required.items():
        absent = columns.difference(data[name].columns)
        if absent:
            raise ValueError(f"{name} input lacks columns: {sorted(absent)}")
    observed_lines = set(data["rna"]["cell_line"].dropna())
    missing_lines = set(LINES).difference(observed_lines)
    if missing_lines:
        raise ValueError(f"RNA aggregate lacks Figure 6 series: {sorted(missing_lines)}")
    for line, frame in data["apa"].items():
        absent = {"gene", "acrophase", "amplitude", "p_value"}.difference(frame.columns)
        if absent:
            raise ValueError(f"APA snapshot for {line} lacks columns: {sorted(absent)}")


def compute_tables(cmo_data: Path) -> tuple[dict[str, pd.DataFrame], dict[str, object]]:
    """Compute the three Figure 6 tables and a provenance payload, without writes."""
    data, provenance = _read_inputs(cmo_data)
    _validate_inputs(data)
    rna = data["rna"].rename(columns={"P_VALUE": "p_value", "Q_VALUE": "q_value", "LAG": "acrophase", "AMPLITUDE": "amplitude", "PERIOD": "period", "OFFSET": "mesor"}).copy()
    rna["gene"] = rna["gene"].astype(str)
    rna["is_rhythmic"] = rna["p_value"] < PVAL
    expr_all = {line: rna.loc[rna.cell_line.eq(line)].copy() for line in LINES}
    expr_sig = {line: frame.loc[frame.is_rhythmic].copy() for line, frame in expr_all.items()}
    se = data["se"].copy()
    se["rhythmic"] = se["P_VALUE"] < PVAL
    clock = data["clock"].copy()
    coupled = set(clock.loc[clock.clock_coupled.astype(bool), "gene_name"].astype(str))
    clock_universe = set(clock["gene_name"].astype(str))
    rbp_catalog = data["rbp"]
    rbps = set(rbp_catalog["gene_symbol"].dropna().astype(str))
    clip_targets = data["clip"].groupby("rbp_symbol")["target_gene_symbol"].apply(lambda values: set(values.dropna().astype(str)) - {""}).to_dict()
    clip_rbps = [rbp for rbp in clip_targets if rbp in set(rbp_catalog.loc[rbp_catalog.clip_available.astype(bool), "gene_symbol"].astype(str))]

    def clip_nrbp(hosts: set[str], universe: set[str]) -> int:
        p_values = []
        for rbp in clip_rbps:
            targets = clip_targets[rbp] & universe
            if len(targets) < 5:
                continue
            a = len(targets & hosts)
            c = len((universe - targets) & hosts)
            _, p_value = fisher_exact([[a, len(targets) - a], [c, len(universe - targets) - c]], alternative="greater")
            p_values.append(float(p_value))
        return int((bh_fdr(p_values) < PVAL).sum()) if p_values else 0

    rows = []
    for line in LINES:
        rhythmic = expr_sig[line]
        all_calls = expr_all[line]
        expression_pol = polarization(rhythmic["acrophase"].to_numpy())
        rhythmic_universe = set(rhythmic["gene"]) & clock_universe
        coupled_hits = len(rhythmic_universe & coupled)
        background = clock_universe - rhythmic_universe
        clock_or, clock_p = fisher_exact([[coupled_hits, len(rhythmic_universe) - coupled_hits],
                                           [len(background & coupled), len(background) - len(background & coupled)]], alternative="greater")
        se_phase = se.loc[se.CELL_LINE.eq(line) & se.rhythmic, "LAG"].to_numpy()
        se_pol = polarization(se_phase) if len(se_phase) >= 3 else {"R2": np.nan, "p_unif": np.nan}
        apa_all = data["apa"][line].copy()
        apa_all["is_rhythmic"] = apa_all.get("is_rhythmic", apa_all["p_value"] < PVAL).astype(bool)
        apa_rhythmic = apa_all.loc[apa_all.is_rhythmic]
        apa_amp = float(apa_rhythmic["amplitude"].median()) if len(apa_rhythmic) else np.nan
        joined = apa_rhythmic[["gene", "acrophase"]].rename(columns={"acrophase": "apa_acrophase"}).merge(
            rhythmic[["gene", "acrophase"]].rename(columns={"acrophase": "expr_acrophase"}), on="gene")
        if len(joined) >= 3:
            lags = ((joined.apa_acrophase - joined.expr_acrophase) % 24).to_numpy()
            lag_pol, median_lag = polarization(lags), float(np.median(lags))
        else:
            lag_pol, median_lag = {"R2": np.nan, "p_unif": np.nan}, np.nan
        rbp_phase = rhythmic.loc[rhythmic.gene.isin(rbps), "acrophase"].to_numpy()
        rbp_pol = polarization(rbp_phase) if len(rbp_phase) >= 3 else {"R2": np.nan, "p_unif": np.nan}
        core_hits = all_calls.loc[all_calls.gene.isin(CORE_CLOCK) & all_calls.p_value.lt(PVAL)]
        rows.append({"line": line, "cell": PANEL[line]["cell"], "n_rhythmic_genes": len(rhythmic),
                     "expr_R2": expression_pol["R2"], "expr_p": expression_pol["p_unif"],
                     "clockTF_OR": clock_or, "clockTF_p": clock_p, "SE_R2": se_pol["R2"], "SE_p": se_pol["p_unif"],
                     "APA_med_amp": apa_amp, "n_rhythmic_APA": len(apa_rhythmic), "APAlag_R2": lag_pol["R2"],
                     "APAlag_p": lag_pol["p_unif"], "APA_med_lag": median_lag,
                     "clipAPA_nRBP": clip_nrbp(set(apa_rhythmic.gene.astype(str)), set(apa_all.gene.astype(str))),
                     "RBP_R2": rbp_pol["R2"], "RBP_p": rbp_pol["p_unif"], "n_coreclock": len(core_hits)})
    all_metrics = pd.DataFrame(rows)
    all_metrics["series_label"] = all_metrics.line.map(series_label)
    effect_columns = ["expr_R2", "clockTF_OR", "SE_R2", "APA_med_amp", "APAlag_R2", "clipAPA_nRBP", "RBP_R2", "n_coreclock"]
    support = pd.DataFrame({"line": all_metrics.line, "ExprPol": all_metrics.expr_p.lt(PVAL),
                            "ClockTF": all_metrics.clockTF_OR.gt(1) & all_metrics.clockTF_p.lt(PVAL),
                            "SEPol": all_metrics.SE_p.lt(PVAL), "APAamp": all_metrics.APA_med_amp.gt(.05),
                            "APAlag": all_metrics.APAlag_p.lt(PVAL), "CLIP_APA": all_metrics.clipAPA_nRBP.ge(5),
                            "RBPpol": all_metrics.RBP_p.lt(PVAL), "CoreClk": all_metrics.n_coreclock.ge(2)}).set_index("line")
    rank = all_metrics.set_index("line")[["cell", "series_label"]].copy()
    rank["n_supported"] = support.sum(axis=1).astype(int)
    rank["effect_rankpct"] = all_metrics.set_index("line")[effect_columns].rank(pct=True).mean(axis=1).fillna(0)
    rank["composite"] = rank.n_supported + rank.effect_rankpct
    capan_keep = rank.loc[["CAPAN1_Dx", "CAPAN1_Dexa"]].sort_values(["composite", "n_supported", "effect_rankpct"], ascending=False, kind="stable").index[0]
    metrics = all_metrics.loc[all_metrics.line.ne("CAPAN1_Dx") if capan_keep == "CAPAN1_Dexa" else all_metrics.line.ne("CAPAN1_Dexa")].reset_index(drop=True)
    if tuple(metrics.line) != EXPECTED_RETAINED:
        raise ValueError(f"Corrected-current Capan-1 selection changed: retained={metrics.line.tolist()}, expected={list(EXPECTED_RETAINED)}")
    retained_support = support.loc[metrics.line]

    def meta_mean(values: pd.Series) -> dict[str, float]:
        values = pd.to_numeric(values, errors="coerce").dropna().to_numpy(float)
        if not len(values):
            return {"n": 0, "mean": np.nan, "lo": np.nan, "hi": np.nan}
        mean = float(values.mean())
        if len(values) < 2:
            return {"n": len(values), "mean": mean, "lo": np.nan, "hi": np.nan}
        half = float(t.ppf(.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values)))
        return {"n": len(values), "mean": mean, "lo": mean - half, "hi": mean + half}

    def stouffer(values: pd.Series, weights: pd.Series | None = None) -> float:
        valid = pd.to_numeric(values, errors="coerce").notna()
        p_values = pd.to_numeric(values[valid], errors="coerce").to_numpy(float)
        if not len(p_values):
            return np.nan
        z = norm.isf(np.clip(p_values, 1e-300, 1 - 1e-12))
        w = np.ones_like(z) if weights is None else np.sqrt(pd.to_numeric(weights[valid], errors="coerce").to_numpy(float))
        return float(norm.sf(np.sum(w * z) / np.sqrt(np.sum(w ** 2))))

    metric_specs = [("Rhythmic-gene polarization", "expr_R2", "expr_p", "n_rhythmic_genes"),
                    ("Clock-TF coupling (OR)", "clockTF_OR", "clockTF_p", "n_rhythmic_genes"),
                    ("Rhythmic-SE polarization", "SE_R2", "SE_p", None),
                    ("APA rhythmic amplitude", "APA_med_amp", None, None),
                    ("APA-mRNA lag concentration", "APAlag_R2", "APAlag_p", None),
                    ("RBP acrophase organization", "RBP_R2", "RBP_p", None),
                    ("CLIP-target APA enrichment (#RBP)", "clipAPA_nRBP", None, None),
                    ("Core-clock genes rhythmic (#)", "n_coreclock", None, None)]
    meta = []
    for claim, effect, p_col, weight_col in metric_specs:
        stat = meta_mean(metrics[effect])
        combined = stouffer(metrics[p_col], metrics[weight_col] if weight_col else None) if p_col else np.nan
        n_sig = int(metrics[p_col].lt(PVAL).sum()) if p_col else np.nan
        meta.append({"claim": claim, **stat, "n_sig": n_sig, "combined_p": combined})
    meta = pd.DataFrame(meta).set_index("claim")
    axis_specs = [("Core oscillator retained", ["CoreClk"], "all", ["Core-clock genes rhythmic (#)"], "Core-clock BioCycle support is line-dependent; oscillator structure is clearest in the best-aligned lines rather than broad across all lines."),
                  ("Downstream transcription rewired/polarized", ["ExprPol"], "all", ["Rhythmic-gene polarization"], "Cell lines test tumor rhythmic organization, not the normal-to-tumor gene-membership switch directly."),
                  ("Clock-coupling altered", ["ClockTF"], "all", ["Clock-TF coupling (OR)"], "Tumor-only time courses show residual clock-TF enrichment but cannot test weakening versus normal pancreas."),
                  ("Rhythmic AS phase organized", ["SEPol"], "all", ["Rhythmic-SE polarization"], "Assesses skipped-exon phase organization in cell lines; event coverage varies by line."),
                  ("Rhythmic APA coordinated with host timing", ["APAamp", "APAlag"], "any", ["APA rhythmic amplitude", "APA-mRNA lag concentration"], "Amplitude support is broad; APA-mRNA lag concentration is present in a subset of lines."),
                  ("RBP/CLIP processing modules", ["CLIP_APA", "RBPpol"], "any", ["CLIP-target APA enrichment (#RBP)", "RBP acrophase organization"], "CLIP enrichment is strongest for APA-linked targets; RBP acrophase coherence is line-dependent.")]
    axes = []
    for axis, columns, logic, claims, limitation in axis_specs:
        selected = retained_support[columns].all(axis=1) if logic == "all" else retained_support[columns].any(axis=1)
        hit = selected[selected].index.tolist()
        weak = selected[~selected].index.tolist()
        fraction = len(hit) / len(selected) if len(selected) else np.nan
        if fraction >= .70:
            alignment_call = "Strong alignment"
        elif fraction >= .40:
            alignment_call = "Moderate alignment"
        elif fraction > 0:
            alignment_call = "Partial alignment"
        else:
            alignment_call = "Weak/not assessable"
        if axis == "Clock-coupling altered":
            alignment_call = f"Context only ({len(hit)}/{len(selected)} show residual enrichment); no normal comparator"
        metric_bits = []
        for claim in claims:
            value = meta.loc[claim]
            metric_bits.append(f"{claim}: mean={value['mean']:.3g}, combined_p={value['combined_p']:.2g}" if pd.notna(value["combined_p"]) else f"{claim}: mean={value['mean']:.3g}")
        manuscript = next(item for item in MANUSCRIPT_AXES if item["axis"] == axis)
        axes.append({"axis": axis, "cohort_result": manuscript["cohort_result"], "cellline_readout": manuscript["readout"],
                     "support_lines": len(hit), "n_lines": len(selected), "support_fraction": fraction,
                     "alignment_call": alignment_call, "meta_summary": "; ".join(metric_bits),
                     "best_aligned_lines": ", ".join(metrics.set_index("line").loc[hit, "series_label"].tolist()[:5]),
                     "weakest_lines": ", ".join(metrics.set_index("line").loc[weak, "series_label"].tolist()[:5]), "limitation": limitation})
    overall = pd.DataFrame(axes)
    drivers = pd.DataFrame(PANEL).T.reset_index().rename(columns={"index": "line"}).merge(
        metrics[["line", "cell", "series_label", "expr_R2", "clockTF_OR", "SE_R2", "APA_med_amp", "n_rhythmic_genes", "APAlag_R2", "n_rhythmic_APA"]], on=["line", "cell"], how="inner")
    direct_counts = {line: int(expr_sig[line].shape[0]) for line in LINES}
    proof = {"schema_version": 1, "kind": "pdac150_figure6_corrected_current", "p_value_threshold": PVAL,
             "rna_method": "current_cmo_biocycle_aggregate", "as_apa_method": "separate_precomputed_biocycle_event_snapshots_not_refit",
             "direct_rna_rhythmic_gene_counts_all_11": direct_counts, "retained_line_keys": metrics.line.tolist(),
             "capan1_keep": capan_keep, "input_provenance": provenance}
    return {"perline_metric_matrix.tsv": metrics, "overall_alignment_to_cohort.tsv": overall,
            "driver_panel_with_metrics.tsv": drivers}, proof


def verify_outputs(cmo_data: Path, summary_dir: Path) -> dict[str, object]:
    """Verify immutable CMO inputs and the three corrected product hashes.

    The provenance record names only fixed product basenames and fixed CMO
    source roles; arbitrary paths, symlinks, traversal, and tampered tables
    are rejected before a notebook can use this optional override.
    """
    cmo_root = cmo_data.resolve()
    if not cmo_root.is_dir():
        raise FileNotFoundError(f"CMO data directory does not exist: {cmo_root}")
    if summary_dir.is_symlink() or not summary_dir.is_dir():
        raise ValueError(f"Summary directory must be a real directory: {summary_dir}")
    directory = summary_dir.resolve()
    if _is_within(directory, cmo_root):
        raise ValueError(f"Refusing a corrected summary directory inside CMO data: {directory}")
    provenance_path = directory / PROVENANCE_NAME
    if provenance_path.is_symlink() or not provenance_path.is_file():
        raise ValueError(f"Missing or unsafe corrected-summary provenance: {provenance_path}")
    try:
        proof = json.loads(provenance_path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"Unreadable corrected-summary provenance: {provenance_path}") from exc
    if proof.get("kind") != "pdac150_figure6_corrected_current":
        raise ValueError("Incorrect corrected-summary provenance kind")
    expected_sources = source_paths(cmo_root)
    observed_sources = proof.get("input_provenance")
    if not isinstance(observed_sources, list):
        raise ValueError("Corrected-summary provenance lacks an input list")
    by_role = {entry.get("role"): entry for entry in observed_sources if isinstance(entry, dict)}
    if set(by_role) != set(expected_sources) or len(by_role) != len(observed_sources):
        raise ValueError("Corrected-summary provenance has missing, duplicate, or unknown input roles")
    for role, path in expected_sources.items():
        if not path.is_file():
            raise FileNotFoundError(f"CMO input disappeared: {path}")
        record = by_role[role]
        if record.get("path") != str(path.relative_to(cmo_root)):
            raise ValueError(f"Unsafe or mismatched source path for {role}")
        if record.get("bytes") != path.stat().st_size or record.get("sha256") != sha256(path):
            raise ValueError(f"CMO source input changed since corrected-summary generation: {role}")
    products = proof.get("products")
    if not isinstance(products, dict) or set(products) != set(PRODUCT_NAMES):
        raise ValueError("Corrected-summary provenance has missing or unknown product hashes")
    for name in PRODUCT_NAMES:
        record = products[name]
        product = directory / name
        if not isinstance(record, dict) or set(record) != {"bytes", "sha256"}:
            raise ValueError(f"Invalid product-hash record for {name}")
        if product.is_symlink() or not product.is_file():
            raise ValueError(f"Missing or unsafe corrected-summary product: {product}")
        if record["bytes"] != product.stat().st_size or record["sha256"] != sha256(product):
            raise ValueError(f"Corrected-summary product was modified: {name}")
    return proof


def write_outputs(cmo_data: Path, out_dir: Path, tables: dict[str, pd.DataFrame], proof: dict[str, object]) -> dict[str, object]:
    directory = _safe_output_dir(cmo_data, out_dir)
    if set(tables) != set(PRODUCT_NAMES):
        raise ValueError(f"Expected exactly these products: {PRODUCT_NAMES}")
    directory.mkdir(parents=True, exist_ok=True)
    for name in PRODUCT_NAMES:
        target = directory / name
        if target.is_symlink():
            raise ValueError(f"Refusing to overwrite symlinked product: {target}")
        tables[name].to_csv(target, sep="\t", index=False)
    proof = dict(proof)
    proof["products"] = {name: {"bytes": (directory / name).stat().st_size, "sha256": sha256(directory / name)}
                         for name in PRODUCT_NAMES}
    provenance = directory / PROVENANCE_NAME
    if provenance.is_symlink():
        raise ValueError(f"Refusing to overwrite symlinked provenance: {provenance}")
    provenance.write_text(json.dumps(proof, indent=2, sort_keys=True) + "\n")
    return verify_outputs(cmo_data, directory)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cmo-data", type=Path, required=True, help="Read-only CircadianMultiOmics data directory")
    parser.add_argument("--out-dir", type=Path, required=True, help="PDAC150-owned corrected-summary destination")
    parser.add_argument("--check", action="store_true", help="Validate and compute in memory without writing")
    args = parser.parse_args()
    cmo_data = args.cmo_data.resolve()
    if not cmo_data.is_dir():
        raise FileNotFoundError(f"CMO data directory does not exist: {cmo_data}")
    tables, proof = compute_tables(cmo_data)
    if not args.check:
        write_outputs(cmo_data, args.out_dir, tables, proof)
    print(json.dumps({"check_only": args.check, "retained_lines": proof["retained_line_keys"],
                      "rna_counts": proof["direct_rna_rhythmic_gene_counts_all_11"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
