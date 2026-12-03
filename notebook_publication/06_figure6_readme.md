# Corrected Figure 6 and supplementary figures

| Assembly | PDF | PNG |
| --- | --- | --- |
| Figure 6 | [PDF](../data/figures/publication/fig06_cellline_biocycle_validation/Figure6_assembled_cellline_validation.pdf) | [PNG](../data/figures/publication/fig06_cellline_biocycle_validation/Figure6_assembled_cellline_validation.png) |
| Figure S16 | [PDF](../data/figures/publication/fig06_cellline_biocycle_validation/FigureS16_assembled_validation_details.pdf) | [PNG](../data/figures/publication/fig06_cellline_biocycle_validation/FigureS16_assembled_validation_details.png) |
| Figure S17 | [PDF](../data/figures/publication/fig06_cellline_biocycle_validation/FigureS17_assembled_cellline_comparisons.pdf) | [PNG](../data/figures/publication/fig06_cellline_biocycle_validation/FigureS17_assembled_cellline_comparisons.png) |

[Replacement legends and result annotations](figure6_legends.md)

## What changed

The November 2026 GMCF-1708 BioCycle RNA rerun uses positional column selection. Each expression column enters the fit once, including distinct observations at the same ZT. The downstream analysis uses the corrected calls at nominal *p* < 0.05, verifies their membership and counts against the prepared summaries, and checks for copied columns at the same ZT. The separately prepared BioCycle skipped-exon and APA event results are reused. The earlier harmonic comparison was removed from S16C because it came from historical inputs. S16C reports support among evaluable lines after the correction.

Figure 6C shows BxPC-3 BMAL1 only. The trace labeled BxPC-3 PER2 in `BXPC3 SOFT AND STIFF.xlsx`, Sheet1 B2:B242, matches all 241 stored signal values in the differently labeled trace in `PANC0813.xlsx`, Sheet1 K2:K242. Sample identity remains unresolved. The notebook excludes the shared trace from fits and plots and records the exclusion in its reporter QC tables when the candidate is supplied.

## Regenerate the assemblies

Supply the corrected CircadianMultiOmics data directory with these paths relative to `CHRONO_CELLLINE_DATA_DIR`.

- `biocycle_analysis/biocycle_all_results.csv` and the matching `biocycle_analysis/inputs/input_<series>.txt` matrices.
- `cellline_validation/biocycle_events/biocycle_se_all.csv` and the `biocycle_apa_<series>.csv` tables.
- `cellline_validation/clock_coupled_genes.tsv` and `ref/rbp_rna_processing_links/{rbp_catalog,clip_supported_rbp_target_links_consensus}.tsv`.

Put `figure6_soft_reporters.tsv` and its companion `source_manifest.json` in `data/kronos/figure6_soft_examples/`, or set `CHRONO_KRONOS_PATH` to the reporter TSV. For S16A, supply `data/Merged/Group_TPM_TCGA-PAAD_Tumor.csv`, `data/reference/TCGA/clinical.tsv`, and `data/reference/gencode_gene_coordinates.tsv`. Supply the locked cohort and exclusion manifests at `config/tcga_pdac_150.tsv` and `config/tcga_excluded_28.tsv`. The cohort manifest uses the `patient_id` and `sample_id` columns. The exclusion cross-check uses only `patient_id`. A larger processed TPM matrix is accepted if it contains all 150 curated specimen columns.

From the repository root, set the data path and prepare the corrected summary before starting the Python 3 notebook.

```bash
export CHRONO_PROJECT_ROOT="$PWD"
export CHRONO_CELLLINE_DATA_DIR=/path/to/CircadianMultiOmics/data
python scripts/prepare_pdac150_cellline.py \
  --cmo-data "$CHRONO_CELLLINE_DATA_DIR" \
  --out-dir data/pdac150_preparation/cellline_corrected
```

Run [the Figure 6 notebook](06_figure6_cellline_validation.ipynb) from top to bottom. It writes plots to `data/figures/publication/fig06_cellline_biocycle_validation/` and source tables, validation reports, and input hashes to `data/publication/fig06_cellline_biocycle_validation/`.
