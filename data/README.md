# PDAC150 data execution contract

Keep this directory real and separate from the original 178-sample data tree.
Use `python scripts/reproduce_pdac150.py stage-inputs` to supply only permitted
original quantifications and references. The RNA and enrichment stages rebuild
cohort-derived inputs; Figures 3–4 rebuild event products before Figure 5.
The 150-case preparation and product hashes are required by the notebooks.

Original data-distribution notes follow. References to supplied processed
TCGA fits describe the parent repository and are replaced by fresh preparation
in this fork. The user-authorized original SLK/TMEM183A coverage bundles are
labeled legacy illustrations, including any specimens outside the 150. The
current Figure S10D example is SPIDR and requires fresh TCGA150 BAM-derived
evidence.
Figure 6 uses the separately pinned, labeled historical cell-line input view;
its patient comparison remains TCGA150.

# PDAC_Rhythmicity data requirements

The committed data tree is a code-only scaffold: an empty checkout needs the
supplied inputs and preparation stages. Use the root README's staging commands;
do not replace this fork's whole data root with the old cohort tree. The separate
cell-line input view has its own documented override. Generated source tables,
figures and logs belong in `data/publication/`, `data/figures/publication/`, and
`data/logs/publication/`; they are not primary quantifications.

## Scaffold scope

Only the input/reference folders used by the six publication notebooks and their supporting pipelines/helpers are retained. Cohort-level input folders remain, but individual sample, event and historical run directories are supplied with the inputs or created at runtime. `data/publication/` retains the six figure-analysis folders (including locations for validated BAM source bundles); figures and logs retain only their `publication/` parent folders.

Unrelated drug-screening, methylation, exploratory-analysis, legacy figure/log, and per-sample placeholder folders have been removed. The file requirements below still apply; a shallow scaffold does not replace the nested paths in a supplied dataset. CircadianMultiOmics inputs remain external.

## What can be regenerated

The six notebooks are self-contained **from their stated processed-input boundary**. They do not run legacy notebooks. The included workflows can generate selected RNA-seq quantifications, rMATS and DaPars2 products, but they do not make the harmonized TCGA/GTEx/CPTAC matrices, CHIRAL phases, cohort regressions, ChIP-Atlas matrices, RBP/CLIP resources, or CircadianMultiOmics (CMO) results required by the figures. Maintain an input manifest with source URL/accession, download date, checksum, genome build, and any consent/access restrictions.

| Notebook | Required processed data root / principal inputs | Outputs it generates |
| --- | --- | --- |
| `01_figure1_chiral_benchmark.ipynb` | `data/benchmarking/`: `Testing_Tumor_Mouse_raw_counts.csv`, `Testing_Tumor_Mouse_sample_info.csv`, `mouse_liver/cr_spread_6mon.txt`, `Testing_Tumor_Cell_raw_counts.csv`, `Testing_Tumor_Cell_sample_info.csv`, `Testing_Tumor_PDO_raw_TPM.txt`, `Testing_Tumor_PDO_sample_info.csv`, `Training_Normal_WB_raw_TPM.txt`, `Training_Normal_WB_sample_info.csv`. Cached default also needs `1.6.3_chiral/chiral_1_6_3_predictions.csv`, `chiral_1_6_3_scored_predictions.csv`, and `point5_window_stress_test/point5_chiral_window_stress_test_predictions.csv`. | Figure 1/S1--S3 source tables and figures. Set `CHRONO_REFIT=true` only when the benchmark matrices are available. The original derivation of these benchmark files from `process.smk` is unverified. |
| `02_figure2_cohort_clock_organization.ipynb` | `Merged/GTEx_TCGA_GEO_merged_meta.csv`; `Merged/GTEx_TCGA_GEO_merged_TMM_unfiltered_expression.csv`; `Merged/regression/{all_genes,sig_genes}_regression_periodic_12h_{GTEx_Normal,TCGA-PAAD_Tumor,CPTAC-3_Tumor}.txt`; `gtex_chiral_sensitivity_supplement/{harmonic_regression_all_genes.tsv,rhythmic_genes.tsv,chiral_phase_estimates.tsv}`; `chip_background_sensitivity/{assessed_promoter_peak_counts.tsv,eligible_gene_membership.tsv}`; PPI/background tables required by the notebook. | Recomputed Figure 2/S4--S6 analyses and ChIP/PPI statistics. Saved CHIRAL phases and processed promoter/PPI inputs are authoritative upstream products. |
| `03_figure3_rhythmic_alternative_splicing.ipynb` | `Merged/GTEx_TCGA_GEO_merged_meta.csv`; `Merged/CHIRAL_dual_penalty_phi_12h_geo.csv`; `AS/{CPTAC,TCGA,GTEx}/all_samples.txt` and `post/{SE,A3SS,A5SS,MXE,RI}.MATS.JC.txt`; regression tables as above; `enrichment/full_term_{GO,Reactome,KEGG}_Regression_CHIRAL_12h[_plus_geo].txt`; `enrichment/chip_atlas_enrichment/peak_gene_matrix.txt`. Cached mode additionally uses `AS/{project}/rhythmic_results/{cohort}/{event_type}/all_results.csv`. | Figure 3/S7--S9. The notebook defaults to a full AS refit from rMATS JC inputs; set `CHRONO_RECOMPUTE_AS=false` to use supplied processed fits, as in the manuscript source-data package. Figure 3E needs four indexed genomic BAMs via `SLK_BAM_DIR`/`SLK_BAM_PATHS`, or the checksum-validated `Figure3E_SLK_bam_{coverage,junctions,qc,exons,samples}.tsv` plus provenance JSON generated from those BAMs. |
| `04_figure4_apa_mirna_coordination.ipynb` | `Merged/GTEx_TCGA_merged_TMM_unfiltered_expression.csv`, `Merged/GTEx_TCGA_merged_meta.csv`, and the three cohort `Merged/regression_nongeo/{all_genes,sig_genes}_...` files; `polyAPA/{TCGA,CPTAC,GTEx}/results/*/*_result_All_Prediction_Results.txt`; processed TCGA/CPTAC miRNA `.tsv` files; `miRNA/GTEx/raw/miRNA_TPM_matrix_PORTAL_2025_03_17.txt` and `rnacentral_mirbase.tsv`; target/annotation inputs used by the notebook. | Figure 4/S10--S13. APA and miRNA quantifications are accepted as processed inputs. S10D uses fresh SPIDR TCGA150 coverage: provide matching indexed BAMs through `CHRONO_SPIDR_BAM_DIR` and GENCODE v49 for direct extraction, or the real-BAM-derived hash-validated portable bundle at `data/ref/coverage/s10d_spidr`. BAMs may be controlled-access and are not copied. |
| `05_figure5_rbp_processing.ipynb` | `Merged/regression_windowed/all_genes_regression_periodic_{TCGA-PAAD_Tumor,CPTAC-3_Tumor,GTEx_Normal}.txt`; `polyAPA/comparison/apa_expression_phase_lag_{tcga,cptac}_vs_gtex.tsv` plus `apa_host_gene_set_membership_*`; filtered/rhythmic SE data under `AS/{TCGA,CPTAC}`; `Merged/Group_TPM_*.csv`; APA variable-event tables; `Ref/hg38_extracted_3UTR.bed`, `Ref/Reactome_anno_HS.txt`; `apa_mirna_rhythmic_connection/apa_mirna_gene_triads.tsv`; `rbp_rna_processing_links/clip_supported_rbp_target_links_consensus.tsv`. | Figure 5/S14--S15. Raw CLIP rebuilding additionally requires `Ref/clip_rbp/POSTAR3_human_hg38.txt.gz` and compatible external CLIP annotations. The reviewed CLIP snapshot is the default and is a historical processed resource, not evidence of a fresh POSTAR3 rebuild. |
| `06_figure6_cellline_validation.ipynb` | Local `data/kronos/figure6_soft_examples/figure6_soft_reporters.tsv` (or `CHRONO_KRONOS_PATH`); `data/Merged/Group_TPM_TCGA-PAAD_Tumor.csv`; `data/reference/TCGA/clinical.tsv`; `data/reference/gencode_gene_coordinates.tsv`; and the default pinned `data/ref/cellline_historical/` view (or an explicitly supplied coherent CMO tree through `CHRONO_CELLLINE_DATA_DIR`): `cellline_validation/1708_comprehensive_biocycle/{perline_metric_matrix.tsv,overall_alignment_to_cohort.tsv,driver_panel_with_metrics.tsv}`, `cellline_validation/1708_comprehensive/perline_metric_matrix.tsv`, `biocycle_analysis/biocycle_all_results.csv`, `cellline_validation/biocycle_events/biocycle_se_all.csv`, `biocycle_apa_<line>.csv` for 10 retained lines, `ref/rbp_rna_processing_links/rbp_catalog.tsv`, and `biocycle_analysis/inputs/input_{HS766T_Dexa,PANC1_Dx,PANC1005_Dexa}.txt`. | Figure 6/S16--S17. The input-only view is staged from the external CMO release and its matching archive, using `config/cellline_historical_inputs.json`; historical exports visibly disclose the duplicate-ZT issue. The soft-condition Kronos reporter table is a separate experimental input; the documented BXPC3 PER2 identity uncertainty remains. Hs 766T and Panc 10.05 heatmaps retain ZT0–24 before per-gene scaling; Figure 6E alone is transposed for display. |

### Additional exact inputs and full notebook guides

The table summarizes principal inputs; consult the setup cells and companion guides for complete file lists and optional modes:
[Figure 1](../notebook_publication/README.md), [Figure 2](../notebook_publication/02_figure2_cohort_clock_organization.ipynb), [Figure 3](../notebook_publication/03_figure3_rhythmic_alternative_splicing.ipynb), [Figure 4](../notebook_publication/04_figure4_apa_mirna_coordination.ipynb), [Figure 5](../notebook_publication/05_figure5_rbp_processing.ipynb), and [Figure 6](../notebook_publication/06_figure6_cellline_validation.ipynb).

Figure 2 also needs `Merged/CHIRAL_dual_penalty_phi_12h_geo.csv`, `Merged/regression_periodic_12h_geo.txt`, `Ref/genes.bed`, `reference/gencode_gene_coordinates.tsv`, the CPTAC normal all-gene regression table (`Merged/regression/all_genes_regression_periodic_12h_CPTAC-3_Normal.txt`), `ppi_panel_l_background_comparison/background_symbols.tsv`, and `enrichment/ppi_enrichment/clock_gene_ppi_partners.txt`. Figure 4 uses the non-GEO phase table `Merged/CHIRAL_dual_penalty_phi_12h.csv`, consistently with its non-GEO expression matrix.

EcoTyper recovery additionally needs the supplied carcinoma model tree under `scripts/ecotyper/EcoTyper/Carcinoma/` and reference assets under `scripts/ecotyper/utils/` (including mapping tables, protein-coding gene lists and signature matrices). These non-code files are intentionally absent. Follow its included upstream README for the applicable model/resources; do not treat the code-only directory as a complete EcoTyper installation.

## Upstream quantification workflows

`pipeline/Snakefile` starts from paired FASTQs named `<sample>_1.fastq` and `<sample>_2.fastq` in the configured `raw_dir` (default scaffold: `data/GEO_Batch1/raw`). It requires a Kallisto transcript index, STAR index, GENCODE basic GTF, hg38 3'UTR BED, chromosome-size file, and a container providing FastQC, MultiQC, Kallisto, STAR, samtools, featureCounts, rMATS, DaPars/DaPars2 and BEDTools. It writes QC, alignments/quantification, rMATS and DaPars products beneath the selected cohort data tree.

`pipeline/Snakefile_rmats.smk` starts from existing `*.bam` files in configured `bam_dir` (default scaffold: `data/GTEx/bam`) and needs indexed, compatible GRCh38 alignments plus the GTF, 3'UTR BED, chromosome-size file and DaPars2 chromosome list. It produces bedGraphs, rMATS preparation/post outputs, and `data/polyAPA/<cohort>/result_by_chromosome/` followed by aggregated `data/polyAPA/<cohort>/results/<sample>/<sample>_result_All_Prediction_Results.txt`. Configure resources/container paths and run a dry run before cluster submission.

These workflows are useful for new compatible cohorts, but **do not establish a raw-to-figure provenance chain** for all publication input files. The checked configuration was designed around GEO/GTEx-style examples; TCGA, CPTAC, CMO and supplied coverage BAMs require their own access, sample-map and processing documentation.

## External assets and provenance caveats

- **Cohorts and access:** record TCGA/GDC, GTEx, CPTAC and GEO accessions/releases and consent terms. Do not redistribute controlled BAMs, GDC protected data, or third-party reference files without confirming redistribution rights.
- **References:** the pipeline configuration names GENCODE v43 for quantification, while Figure 2 promoter work and Figure 4 coverage use GENCODE v49 GRCh38. Preserve the reference version used for each supplied product; do not silently substitute versions. ChIP-Atlas peak assignments, BioGRID/PPI inputs, TargetScan-derived burdens, Reactome, POSTAR3/eCLIP and RNAcentral/miRBase mappings are independent external inputs.
- **Identifier conventions:** processed expression/regression inputs use versionless ENSG matching in several notebooks; RBP/miRNA and PPI resources also use symbols/transcript IDs. Supply original identifier mappings and the GTF/annotation release used to create them.
- **Embedded non-data evidence:** Figure 6 driver annotations and Figure 5 curated rules are embedded in notebook code; they are code-bound reference records, not files in `data/`. The Figure 3/4 source-cache fallback tables are derived evidence that must be supplied only if raw BAM reruns are unavailable.
- **Figure 2 preparation helpers:** `run_chip_background_sensitivity.py` and `run_ppi_panel_l_background_comparison.py` can create the processed promoter-assessed and PPI background products. They require source GENCODE, ChIP-Atlas and BioGRID records; their historical comparison route also requires legacy `method_A_presence` target inputs. Figure 2 rebuilds its current target sets from the supplied all-gene regression tables, so those historical helper target tests are not the authoritative figure calculation.
- **Omitted legacy material:** included helper scripts support preparation but are not figure renderers: `aggregate_dapars_chromosome_results.py`, `build_enst_to_gene_name.py`, CHIRAL scripts, KEGG/Reactome helpers, Figure 5 RBP helpers and `kronos_cosinor.py`. Historical builders/audits are intentionally absent. EcoTyper and DaPars2 source are included with their licenses, but their models, reference data, examples, outputs and nested repositories are omitted.

## Practical intake checklist

Before running a notebook, verify that every listed file exists, its sample IDs intersect the metadata/phases in the intended order, its reference build and identifier convention match the notebook, and its checksum is recorded. Start with the notebook-specific guide in `notebook_publication/`; it provides the authoritative thresholds, optional cache behavior and coverage fallback contract. Do not fill missing inputs with generated outputs, stale caches of unknown origin, or data from another genome/reference release.
