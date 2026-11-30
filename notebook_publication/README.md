# PDAC150 publication notebooks

The six entry points are forked from the sibling PDAC_Rhythmicity repository.
Run the preparation pipeline in the root README first. Figures 2–6 validate
fresh PDAC150 RNA products; Figure 5 also requires fresh event bridge products.
The 178-case numerical results and 163-case clinical-code selection are not
acceptance targets for this fork. The original notes below describe inherited
figure layout and external input contracts, not a completed 150-case run.

# Publication notebooks

The inherited code-only baseline was checked against ChronoTherapy commit
`ec0ff4f` on 9 October 2026. This fork adds the TCGA150 manifest, fresh fitting,
cohort/provenance helpers and coherent figure inputs; its source intentionally
differs from that baseline. Committed notebook outputs are omitted. Executed
copies, generated data and figures belong to this fork's ignored `data/` tree.
Figure 6 defaults to the user-selected labeled historical input bundle, while
its S16 patient comparison uses the same TCGA150 manifest as Figures 2–5.

Use each notebook's setup cells and embedded method descriptions for its input paths, parameters, and execution boundary. Figure 6E and S16J restrict expression to ZT0–24 before per-gene scaling; Figure 6E alone transposes the display. Figure 6A–C read the supplied soft-condition reporter table at `data/kronos/figure6_soft_examples/figure6_soft_reporters.tsv` by default, with `CHRONO_KRONOS_PATH` available as an override.

For Figure 4 and S10–S13, open [the Figure 4 notebook](04_figure4_apa_mirna_coordination.ipynb). S10D uses the fresh TCGA150 SPIDR APA example (`ENST00000297423.9|NA|chr8|+`): the notebook refits from raw DaPars inputs, selects its current representatives, and then validates real indexed BAM coverage or a checksum-validated portable source bundle. Supply the bundle at `data/ref/coverage/s10d_spidr` or matching BAMs via `CHRONO_SPIDR_BAM_DIR`; the old TMEM183A material is optional historical input only at `data/ref/coverage/s10d_tmem183a_historical/`.

For Figure 3 and S7–S9, open [the Figure 3 notebook](03_figure3_rhythmic_alternative_splicing.ipynb). This fork requires the fresh AS refit; `CHRONO_RECOMPUTE_AS=false` is rejected. Figure 3D/E use EPB41 event 72967 and recompute its selection and harmonic fit from TCGA150 raw JC counts. The four coverage specimens are selected jointly from the freshly refitted 150-case cohort by a fit-prioritized minimax rule and recorded in `EPB41_representatives.tsv`; their seven-table portable source bundle is checksum-verified against the freshly selected IDs, phases, PSI, event coordinates, full per-base coverage range, and all 12 junction counts before drawing. The BAM parser uses the documented alternating M/N CIGAR rule, with the broad-filter UTC audit retaining the two rejected insertion-containing reads. The observed reads are 48 nt, while the rMATS-compatible PSI reconstruction retains the event's 98/49 effective inclusion/skipping lengths. Supply the portable bundle at `data/ref/coverage/fig03_epb41` or the matching BAMs through `CHRONO_EPB41_BAM_DIR` (the notebook defaults to `~/Downloads`). Staged portable indexes are reused from `data/ref/coverage/fig03_epb41/indexes/`; indexes made from directly supplied BAMs are written under the Figure 3 table directory at `bam_indexes/`. The notebook is standalone for the cohort analysis and does not import ChronoTherapy figure tables, final fit caches, or runtime helpers. The old SLK material is optional historical input only and, if staged, resides at `data/ref/coverage/fig03_slk_historical/`; the Figure 4 TMEM183A legacy policy is unchanged.

For Figure 2 and S4–S6, open [the Figure 2 notebook](02_figure2_cohort_clock_organization.ipynb).

## Figure 1 and Supplementary Figures 1–3

Open `01_figure1_chiral_benchmark.ipynb` using the **R (`ir`) kernel** and run all cells.
The notebook contains the CHIRAL engine, expression preprocessing, scoring, benchmark
summaries, sampling-window diagnostics, and plotting code. It does not source another
notebook or project R script at runtime.

The default uses existing prediction caches and regenerates downstream analyses and
figures. Set `CHRONO_REFIT=true` before launching the kernel, or set `RUN_ANALYSIS <- TRUE`
in setup, to rerun the 1,500 primary fits and sampling-window perturbation fits from
processed count/TPM matrices. Full refitting is substantially more expensive than
regenerating figures from predictions.

### Environment and inputs

The intended environment is the project's Docker Jupyter environment. The setup cell
checks R packages. Core dependencies include dplyr, tidyr, purrr, tibble, readr, ggplot2,
patchwork, ragg, scales, edgeR, digest, jsonlite, foreach, and doParallel. IRkernel and
IRdisplay support notebook execution and inline PNGs. Package versions are recorded
in the executed notebook and `publication_session_info.txt`.

Paths are detected from the working directory or its parent. Set `CHRONO_PROJECT_ROOT`
for another repository location. `CHRONO_BENCHMARK_INPUT_DIR` can point to an alternate
benchmark input directory; `CHRONO_BENCHMARK_CACHE_DIR` can point to the legacy cache.
The notebook contains no personal macOS paths.

The complete Figure 1 assembly also requires the separately supplied A–C artwork at
`data/figures/publication/fig01_chiral_benchmark/figure1/Figure1A_C.pdf`, or a path set
with `CHRONO_FIGURE1_ABC_SOURCE`. Provide the current recreated artwork when regenerating
the figure. The embedded assembler uses Python with `pypdf`, `pdfplumber`, Pillow and
`reportlab`, plus Poppler's `pdftoppm` on `PATH`. Set `CHRONO_ASSEMBLY_PYTHON` to select
the Python interpreter.

Required processed inputs under `data/benchmarking/`:

| Cohort | Expression | Metadata |
|---|---|---|
| Mouse tumor | `Testing_Tumor_Mouse_raw_counts.csv` | `Testing_Tumor_Mouse_sample_info.csv` |
| Mouse liver CR-spread | `mouse_liver/cr_spread_6mon.txt` | Parsed from matrix columns |
| Human tumor cell lines | `Testing_Tumor_Cell_raw_counts.csv` | `Testing_Tumor_Cell_sample_info.csv` |
| Human tumor PDO | `Testing_Tumor_PDO_raw_TPM.txt` | `Testing_Tumor_PDO_sample_info.csv` |
| Human normal whole blood | `Training_Normal_WB_raw_TPM.txt` | `Training_Normal_WB_sample_info.csv` |

These are existing processed benchmark inputs. Their derivation from `process.smk`
outputs has not been established. The notebook reports gene-symbol coverage and hashes
the input files; it does not invent an upstream sequencing or genome-build provenance.
The expression and cache files are not embedded in the notebook. Supply them separately
when distributing the public repository.

Cached mode additionally requires these files under `data/benchmarking/1.6.3_chiral/`:

- `chiral_1_6_3_predictions.csv`
- `chiral_1_6_3_scored_predictions.csv` (saved global alignment parameters)
- `point5_window_stress_test/point5_chiral_window_stress_test_predictions.csv`

The saved alignment is retained in cached mode because rounding phases to CSV can
change which effectively tied global rotation is selected. Errors are recomputed from
the raw predictions, and the stored rotation's MedAE is checked against fresh optimization.
Refit mode computes alignment from its new predictions.

### Outputs

- Notebook: `notebook_publication/01_figure1_chiral_benchmark.ipynb`
- Source tables and recomputed benchmark summaries: `data/publication/fig01_chiral_benchmark/`
- Figures: `data/figures/publication/fig01_chiral_benchmark/`, with `figure1/`,
  `supplementary1/`, `supplementary2/`, and `supplementary3/` subfolders.

There are 48 PNG/PDF pairs: seven Figure 1 panels plus assembly; sixteen panels plus
assembly for each of S1 and S2; and five panels plus assembly for S3. S1 and S2 are
presented as whole figures without panel letters in either PNG or PDF. Their auxiliary
component files retain A–P only as filename identifiers and are not displayed separately.
The notebook displays 16 PNGs inline. Other PNGs omit panel labels; other PDFs include them. Export dimensions and minimum text
sizes are recorded in `publication_export_manifest.csv`. Global dimensions, fonts,
and the save helper are defined once in setup. Nominal sizes use 52.5 mm modules;
the R PDF device rounds page dimensions to whole PostScript points (less than
0.36 mm difference).

The Figure 1 D–J block uses two rows: D–G on the first; H–J on the second. H and I each occupy
52.5 × 69.825 mm, and J occupies 105 × 69.825 mm, with a 1:1:2
width ratio. The H–J row is 33% taller than one module by explicit request; D–G
remain 52.5 mm tall. The D–J block is nominally 210 × 122.325 mm. The complete A–J
assembly places the supplied A–C artwork above this block at matching width, trims
its trailing blank space and adds a 2 mm gap; its total height depends on the artwork.
Figure 1 titles are reduced by
1 pt (panel titles 8 pt, facet titles 7 pt), and annotations/subtitles are black
and 6 pt by explicit request. Panel J numbers have transparent backgrounds and
automatically use black or white text for contrast against each cell. Other text roles and supplementary fonts are unchanged.
S1 and S2 omit overall figure titles and subtitles.

### Source mapping

The legacy analysis is `1.6.3_benchmarking.ipynb`. Its cell ordinals 34, 35, and 36
(counting Markdown cells) contain the Figure 1, robustness, and rotation generators.
The publication notebook preserves Figure 1D–J; S1 is mouse tumor, S2 mouse liver,
and S3 the five-panel robustness figure. Existing notebooks, data, and figure exports
are preserved.

Publication layout and naming conventions are defined in the notebook sources.
