# PDAC_Rhythmicity_150

Independent reproduction of `PDAC_Rhythmicity` using a pathology-curated TCGA
cohort of **150 primary specimens**, replacing the original unfiltered 178.
The original repository and ChronoTherapy data remain separate.

The six publication notebooks retain Figure 1–6 and Supplementary Figure 1–17
entry points. Figure 1 benchmarks and external cell-line measurements are
independent of the TCGA selection. TCGA RNA, splicing, APA, miRNA, comparative
RBP analyses, and the Figure S16 patient reference must use the curated cohort.

## Cohort definition

- `config/tcga_pdac_150.tsv`: locked patient and specimen whitelist.
- `config/tcga_excluded_28.tsv`: 28 exclusions with reasons and source caveats.
- `COHORT_PROVENANCE.json`: source repository revision, reconstruction method,
  source citations, and manifest hashes.

All 178 original specimens have primary-tumor barcodes. This does not establish
PDAC histology. The 28 exclusions cover neuroendocrine tumors, non-tumor/atrophic
specimens, likely non-pancreatic origins, acinar carcinoma, IPMN, uncertain
histology/specimen identity, and prior treatment. The last category is an
eligibility concern rather than proof of non-PDAC histology. L1-A7W4 has
conflicting published descriptions; see its exclusion record. The whitelist is
reconstructed from published specimen exclusions, not an independent pathology
review or an independently downloaded TCGA Table S1 whitelist.

## Reproduction

Run inside the existing Docker Jupyter environment, whose project path is
`/home/wdeng3/workspace/Codespace/PDAC_Rhythmicity_150`. Its sibling
`ChronoTherapy/data` supplies original quantifications and static references.
Set `--source-data` to another compatible supplied dataset when needed.

```bash
# From the host, use the existing jptsvr container:
bash scripts/run_reproduction.sh check
bash scripts/run_reproduction.sh all --cores 2 --reuse-prepared

# Equivalently, inside the Docker environment, from the project root:
python scripts/reproduce_pdac150.py check
python scripts/reproduce_pdac150.py stage-inputs
python scripts/reproduce_pdac150.py rna --cores 2
python scripts/reproduce_pdac150.py enrichment
python scripts/reproduce_pdac150.py figures --figures 1 2 3 4 5 6
```

`--reuse-prepared` permits continuation from this cohort’s verified RNA or
enrichment products. Invalid or differently curated caches remain errors.

`check` and `--dry-run` inspect inputs without performing analysis. Missing
inputs are reported explicitly. `stage-inputs` links or copies input-only
quantifications and references; it does not import the original TCGA phases,
normalized matrices, rhythmicity results, or comparative statistics. Data
links are local execution state, excluded from Git. Generated products always
live in this repository. Supply the external CircadianMultiOmics inputs
through `CHRONO_CELLLINE_DATA_DIR` for an explicitly supplied coherent input
view. By default the runner builds the historical view from the sibling
CircadianMultiOmics archive.

The RNA stage starts from the supplied **pre-normalization count matrices**,
selects the 150 TCGA specimens, then recalculates TMM normalization, CHIRAL
phases, and harmonic regression. Both GEO and non-GEO input contracts are
regenerated for the publication notebooks. Figures 2/3/5 use GEO RNA products;
Figure 4 uses matching non-GEO TMM, phases and `regression_nongeo` fits,
including CXCL12. The starting harmonized gene universe is inherited from the
parent quantification export; original STAR
files are needed to reconsider that earliest gene-universe filter. The legacy
`regression_windowed` paths are compatibility aliases of the new GEO RNA
regression, giving Figure 5 the same primary curated RNA model. It retains the original expression
and event thresholds. Gene expression is versionless ENSG with symbols mapped
from the supplied annotation; saved gene amplitude is peak-to-trough on
log2 TMM-CPM, with BH q < 0.05 and amplitude > 0.1. The CHIRAL sampling-window
prior is distinct from a 12-hour oscillation: downstream fits remain 24-hour
harmonic models. Inferred phase is not measured collection time.

GO, Reactome, and KEGG enrichment are regenerated from the new gene calls.
The GO adapter explicitly preserves the original strict upper-tail convention
P(X > observed), including its display floor; this is documented legacy
behavior rather than a new statistical correction. KEGG requires the original
R helper’s packages and network/reference availability.

Splicing filters and fits are recalculated after the sample intersection.
APA and miRNA use the retained, freshly inferred phases. Figure 5 requires
freshly generated event/lag bridge products. Its APA host membership preserves
the parent’s union of rhythmic hosts, a conditional comparison pool rather
than the universe of all tested APA genes. Figure S16 uses the same 150-case
manifest, including specimens that the old morphology-code-only filter
incorrectly removed. Hash checks reject stale or externally linked generated
products and event fits from a previous RNA run.

Executed notebooks and run logs are saved under `data/logs/`; tables and
figures retain `data/publication/` and `data/figures/publication/` paths.
`data/logs/pdac150_reproduction/run_status.json` records success/failure by
stage for the latest invocation; `run_status_<run_id>.json` preserves each
invocation when running figures separately. A complete run is recorded only
after all requested stages succeed.

The original preparation proofs retain their raw manifest hashes. Verification
also recognizes the byte-identical manifest with only LF versus CRLF line
endings converted; it does not normalize content, whitespace, row order, or
product hashes.

## Inputs and execution limits

This fork inherits a code-only repository. Sequencing alignments, reference
resources, benchmark artwork/caches, coverage source bundles, and external
cell-line inputs are supplied separately. Original quantification outputs
permit a cohort refit without realigning reads. They do not establish a
complete FASTQ-to-figure provenance chain. BAM-dependent panels require
indexed BAMs or validated, portable BAM-derived source bundles. Figure 3 uses
the current EPB41 skipped-exon event 72967: its four illustrative specimens
are selected from the fresh TCGA150 fit by a fit-prioritized minimax rule and
are recorded in `EPB41_representatives.tsv`. The checksum-verified bundle lives
at `data/ref/coverage/fig03_epb41`; it contains the four selected specimen
IDs, per-base coverage, junction counts, QC, exon coordinates, alignment
diagnostics, and broad-filter junction audit (seven hash-verified tables),
plus project-owned `.bam.bai` sidecars. It is rechecked against the freshly
selected representatives before rendering, including phase and PSI agreement
and all 12 BAM/rMATS junction-count matches. The source reads are 48 nt; the
rMATS PSI reconstruction uses the event's effective inclusion/skipping
lengths of 98/49 nt, so the read length is not substituted into that ratio.
The coverage parser accepts the documented M/N CIGAR structure, preserving
the portable audit tables rather than importing any ChronoTherapy figure table
or fit cache at runtime. Alternatively, provide the four indexed BAMs through
`CHRONO_EPB41_BAM_DIR` (default discovery is `~/Downloads`). Staged portable
indexes are reused from `data/ref/coverage/fig03_epb41/indexes/`; indexes made
from directly supplied BAMs are written under the Figure 3 table directory at
`bam_indexes/`.

The old SLK bundle is optional historical input only, is staged only under
`data/ref/coverage/fig03_slk_historical/`, and is not used by the current
Figure 3. Figure S10D now uses the fresh TCGA150 SPIDR coverage example;
provide its checksum-validated portable bundle at
`data/ref/coverage/s10d_spidr` or matching indexed BAMs through
`CHRONO_SPIDR_BAM_DIR`. The old TMEM183A material is optional historical input
only and, when staged, is isolated at
`data/ref/coverage/s10d_tmem183a_historical/`. FB-A7DR and IB-AAUW appear
only in labeled legacy illustrations and remain excluded from every 150-case
statistical analysis.

See `data/README.md`, `config/input_requirements.json`, and the setup cells for
input contracts. The retained `pipeline/` is the original upstream sequencing
workflow; this fork does not change or submit its server jobs. Python and R
package lists under `envs/` document requirements, not a validated lockfile.
`envs/runtime_snapshot_20261116.json` records the observed package versions and
container image ID. Local RNA validation used native arm64 R to avoid x86
emulation overhead; its runtime is recorded separately, with independent
multi-gene `lm` checks against the vectorized fits.
The local Python figure validation also has a native ARM environment with
the same recorded scientific package versions to avoid CPU emulation.
The figure assembler also requires Poppler (`poppler-utils` in the Docker image).
The local `.venv` inherits installed scientific packages and isolates PDF
assembly dependencies listed in `envs/requirements_pdf.txt`.
Figure 1 preparation creates a separate vector overview with the TCGA count
changed to 150; the original artwork remains intact. To prepare this asset
before a manual notebook run, use `python scripts/prepare_pdac150_artwork.py`.

Figure 6 defaults to the user-requested **labeled historical reproduction**.
Its frozen summaries are paired with matching archived RNA calls and matrices;
they are never mixed with current corrected RNA. Every historical PNG/PDF has
a visible footer disclosing the known duplicate-ZT-column issue. These outputs
use `fig06_cellline_biocycle_validation_historical`; S16 still uses TCGA150.
The runner stages this read-only input view automatically. The corrected-current
option remains available separately:

```bash
python scripts/prepare_pdac150_cellline.py \
  --cmo-data ../CircadianMultiOmics/data \
  --out-dir data/pdac150_preparation/cellline_corrected
export CHRONO_CELLLINE_SUMMARY_DIR="$PWD/data/pdac150_preparation/cellline_corrected"
python scripts/reproduce_pdac150.py figures --figures 6 --cellline-mode corrected
```

This recalculates the three summary tables from corrected current RNA calls
and separately dated AS/APA event snapshots; it does not jointly refit those
experimental assays. The harmonic companion remains a separate method.
Use `--cellline-mode historical` for the default archived result set. All
historical inputs are recorded and hash-verified; source CMO files are unchanged.

## Validation

```bash
python -m unittest discover -s tests -v
Rscript tests/test_prepare_pdac150_rna.R
python scripts/reproduce_pdac150.py check
python scripts/verify_pdac150_reproduction.py --write-report
```

The checks cover cohort membership, excluded specimens, duplicate patients,
stale generated products, and selected-sample event eligibility. Passing
software checks does not establish biological robustness. Review clock-gene
fits, sample overlap, phase distributions, and the regenerated tables before
interpreting differences from the 178-sample analysis.
The final verifier checks current versus executed notebook code, all six
execution records, preparation hashes, and every declared PNG/PDF export.
Local validation completed all six notebooks and 206 declared PDF/PNG pairs,
with 20 software checks and independent RNA regression tests passing. The
integrated record is `data/logs/pdac150_reproduction/publication_validation.json`;
the notebooks were validated in separate recorded invocations.

This is a local independent Git repository. `upstream` points to the original
publication repository for provenance; no new GitHub repository is created or
published by this setup.
