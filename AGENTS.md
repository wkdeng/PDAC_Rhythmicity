# PDAC_Rhythmicity_150

This is the independent 150-case reproduction of the sibling PDAC_Rhythmicity
publication repository. Preserve its six numbered notebook entry points and
the existing pipeline layout.

- The authoritative specimen whitelist is `config/tcga_pdac_150.tsv`.
  `config/tcga_excluded_28.tsv` records exclusions and uncertain cases.
- Never infer inclusion solely from PAAD project membership, sample type 01,
  or morphology codes. Figure S16 must use the same manifest as Figures 2–5.
- Normalize and infer TCGA phases after specimen selection. Do not import
  original TCGA TMM matrices, phase tables, regression results, event fits,
  comparative enrichments, or cohort-dependent figure/source caches.
  The user specifically authorized the original SLK/TMEM183A coverage examples
  as labeled legacy illustrations; their bundle loaders are the only exception.
- Original sequencing/event quantifications and static binding annotations
  may be supplied from another data root. Keep those sources unchanged.
- Run `scripts/reproduce_pdac150.py check` before execution. Default to the existing
  Docker Jupyter environment at `/home/wdeng3/workspace/Codespace/PDAC_Rhythmicity_150`.
  Native ARM validation is permitted when x86 emulation is a measured bottleneck;
  preserve methods, match scientific package versions, isolate the environment,
  and record the runtime and numerical checks as in `envs/runtime_snapshot_20261116.json`.
- New generated products must remain inside this repository's real `data/`
  tree. A symlink replacing the whole tree is prohibited.
- Preserve the original thresholds and engine parameters unless a change is
  explicitly justified. Report nominal event p values separately from BH q
  values; inferred phases are model estimates, not measured collection times.
- Run the cohort/provenance tests and validate notebook syntax after changes.
  Never call all results reproduced unless the complete runner succeeds or
  all six executions pass `scripts/verify_pdac150_reproduction.py` together.
- The user selected labeled historical Figure 6 results. Match frozen summaries
  to their archived RNA calls and matrices, visibly disclose the known duplicate-ZT
  issue, and keep S16 on TCGA150. Corrected current results remain opt-in and
  separate. AS/APA remain separately dated snapshots; never mix input versions.

The 150 is reconstructed from the existing 178 specimens and the published
28-case exclusion list. It is not an independent histopathology review or a
fresh download of the original TCGA whitelist. Treatment exclusions are
eligibility decisions, and L1-A7W4 has conflicting published descriptions.
