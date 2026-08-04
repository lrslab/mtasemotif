# Changelog

## 0.2.0 - 2026-08-02

Version 0.2.0 consolidates the project around one sequence-first workflow and a
stable v2 result schema. The public output layout changed, so scripts written
for 0.1.x must update their input paths and columns.

### Breaking output changes

- `results.tsv` is now the routine analysis table, replacing the old root-level
  `motif_calls.tsv` and `summary.tsv`. It contains exactly one row and 25
  analysis-ready columns per candidate.
- Candidate and assignment audits moved from `mtase_candidates.tsv` and
  `motif_assignment.tsv` at the output root to
  `details/mtase_candidates.tsv` and `details/motif_assignments.tsv`.
- Per-candidate files moved from `<candidate_id>/` to
  `artifacts/<candidate_id>/`. Experimental support counts and motif-locus
  statistics now live in optional detail tables rather than the main result.
- Successful runs remove the internal `work/` directory after validating the
  public outputs. Use `--keep-work` to retain intermediates for debugging.

### Workflow and inference

- Completed the genome-to-MTase-to-motif workflow with Prodigal/HMMER candidate
  discovery and MMseqs2 or BLAST+ searches against motif-labeled REBASE
  proteins.
- Added normalized methylation classes, REBASE-derived modified-base positions,
  explicit provenance and conflict fields, and null-safe experimental support
  states. Dam/GATC and Dcm/CCWGG annotations retain m6A/m5C when supported by
  REBASE metadata or the conservative named-enzyme fallback.
- Added optional methylation-support scoring and explicitly gated rescue of
  unresolved calls behind `--methylation-rescue-unresolved`.
- Improved motif normalization and homolog fallback, including REBASE cut-site
  annotations and explicit `unresolved` calls when evidence is insufficient.
- Fixed REBASE role filtering and percent-unit handling to reduce restriction
  enzyme false positives without losing HMM-supported MTases.

### Reliability and reproducibility

- Added FASTA validation, `mtase-motif doctor`, output consistency checks, and
  an end-to-end CLI regression test.
- Added the public `mtase-motif-results-v2` schema guide and release regressions
  for output columns, packaged files, and retired commands.
- Added `run_manifest.json` with schema/software versions, privacy-safe input
  hashes, database manifest hashes, parameters, tool versions, relative output
  paths, and summary counts.
- The default REBASE setup now combines the compact motif-labeled Gold
  Standards protein set with `withref` methylation metadata.

### Removed

- Removed Foldseek, mmCIF, template-panel, AFDB/3Di, structure-training, and
  internal benchmark/report paths from the public package and CLI.
- Removed the duplicate public `db_contribution.tsv`; aggregate database-source
  contribution counts remain in `run_manifest.json`.

### Packaging and compatibility

- Added complete release metadata, an MIT license, GitHub/PyPI release
  safeguards, and GitHub Release notes sourced from the matching changelog
  section.
- Raised the supported Python version to 3.10 or newer.

## 0.1.1 - 2026-05-05

- Expanded the curated Pfam subset with Type I MTase core, HsdM support,
  specificity, and restriction-context models.
- Tightened candidate classification so Type I HsdM/TIGR00497 and Type III
  context are retained while generic non-DNA TIGRFAM methyltransferases and
  Type IIG text do not produce false Type I hints.
- Preserved HMMER domtbl description text while keeping hmmscan and hmmsearch
  model identity fields distinct.
- Clarified local TIGRFAMs setup, accepted source filenames, and HMMER
  requirements in the CLI and docs.

## 0.1.0

- Initial public release.
