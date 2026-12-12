# Changelog

## 0.5.0 - 2026-12-05

- **Default change:** `--known-motifs` now selects `motif-aware`. Specify
  `--known-motif-policy evidence-weighted` to retain v0.4.0 scoring.
- Report each selected characterized reference's competition rank and bitscore
  gap within its protein. The closer-reference warning uses strictly higher
  bitscores among eligible, informative targets with different motif labels.
- Add `--known-motif-max-depth` for motif-aware linking. Omit it for the
  full retrieved pool. The run manifest records the chosen depth.
- Report the complete primary candidate set, its size and display truncation.
  Mark each displayed tied maximum ambiguous. The link detail table has
  44 columns. The main results schema is still v2.

## 0.4.0 - 2026-09-21

Version 0.4.0 expands MTase discovery, adds an optional motif-aware linking
policy and makes motif-first chemical and positional evidence more explicit.
The default remains `evidence-weighted`, and the main `results.tsv` retains
the 25-column `mtase-motif-results-v2` schema.

### Candidate discovery and gene prediction

- Added the Eco57I methylase profile (`PF07669`) to Pfam candidate discovery,
  retaining the existing independent domain e-value cutoff of `1e-5`. A family
  hit admits a candidate; it does not by itself assign the Eco57I recognition
  motif, modification class or a complete restriction-modification system.
- Kept stronger REBASE discovery support when a candidate also has a weaker
  HMM hit. The discovery score remains a heuristic, not a calibrated probability,
  and is not used to rank links in the motif-aware policy.
- Added `run --genetic-code` for explicit Prodigal translation-table selection,
  retaining table 11 by default. The manifest records the applied table, or
  `null` when supplied proteins skip gene prediction.

### Known-motif linking and reference metadata

- Added `--known-motif-policy motif-aware`: complete motif-string matches in
  either orientation, fixed alignment gates (e-value <=1e-5, identity >=30%,
  query and reference coverage >=50%), explicit reference metadata checks and
  numerical best-hit ranking. Exact ties between candidates remain ambiguous.
  Type III context and candidate architecture remain annotations. Under this
  policy, `linked/high` denotes a unique qualifying winner, not a calibrated
  probability; `link_score` is blank.
- Prevented high-confidence motif-first links from explicit chemical,
  modified-position or reference-source conflicts. Missing metadata stays
  unknown and does not count as confirmation.
- Preserved reverse-complement input rows as distinct source events. Only
  identical oriented motif, chemistry, position and source records collapse.
  Supplied positions must be chemically compatible with their displayed base.
- Preserved absent experimental positions as unknown through reconciliation
  and output derivation; sequence-first position inference remains available.
  Distinct events linked to the same candidate remain in the detail table,
  with a warning instead of silently replacing the first primary event.
- Retained chemistry, modified positions, provenance and source conflicts in
  characterized REBASE maps. Avoided transferring this metadata between
  different motifs or orientations merely because the enzyme name matches.

### Outputs, packaging and upgrade notes

- Added policy, reference chemistry, position, provenance, compatibility and
  orientation columns to `details/known_motif_links.tsv`, and recorded the
  selected policy in `run_manifest.json`. Consumers of the detail table should
  use column names; the main 25-column table is unchanged.
- Existing databases need a fresh `mtase-motif db fetch pfam` to include
  `PF07669`, and `mtase-motif db fetch rebase` to populate the new reference
  metadata, followed by `mtase-motif db index`. Legacy REBASE maps remain
  readable, with absent metadata treated as unknown.
- Added `CITATION.cff` and regression coverage for both linking policies,
  source conflicts, reference aliases, containment offsets, opposite modified
  strands, missing metadata, Eco57I discovery and genetic-code selection.
- Added the three-panel workflow diagram to the README and bundled its PNG,
  SVG and panel guide in the source distribution. Aligned the documentation
  with candidate discovery, linking-policy rules and final confidence updates.
- Excluded manuscript, output and temporary directories from release inputs
  and linting, and limited default test collection to the package's `tests/`.

## 0.3.0 - 2026-08-09

Version 0.3.0 adds an optional motif-first reverse-linking workflow for cases
where experimental motifs are known but their enzymes are not. Ordinary
sequence-first runs and the 25-column `mtase-motif-results-v2` main table are
unchanged.

### Known-motif reverse linking

- Added `mtase-motif run --known-motifs <TSV>` with a required `motif_iupac`
  column and optional motif ID, methylation class, modified-base position, and
  source metadata. The parser accepts documented caller-compatibility aliases
  and rejects duplicate IDs, unrecognized methylation values, and invalid
  modified-base positions with row-specific errors.
- Added orientation-aware comparison of observed motifs with characterized
  REBASE motifs, distinguishing exact, IUPAC-compatible, substring, and
  one-position-difference relationships.
- Added ranked evidence that combines protein identity and coverage, MTase
  candidate strength, methylation-class compatibility, Type III M-subunit
  support, and independently detected R-M neighborhood evidence within 5 kb.
- Added conservative reconciliation: only a unique high-confidence reverse
  link may replace a sequence-first primary assignment; medium or ambiguous
  links remain hints, and one-position motif differences cannot become high
  confidence.
- Added candidate reservation so a strong exact link for one known motif is
  penalized when considered as a mismatch-only explanation for another.

### REBASE data and indexing

- Expanded the REBASE provider with separate characterized MTase, Type III M,
  and Type III R protein datasets and role-specific MMseqs2 or BLAST indexes.
- Kept the expanded datasets out of routine whole-proteome searches, so the
  default sequence-first workflow retains its previous search scope.
- Improved parsing of expanded REBASE protein headers and excluded restriction
  subunits from the compact MTase search set.
- Added actionable validation when an older database cache lacks the expanded
  resources required by `--known-motifs`.

### Outputs, tests, and documentation

- Added optional `details/known_motif_links.tsv`, with complete ranked
  motif-to-enzyme evidence, link states, alignment statistics, Type III M/R
  support, and machine-readable warnings.
- Recorded known-motif input provenance, feature parameters, and the optional
  detail output in `run_manifest.json`; added cross-output validation of motif
  IDs, ranks, and candidate IDs.
- Added AP1 and *E. coli* regression fixtures covering unique exact links,
  Type III R-neighborhood support, mismatch-only candidates, and ambiguous
  near-tied enzymes.
- Added a dedicated workflow guide, complete output-column documentation, and
  ready-to-run AP1 and *E. coli* example TSV files to the source distribution.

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
