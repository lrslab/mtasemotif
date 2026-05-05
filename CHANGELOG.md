# Changelog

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
