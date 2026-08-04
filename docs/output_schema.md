# Output schema

This document defines the stable public outputs for schema version
`mtase-motif-results-v2`. TSV files are UTF-8, tab-delimited, and always include
a header row.

## Output layout

```text
output/
├── results.tsv
├── run_manifest.json
├── details/
│   ├── mtase_candidates.tsv
│   ├── motif_assignments.tsv
│   ├── methylation_support.tsv   # only with --methylation-support
│   └── motif_loci.tsv            # only with --list-loci
├── artifacts/
│   └── <candidate_id>/
│       ├── motif/
│       ├── fimo/                 # only with --list-loci
│       └── qc/                   # only with --list-loci
├── logs/
└── work/                         # only retained with --keep-work
```

Use `results.tsv` for routine analysis. The tables under `details/` provide
audit evidence or optional measurements. Internal intermediates are removed
after a successful run unless `--keep-work` is supplied; their filenames and
columns are not part of the public schema.

## File relationships

```mermaid
flowchart LR
    C["mtase_candidates.tsv<br/>1 row per candidate"]
    R["results.tsv<br/>1 row per candidate"]
    A["motif_assignments.tsv<br/>1 or more rows per candidate"]
    M["methylation_support.tsv<br/>optional · 1 row per candidate"]
    L["motif_loci.tsv<br/>optional · 1 row per candidate"]
    C -->|"candidate_id · 1:1"| R
    C -->|"candidate_id · 1:N"| A
    C -.->|"candidate_id · 1:1"| M
    C -.->|"candidate_id · 1:1"| L
```

Every candidate appears exactly once in both `results.tsv` and
`details/mtase_candidates.tsv`. Every candidate has at least one assignment
row, including unresolved candidates. Optional tables also contain one row for
every candidate when generated.

## `results.tsv`

The main table contains 25 columns. It deliberately excludes raw metadata,
experimental counts, locus counts, and alternate assignments.

### Candidate identity and location

| Column | Meaning |
| --- | --- |
| `candidate_id` | Unique candidate/protein identifier and cross-table key |
| `contig` | Input genome sequence identifier |
| `start_1based` | Inclusive, 1-based genomic start |
| `end_1based` | Inclusive, 1-based genomic end |
| `strand` | `+`, `-`, or blank when external proteins lack genomic coordinates |
| `locus_group_id` | Stable locus grouping identifier |
| `candidate_type_hint` | MTase system/type hint; not a definitive classification |
| `candidate_evidence_score` | Candidate-discovery heuristic on a 0–1 scale; not a probability |
| `candidate_sources` | Semicolon-separated discovery evidence, such as `pfam;rebase` |

### Selected motif assignment

| Column | Meaning |
| --- | --- |
| `assignment_state` | `linked`, `ambiguous`, or `unresolved` |
| `motif_iupac` | Selected recognition motif in normalized IUPAC notation |
| `motif_class` | `palindromic`, `non_palindromic`, `bipartite`, or blank |

`motif_iupac` stays blank for ambiguous hint-only and unresolved candidates.
Possible motifs and alternate routes remain in
`details/motif_assignments.tsv`, preventing weak evidence from being presented
as a primary result.

### Methylation call and provenance

| Column | Meaning |
| --- | --- |
| `methylation` | Normalized modification class: `m6A`, `m5C`, `m4C`, a slash-separated combination, or blank |
| `mod_position` | 1-based modified-base position within `motif_iupac`; blank when not uniquely resolved |
| `methylation_source` | Source used for the normalized modification class |
| `mod_position_source` | Source used for the modified-base position |
| `methylation_support_state` | Experimental support state; `not_provided` when no support table was supplied |

Examples of `methylation_source` include `rebase_withref_exact`,
`rebase_emboss`, `rebase_cluster_labels`, `methylation_support`, and the
conservative `named_enzyme_fallback`. Position sources include `rebase_raw`,
`named_enzyme_fallback`, `motif_unique_base`, `methylation_support`, and
`provided`.

In REBASE notation, `2(6)` means position 2 carries m6A and `2(5)` means
position 2 carries m5C. The raw notation and any source conflicts are retained
in `details/motif_assignments.tsv`. A conflict also adds
`methylation_metadata_conflict` to the main-table warnings.

### Assignment evidence and QC

| Column | Meaning |
| --- | --- |
| `motif_confidence_level` | Categorical motif-assignment confidence: `high`, `medium`, `low`, or blank |
| `assignment_method` | Method that produced the selected assignment |
| `reference_id` | Primary REBASE or transfer reference identifier |
| `reference_pident_pct` | Protein identity to the primary reference, 0–100 percent |
| `reference_qcov_pct` | Query coverage, 0–100 percent |
| `reference_tcov_pct` | Target coverage, 0–100 percent |
| `qc_status` | `pass`, `warning`, `review`, or `unresolved` |
| `warnings` | Semicolon-separated machine-readable warnings |

`qc_status=pass` means that no automated warning was raised. It does not mean
that the motif has been experimentally validated.

## `details/mtase_candidates.tsv`

This one-row-per-candidate audit table records candidate-discovery evidence:

| Column group | Columns |
| --- | --- |
| Identity/location | `candidate_id`, `contig`, `start_1based`, `end_1based`, `strand`, `locus_group_id` |
| Domain/context | `domains`, `candidate_type_hint`, `methylation_hint`, `neighborhood_features` |
| Candidate decision | `candidate_evidence_score`, `rationale` |
| Discovery provenance | `candidate_sources`, `source_combo` |
| Candidate-stage REBASE hit | `best_rebase_hit`, `best_rebase_pident_pct`, `best_rebase_qcov_pct`, `best_rebase_tcov_pct` |

The score is derived from candidate evidence and is intended for ranking or
filtering, not probabilistic interpretation.

## `details/motif_assignments.tsv`

This one-to-many evidence table records primary, alternate, hint, and
unresolved assignment routes. `assignment_rank` orders routes within a
candidate, and `assignment_role` is `primary`, `alternate`, `hint`, or
`unresolved`.

| Column group | Columns |
| --- | --- |
| Identity/state | `candidate_id`, `assignment_state`, `assignment_role`, `assignment_rank` |
| Motif | `motif_iupac`, `motif_canonical_iupac`, `motif_reverse_complement_iupac`, `motif_class` |
| Modification | `methylation`, `mod_position`, `mod_position_source`, `methylation_raw`, `methylation_source`, `methylation_conflict`, `methylation_conflict_detail` |
| Assignment | `motif_confidence`, `assignment_method` |
| Reference alignment | `reference_id`, `reference_evalue`, `reference_bits`, `reference_pident_pct`, `reference_qcov_pct`, `reference_tcov_pct` |
| Transfer provenance | `source_candidate_id`, `transfer_source_id` |
| QC | `warnings` |

## Optional detail tables

### `details/methylation_support.tsv`

Generated only when `--methylation-support` is supplied. It contains:

`candidate_id`, `motif_iupac`, `methylation_support_state`,
`methylated_instances`, `unmethylated_instances`, `covered_instances`,
`methylated_fraction`, `motif_confidence_before_support`, and
`motif_confidence_update`.

Support states are `not_applicable`, `not_found`, `insufficient`, `supported`,
`mixed`, or `contradicted`. Missing evidence is not zero: measurement columns
stay blank when no matching observation exists. Numeric zero is written only
for an observed zero.

### `details/motif_loci.tsv`

Generated only with `--list-loci`. It contains:

`candidate_id`, `motif_iupac`, `scan_state`, `motif_site_count`,
`motif_sites_per_mb`, and `warnings`.

`motif_sites_per_mb` uses the total input genome length as the denominator.
`scan_state=completed` means that the optional locus stage completed for that
candidate. Resolved motifs are scanned; unresolved candidates have a blank
`motif_iupac`, zero counts, and a `no_motif` warning. Per-candidate FIMO and QC
files are stored under `artifacts/<candidate_id>/`.

## Other outputs

- `artifacts/<candidate_id>/motif/consensus.txt` and `pwm.meme` contain
  per-candidate motif artifacts. Unresolved candidates receive explicit empty
  placeholders so paths remain predictable.
- `run_manifest.json` records schema/software versions, input filenames,
  content hashes and sizes, database manifest hashes, parameters, tool
  versions, relative public output paths, summary counts, and database-source
  contribution counts. It intentionally excludes absolute input, database,
  executable, and output paths.
- `logs/run.jsonl` contains diagnostic events for the local run.

## Null and compatibility conventions

- Blank TSV cells mean unknown, not applicable, or unavailable according to
  the field definition; they do not imply zero.
- Percent fields use a 0–100 scale. Fractions use a 0–1 scale.
- Coordinates and motif modification positions are 1-based.
- Semicolon-delimited fields preserve deterministic ordering.
- Consumers should check `run_manifest.json.schema_version` before combining
  outputs from different schema generations.
