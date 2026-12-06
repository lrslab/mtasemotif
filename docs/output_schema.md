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
│   ├── known_motif_links.tsv     # only with --known-motifs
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
    I["--known-motifs input<br/>1 row per observed motif"]
    C["mtase_candidates.tsv<br/>1 row per candidate"]
    R["results.tsv<br/>1 row per candidate"]
    A["motif_assignments.tsv<br/>1 or more rows per candidate"]
    M["methylation_support.tsv<br/>optional · 1 row per candidate"]
    K["known_motif_links.tsv<br/>optional · ranked candidates per known motif"]
    L["motif_loci.tsv<br/>optional · 1 row per candidate"]
    C -->|"candidate_id · 1:1"| R
    C -->|"candidate_id · 1:N"| A
    C -.->|"candidate_id · 1:1"| M
    I -.->|"known_motif_id · 1:N"| K
    C -.->|"candidate_id · when linked"| K
    C -.->|"candidate_id · 1:1"| L
```

Every candidate appears exactly once in both `results.tsv` and
`details/mtase_candidates.tsv`. Every candidate has at least one assignment
row, including unresolved candidates. The optional methylation-support and
motif-locus tables contain one row per candidate when generated. The optional
known-motif table is organized by `known_motif_id`, can contain several rows
per observed motif, and leaves `candidate_id` blank when that motif is
unresolved.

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

`motif_iupac` stays blank for ambiguous candidates with only hint or
related-candidate evidence, and for unresolved candidates.
Possible motifs and alternate routes remain in
`details/motif_assignments.tsv`, preventing weak evidence from being presented
as a primary result.

`linked` means that a primary motif was selected; its confidence can still be
low, medium or high. This candidate-level `assignment_state` is distinct from
the observed-motif-level `link_state` in `details/known_motif_links.tsv`.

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
conservative `named_enzyme_fallback`. A uniquely linked motif-first input uses
`known_motif_input`. Position sources include `rebase_raw`,
`named_enzyme_fallback`, `motif_unique_base`, `methylation_support`,
`known_motif_input`, and `provided`.
`known_motif_input_unknown` explicitly records an absent experimental position:
the position remains blank, without sequence-only raw, named or unique-base
fallback. This marker does not alter position derivation for sequence-first calls.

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

Motif-first reconciliation uses `known_motif_reverse_link` when a unique
high-confidence link becomes the primary `assignment_method`, or
`known_motif_reverse_link_candidate` for a hint retained in the assignment
audit table.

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

### `details/known_motif_links.tsv`

Generated only when `--known-motifs` is supplied. Each observed motif has at
least one row. Successful searches can have several rows ranked by `rank`; an
unresolved motif has one row with a blank `candidate_id`.

This detail table contains 44 columns in 0.5.0 (39 in 0.4.0). Read fields
by header name. The main table retains its 25-column v2 schema.

| Column group | Columns |
| --- | --- |
| Observed motif | `known_motif_id`, `observed_motif_iupac`, `methylation`, `mod_position`, `source` |
| Ranked decision | `candidate_id`, `rank`, `link_state`, `link_confidence`, `link_score`, `link_policy` |
| Primary set | `primary_candidate_ids_json`, `primary_candidate_count`, `primary_set_truncated` |
| Reference depth | `reference_competition_rank`, `reference_bits_gap` |
| Characterized reference | `reference_id`, `reference_target_id`, `reference_motif_iupac`, `motif_relation`, `motif_mismatches`, `supporting_reference_count` |
| Reference modification | `reference_methylation`, `reference_mod_position`, `reference_methylation_source`, `reference_mod_position_source`, `reference_metadata_conflict`, `reference_metadata_match_state` |
| Event comparison | `methylation_compatibility`, `mod_position_compatibility`, `reference_orientation` |
| Reference alignment | `reference_evalue`, `reference_bits`, `reference_pident_pct`, `reference_qcov_pct`, `reference_tcov_pct` |
| Type III M evidence | `type_iii_m_reference_id`, `type_iii_m_pident_pct`, `type_iii_m_qcov_pct`, `type_iii_m_tcov_pct` |
| Type III R neighborhood | `rm_partner_id`, `rm_partner_distance_bp`, `rm_partner_reference_id` |
| QC | `warnings` |

`reference_id` is the biological REBASE enzyme identifier, while
`reference_target_id` is the exact protein record searched. `motif_relation`
is one of `exact`, `iupac_compatible`, `observed_contains_reference`,
`reference_contains_observed`, `one_mismatch`, or
`contained_one_mismatch`; `motif_mismatches` counts IUPAC-incompatible
positions. `supporting_reference_count` counts distinct motif-related reference
IDs and recognition families passing alignment filters; it is not a count of
chemically or positionally validated references.

`methylation_compatibility` compares the observed and selected reference classes:
`compatible`, `conflict`, or `unknown`. Candidate/sequence-first chemical
conflicts also appear in warnings and prevent high confidence under the
`evidence-weighted` policy. The `motif-aware` policy gates on explicit reference
metadata; inferred candidate hints do not override the selected reference.
`mod_position_compatibility` is `compatible`, `conflict`, `opposite_strand`,
`invalid`, or `unknown`. `reference_orientation` is `forward` or
`reverse_complement` relative to the displayed observation. Positions refer to
the displayed strand of each motif; reverse-complement recognition matching
does not equate opposite modified strands. Same-strand containment comparisons
account for the reference's offset in the observation. Unresolved rows with
no candidate leave these comparison fields blank.

Reference source conflicts are retained in `reference_metadata_conflict` and
prevent high confidence even when the conflicting value itself is blank.
`reference_metadata_match_state` preserves the database mapping state, including
when only a reverse-complement enzyme record was available and no positional
metadata could be transferred. Missing fields produce explicit unknown states
and `reference_methylation_not_compared` or `mod_position_not_compared` warnings.
These are compatibility checks, not independent experimental validation; copying
the observed input never counts as predicting its chemistry or position.

`link_policy` is `motif-aware` (default) or `evidence-weighted`.
For `evidence-weighted`, `link_score` is a 0–1 ranking heuristic and is not a
calibrated probability. For `motif-aware`, it is blank: complete motif matches
are ranked by bitscore, lower e-value, query coverage, target coverage and
identity, with exact ties retained. `linked/high` identifies a unique qualifying
winner under those rules, not a calibrated probability. Type III context and
candidate architecture are annotations for that decision. See the
[policy guide](known_motif_linking.md#choosing-a-policy) for eligibility thresholds.

The primary set is independent of display order. `primary_candidate_ids_json` stores the complete sorted
JSON array of maximum-tuple candidate IDs, `primary_candidate_count` its size,
and `primary_set_truncated` is `true` when the display omits a primary member.
These fields are repeated on motif-aware rows; unresolved rows carry `[]`, `0`
and `false`. They are blank for the evidence-weighted policy. Every displayed
tied maximum is `ambiguous`; lower-scoring rows are `alternative`. The five-row
display limit and ID ordering do not change the primary set. With a unique top
tuple, alternative rows also carry `high`; this label describes the ranking
situation and is not a candidate-specific probability.

The reference depth fields compare distinct characterized targets within the
same candidate. The best alignment tuple for each target is retained before
the policy's alignment gates are applied. Missing or all-N labels are excluded.
`reference_competition_rank` counts eligible targets with strictly higher
bitscores plus one. `reference_bits_gap` subtracts the selected bitscore from
the maximum eligible bitscore. Both fields are blank for unresolved rows and
for evidence-weighted selections without a corresponding eligible characterized
alignment at the selected score. `closer_reference_has_different_motif`
identifies a strictly higher-scoring eligible target with a different
orientation-normalized motif. Metadata conflicts can preclude selection of a
same-motif reference without triggering this warning. The optional motif-aware
depth cap applies before cross-protein ranking and the display cap.

The protein identity and coverage fields use 0–100 percentages.
`rm_partner_distance_bp` is the intergenic distance to the independently
detected Type III R candidate; it is blank when coordinates or a qualifying
partner are unavailable.

Controlled `link_state` values are `linked`, `candidate`, `ambiguous`,
`alternative`, and `unresolved`. `link_confidence` is `high`, `medium`, `low`,
or blank. For motif-aware links, all displayed candidates share the confidence label
of the top ranking. For evidence-weighted links, individual candidates have
their own confidence labels.

`linked/high` means a unique high-confidence enzyme attribution. `candidate`
is evidence worth following up but is not treated as a definitive enzyme.
`ambiguous` means near-tied weighted scores in the evidence-weighted policy or an exact
numerical tie between candidates in motif-aware mode. One-position motif
differences are capped at medium confidence in the evidence-weighted policy and excluded
by motif-aware mode.

`link_confidence` records the linking-stage evidence. Optional methylation
support is applied later under both policies and can change the final
`motif_confidence_level` without rewriting the link table. Its counts and
confidence update are reported in `details/methylation_support.tsv`. The default
policy also permits an architecture disagreement to lower final confidence;
an accepted motif-aware primary link records that disagreement as annotation.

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
  contribution counts. When `--known-motifs` is used, the manifest also
  records the known-motif input, enables `known_motif_reverse_linking`, records
  `known_motif_rm_window_bp`, `known_motif_policy` and `known_motif_max_depth`
  (JSON `null` for unrestricted depth), and lists the optional
  `details/known_motif_links.tsv` output. It intentionally excludes absolute
  input, database, executable, and output paths.
  `parameters.genetic_code` records the applied Prodigal translation table
  (default 11), or JSON `null` when `--proteins` skips gene prediction.
- `logs/run.jsonl` contains diagnostic events for the local run.

## Null and compatibility conventions

- Blank TSV cells mean unknown, not applicable, or unavailable according to
  the field definition; they do not imply zero.
- Percent fields use a 0–100 scale. Fractions use a 0–1 scale.
- Coordinates and motif modification positions are 1-based.
- Semicolon-delimited fields preserve deterministic ordering.
- Consumers should check `run_manifest.json.schema_version` before combining
  outputs from different schema generations.
