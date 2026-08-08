# Motif-first reverse linking

Use this optional workflow when one or more methylation motifs have already
been observed but their MTase genes are unknown. The usual sequence-first
candidate discovery and motif assignment stages still run. Motif-first reverse
linking then evaluates the observed motifs against those genome candidates; it
does not search the motif sequence directly against the genome.

## Database preparation

The workflow requires the expanded REBASE characterized MTase, Type III M, and
Type III R resources introduced in mtase-motif 0.3.0. Refresh an older database
cache before the first motif-first run:

```bash
mtase-motif db fetch rebase
mtase-motif db index
mtase-motif db status
```

See [Database Setup](database_setup.md) for local-mirror filenames and layout.
Ordinary sequence-first runs do not search these expanded resources.

## Input

`--known-motifs` accepts a UTF-8, tab-delimited table with one observed motif
per row. The preferred headers below are exact, lower-case names;
`motif_iupac` is the only required column.

| Column | Required | Meaning |
| --- | --- | --- |
| `known_motif_id` | No | Unique input identifier; generated when omitted |
| `motif_iupac` | Yes | Observed recognition motif in valid IUPAC notation |
| `methylation` | No | Modification class: `m6A`, `m5C`, `m4C`, or a slash-separated combination; recognized text variants are normalized |
| `mod_position` | No | Plain 1-based integer for the modified base in the displayed motif |
| `source` | No | Free-text experimental provenance; defaults to `user_provided` |

Minimal valid input:

```tsv
motif_iupac
GATC
CCWGG
```

Complete input with optional metadata:

```tsv
known_motif_id	motif_iupac	methylation	mod_position	source
motif_1	GATC	m6A	2	experiment
motif_2	CCWGG	m5C	2	experiment
```

Leave optional values as empty TSV cells when they are unknown. In particular,
`mod_position` accepts an integer such as `2`, not REBASE notation such as
`2(6)`; put the modification class in `methylation` separately. Do not use a
comma-separated CSV or put several motifs in one cell.

For compatibility with experimental callers, the parser also accepts
`observed_motif_iupac` or `motif` as an alias for `motif_iupac`, and `motif_id`
as an alias for `known_motif_id`. The preferred headers above are used in all
generated examples and should be used for new files.

Ready-to-run files are included for [AP1](../examples/ap1_known_motifs.tsv)
and [*E. coli*](../examples/ecoli_known_motifs.tsv). Reverse-complement
duplicates with the same modification metadata are collapsed. Invalid IUPAC
values, methylation values that cannot resolve to a supported class, duplicate
IDs, non-integer positions, and out-of-range modification positions stop the
run with a specific input error.

## Run

```bash
mtase-motif run \
  --genome genome.fna \
  --known-motifs known_motifs.tsv \
  --out results/genome-known \
  -j 4
```

Using `--proteins` still skips gene prediction, but it also removes the genome
coordinates needed for R-M neighborhood evidence. Prefer genome-only input
when a Type III system is plausible.

## Evidence path

For every observed motif, mtase-motif:

1. Discovers MTase candidates and performs the standard sequence-first
   assignment workflow.
2. Searches those candidates against characterized, motif-bearing REBASE
   MTases.
3. Compares the observed and reference motifs in both strand orientations.
   The recorded `motif_relation` distinguishes `exact`, `iupac_compatible`,
   `observed_contains_reference`, `reference_contains_observed`,
   `one_mismatch`, and `contained_one_mismatch` evidence.
4. Searches candidates separately against Type III M subunits.
5. Searches proteins within 5 kb of each candidate against Type III R
   subunits and records the closest independently supported partner.
6. Ranks links using protein identity and coverage, candidate strength,
   motif compatibility, methylation compatibility, Type III M evidence, and
   R-M neighborhood evidence.
7. Reserves a candidate with strong exact support for its best-known motif
   before ranking mismatch-only explanations for another motif.

The `link_score` is a 0–1 ranking heuristic, not a calibrated probability. A
one-position motif difference cannot become high confidence. A moderate Type
III M match needs independent R-neighborhood support to become a
high-confidence link; an exact, high-identity orphan MTase such as Dam does
not.

## Interpreting the result

The complete ranking is written to `details/known_motif_links.tsv`. It has one
or more rows per observed motif, up to five candidate rows by default. A motif
with no qualifying candidate has one `unresolved` row with a blank
`candidate_id`.

`link_state` describes the candidate's place in the motif-level decision:

- `linked`: the rank-1 candidate has unique high-confidence support.
- `candidate`: the rank-1 evidence is worth follow-up but is not definitive.
- `ambiguous`: the top two candidates are too close to choose.
- `alternative`: a lower-ranked candidate retained for audit.
- `unresolved`: no qualifying candidate was found.

`link_confidence` describes the evidence for that individual row and is
`high`, `medium`, `low`, or blank. State and confidence are deliberately
separate: for example, an `alternative` row can have strong individual
homology even though the motif-level choice remains ambiguous.

Only a unique `linked/high` result can become the primary assignment in
`results.tsv`. If it conflicts with the previous sequence-first call, the old
call is retained as an alternate and a warning is emitted. `candidate` and
`ambiguous` results remain hints and never overwrite the primary assignment.
See [Output Schema](output_schema.md) for every output column and null rule.
