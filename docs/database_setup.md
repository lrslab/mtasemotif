# Database Setup

`mtase-motif` ships the database management code, but it does not ship the
downloaded Pfam, TIGRFAMs, or REBASE payloads inside the package. Build the
runtime database after installation and keep it in a local cache directory.

## Quick Start

```bash
mtase-motif db init
mtase-motif db fetch pfam
mtase-motif db fetch rebase
mtase-motif db index
mtase-motif db status
```

Default DB directory: `~/.cache/mtase-motif/db`

The default online REBASE fetch uses the compact, motif-labeled Gold Standards
protein set and the `withref` catalogue. The latter supplies exact raw
methylation annotations such as `2(6)`, normalized to m6A. This keeps first-time
setup and whole-proteome searches fast while providing both motif and
methylation-type metadata. The fetch also attempts to download three separate
expanded datasets for `--known-motifs`: characterized Type I-IV proteins,
Type III M subunits, and Type III R subunits. They receive separate indexes and
are not searched during an ordinary sequence-first run.

Database caches fetched before mtase-motif 0.3.0 do not contain these expanded
resources. Refresh REBASE and rebuild the indexes before using
`--known-motifs`:

```bash
mtase-motif db fetch rebase
mtase-motif db index
mtase-motif db status
```

An ordinary run can continue to use an older compact database. A motif-first
run stops with an actionable error if any required expanded resource or search
index is missing. To use a larger REBASE protein collection, download the
desired `*_Protein.txt` files separately and import their directory with
`--source` as described below.

When upgrading a 0.3.x cache to 0.4.0, re-fetch REBASE and rebuild the indexes
to populate the characterized-reference chemistry, modified-position and
provenance fields. Existing expanded maps remain readable, but absent metadata
stays unknown. Re-fetch Pfam as well to add `PF07669`; upgrading the Python
package alone does not update either cached dataset.

## Offline Or Local Mirror Setup

Use `--source` when you already have local copies of the database payloads:

```bash
mtase-motif db fetch pfam --source /path/to/Pfam-A.hmm.gz
mtase-motif db fetch rebase --source /path/to/rebase_emboss_dir
```

Offline REBASE note: `db fetch rebase --source ...` only stages the normalized
REBASE tables. You still need `rebase_proteins.faa` or one or more REBASE
`*_Protein.txt` protein dumps in the source directory before `mtase-motif db
index` can build the REBASE protein search index. Include `withref.txt`,
`withref`, `link_withref`, or the matching numbered `withref.<release>` file to
retain exact methylation types. Without it motif transfer still works, but
`mtase-motif doctor` reports reduced methylation metadata coverage.

To enable motif-first reverse linking from a local mirror, also place these
REBASE files in the source directory before fetch/index:

- `protein_mini_reg_seqs.txt`
- `All_Type_III_M_subunit_genes_Protein.txt`
- `All_Type_III_R_subunit_genes_Protein.txt`

They are normalized under `rebase/<version>/expanded/` as
`characterized_mtases.faa`, `type_iii_m.faa`, and `type_iii_r.faa`, with
role-specific MMseqs2 or BLAST indexes. The characterized set supplies
motif-bearing reference MTases, while the M and R sets provide independent
Type III role and neighborhood evidence; they are not interchangeable.

Optional TIGRFAMs import is local-source-only and always requires `--source`.
The conda environment supplies HMMER, but it does not download the TIGRFAMs
model library. Point `--source` at a TIGRFAMs HMM file or a directory
containing one of:

- `TIGRFAMs.hmm`
- `TIGRFAMs.hmm.gz`
- `TIGRFAMs_15.0_HMM.LIB`
- `TIGRFAMs_15.0_HMM.LIB.gz`
- another `*.HMM.LIB` or `*.HMM.LIB.gz`

```bash
mtase-motif db fetch tigrfams --source /path/to/TIGRFAMs_15.0_HMM.LIB.gz
```

The default Pfam subset includes `PF07669` (Eco57I restriction-modification
methylase) alongside the existing DNA MTase catalytic models. A qualifying
Eco57I domain can admit a candidate using the same domain e-value threshold;
the domain alone does not assign a motif, modification class or complete RM
system.

Here, "Eco57I detection" means an HMMER protein-domain match to the Pfam
`PF07669` family, using the existing independent domain e-value cutoff of
`1e-5`. The family name does not establish that the candidate is the
experimentally characterized Eco57I enzyme or recognizes `CTGAAG`. For an
isolated `PF07669` hit, the candidate's `methylation_hint` remains `unknown`;
motif and modification assignments require additional evidence. See the
[NCBI family description](https://www.ncbi.nlm.nih.gov/Structure/cdd/pfam07669).

To add this model to a database fetched with an older release, fetch the Pfam
subset again before rebuilding indexes:

```bash
mtase-motif db fetch pfam
mtase-motif db index
```

The subset also includes Type I context models:

- `PF02384` Type I/IC N-6 MTase core evidence
- `PF12161` HsdM support evidence
- `PF01420` Type I specificity/TRD neighborhood context
- `PF04313` Type I restriction subunit neighborhood context

Import TIGRFAMs when you want additional HsdM/S/R and Type III Mod/Res context.
If TIGRFAMs is not present, Pfam-only candidates are still found and can still
receive Type I-like hints when Pfam core/support or neighboring S/R evidence is
available.

After any fetch or import, rebuild indexes. TIGRFAMs indexing needs `hmmpress`,
and runs use `hmmsearch` when the TIGRFAMs subset is present:

```bash
mtase-motif db index
mtase-motif db status
```

## What Gets Stored Locally

- `manifest.json`: database schema/version metadata and the active provider registry
- `hmms/pfam/`: curated Pfam subset plus `hmmpress` outputs
- `hmms/tigrfams/`: optional TIGRFAM subset plus `hmmpress` outputs
- `rebase/<version>/`: normalized REBASE tables (including methylation provenance), protein FASTA, and local search indexes
- `rebase/<version>/expanded/`: optional characterized MTase and Type III M/R data used only by `--known-motifs`
- `manifests/`: per-provider source URLs, versions, licenses, artifact hashes, and index metadata used by `db status`
