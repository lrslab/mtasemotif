# Workflow diagram

![mtase-motif: sequence-first discovery, optional motif-first linking, and reporting.](mtase_motif_summary.png)

[Editable vector artwork](mtase_motif_summary.svg).

The three panels summarize the 0.5.0 workflow. Protein tracks, the GATC motif
and candidate ranks are schematic; they do not show measured data or benchmark
results. M, S and R denote methylation, specificity and restriction components.

**a. Sequence-first discovery and motif assignment.** Prodigal predicts
proteins from the genome, or `--proteins` supplies a protein FASTA. `--genome`
is required in both cases. Candidate discovery combines qualifying HMMER
matches to curated Pfam/optional TIGRFAMs profiles with whole-proteome REBASE
homology; either source can admit a candidate. Candidate searches and available
family, cluster or Type I specificity evidence then support motif transfer.
Genomic neighborhood evidence requires coordinates, which are unavailable for
supplied proteins in the current interface. A primary motif is reported as
`linked`; only hint or related-candidate evidence is `ambiguous`; no assignment
is `unresolved`.
These states are reported separately from confidence.

**b. Optional motif-first linking.** `--known-motifs` supplies experimentally
observed motifs, with optional chemistry, position and source metadata. The
sequence-first workflow still runs, and reverse linking ranks its candidates
against characterized REBASE MTases. Under the `evidence-weighted`
policy, Type III M/R context contributes to the score. Under the default `motif-aware` policy,
complete motif matches pass fixed alignment and reference-metadata gates,
then rank by alignment strength; Type III context remains annotation. Only a
unique `linked/high` result may update the primary call. Other qualifying links
remain detail or hint evidence. Missing experimental positions stay unknown.
See the [policy guide](../known_motif_linking.md#choosing-a-policy) for the
thresholds, tie rules and interpretation of `high`.

**c. Reporting and optional support.** Methylation-support counts can adjust
the final confidence after linking under either policy. Candidate-specific
rescue of an unresolved call requires explicit `--methylation-rescue-unresolved`;
generic motif counts do not establish enzyme specificity. `results.tsv` has one
row and 25 columns per candidate, with separate evidence tables and a
reproducibility manifest. `--list-loci` enables FIMO scanning, motif counts,
density and QC outputs. See the [output schema](../output_schema.md) for the
distinction between motif-level links and final candidate assignments.

The source distribution includes this guide, the PNG and the editable SVG.
The top-level README uses release-pinned HTTPS image URLs so its package
description can display the diagram on PyPI. When preparing a new version,
update those URLs to the matching Git tag; the assets become available there
when that tag is pushed. Local source readers can open this guide and its
relative image link offline.
