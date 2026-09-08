from pathlib import Path

from mtase_motif.result_schema import (
    METHYLATION_SUPPORT_DETAIL_COLS,
    MOTIF_LOCI_COLS,
    RESULT_COLS,
    SUMMARY_RESULT_DERIVED_COLS,
    copy_summary_evidence_fields,
    derive_motif_semantics,
    write_methylation_support_table,
    write_motif_loci_table,
    write_results_table,
    write_tsv,
)


def test_public_result_schema_is_intentionally_compact() -> None:
    assert RESULT_COLS == [
        "candidate_id",
        "contig",
        "start_1based",
        "end_1based",
        "strand",
        "locus_group_id",
        "candidate_type_hint",
        "candidate_evidence_score",
        "candidate_sources",
        "assignment_state",
        "motif_iupac",
        "motif_class",
        "methylation",
        "mod_position",
        "methylation_source",
        "mod_position_source",
        "methylation_support_state",
        "motif_confidence_level",
        "assignment_method",
        "reference_id",
        "reference_pident_pct",
        "reference_qcov_pct",
        "reference_tcov_pct",
        "qc_status",
        "warnings",
    ]


def test_derive_motif_semantics_returns_shared_fields() -> None:
    fields = derive_motif_semantics("GATC", "m6A")

    assert fields["mod_position"] == "2"
    assert fields["mod_position_source"] == "motif_unique_base"
    assert fields["motif_class"] == "palindromic"
    assert fields["motif_canonical_iupac"] == "GATC"
    assert fields["motif_reverse_complement_iupac"] == "GATC"


def test_derive_motif_semantics_prefers_rebase_raw_position() -> None:
    fields = derive_motif_semantics("CCWGG", "m5C", methylation_raw="2(5)")

    assert fields["mod_position"] == "2"
    assert fields["mod_position_source"] == "rebase_raw"


def test_missing_experimental_position_stays_unknown() -> None:
    fields = derive_motif_semantics(
        "GATC", "m6A", methylation_raw="2(6)",
        methylation_source="named_enzyme_fallback",
        mod_position_source="known_motif_input_unknown",
    )
    assert fields["mod_position"] == ""
    assert fields["mod_position_source"] == "known_motif_input_unknown"


def test_derive_motif_semantics_uses_named_dcm_position_fallback() -> None:
    fields = derive_motif_semantics(
        "CCWGG",
        "m5C",
        methylation_source="named_enzyme_fallback",
    )

    assert fields["mod_position"] == "2"
    assert fields["mod_position_source"] == "named_enzyme_fallback"


def test_copy_summary_evidence_fields_uses_shared_schema_and_legacy_aliases() -> None:
    motif = {
        "methylation_support_state": "supported",
        "methylation_support_methylated": "4",
        "methylation_support_unmethylated": "1",
        "methylation_support_total": "5",
        "motif_architecture_agreement": "consistent",
    }
    candidate = {"locus_group_id": "ctg1:cand1"}

    fields = copy_summary_evidence_fields(motif, candidate)

    assert set(SUMMARY_RESULT_DERIVED_COLS).issubset(fields)
    assert fields["methylation_support_methylated_instances"] == "4"
    assert fields["methylation_support_unmethylated_instances"] == "1"
    assert fields["methylation_support_covered_instances"] == "5"
    assert fields["motif_architecture_agreement"] == "consistent"
    assert fields["locus_group_id"] == "ctg1:cand1"


def test_write_tsv_fills_missing_columns(tmp_path: Path) -> None:
    out = tmp_path / "rows.tsv"

    write_tsv(out, ["a", "b", "c"], [{"a": "1", "c": "3"}])

    assert out.read_text().splitlines() == ["a\tb\tc", "1\t\t3"]


def test_write_results_table_exposes_compact_methylation_schema(tmp_path: Path) -> None:
    candidates = tmp_path / "candidates.tsv"
    calls = tmp_path / "calls.tsv"
    results = tmp_path / "results.tsv"
    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\ttype_hint\tconfidence\t"
        "candidate_sources\tlocus_group_id\n"
        "cand1\tctg\t10\t100\t+\ttype_II_or_orphan_like\t0.9\tpfam;rebase\tctg:cand1\n"
    )
    calls.write_text(
        "candidate_id\tmotif_iupac\tmotif_canonical_iupac\tmotif_class\tmethylation\t"
        "mod_position\tmod_position_source\tassignment_state\tconfidence\tmethod\thit_id\t"
        "hit_pident\thit_qcov\thit_tcov\tmethylation_raw\tmethylation_source\t"
        "methylation_conflict\tmethylation_support_state\tmotif_architecture_agreement\t"
        "degraded_features\n"
        "cand1\tCCWGG\tCCWGG\tpalindromic\tm5C\t2\trebase_raw\tlinked\thigh\t"
        "rebase_homology\tM.EcoRII\t99\t100\t100\t2(5)\trebase_withref_exact\t\t"
        "not_provided\tconsistent\t\n"
    )

    rows = write_results_table(
        candidates_tsv=candidates,
        motif_calls_tsv=calls,
        out_tsv=results,
    )

    assert results.read_text().splitlines()[0].split("\t") == RESULT_COLS
    assert rows[0]["methylation"] == "m5C"
    assert rows[0]["mod_position"] == "2"
    assert rows[0]["candidate_evidence_score"] == "0.9"
    assert rows[0]["candidate_type_hint"] == "type_II_or_orphan_like"
    assert rows[0]["methylation_support_state"] == "not_provided"


def test_write_methylation_support_table_keeps_measurements_out_of_main_table(
    tmp_path: Path,
) -> None:
    calls = tmp_path / "calls.tsv"
    details = tmp_path / "details" / "methylation_support.tsv"
    calls.write_text(
        "candidate_id\tmotif_iupac\tmethylation_support_state\t"
        "methylation_support_methylated_instances\t"
        "methylation_support_unmethylated_instances\t"
        "methylation_support_covered_instances\t"
        "methylation_support_fraction\tconfidence_before_methylation\t"
        "methylation_confidence_update\n"
        "cand1\tGATC\tsupported\t9\t1\t10\t0.9\tmedium\tupgraded\n"
    )

    rows = write_methylation_support_table(
        motif_calls_tsv=calls,
        out_tsv=details,
    )

    assert details.read_text().splitlines()[0].split("\t") == (
        METHYLATION_SUPPORT_DETAIL_COLS
    )
    assert rows[0]["methylated_instances"] == "9"
    assert rows[0]["methylated_fraction"] == "0.9"
    assert rows[0]["motif_confidence_before_support"] == "medium"


def test_write_motif_loci_table_exposes_only_terminal_summary(tmp_path: Path) -> None:
    internal = tmp_path / "work" / "summary.tsv"
    public = tmp_path / "details" / "motif_loci.tsv"
    internal.parent.mkdir(parents=True)
    internal.write_text(
        "candidate_id\tpredicted_motif\tnum_sites\tdensity_per_mb\twarnings\t"
        "internal_debug_field\n"
        "cand1\tGATC\t12\t4.500\tstrand_imbalance\tdebug\n"
    )

    rows = write_motif_loci_table(
        loci_summary_tsv=internal,
        out_tsv=public,
    )

    assert public.read_text().splitlines()[0].split("\t") == MOTIF_LOCI_COLS
    assert rows[0]["scan_state"] == "completed"
    assert rows[0]["motif_site_count"] == "12"
    assert rows[0]["warnings"] == "strand_imbalance"
