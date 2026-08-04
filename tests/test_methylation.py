import pytest

from mtase_motif.methylation import (
    methylation_labels,
    methylation_position,
    normalize_methylation,
)
from mtase_motif.methylation_support import (
    build_support_index,
    hammerhead_motifs_to_methylation_support,
    load_methylation_support,
    validation_fields,
    validate_motif_support,
)
from mtase_motif.util import MtaseMotifError


def test_normalize_methylation_uses_parenthesized_base_class() -> None:
    assert methylation_labels("5(6)") == {"m6A"}
    assert normalize_methylation("5(6)") == "m6A"
    assert methylation_labels("2(5)") == {"m5C"}
    assert normalize_methylation("2(5)") == "m5C"
    assert normalize_methylation("?(6)") == "m6A"


def test_normalize_methylation_preserves_canonical_multi_class_labels() -> None:
    assert methylation_labels("m6A/m4C") == {"m6A", "m4C"}
    assert normalize_methylation("m6A/m4C") == "m6A/m4C"


def test_methylation_position_parses_unique_rebase_position() -> None:
    assert methylation_position("2(6)", motif_length=4) == 2
    assert methylation_position("2(5)", motif_length=5) == 2
    assert methylation_position("?(6)", motif_length=4) is None
    assert methylation_position("2(5),4(5)", motif_length=5) is None
    assert methylation_position("6(6)", motif_length=4) is None


def test_absent_methylation_support_uses_blank_measurements() -> None:
    validation = validate_motif_support(
        candidate_id="cand1",
        motif_iupac="GATC",
        methylation="m6A",
        support_index={},
        support_provided=False,
    )

    fields = validation_fields(validation)
    assert fields["methylation_support_state"] == "not_provided"
    assert fields["methylation_support_methylated_instances"] == ""
    assert fields["methylation_support_unmethylated_instances"] == ""
    assert fields["methylation_support_covered_instances"] == ""
    assert fields["methylation_support_fraction"] == ""


def test_load_methylation_support_aggregates_reverse_complement_motifs(tmp_path) -> None:
    support = tmp_path / "support.tsv"
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmethylated_instances\tunmethylated_instances\n"
        "cand1\tGACC\tm6A\t6\t2\n"
        "cand1\tGGTC\tm6A\t4\t1\n"
    )

    index = build_support_index(load_methylation_support(support))
    validation = validate_motif_support(
        candidate_id="cand1",
        motif_iupac="GGTC",
        methylation="m6A",
        support_index=index,
    )

    assert validation.methylated_instances == 10
    assert validation.unmethylated_instances == 3
    assert validation.state == "supported"


def test_load_methylation_support_rejects_missing_count_columns(tmp_path) -> None:
    support = tmp_path / "support.tsv"
    support.write_text("candidate_id\tmotif_iupac\ncand1\tGATC\n")

    with pytest.raises(MtaseMotifError, match="methylated and unmethylated"):
        load_methylation_support(support)


def test_methylation_support_keeps_modification_types_separate(tmp_path) -> None:
    support = tmp_path / "support.tsv"
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmod_position\t"
        "methylated_instances\tunmethylated_instances\n"
        "cand1\tGATC\tm6A\t2\t6\t1\n"
        "cand1\tGATC\tm5C\t4\t0\t10\n"
    )

    index = build_support_index(load_methylation_support(support))
    adenine_validation = validate_motif_support(
        candidate_id="cand1",
        motif_iupac="GATC",
        methylation="m6A",
        mod_position="2",
        support_index=index,
    )
    cytosine_validation = validate_motif_support(
        candidate_id="cand1",
        motif_iupac="GATC",
        methylation="m5C",
        mod_position="4",
        support_index=index,
    )

    assert adenine_validation.methylated_instances == 6
    assert adenine_validation.unmethylated_instances == 1
    assert adenine_validation.state == "supported"
    assert cytosine_validation.methylated_instances == 0
    assert cytosine_validation.unmethylated_instances == 10
    assert cytosine_validation.state == "contradicted"


def test_hammerhead_motifs_to_methylation_support_writes_normalized_tsv(tmp_path) -> None:
    motifs = tmp_path / "motifs.tsv"
    motifs.write_text(
        "motif_id\tcenter_base\tiupac\tanchor_1based\tcenter_offset_called_1based\t"
        "center_base_called\tx_high\tx_low\n"
        "C_1\tC\tCCCGACGG\t3\t3\tC\t644\t30\n"
        "A_1\tA\tGGSSCGCAC\t8\t8\tA\t389\t83\n"
        "C_2\tC\tAACCGGTT\t4\t4\tC\t10\t90\n"
    )
    out_tsv = tmp_path / "methylation_support.tsv"

    records = hammerhead_motifs_to_methylation_support(
        motifs_tsv=motifs,
        out_tsv=out_tsv,
        candidate_id="cand1",
        min_fraction=0.8,
        cytosine_methylation="m4C",
    )
    loaded = load_methylation_support(out_tsv)

    assert len(records) == 2
    assert loaded[0].candidate_id == "cand1"
    assert loaded[0].motif_iupac == "CCCGACGG"
    assert loaded[0].methylation == "m4C"
    assert loaded[0].mod_position == "3"
    assert loaded[0].methylated_instances == 644
    assert loaded[0].unmethylated_instances == 30
    assert loaded[1].motif_iupac == "GGSSCGCAC"
    assert loaded[1].methylation == "m6A"
    assert loaded[1].mod_position == "8"
