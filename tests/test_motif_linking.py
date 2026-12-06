from __future__ import annotations

import csv
from pathlib import Path

import pytest

from mtase_motif.motif_linking import (
    apply_known_motif_links,
    extract_candidate_neighborhood_proteins,
    load_known_motifs,
    motif_relation,
    reverse_link_known_motifs,
)
from mtase_motif.util import MtaseMotifError


SEARCH_HEADER = "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"


def _write_ap1_fixture(tmp_path: Path) -> dict[str, Path]:
    known = tmp_path / "known.tsv"
    known.write_text(
        "known_motif_id\tmotif_iupac\tmethylation\tmod_position\tsource\n"
        "ap1_cgaag\tCGAAG\tm6A\t\tHammerhead\n"
        "ap1_catctc\tCATCTC\tm6A\t2\tHammerhead\n"
    )
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text(
        "candidate_id\tcontig\tstart_1based\tend_1based\tstrand\t"
        "candidate_evidence_score\tmethylation_hint\n"
        "M55\tplasmid1\t914\t1500\t-\t0.638\tm6A/m4C\n"
        "M8\tplasmid2\t100\t700\t-\t0.829\tm6A/m4C\n"
    )
    characterized = tmp_path / "characterized.faa"
    characterized.write_text(
        ">r_conflict REBASE:M.Aha12155III EnzType:Type_III_methyltransferase RecSeq:AACAGC\nMAAA\n"
        ">r_cgaag REBASE:M.Ssp354III EnzType:Type_III_methyltransferase RecSeq:CGAAG\nMAAA\n"
        ">r_m55_catnear REBASE:M.Bbr588I EnzType:Type_III_methyltransferase RecSeq:GTGATG\nMAAA\n"
        ">r_gagatc REBASE:M.Psy10696I EnzType:Type_III_methyltransferase RecSeq:GAGATC\nMAAA\n"
    )
    characterized_search = tmp_path / "characterized.tsv"
    characterized_search.write_text(
        SEARCH_HEADER
        + "M55\tr_conflict\t0\t800\t62.0\t99\t99\n"
        + "M55\tr_cgaag\t0\t760\t59.1\t99\t99\n"
        + "M55\tr_m55_catnear\t0\t600\t46.6\t99\t100\n"
        + "M8\tr_gagatc\t1e-100\t310\t43.1\t95\t70\n"
    )
    type_m = tmp_path / "type_m.tsv"
    type_m.write_text(
        SEARCH_HEADER
        + "M55\tt3m_exact\t0\t1300\t100\t99\t99\n"
        + "M8\tt3m_remote\t1e-160\t460\t61\t95\t90\n"
    )
    type_r = tmp_path / "type_r.tsv"
    type_r.write_text(
        SEARCH_HEADER + "R54\tt3r_exact\t0\t2100\t100\t99\t99\n"
    )
    gff = tmp_path / "genes.gff"
    gff.write_text(
        "##gff-version 3\n"
        "plasmid1\tProdigal\tCDS\t100\t900\t.\t-\t0\tID=R54\n"
        "plasmid1\tProdigal\tCDS\t914\t1500\t.\t-\t0\tID=M55\n"
        "plasmid2\tProdigal\tCDS\t100\t700\t.\t-\t0\tID=M8\n"
    )
    return {
        "known": known,
        "candidates": candidates,
        "characterized": characterized,
        "characterized_search": characterized_search,
        "type_m": type_m,
        "type_r": type_r,
        "gff": gff,
    }


def test_known_motif_loader_and_relation_classes(tmp_path: Path) -> None:
    path = tmp_path / "known.tsv"
    path.write_text(
        "motif_iupac\tmethylation\tmod_position\n"
        "GACT\tm6A\t2\n"
        "AGTC\tm6A\t1\n"  # distinct modified event on the opposite strand
        "GACT\tm6A\t2\n"  # same oriented event
    )
    motifs = load_known_motifs(path)
    assert len(motifs) == 2
    assert motifs[0].motif_iupac == "GACT"
    assert motif_relation("CGAAG", "CGAAG").label == "exact"
    assert motif_relation("NCGAAGAW", "CGAAG").mismatches == 0
    mismatch = motif_relation("CATCTC", "GAGATC")
    assert mismatch is not None
    assert mismatch.label == "one_mismatch"
    assert mismatch.mismatches == 1
    assert motif_relation("CATCTC", "CCWGG") is None
    assert motif_relation("CATCTC", "GTTCANNNB") is None


def test_known_motif_loader_accepts_minimal_and_compatibility_headers(
    tmp_path: Path,
) -> None:
    minimal = tmp_path / "minimal.tsv"
    minimal.write_text("motif_iupac\ngatc\nCCWGG\n")

    motifs = load_known_motifs(minimal)

    assert [motif.motif_id for motif in motifs] == ["known_motif_1", "known_motif_2"]
    assert [motif.motif_iupac for motif in motifs] == ["GATC", "CCWGG"]
    assert all(motif.source == "user_provided" for motif in motifs)

    aliases = tmp_path / "aliases.tsv"
    aliases.write_text("motif_id\tobserved_motif_iupac\tmethylation\nalias_1\tGATC\t6mA\n")

    alias_motif = load_known_motifs(aliases)[0]

    assert alias_motif.motif_id == "alias_1"
    assert alias_motif.methylation == "m6A"


def test_known_motif_loader_rejects_invalid_position(tmp_path: Path) -> None:
    path = tmp_path / "known.tsv"
    path.write_text("motif_iupac\tmod_position\nGATC\t8\n")
    with pytest.raises(MtaseMotifError, match="between 1 and 4"):
        load_known_motifs(path)


def test_known_motif_loader_rejects_unsupported_methylation(tmp_path: Path) -> None:
    path = tmp_path / "known.tsv"
    path.write_text("motif_iupac\tmethylation\nGATC\tunknown\n")

    with pytest.raises(MtaseMotifError, match="resolve to m6A, m5C, or m4C"):
        load_known_motifs(path)


def test_known_motif_loader_rejects_reused_id_after_duplicate_row(
    tmp_path: Path,
) -> None:
    path = tmp_path / "known.tsv"
    path.write_text(
        "known_motif_id\tmotif_iupac\n"
        "first\tCGAAG\n"
        "reused\tCGAAG\n"  # Collapsed as an exact oriented duplicate.
        "reused\tGATC\n"
    )

    with pytest.raises(MtaseMotifError, match="duplicate known_motif_id 'reused'"):
        load_known_motifs(path)


def test_ap1_reverse_linking_uses_rm_pair_and_caps_one_mismatch(tmp_path: Path) -> None:
    paths = _write_ap1_fixture(tmp_path)
    calls = {
        "M55": {
            "candidate_id": "M55",
            "motif_iupac": "TCCAG",
            "methylation": "",
            "confidence": "high",
            "method": "rebase_protein_map",
            "hit_id": "M.Asp2D2II",
            "hit_evalue": "0",
            "hit_bits": "667",
            "hit_pident": "54.9",
            "hit_qcov": "99",
            "hit_tcov": "100",
        },
        "M8": {
            "candidate_id": "M8",
            "motif_iupac": "GTCAGG",
            "methylation": "",
            "confidence": "medium",
            "method": "rebase_protein_map",
            "hit_id": "M.SwoAII",
            "hit_evalue": "1e-90",
            "hit_bits": "287",
            "hit_pident": "42.8",
            "hit_qcov": "96",
            "hit_tcov": "70",
        },
    }
    out = tmp_path / "links.tsv"
    rows = reverse_link_known_motifs(
        policy="evidence-weighted",
        known_motifs_tsv=paths["known"],
        candidates_tsv=paths["candidates"],
        calls_by_id=calls,
        characterized_search_tsv=paths["characterized_search"],
        characterized_proteins_faa=paths["characterized"],
        type_iii_m_search_tsv=paths["type_m"],
        type_iii_r_search_tsv=paths["type_r"],
        gff_path=paths["gff"],
        out_tsv=out,
    )
    top = {
        row["known_motif_id"]: row for row in rows if row.get("rank") == "1"
    }

    assert top["ap1_cgaag"]["candidate_id"] == "M55"
    assert top["ap1_cgaag"]["link_state"] == "linked"
    assert top["ap1_cgaag"]["link_confidence"] == "high"
    assert top["ap1_cgaag"]["reference_id"] == "M.Ssp354III"
    assert top["ap1_cgaag"]["rm_partner_id"] == "R54"
    assert top["ap1_cgaag"]["rm_partner_distance_bp"] == "14"
    assert "closer_reference_has_different_motif" in top["ap1_cgaag"]["warnings"]

    assert top["ap1_catctc"]["candidate_id"] == "M8"
    assert top["ap1_catctc"]["link_state"] == "candidate"
    assert top["ap1_catctc"]["link_confidence"] == "medium"
    assert top["ap1_catctc"]["motif_mismatches"] == "1"
    assert top["ap1_catctc"]["rm_partner_id"] == ""

    apply_known_motif_links(calls, rows)
    assert calls["M55"]["motif_iupac"] == "CGAAG"
    assert calls["M55"]["related_motif_iupac"] == "TCCAG"
    assert calls["M55"]["method"] == "known_motif_reverse_link"
    assert calls["M8"]["motif_iupac"] == "GTCAGG"
    assert calls["M8"]["hint_motif_iupac"] == "CATCTC"
    assert calls["M8"]["hint_method"] == "known_motif_reverse_link_candidate"

    with out.open() as handle:
        persisted = list(csv.DictReader(handle, delimiter="\t"))
    assert persisted == rows


def test_exact_orphan_mtase_link_can_be_high_without_r_partner(tmp_path: Path) -> None:
    known = tmp_path / "known.tsv"
    known.write_text(
        "known_motif_id\tmotif_iupac\tmethylation\tmod_position\n"
        "dam\tGATC\tm6A\t2\n"
    )
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text(
        "candidate_id\tcontig\tstart_1based\tend_1based\tcandidate_evidence_score\tmethylation_hint\n"
        "dam_gene\tchr\t1\t800\t1.0\tm6A\n"
    )
    proteins = tmp_path / "refs.faa"
    proteins.write_text(">dam_ref REBASE:M.EcoKDam RecSeq:GATC\nMAAA\n")
    search = tmp_path / "search.tsv"
    search.write_text(
        SEARCH_HEADER + "dam_gene\tdam_ref\t0\t600\t100\t100\t100\n"
    )
    empty = tmp_path / "empty.tsv"
    empty.write_text(SEARCH_HEADER)
    out = tmp_path / "links.tsv"
    rows = reverse_link_known_motifs(
        policy="evidence-weighted",
        known_motifs_tsv=known,
        candidates_tsv=candidates,
        calls_by_id={},
        characterized_search_tsv=search,
        characterized_proteins_faa=proteins,
        type_iii_m_search_tsv=empty,
        type_iii_r_search_tsv=empty,
        gff_path=None,
        out_tsv=out,
    )
    assert rows[0]["candidate_id"] == "dam_gene"
    assert rows[0]["link_state"] == "linked"
    assert rows[0]["link_confidence"] == "high"
    assert rows[0]["rm_partner_id"] == ""


def test_extracts_only_candidate_neighborhood_proteins(tmp_path: Path) -> None:
    paths = _write_ap1_fixture(tmp_path)
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(
        ">R54\nMAAA\n>M55\nMBBB\n>M8\nMCCC\n>far\nMDDD\n"
    )
    with paths["gff"].open("a") as handle:
        handle.write("plasmid1\tProdigal\tCDS\t9000\t9500\t.\t+\t0\tID=far\n")
    out = tmp_path / "neighbors.faa"
    count = extract_candidate_neighborhood_proteins(
        proteins_faa=proteins,
        candidates_tsv=paths["candidates"],
        gff_path=paths["gff"],
        out_faa=out,
        window_bp=5_000,
    )
    assert count == 3
    text = out.read_text()
    assert ">R54\n" in text
    assert ">M55\n" in text
    assert ">M8\n" in text
    assert ">far\n" not in text


@pytest.mark.parametrize("motif,chemistry,position", [
    ("GATC", "m6A", "1"),
    ("GATC", "m4C", "2"),
    ("CCAAG", "m5C", "3"),
    ("AGTC", "m6A", "3"),  # RC of GACT/2 is on the opposite strand, not this T.
])
def test_known_position_must_address_a_compatible_base_on_displayed_strand(
    tmp_path: Path, motif: str, chemistry: str, position: str,
) -> None:
    known = tmp_path / "known.tsv"
    known.write_text(f"motif_iupac\tmethylation\tmod_position\n{motif}\t{chemistry}\t{position}\n")
    with pytest.raises(MtaseMotifError, match="base is incompatible"):
        load_known_motifs(known)


def test_rc_events_and_unknown_metadata_are_not_merged(tmp_path: Path) -> None:
    known = tmp_path / "known.tsv"
    known.write_text(
        "motif_iupac\tmethylation\tmod_position\tsource\n"
        "GACT\t\t\t\nAGTC\t\t\t\nGACT\tm6A\t\t\nGACT\tm6A\t2\t\n"
        "GACT\tm6A\t2\tsecond_assay\n"
    )
    assert len(load_known_motifs(known)) == 5


def _link_one_event(
    tmp_path: Path, *, observed: str = "GATC", observed_class: str = "m6A",
    observed_position: str = "2", reference: str = "GATC",
    reference_class: str = "m6A", reference_position: str = "2",
    candidate_class: str = "", calls: dict[str, dict[str, str]] | None = None,
    reference_metadata: dict[str, str] | None = None,
) -> dict[str, str]:
    known = tmp_path / "known.tsv"
    known.write_text(
        "motif_iupac\tmethylation\tmod_position\n"
        f"{observed}\t{observed_class}\t{observed_position}\n"
    )
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text(
        "candidate_id\tcandidate_evidence_score\tmethylation_hint\n"
        f"writer\t1\t{candidate_class}\n"
    )
    fasta = tmp_path / "refs.faa"
    fasta.write_text(f">ref RecSeq:{reference}\nMAAA\n")
    catalog = tmp_path / "map.tsv"
    reference_row = {
        "protein_id": "ref", "reference_id": "ref", "motif_iupac": reference,
        "methylation": reference_class, "mod_position": reference_position,
    }
    reference_row.update(reference_metadata or {})
    with catalog.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(reference_row), delimiter="\t")
        writer.writeheader()
        writer.writerow(reference_row)
    search = tmp_path / "search.tsv"
    search.write_text(SEARCH_HEADER + "writer\tref\t0\t1000\t100\t100\t100\n")
    rows = reverse_link_known_motifs(
        policy="evidence-weighted",
        known_motifs_tsv=known, candidates_tsv=candidates, calls_by_id=calls or {},
        characterized_search_tsv=search, characterized_proteins_faa=fasta,
        characterized_map_tsv=catalog, type_iii_m_search_tsv=search,
        type_iii_r_search_tsv=None, gff_path=None, out_tsv=tmp_path / "links.tsv",
    )
    assert len(rows) == 1
    return rows[0]


@pytest.mark.parametrize("reference_class,candidate_class", [("m5C", "m6A"), ("m6A", "m5C")])
def test_chemical_conflicts_cannot_be_high_even_with_perfect_sequence(
    tmp_path: Path, reference_class: str, candidate_class: str,
) -> None:
    row = _link_one_event(
        tmp_path, observed_position="", reference_position="",
        reference_class=reference_class, candidate_class=candidate_class,
    )
    assert float(row["link_score"]) > 0.78
    assert row["link_confidence"] == "medium"
    assert row["link_state"] == "candidate"
    assert "methylation_type_conflict" in row["warnings"]


@pytest.mark.parametrize("observed,position,reference,ref_position,state,orientation", [
    ("GATC", "2", "GATC", "2", "compatible", "forward"),
    ("NGACT", "3", "GACT", "2", "compatible", "forward"),
    ("GACT", "2", "NGACT", "3", "compatible", "forward"),
    ("GATCGATC", "6", "GATC", "2", "compatible", "forward"),
    ("GAAG", "2", "GAAG", "3", "conflict", "forward"),
    ("GACT", "2", "AGTC", "1", "opposite_strand", "reverse_complement"),
    ("GATC", "2", "GATC", "1", "invalid", "forward"),
    ("GATC", "2", "GATC", "2(6)", "invalid", "forward"),
])
def test_position_evidence_respects_offsets_and_modified_strand(
    tmp_path: Path, observed: str, position: str, reference: str, ref_position: str,
    state: str, orientation: str,
) -> None:
    row = _link_one_event(
        tmp_path, observed=observed, observed_position=position,
        reference=reference, reference_position=ref_position,
    )
    assert row["mod_position_compatibility"] == state
    assert row["reference_orientation"] == orientation
    assert row["link_confidence"] == ("high" if state == "compatible" else "medium")


@pytest.mark.parametrize("observed_class,position,reference_class,ref_position", [
    ("", "", "m6A", "2"),
    ("m6A", "", "m6A", "2"),
    ("m6A", "2", "", ""),
])
def test_missing_metadata_is_not_reported_as_validated(
    tmp_path: Path, observed_class: str, position: str, reference_class: str, ref_position: str,
) -> None:
    row = _link_one_event(
        tmp_path, observed_class=observed_class, observed_position=position,
        reference_class=reference_class, reference_position=ref_position,
    )
    assert row["mod_position_compatibility"] == "unknown"
    assert "mod_position_not_compared" in row["warnings"]
    if not observed_class or not reference_class:
        assert row["methylation_compatibility"] == "unknown"
        assert "reference_methylation_not_compared" in row["warnings"]
    # This is still a writer link, not a prediction or validation of the unknown field.
    assert row["link_state"] == "linked"
    calls = {"writer": {"motif_iupac": "GATC", "methylation": "m6A"}}
    apply_known_motif_links(calls, [row])
    assert calls["writer"]["mod_position"] == position
    if not position:
        assert calls["writer"]["mod_position_source"] == "known_motif_input_unknown"


def test_rebase_raw_position_can_supply_reference_metadata(tmp_path: Path) -> None:
    row = _link_one_event(tmp_path, reference_class="2(6)", reference_position="")
    assert row["reference_methylation"] == "m6A"
    assert row["reference_mod_position"] == "2"
    assert row["mod_position_compatibility"] == "compatible"


def test_sequence_first_alias_cannot_bypass_characterized_chemistry(tmp_path: Path) -> None:
    row = _link_one_event(
        tmp_path, observed_position="", reference_class="m5C", reference_position="",
        reference_metadata={"reference_id": "enzyme_alias"},
        calls={"writer": {
            "motif_iupac": "GATC", "methylation": "m6A", "hit_id": "enzyme_alias",
            "hit_evalue": "0", "hit_bits": "1000", "hit_pident": "100",
            "hit_qcov": "100", "hit_tcov": "100",
        }},
    )
    assert row["methylation_compatibility"] == "conflict"
    assert row["link_confidence"] == "medium"


@pytest.mark.parametrize("conflict_field", ["methylation_conflict", "mod_position_conflict"])
def test_conflicting_reference_sources_cannot_be_filled_from_raw_metadata(
    tmp_path: Path, conflict_field: str,
) -> None:
    row = _link_one_event(
        tmp_path, reference_position="",
        reference_metadata={
            conflict_field: "source_a:2(6);source_b:3(6)", "methylation_raw": "2(6)",
            "methylation_source": "source_a", "metadata_match_state": "exact",
        },
    )
    assert row["reference_mod_position"] == ""
    assert row["reference_metadata_conflict"]
    assert row["reference_methylation_source"] == "source_a"
    assert row["reference_metadata_match_state"] == "exact"
    assert "reference_metadata_conflict" in row["warnings"]
    assert row["link_confidence"] == "medium"
    if conflict_field == "methylation_conflict":
        assert row["reference_methylation"] == ""


def test_distinct_position_events_cannot_silently_overwrite_primary(tmp_path: Path) -> None:
    first = _link_one_event(
        tmp_path, observed="GAAG", observed_position="2", reference="GAAG", reference_position="2",
    )
    second = {**first, "known_motif_id": "other_event", "mod_position": "3"}
    calls = {"writer": {}}
    apply_known_motif_links(calls, [first, second])
    assert calls["writer"]["mod_position"] == "2"
    assert "multiple_known_motifs_link_to_candidate" in calls["writer"]["degraded_features"]
