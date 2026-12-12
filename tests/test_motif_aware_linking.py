import csv
import pytest

from mtase_motif.motif_inference import infer_motifs
from mtase_motif.motif_linking import apply_known_motif_links, reverse_link_known_motifs


def inputs(tmp_path, *, observed="CCGAA", chemistry="m6A", position="5",
           references=None, hits=None):
    references = references or [("ref", observed, chemistry, position)]
    hits = hits or [("writer", "ref", "1e-80", "500", "100", "100", "100")]
    known = tmp_path / "known.tsv"
    known.write_text("motif_iupac\tmethylation\tmod_position\n"
                     f"{observed}\t{chemistry}\t{position}\n")
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text("candidate_id\tcandidate_evidence_score\tmethylation_hint\n"
                          + "".join(f"{gene}\t0.019\t\n" for gene in sorted({h[0] for h in hits})))
    fasta = tmp_path / "refs.faa"
    fasta.write_text("".join(f">{name} RecSeq:{motif}\nMAAA\n"
                             for name, motif, _chem, _pos in references))
    mapping = tmp_path / "map.tsv"
    mapping.write_text("protein_id\tmotif_iupac\tmethylation\tmod_position\n"
                       + "".join("\t".join(row) + "\n" for row in references))
    search = tmp_path / "search.tsv"
    search.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
                      + "".join("\t".join(row) + "\n" for row in hits))
    return dict(known_motifs_tsv=known, candidates_tsv=candidates, calls_by_id={},
                characterized_search_tsv=search, characterized_proteins_faa=fasta,
                characterized_map_tsv=mapping, type_iii_m_search_tsv=None,
                type_iii_r_search_tsv=None, gff_path=None, out_tsv=tmp_path / "links.tsv",
                policy="motif-aware")


def test_complete_match_outranks_stronger_partial_or_mismatch_evidence(tmp_path):
    kwargs = inputs(tmp_path, references=[
        ("short", "A", "", ""), ("mismatch", "CCGAG", "", ""),
        ("compatible", "CCGAN", "", ""), ("correct", "CCGAA", "", ""),
    ], hits=[
        ("decoy", "short", "0", "1000", "100", "100", "100"),
        ("decoy", "mismatch", "0", "900", "90", "100", "100"),
        ("decoy", "compatible", "0", "800", "90", "100", "100"),
        ("writer", "correct", "1e-59", "210", "39", "74", "58"),
    ])
    rows = reverse_link_known_motifs(**kwargs)
    assert [(r["candidate_id"], r["link_state"]) for r in rows] == [("writer", "linked")]
    assert rows[0]["link_score"] == ""
    assert rows[0]["link_policy"] == "motif-aware"
    with kwargs["out_tsv"].open() as handle:
        assert list(csv.DictReader(handle, delimiter="\t")) == rows


@pytest.mark.parametrize("motif", ["A", "CCGAG", "CCGAN", "NCCGAA", "NNNNN"])
def test_partial_degenerate_and_mismatch_matches_do_not_become_links(tmp_path, motif):
    row = reverse_link_known_motifs(**inputs(
        tmp_path, references=[("ref", motif, "", "")],
    ))[0]
    assert row["link_state"] == "unresolved"
    assert not row["candidate_id"]


@pytest.mark.parametrize("ref_motif,ref_chem,ref_pos,accepted", [
    ("CCGAA", "m6A", "5", True),
    ("CCGAA", "m6A", "4", False),
    ("CCGAA", "m4C", "2", False),
    ("TTCGG", "", "3", False),  # opposite modified strand
    ("TTCGG", "", "", True),
    ("CCGAA", "", "", True),
    ("CCGAA", "m6A", "1", False),  # reference position contradicts chemistry
])
def test_explicit_metadata_conflicts_block_links_but_unknown_stays_unknown(
    tmp_path, ref_motif, ref_chem, ref_pos, accepted,
):
    row = reverse_link_known_motifs(**inputs(
        tmp_path, references=[("ref", ref_motif, ref_chem, ref_pos)],
    ))[0]
    assert (row["link_state"] == "linked") is accepted
    if accepted and not ref_pos:
        assert row["mod_position_compatibility"] == "unknown"
        assert "mod_position_not_compared" in row["warnings"]


def test_source_conflict_cannot_be_overridden_by_sequence_first_label(tmp_path):
    kwargs = inputs(tmp_path)
    kwargs["characterized_map_tsv"].write_text(
        "protein_id\tmotif_iupac\tmethylation\tmod_position\tmethylation_conflict\n"
        "ref\tCCGAA\tm6A\t5\tcontradictory_sources\n"
    )
    kwargs["calls_by_id"] = {"writer": {
        "motif_iupac": "CCGAA", "methylation": "m6A", "mod_position": "5",
        "hit_pident": "100", "hit_qcov": "100", "hit_tcov": "100", "hit_id": "ref",
    }}
    row = reverse_link_known_motifs(**kwargs)[0]
    assert row["link_state"] == "unresolved"
    assert "excluded_reference_metadata_conflict" in row["warnings"]


def test_context_and_discovery_annotations_do_not_change_decision(tmp_path):
    kwargs = inputs(tmp_path)
    before = reverse_link_known_motifs(**kwargs)[0]
    kwargs["candidates_tsv"].write_text(
        "candidate_id\tcontig\tstart_1based\tend_1based\tstrand\t"
        "candidate_evidence_score\tmethylation_hint\nwriter\tchr\t100\t300\t+\t1\tm5C\n"
    )
    gff = tmp_path / "genes.gff"
    gff.write_text("chr\ttest\tCDS\t100\t300\t.\t+\t0\tID=writer\n"
                   "chr\ttest\tCDS\t320\t900\t.\t+\t0\tID=partner\n")
    roles = tmp_path / "roles.tsv"
    roles.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
                     "writer\tmod\t0\t800\t100\t100\t100\n"
                     "partner\tres\t0\t900\t100\t100\t100\n")
    kwargs.update(type_iii_m_search_tsv=roles, type_iii_r_search_tsv=roles, gff_path=gff)
    after = reverse_link_known_motifs(**kwargs)[0]
    for field in ["candidate_id", "link_state", "link_confidence", "reference_id", "rank"]:
        assert before[field] == after[field]
    assert before["rm_partner_id"] == ""
    assert after["rm_partner_id"] == "partner"


@pytest.mark.parametrize("max_links", [1, 5])
def test_ties_are_not_broken_by_ids_or_output_truncation(tmp_path, max_links):
    kwargs = inputs(tmp_path, hits=[
        ("a", "ref", "0", "500", "90", "100", "100"),
        ("z", "ref", "0", "500", "90", "100", "100"),
    ])
    rows = reverse_link_known_motifs(**kwargs, max_links_per_motif=max_links)
    assert rows[0]["link_state"] == "ambiguous"
    calls = {"a": {}, "z": {}}
    apply_known_motif_links(calls, rows)
    assert all(r.get("method") != "known_motif_reverse_link" for r in calls.values())


def test_aliases_for_one_candidate_do_not_create_ambiguity(tmp_path):
    kwargs = inputs(tmp_path, references=[
        ("ref", "CCGAA", "", ""), ("alias", "CCGAA", "", ""),
    ], hits=[
        ("writer", "ref", "0", "500", "90", "100", "100"),
        ("writer", "alias", "0", "500", "90", "100", "100"),
    ])
    row = reverse_link_known_motifs(**kwargs)[0]
    assert row["link_state"] == "linked"
    assert row["supporting_reference_count"] == "2"


@pytest.mark.parametrize("field,value", [(2, "1e-4"), (4, "29.9"), (5, "49.9"), (6, "49.9")])
def test_existing_baseline_sequence_gates_remain_required(tmp_path, field, value):
    hit = ["writer", "ref", "1e-5", "100", "30", "50", "50"]
    hit[field] = value
    assert reverse_link_known_motifs(**inputs(tmp_path, hits=[hit]))[0]["link_state"] == "unresolved"


def test_inference_propagates_policy_and_preserves_unknown_observed_position(tmp_path):
    kwargs = inputs(tmp_path, position="", references=[("ref", "CCGAA", "m6A", "5")])
    kwargs["candidates_tsv"].write_text(
        "candidate_id\tcandidate_evidence_score\tcandidate_type_hint\nwriter\t0.019\ttype_II\n"
    )
    enzymes = tmp_path / "enzymes.tsv"
    enzymes.write_text("enzyme_id\trecognition_seq_iupac\tmethylation\nref\tCCGAA\tm6A\n")
    calls = infer_motifs(
        candidates_tsv=kwargs["candidates_tsv"], search_tsv=kwargs["characterized_search_tsv"],
        enzymes_tsv=enzymes, out_calls=tmp_path / "calls.tsv",
        known_motif_policy="motif-aware", known_motif_links_out=kwargs["out_tsv"],
        **{k: v for k, v in kwargs.items() if k.startswith("characterized_") or k == "known_motifs_tsv"},
    )
    assert calls[0]["method"] == "known_motif_reverse_link"
    assert calls[0]["confidence"] == "high"
    assert calls[0]["architecture_confidence_update"] == "annotation_only"
    assert calls[0]["mod_position"] == ""
    assert calls[0]["mod_position_source"] == "known_motif_input_unknown"


@pytest.mark.parametrize("scores,expected,states,truncated", [
    ({"A": 100, "B": 80}, ["A"], ["linked", "alternative"], "false"),
    ({"A": 100, "B": 100, "C": 80}, ["A", "B"], ["ambiguous", "ambiguous", "alternative"], "false"),
    ({f"T{i}": 100 for i in range(1, 7)}, [f"T{i}" for i in range(1, 7)], ["ambiguous"] * 5, "true"),
])
def test_primary_membership_survives_display_cap(
    tmp_path, scores, expected, states, truncated,
):
    import json

    rows = reverse_link_known_motifs(**inputs(
        tmp_path, observed="GATC", chemistry="", position="",
        hits=[(c, "ref", "1e-20", str(bits), "50", "90", "90")
              for c, bits in reversed(list(scores.items()))],
    ), max_links_per_motif=5)
    assert [r["link_state"] for r in rows] == states
    assert all(json.loads(r["primary_candidate_ids_json"]) == expected for r in rows)
    assert all(r["primary_candidate_count"] == str(len(expected)) for r in rows)
    assert all(r["primary_set_truncated"] == truncated for r in rows)


def test_depth_uses_distinct_eligible_targets_before_protein_competition(tmp_path):
    refs = [(name, motif, "", "") for name, motif in [
        ("match", "GATC"), ("other", "ACGT"), ("other2", "TGCA"),
        ("unknown", "NNNN"), ("weak", "TCGA"),
    ]]
    hits = [
        ("a", "match", "0", "100", "90", "100", "100"),
        ("a", "other", "1e-8", "130", "32", "55", "57"),
        ("a", "other", "1e-9", "110", "65", "90", "96"),  # second HSP
        ("a", "other2", "0", "130", "90", "90", "90"),
        ("a", "unknown", "0", "160", "99", "100", "100"),
        ("a", "weak", "0", "180", "99", "100", "49"),
        ("a", "absent", "0", "190", "99", "100", "100"),
        ("b", "match", "0", "80", "90", "100", "100"),
        ("b", "other", "0", "80", "100", "100", "100"),
    ]
    kwargs = inputs(tmp_path, observed="GATC", chemistry="", position="",
                    references=refs, hits=hits)
    del kwargs["policy"]  # exercise the public default
    a, b = reverse_link_known_motifs(**kwargs)
    assert (a["reference_competition_rank"], a["reference_bits_gap"]) == ("3", "30")
    assert (b["reference_competition_rank"], b["reference_bits_gap"]) == ("1", "0")
    warning = "closer_reference_has_different_motif"
    assert warning in a["warnings"] and warning not in b["warnings"]
    assert a["primary_candidate_ids_json"] == '["a"]'
    for depth in (1, 2):
        only, = reverse_link_known_motifs(**kwargs, max_depth=depth)
        assert only["candidate_id"] == "b" and only["primary_candidate_ids_json"] == '["b"]'
    assert reverse_link_known_motifs(**kwargs, max_depth=3) == [a, b]


def test_same_recognition_label_can_raise_rank_without_different_motif_warning(tmp_path):
    kwargs = inputs(tmp_path, references=[
        ("same", "TTCGG", "m6A", "3"), ("good", "CCGAA", "m6A", "5"),
    ], hits=[
        ("writer", "same", "0", "201.5", "99", "100", "100"),
        ("writer", "good", "0", "200", "60", "100", "100"),
    ])
    row, = reverse_link_known_motifs(**kwargs)
    assert (row["reference_competition_rank"], row["reference_bits_gap"]) == ("2", "1.5")
    assert "closer_reference_has_different_motif" not in row["warnings"]
    unresolved, = reverse_link_known_motifs(**kwargs, max_depth=1)
    assert unresolved["primary_candidate_ids_json"] == "[]"
    assert unresolved["reference_competition_rank"] == unresolved["reference_bits_gap"] == ""


def test_evidence_weighted_fallback_has_no_characterized_reference_depth(tmp_path):
    kwargs = inputs(tmp_path, observed="GATC", chemistry="", position="")
    kwargs["characterized_search_tsv"].write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n")
    kwargs.update(policy="evidence-weighted", calls_by_id={"writer": {
        "motif_iupac": "GATC", "hit_id": "outside_pool", "hit_bits": "500",
        "hit_evalue": "0", "hit_qcov": "100", "hit_tcov": "100", "hit_pident": "100",
    }})
    row, = reverse_link_known_motifs(**kwargs)
    assert row["candidate_id"] == "writer"
    assert row["reference_competition_rank"] == row["reference_bits_gap"] == ""
