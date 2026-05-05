from __future__ import annotations

from pathlib import Path

from mtase_motif.hmmer import parse_domtblout


def _domtbl_line(model_name: str, model_acc: str, query: str, ievalue: float) -> str:
    cols = [
        model_name,
        model_acc,
        "100",
        query,
        "-",
        "300",
        "1e-30",
        "200.0",
        "0.0",
        "1",
        "1",
        f"{ievalue:g}",
        f"{ievalue:g}",
        "200.0",
        "0.0",
        "1",
        "100",
        "1",
        "100",
        "1",
        "100",
        "0.99",
        "desc",
    ]
    return " ".join(cols) + "\n"


def test_parse_domtblout_basic(tmp_path: Path) -> None:
    domtbl = tmp_path / "hits.domtblout"
    domtbl.write_text(
        "# comment\n"
        + _domtbl_line("N6_N4_Mtase", "PF01555.1", "gene1", 1e-50)
        + _domtbl_line("SomeOther", "PF00000.1", "gene1", 1e-2)
    )

    hits = parse_domtblout(domtbl, 1e-5, source="pfam")
    assert "gene1" in hits
    assert len(hits["gene1"]) == 1
    hit = hits["gene1"][0]
    assert hit.model_acc == "PF01555"
    assert hit.model_name == "N6_N4_Mtase"
    assert hit.source == "pfam"
    assert hit.model_description == "desc"
    assert hit.sequence_description == ""
    assert hit.description == "desc"


def test_parse_domtblout_hmmsearch_uses_target_as_query_id(tmp_path: Path) -> None:
    domtbl = tmp_path / "hmmsearch.domtblout"
    domtbl.write_text(
        "protein123 - 300 TIGR01234 TIGR01234 100 1e-30 200.0 0.0 1 1 1e-40 1e-40 200.0 0.0 1 100 1 100 1 100 0.99 desc\n"
    )

    hits = parse_domtblout(domtbl, 1e-5, source="tigrfams", program="hmmsearch")
    assert "protein123" in hits
    assert len(hits["protein123"]) == 1
    hit = hits["protein123"][0]
    assert hit.model_acc == "TIGR01234"
    assert hit.model_name == "TIGR01234"
    assert hit.source == "tigrfams"
    assert hit.model_description == ""
    assert hit.sequence_description == "desc"
    assert hit.description == "desc"


def test_parse_domtblout_preserves_description_text(tmp_path: Path) -> None:
    hmmscan_domtbl = tmp_path / "hmmscan.domtblout"
    hmmscan_domtbl.write_text(
        _domtbl_line(
            "N6_Mtase",
            "PF02384.9",
            "gene1",
            1e-50,
        ).replace("desc\n", "N-6 DNA methylase Type I core domain\n")
    )

    hmmscan_hits = parse_domtblout(hmmscan_domtbl, 1e-5, source="pfam")
    assert hmmscan_hits["gene1"][0].model_description == (
        "N-6 DNA methylase Type I core domain"
    )
    assert hmmscan_hits["gene1"][0].sequence_description == ""

    hmmsearch_domtbl = tmp_path / "hmmsearch.domtblout"
    hmmsearch_domtbl.write_text(
        "protein123 - 300 HsdM TIGR00497.1 100 1e-30 200.0 0.0 1 1 1e-40 1e-40 "
        "200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction enzyme M subunit\n"
    )

    hmmsearch_hits = parse_domtblout(
        hmmsearch_domtbl,
        1e-5,
        source="tigrfams",
        program="hmmsearch",
    )
    assert hmmsearch_hits["protein123"][0].model_description == ""
    assert hmmsearch_hits["protein123"][0].sequence_description == (
        "Type I restriction enzyme M subunit"
    )


def test_parse_domtblout_uses_model_fields_for_each_program(tmp_path: Path) -> None:
    hmmscan_domtbl = tmp_path / "hmmscan.domtblout"
    hmmscan_domtbl.write_text(
        "PfamTarget PF99999.7 100 protein_query - 300 1e-30 200.0 0.0 1 1 "
        "1e-40 1e-40 200.0 0.0 1 100 1 100 1 100 0.99 hmmscan target desc\n"
    )
    hmmscan_hit = parse_domtblout(hmmscan_domtbl, 1e-5, source="pfam")["protein_query"][0]
    assert hmmscan_hit.model_name == "PfamTarget"
    assert hmmscan_hit.model_acc == "PF99999"
    assert hmmscan_hit.model_description == "hmmscan target desc"

    hmmsearch_domtbl = tmp_path / "hmmsearch.domtblout"
    hmmsearch_domtbl.write_text(
        "sequence_target - 300 QueryHmm TIGR99999.3 100 1e-30 200.0 0.0 1 1 "
        "1e-40 1e-40 200.0 0.0 1 100 1 100 1 100 0.99 hmmsearch target desc\n"
    )
    hmmsearch_hit = parse_domtblout(
        hmmsearch_domtbl,
        1e-5,
        source="tigrfams",
        program="hmmsearch",
    )["sequence_target"][0]
    assert hmmsearch_hit.model_name == "QueryHmm"
    assert hmmsearch_hit.model_acc == "TIGR99999"
    assert hmmsearch_hit.model_description == ""
    assert hmmsearch_hit.sequence_description == "hmmsearch target desc"
