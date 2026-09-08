from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest

from mtase_motif.config import DbLayout
from mtase_motif.db.providers.rebase import RebaseProvider
import mtase_motif.db.providers.rebase as rebase_provider
from mtase_motif.motif_linking import _load_reference_catalog
from mtase_motif.util import MtaseMotifError


def _write_rebase_emboss_files(src: Path) -> None:
    (src / "emboss_e.txt").write_text("EcoRI GAATTC\n")
    (src / "emboss_r.txt").write_text(
        "\n".join(
            [
                "EcoRI",
                "Escherichia coli",
                "",
                "5(6)",
                "source",
                "suppliers",
                "0",
                "//",
                "",
            ]
        )
    )
    (src / "emboss_s.txt").write_text("# placeholder\n")


def _write_rebase_withref_file(src: Path) -> None:
    (src / "withref.txt").write_text(
        "<1>M.EcoEc67Dam\n"
        "<5>GATC\n"
        "<6>2(6)\n"
        "<1>M.Kpns9645Dam\n"
        "<5>GATC\n"
        "<6>?(6)\n"
        "<1>M.EcoTWDcm\n"
        "<5>CCWGG\n"
        "<6>2(5)\n"
    )


def test_parse_withref_extracts_exact_methylation_types(tmp_path: Path) -> None:
    _write_rebase_withref_file(tmp_path)

    rows = rebase_provider._parse_withref(tmp_path / "withref.txt")
    by_id = {row["enzyme_id"]: row for row in rows}

    assert by_id["M.EcoEc67Dam"]["recognition_seq_iupac"] == "GATC"
    assert by_id["M.EcoEc67Dam"]["methylation"] == "m6A"
    assert by_id["M.EcoEc67Dam"]["methylation_raw"] == "2(6)"
    assert by_id["M.Kpns9645Dam"]["methylation"] == "m6A"
    assert by_id["M.Kpns9645Dam"]["methylation_raw"] == "?(6)"
    assert by_id["M.EcoTWDcm"]["methylation"] == "m5C"
    assert all(row["methylation_source"] == "rebase_withref_exact" for row in rows)


def test_rebase_fetch_merges_withref_metadata_into_protein_map(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    _write_rebase_emboss_files(src)
    _write_rebase_withref_file(src)
    (src / "All_REBASE_Gold_Standards_Protein.txt").write_text(
        ">M.EcoEc67Dam GATC 278 aa\nMPEPTIDE\n"
        ">M.Kpns9645Dam GATC 278 aa\nMSECOND\n"
        ">M.EcoTWDcm CCWGG 472 aa\nMTHIRD\n"
    )

    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    provider = RebaseProvider(layout)
    provider.fetch(source=src)

    latest = sorted(path for path in layout.rebase_dir.iterdir() if path.is_dir())[-1]
    lines = (latest / "rebase_protein_map.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    rows = {
        row["protein_id"]: row
        for line in lines[1:]
        for row in [dict(zip(header, line.split("\t")))]
    }

    assert rows["M.EcoEc67Dam"]["methylation"] == "m6A"
    assert rows["M.EcoEc67Dam"]["methylation_raw"] == "2(6)"
    assert rows["M.Kpns9645Dam"]["methylation"] == "m6A"
    assert rows["M.Kpns9645Dam"]["methylation_raw"] == "?(6)"
    assert rows["M.EcoTWDcm"]["methylation"] == "m5C"
    assert all(
        row["methylation_source"] == "rebase_withref_exact" for row in rows.values()
    )
    status = provider.status()
    assert status["withref_present"] is True
    assert status["methylation_coverage"]["with_methylation"] == 3


def test_rebase_provider_fetch_and_index_smoke(tmp_path: Path) -> None:
    if shutil.which("mmseqs") is None and shutil.which("makeblastdb") is None:
        pytest.skip("mmseqs or makeblastdb required for indexing")

    src = tmp_path / "rebase_src"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "rebase_proteins.faa").write_text(
        ">EcoRI\nMSTNPKPQRK\n>EcoRI_dup\nMSTNPKPQRK\n>Other\nMAAA\n"
    )

    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    provider = RebaseProvider(layout)
    pm = provider.fetch(source=src)
    provider.index()

    versions = sorted([p for p in layout.rebase_dir.iterdir() if p.is_dir()])
    assert versions, "expected at least one rebase/<version> directory"
    latest = versions[-1]
    assert (latest / "rebase_enzymes.tsv").exists()
    assert (latest / "rebase_proteins.faa").exists()
    assert (latest / "rebase_protein_map.tsv").exists()
    assert (latest / "rebase_motif_proteins.faa").exists()
    assert (latest / "rebase_cluster_labels.tsv").exists()
    assert (latest / "manifest.json").exists()
    protein_map_lines = (latest / "rebase_protein_map.tsv").read_text().splitlines()
    assert protein_map_lines[0].startswith("protein_id\tenzyme_id\tmatched_name")
    assert any(line.startswith("EcoRI\tEcoRI\t") for line in protein_map_lines[1:])
    enzyme_lines = (latest / "rebase_enzymes.tsv").read_text().splitlines()
    enzyme_header = enzyme_lines[0].split("\t")
    enzyme_row = dict(zip(enzyme_header, enzyme_lines[1].split("\t")))
    assert enzyme_row["methylation"] == "m6A"
    assert enzyme_row["methylation_raw"] == "5(6)"
    motif_proteins = (latest / "rebase_motif_proteins.faa").read_text()
    assert ">EcoRI\n" in motif_proteins
    cluster_lines = (latest / "rebase_cluster_labels.tsv").read_text().splitlines()
    assert cluster_lines[0].startswith("protein_id\tcluster_id\trepresentative_id")
    assert any("\tGAATTC\tm6A\thigh\tdirect_duplicate_consensus\t" in line for line in cluster_lines[1:])
    assert any(url.endswith("/rebase_proteins.faa") for url in pm.urls)
    assert "Normalized proteins from rebase_proteins.faa" in (pm.notes or "")


def test_duplicate_cluster_blast_uses_configured_threads(monkeypatch, tmp_path: Path) -> None:
    motif_proteins = tmp_path / "motif_proteins.faa"
    motif_proteins.write_text(">EcoRI\nMSTNPKPQRK\n")
    calls: list[list[str]] = []

    class Proc:
        stdout = ""

    def fake_run_cmd(argv, **kwargs):
        calls.append(argv)
        return Proc()

    monkeypatch.setenv("MTASE_MOTIF_REBASE_CLUSTER_BLAST_THREADS", "3")
    monkeypatch.setattr(
        rebase_provider,
        "which",
        lambda name: "/usr/bin/makeblastdb" if name == "makeblastdb" else None,
    )
    monkeypatch.setattr(rebase_provider, "run_cmd", fake_run_cmd)

    hits = rebase_provider._blast_duplicate_cluster_representatives(
        pending_clusters=[
            {
                "cluster_id": "cluster1",
                "representative_id": "EcoRI_dup",
                "sequence": "MSTNPKPQRK",
                "cluster_size": "20",
            }
        ],
        motif_proteins_faa=motif_proteins,
        blastp_exe="/usr/bin/blastp",
    )

    assert hits == {}
    assert len(calls) == 2
    assert calls[0][0] == "/usr/bin/makeblastdb"
    assert "-in" in calls[0]
    argv = calls[1]
    assert argv[0] == "/usr/bin/blastp"
    assert "-db" in argv
    assert "-subject" not in argv
    assert argv[argv.index("-num_threads") + 1] == "3"


def test_download_remote_proteins_merges_multiple_sets(monkeypatch, tmp_path: Path) -> None:
    urls = (
        "ftp://ftp.neb.com/pub/rebase/All_REBASE_Gold_Standards_Protein.txt",
        "ftp://ftp.neb.com/pub/rebase/Other_methyltransferase_genes_Protein.txt",
    )
    payloads = {
        urls[0]: ">M.A\nMPEPTIDE\n>M.B\nMSEQ\n",
        urls[1]: ">M.B duplicate\nMSEQ\n>M.C\nMNEWSEQ\n",
    }

    def fake_download_url(url: str, dest: Path) -> None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(payloads[url])

    monkeypatch.setattr(rebase_provider, "REMOTE_PROTEIN_URLS", urls)
    monkeypatch.setattr(rebase_provider, "_download_url", fake_download_url)

    used_urls, note = rebase_provider._download_remote_proteins(tmp_path)

    proteins = tmp_path / "rebase_proteins.faa"
    text = proteins.read_text()
    assert used_urls == list(urls)
    assert note is not None and "3 unique sequences" in note
    assert text.count("\n>") == 2
    assert ">M.A\n" in text
    assert ">M.B\n" in text
    assert ">M.C\n" in text


def test_default_remote_protein_set_is_small_motif_labeled_gold_standard() -> None:
    assert rebase_provider.REMOTE_PROTEIN_URLS == (
        "https://rebase.neb.com/rebase/All_REBASE_Gold_Standards_Protein.txt",
    )


def test_rebase_provider_fetch_merges_multiple_local_protein_files(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "Type_II_methyltransferase_genes_Protein.txt").write_text(
        ">M.One\nMPEPTIDE\n>M.Two\nMSECOND\n"
    )
    (src / "Other_methyltransferase_genes_Protein.txt").write_text(
        ">M.One duplicate\nMPEPTIDE\n>M.Three\nMTHIRD\n"
    )

    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    provider = RebaseProvider(layout)
    pm = provider.fetch(source=src)

    versions = sorted([p for p in layout.rebase_dir.iterdir() if p.is_dir()])
    latest = versions[-1]
    proteins = (latest / "rebase_proteins.faa").read_text().splitlines()
    headers = [line for line in proteins if line.startswith(">")]

    assert len(headers) == 3
    assert headers == [">M.One", ">M.Two", ">M.Three"]
    assert any(url.endswith("Type_II_methyltransferase_genes_Protein.txt") for url in pm.urls)
    assert any(url.endswith("Other_methyltransferase_genes_Protein.txt") for url in pm.urls)
    assert "Merged 2 REBASE protein source files into 3 unique sequences" in (pm.notes or "")


def test_rebase_provider_stages_expanded_motif_linking_sets(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "All_REBASE_Gold_Standards_Protein.txt").write_text(
        ">M.Gold GATC 280 aa\nMPEPTIDE\n"
    )
    (src / "protein_mini_reg_seqs.txt").write_text(
        ">REBASE:M.Known EnzType:Type II methyltransferase RecSeq:CGAAG\nMKNOWN\n"
        ">REBASE:KnownR EnzType:Type III restriction enzyme RecSeq:CGAAG\nMRESTRICTION\n"
    )
    (src / "All_Type_III_M_subunit_genes_Protein.txt").write_text(
        ">M.TypeThree 600 aa\nMTYPEM\n"
    )
    (src / "All_Type_III_R_subunit_genes_Protein.txt").write_text(
        ">TypeThreeR\nMTYPER\n"
    )

    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    provider = RebaseProvider(layout)
    provider.fetch(source=src)

    latest = sorted(path for path in layout.rebase_dir.iterdir() if path.is_dir())[-1]
    expanded = latest / "expanded"
    characterized = (expanded / "characterized_mtases.faa").read_text()
    assert ">M.Known motif=CGAAG\n" in characterized
    assert "KnownR" not in characterized
    assert (expanded / "type_iii_m.faa").is_file()
    assert (expanded / "type_iii_r.faa").is_file()
    map_lines = (expanded / "characterized_mtase_map.tsv").read_text().splitlines()
    rows = list(csv.DictReader(map_lines, delimiter="\t"))
    assert rows[0]["protein_id"] == "M.Known"
    assert rows[0]["motif_iupac"] == "CGAAG"
    assert rows[0]["methylation"] == ""
    assert rows[0]["mod_position"] == ""
    assert rows[0]["metadata_match_state"] == "not_found"

    # Role-specific Type III files must not leak into the compact DB used for
    # ordinary whole-proteome candidate discovery.
    compact = (latest / "rebase_proteins.faa").read_text()
    assert ">M.Gold motif=GATC\n" in compact
    assert "TypeThree" not in compact


def test_characterized_map_propagates_exact_chemistry_and_position(tmp_path: Path) -> None:
    src = tmp_path / "source"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "withref.txt").write_text(
        "<1>M.FiveC\n<5>CCWGG\n<6>2(5)\n"
        "<1>M.FourC\n<5>TCTTC\n<6>2(4)\n"
        "<1>M.UnknownPosition\n<5>GATC\n<6>?(6)\n"
    )
    (src / "All_REBASE_Gold_Standards_Protein.txt").write_text(
        ">M.FiveC CCWGG\nMPEPTIDE\n"
    )
    (src / "characterized_mtases.faa").write_text(
        ">M.FiveC motif=CCWGG\nMPEPTIDE\n"
        ">M.FourC motif=TCTTC\nMSECOND\n"
        ">M.UnknownPosition motif=GATC\nMTHIRD\n"
        ">M.UnannotatedDam motif=GATC\nMFOURTH\n"
    )
    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    manifest = RebaseProvider(layout).fetch(source=src)
    latest = layout.rebase_dir / manifest.version
    map_path = latest / "expanded" / "characterized_mtase_map.tsv"
    with map_path.open() as handle:
        rows = {row["protein_id"]: row for row in csv.DictReader(handle, delimiter="\t")}

    for protein_id, chemistry in (("M.FiveC", "m5C"), ("M.FourC", "m4C")):
        assert rows[protein_id]["methylation"] == chemistry
        assert rows[protein_id]["mod_position"] == "2"
        assert rows[protein_id]["methylation_source"] == "rebase_withref_exact"
        assert rows[protein_id]["mod_position_source"] == "rebase_withref_exact"
        assert rows[protein_id]["metadata_match_state"] == "exact"
    assert rows["M.UnknownPosition"]["methylation"] == "m6A"
    assert rows["M.UnknownPosition"]["mod_position"] == ""
    assert rows["M.UnannotatedDam"]["methylation"] == ""
    assert rows["M.UnannotatedDam"]["mod_position"] == ""
    assert rows["M.UnannotatedDam"]["metadata_match_state"] == "not_found"
    assert any(artifact.path.endswith("expanded/characterized_mtase_map.tsv") for artifact in manifest.artifacts)
    catalog = _load_reference_catalog(latest / "expanded" / "characterized_mtases.faa", map_tsv=map_path)
    assert (catalog["M.FiveC"].methylation, catalog["M.FiveC"].mod_position) == ("m5C", "2")
    assert (catalog["M.FourC"].methylation, catalog["M.FourC"].mod_position) == ("m4C", "2")
    assert catalog["M.UnknownPosition"].mod_position == ""
    assert catalog["M.UnannotatedDam"].methylation == ""


def test_changed_motif_does_not_inherit_chemistry_in_expanded_or_compact_maps(tmp_path: Path) -> None:
    src = tmp_path / "source"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "emboss_e.txt").write_text("M.Changed GATC\n")
    (src / "emboss_r.txt").write_text("M.Changed\nSynthetic organism\n\n2(6)\nsource\nsuppliers\n0\n//\n")
    (src / "withref.txt").write_text("<1>M.Changed\n<5>GCGC\n<6>\n")
    (src / "All_REBASE_Gold_Standards_Protein.txt").write_text(">M.Changed GCGC\nMPEPTIDE\n")
    (src / "characterized_mtases.faa").write_text(">M.Changed motif=GCGC\nMPEPTIDE\n")
    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    manifest = RebaseProvider(layout).fetch(source=src)
    latest = layout.rebase_dir / manifest.version
    with (latest / "expanded" / "characterized_mtase_map.tsv").open() as handle:
        expanded = next(csv.DictReader(handle, delimiter="\t"))
    assert expanded["motif_iupac"] == "GCGC"
    assert expanded["methylation"] == ""
    assert expanded["mod_position"] == ""
    with (latest / "rebase_protein_map.tsv").open() as handle:
        compact = next(csv.DictReader(handle, delimiter="\t"))
    assert compact["methylation"] == ""
    assert compact["methylation_raw"] == ""
    assert compact["methylation_source"] == ""
    # Reindexing loads the staged enzyme table; it must not resurrect the old
    # 2(6) annotation by parsing raw metadata or filling from merged evidence.
    reloaded = rebase_provider._load_rebase_enzymes_tsv(latest / "rebase_enzymes.tsv")
    remapped = rebase_provider._build_rebase_protein_map(
        records=reloaded, proteins_faa=latest / "rebase_proteins.faa"
    )
    assert remapped[0]["methylation"] == ""
    assert remapped[0]["methylation_raw"] == ""
    catalog = _load_reference_catalog(latest / "rebase_proteins.faa", map_tsv=latest / "rebase_protein_map.tsv")
    assert catalog["M.Changed"].methylation == ""
    assert catalog["M.Changed"].mod_position == ""


@pytest.mark.parametrize(
    ("old_motif", "old_raw", "new_motif", "new_raw", "expected_chemistry"),
    [
        ("GATC", "2(6)", "GCGC", "", ""),
        ("GATC", "2(6)", "GCGC", "2(5)", "m5C"),
        ("GATC", "2(6)", "GCGC", "?(5)", "m5C"),
        ("TCTTC", "2(4)", "GAAGA", "", ""),
        ("", "2(6)", "GCGC", "", ""),
    ],
)
def test_compact_merge_replaces_motif_bound_metadata(
    tmp_path: Path, old_motif: str, old_raw: str, new_motif: str, new_raw: str,
    expected_chemistry: str,
) -> None:
    source = tmp_path / "withref.txt"
    source.write_text(f"<1>M.Synthetic\n<5>{old_motif}\n<6>{old_raw}\n")
    old = rebase_provider._parse_withref(source)
    old[0].update(mod_position="2", mod_position_source="old_source", mod_position_conflict="old_position_conflict",
                  methylation_conflict="old_chemistry_conflict")
    source.write_text(f"<1>M.Synthetic\n<5>{new_motif}\n<6>{new_raw}\n")
    new = rebase_provider._parse_withref(source)
    merged = rebase_provider._merge_rebase_records(old, new)[0]
    assert merged["recognition_seq_iupac"] == new_motif
    assert merged["methylation"] == expected_chemistry
    assert merged["methylation_raw"] == new_raw
    assert merged["methylation_source"] == ("rebase_withref_exact" if expected_chemistry else "")
    assert merged["methylation_conflict"] == ""
    for key in ("mod_position", "mod_position_source", "mod_position_conflict"):
        assert merged[key] == ""


def test_compact_merge_does_not_use_motifless_metadata_or_erase_same_motif_support(tmp_path: Path) -> None:
    source = tmp_path / "withref.txt"
    source.write_text("<1>M.Synthetic\n<5>CCWGG\n<6>2(5)\n")
    original = rebase_provider._parse_withref(source)
    for later_motif, later_raw in (("", "2(4)"), ("CCWGG", "")):
        source.write_text(f"<1>M.Synthetic\n<5>{later_motif}\n<6>{later_raw}\n")
        merged = rebase_provider._merge_rebase_records(original, rebase_provider._parse_withref(source))[0]
        assert merged["recognition_seq_iupac"] == "CCWGG"
        assert merged["methylation"] == "m5C"
        assert merged["methylation_raw"] == "2(5)"
        assert merged["methylation_conflict"] == ""


def test_compact_merge_new_motif_conflict_does_not_restore_old_raw(tmp_path: Path) -> None:
    source = tmp_path / "withref.txt"
    source.write_text("<1>M.Synthetic\n<5>GATC\n<6>2(6)\n")
    original = rebase_provider._parse_withref(source)
    source.write_text("<1>M.Synthetic\n<5>CCWGG\n<6>\n")
    incoming = rebase_provider._parse_withref(source)
    incoming[0]["methylation_conflict"] = "source_one=m5C;source_two=m4C"
    merged = rebase_provider._merge_rebase_records(original, incoming)
    path = tmp_path / "enzymes.tsv"
    rebase_provider._write_rebase_enzymes_tsv(path, merged)
    reloaded = rebase_provider._load_rebase_enzymes_tsv(path)
    assert reloaded[0]["methylation"] == ""
    assert reloaded[0]["methylation_raw"] == ""
    assert reloaded[0]["methylation_conflict"] == incoming[0]["methylation_conflict"]


def test_characterized_map_does_not_borrow_alias_rc_or_conflicting_metadata(tmp_path: Path) -> None:
    records_path = tmp_path / "withref.txt"
    records_path.write_text(
        "<1>M.Reverse\n<5>TCTTC\n<6>2(4)\n"
        "<1>M.Other\n<5>CCWGG\n<6>2(5)\n"
        "<1>M.Conflict\n<5>CCWGG\n<6>2(5)\n"
        "<1>M.Conflict\n<5>CCWGG\n<6>2(4)\n"
        "<1>M.PosConflict\n<5>CCWGG\n<6>1(5)\n"
        "<1>M.PosConflict\n<5>CCWGG\n<6>2(5)\n"
        "<1>M.MultiPosition\n<5>CCWGG\n<6>1(5),2(5)\n"
        "<1>M.MultiPosition\n<5>CCWGG\n<6>2(5)\n"
        "<1>M.Mismatch\n<5>GATC\n<6>2(6)\n"
    )
    records = rebase_provider._parse_withref(records_path)
    records[1]["names"] = "M.Other,M.Alias"
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(
        ">M.Reverse motif=GAAGA\nMPEPTIDE\n"
        ">M.Alias motif=CCWGG\nMSECOND\n"
        ">M.Conflict motif=CCWGG\nMTHIRD\n"
        ">M.PosConflict motif=CCWGG\nMFOURTH\n"
        ">M.MultiPosition motif=CCWGG\nMFIFTH\n"
        ">M.Mismatch motif=GCGC\nMSIXTH\n"
    )
    output = tmp_path / "map.tsv"
    rebase_provider._write_characterized_mtase_map(output, proteins, records=records)
    with output.open() as handle:
        rows = {row["protein_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    for name in ("M.Reverse", "M.Alias", "M.Conflict", "M.Mismatch"):
        assert rows[name]["methylation"] == ""
        assert rows[name]["mod_position"] == ""
        assert rows[name]["methylation_raw"] == ""
    assert rows["M.Reverse"]["metadata_match_state"] == "reverse_complement_only"
    assert rows["M.Alias"]["metadata_match_state"] == "not_found"
    assert rows["M.Mismatch"]["metadata_match_state"] == "motif_mismatch"
    assert "m5C" in rows["M.Conflict"]["methylation_conflict"]
    assert "m4C" in rows["M.Conflict"]["methylation_conflict"]
    assert rows["M.PosConflict"]["methylation"] == "m5C"
    assert rows["M.PosConflict"]["mod_position"] == ""
    assert rows["M.PosConflict"]["methylation_raw"] == ""
    assert "1(5)" in rows["M.PosConflict"]["mod_position_conflict"]
    assert "2(5)" in rows["M.PosConflict"]["mod_position_conflict"]
    assert rows["M.MultiPosition"]["methylation"] == "m5C"
    assert rows["M.MultiPosition"]["mod_position"] == ""
    assert rows["M.MultiPosition"]["methylation_raw"] == ""
    catalog = _load_reference_catalog(proteins, map_tsv=output)
    assert catalog["M.Reverse"].mod_position == ""
    assert catalog["M.Reverse"].metadata_match_state == "reverse_complement_only"
    assert catalog["M.Conflict"].methylation == ""
    assert catalog["M.Conflict"].methylation_conflict
    assert catalog["M.PosConflict"].mod_position == ""
    assert catalog["M.PosConflict"].mod_position_conflict


def test_rebase_protein_map_uses_motif_from_protein_header(tmp_path: Path) -> None:
    raw = tmp_path / "All_REBASE_Gold_Standards_Protein.txt"
    proteins = tmp_path / "rebase_proteins.faa"
    raw.write_text(
        ">M.Kpn443I   GTGANNNNNNNTGG  507 aa\n"
        "MPEPTIDE\n"
        ">M.SenTFI   CAGAG  652 aa\n"
        "MSECOND\n"
    )

    count = rebase_provider._normalize_rebase_proteins(raw, proteins)
    rows = rebase_provider._build_rebase_protein_map(records=[], proteins_faa=proteins)

    assert count == 2
    assert ">M.Kpn443I motif=GTGANNNNNNNTGG" in proteins.read_text()
    assert {
        row["protein_id"]: (row["motif_iupac"], row["mapping_method"])
        for row in rows
    } == {
        "M.Kpn443I": ("GTGANNNNNNNTGG", "protein_header"),
        "M.SenTFI": ("CAGAG", "protein_header"),
    }


def test_rebase_protein_header_parser_ignores_descriptions(tmp_path: Path) -> None:
    raw = tmp_path / "Other_methyltransferase_genes_Protein.txt"
    proteins = tmp_path / "rebase_proteins.faa"
    raw.write_text(">M.Unknown hypothetical protein 507 aa\nMPEPTIDE\n")

    rebase_provider._normalize_rebase_proteins(raw, proteins)
    rows = rebase_provider._build_rebase_protein_map(records=[], proteins_faa=proteins)

    assert proteins.read_text().startswith(">M.Unknown\n")
    assert rows == []


def test_rebase_provider_fetch_maps_header_only_motifs(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "All_REBASE_Gold_Standards_Protein.txt").write_text(
        ">M.Kpn443I   GTGANNNNNNNTGG  507 aa\nMPEPTIDE\n"
    )

    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    provider = RebaseProvider(layout)
    provider.fetch(source=src)

    latest = sorted([p for p in layout.rebase_dir.iterdir() if p.is_dir()])[-1]
    protein_map = (latest / "rebase_protein_map.tsv").read_text()
    assert "M.Kpn443I\tM.Kpn443I\tM.Kpn443I\tGTGANNNNNNNTGG\t\t\tprotein_header" in protein_map


def test_rebase_provider_prefers_canonical_protein_fasta_when_present(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    _write_rebase_emboss_files(src)
    (src / "rebase_proteins.faa").write_text(">Canonical\nMPEPTIDE\n")
    (src / "Type_II_methyltransferase_genes_Protein.txt").write_text(">Ignored\nMOTHER\n")

    layout = DbLayout(db_dir=tmp_path / "db")
    layout.ensure_dirs()
    provider = RebaseProvider(layout)
    pm = provider.fetch(source=src)

    versions = sorted([p for p in layout.rebase_dir.iterdir() if p.is_dir()])
    latest = versions[-1]
    text = (latest / "rebase_proteins.faa").read_text()

    assert text == ">Canonical\nMPEPTIDE\n"
    assert any(url.endswith("/rebase_proteins.faa") for url in pm.urls)
    assert not any(url.endswith("Type_II_methyltransferase_genes_Protein.txt") for url in pm.urls)
    assert "Normalized proteins from rebase_proteins.faa" in (pm.notes or "")


def test_pick_emboss_files_rejects_mixed_release_suffixes(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    (src / "emboss_e.001").write_text("EcoRI GAATTC\n")
    (src / "emboss_r.002").write_text("EcoRI\n")
    (src / "emboss_s.001").write_text("# placeholder\n")

    with pytest.raises(MtaseMotifError, match="coherent release"):
        rebase_provider._pick_emboss_files(src)


def test_pick_emboss_files_prefers_latest_complete_numeric_release(tmp_path: Path) -> None:
    src = tmp_path / "rebase_src"
    src.mkdir()
    for suffix in ("001", "002"):
        (src / f"emboss_e.{suffix}").write_text("EcoRI GAATTC\n")
        (src / f"emboss_r.{suffix}").write_text("EcoRI\n")
        (src / f"emboss_s.{suffix}").write_text("# placeholder\n")

    emboss_e, emboss_r, emboss_s, version = rebase_provider._pick_emboss_files(src)

    assert emboss_e.name == "emboss_e.002"
    assert emboss_r.name == "emboss_r.002"
    assert emboss_s.name == "emboss_s.002"
    assert version == "002"
