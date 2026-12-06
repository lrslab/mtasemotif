"""Check mtase-motif against the frozen main panel, decoy trials and Table 4.

Run in an environment with mtasemotif installed:
    python benchmarks/replay_reference_depth.py manuscript --out results/v050-replay
The input directory is the manuscript archive containing results/. Only the
two small verification tables and summary are written to the output directory.
"""
import argparse
import csv
import hashlib
import json
import math
import tempfile
from collections import defaultdict
from pathlib import Path

from mtase_motif import __version__
from mtase_motif.motif_linking import reverse_link_known_motifs

DEPTHS = (1, 2, 3, 5, 10, 41, 250)


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def check(actual, expected, context):
    if actual != expected:
        raise ValueError(f"{context}: expected {expected!r}, got {actual!r}")


def panel_reference_scores(path, labeled_targets):
    """Independent calculation from raw HSPs for the displayed panel rows."""
    best = {}
    for row in read_rows(path):
        pair = row["query"], row["target"]
        score = (float(row["bits"]), -float(row["evalue"]), float(row["qcov"]),
                 float(row["tcov"]), float(row["pident"]))
        if pair not in best or score > best[pair]:
            best[pair] = score
    scores = defaultdict(dict)
    for (query, target), (bits, neg_evalue, qcov, tcov, pident) in best.items():
        if target in labeled_targets and -neg_evalue <= 1e-5 and qcov >= 50 and tcov >= 50 and pident >= 30:
            scores[query][target] = bits
    return scores


def replay(root, out):
    results = root / "results"
    audit = results / "mechanism_functional_audit_20261018"
    followup = results / "depth_strata_followup_20261128"
    manifest = json.loads((audit / "input_manifest.json").read_text())
    for name, record in manifest.items():
        check(hashlib.sha256((audit / name).read_bytes()).hexdigest(), record["sha256"], name)
    design = json.loads((audit / "inputs/design.json").read_text())
    events = json.loads((audit / "inputs/observations.json").read_text())
    truth = json.loads((audit / "inputs/historical_truth.json").read_text())
    sources = {e["event_id"]: set(e["exact_predicted_source_ids"]) for e in truth["events"]}
    panel = {(r["condition"], r["event_id"], r["depth"]): r
             for r in read_rows(followup / "depth_restricted_panel.tsv")}
    trials = defaultdict(list)
    for trial in read_rows(results / "decoy_motif_control_20261112/decoy_trials.tsv"):
        trials[trial["condition"], trial["sample_id"]].append(trial)
    minima = {(r["condition"], r["sample_id"], r["decoy"]): int(r["min_compatible_rank"] or 0)
              for r in read_rows(followup / "depth_restricted_decoy_trials.tsv")}
    types = {r["node"]: r["system_type"]
             for r in read_rows(results / "rebase_type_gradient_20261112/query_system_type.tsv")}
    library = [int(r["compatible_competition_rank"])
               for r in read_rows(results / "rebase_reference_order_20261005/per_query.tsv")
               if r["outcome"] == "lower_compatible" and types[r["node"]] in {"Type II", "Type IIG", "Type III"}]
    check(len(library), 203, "library opportunities")
    recovery = defaultdict(int)
    linked = defaultdict(int)
    totals = defaultdict(int)
    panel_rows = []
    verified_trials = verified_linked_depths = verified_d1_limits = 0
    verified_panel_depths = 0
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        for condition, settings in design["conditions"].items():
            labeled_targets = {r["protein_id"] for r in read_rows(audit / settings["references"])
                               if r["motif_iupac"].strip("N")}
            for sample in settings["samples"]:
                sid = sample["sample_id"]
                scores = panel_reference_scores(audit / sample["raw_hits"], labeled_targets)
                observations = [e for e in events if e["sample_id"] == sid]
                controls = trials[condition, sid]
                known = [{**{k: e[k] for k in ("motif_iupac", "methylation", "mod_position")},
                          "known_motif_id": e["event_id"], "source": "panel"} for e in observations]
                for motif in sorted({t["decoy"] for t in controls}):
                    known.append(dict(motif_iupac=motif, methylation="", mod_position="",
                                      known_motif_id=motif, source="decoy"))
                write_rows(work / "known.tsv", known)
                totals[condition] += sum(t["decoy_set"] == "D1" for t in controls)
                for depth in (None, *DEPTHS):
                    label = str(depth) if depth is not None else "unrestricted"
                    rows = reverse_link_known_motifs(
                        known_motifs_tsv=work / "known.tsv", candidates_tsv=audit / sample["candidates"],
                        calls_by_id={}, characterized_search_tsv=audit / sample["raw_hits"],
                        characterized_proteins_faa=audit / settings["reference_sequences"],
                        characterized_map_tsv=audit / settings["references"],
                        type_iii_m_search_tsv=None, type_iii_r_search_tsv=None, gff_path=None,
                        out_tsv=work / "links.tsv", max_depth=depth,
                    )
                    first = {r["known_motif_id"]: r for r in rows if r["rank"] == "1"}
                    for r in rows:
                        if r["source"] != "panel" or not r["candidate_id"]:
                            continue
                        pool = scores[r["candidate_id"]]
                        bits = pool[r["reference_target_id"]]
                        context = (condition, sid, r["known_motif_id"], r["candidate_id"], label)
                        check(int(r["reference_competition_rank"]), 1 + sum(v > bits for v in pool.values()), context)
                        if not math.isclose(float(r["reference_bits_gap"]), max(pool.values()) - bits, abs_tol=1e-6):
                            raise ValueError(f"Panel bitscore gap at {context}")
                        verified_panel_depths += 1
                    for e in observations:
                        eid = e["event_id"]
                        row = first[eid]
                        ids = json.loads(row["primary_candidate_ids_json"])
                        archived = panel[condition, eid, label]
                        check(";".join(ids), archived["primary_ids"], (condition, eid, label))
                        found = int(bool(sources[eid].intersection(ids)))
                        check(found, int(archived["source_recovered"]), (condition, eid, "source", label))
                        recovery[condition, depth] += found
                        panel_rows.append(dict(condition=condition, event=eid, depth=label,
                                               primary_ids=";".join(ids), recovered=found,
                                               reference_competition_rank=row["reference_competition_rank"],
                                               reference_bits_gap=row["reference_bits_gap"]))
                    for t in controls:
                        motif = t["decoy"]
                        row = first[motif]
                        ids = json.loads(row["primary_candidate_ids_json"])
                        context = (condition, sid, motif, label)
                        if depth is None:
                            check(";".join(ids), t["early_max_ids"], context)
                            check(row["reference_competition_rank"], t["compatible_rank"], context)
                            if ids:
                                if not math.isclose(float(row["reference_bits_gap"]), float(t["bits_gap"]), abs_tol=1e-6):
                                    raise ValueError(f"Bitscore gap at {context}")
                                verified_linked_depths += 1
                            else:
                                check(row["reference_bits_gap"], "", context)
                            verified_trials += 1
                        if t["decoy_set"] == "D1" and depth is not None:
                            shallowest = minima[condition, sid, motif]
                            check(bool(ids), 0 < shallowest <= depth, context)
                            linked[condition, depth] += bool(ids)
                            verified_d1_limits += 1
    expected = {int(r["depth"]): r for r in read_rows(followup / "depth_restricted_rule.tsv")
                if r["depth"].isdigit()}
    table = []
    for depth in DEPTHS:
        lib = sum(rank <= depth for rank in library)
        check(lib, int(expected[depth]["library_opportunities_reached"]), (depth, "library"))
        for cond, tag in (("C0_common", "retained"), ("C1_exact", "excluded")):
            for value, field in [(recovery[cond, depth], "panel_recovered"), (totals[cond], "decoy_trials"),
                                 (linked[cond, depth], "decoy_links_depth_rule")]:
                check(value, int(expected[depth][f"{field}_{tag}"]), (depth, cond, field))
        cond = "C1_exact"
        table.append(dict(depth=depth, main_panel_of_11=recovery[cond, depth], library_of_203=lib,
                          decoy_links=linked[cond, depth], decoy_trials=totals[cond],
                          decoy_percent=round(100 * linked[cond, depth] / totals[cond], 2)))
    out.mkdir(parents=True, exist_ok=True)
    write_rows(out / "panel_comparison.tsv", panel_rows)
    write_rows(out / "table4.tsv", table)
    summary = dict(version=__version__, frozen_inputs=len(manifest), panel_primary_sets=len(panel_rows),
                   displayed_panel_ranks_and_gaps=verified_panel_depths,
                   unrestricted_decoy_primary_sets=verified_trials, linked_decoy_ranks_and_gaps=verified_linked_depths,
                   depth_limited_d1_trials=verified_d1_limits, table4_depths=len(table))
    (out / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manuscript_root", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    replay(args.manuscript_root, args.out)
