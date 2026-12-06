"""Score held-out size transfer and verify the archived v75 evidence."""

from collections import defaultdict
import json

import numpy as np

from examples.v64_rate_audit import output_json, sha256, stream_rows
from examples.v70_live_detuning import read_json
from examples.v74_birth_crossover import FORECASTS
from examples.v74_crossover_summary import birth_effects, plot_results, primary_cells, summarize
from examples.v75_crossover_rates import loss_manifest, read_birth_records, snapshot_hashes, verify_forecast
from examples.v75_crossover_transfer import artifact, load_checkpoints


CELL_FIELDS = ("center", "geometry", "radial_step", "origin_width", "origin_scale")


def evidence(output, source, loss_hash):
    forecasts, freeze_hash = verify_forecast(output, source, loss_hash)
    evaluated, evaluation_hashes = read_birth_records(output, "evaluate", freeze_hash, source)
    receipts = []
    for key, arm, _ in source:
        label = (*key, arm["scale"])
        receipts.append(birth_effects(key, arm, forecasts[label], evaluated[label]))
    return receipts, freeze_hash, evaluation_hashes


def score_cells(receipts, spec):
    cohorts = defaultdict(list)
    for row in receipts:
        cohorts[tuple(row[key] for key in CELL_FIELDS)].append(row)
    seeds = spec["fresh_seeds"]
    draws = np.vstack((np.arange(seeds), np.random.default_rng(spec["bootstrap_seed"]).integers(
        seeds, size=(spec["bootstrap_draws"], seeds))))
    return [{**dict(zip(CELL_FIELDS, key)), **summarize(group, draws, seeds, spec["birth_width_grid"])}
            for key, group in sorted(cohorts.items())]


def primary_scores(cells, spec):
    cohorts = primary_cells(cells)
    expected = {(c, w) for c in spec["new_centers"] for w in spec["widths"]}
    if len(cohorts) != len(expected) or {(r["center"], r["origin_width"]) for r in cohorts} != expected:
        raise ValueError("A primary crossover cohort is missing")
    scores = {}
    for name in FORECASTS:
        calls = []
        for row in cohorts:
            exact = row["responses"]["exact_birth"]
            predicted = row["responses"][name]
            correct_status = exact["supported"] == predicted["supported"]
            correct_bracket = row["forecast_matches"][name] if exact["supported"] else None
            calls.append({"center": row["center"], "origin_width": row["origin_width"],
                          "exact_supported": exact["supported"], "forecast_supported": predicted["supported"],
                          "classification_match": correct_status, "supported_bracket_match": correct_bracket,
                          "transfer_match": correct_status and correct_bracket is not False})
        scores[name] = {"classification_matches": sum(r["classification_match"] for r in calls),
                        "supported_bracket_matches": sum(r["supported_bracket_match"] is True for r in calls),
                        "matches": sum(r["transfer_match"] for r in calls), "cohorts": calls}
    return {"cohorts": len(cohorts), "exact_supported": sum(r["responses"]["exact_birth"]["supported"] for r in cohorts),
            "forecasts": scores}


def assess(output, receipts, spec, counts, loss_record, loss_hash, freeze_hash, evaluations):
    cells = score_cells(receipts, spec)
    return {**snapshot_hashes(output), "fixed_deletion_manifest_sha256": loss_hash,
            "frozen_forecast_sha256": freeze_hash, "evaluation_sha256": evaluations,
            "receipts_sha256": sha256(artifact(output, "receipts.jsonl")), "checkpoint_counts": counts,
            "fixed_deletion_profiles": loss_record["profile_count"],
            "max_loss_rate_difference": loss_record["max_loss_rate_difference"],
            "primary": primary_scores(cells, spec), "cells": cells}


def report(output, source, spec, counts, loss_record, loss_hash):
    receipts, freeze_hash, evaluations = evidence(output, source, loss_hash)
    path = artifact(output, "receipts.jsonl")
    temporary = path.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as stream:
        for row in receipts:
            stream.write(json.dumps(row, allow_nan=False) + "\n")
    temporary.replace(path)
    result = assess(output, receipts, spec, counts, loss_record, loss_hash, freeze_hash, evaluations)
    plot_results(result["cells"], spec, output, destination=artifact(output, "birth_width_crossover.png"))
    output_json(artifact(output, "results.json"), result)
    for cell in primary_cells(result["cells"]):
        print(cell["center"], cell["origin_width"], "crossing estimates",
              {name: (curve["bracket"], curve["crossing"]["estimate"], curve["supported"])
               for name, curve in cell["responses"].items()}, flush=True)
    print("v75 transfer matches:", {name: score["matches"] for name, score in result["primary"]["forecasts"].items()},
          flush=True)


def audit_transfer(output):
    source, spec, counts = load_checkpoints(output)
    loss_record, loss_hash = loss_manifest(output, source)
    receipts, freeze_hash, evaluations = evidence(output, source, loss_hash)
    if receipts != list(stream_rows(artifact(output, "receipts.jsonl"))):
        raise ValueError("The v75 receipts differ from the frozen rates and live evaluations")
    result = assess(output, receipts, spec, counts, loss_record, loss_hash, freeze_hash, evaluations)
    if result != read_json(artifact(output, "results.json")):
        raise ValueError("The v75 held-out crossover scores do not reproduce")
    return spec, result
