"""Prepare fresh Fraymus ring histories and score a frozen challenger."""

import argparse
from collections import defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np

from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import GRID, STIFFNESS, TIME
from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256, stream_rows, unpack_state
from examples.v65_elastic_shift import estimate
from examples.v70_live_detuning import ANGLES, FIELDS, GEOMETRY_KEYS, HELDOUT_SEED, START_OFFSET, digest, observe_walk, read_json
from examples.v72_channel_attribution import canonical_transport, keys_for
from examples.v73_birth_swaps import birth_link
from examples.v74_birth_crossover import rate_cells
from examples.v74_crossover_summary import correlations, reversal
from examples.v75_crossover_rates import (
    advance, freeze_json, load_loss_group, loss_manifest, path_for, profile_requests, snapshot_hashes, verify_forecast,
)
from examples.v75_crossover_summary import CELL_FIELDS, audit_transfer, evidence
from examples.v75_crossover_transfer import CAPTURE_SEED, artifact, load_checkpoints, protocol
from fraymus.live_growth import birth


DATA = Path(__file__).resolve().parent / "data"
CENTERS = (197, 557, 581)
BOOTSTRAP_SEED = 7602
FORECASTS = ("finite", "candidate")
PREDICTIONS = "challenge_predictions.jsonl"
SUBMISSION = "challenge_submission.json"


def capture_one(job):
    seed, walk = job
    return observe_walk(walk, checkpoint_only=True, seed_base=seed, keep_prefix=True)


def prepare(output, *, seed, workers, banded, smoke):
    if seed < 0 or seed in (HELDOUT_SEED, CAPTURE_SEED, BOOTSTRAP_SEED):
        raise ValueError("Use a nonnegative seed family distinct from the development walks and challenge bootstrap")
    output.mkdir(parents=True, exist_ok=True)
    spec = protocol(banded, DATA / "v74_birth_crossover")
    spec.update(new_centers=list((21, 43) if smoke else CENTERS),
                fresh_seeds=6 if smoke else 32, capture_seed=seed,
                bootstrap_seed=BOOTSTRAP_SEED, bootstrap_draws=200 if smoke else 6000,
                challenge="smoke" if smoke else "held-out geometry correction",
                primary="full-shift main autonomous and uniform hopping, counting identical uniform arms once")
    binding = freeze_json(artifact(output, "protocol.json"), spec)
    target = artifact(output, "checkpoints.jsonl")
    if not target.exists():
        histories = prepare_rings(tuple(c + START_OFFSET for c in spec["new_centers"]))
        jobs = []
        for center, geometry, width, replicate in product(spec["new_centers"], GEOMETRY_KEYS, spec["widths"],
                                                          range(spec["fresh_seeds"])):
            angle = ANGLES[geometry]
            phases, initial = histories[angle, geometry[1]]
            meta = dict(zip(FIELDS, (center, *geometry, width, replicate)), protocol_sha256=binding)
            jobs.append((seed, (meta, angle, phases, initial[center + START_OFFSET])))
        run_jobs(jobs, capture_one, target, workers, "fresh paired challenge walks")
    _, _, counts = load_checkpoints(output)
    print(f"Retained {counts['eligible']} of {counts['attempted']} walk arms.", flush=True)
    advance(output, spec, workers, banded, "loss")
    advance(output, spec, workers, banded, "forecast")


def preflight(output):
    source, spec, counts = load_checkpoints(output)
    loss, loss_hash = loss_manifest(output, source)
    forecasts, forecast_hash = verify_forecast(output, source, loss_hash)
    hashes = {**snapshot_hashes(output), "loss_manifest_sha256": loss_hash, "forecast_manifest_sha256": forecast_hash}
    return source, spec, counts, loss, hashes, forecasts


def file_model(path):
    module_spec = spec_from_file_location("fraymus_challenger", path)
    if module_spec is None or module_spec.loader is None:
        raise ValueError("The predictor must be a Python file with a predict(row) function")
    module = module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    if not callable(getattr(module, "predict", None)):
        raise ValueError("The model must define a callable predict(row)")
    return module.predict


def prediction_inputs(output, source, spec, forecasts):
    banded = spec["target_solver"] == "symmetric banded"
    histories = prepare_rings(tuple(sorted({p["size"] for _, _, p in source})))
    requests = profile_requests(source)
    binding = digest(snapshot_hashes(output))
    for geometry in GEOMETRY_KEYS:
        profiles = load_loss_group(path_for(output, geometry, "loss"), binding, requests, geometry)
        angle, step = ANGLES[geometry], geometry[1]
        uniform = geometry[0] == UNIFORM
        phases, prepared_states = histories[angle, step]
        for key, arm, point in source:
            if key[1:3] != geometry:
                continue
            label = (*key, arm["scale"])
            pkey, lkey = keys_for(key, point)
            states = prepared_states[point["size"]], unpack_state(point["state"])
            grown = tuple(birth(state, phases, angle, step, TIME, STIFFNESS, GRID, running=True) for state in states)
            p, l = profiles[pkey], profiles[lkey]
            f = forecasts[label]
            args = (states[0], phases, angle, step, uniform, banded)
            yield {"checkpoint_id": digest(label), "key": label, "widths": tuple(spec["birth_width_grid"]),
                   "origin_width": key[3], "uniform": uniform, "prepared": states[0], "live": states[1],
                   "grown_prepared": grown[0], "grown_live": grown[1],
                   "prepared_profile": p["source"], "live_profile": l["source"],
                   "deletions": tuple(np.asarray(rate_cells(r, key[3])["loss_by_mode"]) for r in (p, l)),
                   "mode_pairing": canonical_transport(p["source"], l["source"]),
                   "prepared_probability": np.asarray(f["probability_at_prepared_cost"]),
                   "finite_cost": np.asarray(f["finite"]), "prepared_link": lambda args=args: birth_link(*args)}


def valid_curve(values, base, size):
    array = np.asarray(values, dtype=float)
    origin = np.asarray(base)
    if (array.shape != (size,) or not np.isfinite(array).all() or
            np.any(origin + array < -1e-12) or np.any(origin + array > 1 + 1e-12)):
        raise ValueError("Return seven finite responses with implied birth probabilities between zero and one")
    return array


def freeze_predictions(output, model_file):
    if (output / SUBMISSION).exists() or any(output.glob("fraymus_v75_evaluate_*.jsonl")):
        raise ValueError("Predictions already frozen or live targets present. Use a separate prepared run for another model.")
    source, spec, _, _, hashes, forecasts = preflight(output)
    model_hash = sha256(model_file) if model_file else None
    widths = spec["birth_width_grid"]
    if model_file:
        model = file_model(model_file)
        curves = ((row["checkpoint_id"], valid_curve(model(row), row["prepared_probability"], len(widths)))
                  for row in prediction_inputs(output, source, spec, forecasts))
    else:
        curves = ((digest(key), row["finite"]) for key, row in sorted(forecasts.items()))
    path = output / PREDICTIONS
    temporary = path.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as stream:
        for identifier, curve in curves:
            for width, value in zip(widths, curve):
                record = {"checkpoint_id": identifier, "birth_width": width, "predicted_birth_response": float(value)}
                stream.write(json.dumps(record, allow_nan=False) + "\n")
    if model_file and sha256(model_file) != model_hash:
        raise ValueError("The predictor source changed during submission")
    temporary.replace(path)
    manifest = {**hashes, "model": model_file.name if model_file else "finite-cost baseline",
                "model_sha256": model_hash, "predictions_sha256": sha256(path), "checkpoints": len(forecasts)}
    freeze_json(output / SUBMISSION, manifest)
    print(f"Locked predictions for {len(forecasts)} checkpoints.", flush=True)


def load_submission(output, hashes, forecasts, widths):
    submission = read_json(output / SUBMISSION)
    path = output / PREDICTIONS
    if (any(submission[key] != value for key, value in hashes.items()) or
            submission["predictions_sha256"] != sha256(path) or submission["checkpoints"] != len(forecasts)):
        raise ValueError("The frozen submission or its inputs changed")
    predictions = {}
    for row in stream_rows(path):
        key = row["checkpoint_id"], row["birth_width"]
        if key in predictions:
            raise ValueError("A checkpoint-width prediction repeats")
        predictions[key] = row["predicted_birth_response"]
    curves = {}
    for key, row in forecasts.items():
        values = [predictions.pop((digest(key), w)) for w in widths]
        curves[key] = valid_curve(values, row["probability_at_prepared_cost"], len(widths))
    if predictions:
        raise ValueError("The submission contains predictions outside the frozen checkpoint grid")
    return curves, submission


def nan_mean(values, *, axis):
    count = np.isfinite(values).sum(axis=axis)
    total = np.nansum(values, axis=axis)
    return np.divide(total, count, out=np.full_like(total, np.nan), where=count > 0)


def score_cohorts(receipts, submitted, spec):
    groups = defaultdict(list)
    for row in receipts:
        groups[tuple(row[name] for name in CELL_FIELDS)].append(row)
    seeds, grid = spec["fresh_seeds"], spec["birth_width_grid"]
    draws = np.vstack((np.arange(seeds), np.random.default_rng(spec["bootstrap_seed"]).integers(
        seeds, size=(spec["bootstrap_draws"], seeds))))
    cells, primary_errors = [], defaultdict(list)
    for key, rows in sorted(groups.items()):
        indices = [row["replicate"] for row in rows]
        gap = np.full(seeds, np.nan)
        gap[indices] = [row["gap_change"] for row in rows]
        responses = {name: np.full((seeds, len(grid)), np.nan) for name in (*FORECASTS, "exact_birth")}
        for name in ("finite", "exact_birth"):
            responses[name][indices] = [row[name] for row in rows]
        c, geometry, step, origin, scale = key
        responses["candidate"][indices] = [submitted[c, geometry, step, origin, seed, scale] for seed in indices]
        crossings = {name: reversal(correlations(gap, values, draws), grid) for name, values in responses.items()}
        exact = crossings["exact_birth"]
        matches = {name: (crossings[name]["supported"] == exact["supported"] and
                          (not exact["supported"] or crossings[name]["bracket"] == exact["bracket"]))
                   for name in FORECASTS}
        mse = np.array([nan_mean(np.mean((responses[name] - responses["exact_birth"])**2, axis=1)[draws], axis=1)
                        for name in FORECASTS])
        rmse = 100 * np.sqrt(mse)
        group = None
        if scale == 1.0:
            if (geometry, step) == PRIMARY_GEOMETRY:
                group = "main_autonomous"
            elif geometry == UNIFORM:
                group = "uniform_hopping"
        if group:
            primary_errors[group].append(mse)
        cells.append({**dict(zip(CELL_FIELDS, key)), "count": len(rows), "primary_group": group,
                      "responses": crossings, "correct_calls": matches,
                      "rmse_pp": {name: estimate(values) for name, values in zip(FORECASTS, rmse)},
                      "rmse_improvement_pp": estimate(rmse[0] - rmse[1])})
    primary = {}
    expected = set(product(spec["new_centers"], spec["widths"]))
    for group in ("main_autonomous", "uniform_hopping"):
        eligible = [row for row in cells if row["primary_group"] == group]
        if {(row["center"], row["origin_width"]) for row in eligible} != expected:
            raise ValueError(f"A {group} cohort has no eligible checkpoints")
        rmse = 100 * np.sqrt(nan_mean(np.asarray(primary_errors[group]), axis=0))
        primary[group] = {"cohorts": len(eligible),
                          "correct_calls": {name: sum(row["correct_calls"][name] for row in eligible) for name in FORECASTS},
                          "rmse_pp": {name: estimate(values) for name, values in zip(FORECASTS, rmse)},
                          "rmse_improvement_pp": estimate(rmse[0] - rmse[1])}
    interval = primary["uniform_hopping"]["rmse_improvement_pp"]["interval"]
    correct = primary["main_autonomous"]["correct_calls"]
    win = bool(interval is not None and interval[0] > 0 and correct["candidate"] >= correct["finite"])
    return cells, primary, win


def score(output, workers):
    source, spec, counts, _, hashes, forecasts = preflight(output)
    widths = spec["birth_width_grid"]
    _, submission = load_submission(output, hashes, forecasts, widths)
    advance(output, spec, workers, spec["target_solver"] == "symmetric banded", "evaluate")
    submitted, frozen = load_submission(output, hashes, forecasts, widths)
    if frozen != submission:
        raise ValueError("The frozen submission changed during live evaluation")
    receipts, _, evaluations = evidence(output, source, hashes["loss_manifest_sha256"])
    cells, primary, win = score_cohorts(receipts, submitted, spec)
    result = {"protocol": spec, "submission": frozen, "checkpoint_counts": counts, "evaluation_sha256": evaluations,
              "primary": primary, "clear_win": win, "cells": cells}
    report = output / "challenge_results.json"
    output_json(report, result)
    print(json.dumps({"primary": primary, "clear_win": win, "report": str(report)}, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    phases = parser.add_subparsers(dest="command", required=True)
    phases.add_parser("audit-v75", help="Reproduce the packaged v75 receipts and cohort scores")
    capture = phases.add_parser("prepare", help="Generate checkpoints, fixed losses, and prepared forecasts")
    capture.add_argument("--output", type=Path, default=Path("challenge-run"))
    capture.add_argument("--seed", type=int, default=7601)
    capture.add_argument("--workers", type=int, default=1)
    capture.add_argument("--dense", action="store_true", help="Use the slower dense target solver")
    capture.add_argument("--smoke", action="store_true", help="Use rings at 21 and 43 with six seeds")
    predict = phases.add_parser("predict", help="Freeze one prediction per checkpoint and birth width")
    predict.add_argument("--output", type=Path, default=Path("challenge-run"))
    predict.add_argument("--model", type=Path, help="Python predictor path. The default runs the finite-cost baseline.")
    evaluate = phases.add_parser("score", help="Compute live birth spectra and score the frozen submission")
    evaluate.add_argument("--output", type=Path, default=Path("challenge-run"))
    evaluate.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.command == "audit-v75":
        _, result = audit_transfer(DATA / "v75_crossover_transfer")
        print(json.dumps({"checkpoint_counts": result["checkpoint_counts"], "primary": result["primary"]}, indent=2))
    elif args.command == "prepare":
        prepare(args.output, seed=args.seed, workers=args.workers, banded=not args.dense, smoke=args.smoke)
    elif args.command == "predict":
        freeze_predictions(args.output, args.model)
    else:
        score(args.output, args.workers)


if __name__ == "__main__":
    main()
