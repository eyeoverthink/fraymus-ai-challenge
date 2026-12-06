"""Compare frozen v70 forecasts with the simulator's full next-jump rate sums."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from examples.v52_growth_front import UNIFORM
from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256, stream_rows, unpack_state
from examples.v65_elastic_shift import estimate
from examples.v70_live_detuning import (
    ANGLES, BOOTSTRAPS, CHECKPOINT, FRESH_SEEDS, GEOMETRY_KEYS, MODELS, NEW_CENTERS, SCALES, WIDTHS,
    artifact as v70_file, check_walk_grid, digest, identity, indexed, load_predictions, read_json,
)
from examples.v71_exact_resize import RATE_TOLERANCE, compiled_totals, exact_resize


BOOTSTRAP_SEED = 7101
CASES = ("prepared_canonical", "live_canonical", "live_actual")
GAINS = MODELS[:-1]


def artifact(output, suffix):
    return output / ("fraymus_v71_" + suffix)


def load_source(root):
    forecast, forecast_hash = load_predictions(root)
    snapshots = indexed(v70_file(root, "checkpoints.jsonl"))
    predictions = {identity(row): row for row in forecast["predictions"]}
    check_walk_grid(snapshots)
    check_walk_grid(predictions)
    if len(predictions) != len(forecast["predictions"]):
        raise ValueError("A checkpoint forecast appears twice")
    resolved = read_json(v70_file(root, "results.json"))
    if resolved["prediction_sha256"] != forecast_hash:
        raise ValueError("The v70 results belong to another frozen forecast")
    protocol = read_json(v70_file(root, "protocol.json"))
    rows = []
    for key, row in sorted(snapshots.items()):
        for shot, pred in zip(row["arms"], predictions[key]["arms"]):
            state = shot["checkpoint"]
            expected = digest(state) if state else None
            if (shot["checkpoint_sha256"] != expected or pred["checkpoint_sha256"] != expected
                    or (state is not None) != ("probabilities" in pred)):
                raise ValueError("A v70 forecast no longer matches its snapshot")
            if state:
                rows.append((key, pred, state))
    if len(rows) != resolved["scored_checkpoints"]:
        raise ValueError("The eligible v71 cohort differs from v70")
    hashes = {suffix: sha256(v70_file(root, suffix)) for suffix in
              ("protocol.json", "checkpoints.jsonl", "prediction.json", "results.json")}
    return rows, protocol, hashes


def protocol(source, hashes, banded):
    rules = {key: source[key] for key in ("new_centers", "widths", "primary_width", "elastic_scales", "geometries",
                                          "fresh_seeds", "checkpoint", "method", "reset_rate")}
    return {**rules, "case": list(CASES), "frozen_models": list(MODELS), "v70_sha256": hashes,
            "canonical_modes": "all", "target_solver": "symmetric banded" if banded else "dense",
            "channel_sum_tolerance": RATE_TOLERANCE, "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_draws": BOOTSTRAPS,
            "primary_rule": "live forecast has positive paired 95% lower bounds against both frozen baselines "
                            "when scored against the actual-mode probability, at full shift on the narrow primary front "
                            "at both centers"}


def rate_job(job):
    key, args, frozen_spec = job
    rates, error = exact_resize(*args[:-1], banded=args[-1])
    reducer = "compiled scalar" if args[-1] and compiled_totals() is not None else "NumPy array"
    return {"key": list(key), "protocol_sha256": frozen_spec, "cases": rates, "source_mode_check_error": error,
            "bath_reduction": reducer}


def jobs_for(rows, spec_hash, banded):
    histories = prepare_rings(tuple(sorted({point["size"] for _, _, point in rows})))
    tasks = {}
    for (_, label, step, width, _), pred, point in rows:
        angle = ANGLES[label, step]
        phases, prepared = histories[angle, step]
        key = width, pred["scale"]
        live = "live", label, step, digest(point["state"])
        fresh = "prepared", label, step, point["size"]
        if live not in tasks:
            tasks[live] = (unpack_state(point["state"]), phases, angle, step, label == UNIFORM, {}, banded)
        if fresh not in tasks:
            tasks[fresh] = (prepared[point["size"]], phases, angle, step, label == UNIFORM, {}, banded)
        tasks[live][-2].setdefault(key, set()).add(point["mode"])
        tasks[fresh][-2].setdefault(key, set())
    return [(tag, args, spec_hash) for tag, args in tasks.items()]


def compute(output, source, workers, banded):
    rows, upstream, hashes = load_source(source)
    path = artifact(output, "protocol.json")
    trial = protocol(upstream, hashes, banded)
    if path.exists() and read_json(path) != trial:
        raise ValueError("The saved v71 experiment has different inputs or numerical settings")
    output_json(path, trial)
    spec_hash = sha256(path)
    jobs = jobs_for(rows, spec_hash, banded)
    for geometry in GEOMETRY_KEYS:
        label, step = geometry
        name = f"rates_{GEOMETRY_KEYS.index(geometry) + 1}.jsonl"
        target = artifact(output, name)
        group = [job for job in jobs if job[0][1:3] == geometry]
        if target.exists():
            found = [tuple(row["key"]) for row in stream_rows(target) if row["protocol_sha256"] == spec_hash]
            if len(found) != len(group) or set(found) != {job[0] for job in group}:
                raise ValueError(f"Incomplete or different ring rates in {name}")
        else:
            run_jobs(group, rate_job, target, workers, f"exact {label} ({step:g}) profiles")


def collect_rates(output, spec_hash):
    exact, errors, sources = {}, [], {}
    for index in range(1, len(GEOMETRY_KEYS) + 1):
        path = artifact(output, f"rates_{index}.jsonl")
        sources[path.name] = sha256(path)
        for row in stream_rows(path):
            if row["protocol_sha256"] != spec_hash or row["source_mode_check_error"] > RATE_TOLERANCE:
                raise ValueError("A rate profile failed its protocol or simulator-channel check")
            errors.append(row["source_mode_check_error"])
            for pair in row["cases"]:
                key = (*row["key"], pair["width"], pair["scale"])
                if key in exact:
                    raise ValueError("Duplicate exact rate profile")
                exact[key] = pair
    return exact, sources, max(errors)


def squared_errors(probabilities, truth):
    """Drop the irreducible truth*(1-truth) term shared by all expected Brier scores."""
    return np.square([probabilities[model] - truth for model in MODELS])


def mean_draws(values, draws):
    sampled = values[draws]
    count = np.isfinite(sampled).sum(axis=1)
    return np.divide(np.nansum(sampled, axis=1), count, out=np.full(len(draws), np.nan), where=count > 0)


def summarize(checkpoints, draws):
    values = {case: np.full(FRESH_SEEDS, np.nan) for case in CASES}
    error = {case: np.full((FRESH_SEEDS, len(MODELS)), np.nan) for case in CASES[1:]}
    for seed, row in checkpoints.items():
        for case in CASES:
            values[case][seed] = row[case]
        for case in CASES[1:]:
            error[case][seed] = squared_errors(row["models"], row[case])
    geometry = values["live_canonical"] - values["prepared_canonical"]
    excitation = values["live_actual"] - values["live_canonical"]
    decomposition = {}
    for name, delta in (("geometry", geometry), ("excitation", excitation), ("total", geometry + excitation)):
        decomposition[name] = {"mean": estimate(mean_draws(delta, draws)),
                               "rms": estimate(np.sqrt(mean_draws(delta**2, draws)))}
    # Conditional on the saved states, a sampled Brier gain is linear in the binary jump direction.
    jump_sd = {}
    for model in GAINS:
        variance = sum(4 * (row["models"][model] - row["models"]["live"])**2 * row["live_actual"] *
                       (1 - row["live_actual"]) for row in checkpoints.values())
        jump_sd[model] = float(np.sqrt(variance) / len(checkpoints))
    return {"count": len(checkpoints), "probability": {case: estimate(mean_draws(q, draws)) for case, q in values.items()},
            "decomposition": decomposition, "single_jump_gain_se": jump_sd,
            "score": {case: {"excess_brier": {name: estimate(mean_draws(losses[:, i], draws))
                                               for i, name in enumerate(MODELS)},
                             "live_gain": {name: estimate(mean_draws(losses[:, i] - losses[:, -1], draws))
                                           for i, name in enumerate(GAINS)}} for case, losses in error.items()}}


def report(output, source):
    rows, _, hashes = load_source(source)
    path = artifact(output, "protocol.json")
    spec = read_json(path)
    if hashes != spec["v70_sha256"]:
        raise ValueError("The v70 data changed during the exact rate pass")
    spec_hash = sha256(path)
    exact, rate_hashes, max_error = collect_rates(output, spec_hash)
    scores = defaultdict(dict)
    receipts = artifact(output, "receipts.jsonl")
    with receipts.open("w", encoding="utf-8") as stream:
        for key, pred, point in rows:
            center, label, step, width, seed = key
            scale = pred["scale"]
            fresh = exact["prepared", label, step, point["size"], width, scale]
            live = exact["live", label, step, digest(point["state"]), width, scale]
            mode = next(m for m in live["modes"] if m["level"] == point["mode"])
            p = mode["growth_rate"] / (mode["growth_rate"] + mode["loss_rate"])
            row = {"center": center, "geometry": label, "radial_step": step, "width": width, "replicate": seed,
                   "scale": scale, "checkpoint": CHECKPOINT, "checkpoint_sha256": pred["checkpoint_sha256"],
                   "v70_forecast_sha256": hashes["prediction.json"], "models": pred["probabilities"],
                   "prepared_canonical": fresh["canonical"], "live_canonical": live["canonical"], "live_actual": p,
                   "source_mode_rates": mode}
            scores[center, label, step, width, scale][seed] = row
            stream.write(json.dumps(row, allow_nan=False) + "\n")
    draws = np.vstack((np.arange(FRESH_SEEDS), np.random.default_rng(BOOTSTRAP_SEED).integers(
        FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    result = [{"center": c, "geometry": label, "radial_step": step, "width": w, "scale": s, **summarize(group, draws)}
              for (c, label, step, w, s), group in sorted(scores.items())]
    primary = [row for row in result if (row["geometry"], row["radial_step"], row["width"], row["scale"]) ==
               (*PRIMARY_GEOMETRY, WIDTHS[0], 1.0)]
    confirmed = len(primary) == len(NEW_CENTERS) and all(
        all(v["interval"][0] > 0 for v in row["score"]["live_actual"]["live_gain"].values()) for row in primary)
    output_json(artifact(output, "results.json"), {"protocol_sha256": spec_hash, "exact_rate_sha256": rate_hashes,
                "receipts_sha256": sha256(receipts), "checkpoints": len(rows), "max_source_mode_check_error": max_error,
                "primary_confirmed": confirmed, "cells": result})
    for row in primary:
        print(row["center"], "expected Brier gains", row["score"]["live_actual"]["live_gain"], flush=True)
    plot_results(result, output)


def plot_results(cells, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(9.6, 6.4), sharey="row", layout="constrained")
    for column, width in enumerate(WIDTHS):
        top, bottom = axes[:, column]
        primary = [r for r in cells if (r["geometry"], r["radial_step"], r["width"], r["scale"]) ==
                   (*PRIMARY_GEOMETRY, width, 1.0)]
        for index, row in enumerate(primary):
            for offset, tag, label, color in ((-0.13, "geometry", "Carried geometry", "#955339"),
                                               (0.13, "excitation", "Carried excitation", "#23657a")):
                value = row["decomposition"][tag]["rms"]
                top.vlines(index + offset, *[100 * limit for limit in value["interval"]], color=color)
                top.plot(index + offset, 100 * value["estimate"], "o", color=color, label=label if index == 0 else None)
            for offset, tag, label, color in ((-0.13, "constant", "Constant baseline", "#955339"),
                                               (0.13, "prepared", "Prepared baseline", "#23657a")):
                value = row["score"]["live_actual"]["live_gain"][tag]
                bottom.vlines(index + offset, *[1000 * limit for limit in value["interval"]], color=color)
                bottom.plot(index + offset, 1000 * value["estimate"], "o", color=color, label=label if index == 0 else None)
        top.set_title(f"Bath half-width {width:g}")
        bottom.axhline(0, color="#777777", linewidth=0.8)
        for axis in (top, bottom):
            axis.set(xticks=range(len(NEW_CENTERS)), xticklabels=NEW_CENTERS, xlim=(-0.4, len(NEW_CENTERS) - 0.6))
            axis.grid(axis="y", alpha=0.2)
        bottom.set_xlabel("Window center")
    axes[0, 0].set_ylabel("RMS probability shift (percentage points)")
    axes[1, 0].set_ylabel("Expected Brier gain × 1,000")
    axes[0, -1].legend(loc="upper left", fontsize=8)
    axes[1, -1].legend(fontsize=8)
    fig.suptitle("Exact next-jump rates · autonomous front at full elastic shift")
    fig.savefig(artifact(output, "exact_resize.png"), dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v70", type=Path, default=Path("outputs/v70_live_detuning"))
    parser.add_argument("--output", type=Path, default=Path("outputs/v71_rate_oracle"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--banded", action="store_true", help="Use SciPy's exact banded eigensolver for destination rings")
    parser.add_argument("--stage", choices=("all", "rates", "report"), default="all")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "rates"):
        compute(args.output, args.v70, args.workers, args.banded)
    if args.stage in ("all", "report"):
        report(args.output, args.v70)


if __name__ == "__main__":
    main()
