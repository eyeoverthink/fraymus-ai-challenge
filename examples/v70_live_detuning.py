"""Forecast the next resize using the elastic detuning of a live ring."""

import argparse
from collections import defaultdict
from hashlib import sha256 as hash_bytes
from itertools import pairwise, product
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import WIDTHS
from examples.v52_growth_front import UNIFORM
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import PLACEBO_OFFSET, SAFETY_HORIZON
from examples.v63_transport_decomposition import FRESH_SEEDS, JUMP_BUDGET
from examples.v64_rate_audit import (
    CANONICAL_TOLERANCE, log_odds, output_json, pack_state, prepare_rings, run_jobs, sha256, stream_rows, unpack_state,
)
from examples.v65_elastic_shift import estimate
from examples.v67_carried_state import CAPTURE_REPLICATES, FIELDS, TRAINING_CENTERS
from examples.v68_geometry_detuning import SCALES
from examples.v69_detuning_forecast import (
    DETUNING_TOLERANCE, NEW_CENTERS as PREVIOUS_CENTERS, fit_slope, profile_job,
)


NEW_CENTERS = (min(PREVIOUS_CENTERS) - 2 * PLACEBO_OFFSET, max(PREVIOUS_CENTERS) + 2 * PLACEBO_OFFSET)
CHECKPOINT, HELDOUT_SEED, BOOTSTRAP_SEED = 16, 7001, 7002
MODELS = ("constant", "prepared", "live")
OFFSETS = tuple(n for n in range(1, RADIUS) if (n - START_OFFSET - CHECKPOINT) % 2 == 0)
ANGLES = {(label, step): angle for label, angle, step in GEOMETRY_SPECS}
PREFIX = "fraymus_v70_"


def artifact(folder, name):
    return folder / (PREFIX + name)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hash_bytes(encoded).hexdigest()


def identity(row):
    return tuple(row[name] for name in FIELDS)


def protocol():
    return {"new_centers": list(NEW_CENTERS), "training_centers": list(TRAINING_CENTERS),
            "widths": list(WIDTHS), "primary_width": WIDTHS[0], "elastic_scales": list(SCALES),
            "geometries": [list(g) for g in GEOMETRY_KEYS], "first_passage_jumps": JUMP_BUDGET,
            "radius": RADIUS, "start_offset": START_OFFSET, "checkpoint": CHECKPOINT,
            "fresh_seeds": FRESH_SEEDS, "heldout_seed": HELDOUT_SEED, "bootstrap_seed": BOOTSTRAP_SEED,
            "bootstrap_draws": BOOTSTRAPS, "method": "all-site", "reset_rate": 0, "models": list(MODELS),
            "detuning_tolerance": DETUNING_TOLERANCE, "probability_tolerance": CANONICAL_TOLERANCE,
            "checkpoint_rule": "predict only at jump 16 in the interior above the target and below the upper rim",
            "primary_rule": "paired 95% lower bound of Brier gain above zero against both baselines "
                            "on the autonomous front at full shift and width 0.18 in both new windows"}


def indexed(path):
    rows = {}
    for row in stream_rows(path):
        key = identity(row)
        if key in rows:
            raise ValueError(f"Duplicate archived row {key}")
        rows[key] = row
    return rows


def profile_rates(row):
    by_width = defaultdict(dict)
    for cell in row["scale_probabilities"]:
        by_width[cell["width"]][cell["scale"]] = cell["up_probability"]
    return {width: (float(row["loss_detuning"][str(width)]), rates[0.0], rates[1.0])
            for width, rates in by_width.items()}


def audited_profiles(path):
    approximate, exact = {}, {}
    for row in stream_rows(path):
        target = exact if row["exact"] else approximate
        for width, rates in profile_rates(row).items():
            key = (*row["tag"], width)
            if key in target:
                raise ValueError(f"Duplicate detuning profile {key}")
            target[key] = rates
    checks = []
    for key, reference in sorted(exact.items()):
        errors = np.abs(np.subtract(reference, approximate[key]))
        if errors[0] > DETUNING_TOLERANCE or max(errors[1:]) > CANONICAL_TOLERANCE:
            raise ValueError(f"A canonical profile exceeded its exact-sum tolerance {key}: {errors}")
        checks.append({"cell": list(key), "detuning_error": float(errors[0]), "probability_error": float(max(errors[1:]))})
    return approximate, checks


def rate_job(job):
    tag, args = job
    return {"tag": tag, **profile_job(args)}


def fits_by_geometry(rows):
    return {(row["geometry"], row["radial_step"], row["width"]): row for row in rows}


def fit_live(cohorts):
    """Fit one through-zero coefficient with equal weight per center and geometry."""
    inputs = [np.asarray(rows, dtype=float) for rows in cohorts]
    weights = np.concatenate([rows[:, 2] / rows[:, 2].sum() / len(inputs) for rows in inputs])
    delta, residual, _ = np.concatenate(inputs).T
    coefficient = fit_slope(delta, residual, weights)
    return {"coefficient": coefficient,
            "training_delta_range": [float(delta.min()), float(delta.max())],
            "prepared_rmse": float(np.sqrt(np.dot(weights, residual**2))),
            "live_rmse": float(np.sqrt(np.dot(weights, (residual - coefficient * delta)**2)))}


def prepare_inputs(output, archive, workers):
    v67 = archive / "v67_carried_state/fraymus_v67_captured_rates.jsonl"
    source = archive / "v68_geometry_detuning/fraymus_v68_carried_source.json"
    v68 = archive / "v68_geometry_detuning/fraymus_v68_carried_rates.jsonl"
    v69 = archive / "v69_detuning_forecast/fraymus_v69_prediction.json"
    previous = archive / "v69_detuning_forecast/fraymus_v69_rate_profiles.jsonl"
    frozen = read_json(v69)
    if (read_json(source)["v67_captured_sha256"] != sha256(v67) or frozen["v68_carried_sha256"] != sha256(v68)
            or frozen["profiles_sha256"] != sha256(previous)):
        raise ValueError("The v67, v68 and v69 calibration archives do not match")
    captures, rates = indexed(v67), indexed(v68)
    expected = {(c, *g, w, s) for c, g, w, s in product(TRAINING_CENTERS, GEOMETRY_KEYS, WIDTHS, range(CAPTURE_REPLICATES))}
    if captures.keys() != expected or rates.keys() != expected:
        raise ValueError("Unexpected training cohorts")
    spec = artifact(output, "protocol.json")
    output_json(spec, protocol())
    prep_sizes = tuple(c + offset for c in NEW_CENTERS for offset in OFFSETS)
    histories = prepare_rings((*prep_sizes, *(c + START_OFFSET for c in TRAINING_CENTERS)))
    jobs = []
    for key, row in sorted(captures.items()):
        _, label, step, width, _ = key
        angle = ANGLES[label, step]
        phases, _ = histories[angle, step]
        jobs.append((("training", *key), (label, angle, step, phases, unpack_state(row["state"]), (width,), False)))
    for center, (label, step), offset in product(NEW_CENTERS, GEOMETRY_KEYS, OFFSETS):
        angle = ANGLES[label, step]
        phases, prepared = histories[angle, step]
        args = label, angle, step, phases, prepared[center + offset], WIDTHS
        tag = "prepared", center, label, step, center + offset
        jobs.append((tag, (*args, False)))
        if offset == START_OFFSET and ((label, step) == PRIMARY_GEOMETRY or label == UNIFORM):
            jobs.append((tag, (*args, True)))
    path = artifact(output, "calibration_profiles.jsonl")
    run_jobs(jobs, rate_job, path, workers, "calibration and prepared-ring profiles")
    profiles, checks = audited_profiles(path)
    old = {(r["geometry"], r["radial_step"], r["size"], width): q
           for r in stream_rows(previous) if not r["exact"] for width, q in profile_rates(r).items()}
    fits, training = fits_by_geometry(frozen["fits"]), defaultdict(list)
    for key, capture in sorted(captures.items()):
        center, label, step, width, _ = key
        matched = rates[key]
        if any(capture[k] != matched[k] for k in ("jump", "size", "eligible_jumps")):
            raise ValueError("Training rate and ring snapshot belong to different jumps")
        live, live_zero, live_full = profiles["training", *key, width]
        if max(abs(live_zero - matched["zero"]), abs(live_full - matched["full"])) > 1e-12:
            raise ValueError("Live rate recalculation disagrees with the saved v68 training rates")
        d, p_zero, p_full = old[label, step, capture["size"], width]
        y = (log_odds(live_full) - log_odds(p_full)) - (log_odds(live_zero) - log_odds(p_zero))
        residual = y - fits[label, step, width]["slope"] * d
        training[center, label, step, width].append((live - d, residual, capture["eligible_jumps"]))
    fitted = [{"width": width, **fit_live([training[c, *g, width] for c, g in product(TRAINING_CENTERS, GEOMETRY_KEYS)])}
              for width in WIDTHS]
    result = {"protocol_sha256": sha256(spec), "profiles_sha256": sha256(path), "exact_checks": checks,
              "archive_sha256": {str(p.relative_to(archive).as_posix()): sha256(p) for p in (v67, source, v68, v69, previous)},
              "v69_fits": frozen["fits"], "live_fits": fitted, "training_captures": len(captures)}
    target = artifact(output, "calibration.json")
    output_json(target, result)
    print(f"Froze live-detuning coefficients before checkpoint collection ({sha256(target)}).", flush=True)


def load_calibration(output):
    path = artifact(output, "calibration.json")
    calibration = read_json(path)
    if (calibration["protocol_sha256"] != sha256(artifact(output, "protocol.json"))
            or calibration["profiles_sha256"] != sha256(artifact(output, "calibration_profiles.jsonl"))):
        raise ValueError("Calibration inputs have changed")
    return calibration, sha256(path)


def observe_walk(job, *, checkpoint_only, seed_base=HELDOUT_SEED, keep_prefix=False):
    meta, angle, phases, initial = job
    center, label, step, width, seed = identity(meta)
    uniform = label == UNIFORM
    arms = []
    for scale in SCALES:
        interior = []

        def observe(state, spectrum, mode, jumps):
            size = len(state.birth_ranks)
            if jumps == CHECKPOINT and center < size < center + RADIUS:
                interior.append({"size": size, "state": pack_state(state), "mode": mode})

        def stop(size, time, jumps):
            return size == center or jumps >= (CHECKPOINT if checkpoint_only else JUMP_BUDGET)

        path = resolved_walk(initial, phases, angle, step, uniform, width, np.random.default_rng([seed_base, seed]),
                             all_sites=True, reset_rate=0.0, spectrum_for=cached_spectrum(uniform), stop_at_jump=stop,
                             window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON,
                             elastic_scale=scale, observe_jump=observe)
        sizes = path["sizes"]
        checkpoint = interior[0] if interior else None
        arm = {"scale": scale, "checkpoint_sha256": digest(checkpoint) if checkpoint else None}
        if checkpoint_only:
            arm["checkpoint"] = checkpoint
            arm["status"] = "eligible" if checkpoint else ("rim" if len(sizes) == CHECKPOINT + 1 and
                                                          sizes[-1] == center + RADIUS else "absorbed_before_probe")
            if keep_prefix:
                arm["path"] = path
        else:
            arm["path"] = path
        arms.append(arm)
    if uniform and any(arms[0][key] != arms[1][key] for key in arms[0] if key != "scale"):
        raise ValueError("The uniform control changed across equivalent elastic shifts")
    return {**meta, "arms": arms}


def capture_job(job):
    return observe_walk(job, checkpoint_only=True)


def outcome_job(job):
    return observe_walk(job, checkpoint_only=False)


def walk_jobs(digest_key, binding):
    histories = prepare_rings(tuple(center + START_OFFSET for center in NEW_CENTERS))
    for seed, center, g, width in product(range(FRESH_SEEDS), NEW_CENTERS, GEOMETRY_KEYS, WIDTHS):
        angle = ANGLES[g]
        phases, prepared = histories[angle, g[1]]
        meta = dict(zip(FIELDS, (center, *g, width, seed)), **{digest_key: binding})
        yield meta, angle, phases, prepared[center + START_OFFSET]


def capture(output, workers):
    _, model = load_calibration(output)
    run_jobs(list(walk_jobs("calibration_sha256", model)), capture_job, artifact(output, "checkpoints.jsonl"),
             workers, "pre-outcome checkpoint pairs")


def check_walk_grid(rows):
    expected = {(c, *g, w, s) for c, g, w, s in product(NEW_CENTERS, GEOMETRY_KEYS, WIDTHS, range(FRESH_SEEDS))}
    if rows.keys() != expected or any(tuple(a["scale"] for a in row["arms"]) != SCALES for row in rows.values()):
        raise ValueError("Missing, unexpected or unpaired v70 walk records")


def next_probabilities(fit, coefficient, prepared, live, scale):
    d, zero, full = prepared
    base = log_odds(full if scale else zero) + fit["zero_log_odds_offset"]
    correction = {"constant": fit["elastic_constant"], "prepared": fit["slope"] * d,
                  "live": fit["slope"] * d + coefficient * (live - d)}
    return {model: float(1 / (1 + np.exp(-base - scale * offset))) for model, offset in correction.items()}


def freeze_predictions(output, workers):
    calibration, model = load_calibration(output)
    checkpoint_file = artifact(output, "checkpoints.jsonl")
    checkpoints = indexed(checkpoint_file)
    check_walk_grid(checkpoints)
    histories = prepare_rings((max(NEW_CENTERS) + START_OFFSET,))
    jobs, state_keys, exact_jobs = {}, {}, {}
    for key, row in sorted(checkpoints.items()):
        center, label, step, width, _ = key
        if row["calibration_sha256"] != model:
            raise ValueError("Checkpoint was generated under a different model")
        for arm in row["arms"]:
            point, token = arm["checkpoint"], arm["checkpoint_sha256"]
            if (digest(point) if point else None) != token:
                raise ValueError("Stored checkpoint differs from its recorded fingerprint")
            if not point or arm["scale"] == 0.0 or label == UNIFORM:
                continue
            geometry = label, step
            state_token = digest(point["state"])
            state_keys[key] = state_token
            group = label, step, state_token
            if group not in jobs:
                angle = ANGLES[geometry]
                phases, _ = histories[angle, step]
                jobs[group] = ((label, angle, step, phases, unpack_state(point["state"])), set())
            jobs[group][1].add(width)
            exact_group = center, width
            if geometry == PRIMARY_GEOMETRY and exact_group not in exact_jobs:
                exact_jobs[exact_group] = (group, (*jobs[group][0], (width,), True))
    if len(exact_jobs) != len(NEW_CENTERS) * len(WIDTHS):
        raise ValueError("A primary exact-sum checkpoint is missing")
    rate_jobs = [(tag, (*args, tuple(sorted(widths)), False)) for tag, (args, widths) in jobs.items()]
    rate_jobs.extend(exact_jobs.values())
    live_path = artifact(output, "live_profiles.jsonl")
    run_jobs(rate_jobs, rate_job, live_path, workers, "live checkpoint detuning profiles")
    live, checks = audited_profiles(live_path)
    prepared, _ = audited_profiles(artifact(output, "calibration_profiles.jsonl"))
    fits = fits_by_geometry(calibration["v69_fits"])
    coefficients = {row["width"]: row["coefficient"] for row in calibration["live_fits"]}
    rows = []
    for key, group in sorted(checkpoints.items()):
        center, label, step, width, _ = key
        arms = []
        for arm in group["arms"]:
            point, scale = arm["checkpoint"], arm["scale"]
            prediction = {"scale": scale, "checkpoint_sha256": arm["checkpoint_sha256"], "status": arm["status"]}
            if point:
                reference = prepared["prepared", center, label, step, point["size"], width]
                score = live[label, step, state_keys[key], width][0] if scale and label != UNIFORM else reference[0]
                prediction.update(size=point["size"], prepared_detuning=reference[0],
                                  live_detuning=score if scale else None,
                                  probabilities=next_probabilities(fits[label, step, width], coefficients[width], reference,
                                                                   score, scale))
            arms.append(prediction)
        rows.append({**dict(zip(FIELDS, key)), "arms": arms})
    destination = artifact(output, "prediction.json")
    output_json(destination, {"calibration_sha256": model, "checkpoints_sha256": sha256(checkpoint_file),
                              "live_profiles_sha256": sha256(live_path), "exact_checks": checks, "predictions": rows})
    print(f"Froze all checkpoint forecasts before replaying their outcomes ({sha256(destination)}).", flush=True)


def load_predictions(output):
    _, model = load_calibration(output)
    path = artifact(output, "prediction.json")
    forecast = read_json(path)
    if (forecast["calibration_sha256"] != model or forecast["checkpoints_sha256"] != sha256(artifact(output, "checkpoints.jsonl"))
            or forecast["live_profiles_sha256"] != sha256(artifact(output, "live_profiles.jsonl"))):
        raise ValueError("Forecast inputs changed")
    return forecast, sha256(path)


def outcomes(output, workers):
    _, binding = load_predictions(output)
    jobs = list(walk_jobs("prediction_sha256", binding))
    run_jobs(jobs, outcome_job, artifact(output, "heldout.jsonl"), workers, "held-out outcome walk pairs")


def brier_scores(probabilities, up):
    return np.array([(probabilities[name] - int(up))**2 for name in MODELS])


def summarize(scores, draws):
    """Bootstrap whole seeds, keeping every model paired on the same eligible jump."""
    sampled = scores[draws]
    counts = np.isfinite(sampled[:, :, 0]).sum(axis=1)
    values = np.divide(np.nansum(sampled, axis=1), counts[:, None], out=np.full((len(draws), len(MODELS)), np.nan),
                       where=counts[:, None] > 0)
    return {"eligible": int(counts[0]), "brier": {name: estimate(values[:, i]) for i, name in enumerate(MODELS)},
            "gain": {name: estimate(values[:, i] - values[:, -1]) for i, name in enumerate(MODELS[:-1])}}


def confirmed(cell):
    return all(value["interval"] is not None and value["interval"][0] > 0 for value in cell["gain"].values())


def validate_outcome(arm, saved, center):
    path = arm["path"]
    sizes = path["sizes"]
    if (arm["checkpoint_sha256"] != saved["checkpoint_sha256"] or path["resets"] or sizes[0] != center + START_OFFSET
            or len(sizes) > JUMP_BUDGET + 1 or (len(sizes) != JUMP_BUDGET + 1 and sizes[-1] != center)
            or center in sizes[:-1] or not all(center <= n <= center + RADIUS for n in sizes)
            or not all(abs(a - b) == 1 for a, b in pairwise(sizes))):
        raise ValueError("Replay differs from the archived checkpoint or does not reach the stopping rule")
    eligible = len(sizes) > CHECKPOINT and center < sizes[CHECKPOINT] < center + RADIUS
    if eligible != ("probabilities" in saved):
        raise ValueError("Replay eligibility differs from the frozen checkpoint record")
    if "probabilities" not in saved:
        return None
    if len(sizes) <= CHECKPOINT + 1 or sizes[CHECKPOINT] != saved["size"]:
        raise ValueError("No next jump for the frozen checkpoint prediction")
    return sizes[CHECKPOINT + 1] > sizes[CHECKPOINT]


def plot_gains(rows, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(WIDTHS), figsize=(9, 4.3), sharey=True, layout="constrained")
    for width, axis in zip(WIDTHS, axes):
        axis.axhline(0, color="#86888a", linewidth=0.9)
        for index, center in enumerate(NEW_CENTERS):
            row = next(r for r in rows if (r["center"], r["width"], r["scale"], r["geometry"], r["radial_step"])
                       == (center, width, 1.0, *PRIMARY_GEOMETRY))
            for offset, model, label, color in ((-0.12, "constant", "Constant correction", "#8d503a"),
                                                 (0.12, "prepared", "Prepared-ring detuning", "#285b74")):
                gain = row["gain"][model]
                if gain["interval"] is not None:
                    axis.vlines(index + offset, *gain["interval"], color=color, linewidth=1.7)
                if gain["estimate"] is not None:
                    axis.plot(index + offset, gain["estimate"], "o", color=color, label=label if index == 0 else None)
        axis.set(title=f"Bath half-width {width:g}", xlabel="Window center", xticks=range(len(NEW_CENTERS)),
                 xticklabels=NEW_CENTERS, xlim=(-0.45, len(NEW_CENTERS) - 0.55))
        axis.grid(axis="y", alpha=0.18)
    axes[0].set_ylabel("Reduction in Brier loss")
    axes[-1].legend(loc="best", fontsize=8)
    fig.suptitle("Live-ring next-jump forecasts · full elastic shift")
    fig.savefig(artifact(output, "brier_gains.png"), dpi=170)
    plt.close(fig)


def report(output):
    forecast, binding = load_predictions(output)
    predicted = {identity(row): row for row in forecast["predictions"]}
    observed = indexed(artifact(output, "heldout.jsonl"))
    check_walk_grid(predicted)
    check_walk_grid(observed)
    samples = defaultdict(lambda: np.full((FRESH_SEEDS, len(MODELS)), np.nan))
    receipts = []
    for key, row in sorted(observed.items()):
        center, label, step, width, seed = key
        if row["prediction_sha256"] != binding:
            raise ValueError("Replay was run under another frozen forecast")
        for arm, saved in zip(row["arms"], predicted[key]["arms"]):
            scores = samples[center, label, step, width, arm["scale"]]
            up = validate_outcome(arm, saved, center)
            if up is not None:
                scores[seed] = brier_scores(saved["probabilities"], up)
                receipts.append({**dict(zip(FIELDS, key)), "scale": arm["scale"], "checkpoint": CHECKPOINT,
                                 "checkpoint_sha256": saved["checkpoint_sha256"], "prediction_sha256": binding,
                                 "next_jump_up": up, "probabilities": saved["probabilities"]})
    receipt_path = artifact(output, "receipts.jsonl")
    with receipt_path.open("w", encoding="utf-8") as file:
        for row in receipts:
            file.write(json.dumps(row, allow_nan=False) + "\n")
    draws = np.vstack((np.arange(FRESH_SEEDS), np.random.default_rng(BOOTSTRAP_SEED).integers(
        FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    rows = []
    for (center, label, step, width, scale), data in sorted(samples.items()):
        rows.append({"center": center, "geometry": label, "radial_step": step, "width": width, "scale": scale,
                     **summarize(data, draws)})
    main = [row for row in rows if (row["geometry"], row["radial_step"]) == PRIMARY_GEOMETRY and
            row["width"] == WIDTHS[0] and row["scale"] == 1.0]
    result = {"prediction_sha256": binding, "heldout_sha256": sha256(artifact(output, "heldout.jsonl")),
              "receipts_sha256": sha256(receipt_path), "total_walks": len(observed) * len(SCALES),
              "scored_checkpoints": len(receipts), "primary_confirmed": len(main) == len(NEW_CENTERS) and all(map(confirmed, main)),
              "cells": rows}
    output_json(artifact(output, "results.json"), result)
    plot_gains(rows, output)
    for row in main:
        print(f"{row['center']} narrow full: {row['eligible']}/{FRESH_SEEDS} scored, Brier gains {row['gain']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--archive", type=Path, default=Path("outputs"), help="Parent folder of archived v67–v69 inputs")
    parser.add_argument("--output", type=Path, default=Path("outputs/v70_live_detuning"))
    parser.add_argument("--stage", default="all", choices=("all", "calibrate", "capture", "predict", "outcomes", "report"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "calibrate"):
        prepare_inputs(args.output, args.archive, args.workers)
    if args.stage in ("all", "capture"):
        capture(args.output, args.workers)
    if args.stage in ("all", "predict"):
        freeze_predictions(args.output, args.workers)
    if args.stage in ("all", "outcomes"):
        outcomes(args.output, args.workers)
    if args.stage in ("all", "report"):
        report(args.output)


if __name__ == "__main__":
    main()
