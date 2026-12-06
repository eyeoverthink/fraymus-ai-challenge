"""v68: test whether the carried-geometry correction depends on elastic detuning."""

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import WIDTHS
from examples.v52_growth_front import UNIFORM
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET, _confirmed_lower
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import PLACEBO_OFFSET, SAFETY_HORIZON
from examples.v63_transport_decomposition import FRESH_SEEDS, JUMP_BUDGET
from examples.v64_rate_audit import (
    CANONICAL_NODES, CANONICAL_TOLERANCE, output_json, prepare_rings, rate_ledger, run_jobs, sha256, stream_rows,
    unpack_state,
)
from examples.v65_elastic_shift import estimate, ratio_of_sums, summarize_path
from examples.v66_loss_mechanism import MAX_BIAS_ERROR, forecast_walk
from examples.v67_carried_state import (
    CAPTURE_REPLICATES, FIELDS, NEW_CENTERS as PREVIOUS_CENTERS, TRAINING_CENTERS, weighted_effects,
)


NEW_CENTERS = (min(PREVIOUS_CENTERS) - 2 * PLACEBO_OFFSET, max(PREVIOUS_CENTERS) + 2 * PLACEBO_OFFSET)
SCALES = (0.0, 1.0)
HELDOUT_SEED, BOOTSTRAP_SEED = 6801, 6802
RESIDUAL_FRACTION = 0.5


def protocol():
    return {"new_centers": list(NEW_CENTERS), "training_centers": list(TRAINING_CENTERS),
            "widths": list(WIDTHS), "primary_width": WIDTHS[0], "elastic_scales": list(SCALES),
            "geometries": [list(g) for g in GEOMETRY_KEYS], "first_passage_jumps": JUMP_BUDGET,
            "start_offset": START_OFFSET, "radius": RADIUS, "fresh_seeds": FRESH_SEEDS, "heldout_seed": HELDOUT_SEED,
            "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_draws": BOOTSTRAPS, "canonical_nodes": CANONICAL_NODES,
            "rate_profile_tolerance": CANONICAL_TOLERANCE, "forecast_tolerance": MAX_BIAS_ERROR,
            "history_residual_fraction": RESIDUAL_FRACTION, "method": "all-site", "reset_rate": 0,
            "primary_rule": "narrow full geometry contrast is negative and zero retains less than half its magnitude, "
                            "with both paired lower bounds above zero"}


def carried_job(job):
    row, angle, phases, exact = job
    state = unpack_state(row["state"])
    label, advance, width = (row[key] for key in ("geometry", "radial_step", "width"))
    uniform = label == UNIFORM
    full = row["canonical_on_carried"]
    if uniform:
        zero, checked = full, None
    else:
        result = rate_ledger(state, phases, angle, advance, uniform, (width,), scales=(0.0,))
        zero = result["scale_probabilities"][0]["up_probability"]
        checked = None
        if exact:
            reference = rate_ledger(state, phases, angle, advance, uniform, (width,), nodes=None, scales=(0.0,))
            checked = reference["scale_probabilities"][0]["up_probability"]
    return {**{key: row[key] for key in FIELDS}, "jump": row["jump"], "size": row["size"],
            "eligible_jumps": row["eligible_jumps"], "full": full, "zero": zero, "zero_exact": checked}


def run_carried(output, captured, workers):
    histories = prepare_rings(tuple(center + START_OFFSET for center in TRAINING_CENTERS))
    specs = {(label, advance): angle for label, angle, advance in GEOMETRY_SPECS}
    jobs = []
    for row in stream_rows(captured):
        geometry = row["geometry"], row["radial_step"]
        angle = specs[geometry]
        phases, _ = histories[angle, geometry[1]]
        exact = geometry == PRIMARY_GEOMETRY and row["replicate"] == 0
        jobs.append((row, angle, phases, exact))
    actual = [tuple(job[0][k] for k in FIELDS) for job in jobs]
    expected = {(center, *g, w, seed) for center in TRAINING_CENTERS for g in GEOMETRY_KEYS
                for w in WIDTHS for seed in range(CAPTURE_REPLICATES)}
    if len(actual) != len(expected) or set(actual) != expected:
        raise ValueError("The v67 captured-state archive is incomplete")
    output_json(output / "fraymus_v68_carried_source.json", {"v67_captured_sha256": sha256(captured)})
    run_jobs(jobs, carried_job, output / "fraymus_v68_carried_rates.jsonl", workers, "carried-geometry rate comparisons")


def profile_job(job):
    center, label, angle, advance, phases, state, exact = job
    uniform = label == UNIFORM
    ledger = rate_ledger(state, phases, angle, advance, uniform, WIDTHS, nodes=None if exact else CANONICAL_NODES,
                         scales=(1.0,) if uniform else SCALES)
    rates = ([{"width": width, "scale": scale, "up_probability": ledger["canonical_up"][str(width)]}
             for width in WIDTHS for scale in SCALES] if uniform else ledger["scale_probabilities"])
    return {"center": center, "geometry": label, "radial_step": advance, "size": ledger["size"],
            "exact": exact, "rates": rates}


def run_profiles(output, workers):
    output_json(output / "fraymus_v68_protocol.json", protocol())
    sizes = {center + offset for center in NEW_CENTERS for offset in range(1, RADIUS)}
    histories = prepare_rings(tuple(sorted(sizes)))
    jobs = []
    for center in NEW_CENTERS:
        for label, angle, advance in GEOMETRY_SPECS:
            phases, states = histories[angle, advance]
            for offset in range(1, RADIUS):
                job = (center, label, angle, advance, phases, states[center + offset])
                jobs.append((*job, False))
                if offset == START_OFFSET and ((label, advance) == PRIMARY_GEOMETRY or label == UNIFORM):
                    jobs.append((*job, True))
    run_jobs(jobs, profile_job, output / "fraymus_v68_fresh_profiles.jsonl", workers, "fresh rate profiles")


def reference_profiles(path):
    profiles, exact = {}, {}
    for row in stream_rows(path):
        for case in row["rates"]:
            if case["scale"] not in SCALES:
                continue
            key = row["center"], row["geometry"], row["radial_step"], case["width"], row["size"], case["scale"]
            table = exact if row["exact"] else profiles
            if key in table:
                raise ValueError("A prepared profile occurs twice")
            table[key] = case["up_probability"]
    return profiles, exact


def summarize_attenuation(full, zero):
    suppression = -full
    half_score = RESIDUAL_FRACTION * suppression - np.abs(zero)
    suppression_lower = _confirmed_lower(suppression[1:])
    lower = _confirmed_lower(half_score[1:])
    return {"full": estimate(full), "zero": estimate(zero), "elastic_interaction": estimate(full - zero),
            "half_residual_contrast": estimate(half_score), "full_suppression_lower": suppression_lower,
            "half_residual_lower": lower,
            "passes": suppression_lower is not None and lower is not None and suppression_lower > 0 and lower > 0}


def geometry_corrections(path, reference):
    groups = defaultdict(dict)
    exact = []
    for row in stream_rows(path):
        key = tuple(row[field] for field in FIELDS)
        state_key = (*key[:-1], row["size"])
        zero = row["zero"] - reference[(*state_key, 0.0)]
        full = row["full"] - reference[(*state_key, 1.0)]
        if row["replicate"] in groups[key[:-1]]:
            raise ValueError("Duplicated captured geometry")
        groups[key[:-1]][row["replicate"]] = zero, full, row["eligible_jumps"]
        if row["zero_exact"] is not None:
            exact.append({"cohort": "carried", "center": row["center"], "geometry": row["geometry"],
                          "width": row["width"], "scale": 0, "size": row["size"],
                          "absolute_error": abs(row["zero"] - row["zero_exact"])})
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.vstack((np.arange(CAPTURE_REPLICATES),
                       rng.integers(CAPTURE_REPLICATES, size=(BOOTSTRAPS, CAPTURE_REPLICATES))))
    methods, summaries = {}, []
    for geometry in GEOMETRY_KEYS:
        for width in WIDTHS:
            key = *geometry, width
            centers = []
            for center in TRAINING_CENTERS:
                cohort = groups.pop((center, *key), {})
                if sorted(cohort) != list(range(CAPTURE_REPLICATES)):
                    raise ValueError("Unbalanced captured geometries")
                centers.append(weighted_effects(np.asarray([cohort[j] for j in range(CAPTURE_REPLICATES)]), draws))
            samples = np.mean(centers, axis=0)
            methods[key] = samples
            summaries.append({"geometry": geometry[0], "radial_step": geometry[1], "width": width,
                              "zero": estimate(samples[:, 0]), "full": estimate(samples[:, 1])})
    if groups or len(exact) != 4:
        raise ValueError("Unexpected capture geometry or exact check count")
    contrasts = []
    for width in WIDTHS:
        primary = methods[(*PRIMARY_GEOMETRY, width)]
        controls = [samples for (*g, w), samples in methods.items() if w == width and tuple(g) != PRIMARY_GEOMETRY]
        gap = primary - np.mean(controls, axis=0)
        contrasts.append({"width": width, **summarize_attenuation(gap[:, 1], gap[:, 0])})
    return {key: samples[0] for key, samples in methods.items()}, summaries, contrasts, exact


def predict_growth(fresh, correction):
    raw = np.asarray(fresh)
    adjusted = raw + correction
    if np.any((adjusted <= 0) | (adjusted >= 1)):
        raise ValueError("The geometry correction produced an invalid probability")
    first = raw[START_OFFSET - 1]
    return {"fresh": forecast_walk(raw, first_up=first)["upward_fraction"],
            "geometry": forecast_walk(adjusted, first_up=first)["upward_fraction"]}


def save_prediction(output, v66_profiles):
    spec = output / "fraymus_v68_protocol.json"
    carried = output / "fraymus_v68_carried_rates.jsonl"
    prepared = output / "fraymus_v68_fresh_profiles.jsonl"
    if json.loads(spec.read_text(encoding="utf-8")) != protocol():
        raise ValueError("The saved protocol differs from the forecast")
    reference, _ = reference_profiles(v66_profiles)
    trained, summaries, contrasts, checks = geometry_corrections(carried, reference)
    rates, exact = reference_profiles(prepared)
    expected = {(center, *geometry, width, center + offset, scale) for center in NEW_CENTERS for geometry in GEOMETRY_KEYS
                for width in WIDTHS for offset in range(1, RADIUS) for scale in SCALES}
    if set(rates) != expected or len(exact) != 16:
        raise ValueError("The fresh profile grid and its exact checks must be complete")
    checks.extend({"cohort": "fresh", "center": k[0], "geometry": k[1], "width": k[3],
                   "size": k[4], "scale": k[5], "absolute_error": abs(rates[k] - value)} for k, value in exact.items())
    error = max(row["absolute_error"] for row in checks)
    output_json(output / "fraymus_v68_canonical_checks.json",
                {"maximum": error, "tolerance": CANONICAL_TOLERANCE, "checks": checks})
    if error > CANONICAL_TOLERANCE:
        raise ValueError("The canonical mode sampling differs too much from its exact checks")
    groups, forecasts = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            for index, scale in enumerate(SCALES):
                group = {}
                for geometry in GEOMETRY_KEYS:
                    p = [rates[center, *geometry, width, center + offset, scale] for offset in range(1, RADIUS)]
                    group[geometry] = predict_growth(p, trained[(*geometry, width)][index])
                    groups.append({"center": center, "geometry": geometry[0], "radial_step": geometry[1],
                                   "width": width, "scale": scale, "fresh_profile": p,
                                   "fresh_upward_fraction": group[geometry]["fresh"],
                                   "adjusted_upward_fraction": group[geometry]["geometry"]})
                contrasts_at_scale = {name: float(group[PRIMARY_GEOMETRY][name]
                                      - np.mean([r[name] for g, r in group.items() if g != PRIMARY_GEOMETRY]))
                                      for name in ("fresh", "geometry")}
                forecasts.append({"center": center, "width": width, "scale": scale, **contrasts_at_scale})
    result = {"protocol_sha256": sha256(spec), "rate_sha256": sha256(carried), "fresh_sha256": sha256(prepared),
              "v66_profiles_sha256": sha256(v66_profiles), "max_canonical_error": error,
              "training_by_geometry": summaries, "training_contrasts": contrasts, "groups": groups, "forecast": forecasts}
    path = output / "fraymus_v68_prediction.json"
    output_json(path, result)
    print(f"Froze growth predictions for {NEW_CENTERS} ({sha256(path)}).", flush=True)


def heldout_job(job, *, seed_base=HELDOUT_SEED):
    center, label, angle, advance, width, phases, state, seed, prediction_hash = job
    uniform = label == UNIFORM
    spectrum = cached_spectrum(uniform)

    def stop(size, time, jumps):
        return size == center or jumps >= JUMP_BUDGET

    paths = []
    for scale in SCALES:
        path = resolved_walk(state, phases, angle, advance, uniform, width, np.random.default_rng([seed_base, seed]),
                             all_sites=True, reset_rate=0.0, spectrum_for=spectrum, stop_at_jump=stop,
                             window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON, elastic_scale=scale)
        paths.append({"scale": scale, "path": path})
    if uniform and paths[0]["path"] != paths[1]["path"]:
        raise ValueError("The uniform control changed across equivalent elastic shifts")
    return dict(zip(FIELDS, (center, label, advance, width, seed)), prediction_sha256=prediction_hash, paths=paths)


def run_heldout(output, workers):
    path = output / "fraymus_v68_prediction.json"
    forecast = json.loads(path.read_text(encoding="utf-8"))
    files = {"protocol": "fraymus_v68_protocol.json", "rate": "fraymus_v68_carried_rates.jsonl",
             "fresh": "fraymus_v68_fresh_profiles.jsonl"}
    if any(forecast[name + "_sha256"] != sha256(output / filename) for name, filename in files.items()):
        raise ValueError("The forecast input files changed after it was saved")
    histories = prepare_rings(tuple(center + START_OFFSET for center in NEW_CENTERS))
    digest = sha256(path)
    jobs = [(center, label, angle, advance, width, phases, states[center + START_OFFSET], seed, digest)
            for seed in range(FRESH_SEEDS) for width in WIDTHS for label, angle, advance in GEOMETRY_SPECS
            for phases, states in (histories[angle, advance],) for center in NEW_CENTERS]
    run_jobs(jobs, heldout_job, output / "fraymus_v68_heldout.jsonl", workers, "held-out walk pairs")


def read_walks(path, digest, *, centers=NEW_CENTERS):
    groups = defaultdict(dict)
    for row in stream_rows(path):
        key = tuple(row[name] for name in FIELDS)
        paths = row["paths"]
        if (row["prediction_sha256"] != digest or tuple(p["scale"] for p in paths) != SCALES
                or any(q["path"]["resets"] for q in paths) or key[-1] in groups[key[:-1]]):
            raise ValueError("Unexpected held-out walk assignment")
        if row["geometry"] == UNIFORM and paths[0]["path"] != paths[1]["path"]:
            raise ValueError("Uniform control paths changed across the shifts")
        groups[key[:-1]][key[-1]] = [summarize_path(p["path"], row["center"]) for p in paths]
    expected = {(c, *g, w) for c in centers for g in GEOMETRY_KEYS for w in WIDTHS}
    if set(groups) != expected or any(sorted(rows) != list(range(FRESH_SEEDS)) for rows in groups.values()):
        raise ValueError("Unbalanced held-out groups")
    return {key: np.asarray([rows[i] for i in range(FRESH_SEEDS)]) for key, rows in groups.items()}


def score_forecast(samples, prediction, complete):
    observed = estimate(samples)
    interval = observed["interval"]
    error = None if observed["estimate"] is None else prediction - observed["estimate"]
    passes = (complete and error is not None and abs(error) <= MAX_BIAS_ERROR and interval is not None
              and interval[0] <= prediction <= interval[1])
    return {"prediction": prediction, "error": error, "passes": passes}


def compare_outcomes(groups, prediction):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.vstack((np.arange(FRESH_SEEDS), rng.integers(FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    saved = {(row["center"], row["width"], row["scale"]): row for row in prediction["forecast"]}
    results, detail = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            samples, complete = {}, np.ones(len(SCALES), dtype=bool)
            for geometry in GEOMETRY_KEYS:
                hit, up, total = groups[center, *geometry, width].transpose(2, 0, 1)
                resolved = np.isfinite(hit).sum(axis=0)
                complete &= resolved == FRESH_SEEDS
                samples[geometry] = ratio_of_sums(up[draws].sum(axis=1), total[draws].sum(axis=1))
                detail.append({"center": center, "width": width, "geometry": geometry[0], "radial_step": geometry[1],
                               "scales": [{"scale": scale, "reached": int(n), "resolved": int(count),
                                           "upward_fraction": estimate(boot)}
                                          for scale, n, count, boot in zip(
                                              SCALES, np.nansum(hit, axis=0), resolved, samples[geometry].T)]})
            gap = samples[PRIMARY_GEOMETRY] - np.mean([r for g, r in samples.items() if g != PRIMARY_GEOMETRY], axis=0)
            rows = []
            for index, scale in enumerate(SCALES):
                model = saved[center, width, scale]
                geometric = score_forecast(gap[:, index], model["geometry"], bool(complete[index]))
                fresh = score_forecast(gap[:, index], model["fresh"], bool(complete[index]))
                error_gain = estimate(np.abs(model["fresh"] - gap[:, index]) - np.abs(model["geometry"] - gap[:, index]))
                rows.append({"scale": scale, "observed": estimate(gap[:, index]), "fresh": fresh, "geometry": geometric,
                             "geometry_error_reduction": error_gain})
            results.append({"center": center, "width": width, "scales": rows,
                            "observed_full_minus_zero": estimate(gap[:, 1] - gap[:, 0]),
                            "predicted_full_minus_zero": rows[1]["geometry"]["prediction"] - rows[0]["geometry"]["prediction"]})
    return detail, results


def draw_results(training, results, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, len(WIDTHS), sharey="row", figsize=(10.5, 7), layout="constrained")
    colors = ("#2d6f89", "#ad5539")
    for column, width in enumerate(WIDTHS):
        top, bottom = axes[:, column]
        change = next(row for row in training if row["width"] == width)
        for index, label, field, color in zip(range(2), ("Zero shift", "Full shift"), ("zero", "full"), colors):
            point = change[field]
            top.plot(index, 100 * point["estimate"], "o", color=color)
            top.vlines(index, *[100 * v for v in point["interval"]], color=color, linewidth=1.4)
        top.set(title=f"Bath half-width {width:g}", xticks=(0, 1), xticklabels=("Zero shift", "Full shift"), xlim=(-0.35, 1.35))
        for center, color, offset in zip(NEW_CENTERS, colors, (-0.025, 0.025)):
            outcome = next(row for row in results if row["width"] == width and row["center"] == center)
            axis_values = np.asarray(SCALES) + offset
            predicted = [100 * row["geometry"]["prediction"] for row in outcome["scales"]]
            observed = [100 * row["observed"]["estimate"] for row in outcome["scales"]]
            bottom.plot(axis_values, predicted, "--", color=color, label=f"{center} forecast")
            bottom.plot(axis_values, observed, "o", color=color, label=f"{center} observed")
            for x, row in zip(axis_values, outcome["scales"]):
                bottom.vlines(x, *[100 * v for v in row["observed"]["interval"]], color=color, linewidth=1.3)
        bottom.set(xlabel="Fraction of elastic shift in bath rates", xticks=SCALES)
        for axis in (top, bottom):
            axis.axhline(0, color="0.6", linewidth=0.8)
            axis.grid(axis="y", alpha=0.15)
    axes[0, 0].set_ylabel("Geometry correction (percentage points)")
    axes[1, 0].set_ylabel("Upward-jump gap (percentage points)")
    axes[1, -1].legend(fontsize=8)
    fig.suptitle("v68 — elastic dependence of carried geometry")
    fig.savefig(output / "fraymus_v68_geometry_detuning.png", dpi=160)
    plt.close(fig)


def labeled_forecasts(prediction):
    """Read the ordered group forecasts, including the first frozen archive."""
    order = list(product(NEW_CENTERS, WIDTHS, SCALES, GEOMETRY_KEYS))
    rows = prediction["groups"]
    if len(rows) != len(order):
        raise ValueError("Incomplete per-geometry forecast")
    normalized = []
    for row, (center, width, scale, geometry) in zip(rows, order):
        if (row["center"], row["width"], row["scale"], row["radial_step"]) != (center, width, scale, geometry[1]):
            raise ValueError("Unexpected per-geometry forecast order")
        if isinstance(row["geometry"], str):
            if row["geometry"] != geometry[0]:
                raise ValueError("Unexpected geometry label in forecast")
            fresh, adjusted = row["fresh_upward_fraction"], row["adjusted_upward_fraction"]
        else:
            fresh, adjusted = row["fresh"], row["geometry"]
        normalized.append({"center": center, "width": width, "scale": scale, "geometry": geometry[0],
                           "radial_step": geometry[1], "fresh_upward_fraction": fresh,
                           "adjusted_upward_fraction": adjusted})
    return normalized


def report_results(output):
    path = output / "fraymus_v68_prediction.json"
    prediction = json.loads(path.read_text(encoding="utf-8"))
    digest = sha256(path)
    groups = read_walks(output / "fraymus_v68_heldout.jsonl", digest)
    detail, results = compare_outcomes(groups, prediction)
    report = {"prediction_sha256": digest, "training_contrasts": prediction["training_contrasts"],
              "heldout_paths": len(detail) * FRESH_SEEDS * len(SCALES), "group_forecasts": labeled_forecasts(prediction),
              "details": detail, "outcomes": results}
    output_json(output / "fraymus_v68_results.json", report)
    draw_results(prediction["training_contrasts"], results, output)
    for row in prediction["training_contrasts"]:
        print(f"Width {row['width']}: full geometry effect {row['full']['estimate']:+.3f}, "
              f"zero {row['zero']['estimate']:+.3f}, residual passes {row['passes']}.", flush=True)
    for row in results:
        print(f"{row['center']} width {row['width']}: full minus zero "
              f"{row['observed_full_minus_zero']['estimate']:+.3f} observed, "
              f"{row['predicted_full_minus_zero']:+.3f} predicted.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--v67-captures", type=Path, default=Path("outputs/fraymus_v67_captured_rates.jsonl"))
    parser.add_argument("--v66-profiles", type=Path, default=Path("outputs/fraymus_v66_profiles.jsonl"))
    parser.add_argument("--stage", default="all", choices=("all", "carried", "profiles", "prediction", "held-out", "report"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "carried"):
        run_carried(args.output, args.v67_captures, args.workers)
    if args.stage in ("all", "profiles"):
        run_profiles(args.output, args.workers)
    if args.stage in ("all", "prediction"):
        save_prediction(args.output, args.v66_profiles)
    if args.stage in ("all", "held-out"):
        run_heldout(args.output, args.workers)
    if args.stage in ("all", "report"):
        report_results(args.output)


if __name__ == "__main__":
    main()
