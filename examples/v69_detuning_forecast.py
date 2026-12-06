"""v69: forecast carried geometry from the elastic loss detuning of each ring."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import WIDTHS
from examples.v52_growth_front import UNIFORM
from examples.v59_reset_sweep import BOOTSTRAPS
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import PLACEBO_OFFSET
from examples.v63_transport_decomposition import FRESH_SEEDS, JUMP_BUDGET
from examples.v64_rate_audit import (
    CANONICAL_NODES, CANONICAL_TOLERANCE, log_odds, output_json, prepare_rings, rate_ledger, run_jobs, sha256, stream_rows,
)
from examples.v65_elastic_shift import estimate, ratio_of_sums
from examples.v66_loss_mechanism import MAX_BIAS_ERROR, forecast_walk
from examples.v67_carried_state import CAPTURE_REPLICATES, FIELDS, TRAINING_CENTERS
from examples.v68_geometry_detuning import (
    NEW_CENTERS as PREVIOUS_CENTERS, SCALES, heldout_job as paired_walk, read_walks, reference_profiles, score_forecast,
)


NEW_CENTERS = (min(PREVIOUS_CENTERS) - 2 * PLACEBO_OFFSET, max(PREVIOUS_CENTERS) + 2 * PLACEBO_OFFSET)
HELDOUT_SEED, BOOTSTRAP_SEED = 6901, 6902
BASELINES = ("fresh", "v68_constant", "constant", "detuning")
DETUNING_TOLERANCE = 0.01


def protocol():
    return {"new_centers": list(NEW_CENTERS), "training_centers": list(TRAINING_CENTERS), "widths": list(WIDTHS),
            "primary_width": WIDTHS[0], "elastic_scales": list(SCALES), "geometries": [list(g) for g in GEOMETRY_KEYS],
            "first_passage_jumps": JUMP_BUDGET, "start_offset": START_OFFSET, "radius": RADIUS,
            "fresh_seeds": FRESH_SEEDS, "heldout_seed": HELDOUT_SEED, "bootstrap_seed": BOOTSTRAP_SEED,
            "bootstrap_draws": BOOTSTRAPS, "canonical_nodes": CANONICAL_NODES,
            "rate_profile_tolerance": CANONICAL_TOLERANCE, "detuning_tolerance": DETUNING_TOLERANCE,
            "forecast_tolerance": MAX_BIAS_ERROR,
            "method": "all-site", "reset_rate": 0, "models": list(BASELINES),
            "detuning_feature": "log spectral-only loss at full shift divided by loss at zero shift",
            "primary_rule": "smaller absolute gap error than the equal-link constant log-odds correction "
                            "at both new narrow-bath centers with full shift"}


def profile_job(job):
    label, angle, advance, phases, state, widths, exact = job
    ledger = rate_ledger(state, phases, angle, advance, label == UNIFORM, widths, nodes=None if exact else CANONICAL_NODES,
                         scales=SCALES, measure_detuning=True)
    return {"geometry": label, "radial_step": advance, "exact": exact, **ledger}


def run_profiles(output, carried, workers):
    output_json(output / "fraymus_v69_protocol.json", protocol())
    needed = defaultdict(set)
    for row in stream_rows(carried):
        needed[row["geometry"], row["radial_step"], row["size"]].add(row["width"])
    for label, advance in GEOMETRY_KEYS:
        for center in NEW_CENTERS:
            for offset in range(1, RADIUS):
                needed[label, advance, center + offset].update(WIDTHS)
    angles = {(label, advance): angle for label, angle, advance in GEOMETRY_SPECS}
    histories = prepare_rings(tuple(sorted({key[-1] for key in needed})))
    jobs = []
    for (label, advance, size), widths in sorted(needed.items()):
        angle = angles[label, advance]
        phases, states = histories[angle, advance]
        job = label, angle, advance, phases, states[size], tuple(sorted(widths))
        jobs.append((*job, False))
        if ((label, advance) == PRIMARY_GEOMETRY or label == UNIFORM) and size in {c + START_OFFSET for c in NEW_CENTERS}:
            jobs.append((*job, True))
    run_jobs(jobs, profile_job, output / "fraymus_v69_rate_profiles.jsonl", workers, "ring detuning profiles")


def read_profiles(path):
    profiles, exact = {}, {}
    for row in stream_rows(path):
        targets = exact if row["exact"] else profiles
        for width, detuning in row["loss_detuning"].items():
            width = float(width)
            key = row["geometry"], row["radial_step"], width, row["size"]
            probabilities = {p["scale"]: p["up_probability"] for p in row["scale_probabilities"] if p["width"] == width}
            if key in targets or set(probabilities) != set(SCALES):
                raise ValueError("Duplicate or incomplete rate profile")
            targets[key] = {"d": detuning, "zero": probabilities[0.0], "full": probabilities[1.0]}
    if len(exact) != 8:
        raise ValueError("Expected eight full-sum width comparisons")
    check = []
    for key, full in exact.items():
        sampled = profiles[key]
        check.append({"geometry": key[0], "width": key[2], "size": key[3],
                      "probability_error": max(abs(full[c] - sampled[c]) for c in ("zero", "full")),
                      "detuning_error": abs(full["d"] - sampled["d"])})
    return profiles, check


def fit_slope(detuning, response, weights):
    """Weighted through-zero slope, with the invariant uniform limit."""
    if np.max(np.abs(detuning)) <= 1e-12:
        return 0.0
    return float(np.dot(weights, detuning * response) / np.dot(weights, detuning**2))


def fit_geometry(cohorts):
    """Give the two training centers equal weight and retain exposure weights within them."""
    batches = [np.asarray(group, dtype=float) for group in cohorts]
    weights = np.concatenate([rows[:, -1] / rows[:, -1].sum() / len(batches) for rows in batches])
    d, base, effect, p_zero, p_full, _ = np.concatenate(batches).T
    slope = fit_slope(d, effect, weights)
    constant = float(np.dot(weights, effect))
    return {"zero_log_odds_offset": float(np.dot(weights, base)), "elastic_constant": constant, "slope": slope,
            "v68_zero_probability_offset": float(np.dot(weights, p_zero)),
            "v68_full_probability_offset": float(np.dot(weights, p_full)),
            "training_detuning_range": [float(d.min()), float(d.max())],
            "constant_rmse": float(np.sqrt(np.dot(weights, (effect - constant)**2))),
            "detuning_rmse": float(np.sqrt(np.dot(weights, (effect - slope * d)**2)))}


def fit_training(path, profiles, earlier):
    groups = defaultdict(dict)
    for row in stream_rows(path):
        key = tuple(row[k] for k in FIELDS)
        n = row["size"]
        fresh = profiles[(*key[1:-1], n)]
        canonical = [earlier[(*key[:-1], n, scale)] for scale in SCALES]
        if max(abs(x - fresh[k]) for x, k in zip(canonical, ("zero", "full"))) > 1e-12:
            raise ValueError("v69 prepared rates differ from the matched v66 profiles")
        old, full = log_odds(row["zero"]) - log_odds(canonical[0]), log_odds(row["full"]) - log_odds(canonical[1])
        if key[-1] in groups[key[:-1]]:
            raise ValueError("Duplicate training capture")
        groups[key[:-1]][key[-1]] = (fresh["d"], old, full - old, row["zero"] - canonical[0],
                                    row["full"] - canonical[1], row["eligible_jumps"])
    models = {}
    for geometry in GEOMETRY_KEYS:
        for width in WIDTHS:
            cohorts = []
            for center in TRAINING_CENTERS:
                group = groups.pop((center, *geometry, width), {})
                if sorted(group) != list(range(CAPTURE_REPLICATES)):
                    raise ValueError("The carried calibration cohort is unbalanced")
                cohorts.append([group[j] for j in range(CAPTURE_REPLICATES)])
            models[(*geometry, width)] = fit_geometry(cohorts)
    if groups:
        raise ValueError("Unexpected training centers")
    return models


def growth_models(profile, detuning, fit, scale):
    prepared = np.asarray(profile)
    first = prepared[START_OFFSET - 1]
    logit = log_odds(prepared)
    residual = fit["zero_log_odds_offset"]
    probability_shift = fit["v68_full_probability_offset" if scale else "v68_zero_probability_offset"]
    forecasts = {"fresh": prepared, "v68_constant": prepared + probability_shift,
                 "constant": 1 / (1 + np.exp(-logit - residual - scale * fit["elastic_constant"])),
                 "detuning": 1 / (1 + np.exp(-logit - residual - scale * fit["slope"] * detuning))}
    if np.any((forecasts["v68_constant"] <= 0) | (forecasts["v68_constant"] >= 1)):
        raise ValueError("The prior probability correction produced an invalid profile")
    return {name: forecast_walk(p, first_up=first)["upward_fraction"] for name, p in forecasts.items()}


def save_prediction(output, carried, v66_profiles):
    spec = output / "fraymus_v69_protocol.json"
    path = output / "fraymus_v69_rate_profiles.jsonl"
    if json.loads(spec.read_text(encoding="utf-8")) != protocol():
        raise ValueError("The saved protocol differs from this prediction")
    profiles, checks = read_profiles(path)
    max_probability = max(row["probability_error"] for row in checks)
    max_detuning = max(row["detuning_error"] for row in checks)
    output_json(output / "fraymus_v69_exact_checks.json",
                {"max_probability_error": max_probability, "max_detuning_error": max_detuning, "checks": checks})
    if max_probability > CANONICAL_TOLERANCE or max_detuning > DETUNING_TOLERANCE:
        raise ValueError("The canonical profile exceeded an exact-sum tolerance")
    earlier, _ = reference_profiles(v66_profiles)
    models = fit_training(carried, profiles, earlier)
    forecasts, groups = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            for scale in SCALES:
                values = {}
                for geometry in GEOMETRY_KEYS:
                    arm = [profiles[*geometry, width, center + offset] for offset in range(1, RADIUS)]
                    p = [row["full" if scale else "zero"] for row in arm]
                    d = np.array([row["d"] for row in arm])
                    fit = models[(*geometry, width)]
                    forecast = growth_models(p, d, fit, scale)
                    low, high = fit["training_detuning_range"]
                    outside = int(np.count_nonzero((d < low - 1e-12) | (d > high + 1e-12))) if scale else 0
                    groups.append({"center": center, "geometry": geometry[0], "radial_step": geometry[1],
                                   "width": width, "scale": scale, "up_by_size": p, "detuning_by_size": d.tolist(),
                                   "outside_training_detuning_range": outside, "model": forecast})
                    values[geometry] = forecast
                contrast = {name: float(values[PRIMARY_GEOMETRY][name] -
                            np.mean([x[name] for g, x in values.items() if g != PRIMARY_GEOMETRY])) for name in BASELINES}
                forecasts.append({"center": center, "width": width, "scale": scale, "model": contrast})
    result = {"protocol_sha256": sha256(spec), "profiles_sha256": sha256(path), "v68_carried_sha256": sha256(carried),
              "v66_profiles_sha256": sha256(v66_profiles), "max_probability_error": max_probability,
              "max_detuning_error": max_detuning, "groups": groups, "forecast": forecasts,
              "fits": [{"geometry": g, "radial_step": a, "width": w, **fitted} for (g, a, w), fitted in models.items()]}
    destination = output / "fraymus_v69_prediction.json"
    output_json(destination, result)
    print(f"Froze detuning forecasts for {NEW_CENTERS} ({sha256(destination)}).", flush=True)


def walk_job(job):
    return paired_walk(job, seed_base=HELDOUT_SEED)


def run_heldout(output, workers):
    path = output / "fraymus_v69_prediction.json"
    saved = json.loads(path.read_text(encoding="utf-8"))
    if (saved["protocol_sha256"] != sha256(output / "fraymus_v69_protocol.json") or
            saved["profiles_sha256"] != sha256(output / "fraymus_v69_rate_profiles.jsonl")):
        raise ValueError("Rate profiles or protocol changed after the forecast was frozen")
    histories = prepare_rings(tuple(center + START_OFFSET for center in NEW_CENTERS))
    digest = sha256(path)
    jobs = [(center, label, angle, advance, width, phases, states[center + START_OFFSET], seed, digest)
            for seed in range(FRESH_SEEDS) for label, angle, advance in GEOMETRY_SPECS
            for phases, states in (histories[angle, advance],) for width in WIDTHS for center in NEW_CENTERS]
    run_jobs(jobs, walk_job, output / "fraymus_v69_heldout.jsonl", workers, "held-out walk pairs")


def compare_outcomes(groups, prediction):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    samples = np.vstack((np.arange(FRESH_SEEDS), rng.integers(FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    comparisons, details = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            probabilities, complete = {}, np.ones(len(SCALES), dtype=bool)
            for geometry in GEOMETRY_KEYS:
                hit, up, count = groups[center, *geometry, width].transpose(2, 0, 1)
                finished = np.isfinite(hit).sum(axis=0)
                complete &= finished == FRESH_SEEDS
                probabilities[geometry] = ratio_of_sums(up[samples].sum(axis=1), count[samples].sum(axis=1))
                details.append({"center": center, "width": width, "geometry": geometry[0], "radial_step": geometry[1],
                                "scales": [{"scale": scale, "reached": int(n), "resolved": int(m),
                                            "upward_fraction": estimate(q)}
                                           for scale, n, m, q in zip(
                                               SCALES, np.nansum(hit, axis=0), finished, probabilities[geometry].T)]})
            gaps = probabilities[PRIMARY_GEOMETRY] - np.mean([p for g, p in probabilities.items() if g != PRIMARY_GEOMETRY],
                                                            axis=0)
            rows = []
            for index, scale in enumerate(SCALES):
                observed = gaps[:, index]
                cases = next(row["model"] for row in prediction["forecast"]
                             if (row["center"], row["width"], row["scale"]) == (center, width, scale))
                scores = {name: score_forecast(observed, p, bool(complete[index])) for name, p in cases.items()}
                gain = estimate(np.abs(cases["constant"] - observed) - np.abs(cases["detuning"] - observed))
                rows.append({"scale": scale, "observed": estimate(observed), "models": scores,
                             "detuning_error_reduction_vs_constant": gain,
                             "detuning_improves_on_constant": (bool(complete[index]) and gain["estimate"] is not None
                                                               and gain["estimate"] > 0)})
            comparisons.append({"center": center, "width": width, "scales": rows})
    return comparisons, details


def plot_results(comparisons, forecast, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, len(WIDTHS), sharey="row", figsize=(10.5, 7), layout="constrained")
    colors = ("#314d61", "#3d807d", "#b0533d", "#72558a")
    for column, width in enumerate(WIDTHS):
        upper, lower = axes[:, column]
        rows = [row for row in comparisons if row["width"] == width]
        for index, row in enumerate(rows):
            full = row["scales"][-1]
            obs = full["observed"]
            upper.vlines(index, *[100 * bound for bound in obs["interval"]], color="#888888")
            upper.plot(index, 100 * obs["estimate"], "o", color="#262626", label="Observed" if index == 0 else None)
            for off, name, label, color in zip((-0.22, -0.11, 0.11, 0.22), BASELINES,
                                               ("Fresh", "v68 constant", "Constant log odds", "Detuning"), colors):
                upper.plot(index + off, 100 * full["models"][name]["prediction"], "D",
                           color=color, label=label if index == 0 else None)
        upper.set(title=f"Bath half-width {width:g}", xlabel="New center", xticks=range(len(NEW_CENTERS)),
                  xticklabels=NEW_CENTERS)
        for center, color in zip(NEW_CENTERS, (colors[0], colors[2])):
            primary = next(row for row in forecast["groups"] if row["center"] == center and row["width"] == width
                           and row["scale"] == 1.0 and (row["geometry"], row["radial_step"]) == PRIMARY_GEOMETRY)
            lower.plot(range(1, RADIUS), primary["detuning_by_size"], "o-", markersize=3, color=color, label=str(center))
        lower.set(xlabel="Size above center", xticks=(1, 4, 8, 12, 15))
        for axis in (upper, lower):
            axis.grid(axis="y", alpha=0.15)
    axes[0, 0].set_ylabel("Upward-jump gap (percentage points)")
    axes[1, 0].set_ylabel("Prepared-ring spectral log-loss shift")
    axes[0, -1].legend(fontsize=8)
    axes[1, -1].legend(fontsize=8)
    fig.suptitle("v69 — per-ring detuning and full-shift forecasts")
    fig.savefig(output / "fraymus_v69_detuning_forecast.png", dpi=160)
    plt.close(fig)


def report_results(output):
    path = output / "fraymus_v69_prediction.json"
    prediction = json.loads(path.read_text(encoding="utf-8"))
    digest = sha256(path)
    groups = read_walks(output / "fraymus_v69_heldout.jsonl", digest, centers=NEW_CENTERS)
    results, details = compare_outcomes(groups, prediction)
    main = [row["scales"][-1]["detuning_improves_on_constant"] for row in results if row["width"] == WIDTHS[0]]
    report = {"prediction_sha256": digest, "heldout_paths": len(details) * FRESH_SEEDS * len(SCALES),
              "improves_at_both_primary_centers": all(main), "outcomes": results, "details": details}
    output_json(output / "fraymus_v69_results.json", report)
    plot_results(results, prediction, output)
    for row in results:
        full = row["scales"][-1]
        print(f"{row['center']} width {row['width']}: observed {full['observed']['estimate']:+.3f}, "
              f"constant {full['models']['constant']['prediction']:+.3f}, detuning {full['models']['detuning']['prediction']:+.3f}, "
              f"improves {full['detuning_improves_on_constant']}.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--v68-carried", type=Path, default=Path("outputs/fraymus_v68_carried_rates.jsonl"))
    parser.add_argument("--v66-profiles", type=Path, default=Path("outputs/fraymus_v66_profiles.jsonl"))
    parser.add_argument("--stage", default="all", choices=("all", "profiles", "prediction", "held-out", "report"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "profiles"):
        run_profiles(args.output, args.v68_carried, args.workers)
    if args.stage in ("all", "prediction"):
        save_prediction(args.output, args.v68_carried, args.v66_profiles)
    if args.stage in ("all", "held-out"):
        run_heldout(args.output, args.workers)
    if args.stage in ("all", "report"):
        report_results(args.output)


if __name__ == "__main__":
    main()
