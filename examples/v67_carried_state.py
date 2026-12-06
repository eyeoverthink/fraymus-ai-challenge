"""v67: separate carried geometry and excitation and forecast new-window growth."""

import argparse
from collections import defaultdict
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
    CANONICAL_NODES, CANONICAL_TOLERANCE, output_json, pack_state, prepare_rings, rate_ledger, run_jobs, sha256,
    stream_rows,
)
from examples.v65_elastic_shift import describe_group, estimate, summarize_path
from examples.v66_loss_mechanism import (
    HELDOUT_SEED as REPLAY_SEED, NEW_CENTERS as TRAINING_CENTERS, forecast_check, forecast_walk,
)


NEW_CENTERS = (min(TRAINING_CENTERS) - 2 * PLACEBO_OFFSET, max(TRAINING_CENTERS) + 2 * PLACEBO_OFFSET)
CAPTURE_REPLICATES = 8
STATE_SEED, HELDOUT_SEED, BOOTSTRAP_SEED = 6701, 6702, 6703
VARIANTS = ("fresh", "geometry", "excitation", "both")
FIELDS = ("center", "geometry", "radial_step", "width", "replicate")


def protocol():
    return {"new_centers": list(NEW_CENTERS), "training_centers": list(TRAINING_CENTERS),
            "primary_width": WIDTHS[0], "widths": list(WIDTHS), "geometries": [list(g) for g in GEOMETRY_KEYS],
            "jump_budget": JUMP_BUDGET, "radius": RADIUS, "start_offset": START_OFFSET, "elastic_scale": 1.0,
            "capture_replicates": CAPTURE_REPLICATES, "heldout_replicates": FRESH_SEEDS,
            "state_seed": STATE_SEED, "heldout_seed": HELDOUT_SEED, "bootstrap_seed": BOOTSTRAP_SEED,
            "canonical_nodes": CANONICAL_NODES, "variants": list(VARIANTS), "method": "all-site", "reset_rate": 0,
            "primary_endpoint": "absolute error in the primary-minus-control discretionary upward fraction",
            "primary_rule": "both corrections strictly improve on fresh-only at each new narrow-bath center"}


def choose_snapshot(path, center, seed):
    sizes = np.asarray(path["sizes"])
    eligible = np.flatnonzero((sizes[1:-1] > center) & (sizes[1:-1] < center + RADIUS)) + 1
    if not len(eligible):
        raise ValueError("A training trajectory has no discretionary jump after preparation")
    rng = np.random.default_rng([STATE_SEED, seed])
    return int(rng.choice(eligible)), len(eligible)


def stop_walk(center):
    def stop(size, time, jumps):
        return size == center or jumps >= JUMP_BUDGET

    return stop


def replay_job(job):
    meta, angle, phases, initial, archived, expected = job
    center, label, advance, width, seed = (meta[key] for key in FIELDS)
    uniform = label == UNIFORM
    snapshot_jump, eligible_count = choose_snapshot(archived, center, seed)
    captured = []

    def observe(state, spectrum, level, jumps):
        if jumps == snapshot_jump:
            captured.append((state, float(spectrum.energies[level]), level))

    path = resolved_walk(initial, phases, angle, advance, uniform, width, np.random.default_rng([REPLAY_SEED, seed]),
                         all_sites=True, reset_rate=0, spectrum_for=cached_spectrum(uniform),
                         window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON,
                         stop_at_jump=stop_walk(center), observe_jump=observe)
    if path != archived or len(captured) != 1:
        raise ValueError("The training replay or captured state differs from v66")
    state, energy, mode = captured[0]
    ledger = rate_ledger(state, phases, angle, advance, uniform, (width,), level=mode)
    exact_growth, exact_loss = ledger["grow_loss"]["driven"]
    actual = exact_growth / (exact_growth + exact_loss)
    carried_canonical = ledger["canonical_up"][str(width)]
    exact = None
    if expected:
        exact = rate_ledger(state, phases, angle, advance, uniform, (width,), nodes=None)["canonical_up"][str(width)]
    return {**meta, "jump": snapshot_jump, "eligible_jumps": eligible_count, "size": len(state.birth_ranks),
            "level": mode, "level_energy": energy, "state": pack_state(state),
            "canonical_on_carried": carried_canonical, "actual_on_carried": actual,
            "growth_rate": exact_growth, "loss_rate": exact_loss, "canonical_exact_check": exact}


def run_replays(output, workers, v66_paths):
    histories = prepare_rings(tuple(center + START_OFFSET for center in TRAINING_CENTERS))
    geometry_specs = {(label, advance): angle for label, angle, advance in GEOMETRY_SPECS}
    jobs = []
    for row in stream_rows(v66_paths):
        if row["replicate"] >= CAPTURE_REPLICATES:
            continue
        meta = {key: row[key] for key in FIELDS}
        center, geometry, width = row["center"], (row["geometry"], row["radial_step"]), row["width"]
        angle = geometry_specs[geometry]
        phases, states = histories[angle, geometry[1]]
        archived = next(path["path"] for path in row["paths"] if path["scale"] == 1.0)
        check_exact = geometry == PRIMARY_GEOMETRY and row["replicate"] == 0
        jobs.append((meta, angle, phases, states[center + START_OFFSET], archived, check_exact))
    expected = {(center, *geometry, width, rep) for center in TRAINING_CENTERS for geometry in GEOMETRY_KEYS
                for width in WIDTHS for rep in range(CAPTURE_REPLICATES)}
    actual = [tuple(job[0][key] for key in FIELDS) for job in jobs]
    if len(actual) != len(expected) or set(actual) != expected:
        raise ValueError("The v66 replay cohort is incomplete or duplicated")
    output_json(output / "fraymus_v67_replay_source.json", {"v66_heldout_sha256": sha256(v66_paths)})
    run_jobs(jobs, replay_job, output / "fraymus_v67_captured_rates.jsonl", workers, "fixed-size replays and rate audits")


def profile_job(job):
    center, label, angle, advance, phases, state, exact = job
    ledger = rate_ledger(state, phases, angle, advance, label == UNIFORM, WIDTHS,
                         nodes=None if exact else CANONICAL_NODES)
    return {"center": center, "geometry": label, "radial_step": advance, "exact": exact, **ledger}


def run_profiles(output, workers):
    output_json(output / "fraymus_v67_protocol.json", protocol())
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
    run_jobs(jobs, profile_job, output / "fraymus_v67_profiles.jsonl", workers, "fresh rate profiles")


def training_reference(path):
    reference = {}
    for row in stream_rows(path):
        if row["exact"]:
            continue
        for case in row["rates"]:
            if case["scale"] == 1.0:
                key = row["center"], row["geometry"], row["radial_step"], case["width"], row["size"]
                if key in reference:
                    raise ValueError("Duplicate v66 prepared probability")
                reference[key] = case["up_probability"]
    return reference


def split_probability(fresh, canonical, actual):
    return canonical - fresh, actual - canonical


def weighted_effects(group, draws):
    selected = group[draws]
    return (selected[..., :2] * selected[..., 2, None]).sum(axis=1) / selected[..., 2].sum(axis=1)[:, None]


def training_effects(captures, reference):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.vstack((np.arange(CAPTURE_REPLICATES),
                       rng.integers(CAPTURE_REPLICATES, size=(BOOTSTRAPS, CAPTURE_REPLICATES))))
    grouped, checks = defaultdict(dict), []
    for row in stream_rows(captures):
        key = tuple(row[name] for name in FIELDS)
        fresh = reference[(*key[:-1], row["size"])]
        change = split_probability(fresh, row["canonical_on_carried"], row["actual_on_carried"])
        seed = key[-1]
        if seed in grouped[key[:-1]]:
            raise ValueError("Duplicate replay seed")
        grouped[key[:-1]][seed] = (*change, row["eligible_jumps"])
        if row["canonical_exact_check"] is not None:
            checks.append({"cohort": "carried", "center": row["center"], "geometry": row["geometry"],
                           "radial_step": row["radial_step"], "size": row["size"], "width": row["width"],
                           "absolute_error": abs(row["canonical_on_carried"] - row["canonical_exact_check"])})
    details, estimates, samples = [], {}, {}
    for label, advance in GEOMETRY_KEYS:
        for width in WIDTHS:
            key = label, advance, width
            centers = []
            for center in TRAINING_CENTERS:
                cohort = grouped.pop((center, *key), {})
                if sorted(cohort) != list(range(CAPTURE_REPLICATES)):
                    raise ValueError("Unbalanced fixed-size state cohort")
                data = np.asarray([cohort[seed] for seed in range(CAPTURE_REPLICATES)], dtype=float)
                centers.append(weighted_effects(data, draws))
            averaged = np.mean(centers, axis=0)
            estimates[key] = averaged[0]
            samples[key] = averaged
            details.append({"geometry": label, "radial_step": advance, "width": width,
                            "geometry_effect": estimate(averaged[:, 0]), "excitation_effect": estimate(averaged[:, 1]),
                            "total_effect": estimate(averaged.sum(axis=1))})
    if grouped or len(checks) != 4:
        raise ValueError("Unexpected training groups or exact checks")
    contrasts = []
    for width in WIDTHS:
        primary = samples[(*PRIMARY_GEOMETRY, width)]
        controls = [samples[(*g, width)] for g in GEOMETRY_KEYS if g != PRIMARY_GEOMETRY]
        contrast = primary - np.mean(controls, axis=0)
        contrasts.append({"width": width, "geometry_effect": estimate(contrast[:, 0]),
                          "excitation_effect": estimate(contrast[:, 1]), "total_effect": estimate(contrast.sum(axis=1))})
    return estimates, details, contrasts, checks


def fresh_profiles(path):
    rates, exact = {}, {}
    for row in stream_rows(path):
        offset = row["size"] - row["center"]
        for width, value in row["canonical_up"].items():
            key = row["center"], row["geometry"], row["radial_step"], float(width), offset
            reference = exact if row["exact"] else rates
            if key in reference:
                raise ValueError("Duplicated fresh profile")
            reference[key] = value
    expected = {(center, *geometry, width, offset) for center in NEW_CENTERS for geometry in GEOMETRY_KEYS
                for width in WIDTHS for offset in range(1, RADIUS)}
    if set(rates) != expected or len(exact) != 8:
        raise ValueError("Fresh profiles or their exact checks are incomplete")
    checked = [{"cohort": "fresh", "center": k[0], "geometry": k[1], "radial_step": k[2], "size": k[0] + k[4],
                "width": k[3], "absolute_error": abs(rates[k] - value)} for k, value in exact.items()]
    return rates, checked


def forecast_variants(fresh, geometry, excitation):
    probabilities = np.asarray(fresh)
    first_up = probabilities[START_OFFSET - 1]
    variants = {}
    for name, adjustment in zip(VARIANTS, (0.0, geometry, excitation, geometry + excitation)):
        profile = probabilities + adjustment
        if np.any((profile <= 0) | (profile >= 1)):
            raise ValueError("A fitted probability correction goes outside the supported range")
        variants[name] = forecast_walk(profile, first_up=first_up)
    return variants


def save_prediction(output, v66_profiles):
    spec = output / "fraymus_v67_protocol.json"
    profiles = output / "fraymus_v67_profiles.jsonl"
    captured = output / "fraymus_v67_captured_rates.jsonl"
    if json.loads(spec.read_text(encoding="utf-8")) != protocol():
        raise ValueError("The saved protocol differs from this prediction")
    fitted, training, contrasts, carried_checks = training_effects(captured, training_reference(v66_profiles))
    rates, fresh_checks = fresh_profiles(profiles)
    checks = carried_checks + fresh_checks
    maximum_error = max(row["absolute_error"] for row in checks)
    output_json(output / "fraymus_v67_canonical_checks.json",
                {"tolerance": CANONICAL_TOLERANCE, "max_absolute_error": maximum_error, "checks": checks})
    if maximum_error > CANONICAL_TOLERANCE:
        raise ValueError(f"Canonical comparison error {maximum_error:g} exceeds the tolerance")
    forecasts, gaps = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            predicted = {}
            for geometry in GEOMETRY_KEYS:
                fresh = [rates[center, *geometry, width, offset] for offset in range(1, RADIUS)]
                variants = forecast_variants(fresh, *fitted[*geometry, width])
                predicted[geometry] = [variants[name]["upward_fraction"] for name in VARIANTS]
                forecasts.append({"center": center, "width": width, "geometry": geometry[0], "radial_step": geometry[1],
                                  "fresh_profile": fresh, "model": variants})
            contrast = predicted[PRIMARY_GEOMETRY] - np.mean([v for g, v in predicted.items() if g != PRIMARY_GEOMETRY], axis=0)
            gaps.append({"center": center, "width": width, "prediction": dict(zip(VARIANTS, contrast.tolist()))})
    path = output / "fraymus_v67_prediction.json"
    output_json(path, {"protocol_sha256": sha256(spec), "profiles_sha256": sha256(profiles),
                       "captured_rates_sha256": sha256(captured), "v66_profiles_sha256": sha256(v66_profiles),
                       "training": training, "training_primary_minus_controls": contrasts,
                       "max_canonical_error": maximum_error, "forecast": forecasts, "gaps": gaps})
    print(f"Saved held-out predictions for {NEW_CENTERS} ({sha256(path)}).", flush=True)


def heldout_job(job):
    center, label, angle, advance, width, phases, initial, seed, digest = job
    uniform = label == UNIFORM
    path = resolved_walk(initial, phases, angle, advance, uniform, width, np.random.default_rng([HELDOUT_SEED, seed]),
                         all_sites=True, reset_rate=0, spectrum_for=cached_spectrum(uniform),
                         window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON,
                         stop_at_jump=stop_walk(center))
    return dict(zip(FIELDS, (center, label, advance, width, seed)), prediction_sha256=digest, path=path)


def run_heldout(output, workers):
    saved = output / "fraymus_v67_prediction.json"
    prediction = json.loads(saved.read_text(encoding="utf-8"))
    sources = {"protocol": "fraymus_v67_protocol.json", "profiles": "fraymus_v67_profiles.jsonl",
               "captured_rates": "fraymus_v67_captured_rates.jsonl"}
    if any(prediction[name + "_sha256"] != sha256(output / filename) for name, filename in sources.items()):
        raise ValueError("The saved forecast no longer matches its inputs")
    histories = prepare_rings(tuple(center + START_OFFSET for center in NEW_CENTERS))
    digest = sha256(saved)
    jobs = [(center, label, angle, advance, width, phases, states[center + START_OFFSET], seed, digest)
            for seed in range(FRESH_SEEDS) for width in WIDTHS for label, angle, advance in GEOMETRY_SPECS
            for phases, states in (histories[angle, advance],) for center in NEW_CENTERS]
    run_jobs(jobs, heldout_job, output / "fraymus_v67_heldout.jsonl", workers, "held-out trajectories")


def heldout_groups(path, forecast_hash):
    groups = defaultdict(dict)
    for row in stream_rows(path):
        key = tuple(row[name] for name in FIELDS)
        if (row["prediction_sha256"] != forecast_hash or row["path"]["resets"]
                or key[-1] in groups[key[:-1]]):
            raise ValueError("Unexpected or unmatched held-out walk")
        groups[key[:-1]][key[-1]] = summarize_path(row["path"], row["center"])
    expected = {(center, *geometry, width) for center in NEW_CENTERS for geometry in GEOMETRY_KEYS for width in WIDTHS}
    if set(groups) != expected or any(sorted(rows) != list(range(FRESH_SEEDS)) for rows in groups.values()):
        raise ValueError("Held-out groups are unbalanced")
    return {key: np.asarray([rows[seed] for seed in range(FRESH_SEEDS)]) for key, rows in groups.items()}


def compare_forecasts(groups, prediction):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.vstack((np.arange(FRESH_SEEDS), rng.integers(FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    by_group, outcomes = [], []
    for row in prediction["gaps"]:
        center, width = row["center"], row["width"]
        fractions = {}
        complete = True
        for geometry in GEOMETRY_KEYS:
            group = groups[center, *geometry, width]
            hit, up, total = group.T
            resolved = int(np.isfinite(hit).sum())
            complete = complete and resolved == FRESH_SEEDS
            denominator = total[draws].sum(axis=1)
            fractions[geometry] = np.divide(up[draws].sum(axis=1), denominator, where=denominator > 0,
                                              out=np.full(denominator.shape, np.nan, dtype=float))
            by_group.append({"center": center, "width": width, "geometry": geometry[0], "radial_step": geometry[1],
                             "reached": int(np.nansum(hit)), "resolved": resolved,
                             "upward_fraction": estimate(fractions[geometry])})
        gap = fractions[PRIMARY_GEOMETRY] - np.mean([v for g, v in fractions.items() if g != PRIMARY_GEOMETRY], axis=0)
        baseline_error = np.abs(row["prediction"]["fresh"] - gap)
        results = {}
        for name in VARIANTS:
            predicted = row["prediction"][name]
            absolute = np.abs(predicted - gap)
            change = estimate(baseline_error - absolute)
            comparison = forecast_check(gap, predicted, complete)
            results[name] = {**comparison, "absolute_prediction_error": estimate(absolute),
                             "error_reduction_vs_fresh": change,
                             "improves_on_fresh": (complete and change["estimate"] is not None and change["estimate"] > 0)}
        outcomes.append({"center": center, "width": width, "observed_gap": estimate(gap), "variants": results})
    return by_group, outcomes


def draw_results(outcomes, contrasts, output):
    import matplotlib.pyplot as plt

    colors = ("#314d61", "#3c8687", "#b35b45", "#775a8a")
    labels = ("Fresh only", "Geometry", "Excitation", "Both")
    fig, axes = plt.subplots(2, len(WIDTHS), figsize=(10.5, 7), sharey="row", layout="constrained")
    for column, width in enumerate(WIDTHS):
        top, bottom = axes[:, column]
        relevant = [row for row in outcomes if row["width"] == width]
        for index, row in enumerate(relevant):
            observed = row["observed_gap"]
            top.vlines(index, *(100 * q for q in observed["interval"]), color="#858585", linewidth=2)
            top.plot(index, 100 * observed["estimate"], "o", color="#242424", label="Observed" if index == 0 else None)
            for offset, name, label, color in zip((-0.22, -0.11, 0.11, 0.22), VARIANTS, labels, colors):
                value = row["variants"][name]["predicted_gap"]
                top.plot(index + offset, 100 * value, "D", color=color, label=label if index == 0 else None)
        top.set(title=f"Bath half-width {width:g}", xlabel="New center", xticks=range(len(NEW_CENTERS)),
                xticklabels=NEW_CENTERS)
        trace = next(row for row in contrasts if row["width"] == width)
        for index, (key, color) in enumerate(zip(("geometry_effect", "excitation_effect", "total_effect"), colors[1:])):
            values = trace[key]
            bottom.vlines(index, *(100 * q for q in values["interval"]), color=color, linewidth=1.5)
            bottom.plot(index, 100 * values["estimate"], "o", color=color)
        bottom.set(xticks=range(3), xticklabels=("Geometry", "Excitation", "Both"))
        for axis in (top, bottom):
            axis.axhline(0, color="#888888", linewidth=0.8)
            axis.grid(axis="y", alpha=0.15)
    axes[0, 0].set_ylabel("Upward-jump gap (percentage points)")
    axes[1, 0].set_ylabel("Training correction (percentage points)")
    axes[0, -1].legend(fontsize=8, loc="upper right")
    fig.suptitle("v67 — fixed-size carried-state effects and held-out forecasts")
    fig.savefig(output / "fraymus_v67_carried_state.png", dpi=160)
    plt.close(fig)


def report_results(output):
    path = output / "fraymus_v67_prediction.json"
    prediction = json.loads(path.read_text(encoding="utf-8"))
    digest = sha256(path)
    groups = heldout_groups(output / "fraymus_v67_heldout.jsonl", digest)
    details, outcomes = compare_forecasts(groups, prediction)
    primary = [row for row in outcomes if row["width"] == WIDTHS[0]]
    report = {"prediction_sha256": digest, "fresh_trajectories": len(details) * FRESH_SEEDS,
              "both_improves_in_each_narrow_window": all(r["variants"]["both"]["improves_on_fresh"] for r in primary),
              "outcomes": outcomes, "heldout_summary": details}
    output_json(output / "fraymus_v67_results.json", report)
    draw_results(outcomes, prediction["training_primary_minus_controls"], output)
    for row in outcomes:
        print(f"{row['center']} width {row['width']}: observed {row['observed_gap']['estimate']:+.3f}, "
              f"fresh {row['variants']['fresh']['predicted_gap']:+.3f}, both {row['variants']['both']['predicted_gap']:+.3f}, "
              f"improves {row['variants']['both']['improves_on_fresh']}.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--v66-paths", type=Path, default=Path("outputs/fraymus_v66_heldout.jsonl"))
    parser.add_argument("--v66-profiles", type=Path, default=Path("outputs/fraymus_v66_profiles.jsonl"))
    parser.add_argument("--stage", default="all", choices=("all", "replay", "profiles", "prediction", "held-out", "report"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "replay"):
        run_replays(args.output, args.workers, args.v66_paths)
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
