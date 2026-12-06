"""v66: split the bath factors in site loss and forecast new-window growth bias."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import SITE_COST, WIDTHS, biased_reservoirs
from examples.v50_elastic_ring import WINDING
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import TIME
from examples.v59_reset_sweep import BOOTSTRAPS, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import PLACEBO_OFFSET, point_mean
from examples.v63_transport_decomposition import FRESH_SEEDS, JUMP_BUDGET
from examples.v64_rate_audit import (
    CANONICAL_NODES, CANONICAL_TOLERANCE, output_json, prepare_rings, rate_ledger, run_jobs, sha256, stream_rows,
    unpack_state,
)
from examples.v65_elastic_shift import (
    CENTERS as OLD_CENTERS, SCALES, describe_group, estimate, summarize_path, walk_job,
)
from fraymus.live_growth import loss
from fraymus.reservoir_rates import collective_state_link


NEW_CENTERS = (min(OLD_CENTERS) - 2 * PLACEBO_OFFSET, max(OLD_CENTERS) + 2 * PLACEBO_OFFSET)
TRACE_SEEDS = (0, 1)
HELDOUT_SEED, BOOTSTRAP_SEED = 6601, 6602
MAX_BIAS_ERROR = 0.02


def protocol():
    return {"new_centers": list(NEW_CENTERS), "previous_centers": list(OLD_CENTERS), "primary_width": WIDTHS[0],
            "widths": list(WIDTHS), "elastic_scales": list(SCALES), "geometries": [list(g) for g in GEOMETRY_KEYS],
            "jump_budget": JUMP_BUDGET, "radius": RADIUS, "start_offset": START_OFFSET,
            "heldout_seed": HELDOUT_SEED, "bootstrap_seed": BOOTSTRAP_SEED, "fresh_seeds": FRESH_SEEDS,
            "canonical_nodes": CANONICAL_NODES, "trace_seeds": list(TRACE_SEEDS),
            "max_bias_error": MAX_BIAS_ERROR,
            "primary_endpoint": "primary minus mean control discretionary upward jump fraction at full scale",
            "primary_rule": "positive forecast and observation with absolute error within two percentage points "
                            "and the forecast within its matched-seed 95% interval"}


def profile_job(job):
    center, label, angle, advance, phases, state, exact = job
    uniform = label == UNIFORM
    scales = (1.0,) if uniform else SCALES
    ledger = rate_ledger(state, phases, angle, advance, uniform, WIDTHS, nodes=None if exact else CANONICAL_NODES,
                         scales=scales)
    if uniform:
        outcomes = [{"width": width, "scale": scale, "up_probability": ledger["canonical_up"][str(width)]}
                    for width in WIDTHS for scale in SCALES]
    else:
        outcomes = ledger["scale_probabilities"]
    return {"center": center, "size": ledger["size"], "geometry": label, "radial_step": advance,
            "exact": exact, "rates": outcomes}


def run_profiles(output, workers):
    output_json(output / "fraymus_v66_protocol.json", protocol())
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
    run_jobs(jobs, profile_job, output / "fraymus_v66_profiles.jsonl", workers, "prepared rate profiles")


def loss_factors(frequency, bath):
    scaled = (frequency - bath.chemical_potential) / bath.temperature
    weight = np.exp(-np.abs(scaled))
    empty = np.where(scaled >= 0, 1.0, weight) / (1 + weight)
    spectral = bath.strength / (1 + ((frequency - bath.center) / bath.width) ** 2)
    return spectral, empty


def split_site_loss(edge, elastic, baths):
    """Keep the matrix elements fixed and shift the two bath factors independently."""
    cases, detuning = [], []
    for bath in baths:
        spectral0, empty0 = loss_factors(edge.energies, bath)
        spectral1, empty1 = loss_factors(edge.energies + elastic, bath)
        strength = edge.overlap_squared
        cases.append([float(np.sum(strength * s * e)) for s, e in
                      ((spectral0, empty0), (spectral1, empty0), (spectral0, empty1), (spectral1, empty1))])
        contribution = strength * (spectral1 - spectral0) * (empty0 + empty1) / 2
        detuning.append([float(np.maximum(-contribution, 0).sum()), float(np.maximum(contribution, 0).sum())])
    return np.asarray(cases), np.asarray(detuning)


def log_rate_split(rates):
    base, spectral, empty, both = np.log(rates)
    return {"full_minus_omitted": float(both - base), "spectral_detuning": float((spectral - base + both - empty) / 2),
            "vacancy_factor": float((empty - base + both - spectral) / 2)}


def trace_job(job):
    meta, snapshot, reference = job
    state = unpack_state(snapshot["state"])
    uniform = meta["geometry"] == UNIFORM
    spectra = cached_spectrum(uniform)
    upper = spectra(state)
    level = snapshot["level"]
    if abs(upper.energies[level] - snapshot["level_energy"]) > 1e-12:
        raise ValueError("The reconstructed excitation differs from the archived capture")
    baths = biased_reservoirs(meta["width"])
    slots, spectrum_terms, changes = [], [], []
    size = len(state.birth_ranks)
    for slot in range(size):
        lower_state = loss(state, TIME, STIFFNESS, slot=slot)
        lower = spectra(lower_state)
        elastic = 0.0 if uniform else state.ring.energy - lower_state.ring.energy
        edge = collective_state_link(lower, upper, SITE_COST, level, growth=False, winding=WINDING,
                                     coordinates=lower_state.ring.coordinates, position=slot)
        rates, detuning = split_site_loss(edge, elastic, baths)
        slots.append(rates)
        spectrum_terms.append(detuning)
        changes.append(float(elastic))
    rows = np.asarray(slots)
    losses = rows.mean(axis=0)
    totals = losses.sum(axis=0)
    away, toward = np.asarray(spectrum_terms).mean(axis=0).T
    expected = (reference["grow_loss"]["omit_elastic"][1], reference["grow_loss"]["driven"][1])
    max_error = float(max(np.max(np.abs(totals[[0, 3]] - expected)),
                          np.max(np.abs(rows[:, :, 3].sum(axis=1) - reference["slot_losses"]))))
    if max_error > 1e-12:
        raise ValueError("The traced loss terms disagree with the v64 archived rates")
    return {**meta, "jump": snapshot["jump"], "level": level, "size": size, "max_rate_error": max_error,
            "cases": totals.tolist(), "bath_cases": losses.tolist(), "spectral_loss_away": away.tolist(),
            "spectral_gain_toward": toward.tolist(), "log_rate_split": log_rate_split(totals),
            "baseline_rate_weighted_elastic_shift": float(np.average(changes, weights=rows[:, :, 0].sum(axis=1))),
            "site_terms": [{"elastic": shift, "bath_cases": r.tolist(), "spectral_away_toward": b.tolist()}
                           for shift, r, b in zip(changes, rows, spectrum_terms)]}


def run_trace(output, capture_path, rate_path, workers):
    fields = ("center", "geometry", "radial_step", "width", "replicate")
    references = {tuple(row[k] for k in (*fields, "jump")): row for row in stream_rows(rate_path)
                  if row["cohort"] == "carried" and row["replicate"] in TRACE_SEEDS}
    jobs = []
    for row in stream_rows(capture_path):
        if row["replicate"] not in TRACE_SEEDS or not row["snapshots"]:
            continue
        snapshot = min(row["snapshots"], key=lambda item: item["jump"])
        key = tuple(row[k] for k in fields)
        jobs.append((dict(zip(fields, key)), snapshot, references[(*key, snapshot["jump"])]))
    actual = {tuple(meta[k] for k in fields) for meta, _, _ in jobs}
    expected = {(center, *geometry, width, seed) for center in OLD_CENTERS[:-1] for geometry in GEOMETRY_KEYS
                for width in WIDTHS for seed in TRACE_SEEDS}
    if len(jobs) != len(expected) or actual != expected:
        raise ValueError("The preselected v64 capture cohort is incomplete")
    run_jobs(jobs, trace_job, output / "fraymus_v66_loss_traces.jsonl", workers, "captured-state loss traces")


def forecast_walk(profile, start=START_OFFSET, budget=JUMP_BUDGET, *, first_up=None):
    """Expected upward fraction before absorption, pooled over accepted jumps."""
    probability = np.zeros(len(profile) + 2)
    probability[1:-1] = profile
    mass = np.zeros_like(probability)
    mass[start] = 1
    reached, up_jumps, eligible = 0.0, 0.0, 0.0
    for step in range(budget):
        up = probability * mass
        if step == 0 and first_up is not None:
            up[start] = first_up
        down = mass - up
        reached += down[1]
        up_jumps += up.sum()
        eligible += mass[1:-1].sum()
        mass[1:-1] = up[:-2] + down[2:]
        mass[-1] = up[-2]
    return {"upward_fraction": float(up_jumps / eligible), "reach": float(reached),
            "expected_discretionary_jumps": float(eligible)}


def save_prediction(output):
    spec = output / "fraymus_v66_protocol.json"
    profiles = output / "fraymus_v66_profiles.jsonl"
    if json.loads(spec.read_text(encoding="utf-8")) != protocol():
        raise ValueError("The saved v66 protocol differs from the prediction")
    rates, exact = {}, []
    for row in stream_rows(profiles):
        prefix = row["center"], row["geometry"], row["radial_step"], row["size"] - row["center"]
        for case in row["rates"]:
            key = *prefix, case["width"], case["scale"]
            if row["exact"]:
                exact.append((key, case["up_probability"]))
            else:
                if key in rates:
                    raise ValueError("Duplicated profile rate")
                rates[key] = case["up_probability"]
    expected = {(center, *geometry, offset, width, scale) for center in NEW_CENTERS for geometry in GEOMETRY_KEYS
                for offset in range(1, RADIUS) for width in WIDTHS for scale in SCALES}
    if set(rates) != expected or len(exact) != 24:
        raise ValueError("Expected a complete profile grid and preselected exact references")
    checked = [{"center": k[0], "geometry": k[1], "radial_step": k[2], "offset": k[3], "width": k[4],
                "scale": k[5], "exact": p, "sampled": rates[k], "absolute_error": abs(p - rates[k])} for k, p in exact]
    worst = max(q["absolute_error"] for q in checked)
    quality = {"tolerance": CANONICAL_TOLERANCE, "max_absolute_error": worst, "comparisons": checked}
    output_json(output / "fraymus_v66_canonical_checks.json", quality)
    if worst > CANONICAL_TOLERANCE:
        raise ValueError(f"Canonical profile error {worst:.6g} exceeds {CANONICAL_TOLERANCE:g}")
    forecasts, gaps = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            for scale in SCALES:
                growth = {}
                for geometry in GEOMETRY_KEYS:
                    profile = [rates[center, *geometry, offset, width, scale] for offset in range(1, RADIUS)]
                    projected = forecast_walk(profile)
                    forecasts.append({"center": center, "geometry": geometry[0], "radial_step": geometry[1],
                                      "width": width, "scale": scale, "up_by_offset": profile, **projected})
                    growth[geometry] = projected["upward_fraction"]
                gap = growth[PRIMARY_GEOMETRY] - np.mean([p for g, p in growth.items() if g != PRIMARY_GEOMETRY])
                gaps.append({"center": center, "width": width, "scale": scale, "predicted_upward_gap": float(gap)})
    prediction = {"protocol_sha256": sha256(spec), "profiles_sha256": sha256(profiles), "max_canonical_error": worst,
                  "forecast": forecasts, "gaps": gaps}
    path = output / "fraymus_v66_prediction.json"
    output_json(path, prediction)
    print(f"Saved held-out growth predictions for {NEW_CENTERS} ({sha256(path)}).", flush=True)


def heldout_job(job):
    row = walk_job(job, resize_seed=HELDOUT_SEED)
    row["prediction_sha256"] = row.pop("protocol_sha256")
    return row


def run_heldout(output, workers):
    prediction_path = output / "fraymus_v66_prediction.json"
    prediction = json.loads(prediction_path.read_text(encoding="utf-8"))
    if (prediction["protocol_sha256"] != sha256(output / "fraymus_v66_protocol.json")
            or prediction["profiles_sha256"] != sha256(output / "fraymus_v66_profiles.jsonl")):
        raise ValueError("The saved forecast does not match the v66 protocol and rate profiles")
    histories = prepare_rings(tuple(center + START_OFFSET for center in NEW_CENTERS))
    digest = sha256(prediction_path)
    jobs = [(center, label, angle, advance, width, phases, states[center + START_OFFSET], seed, digest)
            for seed in range(FRESH_SEEDS) for width in WIDTHS for label, angle, advance in GEOMETRY_SPECS
            for phases, states in (histories[angle, advance],) for center in NEW_CENTERS]
    run_jobs(jobs, heldout_job, output / "fraymus_v66_heldout.jsonl", workers, "held-out walk batches")


def summarize_traces(path):
    groups = defaultdict(list)
    for row in stream_rows(path):
        groups[row["geometry"], row["radial_step"], row["width"]].append(row)
    summaries = []
    for geometry in GEOMETRY_KEYS:
        for width in WIDTHS:
            rows = groups.pop((*geometry, width), [])
            if len(rows) != (len(OLD_CENTERS) - 1) * len(TRACE_SEEDS):
                raise ValueError("Incomplete captured-state loss traces")
            rates = np.array([row["cases"] for row in rows])
            bath = np.array([row["bath_cases"] for row in rows])
            away = np.array([row["spectral_loss_away"] for row in rows])
            toward = np.array([row["spectral_gain_toward"] for row in rows])
            splits = [row["log_rate_split"] for row in rows]
            positive_shares = []
            for row in rows:
                positive = np.array([site["elastic"] > 0 for site in row["site_terms"]])
                site_away = np.array([site["spectral_away_toward"] for site in row["site_terms"]])[:, :, 0]
                total_away = site_away.sum(axis=0)
                positive_shares.append(np.divide(site_away[positive].sum(axis=0), total_away,
                                                 where=total_away > 0, out=np.full(total_away.shape, np.nan)))
            summaries.append({"geometry": geometry[0], "radial_step": geometry[1], "width": width,
                              "captures": len(rows), "slots": sum(row["size"] for row in rows),
                              "mean_log_loss": np.log(rates[:, (0, 3)]).mean(axis=0).tolist(),
                              "mean_log_split": {key: float(np.mean([v[key] for v in splits])) for key in splits[0]},
                              "mean_rate_weighted_elastic_shift": float(np.mean(
                                  [row["baseline_rate_weighted_elastic_shift"] for row in rows])),
                              "bath_log_splits": [
                                  {key: float(np.mean([log_rate_split(x)[key] for x in bath[:, index]]))
                                   for key in splits[0]} for index in range(bath.shape[1])],
                              "bath_away_fraction_of_baseline": (away / bath[:, :, 0]).mean(axis=0).tolist(),
                              "bath_toward_fraction_of_baseline": (toward / bath[:, :, 0]).mean(axis=0).tolist(),
                              "bath_away_from_positive_shift_fraction": [
                                  point_mean(column) for column in np.asarray(positive_shares).T],
                              "max_v64_rate_error": max(row["max_rate_error"] for row in rows)})
    if groups:
        raise ValueError("Unexpected captured-state loss groups")
    return summaries


def trace_contrasts(summaries):
    contrasts = []
    for width in WIDTHS:
        group = [row for row in summaries if row["width"] == width]
        own = next(row for row in group if (row["geometry"], row["radial_step"]) == PRIMARY_GEOMETRY)
        others = [row for row in group if row is not own]
        difference = np.asarray(own["mean_log_loss"]) - np.mean([row["mean_log_loss"] for row in others], axis=0)
        contrasts.append({"width": width, "baseline_log_loss_difference": float(difference[0]),
                          "shifted_log_loss_difference": float(difference[1]),
                          "primary_minus_controls": {
                              field: float(value - np.mean([row["mean_log_split"][field] for row in others]))
                              for field, value in own["mean_log_split"].items()}})
    return contrasts


def read_walk_groups(path, fingerprint):
    groups = defaultdict(dict)
    exposures = defaultdict(lambda: np.zeros(RADIUS - 1, dtype=int))
    for row in stream_rows(path):
        key = row["center"], row["geometry"], row["radial_step"], row["width"]
        seed, paths = row["replicate"], row["paths"]
        if (row["prediction_sha256"] != fingerprint or seed in groups[key]
                or tuple(q["scale"] for q in paths) != SCALES or any(q["path"]["resets"] for q in paths)):
            raise ValueError("Unexpected or unmatched held-out walk")
        if row["geometry"] == UNIFORM and any(q["path"] != paths[0]["path"] for q in paths[1:]):
            raise ValueError("Uniform-hopping paths differ across elastic scales")
        groups[key][seed] = [summarize_path(q["path"], row["center"]) for q in paths]
        for q in paths:
            offsets = np.asarray(q["path"]["sizes"][:-1][:JUMP_BUDGET]) - row["center"]
            discretionary = offsets[(offsets > 0) & (offsets < RADIUS)]
            exposures[(*key, q["scale"])] += np.bincount(discretionary, minlength=RADIUS)[1:]
    expected = {(center, *geometry, width) for center in NEW_CENTERS for geometry in GEOMETRY_KEYS for width in WIDTHS}
    if set(groups) != expected or any(sorted(rows) != list(range(FRESH_SEEDS)) for rows in groups.values()):
        raise ValueError("The held-out walks have unbalanced groups")
    ordered = {key: np.asarray([rows[seed] for seed in range(FRESH_SEEDS)]) for key, rows in groups.items()}
    return ordered, exposures


def forecast_check(samples, predicted, complete):
    estimate_up = estimate(samples)
    observed, interval = estimate_up["estimate"], estimate_up["interval"]
    error = None if observed is None else predicted - observed
    passes = (complete and error is not None and predicted > 0 and observed > 0 and abs(error) <= MAX_BIAS_ERROR
              and interval is not None and interval[0] <= predicted <= interval[1])
    return {"predicted_gap": predicted, "observed_gap": estimate_up, "prediction_error": error,
            "complete": complete, "passes": passes}


def compare_profiles(groups, exposures, prediction):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.vstack((np.arange(FRESH_SEEDS), rng.integers(FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    forecasts = {(row["center"], row["width"], row["scale"]): row["predicted_upward_gap"] for row in prediction["gaps"]}
    profiles = {(row["center"], row["geometry"], row["radial_step"], row["width"], row["scale"]): row["up_by_offset"]
                for row in prediction["forecast"]}
    traces, outcomes = [], []
    for center in NEW_CENTERS:
        for width in WIDTHS:
            group = {geometry: describe_group(groups[center, *geometry, width], draws) for geometry in GEOMETRY_KEYS}
            own = group[PRIMARY_GEOMETRY][2]
            controls = [result for g, result in group.items() if g != PRIMARY_GEOMETRY]
            gaps = own - np.mean([value[2] for value in controls], axis=0)
            contrasts = []
            for index, scale in enumerate(SCALES):
                complete = all(records[index]["resolved"] == FRESH_SEEDS for records, _, _ in group.values())
                diagnostic = {}
                for geometry in GEOMETRY_KEYS:
                    key = center, *geometry, width, scale
                    counts = exposures[key]
                    diagnostic[geometry] = np.average(profiles[key], weights=counts)
                common_exposure = float(diagnostic[PRIMARY_GEOMETRY] - np.mean(
                    [probability for geometry, probability in diagnostic.items() if geometry != PRIMARY_GEOMETRY]))
                case = forecast_check(gaps[:, index], forecasts[center, width, scale], complete)
                contrasts.append({"scale": scale, "gap_on_observed_size_exposure": common_exposure, **case})
            attenuation = gaps[:, -1] - gaps[:, 0]
            outcomes.append({"center": center, "width": width, "scales": contrasts,
                             "observed_full_minus_zero": estimate(attenuation),
                             "predicted_full_minus_zero": forecasts[center, width, 1.0] - forecasts[center, width, 0.0]})
            for (label, advance), (records, _, _) in group.items():
                traces.append({"center": center, "width": width, "geometry": label, "radial_step": advance, "scales": records})
    return traces, outcomes


def draw_summary(contrasts, outcomes, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, len(WIDTHS), figsize=(10.5, 7), sharey="row", layout="constrained")
    colors = ("#266080", "#aa542d")
    for column, width in enumerate(WIDTHS):
        top, bottom = axes[:, column]
        rates = next(row["primary_minus_controls"] for row in contrasts if row["width"] == width)
        top.bar(("Spectral detuning", "Empty bath states", "Combined loss effect"),
                [rates[name] for name in ("spectral_detuning", "vacancy_factor", "full_minus_omitted")],
                color=("#457589", "#c07b56", "#334349"), width=0.6)
        top.set_title(f"Bath half-width {width:g}")
        top.tick_params(axis="x", labelrotation=12)
        for center, color, offset in zip(NEW_CENTERS, colors, (-0.025, 0.025)):
            case = next(row for row in outcomes if (row["center"], row["width"]) == (center, width))
            x = np.asarray(SCALES) + offset
            predicted = [100 * row["predicted_gap"] for row in case["scales"]]
            observed = [100 * row["observed_gap"]["estimate"] for row in case["scales"]]
            bottom.plot(x, predicted, "--", color=color, label=f"{center} forecast")
            bottom.plot(x, observed, "o", color=color, label=f"{center} observed")
            for position, row in zip(x, case["scales"]):
                bottom.vlines(position, *[100 * q for q in row["observed_gap"]["interval"]], color=color, linewidth=1.2)
        bottom.set(xlabel="Fraction of elastic shift", xticks=SCALES)
        for axis in (top, bottom):
            axis.grid(axis="y", alpha=0.15)
            axis.axhline(0, color="0.65", linewidth=0.8)
    axes[0, 0].set_ylabel("Primary minus controls\n(elastic effect on log loss)")
    axes[1, 0].set_ylabel("Primary minus controls\n(upward jumps, percentage points)")
    axes[1, -1].legend(fontsize=8)
    fig.suptitle("v66 — elastic detuning and held-out growth bias")
    fig.savefig(output / "fraymus_v66_loss_mechanism.png", dpi=160)
    plt.close(fig)


def report_results(output):
    path = output / "fraymus_v66_prediction.json"
    prediction = json.loads(path.read_text(encoding="utf-8"))
    fingerprint = sha256(path)
    summaries = summarize_traces(output / "fraymus_v66_loss_traces.jsonl")
    contrasts = trace_contrasts(summaries)
    groups, exposures = read_walk_groups(output / "fraymus_v66_heldout.jsonl", fingerprint)
    details, outcomes = compare_profiles(groups, exposures, prediction)
    report = {"prediction_sha256": fingerprint, "trace_summary": summaries, "trace_contrasts": contrasts,
              "heldout_paths": len(details) * FRESH_SEEDS * len(SCALES), "heldout_summary": details, "outcomes": outcomes}
    output_json(output / "fraymus_v66_results.json", report)
    draw_summary(contrasts, outcomes, output)
    for row in outcomes:
        full = row["scales"][-1]
        print(f"{row['center']} width {row['width']}: predicted {full['predicted_gap']:+.3f}, "
              f"observed {full['observed_gap']['estimate']:+.3f}, passes {full['passes']}.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--v64-captures", type=Path, default=Path("outputs/fraymus_v64_captures.jsonl"))
    parser.add_argument("--v64-rates", type=Path, default=Path("outputs/fraymus_v64_rates.jsonl"))
    parser.add_argument("--stage", default="all", choices=("all", "profiles", "trace", "prediction", "held-out", "report"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "profiles"):
        run_profiles(args.output, args.workers)
    if args.stage in ("all", "trace"):
        run_trace(args.output, args.v64_captures, args.v64_rates, args.workers)
    if args.stage in ("all", "prediction"):
        save_prediction(args.output)
    if args.stage in ("all", "held-out"):
        run_heldout(args.output, args.workers)
    if args.stage in ("all", "report"):
        report_results(args.output)


if __name__ == "__main__":
    main()
