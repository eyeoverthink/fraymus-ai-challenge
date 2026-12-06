"""v59: confirm the no-reset candidate with a balanced thermalization sweep."""

import argparse
from collections import OrderedDict, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import REQUIRED_RATIO, WIDTHS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import ADVANCES, GEOMETRIES, TIME, WALK_CENTER, WALK_RADIUS, _spectrum
from examples.v55_fixed_time import DWELL_LIMIT, HORIZON, WINDOWS, observe_window
from examples.v58_finite_thermalization import resolved_walk
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring
from fraymus.ring_dynamics import bounded_gap_hopping


RESET_RATES = (0.0, 0.00025, 0.0005, 0.00075, 0.001)
METHODS = (("all-site", RESET_RATES), ("newest", (RESET_RATES[0], RESET_RATES[-1])))
REPLICATES = 32
RESIZE_SEED, CLOCK_SEED, RESET_SEED, BOOTSTRAP_SEED = 5901, 5902, 5903, 5904
BOOTSTRAPS = 6000
SPECTRUM_CACHE_SIZE = 160


def reset_schedule(rate, seed, *, clock_seed=CLOCK_SEED):
    """Scale a shared unit-rate Poisson clock to a fixed observation horizon."""
    if rate == 0:
        return ()
    rng = np.random.default_rng([clock_seed, seed])
    times = []
    mark = rng.exponential()
    while mark < rate * HORIZON:
        times.append(mark / rate)
        mark += rng.exponential()
    return tuple(times)


def cached_spectrum(uniform):
    """Reuse spectra of identical geometries across the matched reset rates."""
    cache = OrderedDict()

    def solve(state):
        key = len(state.birth_ranks) if uniform else state.ring.gaps.tobytes()
        if key not in cache:
            cache[key] = _spectrum(state, uniform, bounded_gap_hopping)
            if len(cache) > SPECTRUM_CACHE_SIZE:
                cache.popitem(last=False)
        else:
            cache.move_to_end(key)
        return cache[key]

    return solve


def compare_job(job):
    label, angle, advance, initial, phases, width, seed = job
    uniform = label == UNIFORM
    spectra = cached_spectrum(uniform)
    rows = []
    for method, rates in METHODS:
        for rate in rates:
            rng = np.random.default_rng([RESIZE_SEED, seed])
            reset_rng = np.random.default_rng([RESET_SEED, seed])
            path = resolved_walk(initial, phases, angle, advance, uniform, width, rng,
                                 all_sites=(method == "all-site"), reset_rate=rate, spectrum_for=spectra,
                                 reset_events=reset_schedule(rate, seed), reset_rng=reset_rng)
            rows.append({"geometry": label, "radial_step": advance, "width": width, "replicate": seed,
                         "method": method, "reset_rate": rate, "path": path})
    return rows


def _ratio(values):
    strongest = np.maximum(values[..., 0], values[..., 2])
    return np.divide(values[..., 1], strongest, where=strongest > 0, out=np.full_like(strongest, np.nan))


def _finite(value):
    return float(value) if np.isfinite(value) else None


def _interval(samples):
    finite = samples[np.isfinite(samples)]
    return np.quantile(finite, [0.025, 0.975]).tolist() if finite.size else None


def summarize(rows, draws):
    """Evaluate the late point estimates and their whole-seed bootstrap draws."""
    rows = sorted(rows, key=lambda row: row["replicate"])
    if [row["replicate"] for row in rows] != list(range(REPLICATES)):
        raise ValueError("Every condition must contain each of the prespecified seeds")
    window = WINDOWS[-1]
    occupied, restricted, counts = (np.asarray(values) for values in zip(*(
        observe_window(row["path"], *window, DWELL_LIMIT) for row in rows)))
    occ = occupied.mean(axis=0)
    count = counts.sum(axis=0)
    dwell = np.divide(restricted.sum(axis=0), count, where=count > 0, out=np.full(3, np.nan))
    ratio = [float(_ratio(occ)), float(_ratio(dwell))]

    resample_occupied = occupied[draws].mean(axis=1)
    duration = restricted[draws].sum(axis=1)
    resample_counts = counts[draws].sum(axis=1)
    resample_dwell = np.divide(duration, resample_counts, where=resample_counts > 0,
                              out=np.full_like(duration, np.nan, dtype=float))
    boot_occ, boot_dwell = _ratio(resample_occupied), _ratio(resample_dwell)
    boot_joint = np.minimum(boot_occ, boot_dwell)
    joint = _finite(np.minimum(*ratio))
    result = {"replicates": len(rows), "time_share": occ.tolist(), "restricted_dwell": [_finite(v) for v in dwell],
              "eligible_visits": count.tolist(), "occupancy_ratio": _finite(ratio[0]), "dwell_ratio": _finite(ratio[1]),
              "joint_ratio": joint, "passes_point_threshold": joint is not None and joint >= REQUIRED_RATIO,
              "occupancy_interval": _interval(boot_occ), "dwell_interval": _interval(boot_dwell),
              "joint_interval": _interval(boot_joint), "joint_defined_fraction": float(np.isfinite(boot_joint).mean()),
              "mean_resets": float(np.mean([row["path"]["resets"] for row in rows]))}
    return result, boot_joint


def analyze_groups(rows):
    cohorts = defaultdict(list)
    for row in rows:
        key = tuple(row[name] for name in ("geometry", "radial_step", "width", "method", "reset_rate"))
        cohorts[key].append(row)
    draws = np.random.default_rng(BOOTSTRAP_SEED).integers(REPLICATES, size=(BOOTSTRAPS, REPLICATES))
    summaries, distributions = {}, {}
    for key, group in cohorts.items():
        summaries[key], distributions[key] = summarize(group, draws)

    edges = []
    for method, rates in METHODS:
        for rate in rates:
            for width in WIDTHS:
                settings = width, method, rate
                key = PRIMARY, ADVANCES[0], *settings
                controls = [item for item in summaries if item[2:] == settings and item != key]
                if len(controls) != 4:
                    raise ValueError("A matched comparison requires all four geometry controls")
                joint = distributions[key]
                difference = joint - np.max([distributions[item] for item in controls], axis=0)
                interval = _interval(difference)
                margin = summaries[key]["joint_interval"]
                primary_point = summaries[key]["joint_ratio"]
                control_points = [summaries[item]["joint_ratio"] for item in controls]
                point = primary_point - max(control_points) if primary_point is not None and None not in control_points else None
                edges.append({"width": width, "method": method, "reset_rate": rate, "joint_ratio": primary_point,
                              "joint_interval": margin, "over_best_control": point, "control_difference_interval": interval,
                              "control_difference_defined_fraction": float(np.isfinite(difference).mean()),
                              "passes_joint_and_specificity": (margin is not None and interval is not None
                                                               and margin[0] > REQUIRED_RATIO and interval[0] > 0)})
    names = ("geometry", "radial_step", "width", "method", "reset_rate")
    return [{**dict(zip(names, key)), **values} for key, values in summaries.items()], edges


def draw_results(summary, output):
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.8), layout="constrained")
    colors = ("#176c83", "#6c5aa1", "#b84a28", "#548144", "#555555")
    labels = ("Primary front", "Uniform hopping", "Golden deposition", "Alternate rotation", "Near-golden front")
    specs = [(label, ADVANCES[0]) for label, _ in GEOMETRIES] + [(PRIMARY, ADVANCES[1])]
    points = 1000 * np.array(RESET_RATES)
    for column, width in enumerate(WIDTHS):
        for axis, metric, title in zip(axes[:, column], ("occupancy", "dwell"), ("Occupancy", "Restricted dwell")):
            for (geometry, advance), name, color in zip(specs, labels, colors):
                rows = [next(row for row in summary if (row["geometry"], row["radial_step"], row["width"], row["method"],
                                                        row["reset_rate"]) == (geometry, advance, width, "all-site", rate))
                        for rate in RESET_RATES]
                axis.plot(points, [row[f"{metric}_ratio"] for row in rows], "o-", color=color, label=name)
                if (geometry, advance) == specs[0]:
                    for x, row in zip(points, rows):
                        if row[f"{metric}_interval"] is not None:
                            axis.vlines(x, *row[f"{metric}_interval"], color=color, alpha=0.45, linewidth=2)
            axis.axhline(REQUIRED_RATIO, color="0.45", linestyle="--", linewidth=1)
            axis.set(title=f"{title}, width {width:g}", ylabel="377 / stronger neighbor", xticks=points)
    for axis in axes[-1]:
        axis.set_xlabel("Reset rate (per 1,000 time units)")
    axes[0, 0].legend(frameon=False, ncol=2, fontsize=8)
    fig.suptitle("v59 — balanced all-site reset sweep, late fixed-time window")
    fig.savefig(output / "fraymus_v59_reset_sweep.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent seed comparisons")
    args = parser.parse_args()
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    max_size = WALK_CENTER + WALK_RADIUS
    specs = [(label, angle, ADVANCES[0]) for label, angle in GEOMETRIES] + [(PRIMARY, None, ADVANCES[1])]
    jobs = []
    for label, angle, advance in specs:
        phases = (deposition_history(max_size, advance) if angle is None
                  else np.remainder(np.arange(max_size) * angle, 1))
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, WALK_CENTER)
        jobs.extend((label, angle, advance, initial, phases, width, seed)
                    for width in WIDTHS for seed in range(REPLICATES))

    rows = []
    with (output / "fraymus_v59_paths.jsonl").open("w", encoding="utf-8") as raw:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for i, result in enumerate(pool.map(compare_job, jobs), 1):
                rows.extend(result)
                raw.writelines(json.dumps(row, allow_nan=False) + "\n" for row in result)
                raw.flush()
                if i % 16 == 0 or i == len(jobs):
                    print(f"Completed {i}/{len(jobs)} seed-and-geometry comparisons.", flush=True)
    summaries, comparisons = analyze_groups(rows)
    report = {"horizon": HORIZON, "late_window": WINDOWS[-1], "dwell_limit": DWELL_LIMIT,
              "reset_rates": RESET_RATES, "seeds_per_condition": REPLICATES, "summary": summaries,
              "primary_vs_controls": comparisons, "seeds": [RESIZE_SEED, CLOCK_SEED, RESET_SEED, BOOTSTRAP_SEED]}
    (output / "fraymus_v59_reset_sweep.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(summaries, output)
    for row in comparisons:
        print(row)


if __name__ == "__main__":
    main()
