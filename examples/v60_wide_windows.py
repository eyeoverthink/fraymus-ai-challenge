"""v60: test local peaks in wide size windows started away from the target."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import CENTERS, REQUIRED_RATIO, WIDTHS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import ADVANCES, GEOMETRIES, TIME
from examples.v55_fixed_time import DWELL_LIMIT, HORIZON, WINDOWS, observe_window
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, METHODS, REPLICATES, RESET_RATES, _finite, _interval, _ratio, cached_spectrum, reset_schedule
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring


RADIUS = 16
START_OFFSET = RADIUS // 2
RESIZE_SEED, CLOCK_SEED, RESET_SEED, BOOTSTRAP_SEED = 6001, 6002, 6003, 6004
GROUP_FIELDS = ("center", "geometry", "radial_step", "width", "method", "reset_rate")
GEOMETRY_SPECS = [(label, angle, ADVANCES[0]) for label, angle in GEOMETRIES] + [(PRIMARY, None, ADVANCES[1])]


def start_for_seed(center, seed):
    return center + (-START_OFFSET if seed < REPLICATES // 2 else START_OFFSET)


def compare_job(job):
    center, label, angle, advance, initial, phases, width, seed = job
    uniform = label == UNIFORM
    spectra = cached_spectrum(uniform)
    rows = []
    for method, rates in METHODS:
        for rate in rates:
            rng = np.random.default_rng([RESIZE_SEED, seed])
            reset_rng = np.random.default_rng([RESET_SEED, seed])
            path = resolved_walk(initial, phases, angle, advance, uniform, width, rng,
                                 all_sites=method == "all-site", reset_rate=rate, spectrum_for=spectra,
                                 reset_events=reset_schedule(rate, seed, clock_seed=CLOCK_SEED), reset_rng=reset_rng,
                                 window=(center - RADIUS, center + RADIUS))
            rows.append({"center": center, "geometry": label, "radial_step": advance, "width": width,
                         "replicate": seed, "start": start_for_seed(center, seed), "method": method,
                         "reset_rate": rate, "path": path})
    return rows


def _profile(occupancy, durations, counts):
    count = counts.sum(axis=0)
    dwell = np.divide(durations.sum(axis=0), count, where=count > 0, out=np.full(count.shape, np.nan, dtype=float))
    return occupancy.mean(axis=0), dwell, count


def _site_metrics(occupancy, dwell, count, center):
    nearby = slice(center - 1, center + 2)
    occ_ratio, dwell_ratio = _ratio(occupancy[nearby]), _ratio(dwell[nearby])
    joint = _finite(np.minimum(occ_ratio, dwell_ratio))
    return {"time_share": occupancy[nearby].tolist(), "restricted_dwell": [_finite(v) for v in dwell[nearby]],
            "eligible_visits": count[nearby].tolist(), "occupancy_ratio": _finite(occ_ratio),
            "dwell_ratio": _finite(dwell_ratio), "joint_ratio": joint,
            "passes_point_threshold": joint is not None and joint >= REQUIRED_RATIO}


def _confirmed_lower(samples):
    """Use the lower percentile with undefined draws placed below finite ratios."""
    ordered = np.sort(np.where(np.isfinite(samples), samples, -np.inf))
    return _finite(ordered[int(0.025 * (len(ordered) - 1))])


def summarize_window(rows, draws):
    rows = sorted(rows, key=lambda row: row["replicate"])
    if [row["replicate"] for row in rows] != list(range(REPLICATES)):
        raise ValueError("Each comparison needs the same prespecified seed cohort")
    center = rows[0]["center"]
    sizes = np.arange(center - RADIUS, center + RADIUS + 1)
    paths = [row["path"] for row in rows]
    occupied, durations, counts = (np.asarray(values) for values in zip(*(
        observe_window(path, *WINDOWS[-1], DWELL_LIMIT, sizes) for path in paths)))
    occupancy, dwell, visits = _profile(occupied, durations, counts)
    nearby = slice(RADIUS - 1, RADIUS + 2)
    boot_occ = occupied[:, nearby][draws].mean(axis=1)
    boot_duration, boot_visits = durations[:, nearby][draws].sum(axis=1), counts[:, nearby][draws].sum(axis=1)
    boot_dwell = np.divide(boot_duration, boot_visits, where=boot_visits > 0, out=np.full_like(boot_duration, np.nan))
    samples = np.minimum(_ratio(boot_occ), _ratio(boot_dwell))
    target = _site_metrics(occupancy, dwell, visits, RADIUS)
    target.update(joint_interval=_interval(samples), joint_defined_fraction=float(np.isfinite(samples).mean()))
    by_start = {}
    for name, index in (("below", slice(0, REPLICATES // 2)), ("above", slice(REPLICATES // 2, None))):
        share, restricted, count = _profile(occupied[index], durations[index], counts[index])
        by_start[name] = {**_site_metrics(share, restricted, count, RADIUS), "profile_time_share": share.tolist(),
                          "reached_target": sum(center in path["sizes"] for path in paths[index]),
                          "late_target_paths": int(np.count_nonzero(occupied[index, RADIUS]))}
    local = [_site_metrics(occupancy, dwell, visits, i) for i in range(1, len(sizes) - 1)]
    result = {"replicates": len(rows), "target": target, "by_start": by_start,
              "testable_interior_sizes": sum(item["joint_ratio"] is not None for item in local),
              "off_target_peaks": [int(size) for size, item in zip(sizes[1:-1], local)
                                   if size != center and item["passes_point_threshold"]],
              "profile": {"sizes": sizes.tolist(), "time_share": occupancy.tolist(),
                          "restricted_dwell": [_finite(v) for v in dwell], "eligible_visits": visits.tolist()}}
    return result, samples


def analyze(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[name] for name in GROUP_FIELDS)].append(row)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    half = REPLICATES // 2
    draws = np.c_[rng.integers(half, size=(BOOTSTRAPS, half)), rng.integers(half, REPLICATES, size=(BOOTSTRAPS, half))]
    records, distributions = {}, {}
    for key, group in groups.items():
        records[key], distributions[key] = summarize_window(group, draws)

    comparisons = []
    for method, rates in METHODS:
        for rate in rates:
            for width in WIDTHS:
                setting = width, method, rate
                primary, relative, point = [], [], []
                for center in CENTERS:
                    key = center, PRIMARY, ADVANCES[0], *setting
                    control = [samples for label, samples in distributions.items()
                               if label[0] == center and label[3:] == setting and label != key]
                    if len(control) != len(GEOMETRY_SPECS) - 1:
                        raise ValueError("Each window requires all four matched geometry controls")
                    primary.append(distributions[key])
                    relative.append(distributions[key] - np.max(control, axis=0))
                    point.append({"center": center, **records[key]["target"]})
                joint, edge = np.min(primary, axis=0), np.min(relative, axis=0)
                lower, edge_lower = _confirmed_lower(joint), _confirmed_lower(edge)
                comparisons.append({"width": width, "method": method, "reset_rate": rate, "targets": point,
                                    "minimum_joint_interval": _interval(joint), "minimum_joint_lower": lower,
                                    "minimum_joint_defined_fraction": float(np.isfinite(joint).mean()),
                                    "minimum_control_difference_interval": _interval(edge),
                                    "minimum_control_difference_lower": edge_lower,
                                    "minimum_control_difference_defined_fraction": float(np.isfinite(edge).mean()),
                                    "passes_joint_and_specificity": (lower is not None and edge_lower is not None
                                                                     and lower > REQUIRED_RATIO and edge_lower > 0)})
    return [{**dict(zip(GROUP_FIELDS, key)), **row} for key, row in records.items()], comparisons


def draw_results(summary, output):
    fig, axes = plt.subplots(3, 3, figsize=(14, 9.5), layout="constrained")
    colors = ("#176c83", "#6c5aa1", "#b84a28", "#548144", "#555555")
    labels = ("Primary front", "Uniform hopping", "Golden deposition", "Alternate rotation", "Near-golden front")
    x = 1000 * np.array(RESET_RATES)
    lookup = {tuple(row[field] for field in GROUP_FIELDS): row for row in summary}
    for i, center in enumerate(CENTERS):
        for j, width in enumerate(WIDTHS):
            axis = axes[j, i]
            for (label, _, advance), name, color in zip(GEOMETRY_SPECS, labels, colors):
                rows = [lookup[center, label, advance, width, "all-site", rate]["target"] for rate in RESET_RATES]
                axis.plot(x, [row["joint_ratio"] for row in rows], "o-", color=color, label=name)
                if label == PRIMARY and advance == ADVANCES[0]:
                    for rate, row in zip(x, rows):
                        if row["joint_interval"] is not None:
                            axis.vlines(rate, *row["joint_interval"], color=color, alpha=0.45, linewidth=2)
            axis.axhline(REQUIRED_RATIO, color="0.45", linestyle="--", linewidth=1)
            axis.set(title=f"Size {center}, width {width:g}", xticks=x)
            if i == 0:
                axis.set_ylabel("Joint ratio to neighbors")
            if j == 1:
                axis.set_xlabel("Reset rate per 1,000 time units")

        axis = axes[2, i]
        row = lookup[center, PRIMARY, ADVANCES[0], WIDTHS[0], "all-site", 0.0]
        sizes = row["profile"]["sizes"]
        for side, color in (("below", "#176c83"), ("above", "#b84a28")):
            axis.plot(sizes, 100 * np.array(row["by_start"][side]["profile_time_share"]), color=color, label=f"Start {side}")
        axis.axvline(center, color="0.4", linestyle="--", linewidth=1)
        axis.set(title=f"No resets at width {WIDTHS[0]:g}", xlabel="Ring size")
        if i == 0:
            axis.set_ylabel("Late time share (%)")
    axes[0, 0].legend(frameon=False, ncol=2, fontsize=8)
    axes[2, 0].legend(frameon=False, fontsize=8)
    fig.suptitle("v60 — wide windows with starts on both sides")
    fig.savefig(output / "fraymus_v60_wide_windows.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent seed comparisons")
    args = parser.parse_args()
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    max_size = max(CENTERS) + RADIUS
    histories = {}
    for label, angle, advance in GEOMETRY_SPECS:
        source = (angle, advance)
        if source not in histories:
            phases = (deposition_history(max_size, advance) if angle is None
                      else np.remainder(np.arange(max_size) * angle, 1))
            histories[source] = phases, grow_rings(phases, TIME, STIFFNESS)
    jobs = []
    for center in CENTERS:
        for label, angle, advance in GEOMETRY_SPECS:
            phases, history = histories[angle, advance]
            initial = [initialize_ring(history, phases, start_for_seed(center, seed)) for seed in range(REPLICATES)]
            jobs.extend((center, label, angle, advance, initial[seed], phases, width, seed)
                        for width in WIDTHS for seed in range(REPLICATES))

    rows = []
    with (output / "fraymus_v60_paths.jsonl").open("w", encoding="utf-8") as raw:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for index, result in enumerate(pool.map(compare_job, jobs), 1):
                rows.extend(result)
                raw.writelines(json.dumps(row, allow_nan=False) + "\n" for row in result)
                raw.flush()
                if index % 32 == 0 or index == len(jobs):
                    print(f"Completed {index}/{len(jobs)} matched seed comparisons.", flush=True)
    summary, comparisons = analyze(rows)
    report = {"centers": CENTERS, "radius": RADIUS, "start_offset": START_OFFSET, "horizon": HORIZON,
              "late_window": WINDOWS[-1], "dwell_limit": DWELL_LIMIT, "reset_rates": RESET_RATES,
              "seeds_per_condition": REPLICATES, "summary": summary, "primary_vs_controls": comparisons,
              "seeds": [RESIZE_SEED, CLOCK_SEED, RESET_SEED, BOOTSTRAP_SEED]}
    (output / "fraymus_v60_wide_windows.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(summary, output)
    for row in comparisons:
        print(row["width"], row["method"], row["reset_rate"], "joint lower", row["minimum_joint_lower"],
              "specificity lower", row["minimum_control_difference_lower"], "passes", row["passes_joint_and_specificity"])


if __name__ == "__main__":
    main()
