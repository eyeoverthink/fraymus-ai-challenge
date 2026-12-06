"""v55: compare resize models over a shared physical observation window."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import repeat
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import REQUIRED_RATIO, WIDTHS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import ADVANCES, GEOMETRIES, TIME, WALK_CENTER, WALK_COUNT, WALK_RADIUS, frozen_rates
from examples.v54_site_loss import CONTROL_REPLICATES, RUNS, trajectory
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring


HORIZON = 10_000
DWELL_LIMIT = 1_000
WINDOWS = ((0, HORIZON // 2), (HORIZON // 2, HORIZON))
SEED, RETRY_SEED, BOOTSTRAP_SEED = 5501, 5502, 5503
BOOTSTRAPS = 4000
NEIGHBORS = np.arange(WALK_CENTER - 1, WALK_CENTER + 2)


def observe_window(path, first, last, dwell_limit, observed_sizes=NEIGHBORS):
    """Measure time in the window and restricted dwells of new, eligible visits."""
    durations = np.asarray(path["waits"])
    sizes = np.asarray(path["sizes"])
    ends = np.cumsum(durations)
    starts = np.r_[0, ends[:-1]]
    overlap = np.maximum(0, np.minimum(last, ends) - np.maximum(first, starts))
    visits = sizes[:, None] == observed_sizes
    jumped_in = starts > 0
    eligible = jumped_in & (starts >= first) & (starts <= last - dwell_limit)
    restricted = np.minimum(durations, dwell_limit) * eligible
    return overlap @ visits / (last - first), restricted @ visits, eligible.astype(int) @ visits


def compare_job(job, *, bond_law=None):
    label, angle, advance, initial, phases, frozen, width, replicate = job
    paths = {}
    for method in RUNS:
        rng = np.random.default_rng([SEED, replicate])
        draws = (rng.random(2) for _ in repeat(None))
        retry_rng = np.random.default_rng([RETRY_SEED, replicate])
        paths[method] = trajectory(initial, phases, angle, advance, label == UNIFORM, frozen, width,
                                   draws, retry_rng, method=method, horizon=HORIZON, bond_law=bond_law)
        if not paths[method]["censored"]:
            raise RuntimeError("The walk must end at the common time boundary")
    return {"geometry": label, "radial_step": advance, "width": width, "replicate": replicate, "paths": paths}


def _ratio(values):
    denominator = np.maximum(values[..., 0], values[..., 2])
    return np.divide(values[..., 1], denominator, where=denominator > 0, out=np.full_like(denominator, np.nan))


def _finite(value):
    return float(value) if np.isfinite(value) else None


def summarize(group, first, last, *, bootstrap):
    result = {}
    draws = (np.random.default_rng(BOOTSTRAP_SEED).integers(len(group), size=(BOOTSTRAPS, len(group)))
             if bootstrap else None)
    for key in RUNS:
        sampled = [observe_window(row["paths"][key], first, last, DWELL_LIMIT) for row in group]
        occupancy, durations, counts = (np.asarray(values) for values in zip(*sampled))
        time_share = occupancy.mean(axis=0)
        counts_sum = counts.sum(axis=0)
        dwell = np.divide(durations.sum(axis=0), counts_sum, where=counts_sum > 0, out=np.full(3, np.nan))
        occ_ratio = _finite(_ratio(time_share))
        dwell_ratio = _finite(_ratio(dwell))
        record = {"time_share": time_share.tolist(), "restricted_dwell": [_finite(value) for value in dwell],
                  "eligible_visits": counts_sum.tolist(), "occupancy_ratio": occ_ratio, "dwell_ratio": dwell_ratio,
                  "passes": occ_ratio is not None and dwell_ratio is not None
                  and min(occ_ratio, dwell_ratio) >= REQUIRED_RATIO}
        if draws is not None:
            sampled_durations, sampled_counts = durations[draws].sum(axis=1), counts[draws].sum(axis=1)
            sampled_dwell = np.divide(sampled_durations, sampled_counts, where=sampled_counts > 0,
                                      out=np.full_like(sampled_durations, np.nan))
            for name, values in (("occupancy", occupancy[draws].mean(axis=1)), ("dwell", sampled_dwell)):
                ratio = _ratio(values)
                finite = ratio[np.isfinite(ratio)]
                record[f"{name}_interval"] = np.quantile(finite, [0.025, 0.975]).tolist() if finite.size else None
                record[f"{name}_bootstrap_fraction_defined"] = float(finite.size / BOOTSTRAPS)
        result[key] = record
    return {"first_time": first, "last_time": last, "methods": result}


def draw_results(summaries, output, *, version="v55"):
    primary = [row for row in summaries if row["geometry"] == PRIMARY and row["radial_step"] == ADVANCES[0]]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.7), layout="constrained")
    colors = ("#626262", "#b84a28", "#176c83")
    for column, row in enumerate(primary):
        late = row["windows"][-1]["methods"]
        for axis, metric, name in zip(axes[:, column], ("occupancy", "dwell"), ("Occupancy", "Restricted dwell")):
            for index, (method, color) in enumerate(zip(RUNS, colors)):
                value = late[method][f"{metric}_ratio"]
                bounds = late[method][f"{metric}_interval"]
                if value is not None:
                    axis.scatter(index, value, color=color, zorder=3)
                if bounds is not None:
                    axis.vlines(index, *bounds, color=color, linewidth=1.8)
            axis.axhline(REQUIRED_RATIO, color="0.45", linestyle="--", linewidth=1)
            axis.set(title=f"{name}, width {row['width']:g}", ylabel="377 / stronger neighbor",
                     xticks=range(len(RUNS)), xticklabels=("Frozen", "Newest site", "All sites"))
    fig.suptitle(f"{version} — fixed-time comparison from 5,000 to 10,000")
    fig.savefig(output / f"fraymus_{version}_fixed_time.png", dpi=160)
    plt.close(fig)


def summarize_paths(paths):
    groups = defaultdict(list)
    for row in paths:
        groups[row["geometry"], row["radial_step"], row["width"]].append(row)
    summaries = []
    for (label, advance, width), group in groups.items():
        primary = label == PRIMARY and advance == ADVANCES[0]
        windows = [summarize(group, *window, bootstrap=primary) for window in WINDOWS]
        summaries.append({"geometry": label, "radial_step": advance, "width": width,
                          "replicates": len(group), "windows": windows})
    return summaries


def run_fixed_time(workers, *, bond_law=None, version="v55"):
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    sizes = np.arange(WALK_CENTER - WALK_RADIUS, WALK_CENTER + WALK_RADIUS + 1)
    specs = [(label, angle, ADVANCES[0]) for label, angle in GEOMETRIES] + [(PRIMARY, None, ADVANCES[1])]
    jobs = []
    for label, angle, advance in specs:
        phases = (deposition_history(int(sizes[-1]), advance) if angle is None
                  else np.remainder(np.arange(int(sizes[-1])) * angle, 1))
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, WALK_CENTER)
        frozen = frozen_rates(history, sizes, label == UNIFORM, bond_law=bond_law)
        primary = label == PRIMARY and advance == ADVANCES[0]
        for width in WIDTHS:
            for replicate in range(WALK_COUNT if primary else CONTROL_REPLICATES):
                jobs.append((label, angle, advance, initial, phases, frozen[width], width, replicate))

    paths = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for row in pool.map(partial(compare_job, bond_law=bond_law), jobs):
            paths.append(row)
            print(f"Completed {len(paths)}/{len(jobs)} fixed-time comparisons.", flush=True)
    summaries = summarize_paths(paths)
    for summary in summaries:
        for method, row in summary["windows"][-1]["methods"].items():
            print(summary["geometry"], summary["radial_step"], summary["width"], method,
                  "late share at 377", row["time_share"][1], "ratios", row["occupancy_ratio"],
                  row["dwell_ratio"], "pass", row["passes"])
    report = {"horizon": HORIZON, "dwell_limit": DWELL_LIMIT, "seeds": [SEED, RETRY_SEED, BOOTSTRAP_SEED],
              "hopping": "inverse gap" if bond_law is None else "exponential gap",
              "paths": paths, "summary": summaries}
    (output / f"fraymus_{version}_fixed_time.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(summaries, output, version=version)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent bath walks")
    args = parser.parse_args()
    run_fixed_time(args.workers)


if __name__ == "__main__":
    main()
