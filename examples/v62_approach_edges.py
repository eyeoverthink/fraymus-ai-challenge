"""v62: compare approach by elapsed time and accepted jumps, then probe local edges."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from math import fsum
from pathlib import Path

import numpy as np

from examples.v46_reservoir import WIDTHS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import TIME
from examples.v55_fixed_time import DWELL_LIMIT
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, _interval, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET, _confirmed_lower
from examples.v61_arrival_retention import CHECKPOINTS, GEOMETRY_KEYS, LONG_HORIZON, PRIMARY_GEOMETRY, NORMAL_95
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring


TARGET = 377
PLACEBO_OFFSET = 12
CENTERS = (TARGET - PLACEBO_OFFSET, TARGET, TARGET + PLACEBO_OFFSET)
EDGES = (0, 1, 2)  # Source offsets for downward jumps.
PREPARATIONS = ("fresh", "carried")
CLOCK_CHECKPOINTS = CHECKPOINTS[:2]
JUMP_CHECKPOINTS = (32, 64, 128)
SAFETY_HORIZON = 4 * LONG_HORIZON
ACQUISITION_JUMPS = 16
ACCESS_SEEDS, EDGE_SEEDS = 32, 64
MIN_PROBES = EDGE_SEEDS // 4
RESIZE_SEED, BOOTSTRAP_SEED = 6201, 6202
LARGE_LOCAL_DROP = 0.5
CONDITIONS = ("center", "geometry", "radial_step", "width")


def access_stop(center):
    def stop(size, time, jumps):
        return size == center or (time >= CLOCK_CHECKPOINTS[-1] and jumps >= JUMP_CHECKPOINTS[-1])

    return stop


def probe_stop(source, start):
    entered = source == start

    def stop(size, time, jumps):
        nonlocal entered
        if entered:
            return True
        entered = size == source
        return jumps >= ACQUISITION_JUMPS and not entered

    return stop


def compare_job(job):
    center, label, angle, advance, width, phases, initial, seed = job
    uniform = label == UNIFORM
    spectrum = cached_spectrum(uniform)
    base = {"center": center, "geometry": label, "radial_step": advance, "width": width, "replicate": seed}

    def run(start, stop, stream):
        rng = np.random.default_rng([RESIZE_SEED, seed, stream])
        return resolved_walk(initial[start], phases, angle, advance, uniform, width, rng,
                             all_sites=True, reset_rate=0.0, spectrum_for=spectrum,
                             window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON,
                             stop_at_jump=stop)

    rows = []
    if seed < ACCESS_SEEDS:
        start = center + START_OFFSET
        rows.append({**base, "cohort": "access", "start": start, "path": run(start, access_stop(center), 0)})
    for offset in EDGES:
        source = center + offset
        for index, prep in enumerate(PREPARATIONS):
            start = source + index
            rows.append({**base, "cohort": prep, "start": start, "source": source,
                         "path": run(start, probe_stop(source, start), index + 1)})
    return rows


def run_paths(path, workers):
    prepared = {}
    max_size = max(CENTERS) + RADIUS
    starts = {center + offset for center in CENTERS for offset in (*range(max(EDGES) + 2), START_OFFSET)}
    for label, angle, advance in GEOMETRY_SPECS:
        key = angle, advance
        if key not in prepared:
            phases = (deposition_history(max_size, advance) if angle is None else
                      np.remainder(np.arange(max_size) * angle, 1))
            history = grow_rings(phases, TIME, STIFFNESS)
            prepared[key] = phases, {n: initialize_ring(history, phases, n) for n in starts}
    jobs = [(center, label, angle, advance, width, phases,
             {n: initial[n] for n in (center + START_OFFSET, *(center + offset for offset in range(max(EDGES) + 2)))},
             seed)
            for seed in range(EDGE_SEEDS) for width in WIDTHS
            for label, angle, advance in GEOMETRY_SPECS for phases, initial in (prepared[angle, advance],)
            for center in CENTERS]
    temporary = path.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as stream, ProcessPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(compare_job, job) for job in jobs]
        for index, result in enumerate(as_completed(pending), 1):
            stream.writelines(json.dumps(row, allow_nan=False) + "\n" for row in result.result())
            if index % 40 == 0 or index == len(jobs):
                stream.flush()
                print(f"Completed {index}/{len(jobs)} matched batches.", flush=True)
    temporary.replace(path)


def first_entry(path, size):
    return next((index for index, n in enumerate(path["sizes"]) if n == size), None)


def access_outcome(path, center):
    """Record successes and distinguish known misses from safety-time censoring."""
    arrival = first_entry(path, center)
    if arrival is not None:
        entry_time = fsum(path["waits"][:arrival])
        return [int(entry_time <= time) for time in CLOCK_CHECKPOINTS] + [
            int(arrival <= jumps) for jumps in JUMP_CHECKPOINTS]
    elapsed = fsum(path["waits"])
    jumps = len(path["sizes"]) - 1
    return [0 if elapsed >= time else np.nan for time in CLOCK_CHECKPOINTS] + [
        0 if jumps >= checkpoint else np.nan for checkpoint in JUMP_CHECKPOINTS]


def edge_outcome(path, source):
    """Measure the first exit from the prepared or first-arriving full state."""
    entry = first_entry(path, source)
    if entry is None:
        return False, np.nan, np.nan
    duration = path["waits"][entry]
    if entry + 1 == len(path["sizes"]):
        return True, np.nan, DWELL_LIMIT if duration >= DWELL_LIMIT else np.nan
    down = int(path["sizes"][entry + 1] == source - 1)
    return True, down, min(duration, DWELL_LIMIT)


def bootstrap_mean(values, draws):
    valid = np.isfinite(values)
    safe = np.where(valid, values, 0.0)
    counts = valid[draws].sum(axis=1)
    return np.divide(safe[draws].sum(axis=1), counts, where=counts > 0, out=np.full(counts.shape, np.nan))


def point_mean(values):
    finite = values[np.isfinite(values)]
    return float(finite.mean()) if finite.size else None


def wilson(successes, total):
    if total == 0:
        return None
    z = NORMAL_95
    p = successes / total
    scale = 1 + z ** 2 / total
    midpoint = (p + z ** 2 / (2 * total)) / scale
    radius = z * np.sqrt(p * (1 - p) / total + z ** 2 / (4 * total ** 2)) / scale
    return [float(max(0, midpoint - radius)), float(min(1, midpoint + radius))]


def read_groups(path):
    groups = defaultdict(dict)
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            key = tuple(row[field] for field in CONDITIONS)
            seed, size = row["replicate"], row["center"]
            cohort, start, trajectory = row["cohort"], row["start"], row["path"]
            if cohort == "access" and start == size + START_OFFSET and 0 <= seed < ACCESS_SEEDS:
                key = *key, cohort
                value = access_outcome(trajectory, size)
            elif cohort in PREPARATIONS and 0 <= seed < EDGE_SEEDS:
                source = row["source"]
                if source - size not in EDGES or start != source + PREPARATIONS.index(cohort):
                    raise ValueError("Invalid probe assignment")
                key = *key, cohort, source
                value = edge_outcome(trajectory, source)
            else:
                raise ValueError("Invalid cohort assignment")
            if seed in groups[key] or trajectory["sizes"][0] != start:
                raise ValueError(f"Duplicate or invalid path for {key}, seed {seed}")
            groups[key][seed] = value
    return groups


def ordered_group(groups, key, size):
    group = groups.pop(key, {})
    if sorted(group) != list(range(size)):
        raise ValueError(f"Unexpected seeds for {key}")
    return np.array([group[seed] for seed in range(size)], dtype=float)


def describe_access(group, draws):
    reached = [int(np.nansum(column)) for column in group.T]
    totals = np.isfinite(group).sum(axis=0)
    summaries = [{"axis": axis, "checkpoint": value, "reached": hits, "resolved": int(total),
                  "replicates": ACCESS_SEEDS, "wilson_interval": wilson(hits, int(total))}
                 for (axis, value), hits, total in zip(
                     [("time", value) for value in CLOCK_CHECKPOINTS] + [("jumps", value) for value in JUMP_CHECKPOINTS],
                     reached, totals)]
    return summaries, bootstrap_mean(group, draws).T


def describe_edge(group, draws, source):
    entered, directions, waits = group.T
    down, known = int(np.nansum(directions)), int(np.isfinite(directions).sum())
    wait_samples = bootstrap_mean(waits, draws)
    record = {"source": source, "target": source - 1, "replicates": EDGE_SEEDS, "entered": int(entered.sum()),
              "exits_observed": known, "downward_exits": down, "down_probability": point_mean(directions),
              "down_interval": wilson(down, known), "waits_observed_through_cap": int(np.isfinite(waits).sum()),
              "restricted_mean_wait": point_mean(waits), "restricted_mean_wait_interval": _interval(wait_samples)}
    return record, bootstrap_mean(directions, draws), wait_samples


def safe_ratio(numerator, denominator):
    return np.divide(numerator, denominator, where=denominator > 0, out=np.full_like(denominator, np.nan))


def edge_ratios(values):
    """Middle downward edge versus both flanks in direction and holding time."""
    low, middle, high = values
    return safe_ratio(middle[0], np.minimum(low[0], high[0])), safe_ratio(middle[1], np.maximum(low[1], high[1]))


def conservative_upper(samples):
    lower = _confirmed_lower(-samples)
    return None if lower is None else -lower


def analyze_groups(groups):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    access_draws = rng.integers(ACCESS_SEEDS, size=(BOOTSTRAPS, ACCESS_SEEDS))
    edge_draws = rng.integers(EDGE_SEEDS, size=(BOOTSTRAPS, EDGE_SEEDS))
    access, access_samples, edges, ratio_samples = {}, {}, {}, {}
    for center in CENTERS:
        for geometry in GEOMETRY_KEYS:
            for width in WIDTHS:
                key = center, *geometry, width
                access[key], access_samples[key] = describe_access(
                    ordered_group(groups, (*key, "access"), ACCESS_SEEDS), access_draws)
                for prep in PREPARATIONS:
                    described = [describe_edge(ordered_group(groups, (*key, prep, center + offset), EDGE_SEEDS),
                                               edge_draws, center + offset) for offset in EDGES]
                    records, directions, waits = zip(*described)
                    edges[key, prep] = records
                    ratio_samples[key, prep] = edge_ratios(list(zip(directions, waits)))
    if groups:
        raise ValueError("Unexpected conditions in the archive")
    controls = [group for group in GEOMETRY_KEYS if group != PRIMARY_GEOMETRY]
    access_contrasts, edge_contrasts, conclusions = [], [], []
    for width in WIDTHS:
        for center in CENTERS:
            key = center, *PRIMARY_GEOMETRY, width
            relative = access_samples[key] - np.mean([access_samples[center, *g, width] for g in controls], axis=0)
            access_contrasts.append({"center": center, "width": width,
                                     "primary_minus_geometry_mean_intervals": [_interval(v) for v in relative],
                                     "jump_vs_clock_gap_change_interval": _interval(
                                         relative[-1] - relative[len(CLOCK_CHECKPOINTS) - 1])})
        key = TARGET, *PRIMARY_GEOMETRY, width
        comparisons = [(TARGET, *g, width) for g in controls] + [
            (center, *PRIMARY_GEOMETRY, width) for center in CENTERS if center != TARGET]
        directional, timing, relative_directional, relative_timing, support = [], [], [], [], []
        for prep in PREPARATIONS:
            down, wait = ratio_samples[key, prep]
            control_down, control_wait = np.asarray([ratio_samples[control, prep] for control in comparisons]).transpose(1, 0, 2)
            direction_gap = down - np.min(control_down, axis=0)
            timing_gap = wait - np.max(control_wait, axis=0)
            records = [record for condition in [key, *comparisons] for record in edges[condition, prep]]
            direction_n = min(record["exits_observed"] for record in records)
            wait_n = min(record["waits_observed_through_cap"] for record in records)
            support.append((direction_n, wait_n))
            directional.append(down)
            timing.append(wait)
            relative_directional.append(direction_gap)
            relative_timing.append(timing_gap)
            edge_contrasts.append({"width": width, "preparation": prep, "down_ratio_interval": _interval(down),
                                   "wait_ratio_interval": _interval(wait), "direction_gap_interval": _interval(direction_gap),
                                   "wait_gap_interval": _interval(timing_gap),
                                   "minimum_observed_exits": direction_n, "minimum_observed_waits": wait_n})
        direction_upper = conservative_upper(np.max(directional, axis=0))
        direction_gap_upper = conservative_upper(np.max(relative_directional, axis=0))
        wait_lower = _confirmed_lower(np.min(timing, axis=0))
        wait_gap_lower = _confirmed_lower(np.min(relative_timing, axis=0))
        conclusions.append({
            "width": width, "joint_down_ratio_upper": direction_upper, "joint_direction_gap_upper": direction_gap_upper,
            "joint_wait_ratio_lower": wait_lower, "joint_wait_gap_lower": wait_gap_lower,
            "large_isolated_directional_drop": (min(a for a, _ in support) >= MIN_PROBES
                                                and direction_upper is not None and direction_upper < LARGE_LOCAL_DROP
                                                and direction_gap_upper is not None and direction_gap_upper < 0),
            "large_isolated_slow_clock": (min(b for _, b in support) >= MIN_PROBES and wait_lower is not None
                                        and wait_lower > 1 / LARGE_LOCAL_DROP
                                        and wait_gap_lower is not None and wait_gap_lower > 0)})
    return {
        "target": TARGET, "centers": CENTERS, "widths": WIDTHS, "radius": RADIUS, "start_offset": START_OFFSET,
        "clock_checkpoints": CLOCK_CHECKPOINTS, "jump_checkpoints": JUMP_CHECKPOINTS, "safety_horizon": SAFETY_HORIZON,
        "acquisition_jump_cap": ACQUISITION_JUMPS, "dwell_limit": DWELL_LIMIT,
        "access_seeds_per_group": ACCESS_SEEDS, "probe_seeds_per_group": EDGE_SEEDS,
        "seeds": [RESIZE_SEED, BOOTSTRAP_SEED], "minimum_probe_support": MIN_PROBES,
        "large_local_drop_ratio": LARGE_LOCAL_DROP, "method": "all-site", "reset_rate": 0.0,
        "access": [{**dict(zip(CONDITIONS, key)), "checkpoints": rows} for key, rows in access.items()],
        "edge_probes": [{**dict(zip(CONDITIONS, key)), "preparation": prep, "edges": rows}
                        for (key, prep), rows in edges.items()],
        "primary_vs_controls_access": access_contrasts, "target_vs_controls_edges": edge_contrasts,
        "localization": conclusions}


def draw_summary(report, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, len(WIDTHS), figsize=(10, 9), sharey="row", layout="constrained")
    colors = ("#176c83", "#a14d29")
    for column, width in enumerate(WIDTHS):
        group = [item for item in report["access"] if item["center"] == TARGET and item["width"] == width]
        primary = next(item for item in group if (item["geometry"], item["radial_step"]) == PRIMARY_GEOMETRY)
        for axis, kind, label in zip(axes[:2, column], ("time", "jumps"), ("Model time", "Accepted jumps")):
            points = [item for item in primary["checkpoints"] if item["axis"] == kind]
            x = [point["checkpoint"] for point in points]
            y = [point["reached"] / point["replicates"] for point in points]
            geometry = [[p["reached"] / p["replicates"] for p in item["checkpoints"] if p["axis"] == kind]
                        for item in group if item is not primary]
            axis.fill_between(x, np.min(geometry, axis=0), np.max(geometry, axis=0), alpha=0.18, color=colors[0],
                              label="Geometry control range")
            axis.plot(x, y, "o-", color=colors[0], label="Autonomous front")
            axis.set(xlabel=label, xticks=x, ylim=(0, 1))
            axis.grid(axis="y", alpha=0.18)
        edge_axis = axes[2, column]
        for prep, color, marker, offset in zip(PREPARATIONS, colors, ("o", "s"), (-0.1, 0.1)):
            probe = next(item for item in report["edge_probes"] if item["center"] == TARGET and item["width"] == width
                         and item["preparation"] == prep and (item["geometry"], item["radial_step"]) == PRIMARY_GEOMETRY)
            for point in probe["edges"]:
                x = point["source"] + offset
                if point["down_probability"] is not None:
                    edge_axis.plot(x, point["down_probability"], marker, color=color,
                                   label=prep.capitalize() if point["source"] == TARGET else None)
                    edge_axis.vlines(x, *point["down_interval"], color=color)
        axes[0, column].set_title(f"Bath half-width {width:g}")
        edge_axis.set(xlabel="Size before the next jump", xticks=[TARGET + offset for offset in EDGES], ylim=(0, 1))
        edge_axis.grid(axis="y", alpha=0.18)
    for axis, label in zip(axes[:, 0], ("Fraction reaching 377", "Fraction reaching 377", "Next jump is downward")):
        axis.set_ylabel(label)
    axes[0, 0].legend(fontsize=8)
    axes[2, 0].legend(fontsize=8)
    fig.suptitle("v62 — approach from 385 and the three local downward edges")
    fig.savefig(output / "fraymus_v62_approach_edges.png", dpi=160)
    plt.close(fig)


def analyze_archive(path, output):
    report = analyze_groups(read_groups(path))
    (output / "fraymus_v62_approach_edges.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                                         encoding="utf-8")
    draw_summary(report, output)
    for result in report["localization"]:
        print(result, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--paths-only", action="store_true", help="Save trajectories for later analysis")
    mode.add_argument("--analyze-existing", action="store_true", help="Use trajectories already in the output folder")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "fraymus_v62_paths.jsonl"
    if not args.analyze_existing:
        run_paths(path, args.workers)
    if not args.paths_only:
        analyze_archive(path, args.output)


if __name__ == "__main__":
    main()
