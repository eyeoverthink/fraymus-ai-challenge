"""v61: separate access to a size from retention after the first arrival."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from examples.v46_reservoir import CENTERS, REQUIRED_RATIO, WIDTHS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import ADVANCES, TIME
from examples.v55_fixed_time import DWELL_LIMIT, HORIZON as BASE_HORIZON
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, REPLICATES, _finite, _interval, _ratio, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET, _confirmed_lower
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring


LONG_HORIZON = 4 * BASE_HORIZON
CHECKPOINTS = (BASE_HORIZON, 2 * BASE_HORIZON, LONG_HORIZON)
RESIZE_SEED, BOOTSTRAP_SEED = 6101, 6102
LOCAL_OFFSETS = (-1, 0, 1)
BATH_SETTINGS = tuple((width, "all-site", 0.0) for width in WIDTHS)
SIDES = (-1, 1)
MIN_ELIGIBLE = REPLICATES // 4
PRIMARY_GEOMETRY = (PRIMARY, ADVANCES[0])
GEOMETRY_KEYS = tuple((label, advance) for label, _, advance in GEOMETRY_SPECS)
CONDITIONS = ("center", "geometry", "radial_step", "width", "method", "reset_rate", "side")
NORMAL_95 = NormalDist().inv_cdf(0.975)


def start_side(seed):
    return -1 if seed < REPLICATES // 2 else 1


def walks_for_seed(center, seed):
    side = start_side(seed)
    # The center supplies both the long adjacent run and the matched local probe.
    return [("far", center, center + side * START_OFFSET, LONG_HORIZON)] + [
        ("adjacent", center + offset, center + offset + side,
         LONG_HORIZON if offset == 0 else BASE_HORIZON) for offset in LOCAL_OFFSETS
    ]


def compare_job(job):
    center, label, angle, advance, phases, initial, setting, seed = job
    width, method, reset_rate = setting
    uniform = label == UNIFORM
    spectrum = cached_spectrum(uniform)
    rows = []
    for cohort, marker, start, horizon in walks_for_seed(center, seed):
        rng = np.random.default_rng([RESIZE_SEED, seed])
        path = resolved_walk(initial[start], phases, angle, advance, uniform, width, rng,
                             all_sites=method == "all-site", reset_rate=reset_rate, spectrum_for=spectrum,
                             window=(center - RADIUS, center + RADIUS), horizon=horizon)
        rows.append({"center": center, "geometry": label, "radial_step": advance, "width": width,
                     "method": method, "reset_rate": reset_rate, "replicate": seed, "side": start_side(seed),
                     "cohort": cohort, "marker": marker, "start": start, "horizon": horizon, "path": path})
    return rows


def run_paths(path, workers):
    prepared = {}
    max_size = max(CENTERS) + RADIUS
    for label, angle, advance in GEOMETRY_SPECS:
        source = angle, advance
        if source not in prepared:
            phases = (deposition_history(max_size, advance) if angle is None else
                      np.remainder(np.arange(max_size) * angle, 1))
            history = grow_rings(phases, TIME, STIFFNESS)
            starts = {start for center in CENTERS for seed in (0, REPLICATES - 1)
                      for _, _, start, _ in walks_for_seed(center, seed)}
            prepared[source] = phases, {size: initialize_ring(history, phases, size) for size in starts}

    jobs = [(center, label, angle, advance, phases,
             {start: initial[start] for _, _, start, _ in walks_for_seed(center, seed)}, setting, seed)
            for seed in range(REPLICATES) for setting in BATH_SETTINGS
            for label, angle, advance in GEOMETRY_SPECS for phases, initial in (prepared[angle, advance],)
            for center in CENTERS]
    partial = path.with_suffix(".jsonl.tmp")
    with partial.open("w", encoding="utf-8") as stream, ProcessPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(compare_job, job) for job in jobs]
        for index, result in enumerate(as_completed(pending), 1):
            stream.writelines(json.dumps(row, allow_nan=False) + "\n" for row in result.result())
            if index % 32 == 0 or index == len(jobs):
                stream.flush()
                print(f"Completed {index}/{len(jobs)} matched seed comparisons.", flush=True)
    partial.replace(path)


def first_visits(path):
    """Index the first new visit to each size, with its observed exit direction."""
    sizes, waits = path["sizes"], path["waits"]
    visits = {}
    entered = waits[0]
    for index, (size, duration) in enumerate(zip(sizes[1:], waits[1:]), 1):
        if size not in visits:
            direction = sizes[index + 1] - size if index + 1 < len(sizes) else 0
            visits[size] = entered, duration, direction
        entered += duration
    return visits


def restricted_visit(visit, deadline):
    """Require a full observation window and restrict the wait to the v60 cap."""
    if visit is None or visit[0] > deadline - DWELL_LIMIT:
        return np.nan, 0
    _, duration, direction = visit
    return min(duration, DWELL_LIMIT), direction if duration <= DWELL_LIMIT else 0


def reached_by_checkpoint(paths, marker):
    arrivals = np.array([path.get(marker, (np.inf,))[0] for path in paths])
    return arrivals[:, None] <= CHECKPOINTS


def access_counts(reached):
    size = len(reached)
    z = NORMAL_95
    scale = 1 + z ** 2 / size
    summary = []
    for time, count in zip(CHECKPOINTS, reached.sum(axis=0)):
        fraction = int(count) / size
        midpoint = (fraction + z ** 2 / (2 * size)) / scale
        radius = z * np.sqrt(fraction * (1 - fraction) / size + z ** 2 / (4 * size ** 2)) / scale
        summary.append({"time": time, "reached": int(count), "fraction": fraction,
                        "wilson_interval": [float(max(0, midpoint - radius)), float(min(1, midpoint + radius))]})
    return summary


def retention_summary(paths, marker, deadline, draws):
    observed = [restricted_visit(path.get(marker), deadline) for path in paths]
    waits, exits = np.asarray(observed).T
    eligible = np.isfinite(waits)
    terms = np.where(eligible, waits, 0)
    count = int(eligible.sum())
    boot_count = eligible[draws].sum(axis=1)
    boot_mean = np.divide(terms[draws].sum(axis=1), boot_count, where=boot_count > 0,
                          out=np.full(boot_count.shape, np.nan))
    return {"size": marker, "observation_deadline": deadline, "eligible": count,
            "restricted_mean": float(terms.sum() / count) if count else None,
            "restricted_mean_interval": _interval(boot_mean),
            "exited_up": int(np.count_nonzero(exits == 1)), "exited_down": int(np.count_nonzero(exits == -1)),
            "no_exit_within_limit": int(np.count_nonzero(eligible & (exits == 0)))}, boot_mean


def read_groups(path):
    groups = defaultdict(dict)
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            side, center, seed = row["side"], row["center"], row["replicate"]
            cohort, marker = row["cohort"], row["marker"]
            key = tuple(row[field] for field in CONDITIONS) + (cohort, marker)
            if (not 0 <= seed < REPLICATES or side != start_side(seed) or seed in groups[key]
                    or (cohort, marker, row["start"], row["horizon"]) not in walks_for_seed(center, seed)
                    or row["path"]["sizes"][0] != row["start"]):
                raise ValueError(f"Invalid or duplicate path assignment for {key}, seed {seed}")
            groups[key][seed] = first_visits(row["path"])
    return groups


def ordered_paths(groups, key):
    side = key[-3]
    expected = list(range(0, REPLICATES // 2) if side == -1 else range(REPLICATES // 2, REPLICATES))
    paths = groups.pop(key, {})
    if sorted(paths) != expected:
        raise ValueError(f"Missing or unexpected seeds for {key}")
    return [paths[seed] for seed in expected]


def describe_condition(groups, condition, draws):
    center, *_, side = condition
    far = ordered_paths(groups, (*condition, "far", center))
    near = {center + offset: ordered_paths(groups, (*condition, "adjacent", center + offset))
            for offset in LOCAL_OFFSETS}
    far_hits = reached_by_checkpoint(far, center)
    near_hits = reached_by_checkpoint(near[center], center)
    milestones = [{"size": marker, "access": access_counts(reached_by_checkpoint(far, marker))}
                  for marker in range(center + side * (START_OFFSET - 1), center - side, -side)]
    dwell, distributions = zip(*(retention_summary(paths, size, BASE_HORIZON, draws)
                                 for size, paths in near.items()))
    long_dwell, _ = retention_summary(near[center], center, LONG_HORIZON, draws)
    means = [row["restricted_mean"] if row["restricted_mean"] is not None else np.nan for row in dwell]
    ratio = _ratio(np.asarray(means))
    draws_ratio = _ratio(np.column_stack(distributions))
    return {**dict(zip(CONDITIONS, condition)), "replicates": REPLICATES // 2, "far_access": access_counts(far_hits),
            "adjacent_access": access_counts(near_hits), "far_milestones": milestones, "local_retention": dwell,
            "long_target_retention": long_dwell, "retention_ratio": _finite(ratio),
            "retention_ratio_interval": _interval(draws_ratio),
            "retention_ratio_defined_fraction": float(np.isfinite(draws_ratio).mean())}, (
                draws_ratio, far_hits[draws].mean(axis=1).T, near_hits[draws].mean(axis=1).T)


def confirmation(ratio, advantage, sufficient):
    ratio_lower, advantage_lower = _confirmed_lower(ratio), _confirmed_lower(advantage)
    return {"retention_lower": ratio_lower, "advantage_lower": advantage_lower,
            "enough_eligible_in_every_group": sufficient,
            "passes": (sufficient and ratio_lower is not None and advantage_lower is not None
                       and ratio_lower > REQUIRED_RATIO and advantage_lower > 0)}


def analyze_groups(groups):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    half = REPLICATES // 2
    draws = {side: rng.integers(half, size=(BOOTSTRAPS, half)) for side in SIDES}
    records, samples = {}, {}
    for center in CENTERS:
        for label, advance in GEOMETRY_KEYS:
            for setting in BATH_SETTINGS:
                for side in SIDES:
                    key = center, label, advance, *setting, side
                    records[key], samples[key] = describe_condition(groups, key, draws[side])
    if groups:
        raise ValueError("Unexpected trajectory groups in the archive")

    contrasts, conclusions = [], []
    for setting in BATH_SETTINGS:
        minima = []
        for center in CENTERS:
            target = []
            for side in SIDES:
                key = center, *PRIMARY_GEOMETRY, *setting, side
                controls = [(center, *geometry, *setting, side) for geometry in GEOMETRY_KEYS
                            if geometry != PRIMARY_GEOMETRY]
                ratio, far, near = samples[key]
                control_ratio, control_far, control_near = (np.stack(x) for x in zip(*(samples[c] for c in controls)))
                advantage = ratio - control_ratio.max(axis=0)
                eligible = min(row["eligible"] for k in [key, *controls] for row in records[k]["local_retention"])
                enough = eligible >= MIN_ELIGIBLE
                contrasts.append({**dict(zip(CONDITIONS, key)), "retention_advantage_interval": _interval(advantage),
                                  "retention_advantage_defined_fraction": float(np.isfinite(advantage).mean()),
                                  "minimum_eligible": eligible, **confirmation(ratio, advantage, enough),
                                  "access_difference_vs_control_mean": [
                                      {"time": time, "far_interval": _interval(far_delta),
                                       "adjacent_interval": _interval(near_delta)}
                                      for time, far_delta, near_delta in
                                      zip(CHECKPOINTS, far - control_far.mean(axis=0), near - control_near.mean(axis=0))]})
                target.append((ratio, advantage, enough))
            joint, advantage, enough = zip(*target)
            minima.append((np.min(joint, axis=0), np.min(advantage, axis=0), all(enough)))
            conclusions.append({"center": center, "width": setting[0],
                                **confirmation(*minima[-1])})
        joint, advantage, enough = zip(*minima)
        conclusions.append({"center": None, "width": setting[0],
                            **confirmation(np.min(joint, axis=0), np.min(advantage, axis=0), all(enough))})
    return list(records.values()), contrasts, conclusions


def draw_summary(records, output):
    import matplotlib.pyplot as plt

    narrow_bath = [row for row in records if row["width"] == WIDTHS[0]]
    fig, axes = plt.subplots(2, len(CENTERS), figsize=(13, 7), sharey="row", layout="constrained")
    colors = ("#176c83", "#a14d29")
    for index, center in enumerate(CENTERS):
        upper, lower = axes[:, index]
        for side, color, label in zip(SIDES, colors, ("Start below", "Start above")):
            group = [item for item in narrow_bath if (item["center"], item["side"]) == (center, side)]
            row = next(item for item in group if (item["geometry"], item["radial_step"]) == PRIMARY_GEOMETRY)
            controls = np.asarray([[point["fraction"] for point in item["far_access"]] for item in group if item is not row])
            upper.fill_between(CHECKPOINTS, controls.min(axis=0), controls.max(axis=0), color=color, alpha=0.12)
            for field, linestyle, marker in (("far_access", "-", "o"), ("adjacent_access", "--", "s")):
                access = row[field]
                upper.plot(CHECKPOINTS, [item["fraction"] for item in access], linestyle=linestyle, marker=marker,
                           color=color, label=f"{label}, {START_OFFSET if marker == 'o' else 1} away")
            local = row["local_retention"]
            means = [p["restricted_mean"] if p["restricted_mean"] is not None else np.nan for p in local]
            x = np.asarray([p["size"] for p in local]) + 0.1 * side
            lower.plot(x, means, "o", color=color, label=label)
            for position, item in zip(x, local):
                if item["restricted_mean_interval"] is not None:
                    lower.vlines(position, *item["restricted_mean_interval"], color=color, linewidth=1.4)
        upper.set(title=f"{center} sites", ylim=(-0.03, 1.03), xticks=CHECKPOINTS, xlabel="Elapsed model time")
        lower.set(xticks=[center + offset for offset in LOCAL_OFFSETS], xlabel="Size entered")
        upper.grid(axis="y", alpha=0.15)
        lower.grid(axis="y", alpha=0.15)
    axes[0, 0].set_ylabel("Fraction reaching target")
    axes[0, 0].legend(fontsize=8)
    axes[1, 0].set_ylim(bottom=0)
    axes[1, 0].set_ylabel(f"Mean first dwell capped at {DWELL_LIMIT:,}")
    axes[1, 0].legend(fontsize=8)
    fig.suptitle(f"v61 — autonomous front with bath half-width {WIDTHS[0]:g}, all-site loss, no resets")
    fig.supxlabel(f"Shading shows the geometry control range for starts {START_OFFSET} sites away. "
                  "Dwell bars show 95% bootstrap intervals.", fontsize=9)
    fig.savefig(output / "fraymus_v61_arrival_retention.png", dpi=160)
    plt.close(fig)


def analyze_archive(path, output):
    summary, contrasts, conclusions = analyze_groups(read_groups(path))
    report = {"centers": CENTERS, "radius": RADIUS, "checkpoints": CHECKPOINTS, "dwell_limit": DWELL_LIMIT,
              "retention_deadline": BASE_HORIZON, "replicates_per_side": REPLICATES // 2,
              "minimum_eligible_per_probe": MIN_ELIGIBLE, "retention_ratio_threshold": REQUIRED_RATIO,
              "bath_settings": BATH_SETTINGS, "seeds": [RESIZE_SEED, BOOTSTRAP_SEED], "summary": summary,
              "primary_vs_controls": contrasts, "confirmation": conclusions}
    (output / "fraymus_v61_arrival_retention.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                                            encoding="utf-8")
    draw_summary(summary, output)
    for result in conclusions:
        print(result, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--paths-only", action="store_true", help="Save trajectories for later analysis")
    parser.add_argument("--analyze-existing", action="store_true", help="Use trajectories already in the output folder")
    args = parser.parse_args()
    if args.paths_only and args.analyze_existing:
        parser.error("Choose either path generation or analysis of existing paths")
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "fraymus_v61_paths.jsonl"
    if not args.analyze_existing:
        run_paths(path, args.workers)
    if not args.paths_only:
        analyze_archive(path, args.output)


if __name__ == "__main__":
    main()
