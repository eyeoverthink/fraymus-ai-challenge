"""v65: intervene on the elastic transition-energy shift in full bath walks."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import WIDTHS
from examples.v52_growth_front import UNIFORM
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, _finite, _interval, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET, _confirmed_lower
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import CENTERS as TRAINING_CENTERS, SAFETY_HORIZON, wilson
from examples.v63_transport_decomposition import FRESH_SEEDS, JUMP_BUDGET
from examples.v64_rate_audit import HOLDOUT, output_json, prepare_rings, run_jobs, sha256, stream_rows
from fraymus.transport import count_jumps


CENTERS = (*TRAINING_CENTERS, HOLDOUT)
SCALES = (0.0, 0.5, 1.0)
TARGET_RETAINED_FRACTION = 0.5
RESIZE_SEED, BOOTSTRAP_SEED = 6501, 6502
CONDITIONS = ("center", "geometry", "radial_step", "width")


def protocol():
    return {"centers": list(CENTERS), "widths": list(WIDTHS), "primary_width": WIDTHS[0],
            "geometries": [list(g) for g in GEOMETRY_KEYS], "elastic_scales": list(SCALES),
            "jump_budget": JUMP_BUDGET, "start_offset": START_OFFSET, "radius": RADIUS,
            "safety_horizon": SAFETY_HORIZON, "replicates_per_group": FRESH_SEEDS,
            "resize_seed": RESIZE_SEED, "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_replicates": BOOTSTRAPS,
            "retained_fraction_threshold": TARGET_RETAINED_FRACTION, "reset_rate": 0.0, "method": "all-site",
            "primary_endpoint": "mean of four center-specific control-minus-primary reach gaps",
            "primary_rule": "lower paired 95% limits for the full gap and half full minus zero gap exceed zero"}


def walk_job(job, *, resize_seed=RESIZE_SEED):
    center, label, angle, advance, width, phases, initial, seed, spec_hash = job
    uniform = label == UNIFORM
    spectrum = cached_spectrum(uniform)

    def stop(size, time, jumps):
        return size == center or jumps >= JUMP_BUDGET

    paths = []
    for scale in SCALES:
        rng = np.random.default_rng([resize_seed, seed])
        paths.append(resolved_walk(initial, phases, angle, advance, uniform, width, rng, all_sites=True,
                                   reset_rate=0.0, spectrum_for=spectrum, window=(center - RADIUS, center + RADIUS),
                                   horizon=SAFETY_HORIZON, stop_at_jump=stop, elastic_scale=scale))
    if uniform and any(path != paths[0] for path in paths[1:]):
        raise ValueError("Uniform hopping must give identical paths at all elastic scales")
    return {"center": center, "geometry": label, "radial_step": advance, "width": width, "replicate": seed,
            "protocol_sha256": spec_hash, "paths": [{"scale": scale, "path": path} for scale, path in zip(SCALES, paths)]}


def run_paths(output, workers):
    spec = output / "fraymus_v65_protocol.json"
    output_json(spec, protocol())
    spec_hash = sha256(spec)
    histories = prepare_rings(tuple(center + START_OFFSET for center in CENTERS))
    jobs = [(center, label, angle, advance, width, phases, states[center + START_OFFSET], seed, spec_hash)
            for seed in range(FRESH_SEEDS) for width in WIDTHS
            for label, angle, advance in GEOMETRY_SPECS for phases, states in (histories[angle, advance],)
            for center in CENTERS]
    run_jobs(jobs, walk_job, output / "fraymus_v65_paths.jsonl", workers, "matched walk batches")


def summarize_path(path, center):
    positions = np.asarray(path["sizes"]) - center
    counts, hit = count_jumps(positions, START_OFFSET, RADIUS, JUMP_BUDGET)
    discretionary = counts[1:-1]
    return hit, int(discretionary[..., 1].sum()), int(discretionary.sum())


def read_groups(output):
    spec = output / "fraymus_v65_protocol.json"
    if json.loads(spec.read_text(encoding="utf-8")) != protocol():
        raise ValueError("The saved protocol differs from this analysis")
    fingerprint = sha256(spec)
    groups = defaultdict(dict)
    for row in stream_rows(output / "fraymus_v65_paths.jsonl"):
        key = tuple(row[field] for field in CONDITIONS)
        seed = row["replicate"]
        paths = row["paths"]
        if (row["protocol_sha256"] != fingerprint or seed in groups[key]
                or tuple(p["scale"] for p in paths) != SCALES
                or any(p["path"]["resets"] for p in paths)):
            raise ValueError(f"Unexpected path assignment for {key}, seed {seed}")
        if row["geometry"] == UNIFORM and any(p["path"] != paths[0]["path"] for p in paths[1:]):
            raise ValueError("Uniform hopping paths diverged")
        groups[key][seed] = [summarize_path(p["path"], row["center"]) for p in paths]
    ordered = {}
    expected = {(center, *geometry, width) for center in CENTERS for geometry in GEOMETRY_KEYS for width in WIDTHS}
    if set(groups) != expected:
        raise ValueError("The archive has missing or unexpected conditions")
    for key, cohort in groups.items():
        if sorted(cohort) != list(range(FRESH_SEEDS)):
            raise ValueError(f"Incomplete seeds for {key}")
        ordered[key] = np.asarray([cohort[seed] for seed in range(FRESH_SEEDS)], dtype=float)
    return ordered, fingerprint


def ratio_of_sums(numerator, denominator):
    return np.divide(numerator, denominator, where=denominator > 0,
                     out=np.full(denominator.shape, np.nan, dtype=float))


def describe_group(group, draws):
    hits, up, total = group.transpose(2, 0, 1)
    known = np.isfinite(hits).sum(axis=0)
    count = np.nansum(hits, axis=0).astype(int)
    memory = hits[draws]
    reach = ratio_of_sums(np.nansum(memory, axis=1), np.isfinite(memory).sum(axis=1))
    bias = ratio_of_sums(up[draws].sum(axis=1), total[draws].sum(axis=1))
    details = [{"scale": scale, "reached": int(n), "resolved": int(m), "reach_interval": wilson(int(n), int(m)),
                "upward_fraction": _finite(p), "discretionary_jumps": int(jumps)}
               for scale, n, m, p, jumps in zip(SCALES, count, known, bias[0], total.sum(axis=0))]
    return details, reach, bias


def estimate(samples):
    return {"estimate": _finite(samples[0]), "interval": _interval(samples[1:])}


def half_contrast(gaps):
    return TARGET_RETAINED_FRACTION * gaps[:, -1] - gaps[:, 0]


def half_test(full, contrast, complete):
    lower_full = _confirmed_lower(full[1:])
    lower_contrast = _confirmed_lower(contrast[1:])
    return {"half_deficit_contrast": estimate(contrast), "full_gap_lower": lower_full,
            "half_deficit_lower": lower_contrast, "all_paths_resolved": complete,
            "passes": (complete and lower_full is not None and lower_contrast is not None
                       and lower_full > 0 and lower_contrast > 0)}


def analyze_groups(groups):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = np.vstack((np.arange(FRESH_SEEDS), rng.integers(FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))))
    detail, comparisons, by_width = [], [], []
    for width in WIDTHS:
        gaps, directional, resolved = [], [], []
        for center in CENTERS:
            condition = {geometry: describe_group(groups[center, *geometry, width], draws) for geometry in GEOMETRY_KEYS}
            complete = all(row["resolved"] == FRESH_SEEDS for rows, _, _ in condition.values() for row in rows)
            primary = condition[PRIMARY_GEOMETRY]
            controls = [value for geometry, value in condition.items() if geometry != PRIMARY_GEOMETRY]
            gap = np.mean([control[1] for control in controls], axis=0) - primary[1]
            upward = primary[2] - np.mean([control[2] for control in controls], axis=0)
            comparisons.append({"center": center, "width": width,
                                "scales": [{"scale": scale, "reach_gap": estimate(g), "upward_gap": estimate(u)}
                                           for scale, g, u in zip(SCALES, gap.T, upward.T)],
                                **half_test(gap[:, -1], half_contrast(gap), complete)})
            for (label, advance), (rows, _, _) in condition.items():
                detail.append({"center": center, "width": width, "geometry": label, "radial_step": advance,
                               "scales": rows})
            gaps.append(gap)
            directional.append(upward)
            resolved.append(complete)
        average = np.mean(gaps, axis=0)
        upward = np.mean(directional, axis=0)
        tests = half_test(average[:, -1], half_contrast(average), all(resolved))
        all_windows = half_test(np.min([g[:, -1] for g in gaps], axis=0),
                                np.min([half_contrast(g) for g in gaps], axis=0),
                                all(resolved))
        by_width.append({"width": width, "scales": [
            {"scale": scale, "reach_gap": estimate(g), "upward_gap": estimate(u)}
            for scale, g, u in zip(SCALES, average.T, upward.T)],
            "gap_reduction": estimate(average[:, -1] - average[:, 0]),
            "all_windows_halved": all_windows, **tests})
    return detail, comparisons, by_width


def draw_results(comparisons, overall, output):
    import matplotlib.pyplot as plt

    colors = ("#6e6e6e", "#2c75a0", "#b55139", "#807685")
    fig, axes = plt.subplots(1, len(WIDTHS), figsize=(10.5, 4), sharey=True, layout="constrained")
    for axis, width, aggregate in zip(axes, WIDTHS, overall):
        for center, color in zip(CENTERS, colors):
            case = next(row for row in comparisons if row["width"] == width and row["center"] == center)
            values = [100 * p["reach_gap"]["estimate"] if p["reach_gap"]["estimate"] is not None else np.nan
                      for p in case["scales"]]
            axis.plot(SCALES, values, color=color, alpha=0.7, linewidth=1.2, label=str(center))
        points = [p["reach_gap"] for p in aggregate["scales"]]
        values = [100 * p["estimate"] if p["estimate"] is not None else np.nan for p in points]
        axis.plot(SCALES, values, "o-", color="#182d35", linewidth=2, label="Four-window mean")
        for scale, point in zip(SCALES, points):
            if point["interval"] is not None:
                axis.vlines(scale, *[100 * x for x in point["interval"]], color="#182d35", linewidth=1.4)
        axis.axhline(0, color="0.55", linewidth=0.8)
        axis.set(title=f"Bath half-width {width:g}", xlabel="Fraction of elastic shift in bath rates", xticks=SCALES)
        axis.grid(axis="y", alpha=0.15)
    axes[0].set_ylabel("Reach deficit after 128 jumps (percentage points)")
    axes[-1].legend(fontsize=8)
    fig.savefig(output / "fraymus_v65_elastic_shift.png", dpi=160)
    plt.close(fig)


def analyze_archive(output):
    groups, spec_hash = read_groups(output)
    summary, comparisons, overall = analyze_groups(groups)
    report = {"protocol_sha256": spec_hash, "uniform_matched_batches": len(CENTERS) * len(WIDTHS) * FRESH_SEEDS,
              "path_count": sum(len(group) for group in groups.values()) * len(SCALES),
              "summary": summary, "by_center": comparisons, "by_width": overall}
    output_json(output / "fraymus_v65_results.json", report)
    draw_results(comparisons, overall, output)
    for result in overall:
        print(f"Width {result['width']}: averaged gap reduction {result['gap_reduction']}, "
              f"halving passes {result['passes']}, all windows {result['all_windows_halved']['passes']}.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--paths-only", action="store_true", help="Save matched trajectories for later analysis")
    mode.add_argument("--analyze-existing", action="store_true", help="Analyze the matched trajectories already saved")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.analyze_existing:
        run_paths(args.output, args.workers)
    if not args.paths_only:
        analyze_archive(args.output)


if __name__ == "__main__":
    main()
