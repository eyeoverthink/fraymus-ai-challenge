"""v63: measure upward bias and immediate reversal in the approach walks."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import WIDTHS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import TIME
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import _finite, _interval, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import ACCESS_SEEDS, CENTERS, JUMP_CHECKPOINTS, SAFETY_HORIZON
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring
from fraymus.transport import count_jumps, first_passage, fit_jump_kernel


JUMP_BUDGET = JUMP_CHECKPOINTS[-1]
FRESH_SEEDS = ACCESS_SEEDS
RESIZE_SEED, BOOTSTRAP_SEED = 6301, 6302
BOOTSTRAPS = 2000
PSEUDOCOUNT = 0.5
MAX_GAP_ERROR = 0.10
CONDITIONS = ("center", "geometry", "radial_step", "width")


def compare_job(job):
    center, label, angle, advance, width, phases, initial, seed = job
    uniform = label == UNIFORM
    rng = np.random.default_rng([RESIZE_SEED, seed])

    def stop(size, time, jumps):
        return size == center or jumps >= JUMP_BUDGET

    path = resolved_walk(initial, phases, angle, advance, uniform, width, rng,
                         all_sites=True, reset_rate=0.0, spectrum_for=cached_spectrum(uniform),
                         window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON, stop_at_jump=stop)
    return {"center": center, "geometry": label, "radial_step": advance, "width": width, "replicate": seed,
            "start": center + START_OFFSET, "path": path}


def run_paths(path, workers):
    prepared = {}
    max_size = max(CENTERS) + RADIUS
    for _, angle, advance in GEOMETRY_SPECS:
        key = angle, advance
        if key not in prepared:
            phases = (deposition_history(max_size, advance) if angle is None else
                      np.remainder(np.arange(max_size) * angle, 1))
            history = grow_rings(phases, TIME, STIFFNESS)
            prepared[key] = phases, {center: initialize_ring(history, phases, center + START_OFFSET) for center in CENTERS}
    jobs = [(center, label, angle, advance, width, phases, initial[center], seed)
            for seed in range(FRESH_SEEDS) for width in WIDTHS
            for label, angle, advance in GEOMETRY_SPECS for phases, initial in (prepared[angle, advance],)
            for center in CENTERS]
    temporary = path.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as stream, ProcessPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(compare_job, job) for job in jobs]
        for index, result in enumerate(as_completed(pending), 1):
            stream.write(json.dumps(result.result(), allow_nan=False) + "\n")
            if index % 40 == 0 or index == len(jobs):
                stream.flush()
                print(f"Completed {index}/{len(jobs)} validation walks.", flush=True)
    temporary.replace(path)


def read_counts(path, *, training):
    grouped = defaultdict(dict)
    replicates = ACCESS_SEEDS if training else FRESH_SEEDS
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if training and row["cohort"] != "access":
                continue
            key = tuple(row[field] for field in CONDITIONS)
            trajectory, seed = row["path"], row["replicate"]
            if (not 0 <= seed < replicates or seed in grouped[key] or row["start"] != row["center"] + START_OFFSET
                    or trajectory["resets"] != 0):
                raise ValueError(f"Invalid trajectory assignment for {key}, seed {seed}")
            positions = np.asarray(trajectory["sizes"]) - row["center"]
            grouped[key][seed] = count_jumps(positions, START_OFFSET, RADIUS, JUMP_BUDGET)
    groups = {}
    for key, group in grouped.items():
        if sorted(group) != list(range(replicates)):
            raise ValueError(f"Unbalanced trajectory cohort for {key}")
        counts, hits = zip(*(group[seed] for seed in range(replicates)))
        groups[key] = np.stack(counts), np.asarray(hits)
    expected = {(center, *geometry, width) for center in CENTERS for geometry in GEOMETRY_KEYS for width in WIDTHS}
    if set(groups) != expected:
        raise ValueError("Trajectory archive is missing or contains unexpected conditions")
    return groups


def projected_reach(bias, memory):
    return first_passage(bias._replace(reversal_log_odds=memory.reversal_log_odds), START_OFFSET, JUMP_BUDGET)


def average_swaps(primary, reference, bias_swap, reversal_swap):
    """Average each factor's change across the two possible swap orders."""
    return np.stack(((bias_swap - primary + reference - reversal_swap) / 2,
                     (reversal_swap - primary + reference - bias_swap) / 2))


def geometry_swaps(primary, control, primary_reach, control_reach):
    bias_swap = projected_reach(control, primary)
    memory_swap = projected_reach(primary, control)
    regular = average_swaps(primary_reach, control_reach, bias_swap, memory_swap)

    # Use common first-jump and final-edge laws in the sensitivity comparison.
    interior_odds = primary.upward_log_odds.copy()
    interior_odds[..., 1] = control.upward_log_odds[..., 1]
    aligned = primary._replace(first_up=control.first_up, upward_log_odds=interior_odds)
    aligned_base = projected_reach(aligned, primary)
    aligned_memory_swap = projected_reach(aligned, control)
    interior = average_swaps(aligned_base, control_reach, bias_swap, aligned_memory_swap)
    return regular, interior


def summary(samples):
    """The first row is the point estimate, followed by whole-seed resamples."""
    return {"estimate": _finite(samples[0]), "interval": _interval(samples[1:])}


def respread(rng, seeds):
    return np.vstack((np.arange(seeds), rng.integers(seeds, size=(BOOTSTRAPS, seeds))))


def observed_reach(hits, draws):
    sampled = hits[draws]
    resolved = np.isfinite(sampled).sum(axis=1)
    return np.divide(np.nansum(sampled, axis=1), resolved, where=resolved > 0, out=np.full(resolved.shape, np.nan))


def direction_rates(counts):
    # Count only discretionary interior jumps with an observed preceding direction.
    interior = counts[:, 1:-1, :2, :].sum(axis=(0, 1))
    total = interior.sum()
    return {"interior_jumps": int(total),
            "upward_fraction": float(interior[:, 1].sum() / total) if total else None,
            "immediate_reversal_fraction": float((interior[0, 1] + interior[1, 0]) / total) if total else None}


def analyze_groups(training, validation):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    training_draws, validation_draws = respread(rng, ACCESS_SEEDS), respread(rng, FRESH_SEEDS)
    controls = [geometry for geometry in GEOMETRY_KEYS if geometry != PRIMARY_GEOMETRY]
    rows = []
    for center in CENTERS:
        for width in WIDTHS:
            kernels, predictions, observations, details = {}, {}, {}, {}
            for geometry in GEOMETRY_KEYS:
                key = center, *geometry, width
                counts, _ = training[key]
                fresh_counts, hits = validation[key]
                train_counts = counts[training_draws].sum(axis=1)
                kernels[geometry] = fit_jump_kernel(train_counts, START_OFFSET, PSEUDOCOUNT)
                predictions[geometry] = projected_reach(kernels[geometry], kernels[geometry])
                observations[geometry] = observed_reach(hits, validation_draws)
                details[geometry] = {"geometry": geometry[0], "radial_step": geometry[1],
                                     "reached": int(np.nansum(hits)), "resolved": int(np.isfinite(hits).sum()),
                                     "predicted_reach": summary(predictions[geometry]),
                                     "observed_reach": summary(observations[geometry]),
                                     **direction_rates(fresh_counts),
                                     "training_counts": train_counts[0].tolist()}
            primary, prediction, observation = (data[PRIMARY_GEOMETRY] for data in (kernels, predictions, observations))
            observed_gap = np.mean([observations[g] for g in controls], axis=0) - observation
            predicted_gap = np.mean([predictions[g] for g in controls], axis=0) - prediction
            gaps = [geometry_swaps(primary, kernels[g], prediction, predictions[g]) for g in controls]
            regular, aligned = np.mean(gaps, axis=0)
            error = summary(predicted_gap - observed_gap)
            adequate = (all(x["resolved"] == FRESH_SEEDS for x in details.values())
                        and error["estimate"] is not None and abs(error["estimate"]) <= MAX_GAP_ERROR
                        and error["interval"] is not None and error["interval"][0] <= 0 <= error["interval"][1])
            rows.append({"center": center, "width": width, "groups": list(details.values()),
                         "observed_gap": summary(observed_gap), "predicted_gap": summary(predicted_gap),
                         "prediction_error": error, "meets_validation_rule": bool(adequate),
                         "upward_bias": summary(regular[0]), "backtracking": summary(regular[1]),
                         "common_endpoint_laws": {"upward_bias": summary(aligned[0]), "backtracking": summary(aligned[1])}})
    return rows


def draw_summary(rows, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(WIDTHS), figsize=(11, 4), sharey=True, layout="constrained")
    colors = ("#274b68", "#9a4b29", "#427757")
    for axis, width in zip(axes, WIDTHS):
        selected = [row for row in rows if row["width"] == width]
        for label, field, color, offset in zip(("Observed gap", "Upward bias contribution", "Backtracking contribution"),
                                                ("observed_gap", "upward_bias", "backtracking"), colors, (-0.17, 0, 0.17)):
            for index, row in enumerate(selected):
                x = index + offset
                value = row[field]
                if value["interval"] is not None:
                    axis.vlines(x, *[100 * bound for bound in value["interval"]], color=color, linewidth=1.3)
                if value["estimate"] is not None:
                    axis.plot(x, 100 * value["estimate"], "o", color=color, label=label if index == 0 else None)
        axis.axhline(0, color="0.6", linewidth=0.9)
        axis.set(title=f"Bath half-width {width:g}", xlabel="Window center", xticks=range(len(selected)), xticklabels=CENTERS)
        axis.grid(axis="y", alpha=0.15)
    axes[0].set_ylabel("Effect on reach deficit (percentage points)")
    axes[-1].legend(fontsize=8)
    fig.suptitle("v63 — first passage by 128 accepted jumps")
    fig.savefig(output / "fraymus_v63_transport_decomposition.png", dpi=160)
    plt.close(fig)


def analyze_archive(training_path, validation_path, output):
    rows = analyze_groups(read_counts(training_path, training=True), read_counts(validation_path, training=False))
    digests = {}
    for label, archive in (("training", training_path), ("validation", validation_path)):
        with archive.open("rb") as stream:
            digests[label] = file_digest(stream, "sha256").hexdigest()
    report = {"centers": CENTERS, "widths": WIDTHS, "radius": RADIUS, "start_offset": START_OFFSET,
              "jump_budget": JUMP_BUDGET, "training_seeds": ACCESS_SEEDS, "validation_seeds": FRESH_SEEDS,
              "pseudocount": PSEUDOCOUNT, "maximum_gap_validation_error": MAX_GAP_ERROR,
              "bootstrap_replicates": BOOTSTRAPS, "seeds": [RESIZE_SEED, BOOTSTRAP_SEED], "sha256": digests,
              "method": "all-site", "reset_rate": 0.0, "results": rows}
    (output / "fraymus_v63_transport_decomposition.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    draw_summary(rows, output)
    for row in rows:
        print(row["center"], row["width"], "observed", row["observed_gap"], "bias", row["upward_bias"],
              "backtracking", row["backtracking"], "validation", row["meets_validation_rule"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--v62-paths", type=Path, default=Path("outputs/fraymus_v62_paths.jsonl"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--paths-only", action="store_true", help="Save new trajectories for later analysis")
    mode.add_argument("--analyze-existing", action="store_true", help="Use validation trajectories in the output folder")
    args = parser.parse_args()
    if not args.paths_only and not args.v62_paths.is_file():
        parser.error(f"The training archive is missing: {args.v62_paths}")
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "fraymus_v63_paths.jsonl"
    if not args.analyze_existing:
        run_paths(path, args.workers)
    if not args.paths_only:
        analyze_archive(args.v62_paths, path, args.output)


if __name__ == "__main__":
    main()
