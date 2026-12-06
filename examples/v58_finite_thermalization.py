"""v58: carry a secular excitation state through bath-driven resizes."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import REQUIRED_RATIO, SITE_COST, TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v50_elastic_ring import WINDING
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import ADVANCES, GEOMETRIES, GRID, TIME, WALK_CENTER, WALK_COUNT, WALK_RADIUS, _spectrum
from examples.v54_site_loss import CONTROL_REPLICATES
from examples.v55_fixed_time import DWELL_LIMIT, HORIZON, summarize_paths
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import birth, initialize_ring, loss
from fraymus.reservoir_rates import canonical, collective_state_link, reservoir_rates
from fraymus.ring_dynamics import bounded_gap_hopping
from fraymus.timed_resize import bath_factor_bounds, resize_proposal_bounds


RESET_RATES = (0.0, 1 / DWELL_LIMIT)
SEED = 5801


def destination_rates(lower, upper, low_spec, high_spec, slot, source_level, baths, *, growth, uniform,
                      elastic_scale=1.0):
    mechanical = 0.0 if uniform else upper.ring.energy - lower.ring.energy
    link = collective_state_link(low_spec, high_spec, SITE_COST + elastic_scale * mechanical, source_level,
                                 growth=growth, winding=WINDING, coordinates=lower.ring.coordinates, position=slot)
    rates = reservoir_rates(link, baths)
    return rates.growth if growth else rates.loss


def resolved_walk(initial, phases, angle, advance, uniform, width, rng, *, all_sites, reset_rate,
                  reset_events=None, reset_rng=None, spectrum_for=None, window=None, horizon=None,
                  stop_at_jump=None, observe_jump=None, elastic_scale=1.0):
    """Evolve a ring, optionally stopping just after an accepted jump."""
    horizon = HORIZON if horizon is None else horizon
    if not np.isfinite(horizon) or horizon <= 0:
        raise ValueError("The observation horizon must be positive and finite")
    if not np.isfinite(elastic_scale) or elastic_scale < 0:
        raise ValueError("The elastic shift multiplier must be finite and nonnegative")
    state = initial
    if spectrum_for is None:
        def spectrum_for(ring):
            return _spectrum(ring, uniform, bounded_gap_hopping)
    spectrum = spectrum_for(state)
    thermal, _ = canonical(spectrum.energies, TEMPERATURE)
    level = int(rng.choice(len(thermal), p=thermal))
    mean_energy = float(thermal @ spectrum.energies)
    baths = biased_reservoirs(width)
    factors = bath_factor_bounds(baths)
    first, last = (WALK_CENTER - WALK_RADIUS, WALK_CENTER + WALK_RADIUS) if window is None else window
    if window is not None and not (3 <= first < last and first <= len(state.birth_ranks) <= last):
        raise ValueError("The explicit reflection window must contain the initial ring")
    clock, entered = 0.0, 0.0
    proposals, resets = 0, 0
    late_excess = 0.0
    sizes, waits = [], []
    candidates = {}
    schedule = None if reset_events is None else iter(reset_events)
    next_reset = None if schedule is None else next(schedule, np.inf)
    next_resize = None
    while clock < horizon:
        size = len(state.birth_ranks)
        upward, downward = resize_proposal_bounds(size, first, last, *factors)
        resize_bound = upward + downward
        if schedule is None:
            total_bound = resize_bound + reset_rate
            at = min(horizon, clock + rng.exponential(1 / total_bound))
        else:
            if next_resize is None:
                next_resize = clock + rng.exponential(1 / resize_bound)
            at = min(horizon, next_resize, next_reset)
        late_duration = max(0.0, at - max(clock, horizon / 2))
        late_excess += late_duration * (spectrum.energies[level] - mean_energy)
        clock = at
        if at == horizon:
            sizes.append(size)
            waits.append(float(horizon - entered))
            break

        if schedule is None:
            choice = rng.random() * total_bound
            is_reset = choice >= resize_bound
        else:
            is_reset = at == next_reset
            if is_reset:
                next_reset = next(schedule, np.inf)
            else:
                choice = rng.random() * resize_bound
                next_resize = None
        if is_reset:
            chooser = rng if schedule is None else reset_rng
            level = int(chooser.choice(len(thermal), p=thermal))
            resets += 1
            continue

        proposals += 1
        growth = choice < upward
        if growth:
            slot = -1
            bound, channel_weight = upward, 1.0
        else:
            slot = int(rng.integers(size)) if all_sites else int(np.argmax(state.birth_ranks))
            channel_weight = 1 / size if all_sites else 1.0
            bound = downward * channel_weight
        if slot not in candidates:
            target = (birth(state, phases, angle, advance, TIME, STIFFNESS, GRID, running=True) if growth
                      else loss(state, TIME, STIFFNESS, slot=slot))
            candidates[slot] = target, spectrum_for(target)
        target, target_spec = candidates[slot]
        if growth:
            rates = destination_rates(state, target, spectrum, target_spec, target.ring.insertion, level, baths,
                                      growth=True, uniform=uniform, elastic_scale=elastic_scale)
        else:
            rates = destination_rates(target, state, target_spec, spectrum, slot, level, baths,
                                      growth=False, uniform=uniform, elastic_scale=elastic_scale)
        rate_sum = float(rates.sum())
        hazard = channel_weight * rate_sum
        if not 0 <= hazard <= bound * (1 + 1e-11):
            raise ValueError("Resolved resize rate falls outside its proposal bound")
        if rng.random() * bound >= hazard:
            continue

        sizes.append(size)
        waits.append(float(at - entered))
        entered = at
        state, spectrum = target, target_spec
        candidates.clear()
        level = int(rng.choice(len(rates), p=rates / rate_sum))
        thermal, _ = canonical(spectrum.energies, TEMPERATURE)
        mean_energy = float(thermal @ spectrum.energies)
        if observe_jump is not None:
            observe_jump(state, spectrum, level, len(sizes))
        if stop_at_jump is not None and stop_at_jump(len(state.birth_ranks), clock, len(sizes)):
            sizes.append(len(state.birth_ranks))
            waits.append(0.0)
            break

    return {"sizes": sizes, "waits": waits, "final_size": sizes[-1], "censored": clock == horizon,
            "proposals": proposals, "resets": resets, "late_excess_energy": float(late_excess / (horizon / 2))}


def compare_job(job):
    label, angle, advance, initial, phases, width, replicate, frozen = job
    rows = []
    for rate in RESET_RATES:
        paths = {"frozen": frozen}
        for method in ("newest", "all-site"):
            rng = np.random.default_rng([SEED, replicate])
            paths[method] = resolved_walk(initial, phases, angle, advance, label == UNIFORM, width, rng,
                                          all_sites=method == "all-site", reset_rate=rate)
        rows.append({"geometry": label, "radial_step": advance, "width": width, "replicate": replicate,
                     "reset_rate": rate, "paths": paths})
    return rows


def draw_results(controls, experiments, output):
    groups = [controls, *experiments]
    labels = ("Canonical", "No resets", "Mean reset time 1,000")
    colors = ("#626262", "#b84a28", "#176c83")
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.8), layout="constrained")
    for j, width in enumerate(WIDTHS):
        for axis, metric, title in zip(axes[:, j], ("occupancy", "dwell"), ("Occupancy", "Restricted dwell")):
            for i, (group, color) in enumerate(zip(groups, colors)):
                primary = next(row for row in group if row["geometry"] == PRIMARY and row["radial_step"] == ADVANCES[0]
                               and row["width"] == width)
                result = primary["windows"][-1]["methods"]["all-site"]
                point, interval = result[f"{metric}_ratio"], result[f"{metric}_interval"]
                if point is not None:
                    axis.scatter(i, point, color=color, zorder=3)
                if interval is not None:
                    axis.vlines(i, *interval, color=color, linewidth=1.7)
            axis.axhline(REQUIRED_RATIO, color="0.45", linestyle="--", linewidth=1)
            axis.set(title=f"{title}, width {width:g}", ylabel="377 / stronger neighbor",
                     xticks=range(len(labels)), xticklabels=labels)
    fig.suptitle("v58 — late all-site comparison with state-carried excitations")
    fig.savefig(output / "fraymus_v58_fixed_time.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent bath walks")
    parser.add_argument("--v56-data", type=Path, default=Path("outputs/fraymus_v56_fixed_time.json"))
    args = parser.parse_args()
    archive = json.loads(args.v56_data.read_text(encoding="utf-8"))
    if (archive["horizon"], archive["dwell_limit"], archive["hopping"]) != (HORIZON, DWELL_LIMIT, "exponential gap"):
        raise ValueError("The canonical control must come from the matching v56 protocol")
    baseline = {(row["geometry"], row["radial_step"], row["width"], row["replicate"]): row["paths"]["frozen"]
                for row in archive["paths"]}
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
        primary = label == PRIMARY and advance == ADVANCES[0]
        for width in WIDTHS:
            for replicate in range(WALK_COUNT if primary else CONTROL_REPLICATES):
                jobs.append((label, angle, advance, initial, phases, width, replicate,
                             baseline[label, advance, width, replicate]))

    paths = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for index, rows in enumerate(pool.map(compare_job, jobs), 1):
            paths.extend(rows)
            print(f"Completed {index}/{len(jobs)} state-carried comparisons.", flush=True)
    experiments = [summarize_paths([row for row in paths if row["reset_rate"] == rate]) for rate in RESET_RATES]
    report = {"horizon": HORIZON, "dwell_limit": DWELL_LIMIT, "reset_rates": RESET_RATES, "seed": SEED,
              "paths": paths, "summary": experiments, "canonical_controls": archive["summary"]}
    (output / "fraymus_v58_fixed_time.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(archive["summary"], experiments, output)
    for rate, group in zip(RESET_RATES, experiments):
        for row in group:
            for method, late in row["windows"][-1]["methods"].items():
                print(rate, row["geometry"], row["radial_step"], row["width"], method, "late share at 377",
                      late["time_share"][1], "ratios", late["occupancy_ratio"], late["dwell_ratio"], "pass", late["passes"])


if __name__ == "__main__":
    main()
