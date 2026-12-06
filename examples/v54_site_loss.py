"""v54: derive separate bath loss channels and test long, carried-geometry walks."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import HOPPING, REQUIRED_RATIO, SITE_COST, TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import (
    ADVANCES, GEOMETRIES, GRID, TIME, WALK_CENTER, WALK_COUNT, WALK_RADIUS, WALK_SEED, WALK_STEPS,
    _spectrum, candidate_link, frozen_rates,
)
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import birth, initialize_ring, loss, sample_jump
from fraymus.reservoir_rates import canonical, reservoir_rates
from fraymus.site_loss import deletion_geometries, loss_bounds, resolve_deletion, thin_jump


STEPS = 128
CONTROL_REPLICATES = 4
EXTENSION_SEED = 5401
RETRY_SEED = 5402
RUNS = ("frozen", "newest", "all-site")
SEGMENTS = ((0, 16), (0, 64), (0, STEPS), (STEPS // 2, STEPS))


def _growth(state, child, current_spectrum, child_spectrum, weights, baths, uniform):
    link = candidate_link(state, child, current_spectrum, child_spectrum, child.ring.insertion, uniform)
    return float(weights @ reservoir_rates(link, baths).growth.sum(axis=1))


def _loss(parent, state, parent_spectrum, current_spectrum, weights, baths, uniform):
    link = candidate_link(parent, state, parent_spectrum, current_spectrum, parent.ring.insertion, uniform)
    return float(weights @ reservoir_rates(link, baths).loss.sum(axis=0))


def _bounds(state, spectrum, weights, candidates, baths, uniform, bond_law=None):
    shifts = np.zeros(len(weights)) if uniform else state.ring.energy - candidates.elastic_energy
    return loss_bounds(spectrum, weights, candidates, shifts, baths, SITE_COST, HOPPING,
                       uniform=uniform, bond_law=bond_law)


def local_site_rates(history, phases, sizes, uniform):
    """Enumerate initial site-specific hazards without Monte Carlo sampling."""
    rows = []
    for size in sizes:
        current = initialize_ring(history, phases, size)
        child = initialize_ring(history, phases, size + 1)
        source = _spectrum(current, uniform)
        target = _spectrum(child, uniform)
        weights, _ = canonical(source.energies, TEMPERATURE)
        candidates = deletion_geometries(current, TIME, STIFFNESS)
        bounds = [_bounds(current, source, weights, candidates, biased_reservoirs(width), uniform) for width in WIDTHS]
        site_hazards = [[] for _ in WIDTHS]
        for slot in range(size):
            parent = resolve_deletion(current, candidates, slot)
            spectrum = _spectrum(parent, uniform)
            for i, width in enumerate(WIDTHS):
                actual = _loss(parent, current, spectrum, source, weights, biased_reservoirs(width), uniform) / size
                if not 0 <= actual <= bounds[i][slot] * (1 + 1e-11):
                    raise ValueError("Enumerated hazard exceeds its proposal bound")
                site_hazards[i].append(actual)
        newest = int(np.argmax(current.birth_ranks))
        for i, width in enumerate(WIDTHS):
            g = _growth(current, child, source, target, weights, biased_reservoirs(width), uniform)
            loss_sum = sum(site_hazards[i])
            rows.append({"size": size, "width": width, "site_rates": site_hazards[i], "bounds": bounds[i].tolist(),
                         "birth_ranks": current.birth_ranks.tolist(), "phases": current.ring.coordinates.tolist(),
                         "growth": g, "all_site_loss": loss_sum, "newest_loss": site_hazards[i][newest] * size,
                         "all_site_dwell": 1 / (g + loss_sum), "newest_dwell": 1 / (g + site_hazards[i][newest] * size)})
        print(f"Enumerated every loss site at size {size}.", flush=True)
    return rows


def trajectory(initial, phases, angle, advance, uniform, frozen, width, draws, retry_rng, *, method,
               horizon=None, observer=None, bond_law=None):
    state = initial
    baths = biased_reservoirs(width)
    size = len(state.birth_ranks)
    first, last = min(frozen), max(frozen)
    spectrum = None if method == "frozen" else _spectrum(initial, uniform, bond_law)
    visited, waits, deleted = [], [], []
    trials = 0
    clock = 0.0
    censored = False
    for first_draws in draws:
        if observer is not None:
            observer(state)
        old_size = size
        age = None
        remaining = None if horizon is None else horizon - clock
        if method == "frozen":
            elapsed, direction = sample_jump(*frozen[size], *first_draws)
        else:
            weights, _ = canonical(spectrum.energies, TEMPERATURE)
            g, child, child_spectrum = 0.0, None, None
            if size < last:
                child = birth(state, phases, angle, advance, TIME, STIFFNESS, GRID, running=True)
                child_spectrum = _spectrum(child, uniform, bond_law)
                g = _growth(state, child, spectrum, child_spectrum, weights, baths, uniform)
            if size == first:
                elapsed, direction = sample_jump(g, 0, *first_draws)
            elif method == "newest":
                parent = loss(state, TIME, STIFFNESS)
                parent_spectrum = _spectrum(parent, uniform, bond_law)
                neutral = _loss(parent, state, parent_spectrum, spectrum, weights, baths, uniform)
                elapsed, direction = sample_jump(g, neutral, *first_draws)
            else:
                candidates = deletion_geometries(state, TIME, STIFFNESS)
                bounds = _bounds(state, spectrum, weights, candidates, baths, uniform, bond_law)
                cache = {}

                def get_rate(slot):
                    if slot not in cache:
                        candidate = resolve_deletion(state, candidates, slot)
                        eigen = _spectrum(candidate, uniform, bond_law)
                        rate = _loss(candidate, state, eigen, spectrum, weights, baths, uniform) / size
                        cache[slot] = candidate, eigen, rate
                    return cache[slot][2]

                elapsed, slot, attempts = thin_jump(g, bounds, first_draws, retry_rng, get_rate, stop_after=remaining)
                trials += attempts
                direction = 0 if slot is None else 1 if slot == -1 else -1
                if direction == -1:
                    parent, parent_spectrum, _ = cache[slot]
        if remaining is not None and elapsed >= remaining:
            visited.append(old_size)
            waits.append(float(remaining))
            deleted.append(None)
            censored = True
            break
        if method != "frozen":
            if direction == 1:
                state, spectrum = child, child_spectrum
            else:
                age = int(state.tick - state.deposit_ticks[state.birth_ranks[parent.ring.insertion]])
                state, spectrum = parent, parent_spectrum
        size += direction
        clock += elapsed
        visited.append(old_size)
        waits.append(float(elapsed))
        deleted.append(age)
    result = {"sizes": visited, "waits": waits, "final_size": size, "deletion_ages": deleted, "loss_trials": trials}
    if horizon is not None:
        result["censored"] = censored
    return result


def compare_walker(job):
    label, angle, advance, initial, phases, frozen, width, replicate = job
    prefix = np.random.default_rng(WALK_SEED).random((WALK_COUNT, WALK_STEPS, 2))[replicate]
    suffix = np.random.default_rng([EXTENSION_SEED, replicate]).random((STEPS - WALK_STEPS, 2))
    draws = np.concatenate((prefix, suffix))
    retry_rng = np.random.default_rng([RETRY_SEED, replicate])
    paths = {method: trajectory(initial, phases, angle, advance, label == UNIFORM, frozen, width, draws,
                                retry_rng, method=method) for method in RUNS}
    return {"geometry": label, "radial_step": advance, "width": width, "replicate": replicate, "paths": paths}


def summarize(pairs, first, last):
    near = np.array([WALK_CENTER - 1, WALK_CENTER, WALK_CENTER + 1])
    report = {}
    for method in RUNS:
        times, counts, shares = [], [], []
        for pair in pairs:
            path = pair["paths"][method]
            sizes, waits = np.array(path["sizes"][first:last]), np.array(path["waits"][first:last])
            matches = sizes[:, None] == near
            time = waits @ matches
            times.append(time)
            counts.append(matches.sum(axis=0))
            shares.append(time / waits.sum())
        time = np.sum(times, axis=0)
        visits = np.sum(counts, axis=0)
        occupancy = np.mean(shares, axis=0)
        dwell = np.divide(time, visits, where=visits > 0, out=np.full(3, np.nan))
        occupancy_ratio = float(occupancy[1] / max(occupancy[0], occupancy[2])) if np.any(occupancy[[0, 2]] > 0) else None
        dwell_ratio = float(dwell[1] / max(dwell[0], dwell[2])) if np.all(np.isfinite(dwell)) else None
        report[method] = {"time_share": occupancy.tolist(), "visits": visits.tolist(),
                          "dwell": [float(value) if np.isfinite(value) else None for value in dwell],
                          "occupancy_ratio": occupancy_ratio, "dwell_ratio": dwell_ratio,
                          "passes": (occupancy_ratio is not None and dwell_ratio is not None
                                     and min(occupancy_ratio, dwell_ratio) >= REQUIRED_RATIO)}
    return {"first_jump": first + 1, "last_jump": last, "methods": report}


def draw_results(local, long, output):
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.2), layout="constrained")
    colors = {"frozen": "#626262", "newest": "#b84a28", "all-site": "#176c83"}
    sites, shares, *dwell_axes = axes.flat
    for width, color in zip(WIDTHS, ("#626262", "#176c83")):
        row = next(row for row in local if row["size"] == WALK_CENTER and row["width"] == width)
        values = np.array(row["site_rates"]) / row["all_site_loss"]
        sites.plot(np.arange(len(values)), values, color=color, lw=1, label=f"Width {width:g}")
    sites.set(title="Site-specific loss at 377", xlabel="Site index around ring", ylabel="Share of total loss hazard")
    sites.legend()
    primary = [row for row in long if row["geometry"] == PRIMARY and row["radial_step"] == ADVANCES[0]]
    for axis, row, linestyle in zip(dwell_axes, primary, ("--", "-")):
        for method, color in colors.items():
            segments = row["segments"]
            time = [block["methods"][method]["time_share"][1] for block in segments]
            ratios = [block["methods"][method]["dwell_ratio"] for block in segments]
            shares.plot(100 * np.array(time), marker="o", linestyle=linestyle, color=color)
            axis.plot(ratios, "o-", color=color, label=method.capitalize())
        axis.axhline(REQUIRED_RATIO, color="0.45", linestyle=":", label="5% threshold")
        axis.set(title=f"Dwell at 377, width {row['width']:g}", ylabel="Mean dwell / longer neighbor", yscale="log")
    shares.set(title="Time spent at 377", ylabel="Mean time share (%)")
    for width, linestyle in zip(WIDTHS, ("--", "-")):
        shares.plot([], [], color="0.45", linestyle=linestyle, label=f"Width {width:g}")
    shares.legend(frameon=False)
    dwell_axes[0].legend(frameon=False)
    for axis in (shares, *dwell_axes):
        axis.set(xlabel="Accepted jumps", xticks=range(len(SEGMENTS)), xticklabels=["1–16", "1–64", "1–128", "65–128"])
    fig.suptitle("v54 — site-resolved loss and longer walks")
    fig.savefig(output / "fraymus_v54_site_loss.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent bath walks")
    args = parser.parse_args()
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    sizes = np.arange(WALK_CENTER - WALK_RADIUS, WALK_CENTER + WALK_RADIUS + 1)
    specs = [(label, angle, ADVANCES[0]) for label, angle in GEOMETRIES] + [(PRIMARY, None, ADVANCES[1])]
    jobs, local = [], []
    for label, angle, advance in specs:
        phases = (deposition_history(int(sizes[-1]), advance) if angle is None
                  else np.remainder(np.arange(int(sizes[-1])) * angle, 1))
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, WALK_CENTER)
        frozen = frozen_rates(history, sizes, label == UNIFORM)
        is_primary = label == PRIMARY and advance == ADVANCES[0]
        for width in WIDTHS:
            for replicate in range(WALK_COUNT if is_primary else CONTROL_REPLICATES):
                jobs.append((label, angle, advance, initial, phases, frozen[width], width, replicate))
        if is_primary:
            local = local_site_rates(history, phases, range(WALK_CENTER - 1, WALK_CENTER + 2), False)

    pairs = []
    if args.workers == 1:
        paths = map(compare_walker, jobs)
        for row in paths:
            pairs.append(row)
            print(f"Completed {len(pairs)}/{len(jobs)} walk comparisons.", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            for row in executor.map(compare_walker, jobs):
                pairs.append(row)
                print(f"Completed {len(pairs)}/{len(jobs)} walk comparisons.", flush=True)

    long = []
    for label, _, advance in specs:
        for width in WIDTHS:
            selected = [row for row in pairs if (row["geometry"], row["radial_step"], row["width"]) == (label, advance, width)]
            long.append({"geometry": label, "radial_step": advance, "width": width, "replicates": len(selected),
                         "segments": [summarize(selected, first, last) for first, last in SEGMENTS]})
    result = {"enumerated_rates": local, "paths": pairs, "summary": long,
              "seeds": {"prefix": WALK_SEED, "extension": EXTENSION_SEED, "thinning": RETRY_SEED}}
    (output / "fraymus_v54_site_loss.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(local, long, output)
    for row in long:
        print(row)


if __name__ == "__main__":
    main()
