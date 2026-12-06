"""v53: measure memory and bath rates on rings that carry their coordinates."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import ALTERNATE, CENTERS, GOLDEN, SITE_COST, TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v50_elastic_ring import WINDING
from examples.v51_relaxed_ring import STIFFNESS, free_spectrum
from examples.v52_growth_front import ALTERNATE_CONTROL, GOLDEN_CONTROL, PRIMARY, UNIFORM, _mobile_matrix, prepared_links
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import birth, gap_memory, initialize_ring, loss, sample_jump
from fraymus.reservoir_rates import Link, Spectrum, canonical, collective_insertion_link, reservoir_rates, thermalized_rates


ADVANCES = (1 / 16, 1.0)
TIME = 0.01
GRID = np.arange(512) / 512
WALK_COUNT, WALK_STEPS = 16, 16
WALK_SEED = 5301
WALK_CENTER, WALK_RADIUS = 377, 4
GEOMETRIES = ((PRIMARY, None), (UNIFORM, None), (GOLDEN_CONTROL, GOLDEN), (ALTERNATE_CONTROL, ALTERNATE))


def _spectrum(state, uniform, bond_law=None):
    return (free_spectrum(len(state.birth_ranks)) if uniform
            else Spectrum(*np.linalg.eigh(_mobile_matrix(state.ring, bond_law))))


def candidate_link(lower, upper, low_spectrum, high_spectrum, slot, uniform, *, lower_levels=None, upper_levels=None):
    """Construct either direction on the exact frozen geometries of the proposal."""
    link = collective_insertion_link(low_spectrum, high_spectrum, None, SITE_COST, winding=WINDING,
                                     coordinates=lower.ring.coordinates, position=slot,
                                     lower_levels=lower_levels, upper_levels=upper_levels)
    step = 0.0 if uniform else upper.ring.energy - lower.ring.energy
    return Link(link.energies + step, link.overlap_squared)


def live_rates(current, smaller, larger, uniform, widths):
    """Canonical exit rates from one state for each pair of reservoir widths."""
    spectrum = _spectrum(current, uniform)
    population, _ = canonical(spectrum.energies, TEMPERATURE)
    downward = (candidate_link(smaller, current, _spectrum(smaller, uniform), spectrum,
                               smaller.ring.insertion, uniform) if smaller is not None else None)
    upward = (candidate_link(current, larger, spectrum, _spectrum(larger, uniform),
                             larger.ring.insertion, uniform) if larger is not None else None)
    result = {}
    for width in widths:
        baths = biased_reservoirs(width)
        down = population @ reservoir_rates(downward, baths).loss.sum(axis=0) if downward is not None else 0.0
        up = population @ reservoir_rates(upward, baths).growth.sum(axis=1) if upward is not None else 0.0
        result[width] = float(up), float(down)
    return result


def frozen_rates(history, sizes, uniform, *, bond_law=None):
    spectra, links = prepared_links(history, sizes, uniform=uniform, elastic=not uniform, bond_law=bond_law)
    rows = {}
    for width in WIDTHS:
        edges = [reservoir_rates(link, biased_reservoirs(width)) for link in links]
        rates = thermalized_rates(spectra, edges, TEMPERATURE)
        rows[width] = dict(zip(sizes.tolist(), zip(np.r_[rates.growth, 0.0].tolist(),
                                                 np.r_[0.0, rates.loss].tolist())))
    return rows


def paired_cycles(initial, add_site):
    """Yield the marked return states for both orders, carrying every surviving coordinate."""
    for order in ("growth first", "loss first"):
        state = initial
        for cycles in range(1, 5):
            if order == "growth first":
                state = loss(add_site(state), TIME, STIFFNESS)
            else:
                state = add_site(loss(state, TIME, STIFFNESS))
            if cycles in (1, 4):
                yield order, cycles, state


def loop_protocol(history, phases, geometry, angle, advance):
    uniform = geometry == UNIFORM
    rows = []
    for center in CENTERS:
        sizes = range(center - 1, center + 2)
        reference = frozen_rates(history, np.arange(center - 2, center + 3), uniform)
        for running in (False, True):
            def add_site(state):
                return birth(state, phases, angle, advance, TIME, STIFFNESS, GRID, running=running)

            audit = {}
            for size in sizes:
                initial = initialize_ring(history, phases, size)
                for order, cycles, state in paired_cycles(initial, add_site):
                    smaller, larger = loss(state, TIME, STIFFNESS), add_site(state)
                    rate = live_rates(state, smaller, larger, uniform, WIDTHS)
                    memory = gap_memory(initial, state)
                    energy = float(state.ring.energy - initial.ring.energy)
                    audit.setdefault((order, cycles), []).append((memory, energy, rate))
            for (order, cycles), observations in audit.items():
                for width in WIDTHS:
                    rates = [record[2][width] for record in observations]
                    dwell = [1 / sum(pair) for pair in rates]
                    baseline = [1 / sum(reference[width][size]) for size in sizes]
                    rows.append({
                        "geometry": geometry, "radial_step": advance, "center": center, "width": width,
                        "running_front": running, "order": order, "cycles": cycles, "sizes": list(sizes),
                        "gap_rms": [obs[0] for obs in observations], "energy_change": [obs[1] for obs in observations],
                        "rate_pairs": rates, "dwell": dwell, "frozen_dwell": baseline,
                        "dwell_ratio": dwell[1] / max(dwell[0], dwell[2]),
                        "frozen_dwell_ratio": baseline[1] / max(baseline[0], baseline[2]),
                    })
    return rows


def trajectory(initial, phases, frozen, width, draws, *, carry):
    state = initial
    size = len(state.birth_ranks)
    first, last = min(frozen), max(frozen)
    visited, waits = [], []
    for clock_draw, direction_draw in draws:
        if carry:
            smaller = loss(state, TIME, STIFFNESS) if size > first else None
            larger = (birth(state, phases, None, ADVANCES[0], TIME, STIFFNESS, GRID, running=True)
                      if size < last else None)
            growth, loss_rate = live_rates(state, smaller, larger, False, (width,))[width]
        else:
            growth, loss_rate = frozen[size]
        elapsed, step = sample_jump(growth, loss_rate, clock_draw, direction_draw)
        visited.append(size)
        waits.append(float(elapsed))
        size += step
        if carry:
            state = larger if step == 1 else smaller
    total = sum(waits)
    return {"sizes": visited, "waits": waits, "final_size": size,
            "time_share_at_center": sum(wait for n, wait in zip(visited, waits) if n == WALK_CENTER) / total}


def walk_protocol(history, phases):
    sizes = np.arange(WALK_CENTER - WALK_RADIUS, WALK_CENTER + WALK_RADIUS + 1)
    initial = initialize_ring(history, phases, WALK_CENTER)
    frozen = frozen_rates(history, sizes, False)
    draws = np.random.default_rng(WALK_SEED).random((WALK_COUNT, WALK_STEPS, 2))
    report = []
    for width in WIDTHS:
        pairs = []
        for stream in draws:
            reference = trajectory(initial, phases, frozen[width], width, stream, carry=False)
            live = trajectory(initial, phases, frozen[width], width, stream, carry=True)
            pairs.append({"frozen": reference, "live": live})
        differences = np.array([pair["live"]["time_share_at_center"] - pair["frozen"]["time_share_at_center"]
                                for pair in pairs])
        report.append({"width": width, "pairs": pairs, "paired_mean_share_change": float(differences.mean()),
                       "paired_median_share_change": float(np.median(differences))})
        print(f"Bath walks at width {width:g} complete.", flush=True)
    return report


def draw_results(loops, walks, output):
    rows = [row for row in loops if row["geometry"] == PRIMARY and row["radial_step"] == ADVANCES[0]
            and row["running_front"] and row["width"] == WIDTHS[1]]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), layout="constrained")
    axis = axes[0]
    ticks = np.arange(len(CENTERS))
    reference = [next(row["frozen_dwell_ratio"] for row in rows if row["center"] == center) for center in CENTERS]
    axis.plot(ticks, reference, "o--", color="0.45", label="Frozen v52")
    for order, marker, color in (("growth first", "s", "#176c83"), ("loss first", "^", "#b84a28")):
        values = [next(row["dwell_ratio"] for row in rows if row["center"] == center and row["cycles"] == 4
                       and row["order"] == order) for center in CENTERS]
        axis.plot(ticks, values, marker=marker, color=color, label=order.capitalize())
    axis.axhline(1.05, color="0.6", lw=1, linestyle=":", label="5% threshold")
    axis.set(title="Conditional dwell after four return cycles", xlabel="Target size", ylabel="Dwell / longer neighbor",
             xticks=ticks, xticklabels=CENTERS)
    axis.legend(frameon=False)
    axis = axes[1]
    for index, result in enumerate(walks):
        label = f"Half-width {result['width']:g}"
        differences = [pair["live"]["time_share_at_center"] - pair["frozen"]["time_share_at_center"]
                       for pair in result["pairs"]]
        axis.scatter(np.full(len(differences), index), differences, alpha=0.65, label=label)
        axis.plot(index, np.mean(differences), "D", color="0.18")
    axis.axhline(0, color="0.5", lw=1, linestyle="--")
    axis.set(title="Paired bath walks from 377", ylabel="Live minus frozen time share at 377",
             xticks=range(len(walks)), xticklabels=[f"{row['width']:g}" for row in walks], xlabel="Bath half-width")
    fig.suptitle("v53 — carrying geometry through resize events")
    fig.savefig(output / "fraymus_v53_live_geometry.png", dpi=160)
    plt.close(fig)


def main():
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    max_size = max(max(CENTERS) + 2, WALK_CENTER + WALK_RADIUS)
    loops, walks = [], []
    for advance in ADVANCES:
        autonomous = deposition_history(max_size, advance)
        for geometry, angle in GEOMETRIES:
            print(f"Measuring {geometry} at G={advance:g}.", flush=True)
            phases = autonomous if angle is None else np.remainder(np.arange(max_size) * angle, 1)
            history = grow_rings(phases, TIME, STIFFNESS)
            loops.extend(loop_protocol(history, phases, geometry, angle, advance))
            if advance == ADVANCES[0] and geometry == PRIMARY:
                walks = walk_protocol(history, phases)
    report = {"loops": loops, "walks": walks, "walk_seed": WALK_SEED, "wait_rule": "canonical, frozen between jumps"}
    (output / "fraymus_v53_live_geometry.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(loops, walks, output)
    for row in loops:
        if (row["geometry"] == PRIMARY and row["radial_step"] == ADVANCES[0] and row["center"] == WALK_CENTER
                and row["width"] == WIDTHS[1]):
            print(f"N={row['center']}, {row['order']}, {row['cycles']} cycles, running={row['running_front']}: "
                  f"dwell {row['dwell_ratio']:.5f} vs frozen {row['frozen_dwell_ratio']:.5f}, "
                  f"center gap RMS {row['gap_rms'][1]:.5f}")
    for row in walks:
        print(f"Walk width {row['width']:g}: paired mean change in 377 time share {row['paired_mean_share_change']:.6f}")


if __name__ == "__main__":
    main()
