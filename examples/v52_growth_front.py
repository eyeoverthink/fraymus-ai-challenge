"""v52: test autonomous repulsive deposition with mobile, unanchored sites."""

import json
from math import log
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import (
    ALTERNATE, CENTERS, GOLDEN, HOPPING, RADIUS, REQUIRED_RATIO, SITE_COST, TEMPERATURE, WIDTHS,
)
from examples.v50_elastic_ring import SIZE_RANGE, WINDING, convergent_sizes, score_setting
from examples.v51_relaxed_ring import STIFFNESS, free_spectrum, measure_prepared
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.reservoir_rates import Link, Spectrum, canonical, collective_insertion_link
from fraymus.ring_dynamics import ring_matrix


RADIAL_STEPS = (1 / 16, 1 / 4, 1.0)
RELAXATION_TIMES = (0.01, 0.1, 1.0)
PRIMARY = "Autonomous front"
UNIFORM = "Uniform hopping"
GOLDEN_CONTROL = "Golden deposition"
ALTERNATE_CONTROL = "Alternate rotation"
LABELS = (PRIMARY, UNIFORM, GOLDEN_CONTROL, ALTERNATE_CONTROL)
SCORE_LABELS = (PRIMARY, UNIFORM, ALTERNATE_CONTROL)


def _mobile_matrix(geometry, bond_law=None):
    if bond_law is not None:
        return ring_matrix(-bond_law(geometry.gaps, HOPPING))
    inverse = 1 / geometry.gaps
    return ring_matrix(-HOPPING * (inverse / inverse.mean()))


def _uniform(label, time):
    return label == UNIFORM or time is None


def _sector_energy(geometry, label):
    return 0.0 if label == UNIFORM else geometry.energy


def wide_equilibrium(history, sizes, label, time):
    energies = []
    for size in sizes:
        geometry = history[size - 1]
        spectrum = (-2 * HOPPING * np.cos(2 * np.pi * np.arange(size) / size) if _uniform(label, time)
                    else np.linalg.eigvalsh(_mobile_matrix(geometry)))
        energies.append(_sector_energy(geometry, label) - TEMPERATURE * canonical(spectrum, TEMPERATURE)[1])
    free_energy = np.array(energies)
    probabilities, _ = canonical(free_energy, TEMPERATURE)
    advantage = (np.minimum(free_energy[:-2], free_energy[2:]) - free_energy[1:-1]) / TEMPERATURE
    peaks = sizes[1:-1][advantage >= log(REQUIRED_RATIO)].tolist()
    fibonacci = convergent_sizes(GOLDEN, int(sizes[1]), int(sizes[-2]))
    return {"geometry": label, "sizes": sizes.tolist(), "free_energy": energies,
            "occupancy": probabilities.tolist(), "local_peaks": peaks,
            "fibonacci_peaks": sorted(set(fibonacci).intersection(peaks))}


def prepared_links(history, sizes, *, uniform=False, elastic=True, bond_law=None):
    rings = [history[size - 1] for size in sizes]
    spectra = [free_spectrum(size) if uniform else Spectrum(*np.linalg.eigh(_mobile_matrix(ring, bond_law)))
               for size, ring in zip(sizes, rings)]
    links = [collective_insertion_link(lower, upper, None, SITE_COST, winding=WINDING,
                                       coordinates=source.coordinates, position=target.insertion)
             for lower, upper, source, target in zip(spectra, spectra[1:], rings, rings[1:])]
    energy = np.array([ring.energy if elastic else 0 for ring in rings])
    return ([spectrum._replace(energies=spectrum.energies + shift) for spectrum, shift in zip(spectra, energy)],
            [Link(link.energies + step, link.overlap_squared) for link, step in zip(links, np.diff(energy))])


def measure(history, center, label, time, *, follow_up_width=None):
    radius = RADIUS if follow_up_width is None else 4
    sizes = np.arange(center - radius, center + radius + 1)
    spectra, links = prepared_links(history, sizes, uniform=_uniform(label, time), elastic=label != UNIFORM)
    return measure_prepared(spectra, links, sizes, center, label, {}, follow_up_width=follow_up_width)


def score(windows, **settings):
    controls = [row for row in windows if row["geometry"] in SCORE_LABELS]
    result = score_setting(controls, labels=SCORE_LABELS, primary=PRIMARY, **settings)
    result["golden_deposition_passed_centers"] = [row["center"] for row in windows
                                                 if row["geometry"] == GOLDEN_CONTROL and row["passes"]
                                                 and all(row.get(key) == val for key, val in settings.items())]
    return result


def describe_front(advance, phases, refined):
    increments = np.remainder(np.diff(phases)[-100:], 1)
    folded = 360 * np.minimum(increments, 1 - increments)
    difference = np.remainder(phases - refined + 0.5, 1) - 0.5
    return {"radial_step": advance, "phases": phases.tolist(), "refined_phases": refined.tolist(),
            "median_degrees": float(np.median(folded)), "min_degrees": float(folded.min()),
            "max_degrees": float(folded.max()), "grid_difference_turns": float(np.max(np.abs(difference)))}


def draw_results(fronts, wide, resolved, output):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), layout="constrained")
    for row, color in zip(fronts, ("#176c83", "#b84a28", "#5c4180")):
        advance = row["radial_step"]
        increments = np.remainder(np.diff(row["phases"]), 1)
        angles = 360 * np.minimum(increments, 1 - increments)
        axes[0].plot(np.arange(2, len(angles) + 2), angles, color=color, lw=1, label=f"G = {advance:g}")
        records = [row for row in wide if row["geometry"] == PRIMARY and row["radial_step"] == advance
                   and row["grid"] == 512 and row["time"] is not None]
        fibonacci = [len(row["fibonacci_peaks"]) for row in records]
        axes[1].plot(RELAXATION_TIMES, fibonacci, "o-", color=color)
        axes[1].plot(RELAXATION_TIMES, [len(row["local_peaks"]) - count for row, count in zip(records, fibonacci)],
                     "x:", color=color)
        for width, linestyle in zip(WIDTHS, (":", "-")):
            worst = []
            for time in RELAXATION_TIMES:
                rows = [row for row in resolved if row["geometry"] == PRIMARY and row["radial_step"] == advance
                        and row["grid"] == 512 and row["time"] == time and row["width"] == width and row["radius"] == 2]
                worst.append(min(min(row["occupancy_ratio"], row["dwell_ratio"]) for row in rows))
            axes[2].plot(RELAXATION_TIMES, worst, "o", linestyle=linestyle, color=color)
    axes[0].axhline(360 * GOLDEN, color="0.45", linestyle="--", label="Golden angle")
    axes[0].set(title="Angle generated by the front", xlabel="Deposit number", ylabel="Folded divergence (degrees)")
    axes[0].legend(frameon=False, loc="best")
    axes[1].set(title="Equilibrium peaks, sizes 32–420", ylabel="Qualifying sizes")
    axes[1].plot([], [], "o-", color="0.3", label="Fibonacci")
    axes[1].plot([], [], "x:", color="0.3", label="Off-target")
    axes[1].legend(frameon=False)
    axes[2].axhline(REQUIRED_RATIO, color="0.45", linestyle="--", label="5% threshold")
    axes[2].set(title="Driven selection, state by state", ylabel="Lowest occupancy or dwell ratio")
    for width, linestyle in zip(WIDTHS, (":", "-")):
        axes[2].plot([], [], marker="o", linestyle=linestyle, color="0.3", label=f"Half-width {width:g}")
    axes[2].legend(frameon=False)
    for axis in axes[1:]:
        axis.set(xscale="log", xlabel="Free relaxation time per birth", xticks=RELAXATION_TIMES,
                 xticklabels=[f"{time:g}" for time in RELAXATION_TIMES])
    fig.suptitle("v52 — a repulsive growth front with no site anchors")
    fig.savefig(output / "fraymus_v52_growth_front.png", dpi=160)
    plt.close(fig)


def main():
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    sizes = np.arange(SIZE_RANGE[0], SIZE_RANGE[1] + 1)
    fronts, wide, windows, resolved = [], [], [], []
    thermal_scores, state_scores = [], []
    prescribed = {}
    for advance in RADIAL_STEPS:
        phases = deposition_history(SIZE_RANGE[1], advance)
        refined = deposition_history(SIZE_RANGE[1], advance, grid_size=1024)
        front = describe_front(advance, phases, refined)
        fronts.append(front)
        grids = ((512, phases),) if front["grid_difference_turns"] <= 1e-7 else ((512, phases), (1024, refined))
        for grid, deposits in grids:
            times = (*RELAXATION_TIMES, None) if advance == RADIAL_STEPS[1] else RELAXATION_TIMES
            for time in times:
                params = {"radial_step": advance, "time": time, "grid": grid}
                print(f"Preparing G={advance:g}, time={time}, grid={grid}", flush=True)
                autonomous = grow_rings(deposits, time, STIFFNESS)
                histories = {PRIMARY: autonomous, UNIFORM: autonomous}
                for label, angle in ((GOLDEN_CONTROL, GOLDEN), (ALTERNATE_CONTROL, ALTERNATE)):
                    if (time, label) not in prescribed:
                        history = grow_rings(np.remainder(np.arange(sizes[-1]) * angle, 1), time, STIFFNESS)
                        observations = [measure(history, center, label, time) for center in CENTERS]
                        prescribed[time, label] = history, wide_equilibrium(history, sizes, label, time), observations
                    histories[label] = prescribed[time, label][0]
                for label in LABELS:
                    if (time, label) in prescribed:
                        _, spectrum, observations = prescribed[time, label]
                    else:
                        spectrum = wide_equilibrium(autonomous, sizes, label, time)
                        observations = [measure(autonomous, center, label, time) for center in CENTERS]
                    wide.append({**spectrum, **params})
                    for measured, state in observations:
                        windows.extend({**row, **params} for row in measured)
                        resolved.extend({**row, **params} for row in state)
                for width in WIDTHS:
                    thermal_scores.append(score(windows, width=width, **params))
                    state = score(resolved, width=width, radius=2, **params)
                    state_scores.append(state)
                    if state["passed_centers"][PRIMARY]:
                        for label, history in histories.items():
                            resolved.extend({**measure(history, center, label, time, follow_up_width=width), **params}
                                            for center in CENTERS)
                        state_scores.append(score(resolved, width=width, radius=4, **params))
    report = {"fronts": fronts, "wide_equilibrium": wide, "driven_windows": windows, "energy_resolved": resolved,
              "thermal_scores": thermal_scores, "state_scores": state_scores}
    (output / "fraymus_v52_growth_front.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(fronts, wide, resolved, output)
    for row in fronts:
        print(f"G={row['radial_step']:g}: late angle {row['median_degrees']:.6f} degrees, "
              f"range {row['min_degrees']:.6f} to {row['max_degrees']:.6f}, "
              f"maximum angular grid difference={row['grid_difference_turns']:.3g} turns")
    for row in wide:
        print(f"{row['geometry']}, G={row['radial_step']:g}, time={row['time']}, grid={row['grid']}: "
              f"equilibrium peaks {row['local_peaks']}")
    for name, rows in (("Thermalized", thermal_scores), ("State by state", state_scores)):
        print(f"{name}: {sum(row['passes'] for row in rows)}/{len(rows)} complete settings pass")
        for row in rows:
            print(row)
    print("Maximum size equilibrium error:", max(row["equilibrium_error"] for row in windows))
    print("Maximum state-resolved equilibrium error:", max(row["equilibrium_error"] for row in resolved))


if __name__ == "__main__":
    main()
