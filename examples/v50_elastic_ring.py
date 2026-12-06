"""v50: test whether constrained ring strain selects sizes in a reservoir."""

import json
from math import floor, log
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import (
    CENTERS, GEOMETRIES, HOPPING, RADIUS, REQUIRED_RATIO, SITE_COST, TEMPERATURE,
    WIDTHS, biased_reservoirs, energy_check, relative_to_neighbors,
)
from fraymus.reservoir_rates import (
    Link, Reservoir, canonical, collective_insertion_link, grand_size_weights,
    reservoir_rates, ring_spectrum, size_steady_state, thermalized_rates,
)
from fraymus.ring_dynamics import ring_hamiltonian
from fraymus.ring_elasticity import chemical_potential_intervals, elastic_energy


SIZE_RANGE = (32, 420)
STIFFNESSES = (0.0, HOPPING, 2 * HOPPING)
WINDING = 1
GOLDEN_LABEL = GEOMETRIES[0][0]
FOLLOW_UP_SETTING = (2 * HOPPING, WIDTHS[1])


def convergent_sizes(angle, start, stop):
    """Compute continued-fraction denominators for scoring the wide sweep."""
    if angle is None:
        return []
    sizes = []
    previous, current = 1, 0
    while current <= stop:
        term = floor(angle)
        previous, current = current, term * current + previous
        if start <= current <= stop:
            sizes.append(current)
        remainder = angle - term
        if not remainder:
            break
        angle = 1 / remainder
    return sizes


def wide_equilibrium(sizes, angle):
    """Evaluate every integer size at the fixed density and temperature."""
    internal_free_energy = np.array([
        -TEMPERATURE * canonical(
            np.linalg.eigvalsh(ring_hamiltonian(size, angle, -HOPPING)), TEMPERATURE,
        )[1] for size in sizes
    ])
    strain = np.array([elastic_energy(size, angle, 1.0) for size in sizes])
    records = []
    convergents = convergent_sizes(angle, int(sizes[1]), int(sizes[-2]))
    margin = TEMPERATURE * log(REQUIRED_RATIO)
    for stiffness in STIFFNESSES:
        free_energy = internal_free_energy + stiffness * strain
        bounds = chemical_potential_intervals(sizes, free_energy, margin) + SITE_COST
        interior = free_energy[1:-1]
        local_peaks = sizes[1:-1][interior + margin <= np.minimum(free_energy[:-2], free_energy[2:])]
        global_candidates = [
            {"size": int(size), "chemical_potential": [float(bound) if np.isfinite(bound) else None
                                                      for bound in bounds[slot]]}
            for slot, size in enumerate(sizes) if bounds[slot, 0] <= bounds[slot, 1]
        ]
        probability, _ = canonical(free_energy, TEMPERATURE)
        records.append({
            "stiffness": stiffness, "sizes": sizes.tolist(), "convergents": convergents,
            "elastic_energy": (stiffness * strain).tolist(), "free_energy": free_energy.tolist(),
            "probability_at_site_cost": probability.tolist(), "mode_at_site_cost": int(sizes[np.argmax(probability)]),
            "local_peaks_at_site_cost": local_peaks.tolist(),
            "convergent_peaks_at_site_cost": sorted(set(convergents).intersection(local_peaks.tolist())),
            "convergent_probability_at_site_cost": float(probability[np.isin(sizes, convergents)].sum()),
            "global_candidates": global_candidates,
        })
    return records


def measure_window(center, label, angle, rotation):
    sizes = np.arange(center - RADIUS, center + RADIUS + 1)
    spectra = [ring_spectrum(size, angle, HOPPING) for size in sizes]
    links = [collective_insertion_link(lower, upper, rotation, SITE_COST, winding=WINDING)
             for lower, upper in zip(spectra, spectra[1:])]
    equilibrium_bath = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, WIDTHS[0])
    windows, resolved = [], []
    for stiffness in STIFFNESSES:
        strain = np.array([elastic_energy(size, angle, stiffness) for size in sizes])
        shifted_spectra = [spectrum._replace(energies=spectrum.energies + energy)
                           for spectrum, energy in zip(spectra, strain)]
        shifted_links = [Link(link.energies + step, link.overlap_squared)
                         for link, step in zip(links, np.diff(strain))]
        equilibrium_edges = [reservoir_rates(link, (equilibrium_bath,)) for link in shifted_links]
        equilibrium = size_steady_state(thermalized_rates(shifted_spectra, equilibrium_edges, TEMPERATURE))
        gibbs = grand_size_weights(shifted_spectra, TEMPERATURE, SITE_COST, SITE_COST)
        equilibrium_error = float(np.max(np.abs(equilibrium.occupancy - gibbs)))
        for width in WIDTHS:
            edges = [reservoir_rates(link, biased_reservoirs(width)) for link in shifted_links]
            rates = thermalized_rates(shifted_spectra, edges, TEMPERATURE)
            result = size_steady_state(rates)
            occupancy_ratio = relative_to_neighbors(result.occupancy)
            dwell_ratio = relative_to_neighbors(result.dwell)
            windows.append({
                "center": center, "geometry": label, "stiffness": stiffness, "width": width,
                "sizes": sizes.tolist(), "elastic_energy": strain.tolist(),
                "equilibrium_max_error": equilibrium_error,
                "equilibrium_occupancy_ratio": relative_to_neighbors(equilibrium.occupancy),
                "growth": rates.growth.tolist(), "loss": rates.loss.tolist(),
                "occupancy": result.occupancy.tolist(), "dwell": result.dwell.tolist(),
                "occupancy_ratio": occupancy_ratio, "dwell_ratio": dwell_ratio,
                "passes": min(occupancy_ratio, dwell_ratio) >= REQUIRED_RATIO,
            })
            radii = ()
            if (stiffness, width) == FOLLOW_UP_SETTING:
                radii = (2, 4)
            elif label == GOLDEN_LABEL and stiffness == HOPPING:
                radii = (2,)
            for radius in radii:
                exact = energy_check(shifted_spectra, edges, equilibrium_edges, center, radius=radius)
                exact.update(geometry=label, stiffness=stiffness, width=width, radius=radius,
                             passes=min(exact["occupancy_ratio"], exact["dwell_ratio"]) >= REQUIRED_RATIO)
                resolved.append(exact)
    return windows, resolved


def score_setting(windows, *, labels=tuple(label for label, *_ in GEOMETRIES), primary=GOLDEN_LABEL, **setting):
    rows = [row for row in windows if all(row.get(key) == value for key, value in setting.items())]
    expected = {(label, center) for label in labels for center in CENTERS}
    if len(rows) != len(expected) or {(row["geometry"], row["center"]) for row in rows} != expected:
        raise ValueError("Scoring requires one window per center and geometry")
    passed_centers = {label: [row["center"] for row in rows if row["geometry"] == label and row["passes"]]
                      for label in labels}
    complete = {label for label, centers in passed_centers.items() if len(centers) == len(CENTERS)}
    return {**setting, "passed_centers": passed_centers, "passes": complete == {primary}}


def draw_results(wide, windows, resolved, output):
    labels = (GOLDEN_LABEL, GEOMETRIES[2][0])
    colors = ("#176c83", "#b84a28")
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.5), layout="constrained")
    for axis, label, color in zip(axes[0], labels, colors):
        row = wide[label][1]
        sizes, energy = np.array(row["sizes"]), np.array(row["free_energy"])
        axis.plot(sizes, energy, color=color, linewidth=1.3)
        mask = np.isin(sizes, row["convergents"])
        axis.scatter(sizes[mask], energy[mask], color=color, edgecolors="white", zorder=3,
                     label="Rotation convergents")
        axis.set(title=label, xlabel="Ring size", ylabel="Internal free energy")
        axis.legend(loc="upper left", frameon=False)
    stiffness, width = FOLLOW_UP_SETTING
    rows = [row for row in windows if row["geometry"] == GOLDEN_LABEL and row["width"] == width]
    follow_up = {row["center"]: row for row in resolved if row["geometry"] == GOLDEN_LABEL and row["radius"] == 4}
    for axis, key, name in zip(axes[1], ("occupancy_ratio", "dwell_ratio"), ("Occupancy", "Dwell")):
        for center, color in zip(CENTERS, ("#176c83", "#b84a28", "#5c4180")):
            values = [row[key] for row in rows if row["center"] == center]
            axis.plot(STIFFNESSES, values, "o-", color=color, label=str(center))
            axis.scatter(stiffness, follow_up[center][key], marker="D", facecolor="white", edgecolor=color, zorder=4,
                         label="State-by-state (9 sizes)" if center == CENTERS[0] else None)
        axis.axhline(REQUIRED_RATIO, color="0.35", linestyle="--", linewidth=1, label="5% threshold")
        axis.set(xticks=STIFFNESSES, xlabel="Spring stiffness", ylabel=f"{name} / stronger neighbor",
                 title=f"Driven {name.lower()} at bath half-width {width:g}")
    axes[1, 0].legend(frameon=False, ncols=2)
    fig.suptitle(f"v50 rotation-ring strain (top panels at stiffness {HOPPING:g})")
    fig.savefig(output / "fraymus_v50_elastic_ring.png", dpi=160)
    plt.close(fig)


def main():
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    sizes = np.arange(SIZE_RANGE[0], SIZE_RANGE[1] + 1)
    wide, windows, resolved = {}, [], []
    for label, angle, rotation, _ in GEOMETRIES:
        wide[label] = wide_equilibrium(sizes, angle)
        for center in CENTERS:
            measured, exact = measure_window(center, label, angle, rotation)
            windows.extend(measured)
            resolved.extend(exact)
    scores = [score_setting(windows, stiffness=stiffness, width=width)
              for stiffness in STIFFNESSES for width in WIDTHS]
    follow_up = [score_setting(resolved, stiffness=FOLLOW_UP_SETTING[0], width=FOLLOW_UP_SETTING[1], radius=radius)
                 for radius in (2, 4)]
    report = {"wide_equilibrium": wide, "driven_windows": windows,
              "driven_scores": scores, "energy_resolved": resolved, "energy_follow_up_scores": follow_up}
    (output / "fraymus_v50_elastic_ring.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(wide, windows, resolved, output)
    for label, records in wide.items():
        for row in records:
            candidates = [candidate["size"] for candidate in row["global_candidates"]]
            print(f"{label}, k={row['stiffness']:g}: local peaks {row['local_peaks_at_site_cost']}, "
                  f"global candidates {candidates}, mode at site cost {row['mode_at_site_cost']}")
    for row in scores:
        print(f"k={row['stiffness']:g}, width={row['width']:g}: {row['passed_centers']}; pass={row['passes']}")
    for row in follow_up:
        print(f"Energy populations, {2 * row['radius'] + 1} sizes: {row['passed_centers']}; pass={row['passes']}")
    for row in resolved:
        print(f"Energy populations, {row['geometry']}, N={row['center']}, {2 * row['radius'] + 1} sizes, "
              f"k={row['stiffness']:g}, width={row['width']:g}: "
              f"occupancy ratio={row['occupancy_ratio']:.5f}, dwell ratio={row['dwell_ratio']:.5f}")
    print("Maximum size equilibrium error:", max(row["equilibrium_max_error"] for row in windows))
    print("Maximum state-resolved equilibrium error:", max(row["equilibrium_error"] for row in resolved))


if __name__ == "__main__":
    main()
