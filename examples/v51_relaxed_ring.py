"""v51: release the fixed rotation geometry using finite site anchors."""

import json
from math import log
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import (
    CENTERS, GEOMETRIES, HOPPING, RADIUS, REQUIRED_RATIO, SITE_COST, TEMPERATURE,
    WIDTHS, biased_reservoirs, energy_check, relative_to_neighbors,
)
from examples.v50_elastic_ring import (
    FOLLOW_UP_SETTING, GOLDEN_LABEL, SIZE_RANGE, WINDING, convergent_sizes, score_setting,
)
from fraymus.reservoir_rates import (
    Link, Reservoir, Spectrum, canonical, collective_insertion_link, grand_size_weights,
    reservoir_rates, size_steady_state, thermalized_rates,
)
from fraymus.ring_dynamics import ring_hamiltonian, ring_matrix
from fraymus.ring_elasticity import relax_ring


STIFFNESS = FOLLOW_UP_SETTING[0]
ANCHOR_RATIOS = (0.0, 0.01, 0.1, 1.0, 10.0, 100.0, None)


def anchor_text(ratio):
    return "Rigid" if ratio is None else f"{ratio:g}"


def ring_at_anchor(size, angle, ratio):
    """Return the minimized geometry and the corresponding internal Hamiltonian."""
    geometry = relax_ring(size, angle, STIFFNESS, None if ratio is None else ratio * STIFFNESS)
    if ratio in (None, 0) or angle is None:
        matrix = ring_hamiltonian(size, angle if ratio != 0 else None, -HOPPING)
    else:
        inverse = 1 / geometry.gaps
        matrix = ring_matrix(-HOPPING * (inverse / inverse.mean()))
    return geometry, matrix


def free_spectrum(size):
    """Use Bloch waves to fix the eigenbasis of the released uniform ring."""
    wave_numbers = 2 * np.pi * np.arange(size) / size
    vectors = np.exp(1j * np.outer(np.arange(size), wave_numbers)) / np.sqrt(size)
    return Spectrum(-2 * HOPPING * np.cos(wave_numbers), vectors)


def equilibrium_over_sizes(sizes, angle, ratio):
    energies = []
    rms_strain = []
    for size in sizes:
        geometry, matrix = ring_at_anchor(size, angle, ratio)
        energies.append(geometry.energy - TEMPERATURE * canonical(np.linalg.eigvalsh(matrix), TEMPERATURE)[1])
        rms_strain.append(float(np.sqrt(np.mean((size * geometry.gaps - 1)**2))))
    free_energy = np.array(energies)
    probability, _ = canonical(free_energy, TEMPERATURE)
    advantage = (np.minimum(free_energy[:-2], free_energy[2:]) - free_energy[1:-1]) / TEMPERATURE
    return {
        "anchor_ratio": ratio, "sizes": sizes.tolist(), "free_energy": energies,
        "probability_at_site_cost": probability.tolist(), "rms_strain": rms_strain,
        "convergents": convergent_sizes(angle, int(sizes[1]), int(sizes[-2])),
        "local_peaks": sizes[1:-1][advantage >= log(REQUIRED_RATIO)].tolist(),
    }


def window_links(sizes, angle, rotation, ratio):
    spectra, phase_coordinates, elastic = [], [], []
    for size in sizes:
        geometry, matrix = ring_at_anchor(size, angle, ratio)
        spectra.append(free_spectrum(size) if ratio == 0 else Spectrum(*np.linalg.eigh(matrix)))
        elastic.append(geometry.energy)
        if ratio is None:
            phase_coordinates.append(None)
        elif angle is None:
            bath_geometry = relax_ring(size, rotation, STIFFNESS, ratio * STIFFNESS)
            phase_coordinates.append(bath_geometry.coordinates)
        else:
            phase_coordinates.append(geometry.coordinates)
    links = [collective_insertion_link(lower, upper, rotation, SITE_COST, winding=WINDING, coordinates=phase)
             for lower, upper, phase in zip(spectra, spectra[1:], phase_coordinates)]
    shifted_links = [Link(link.energies + step, link.overlap_squared)
                     for link, step in zip(links, np.diff(elastic))]
    shifted_spectra = [spectrum._replace(energies=spectrum.energies + energy)
                       for spectrum, energy in zip(spectra, elastic)]
    return shifted_spectra, shifted_links


def resolved_record(spectra, driven, equilibrium, center, label, parameters, width, radius):
    row = energy_check(spectra, driven, equilibrium, center, radius=radius)
    row.update(parameters, geometry=label, width=width, radius=radius,
               passes=min(row["occupancy_ratio"], row["dwell_ratio"]) >= REQUIRED_RATIO)
    return row


def measure_window(center, label, angle, rotation, ratio, *, follow_up_width=None):
    radius = RADIUS if follow_up_width is None else 4
    sizes = np.arange(center - radius, center + radius + 1)
    spectra, links = window_links(sizes, angle, rotation, ratio)
    return measure_prepared(spectra, links, sizes, center, label, {"anchor_ratio": ratio},
                            follow_up_width=follow_up_width)


def measure_prepared(spectra, links, sizes, center, label, parameters, *, follow_up_width=None):
    """Use the same bath protocol for any prepared sequence of size sectors."""
    single = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, WIDTHS[0])
    equilibrium_edges = [reservoir_rates(link, (single,)) for link in links]
    if follow_up_width is not None:
        driven = [reservoir_rates(link, biased_reservoirs(follow_up_width)) for link in links]
        return resolved_record(spectra, driven, equilibrium_edges, center, label, parameters,
                               follow_up_width, len(sizes) // 2)

    equilibrium = size_steady_state(thermalized_rates(spectra, equilibrium_edges, TEMPERATURE)).occupancy
    direct = grand_size_weights(spectra, TEMPERATURE, SITE_COST, SITE_COST)
    equilibrium_error = float(np.max(np.abs(equilibrium - direct)))
    measured, resolved = [], []
    for width in WIDTHS:
        driven = [reservoir_rates(link, biased_reservoirs(width)) for link in links]
        rates = thermalized_rates(spectra, driven, TEMPERATURE)
        result = size_steady_state(rates)
        occupancy_ratio = relative_to_neighbors(result.occupancy)
        dwell_ratio = relative_to_neighbors(result.dwell)
        measured.append({
            **parameters, "center": center, "geometry": label, "width": width,
            "sizes": sizes.tolist(), "occupancy": result.occupancy.tolist(), "dwell": result.dwell.tolist(),
            "growth": rates.growth.tolist(), "loss": rates.loss.tolist(),
            "occupancy_ratio": occupancy_ratio, "dwell_ratio": dwell_ratio,
            "equilibrium_ratio": relative_to_neighbors(equilibrium), "equilibrium_error": equilibrium_error,
            "passes": min(occupancy_ratio, dwell_ratio) >= REQUIRED_RATIO,
        })
        resolved.append(resolved_record(spectra, driven, equilibrium_edges, center, label, parameters, width, 2))
    return measured, resolved


def draw_results(wide, windows, resolved, output):
    width = FOLLOW_UP_SETTING[1]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), layout="constrained")
    for axis, title in zip(axes, ("Equilibrium occupancy", "Driven occupancy", "Driven dwell")):
        axis.set(title=title, xlabel="Anchor / spring stiffness", xticks=range(len(ANCHOR_RATIOS)),
                 xticklabels=[anchor_text(ratio) for ratio in ANCHOR_RATIOS], ylabel="Ratio to stronger neighbor")
        axis.axhline(REQUIRED_RATIO, color="0.38", linestyle="--", linewidth=1)
    for center, color in zip(CENTERS, ("#176c83", "#b84a28", "#5c4180")):
        equilibrium = []
        for row in wide[GOLDEN_LABEL]:
            middle = row["sizes"].index(center)
            equilibrium.append(relative_to_neighbors(row["probability_at_site_cost"][middle - 1:middle + 2]))
        axes[0].plot(equilibrium, "o-", color=color, label=str(center))
        size_rows = [row for row in windows if row["geometry"] == GOLDEN_LABEL and row["center"] == center
                     and row["width"] == width]
        state_rows = [row for row in resolved if row["geometry"] == GOLDEN_LABEL and row["center"] == center
                      and row["width"] == width and row["radius"] == 2]
        for axis, key in zip(axes[1:], ("occupancy_ratio", "dwell_ratio")):
            axis.plot([row[key] for row in state_rows], "o-", color=color)
            axis.plot([row[key] for row in size_rows], ":", color=color)
    axes[0].legend(title="Ring size", frameon=False)
    axes[1].plot([], [], "o-", color="0.3", label="State by state")
    axes[1].plot([], [], ":", color="0.3", label="Thermalized")
    axes[1].legend(frameon=False)
    fig.suptitle(f"v51 — releasing the rotation geometry (driven bath half-width {width:g})")
    fig.savefig(output / "fraymus_v51_relaxed_ring.png", dpi=160)
    plt.close(fig)


def main():
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    sizes = np.arange(SIZE_RANGE[0], SIZE_RANGE[1] + 1)
    wide = {label: [] for label, *_ in GEOMETRIES}
    windows, resolved, expanded = [], [], []
    for ratio in ANCHOR_RATIOS:
        print(f"Measuring anchor/spring {anchor_text(ratio)}", flush=True)
        for label, angle, rotation, _ in GEOMETRIES:
            wide[label].append(equilibrium_over_sizes(sizes, angle, ratio))
            for center in CENTERS:
                measured, exact = measure_window(center, label, angle, rotation, ratio)
                windows.extend(measured)
                resolved.extend(exact)
    scores = [score_setting(windows, anchor_ratio=ratio, width=width)
              for ratio in ANCHOR_RATIOS for width in WIDTHS]
    state_scores = [score_setting(resolved, anchor_ratio=ratio, width=width, radius=2)
                    for ratio in ANCHOR_RATIOS for width in WIDTHS]
    expanded_scores = []
    for score in state_scores:
        if not score["passes"]:
            continue
        ratio, width = score["anchor_ratio"], score["width"]
        expanded.extend(measure_window(center, label, angle, rotation, ratio, follow_up_width=width)
                        for label, angle, rotation, _ in GEOMETRIES for center in CENTERS)
        expanded_scores.append(score_setting(expanded, anchor_ratio=ratio, width=width, radius=4))
    report = {"wide_equilibrium": wide, "driven_windows": windows, "driven_scores": scores,
              "energy_resolved": resolved + expanded, "energy_scores": state_scores + expanded_scores}
    (output / "fraymus_v51_relaxed_ring.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(wide, windows, resolved, output)
    for label, rows in wide.items():
        for row in rows:
            print(f"{label}, anchor/spring {anchor_text(row['anchor_ratio'])}: equilibrium peaks {row['local_peaks']}")
    for method, settings in (("Thermalized", scores), ("State by state", state_scores + expanded_scores)):
        for row in settings:
            print(f"{method}, anchor/spring {anchor_text(row['anchor_ratio'])}, width {row['width']:g}, "
                  f"{2 * row.get('radius', RADIUS) + 1} sizes: {row['passed_centers']}; pass={row['passes']}")
    print("Maximum size equilibrium error:", max(row["equilibrium_error"] for row in windows))
    print("Maximum state-resolved equilibrium error:", max(row["equilibrium_error"] for row in resolved + expanded))


if __name__ == "__main__":
    main()
