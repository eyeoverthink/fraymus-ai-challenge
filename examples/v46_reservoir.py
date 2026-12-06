"""v46: derive size-transition rates from a local particle-reservoir interaction."""

import json
from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from fraymus.model import PHI
from fraymus.reservoir_rates import (
    Reservoir, canonical, energy_steady_state, grand_size_weights, insertion_link,
    reservoir_rates, ring_spectrum, size_steady_state, thermalized_rates,
)


CENTERS = (89, 233, 377)
RADIUS = 8
REQUIRED_RATIO = 1.05
GOLDEN = PHI**-2
ALTERNATE = sqrt(2) - 1
HOPPING = 0.2
SITE_COST = 2.0
TEMPERATURE = 0.25
WIDTHS = (0.18, 0.36)
MU_OFFSET = 0.28
SPECTRAL_OFFSET = 0.16
GEOMETRIES = (
    ("Golden angle", GOLDEN, GOLDEN, WIDTHS),
    ("Uniform hopping", None, GOLDEN, WIDTHS[:1]),
    ("Alternate rotation", ALTERNATE, ALTERNATE, WIDTHS[:1]),
)


def biased_reservoirs(width):
    return tuple(Reservoir(TEMPERATURE, SITE_COST + sign * MU_OFFSET,
                           SITE_COST + sign * SPECTRAL_OFFSET, width)
                 for sign in (-1, 1))


def relative_to_neighbors(values):
    center = len(values) // 2
    return float(values[center] / max(values[center - 1], values[center + 1]))


def selection_passes(driven):
    required = {(center, label, width) for center in CENTERS
                for label, _, _, widths in GEOMETRIES for width in widths}
    actual = {(row["center"], row["geometry"], row["width"]) for row in driven}
    if actual != required or len(driven) != len(required):
        return False
    golden = all(row["passes"] for row in driven if row["geometry"] == GEOMETRIES[0][0])
    controls = any(all(row["passes"] for row in driven if row["geometry"] == label)
                   for label, *_ in GEOMETRIES[1:])
    return golden and not controls


def energy_check(spectra, driven_edges, equilibrium_edges, center, *, radius=2):
    middle = len(spectra) // 2
    first, last = middle - radius, middle + radius
    subset = spectra[first:last + 1]
    probabilities = [canonical(spectrum.energies, TEMPERATURE)[0] for spectrum in subset]
    initial = np.concatenate([weight if index == radius else np.zeros_like(weight)
                              for index, weight in enumerate(probabilities)])
    exact = energy_steady_state(driven_edges[first:last], initial=initial)
    equilibrium = energy_steady_state(equilibrium_edges[first:last], initial=initial)
    grand_sizes = grand_size_weights(subset, TEMPERATURE, SITE_COST, SITE_COST)
    gibbs = np.concatenate([size_weight * energy_weights
                            for size_weight, energy_weights in zip(grand_sizes, probabilities)])
    baseline = np.zeros_like(initial)
    for component in np.unique(equilibrium.components):
        mask = equilibrium.components == component
        baseline[mask] = initial[mask].sum() * gibbs[mask] / gibbs[mask].sum()
    isolated = np.bincount(exact.components)[exact.components] == 1
    limits = np.cumsum([len(weight) for weight in probabilities])[:-1]
    return {
        "center": center, "sizes": list(range(center - radius, center + radius + 1)),
        "occupancy": exact.occupancy.tolist(), "dwell": exact.dwell.tolist(),
        "occupancy_ratio": relative_to_neighbors(exact.occupancy),
        "dwell_ratio": relative_to_neighbors(exact.dwell),
        "stationarity_error": exact.stationarity_error,
        "equilibrium_error": float(np.max(np.abs(equilibrium.populations - baseline))),
        "isolated_states": exact.isolated_states,
        "dark_states_by_size": [int(block.sum()) for block in np.split(isolated, limits)],
    }


def measure_window(center, label, angle, rotation, widths, *, link_builder=insertion_link, radius=RADIUS):
    sizes = np.arange(center - radius, center + radius + 1)
    spectra = [ring_spectrum(size, angle, HOPPING) for size in sizes]
    links = [link_builder(lower, upper, rotation, SITE_COST)
             for lower, upper in zip(spectra, spectra[1:])]
    bath = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, WIDTHS[0])
    equilibrium_edges = [reservoir_rates(link, (bath,)) for link in links]
    equilibrium = size_steady_state(thermalized_rates(spectra, equilibrium_edges, TEMPERATURE))
    baseline = grand_size_weights(spectra, TEMPERATURE, SITE_COST, SITE_COST)
    equilibrium_error = float(np.max(np.abs(equilibrium.occupancy - baseline)))
    driven, exact = [], None
    for width in widths:
        baths = biased_reservoirs(width)
        edges = [reservoir_rates(link, baths) for link in links]
        rates = thermalized_rates(spectra, edges, TEMPERATURE)
        result = size_steady_state(rates)
        occupancy_ratio = relative_to_neighbors(result.occupancy)
        dwell_ratio = relative_to_neighbors(result.dwell)
        driven.append({
            "center": center, "geometry": label, "width": width, "sizes": sizes.tolist(),
            "growth": rates.growth.tolist(), "loss": rates.loss.tolist(),
            "occupancy": result.occupancy.tolist(), "dwell": result.dwell.tolist(),
            "occupancy_ratio": occupancy_ratio, "dwell_ratio": dwell_ratio,
            "most_occupied_size": int(sizes[np.argmax(result.occupancy)]),
            "relaxation_time": result.relaxation_time,
            "endpoint_tv_after_ten_times": result.endpoint_tv_after_ten_times,
            "passes": min(occupancy_ratio, dwell_ratio) >= REQUIRED_RATIO,
        })
        if label == GEOMETRIES[0][0] and width == WIDTHS[0]:
            exact = energy_check(spectra, edges, equilibrium_edges, center)
    equilibrium_row = {
        "center": center, "geometry": label, "max_gibbs_error": equilibrium_error,
        "minimum_attachment_energy": min(float(link.energies.min()) for link in links),
        "occupancy": equilibrium.occupancy.tolist(),
    }
    return equilibrium_row, driven, exact


def draw_results(driven, path, *, title="v46: size selection with rates derived from the same insertion interaction"):
    figure, axes = plt.subplots(len(CENTERS), 2, figsize=(12.5, 9), sharex=True, layout="constrained")
    for center, panels in zip(CENTERS, axes):
        selected = [row for row in driven if row["center"] == center]
        for row, marker in zip(selected, ("o-", "--", "s-", "^-")):
            offsets = np.asarray(row["sizes"]) - center
            label = f"{row['geometry']}, width {row['width']:.2f}"
            for axis, key in zip(panels, ("occupancy", "dwell")):
                values = np.asarray(row[key])
                neighbor = max(values[RADIUS - 1], values[RADIUS + 1])
                plotted = slice(1, -1) if key == "dwell" else slice(None)
                axis.plot(offsets[plotted], values[plotted] / neighbor, marker, ms=3, label=label)
        panels[0].set_yscale("log")
        for axis, observable in zip(panels, ("Stationary weight", "Interior mean dwell")):
            axis.axvline(0, color="gray", alpha=0.6)
            axis.axhline(REQUIRED_RATIO, color="black", ls=":", label="5% criterion")
            axis.set(title=f"N = {center} · {observable}", ylabel="relative to larger neighbor of center")
            axis.grid(alpha=0.25)
    for axis in axes[-1]:
        axis.set_xlabel("sites relative to center")
    axes[0, 1].legend(fontsize=8, ncols=2)
    figure.suptitle(title)
    figure.savefig(path, dpi=150)
    plt.close(figure)


def run_protocol(link_builder=insertion_link):
    print("Criterion: both occupancy and dwell must beat both neighbors by 5%, "
          "at all golden centers and widths; controls must fail.", flush=True)
    equilibrium, driven, energy_resolved = [], [], []
    for center in CENTERS:
        for geometry in GEOMETRIES:
            reference, results, exact = measure_window(center, *geometry, link_builder=link_builder)
            equilibrium.append(reference)
            driven.extend(results)
            if exact is not None:
                energy_resolved.append(exact)
            for row in results:
                print(f"N={center:3d} {row['geometry']:20} width={row['width']:.2f} "
                      f"occupancy={row['occupancy_ratio']:.6f}, dwell={row['dwell_ratio']:.6f}, "
                      f"mode={row['most_occupied_size']}", flush=True)
            if exact is not None:
                print(f"  eigenstate-resolved: occupancy={exact['occupancy_ratio']:.6f}, "
                      f"dwell={exact['dwell_ratio']:.6f}, isolated={exact['isolated_states']}, "
                      f"residual={exact['stationarity_error']:.2e}", flush=True)

    passed = selection_passes(driven)
    equilibrium_error = max(row["max_gibbs_error"] for row in equilibrium)
    exact_error = max(row["equilibrium_error"] for row in energy_resolved)
    endpoint_error = max(row["endpoint_tv_after_ten_times"] for row in driven)
    print(f"Worst equilibrium error: thermalized={equilibrium_error:.2e}, energy-resolved={exact_error:.2e}")
    print(f"Largest final TV distance from either endpoint: {endpoint_error:.2e}")
    print(f"Selection criterion: {'PASS' if passed else 'FAIL'}")
    return {"site_cost": SITE_COST, "hopping": HOPPING, "temperature": TEMPERATURE,
            "chemical_potential_offset": MU_OFFSET, "spectral_center_offset": SPECTRAL_OFFSET,
            "required_ratio": REQUIRED_RATIO, "equilibrium": equilibrium, "driven": driven,
            "energy_resolved": energy_resolved, "passes": passed}


def main():
    report = run_protocol()
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    with (output / "fraymus_v46_reservoir.json").open("w", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
    draw_results(report["driven"], output / "fraymus_v46_reservoir.png")
    print("saved fraymus_v46_reservoir.json and fraymus_v46_reservoir.png")


if __name__ == "__main__":
    main()
