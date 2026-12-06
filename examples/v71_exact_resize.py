"""Full-mode next-jump rate sums for the frozen v70 checkpoints."""

from functools import lru_cache
from math import exp

import numpy as np

from examples.v46_reservoir import SITE_COST, TEMPERATURE, biased_reservoirs
from examples.v50_elastic_ring import WINDING
from examples.v52_growth_front import HOPPING
from examples.v53_live_geometry import GRID, STIFFNESS, TIME, _spectrum
from examples.v58_finite_thermalization import destination_rates
from fraymus.live_growth import birth, loss
from fraymus.reservoir_rates import Spectrum, canonical
from fraymus.ring_dynamics import bounded_gap_hopping


RATE_TOLERANCE = 1e-11


def folded_band(bonds):
    """Order cyclic neighbors within two diagonals for a symmetric band solver."""
    size = len(bonds)
    order = np.empty(size, dtype=int)
    order[0::2] = (-np.arange((size + 1) // 2)) % size
    order[1::2] = np.arange(1, size // 2 + 1)
    position = np.argsort(order)
    edges = position[np.arange(size)], position[np.roll(np.arange(size), -1)]
    left, right = np.minimum(*edges), np.maximum(*edges)
    band = np.zeros((3, size))
    band[2 + left - right, right] = bonds
    return band, position


def target_solver(uniform, *, banded):
    """Use the v70 source basis and optionally speed up the complete target eigensum."""
    if uniform:
        spectra = {}

        def solve(state):
            size = len(state.birth_ranks)
            if size not in spectra:
                spectra[size] = _spectrum(state, True)
            return spectra[size]

        return solve
    if not banded:
        return lambda state: _spectrum(state, False, bounded_gap_hopping)
    from scipy.linalg import eig_banded

    def solve(state):
        bonds = -bounded_gap_hopping(state.ring.gaps, HOPPING)
        band, original = folded_band(bonds)
        energies, modes = eig_banded(band, overwrite_a_band=True, check_finite=False)
        return Spectrum(energies, modes[original])

    return solve


def link_strength(lower, upper, slot, coordinates, uniform):
    """Form the complete collective link with the simulator's spatial phase."""
    size = len(lower.energies)
    unembedded = np.arange(size)
    phase = np.exp(2j * np.pi * WINDING * coordinates)
    surviving = upper.vectors[unembedded + (unembedded >= slot)]
    if uniform:
        # The lower-sector vectors are the positive-exponent Bloch basis.
        amplitude = np.fft.ifft(phase[:, None] * surviving.conj(), axis=0) * np.sqrt(size)
        return (2 / size) * np.abs(amplitude)**2
    lhs = lower.vectors.T
    real = lhs @ (phase.real[:, None] * surviving)
    imag = lhs @ (phase.imag[:, None] * surviving)
    return (2 / size) * (real**2 + imag**2)


def bath_totals(pair_energy, intensity, choices, *, growth):
    """Sum target-mode hazards, sharing the Fermi factor between bath widths."""
    source_axis = 1 if growth else 0
    rates = {width: np.zeros(pair_energy.shape[1 - source_axis]) for width, _ in choices}
    for bath_index in range(len(choices[0][1])):
        reference = choices[0][1][bath_index]
        delta = (pair_energy - reference.chemical_potential) / reference.temperature
        exponential = np.exp(-np.abs(delta))
        exponent_side = delta >= 0 if growth else delta < 0
        occupation = np.where(exponent_side, exponential, 1) / (1 + exponential)
        weighted = intensity * occupation
        distance = (pair_energy - reference.center)**2
        for width, baths in choices:
            bath = baths[bath_index]
            rates[width] += (weighted * (bath.strength / (1 + distance / bath.width**2))).sum(axis=source_axis)
    return rates


def fused_totals(energy, intensity, chemical, centers, temperatures, strengths, width_squared, growth):
    """Accumulate the same spectral weights without per-bath matrix temporaries."""
    lower_size, upper_size = energy.shape
    result = np.zeros((len(width_squared), lower_size if growth else upper_size))
    for low in range(lower_size):
        for high in range(upper_size):
            value = energy[low, high]
            source = low if growth else high
            for bath in range(len(chemical)):
                delta = (value - chemical[bath]) / temperatures[bath]
                weight = exp(-abs(delta))
                empty_side = delta >= 0 if growth else delta < 0
                occupation = (weight if empty_side else 1.0) / (1.0 + weight)
                distance = value - centers[bath]
                weighted = intensity[low, high] * occupation * strengths[bath]
                for index in range(len(width_squared)):
                    result[index, source] += weighted / (1.0 + distance**2 / width_squared[index])
    return result


@lru_cache(maxsize=1)
def compiled_totals():
    try:
        from numba import njit
    except ImportError:
        return None
    return njit(cache=True)(fused_totals)


def bath_reducer(choices, compiled):
    if compiled is None:
        return lambda energy, intensity, growth: bath_totals(energy, intensity, choices, growth=growth)
    widths, baths = zip(*choices)
    parameters = tuple(np.array([getattr(bath, field) for bath in baths[0]]) for field in
                       ("chemical_potential", "center", "temperature", "strength"))
    squared = np.square(widths)

    def reduce(energy, intensity, growth):
        return dict(zip(widths, compiled(energy, intensity, *parameters, squared, growth)))

    return reduce


def exact_resize(state, phases, angle, advance, uniform, mode_requests, *, banded, capture_channels=False):
    """Return canonical probabilities and requested source-mode hazards for one ring."""
    source = _spectrum(state, uniform, bounded_gap_hopping)
    weights, _ = canonical(source.energies, TEMPERATURE)
    size = len(weights)
    by_scale = {s: [(w, biased_reservoirs(w)) for w, scale in sorted(mode_requests) if scale == s]
                for s in sorted({s for _, s in mode_requests})}
    compiled = compiled_totals() if banded else None
    reducers = {scale: bath_reducer(choices, compiled) for scale, choices in by_scale.items()}
    unshifted = bath_reducer([(w, biased_reservoirs(w)) for w in sorted({w for w, _ in mode_requests})], compiled)
    solve = target_solver(uniform, banded=banded)
    grown = birth(state, phases, angle, advance, TIME, STIFFNESS, GRID, running=True)
    above = solve(grown)
    removed = {key: np.zeros(size) for key in mode_requests}
    grown_rates = {}
    site_hazards = {key: np.empty(size) for key in mode_requests} if capture_channels else None
    loss_shifts = np.empty(size) if capture_channels else None
    birth_shift = 0.0
    checked_error = 0.0
    newest = int(np.argmax(state.birth_ranks))

    def channel(smaller, larger, lo, hi, slot, *, growth, check):
        nonlocal checked_error, birth_shift
        overlap = link_strength(lo, hi, slot, smaller.ring.coordinates, uniform)
        electronic = SITE_COST + hi.energies[None, :] - lo.energies[:, None]
        elastic = 0.0 if uniform else larger.ring.energy - smaller.ring.energy
        if capture_channels:
            if growth:
                birth_shift = elastic
            else:
                loss_shifts[slot] = elastic
        identical = unshifted(electronic, overlap, growth) if elastic == 0.0 else None
        for scale, choices in by_scale.items():
            totals = identical if identical is not None else reducers[scale](electronic + scale * elastic, overlap, growth)
            for width, baths in choices:
                if growth:
                    grown_rates[width, scale] = totals[width]
                else:
                    removed[width, scale] += totals[width]
                    if capture_channels:
                        site_hazards[width, scale][slot] = weights @ totals[width]
                if check:
                    for mode in mode_requests[width, scale]:
                        reference = destination_rates(smaller, larger, lo, hi, slot, mode, baths, growth=growth,
                                                      uniform=uniform, elastic_scale=scale).sum()
                        checked_error = max(checked_error, abs(float(reference - totals[width][mode])))

    channel(state, grown, source, above, grown.ring.insertion, growth=True, check=True)
    for slot in range(size):
        smaller = loss(state, TIME, STIFFNESS, slot=slot)
        channel(smaller, state, solve(smaller), source, slot, growth=False, check=slot == newest)
    if checked_error > RATE_TOLERANCE:
        raise ValueError(f"Full-mode rates disagree with the simulator's source-mode sums: {checked_error:g}")
    result = []
    for (width, scale), modes in sorted(mode_requests.items()):
        grow = grown_rates[width, scale]
        down = removed[width, scale] / size
        ratios = grow / (grow + down)
        result.append({"width": width, "scale": scale, "canonical": float(weights @ ratios),
                       "modes": [{"level": mode, "growth_rate": float(grow[mode]), "loss_rate": float(down[mode]),
                                  "energy": float(source.energies[mode])} for mode in modes]})
        if capture_channels:
            result[-1].update(birth_by_mode=grow.tolist(), loss_by_mode=down.tolist(),
                              deletion_hazards=site_hazards[width, scale].tolist())
    if capture_channels:
        insertion_gap = state.ring.gaps[(grown.ring.insertion - 1) % size] * size
        data = {"mode_weights": weights.tolist(), "mode_energies": source.energies.tolist(),
                "insertion_slot": grown.ring.insertion, "insertion_gap": float(insertion_gap),
                "birth_shift": float(birth_shift), "loss_shifts": loss_shifts.tolist()}
        return result, checked_error, data
    return result, checked_error
