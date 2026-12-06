"""Golden-rule rates for a ring exchanging sites with particle reservoirs."""

from operator import index
from typing import NamedTuple

import numpy as np

from .resizing_rings import insertion_index
from .ring_dynamics import ring_hamiltonian


class Reservoir(NamedTuple):
    temperature: float
    chemical_potential: float
    center: float
    width: float
    strength: float = 1.0


class Spectrum(NamedTuple):
    energies: np.ndarray
    vectors: np.ndarray


class Link(NamedTuple):
    energies: np.ndarray
    overlap_squared: np.ndarray


class Rates(NamedTuple):
    growth: np.ndarray
    loss: np.ndarray


class SizeSteadyState(NamedTuple):
    occupancy: np.ndarray
    dwell: np.ndarray
    relaxation_time: float
    endpoint_tv_after_ten_times: float


class EnergySteadyState(NamedTuple):
    populations: np.ndarray
    occupancy: np.ndarray
    dwell: np.ndarray
    stationarity_error: float
    components: np.ndarray
    isolated_states: int


def ring_spectrum(size, angle, hopping):
    """Return internal energies and column-oriented one-excitation modes."""
    return Spectrum(*np.linalg.eigh(ring_hamiltonian(size, angle, -hopping)))


def _insertion_slot(lower, upper, rotation, position):
    size = len(lower.energies)
    if len(upper.energies) != size + 1:
        raise ValueError("An insertion link must connect consecutive sizes")
    position = insertion_index(size, rotation) if position is None else index(position)
    if not 0 <= position <= size:
        raise ValueError("Insertion slot must be inside the larger ring")
    return size, position


def _insertion_geometry(lower, upper, rotation, site_cost, position=None):
    size, position = _insertion_slot(lower, upper, rotation, position)
    energies = site_cost + upper.energies[None, :] - lower.energies[:, None]
    return size, position, energies


def insertion_link(lower, upper, rotation, site_cost):
    """Use the vacancy embedding restricted to the two old sites of the split bond."""
    size, position, energies = _insertion_geometry(lower, upper, rotation, site_cost)
    old_sites = np.array([(position - 1) % size, position % size])
    new_sites = old_sites + (old_sites >= position)
    overlap = lower.vectors[old_sites].T @ upper.vectors[new_sites].conj()
    return Link(energies, np.abs(overlap)**2)


def collective_insertion_link(lower, upper, rotation, site_cost, *, distinguish_sites=False, winding=0,
                              coordinates=None, position=None, lower_levels=None, upper_levels=None):
    """Couple all insertion paths at fixed strength, optionally using moved source sites."""
    winding = index(winding)
    size, position = _insertion_slot(lower, upper, rotation, position)
    low = lower if lower_levels is None else Spectrum(lower.energies[lower_levels], lower.vectors[:, lower_levels])
    high = upper if upper_levels is None else Spectrum(upper.energies[upper_levels], upper.vectors[:, upper_levels])
    energies = site_cost + high.energies[None, :] - low.energies[:, None]
    old_sites = np.arange(size)
    embedded = high.vectors[old_sites + (old_sites >= position)]
    if distinguish_sites:
        intensity = (np.abs(low.vectors)**2).T @ (np.abs(embedded)**2)
    else:
        embedded_conjugate = embedded.conj()
        if winding:
            if coordinates is None:
                coordinates = np.sort(np.remainder(old_sites * rotation, 1.0))
            elif np.shape(coordinates) != (size,):
                raise ValueError("Expected one phase coordinate per source site")
            coordinates = np.asarray(coordinates)
            phases = np.exp(2j * np.pi * winding * coordinates)
            embedded_conjugate = phases[:, None] * embedded_conjugate
        overlap = low.vectors.T @ embedded_conjugate
        intensity = np.abs(overlap)**2
    return Link(energies, (2 / size) * intensity)


def collective_state_link(lower, upper, site_cost, source, *, growth, winding, coordinates, position):
    """Evaluate just the row or column seen by one source excitation state."""
    size, position = _insertion_slot(lower, upper, None, position)
    source = index(source)
    if not 0 <= source < (size if growth else size + 1):
        raise ValueError("Source excitation state is outside its sector")
    old_sites = np.arange(size)
    surviving = old_sites + (old_sites >= position)
    winding = index(winding)
    if winding and np.shape(coordinates) != (size,):
        raise ValueError("Expected one phase coordinate per source site")
    phase = np.exp(2j * np.pi * winding * np.asarray(coordinates)) if winding else 1.0
    if growth:
        amplitude = (lower.vectors[:, source] * phase) @ upper.vectors[surviving].conj()
        energies = site_cost + upper.energies - lower.energies[source]
    else:
        amplitude = lower.vectors.T @ (phase * upper.vectors[surviving, source].conj())
        energies = site_cost + upper.energies[source] - lower.energies
    return Link(energies, (2 / size) * np.abs(amplitude)**2)


def reservoir_rates(link, baths):
    """Return growth and reverse loss on the same lower-by-upper matrix axes."""
    growth = np.zeros_like(link.energies, dtype=float)
    loss = np.zeros_like(growth)
    for bath in baths:
        if bath.temperature <= 0 or bath.width <= 0 or bath.strength < 0:
            raise ValueError("Expected positive temperature and width and nonnegative strength")
        delta = (link.energies - bath.chemical_potential) / bath.temperature
        weight = np.exp(-np.abs(delta))
        occupied = np.where(delta >= 0, weight, 1) / (1 + weight)
        empty = np.where(delta >= 0, 1, weight) / (1 + weight)
        spectrum = bath.strength / (1 + ((link.energies - bath.center) / bath.width)**2)
        growth += spectrum * occupied
        loss += spectrum * empty
    return Rates(link.overlap_squared * growth, link.overlap_squared * loss)


def shifted_loss_spectrum(link, shifted_energies, baths):
    """Shift the loss spectral filters while keeping the reference vacancy factors."""
    rates = np.zeros_like(link.energies, dtype=float)
    for bath in baths:
        delta = (link.energies - bath.chemical_potential) / bath.temperature
        weight = np.exp(-np.abs(delta))
        empty = np.where(delta >= 0, 1, weight) / (1 + weight)
        spectrum = bath.strength / (1 + ((shifted_energies - bath.center) / bath.width)**2)
        rates += spectrum * empty
    return link.overlap_squared * rates


def canonical(energies, temperature):
    """Return canonical weights and log partition function."""
    if temperature <= 0:
        raise ValueError("Temperature must be positive")
    log_weights = -energies / temperature
    offset = log_weights.max()
    weights = np.exp(log_weights - offset)
    total = weights.sum()
    return weights / total, float(offset + np.log(total))


def grand_size_weights(spectra, temperature, site_cost, chemical_potential):
    """Grand canonical size probabilities over the included sectors."""
    log_weights = np.array([
        canonical(spectrum.energies, temperature)[1]
        - (site_cost - chemical_potential) * len(spectrum.energies) / temperature
        for spectrum in spectra
    ])
    weights = np.exp(log_weights - log_weights.max())
    return weights / weights.sum()


def thermalized_rates(spectra, edges, temperature):
    """Average transitions over internally equilibrated source rings."""
    if len(spectra) != len(edges) + 1:
        raise ValueError("Expected one edge between each pair of size sectors")
    probabilities = [canonical(spectrum.energies, temperature)[0] for spectrum in spectra]
    growth, loss = [], []
    for slot, edge in enumerate(edges):
        growth.append(probabilities[slot] @ edge.growth.sum(axis=1))
        loss.append(probabilities[slot + 1] @ edge.loss.sum(axis=0))
    return Rates(np.array(growth), np.array(loss))


def size_steady_state(rates):
    """Solve a reflected birth-death chain and check relaxation from both ends."""
    growth, loss = rates
    if growth.ndim != 1 or not growth.size or loss.shape != growth.shape:
        raise ValueError("Expected paired one-dimensional size rates")
    if np.any(growth <= 0) or np.any(loss <= 0):
        raise ValueError("Every adjacent size pair must communicate both ways")
    log_weights = np.r_[0, np.cumsum(np.log(growth) - np.log(loss))]
    occupancy = np.exp(log_weights - log_weights.max())
    occupancy /= occupancy.sum()
    exit_rates = np.r_[growth, 0] + np.r_[0, loss]
    adjacent = np.sqrt(growth * loss)
    symmetric = np.diag(-exit_rates) + np.diag(adjacent, 1) + np.diag(adjacent, -1)
    eigenvalues, vectors = np.linalg.eigh(symmetric)
    relaxation = -1 / eigenvalues[-2]
    factors = np.exp(np.minimum(eigenvalues, 0) * 10 * relaxation)
    sqrt_weights = np.sqrt(occupancy)
    endpoint_errors = []
    for endpoint in (0, -1):
        final = sqrt_weights * (vectors @ (factors * vectors[endpoint])) / sqrt_weights[endpoint]
        endpoint_errors.append(np.sum(np.abs(final - occupancy)) / 2)
    return SizeSteadyState(occupancy, 1 / exit_rates, float(relaxation), float(max(endpoint_errors)))


def _communicating_components(generator):
    support = generator > 0
    if not np.array_equal(support, support.T):
        raise ValueError("Energy-state links must have reciprocal support")
    labels = np.full(len(generator), -1, dtype=int)
    component = 0
    for seed in range(len(generator)):
        if labels[seed] != -1:
            continue
        frontier = np.array([seed])
        while frontier.size:
            labels[frontier] = component
            neighbors = np.any(support[frontier], axis=0)
            frontier = np.flatnonzero(neighbors & (labels == -1))
        component += 1
    return labels


def energy_steady_state(edges, *, initial=None):
    """Resolve eigenstate populations, retaining initial mass in each closed component."""
    if not edges:
        raise ValueError("Expected links between at least two size sectors")
    counts = [edges[0].growth.shape[0], *(edge.growth.shape[1] for edge in edges)]
    limits = np.r_[0, np.cumsum(counts)]
    sectors = [slice(first, last) for first, last in zip(limits, limits[1:])]
    generator = np.zeros((limits[-1], limits[-1]))
    for edge, lower, upper in zip(edges, sectors, sectors[1:]):
        generator[lower, upper] = edge.growth
        generator[upper, lower] = edge.loss.T
    exit_rates = generator.sum(axis=1)
    np.fill_diagonal(generator, -exit_rates)
    components = _communicating_components(generator)
    if initial is None:
        if components.max() != 0:
            raise ValueError("Disconnected energy states require an initial population")
        initial = np.full(limits[-1], 1 / limits[-1])
    else:
        initial = np.asarray(initial, dtype=float)
        if (initial.shape != (limits[-1],) or np.any(initial < 0)
                or not np.isclose(initial.sum(), 1, atol=1e-12, rtol=0)):
            raise ValueError("Initial population must be a normalized energy-state distribution")
    populations = np.zeros(limits[-1])
    for component in np.unique(components):
        states = np.flatnonzero(components == component)
        weight = initial[states].sum()
        if weight == 0:
            continue
        if states.size == 1:
            populations[states] = weight
            continue
        constrained = generator[np.ix_(states, states)].T.copy()
        constrained[-1] = 1
        target = np.zeros(len(states))
        target[-1] = weight
        populations[states] = np.linalg.solve(constrained, target)
    if np.any(populations < -1e-10):
        raise ValueError("The population solve returned negative weights")
    residual = np.linalg.norm(populations @ generator, ord=1)
    occupancy = np.array([populations[sector].sum() for sector in sectors])
    flux = np.array([populations[sector] @ exit_rates[sector] for sector in sectors])
    missing = np.where(occupancy > 0, np.inf, np.nan)
    dwell = np.divide(occupancy, flux, out=missing, where=flux > 0)
    return EnergySteadyState(populations, occupancy, dwell, float(residual),
                             components, int(np.count_nonzero(exit_rates == 0)))
