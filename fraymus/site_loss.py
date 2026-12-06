"""Candidate site deletions and spectral bounds for exact event thinning."""

from typing import NamedTuple

import numpy as np

from .growth_front import GrowthRing, relax_coordinates
from .live_growth import LiveRing


class Deletions(NamedTuple):
    coordinates: np.ndarray
    gaps: np.ndarray
    elastic_energy: np.ndarray


def deletion_geometries(state, time, stiffness):
    """Compute all surviving geometries in one batch, keeping cyclic label order."""
    size = len(state.birth_ranks)
    if size < 3:
        raise ValueError("Site-specific loss requires at least three sites")
    old_slots = np.arange(size - 1)
    surviving = old_slots + (old_slots >= np.arange(size)[:, None])
    coordinates = relax_coordinates(state.ring.coordinates[surviving], time)
    if time is None:
        gaps = np.full_like(coordinates, 1 / (size - 1))
    else:
        gaps = np.diff(np.concatenate((coordinates, coordinates[:, :1] + 1), axis=1), axis=1)
    if np.any(gaps <= 0):
        raise ValueError("Relaxed sites must be distinct")
    strain = (size - 1) * gaps - 1
    energies = np.zeros(size) if time is None else stiffness * np.sum(strain**2, axis=1) / 2
    return Deletions(coordinates, gaps, energies)


def resolve_deletion(state, candidates, slot):
    """Commit the chosen site's coordinate proposal without changing the source history."""
    ring = GrowthRing(candidates.coordinates[slot], candidates.gaps[slot],
                      float(candidates.elastic_energy[slot]), int(slot))
    return LiveRing(ring, np.delete(state.birth_ranks, slot), state.source_phases,
                    state.deposit_ticks, state.tick + 1)


def loss_bounds(source, probabilities, candidates, mechanical_steps, baths, site_cost, hopping, *, uniform, bond_law=None):
    """Return per-site loss hazard bounds, including the 1/N channel normalization."""
    size = len(source.energies)
    if uniform:
        radius = np.full(size, 2 * hopping)
    else:
        if bond_law is None:
            inverse = 1 / candidates.gaps
            magnitudes = hopping * inverse / inverse.mean(axis=1, keepdims=True)
        else:
            magnitudes = bond_law(candidates.gaps, hopping)
        radius = (magnitudes + np.roll(magnitudes, 1, axis=1)).max(axis=1)
    centers = site_cost + mechanical_steps[:, None] + source.energies[None, :]
    lower, upper = centers - radius[:, None], centers + radius[:, None]
    envelope = np.zeros_like(centers)
    for bath in baths:
        nearest = np.clip(bath.center, lower, upper)
        lorentz = bath.strength / (1 + ((nearest - bath.center) / bath.width)**2)
        empty = np.exp(-np.logaddexp(0, (bath.chemical_potential - upper) / bath.temperature))
        envelope += lorentz * empty
    support = np.maximum(0, 1 - np.abs(source.vectors)**2)
    return (2 / (size * (size - 1))) * ((envelope * support) @ probabilities)


def thin_jump(growth, bounds, first_draws, retry_rng, get_rate, *, stop_after=None):
    """Sample a jump, or return a censored wait with no slot at the time limit."""
    cumulative = np.r_[growth, growth + np.cumsum(bounds)]
    total = float(cumulative[-1])
    if not np.isfinite(total) or total <= 0 or growth < 0 or np.any(bounds < 0):
        raise ValueError("Expected nonnegative proposal rates with a positive finite sum")
    trials = 0
    elapsed = 0.0
    clock, direction = first_draws
    while True:
        elapsed += -np.log1p(-clock) / total
        if stop_after is not None and elapsed >= stop_after:
            return stop_after, None, trials
        slot = int(np.searchsorted(cumulative, min(direction * total, np.nextafter(total, 0)), side="right") - 1)
        if slot == -1:
            return elapsed, slot, trials

        trials += 1
        rate = get_rate(slot)
        bound = bounds[slot]
        if not 0 <= rate <= bound * (1 + 1e-11):
            raise ValueError("Site loss rate falls outside its thinning envelope")
        if retry_rng.random() * bound < rate:
            return elapsed, slot, trials
        clock, direction = retry_rng.random(2)
