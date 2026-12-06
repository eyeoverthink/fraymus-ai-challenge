"""Repulsive deposition and unanchored elastic relaxation on a growing ring."""

from typing import NamedTuple

import numpy as np


class GrowthRing(NamedTuple):
    coordinates: np.ndarray
    gaps: np.ndarray
    energy: float
    insertion: int


def _front_terms(candidates, history, advance):
    radius = 1 + advance
    offset = np.asarray(candidates)[:, None] - history
    distance_squared = advance**2 + 4 * radius * np.sin(np.pi * offset)**2
    return offset, radius, distance_squared


def _front_minimum(history, advance, grid, direction):
    _, _, distance_squared = _front_terms(grid, history, advance)
    values = np.sum(distance_squared**-1.5, axis=1)
    mask = (values <= np.roll(values, 1)) & (values <= np.roll(values, -1))
    left, right = grid[mask] - 1 / len(grid), grid[mask] + 1 / len(grid)
    for _ in range(42):
        middle = (left + right) / 2
        offsets, radii, distances = _front_terms(middle, history, advance)
        rising = -(np.sin(2 * np.pi * offsets) * radii * distances**-2.5).sum(axis=1) > 0
        left, right = np.where(rising, left, middle), np.where(rising, middle, right)
    candidates = np.remainder((left + right) / 2, 1)
    _, _, distances = _front_terms(candidates, history, advance)
    energy = np.sum(distances**-1.5, axis=1)
    best = candidates[np.isclose(energy, energy.min(), rtol=1e-12, atol=0)]
    return best[np.argmin(np.remainder(direction * (best - history[-1]), 1))]


def deposition_history(count, radial_step, *, grid_size=512, direction=1):
    """Generate deposit azimuths in turns from the repulsive growth front."""
    if (count < 1 or grid_size < 32 or direction not in (-1, 1)
            or not np.isfinite(radial_step) or radial_step <= 0):
        raise ValueError("Expected a positive count and radial step, a search grid, and a tie direction")
    phases = np.zeros(count)
    grid = np.arange(grid_size) / grid_size
    for filled in range(1, count):
        advance = radial_step * np.arange(filled, 0, -1)
        phases[filled] = _front_minimum(phases[:filled], advance, grid, direction)
    return phases


def relax_coordinates(coordinates, time):
    """Evolve free springs for a fixed dimensionless time while preserving label order."""
    coordinates = np.asarray(coordinates, dtype=float)
    if (coordinates.ndim not in (1, 2) or not coordinates.size or not np.all(np.isfinite(coordinates))
            or np.any(np.diff(coordinates, axis=-1) < 0)
            or np.any(coordinates[..., -1] - coordinates[..., 0] >= 1)):
        raise ValueError("Expected ordered lifted coordinates within one turn")
    if time is not None and (not np.isfinite(time) or time <= 0):
        raise ValueError("Relaxation time must be positive or None for full relaxation")
    size = coordinates.shape[-1]
    spacing = np.arange(size) / size
    displacement = coordinates - spacing
    if time is None:
        return spacing + displacement.mean(axis=-1, keepdims=True)
    laplacian = 4 * np.sin(np.pi * np.arange(size // 2 + 1) / size)**2
    return spacing + np.fft.irfft(np.exp(-time * laplacian) * np.fft.rfft(displacement), n=size)


def grow_rings(phases, time, stiffness):
    """Insert one site per phase and return each relaxed snapshot and embedding slot."""
    if not np.isfinite(stiffness) or stiffness <= 0:
        raise ValueError("Expected a finite positive spring stiffness")
    coordinates = np.empty(0)
    rings = []
    for phase in phases:
        ring = deposit_ring(coordinates, phase, time, stiffness)
        coordinates = ring.coordinates
        rings.append(ring)
    return rings


def relaxed_ring(coordinates, time, stiffness, insertion):
    """Relax a resize proposal and retain the slot used by its embedding."""
    coordinates = relax_coordinates(coordinates, time)
    size = len(coordinates)
    gaps = np.full(size, 1 / size) if time is None else np.diff(np.r_[coordinates, coordinates[0] + 1])
    if np.any(gaps <= 0):
        raise ValueError("Relaxed sites must be distinct")
    strain = size * gaps - 1
    energy = 0.0 if time is None else float(stiffness * (strain @ strain) / 2)
    return GrowthRing(coordinates, gaps, energy, insertion)


def deposit_ring(coordinates, phase, time, stiffness):
    """Insert at the requested azimuth and relax the enlarged ring."""
    origin = coordinates[0] if coordinates.size else 0
    azimuth = origin + (phase - origin) % 1
    if azimuth >= origin + 1:
        azimuth = origin
    slot = int(np.searchsorted(coordinates, azimuth, side="right"))
    return relaxed_ring(np.insert(coordinates, slot, azimuth), time, stiffness, slot)
