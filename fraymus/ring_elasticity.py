"""Elastic energies and grand-canonical stability of constrained rings."""

from typing import NamedTuple

import numpy as np

from .ring_dynamics import ring_gaps


class RelaxedRing(NamedTuple):
    coordinates: np.ndarray
    gaps: np.ndarray
    displacements: np.ndarray
    energy: float


def elastic_energy(size, angle, stiffness):
    """Sum harmonic spring energies at fixed unit mean arc length."""
    if not np.isfinite(stiffness) or stiffness < 0:
        raise ValueError("Spring stiffness must be finite and nonnegative")
    gaps = ring_gaps(size, angle)
    strains = gaps / (1 / size) - 1
    return float(stiffness * (strains @ strains) / 2)


def relax_ring(size, angle, stiffness, anchor):
    """Minimize the energy of neighboring springs and harmonic site anchors.

    Coordinates are lifted from the unit circle and keep their input labels.
    Displacements use units of the mean bond length. None denotes rigid anchors.
    """
    if not np.isfinite(stiffness) or stiffness <= 0:
        raise ValueError("Expected a finite positive spring stiffness")
    if anchor is not None and (not np.isfinite(anchor) or anchor < 0):
        raise ValueError("Anchor stiffness must be finite and nonnegative, or None for rigid anchors")
    gaps = ring_gaps(size, angle)
    coordinates = np.arange(size) / size if angle is None else np.sort(np.remainder(np.arange(size) * angle, 1))
    if anchor is None or angle is None:
        return RelaxedRing(coordinates, gaps, np.zeros(size), elastic_energy(size, angle, stiffness))
    if anchor == 0:
        displacements = np.arange(size) - size * coordinates
        displacements -= displacements.mean()
        return RelaxedRing(coordinates + displacements / size, np.full(size, 1 / size), displacements, 0.0)

    strain = size * gaps - 1
    force = strain - np.roll(strain, 1)
    laplacian = 4 * np.sin(np.pi * np.arange(size // 2 + 1) / size)**2
    modes = np.fft.rfft(force)
    modes[0] = 0
    modes[1:] /= anchor / stiffness + laplacian[1:]
    displacements = np.fft.irfft(modes, n=size)
    relaxed_strain = strain + np.roll(displacements, -1) - displacements
    energy = (stiffness * (relaxed_strain @ relaxed_strain) + anchor * (displacements @ displacements)) / 2
    return RelaxedRing(coordinates + displacements / size, (1 + relaxed_strain) / size,
                       displacements, float(energy))


def chemical_potential_intervals(sizes, free_energy, margin):
    """Return bounds on mu for each size to beat every rival by an energy margin.

    The free energy excludes the term -mu*N. A lower bound above its
    upper bound means the requested advantage is impossible at that size.
    """
    sizes, free_energy = np.asarray(sizes), np.asarray(free_energy)
    if (sizes.ndim != 1 or sizes.size < 2 or np.any(np.diff(sizes) <= 0)
            or free_energy.shape != sizes.shape or not np.all(np.isfinite(free_energy))
            or not np.isfinite(margin) or margin < 0):
        raise ValueError("Expected increasing sizes, matching finite energies, and a nonnegative margin")
    bounds = np.empty((len(sizes), 2))
    for position, (size, energy) in enumerate(zip(sizes, free_energy)):
        first, last = slice(None, position), slice(position + 1, None)
        lower = (energy - free_energy[first] + margin) / (size - sizes[first])
        upper = (free_energy[last] - energy - margin) / (sizes[last] - size)
        bounds[position] = lower.max(initial=-np.inf), upper.min(initial=np.inf)
    return bounds
