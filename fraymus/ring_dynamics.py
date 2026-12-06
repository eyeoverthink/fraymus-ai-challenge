"""Open-ring first-passage dynamics and the induced size renewal chain."""

from math import ceil, log
from typing import NamedTuple

import numpy as np


class Visits(NamedTuple):
    dwell: np.ndarray
    growth: np.ndarray
    loss: np.ndarray
    tail: np.ndarray


def ring_gaps(size, angle):
    """Circular neighbor distances on a unit circumference."""
    if size < 3:
        raise ValueError("A ring requires at least three sites")
    if angle is None:
        return np.full(size, 1 / size)
    sites = np.sort(np.remainder(np.arange(size) * angle, 1.0))
    gaps = np.diff(np.r_[sites, sites[0] + 1])
    if np.any(gaps <= 0):
        raise ValueError("The rotation must give distinct sites")
    return gaps


def ring_hopping(size, angle):
    """Inverse circular gaps with fixed mean hopping; None is a uniform ring."""
    gaps = ring_gaps(size, angle)
    if angle is None:
        return np.ones_like(gaps)
    hopping = 1 / gaps
    return hopping / hopping.mean()


def bounded_gap_hopping(gaps, mean_hopping):
    """Exponential bond hopping with fixed row mean and a size-independent ceiling."""
    gaps = np.asarray(gaps, dtype=float)
    if (gaps.ndim not in (1, 2) or not gaps.size or not np.all(np.isfinite(gaps))
            or np.any(gaps <= 0) or not np.isfinite(mean_hopping) or mean_hopping < 0):
        raise ValueError("Expected positive finite gaps and a finite nonnegative hopping scale")
    weights = np.exp(-gaps / gaps.mean(axis=-1, keepdims=True))
    return mean_hopping * (weights / weights.mean(axis=-1, keepdims=True))


def ring_hamiltonian(size, angle, hopping_scale=1.0):
    """Build the cyclic nearest-neighbor Hamiltonian in the site basis."""
    return ring_matrix(hopping_scale * ring_hopping(size, angle))


def ring_matrix(hopping):
    """Build a nearest-neighbor Hamiltonian from cyclic bond amplitudes."""
    size = len(hopping)
    sites = np.arange(size)
    matrix = np.zeros((size, size))
    matrix[sites, (sites + 1) % size] = hopping
    return matrix + matrix.T


def upper_edge_state(size, angle):
    """Prepare the highest-energy ring eigenmode used in the v41 comparison."""
    _, modes = np.linalg.eigh(ring_hamiltonian(size, angle))
    return modes[:, -1]


def _gates(hopping, dt):
    return np.cos(dt * hopping), -1j * np.sin(dt * hopping)


def _apply_pairs(left, right, cosine, sine):
    next_left = cosine * left + sine * right
    right[:] = sine * left + cosine * right
    left[:] = next_left


def _ring_sweep(state, last, even, odd, seam):
    """Apply a symmetric even/odd/wrap/odd/even unitary sweep in place."""
    _apply_pairs(state[:, :-1:2], state[:, 1::2], *even)
    _apply_pairs(state[:, 1:-1:2], state[:, 2::2], *odd)
    rows = np.arange(len(state))
    left, right = state[:, 0], state[rows, last]
    cosine, sine = seam
    next_left = cosine * left + sine * right
    state[rows, last] = sine * left + cosine * right
    state[:, 0] = next_left
    _apply_pairs(state[:, 1:-1:2], state[:, 2::2], *odd)
    _apply_pairs(state[:, :-1:2], state[:, 1::2], *even)


def visit_statistics(sizes, angle, *, dt=0.4, growth_rate=0.025, loss_rate=1.0,
                     contacts=(0.0, 1 / 3, 2 / 3), contact_width=6, tolerance=1e-8,
                     initial_states=None):
    """Evolve no-jump amplitudes and integrate the dwell distribution for each contact.

    Rows of each result index sizes and columns index contacts. Each
    initial state is uniform unless a normalized vector is supplied for
    that size. Growth precedes the ring sweep and loss. The survival
    tail bounds missing event probability; its contribution to the
    dwell is at most dt * tail / growth_probability.
    """
    sizes = np.asarray(sizes)
    if sizes.ndim != 1 or not sizes.size or not np.issubdtype(sizes.dtype, np.integer):
        raise ValueError("Sizes must be a nonempty vector of integers")
    if sizes.min() < 3 or not 1 <= contact_width <= sizes.min():
        raise ValueError("Contact width must fit within every ring")
    contacts = np.asarray(contacts)
    if contacts.ndim != 1 or not contacts.size or not np.all((0 <= contacts) & (contacts < 1)):
        raise ValueError("Contacts must be a nonempty vector of fractions in [0, 1)")
    if not (dt > 0 and growth_rate > 0 and loss_rate >= 0 and 0 < tolerance < 1):
        raise ValueError("Expected positive time and growth, nonnegative loss, and a tolerance in (0, 1)")

    max_size = sizes.max()
    hops = np.zeros((len(sizes), max_size - 1))
    wrap = np.empty(len(sizes))
    for row, size in enumerate(sizes):
        hopping = ring_hopping(size, angle)
        hops[row, :size - 1], wrap[row] = hopping[:-1], hopping[-1]
    hops = hops.repeat(len(contacts), axis=0)
    last = sizes.repeat(len(contacts)) - 1
    even = _gates(hops[:, ::2], dt / 2)
    odd = _gates(hops[:, 1::2], dt / 2)
    seam = _gates(wrap.repeat(len(contacts)), dt)

    offsets = (sizes[:, None] * contacts).astype(int).ravel()
    sinks = (offsets[:, None] + np.arange(contact_width)) % (last[:, None] + 1)
    rows = np.arange(len(last))[:, None]
    if initial_states is None:
        inside = np.arange(max_size) < sizes[:, None]
        preparation = np.where(inside, 1 / np.sqrt(sizes[:, None]), 0).astype(complex)
    else:
        if len(initial_states) != len(sizes):
            raise ValueError("Supply one initial state per size")
        preparation = np.zeros((len(sizes), max_size), dtype=complex)
        for row, (size, vector) in enumerate(zip(sizes, initial_states)):
            vector = np.asarray(vector)
            if vector.shape != (size,) or not np.isclose(np.linalg.norm(vector), 1, rtol=1e-12, atol=0):
                raise ValueError("Each initial state must be normalized and match its ring size")
            preparation[row, :size] = vector
    state = preparation.repeat(len(contacts), axis=0)
    growth_tick = -np.expm1(-growth_rate * dt)
    loss_tick = -np.expm1(-loss_rate * dt)
    growth_survival = np.exp(-growth_rate * dt / 2)
    loss_survival = np.exp(-loss_rate * dt / 2)
    survival = np.ones(len(last))
    dwell = np.zeros_like(survival)
    growth = np.zeros_like(survival)
    loss = np.zeros_like(survival)
    max_ticks = ceil(-log(tolerance) / (dt * growth_rate)) + 1
    for _ in range(max_ticks):
        dwell += dt * survival
        born = growth_tick * survival
        state *= growth_survival
        _ring_sweep(state, last, even, odd, seam)
        contact = state[rows, sinks]
        emitted = loss_tick * np.sum(np.abs(contact)**2, axis=1)
        state[rows, sinks] = loss_survival * contact
        growth += born
        loss += emitted
        survival = np.sum(np.abs(state)**2, axis=1)
        if survival.max() <= tolerance:
            break

    shape = (len(sizes), len(contacts))
    return Visits(*(values.reshape(shape) for values in (dwell, growth, loss, survival)))


def time_occupation(visits):
    """Return stationary time shares with a new visit after any rejected boundary jump."""
    average_dwell = visits.dwell.mean(axis=1)
    growth, loss = visits.growth.mean(axis=1), visits.loss.mean(axis=1)
    if np.any(growth <= 0) or np.any(loss <= 0):
        raise ValueError("The stationary comparison requires both directions at each size")
    repeat = growth + loss
    log_growth = np.log(growth / repeat)
    log_loss = np.log(loss / repeat)
    log_visits = np.r_[0.0, np.cumsum(log_growth[:-1] - log_loss[1:])]
    log_time = log_visits + np.log(average_dwell)
    weights = np.exp(log_time - np.max(log_time))
    return weights / weights.sum()
