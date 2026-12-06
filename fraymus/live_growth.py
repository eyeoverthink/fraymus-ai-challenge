"""Carry ring coordinates and an advecting source history across resize events."""

from operator import index
from typing import NamedTuple

import numpy as np

from .growth_front import GrowthRing, _front_minimum, deposit_ring, relaxed_ring


class LiveRing(NamedTuple):
    ring: GrowthRing
    birth_ranks: np.ndarray
    source_phases: np.ndarray
    deposit_ticks: np.ndarray
    tick: int


def initialize_ring(history, phases, size):
    """Recover the labels and source age from a monotone preparation history."""
    ranks = np.empty(0, dtype=int)
    for rank, ring in enumerate(history[:size]):
        ranks = np.insert(ranks, ring.insertion, rank)
    return LiveRing(history[size - 1], ranks, phases[:size].copy(), np.arange(size), size - 1)


def birth(state, phases, angle, advance, time, stiffness, grid, *, running):
    """Propose growth without advancing the input state's clock or coordinates."""
    tick = state.tick + 1
    rank = len(state.source_phases)
    if not running:
        phase = phases[len(state.birth_ranks)]
    elif angle is not None:
        phase = (len(state.source_phases) * angle) % 1
    else:
        ages = tick - state.deposit_ticks
        phase = _front_minimum(state.source_phases, ages * advance, grid, 1)
    ring = deposit_ring(state.ring.coordinates, phase, time, stiffness)
    ranks = np.insert(state.birth_ranks, ring.insertion, rank)
    return LiveRing(ring, ranks, np.append(state.source_phases, phase), np.append(state.deposit_ticks, tick), tick)


def loss(state, time, stiffness, *, slot=None):
    """Remove a specified site or the newest one, preserving the embedding slot."""
    size = len(state.birth_ranks)
    if size < 2:
        raise ValueError("Loss requires at least two sites")
    slot = int(np.argmax(state.birth_ranks)) if slot is None else index(slot)
    if not 0 <= slot < size:
        raise ValueError("Removal slot must be inside the source ring")
    ring = relaxed_ring(np.delete(state.ring.coordinates, slot), time, stiffness, slot)
    return LiveRing(ring, np.delete(state.birth_ranks, slot), state.source_phases, state.deposit_ticks, state.tick + 1)


def gap_memory(before, after):
    """Compare the outgoing gap at each birth rank, in units of mean spacing."""
    size = len(before.birth_ranks)
    if len(after.birth_ranks) != size:
        raise ValueError("Gap memory requires the same size before and after")
    initial = before.ring.gaps[np.argsort(before.birth_ranks)]
    final = after.ring.gaps[np.argsort(after.birth_ranks)]
    return float(size * np.linalg.norm(final - initial) / np.sqrt(size))


def sample_jump(growth, loss_rate, clock_draw, direction_draw):
    """Use identical uniforms for comparing two continuous-time jump models."""
    total = growth + loss_rate
    if not np.isfinite(total) or total <= 0 or min(growth, loss_rate) < 0:
        raise ValueError("Expected nonnegative, finite rates with a positive sum")
    return -np.log1p(-clock_draw) / total, 1 if direction_draw < growth / total else -1
