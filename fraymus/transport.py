"""Direction-conditioned first passage for the ring size walk."""

from typing import NamedTuple

import numpy as np


class JumpKernel(NamedTuple):
    first_up: np.ndarray
    upward_log_odds: np.ndarray
    reversal_log_odds: np.ndarray


def count_jumps(positions, start, wall, budget):
    """Count next direction after down, up, or the initial preparation."""
    positions = np.asarray(positions)
    if positions.ndim != 1 or not len(positions) or not np.issubdtype(positions.dtype, np.integer):
        raise ValueError("Expected a nonempty vector of integer ring sizes")
    positions = positions[:budget + 1]
    if (not 0 < start < wall or positions[0] != start or np.any((positions < 0) | (positions > wall))
            or np.any(np.abs(np.diff(positions)) != 1)):
        raise ValueError("Expected an interior start and nearest-neighbor jumps within the window")
    hits = np.flatnonzero(positions == 0)
    if hits.size:
        positions = positions[:hits[0] + 1]
    counts = np.zeros((wall + 1, 3, 2), dtype=np.int32)
    directions = (np.diff(positions) > 0).astype(int)
    if directions.size:
        previous = np.r_[2, directions[:-1]]
        np.add.at(counts, (positions[:-1], previous, directions), 1)
    result = 1.0 if hits.size else (0.0 if len(positions) == budget + 1 else np.nan)
    return counts, result


def fit_jump_kernel(counts, start, pseudocount):
    """Estimate upward log odds and the opposite shifts after up and down."""
    odds = np.log((counts[..., :2, 1] + pseudocount) / (counts[..., :2, 0] + pseudocount))
    upward = odds.mean(axis=-1)
    reversal = (odds[..., 0] - odds[..., 1]) / 2
    # A walk one site from absorption can only have arrived there from above.
    upward[..., 1] = odds[..., 1, 0]
    reversal[..., 1] = 0.0
    first = counts[..., start, 2, :]
    first_up = (first[..., 1] + pseudocount) / (first.sum(axis=-1) + 2 * pseudocount)
    return JumpKernel(first_up, upward, reversal)


def first_passage(kernel, start, budget):
    """Compute first-passage probability from an interior start."""
    first, upward, reversal = kernel
    if budget == 0:
        return np.zeros_like(first)
    up_after_down = 1 / (1 + np.exp(-upward[..., 1:-1] - reversal[..., 1:-1]))
    up_after_up = 1 / (1 + np.exp(-upward[..., 1:-1] + reversal[..., 1:-1]))
    after_down = np.zeros_like(upward)
    after_up = np.zeros_like(upward)
    after_down[..., 0] = after_up[..., 0] = 1
    for _ in range(budget - 1):
        down_value = after_down[..., :-2]
        up_value = after_up[..., 2:]
        difference = up_value - down_value
        lower = down_value + up_after_down * difference
        upper = down_value + up_after_up * difference
        reflected = after_down[..., -2].copy()
        after_down[..., 1:-1] = lower
        after_up[..., 1:-1] = upper
        after_down[..., -1] = after_up[..., -1] = reflected
    return (1 - first) * after_down[..., start - 1] + first * after_up[..., start + 1]
