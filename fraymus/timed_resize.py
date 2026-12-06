"""Time-dependent proposal bounds and mechanical evolution between bath jumps."""

import numpy as np

from .growth_front import relaxed_ring


def bath_factor_bounds(baths):
    """Bound each directional sum over reservoirs on the whole energy axis."""
    scale = max(max(bath.width, bath.temperature) for bath in baths)
    centers = [energy for bath in baths for energy in (bath.center, bath.chemical_potential)]
    edges = np.linspace(min(centers) - 8 * scale, max(centers) + 8 * scale, 257)
    lower, upper = np.r_[-np.inf, edges], np.r_[edges, np.inf]
    growth, loss = np.zeros_like(lower), np.zeros_like(lower)
    for bath in baths:
        nearest = np.clip(bath.center, lower, upper)
        lorentz = bath.strength / (1 + ((nearest - bath.center) / bath.width)**2)
        occupied = np.exp(-np.logaddexp(0, (lower - bath.chemical_potential) / bath.temperature))
        empty = np.exp(-np.logaddexp(0, (bath.chemical_potential - upper) / bath.temperature))
        growth += lorentz * occupied
        loss += lorentz * empty
    return float(growth.max()), float(loss.max())


def resize_proposal_bounds(size, first, last, growth_factor, loss_factor):
    """Growth bound and total bound for all removal proposals combined."""
    upward = 2 * growth_factor / size if size < last else 0.0
    downward = 2 * loss_factor / (size - 1) if size > first else 0.0
    return upward, downward


def relax_during_hold(state, elapsed, mobility, stiffness):
    """Advance the mechanics while leaving ring labels and source clocks intact."""
    if elapsed == 0 or mobility == 0:
        return state
    ring = relaxed_ring(state.ring.coordinates, mobility * elapsed, stiffness, state.ring.insertion)
    return state._replace(ring=ring)


def sample_timed_jump(remaining, growth_bound, loss_bound, rng, evaluate):
    """Return elapsed time, accepted state or None, and the proposal count."""
    total = growth_bound + loss_bound
    if total == 0:
        return remaining, None, 0
    elapsed, trials = 0.0, 0
    while True:
        wait, direction = rng.random(2)
        elapsed += -np.log1p(-wait) / total
        if elapsed >= remaining:
            return remaining, None, trials
        growth = direction < growth_bound / total
        actual, bound, target = evaluate(elapsed, growth)
        trials += 1
        if not 0 <= actual <= bound * (1 + 1e-11):
            raise ValueError("Timed resize rate falls outside its proposal bound")
        if rng.random() * bound < actual:
            return elapsed, target, trials
