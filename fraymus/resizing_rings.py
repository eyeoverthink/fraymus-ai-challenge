"""One-excitation trajectories carrying state across ring insertions and deletions."""

from typing import NamedTuple

import numpy as np

from .ring_dynamics import _gates, _ring_sweep, ring_hopping


class Trajectories(NamedTuple):
    ticks: np.ndarray
    visits: np.ndarray
    losses: np.ndarray
    transfers: int
    final_sizes: np.ndarray
    final_states: np.ndarray


def insertion_index(size, angle):
    """Index of the new site in the sorted prefix of rotation samples."""
    positions = np.remainder(np.arange(size + 1) * angle, 1.0)
    if np.any(positions[:-1] == positions[-1]):
        raise ValueError("The new site must be distinct")
    return int(np.count_nonzero(positions[:-1] < positions[-1]))


def insert_vacancy(states, position):
    """Embed states into the larger ring without repopulating the new site."""
    vacancy = np.zeros((*states.shape[:-1], 1), dtype=states.dtype)
    return np.concatenate((states[..., :position], vacancy, states[..., position:]), axis=-1)


def deletion_components(states, position):
    """Return the two unnormalized outcomes of the deletion channel."""
    remaining = np.concatenate((states[..., :position], states[..., position + 1:]), axis=-1)
    transferred = np.zeros_like(remaining)
    transferred[..., position % remaining.shape[-1]] = states[..., position]
    return remaining, transferred


def _resize_attempts(state, slots, sizes, insertions, births, losses, rng, carry):
    """Change the interior rings' sizes after an attempted jump."""
    total_transfers = 0
    before = slots.copy()
    slots[births] = np.minimum(slots[births] + 1, len(sizes) - 1)
    slots[losses] = np.maximum(slots[losses] - 1, 0)
    if not carry:
        attempted = births | losses
        counts = sizes[slots[attempted], None]
        state[attempted] = np.where(np.arange(state.shape[1]) < counts, 1 / np.sqrt(counts), 0)
        return total_transfers
    for slot in np.unique(before[before != slots]):
        size = sizes[slot]
        grown = np.flatnonzero((before == slot) & (slots > before))
        if grown.size:
            state[grown, :size + 1] = insert_vacancy(state[grown, :size], insertions[slot])
        shrunk = np.flatnonzero((before == slot) & (slots < before))
        if shrunk.size:
            remaining, transferred = deletion_components(state[shrunk, :size], insertions[slot - 1])
            transfer_probability = np.sum(np.abs(transferred)**2, axis=1)
            transfer = rng.random(shrunk.size) < transfer_probability
            outcome = np.where(transfer[:, None], transferred, remaining)
            state[shrunk, :size - 1] = outcome / np.linalg.norm(outcome, axis=1)[:, None]
            state[shrunk, size - 1] = 0
            total_transfers += np.count_nonzero(transfer)
    return total_transfers


def simulate_sizes(sizes, angle, *, insertion_angle, dt, growth_rate, loss_rate,
                   contacts, contact_width, walkers, burn_steps, sample_steps, rng,
                   carry=True):
    """Simulate independent trajectories and tally residence in a reflected size window.

    Each tick either attempts growth or evolves and measures local loss.
    A rejected boundary jump still ends the visit and resamples the contact.
    The uniform-hopping control may use a different angle for site insertion.
    """
    sizes = np.asarray(sizes)
    if (sizes.ndim != 1 or not sizes.size or sizes[0] < 3
            or not np.issubdtype(sizes.dtype, np.integer) or np.any(np.diff(sizes) != 1)):
        raise ValueError("Expected consecutive integer ring sizes of at least three")
    if not (dt > 0 and growth_rate > 0 and loss_rate >= 0 and walkers > 0
            and burn_steps >= 0 and sample_steps > 0 and 1 <= contact_width <= sizes[0]):
        raise ValueError("Invalid bath, trajectory, or time parameters")
    contacts = np.asarray(contacts)
    if contacts.ndim != 1 or not contacts.size or np.any((contacts < 0) | (contacts >= 1)):
        raise ValueError("Contact fractions must belong to [0, 1)")

    max_size = sizes[-1]
    coordinates = np.arange(max_size)
    insertions = tuple(insertion_index(size, insertion_angle) for size in sizes[:-1])
    hopping = np.zeros((len(sizes), max_size - 1))
    closing = np.empty(len(sizes))
    for slot, size in enumerate(sizes):
        links = ring_hopping(size, angle)
        hopping[slot, :size - 1], closing[slot] = links[:-1], links[-1]
    even = _gates(hopping[:, ::2], dt / 2)
    odd = _gates(hopping[:, 1::2], dt / 2)
    seam = _gates(closing, dt)
    offsets = (sizes[:, None] * contacts).astype(int)
    patches = (offsets[:, :, None] + np.arange(contact_width)) % sizes[:, None, None]
    growth_tick = -np.expm1(-growth_rate * dt)
    loss_tick = -np.expm1(-loss_rate * dt)
    loss_survival = np.exp(-loss_rate * dt / 2)

    walkers_index = np.arange(walkers)
    slots = np.full(walkers, len(sizes) // 2, dtype=int)
    counts = sizes[slots, None]
    state = np.where(coordinates < counts, 1 / np.sqrt(counts), 0).astype(complex)
    contact = rng.integers(len(contacts), size=walkers)
    ticks = np.zeros((walkers, len(sizes)), dtype=int)
    visits = np.zeros_like(ticks)
    losses = np.zeros_like(ticks)
    transfers = 0
    for step in range(burn_steps + sample_steps):
        collecting = step >= burn_steps
        if collecting:
            ticks[walkers_index, slots] += 1
        births = rng.random(walkers) < growth_tick
        active = np.flatnonzero(~births)
        bath_jumps = np.zeros(walkers, dtype=bool)
        if active.size:
            active_slots = slots[active]
            wave = state[active]
            _ring_sweep(wave, sizes[active_slots] - 1,
                        tuple(gate[active_slots] for gate in even),
                        tuple(gate[active_slots] for gate in odd),
                        tuple(gate[active_slots] for gate in seam))
            sink = patches[active_slots, contact[active]]
            row = np.arange(len(active))[:, None]
            patch_state = wave[row, sink]
            probability = loss_tick * np.sum(np.abs(patch_state)**2, axis=1)
            clicks = rng.random(len(active)) < probability
            wave[row, sink] = loss_survival * patch_state
            if np.any(clicks):
                wave[clicks] = 0
                wave[row[clicks], sink[clicks]] = patch_state[clicks]
            wave /= np.linalg.norm(wave, axis=1)[:, None]
            state[active] = wave
            bath_jumps[active] = clicks
        attempted = births | bath_jumps
        if np.any(attempted):
            if collecting:
                visits[attempted, slots[attempted]] += 1
                losses[bath_jumps, slots[bath_jumps]] += 1
            moved = _resize_attempts(state, slots, sizes, insertions, births, bath_jumps, rng, carry)
            if collecting:
                transfers += moved
            contact[attempted] = rng.integers(len(contacts), size=np.count_nonzero(attempted))
    return Trajectories(ticks, visits, losses, int(transfers), sizes[slots], state)
