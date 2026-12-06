"""v64: audit microscopic resize rates and make a held-out transport prediction."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import SITE_COST, TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import GRID, TIME, candidate_link
from examples.v58_finite_thermalization import destination_rates, resolved_walk
from examples.v59_reset_sweep import BOOTSTRAPS, _interval, cached_spectrum
from examples.v60_wide_windows import GEOMETRY_SPECS, RADIUS, START_OFFSET
from examples.v61_arrival_retention import GEOMETRY_KEYS, PRIMARY_GEOMETRY
from examples.v62_approach_edges import CENTERS, PLACEBO_OFFSET, SAFETY_HORIZON
from examples.v63_transport_decomposition import FRESH_SEEDS, JUMP_BUDGET
from fraymus.growth_front import GrowthRing, deposition_history, grow_rings
from fraymus.live_growth import LiveRing, birth, initialize_ring, loss
from fraymus.reservoir_rates import Link, Reservoir, canonical, reservoir_rates, shifted_loss_spectrum
from fraymus.transport import JumpKernel, count_jumps, first_passage


HOLDOUT = max(CENTERS) + 2 * PLACEBO_OFFSET
CAPTURE_SEEDS = 4
CAPTURE_JUMPS = (16, 64)
CAPTURE_SEED, HELDOUT_SEED, BOOTSTRAP_SEED = 6401, 6402, 6403
MAX_GAP_ERROR = 0.10
EQUILIBRIUM_TOLERANCE = 1e-12
CANONICAL_NODES = 48
CANONICAL_TOLERANCE = 0.005
NAMES = ("center", "geometry", "radial_step", "width")
COUNTERFACTUALS = ("driven", "align_spectra", "align_chemical", "align_both", "omit_elastic", "newest_only")


def output_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def stream_rows(path):
    with path.open(encoding="utf-8") as source:
        for line in source:
            yield json.loads(line)


def run_jobs(jobs, worker, path, workers, label):
    temporary = path.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as stream, ProcessPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(worker, job) for job in jobs]
        for index, result in enumerate(as_completed(pending), 1):
            stream.write(json.dumps(result.result(), allow_nan=False) + "\n")
            if index % 20 == 0 or index == len(jobs):
                stream.flush()
                print(f"Completed {index}/{len(jobs)} {label}.", flush=True)
    temporary.replace(path)


def prepare_rings(sizes):
    maximum = max(sizes)
    histories = {}
    for _, angle, advance in GEOMETRY_SPECS:
        key = angle, advance
        if key not in histories:
            phases = (deposition_history(maximum, advance) if angle is None else
                      np.remainder(np.arange(maximum) * angle, 1))
            history = grow_rings(phases, TIME, STIFFNESS)
            histories[key] = phases, {size: initialize_ring(history, phases, size) for size in sizes}
    return histories


def pack_state(state):
    ring = state.ring
    return {"coordinates": ring.coordinates.tolist(), "gaps": ring.gaps.tolist(), "energy": float(ring.energy),
            "insertion": int(ring.insertion), "birth_ranks": state.birth_ranks.tolist(),
            "source_phases": state.source_phases.tolist(), "deposit_ticks": state.deposit_ticks.tolist(),
            "tick": int(state.tick)}


def unpack_state(record):
    ring = GrowthRing(np.array(record["coordinates"]), np.array(record["gaps"]), record["energy"], record["insertion"])
    return LiveRing(ring, *(np.array(record[name]) for name in ("birth_ranks", "source_phases", "deposit_ticks")),
                    record["tick"])


def equilibrium_metrics(link, bath, lower_energy, upper_energy):
    """Check paired frozen-link ratios and grand-canonical probability fluxes."""
    rates = reservoir_rates(link, (bath,))
    active = (rates.growth > 0) & (rates.loss > 0)
    ratio_residual = (np.log(rates.growth[active]) - np.log(rates.loss[active])
                      + (link.energies[active] - bath.chemical_potential) / bath.temperature)
    zero = min(float(np.min(lower_energy)), float(np.min(upper_energy)))
    p_low = np.exp(-(lower_energy - zero) / bath.temperature)
    p_high = np.exp(-(upper_energy - zero) / bath.temperature)
    forward = p_low[:, None] * rates.growth
    reverse = p_high[None, :] * rates.loss
    scale = float(np.maximum(forward, reverse).max())
    return {"active_pairs": int(active.sum()), "max_log_ratio_error": float(np.max(np.abs(ratio_residual))),
            "relative_flux_error": float(np.max(np.abs(forward - reverse)) / scale)}


def equilibrium_gate(output):
    histories = prepare_rings((24, 32))
    checks = []
    for label, angle, advance in GEOMETRY_SPECS:
        uniform = label == UNIFORM
        spectra = cached_spectrum(uniform)
        phases, prepared = histories[angle, advance]
        for n, state in prepared.items():
            target = birth(state, phases, angle, advance, TIME, STIFFNESS, GRID, running=True)
            low, high = spectra(state), spectra(target)
            link = candidate_link(state, target, low, high, target.ring.insertion, uniform)
            undo = loss(target, TIME, STIFFNESS, slot=target.ring.insertion)
            difference = float(n * np.linalg.norm(state.ring.gaps - undo.ring.gaps) / np.sqrt(n))
            for width in WIDTHS:
                bath = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, width)
                energies = [s.energies + x.ring.energy * (not uniform) for x, s in ((state, low), (target, high))]
                result = equilibrium_metrics(link, bath, *energies)
                checks.append({"geometry": label, "radial_step": advance, "size": n, "width": width,
                               "live_round_trip_gap_rms": difference, **result})
    output_json(output / "fraymus_v64_equilibrium.json", checks)
    if any(max(row["max_log_ratio_error"], row["relative_flux_error"]) > EQUILIBRIUM_TOLERANCE for row in checks):
        raise RuntimeError("The reversible one-bath benchmark missed its tolerance")
    print(f"Verified {len(checks)} frozen-link detailed-balance cases.", flush=True)


def capture_job(job):
    center, label, angle, advance, width, phases, initial, seed = job
    rng = np.random.default_rng([CAPTURE_SEED, seed])
    snapshots = []

    def observe(state, spectrum, level, jumps):
        if jumps in CAPTURE_JUMPS and center < len(state.birth_ranks) < center + RADIUS:
            snapshots.append({"jump": jumps, "level": level, "level_energy": float(spectrum.energies[level]),
                              "state": pack_state(state)})

    def stop(size, time, jumps):
        return size == center or jumps >= CAPTURE_JUMPS[-1]

    path = resolved_walk(initial, phases, angle, advance, label == UNIFORM, width, rng, all_sites=True,
                         reset_rate=0.0, spectrum_for=cached_spectrum(label == UNIFORM),
                         window=(center - RADIUS, center + RADIUS), horizon=SAFETY_HORIZON,
                         stop_at_jump=stop, observe_jump=observe)
    return {"center": center, "geometry": label, "radial_step": advance, "width": width, "replicate": seed,
            "path": path, "snapshots": snapshots}


def capture_paths(output, workers):
    equilibrium_gate(output)
    histories = prepare_rings(tuple(center + START_OFFSET for center in CENTERS))
    jobs = [(center, label, angle, advance, width, phases, prepared[center + START_OFFSET], seed)
            for seed in range(CAPTURE_SEEDS) for width in WIDTHS for label, angle, advance in GEOMETRY_SPECS
            for phases, prepared in (histories[angle, advance],) for center in CENTERS]
    run_jobs(jobs, capture_job, output / "fraymus_v64_captures.jsonl", workers, "capture walks")


def directional_totals(link, baths, *, growth):
    rates = reservoir_rates(link, baths)
    return rates.growth.sum(axis=1) if growth else rates.loss.sum(axis=0)


def level_rates(link, baths, mechanical, level, *, growth):
    """Alternate bath factors on the original phased transition strengths."""
    selection = (level, slice(None)) if growth else (slice(None), level)
    source = Link(link.energies[selection], link.overlap_squared[selection])
    spectra = tuple(bath._replace(center=SITE_COST) for bath in baths)
    chemical = tuple(bath._replace(chemical_potential=SITE_COST) for bath in baths)
    aligned = tuple(bath._replace(center=SITE_COST) for bath in chemical)
    choices = ((source, spectra), (source, chemical), (source, aligned),
               (Link(source.energies - mechanical, source.overlap_squared), baths))
    field = "growth" if growth else "loss"
    alternatives = [float(getattr(reservoir_rates(edge, group), field).sum()) for edge, group in choices]
    components = [float(getattr(reservoir_rates(source, (bath,)), field).sum()) for bath in baths]
    return np.array(alternatives), np.array(components)


def canonical_nodes(energies, weights, count, level):
    """Use equal-probability midpoints and include the exact observed mode."""
    if count is None or count >= len(weights):
        return np.arange(len(weights)), weights
    order = np.argsort(energies, kind="stable")
    indices = order[np.searchsorted(np.cumsum(weights[order]), (np.arange(count) + 0.5) / count)]
    levels, multiplicity = np.unique(indices, return_counts=True)
    probabilities = multiplicity / count
    if level is not None and level not in levels:
        index = np.searchsorted(levels, level)
        levels = np.insert(levels, index, level)
        probabilities = np.insert(probabilities, index, 0.0)
    return levels, probabilities


def scale_link(link, mechanical, scale):
    """Change the bath's transition energies at fixed matrix elements."""
    return link if scale == 1.0 or mechanical == 0.0 else Link(
        link.energies + (scale - 1.0) * mechanical, link.overlap_squared)


def rate_ledger(state, phases, angle, advance, uniform, widths, level=None, nodes=CANONICAL_NODES,
                scales=(1.0,), measure_detuning=False):
    """Accumulate all deletion channels and average conditional jump probabilities."""
    spectra = cached_spectrum(uniform)
    src = spectra(state)
    n = len(src.energies)
    thermal, _ = canonical(src.energies, TEMPERATURE)
    levels, selected_weights = canonical_nodes(src.energies, thermal, nodes, level)
    grown = birth(state, phases, angle, advance, TIME, STIFFNESS, GRID, running=True)
    bigger = spectra(grown)
    growth_link = candidate_link(state, grown, src, bigger, grown.ring.insertion, uniform, lower_levels=levels)
    choices = [(width, scale, biased_reservoirs(width)) for width in widths for scale in scales]
    step = 0.0 if uniform else grown.ring.energy - state.ring.energy
    growth = np.stack([directional_totals(scale_link(growth_link, step, scale), baths, growth=True)
                       for _, scale, baths in choices])
    down = np.zeros_like(growth)
    if measure_detuning:
        if scales != (0.0, 1.0) or level is not None:
            raise ValueError("Detuning measurement requires both elastic endpoints and a canonical source")
        spectral_loss = np.zeros((len(widths), len(levels)))
    if level is not None:
        if len(choices) != 1 or scales != (1.0,):
            raise ValueError("An observed source level belongs to a single capture bath")
        selected = int(np.searchsorted(levels, level))
        baths = choices[0][2]
        up_alternatives, up_components = level_rates(growth_link, baths, step, selected, growth=True)
        grow_resolved = destination_rates(state, grown, src, bigger, grown.ring.insertion, level, baths,
                                          growth=True, uniform=uniform)
        growth_error = abs(float(grow_resolved.sum()) - float(growth[0, selected]))
        slot_loss = np.empty(n)
        loss_alternatives, loss_components = np.zeros(4), np.zeros(2)
        newest = int(np.argmax(state.birth_ranks))
    for slot in range(n):
        smaller = loss(state, TIME, STIFFNESS, slot=slot)
        low = spectra(smaller)
        edge = candidate_link(smaller, state, low, src, slot, uniform, upper_levels=levels)
        step = 0.0 if uniform else state.ring.energy - smaller.ring.energy
        for index, (_, scale, baths) in enumerate(choices):
            vector = directional_totals(scale_link(edge, step, scale), baths, growth=False)
            down[index] += vector
            if measure_detuning and scale == 0.0:
                spectral_loss[index // 2] += (vector if step == 0 else
                    shifted_loss_spectrum(scale_link(edge, step, 0.0), edge.energies, baths).sum(axis=0))
        if level is not None:
            slot_loss[slot] = vector[selected]
            alternatives, components = level_rates(edge, choices[0][2], step, selected, growth=False)
            loss_alternatives += alternatives
            loss_components += components
            if slot == newest:
                newest_resolved = destination_rates(smaller, state, low, src, slot, level, choices[0][2],
                                                    growth=False, uniform=uniform)
                newest_error = abs(float(newest_resolved.sum()) - float(slot_loss[slot]))
    down /= n
    canonical_up = (growth / (growth + down)) @ selected_weights
    if scales != (1.0,):
        result = {"size": n, "canonical_nodes": nodes, "scale_probabilities": [
            {"width": width, "scale": scale, "up_probability": float(p)}
            for (width, scale, _), p in zip(choices, canonical_up)]}
        if measure_detuning:
            detuning = np.log((spectral_loss @ selected_weights / n) / (down[::2] @ selected_weights))
            result["loss_detuning"] = dict(zip(map(str, widths), detuning.tolist()))
        return result
    result = {"size": n, "canonical_up": dict(zip(map(str, widths), canonical_up.tolist())), "canonical_nodes": nodes}
    if level is None:
        return result
    g, d = float(growth[0, selected]), float(down[0, selected])
    actual_rates = np.column_stack((np.r_[g, up_alternatives, g],
                                    np.r_[d, loss_alternatives / n, slot_loss[newest]]))
    components = np.column_stack((up_components, loss_components / n))
    residual = max(growth_error, newest_error, float(np.max(np.abs(components.sum(axis=0) - [g, d]))))
    if residual > 1e-12 or abs(float(slot_loss.mean()) - d) > 1e-12:
        raise ValueError("The rate ledger disagrees with the resolved simulator or the sum of its channels")
    return {**result, "level_energy": float(src.energies[level]), "grow_loss": dict(zip(COUNTERFACTUALS, actual_rates.tolist())),
            "slot_losses": slot_loss.tolist(), "newest_slot": newest, "bath_components": components.tolist(),
            "rate_check_error": residual}


def audit_job(job):
    label, angle, advance, phases, state, widths, source, nodes = job
    level = None if source is None else source["level"]
    result = rate_ledger(state, phases, angle, advance, label == UNIFORM, widths, level, nodes)
    result.update(geometry=label, radial_step=advance)
    if source is None:
        return {**result, "cohort": "prepared"}
    if abs(source["level_energy"] - result["level_energy"]) > 1e-12:
        raise ValueError("Recovered source level differs from the captured excitation")
    return {**result, **source, "cohort": "carried"}


def audit_rates(output, workers, nodes, *, exact_check=False):
    captures = list(stream_rows(output / "fraymus_v64_captures.jsonl"))
    expected = {(center, *geometry, width, seed) for center in CENTERS for geometry in GEOMETRY_KEYS
                for width in WIDTHS for seed in range(CAPTURE_SEEDS)}
    specs = {(label, advance): angle for label, angle, advance in GEOMETRY_SPECS}
    # Live births derive phases from source history. The prepared references need deposition histories.
    needed = defaultdict(set)
    onboard = []
    actual_groups = [tuple(row[key] for key in (*NAMES, "replicate")) for row in captures]
    if len(actual_groups) != len(expected) or set(actual_groups) != expected:
        raise ValueError("Incomplete or duplicated capture paths")
    for row in captures:
        label, advance, width = row["geometry"], row["radial_step"], row["width"]
        for capture in row["snapshots"]:
            state = unpack_state(capture["state"])
            size = len(state.birth_ranks)
            needed[label, advance, size].add(width)
            source = {key: row[key] for key in (*NAMES, "replicate")}
            source.update({key: capture[key] for key in ("jump", "level", "level_energy")})
            onboard.append((label, specs[label, advance], advance, state, width, source))
    for label, advance in GEOMETRY_KEYS:
        for offset in range(1, RADIUS):
            needed[label, advance, HOLDOUT + offset].update(WIDTHS)
    histories = prepare_rings(tuple(sorted({key[-1] for key in needed})))
    jobs = []
    for (label, advance, size), widths in sorted(needed.items()):
        angle = specs[label, advance]
        phases, states = histories[angle, advance]
        jobs.append((label, angle, advance, phases, states[size], tuple(sorted(widths)), None, nodes))
    for label, angle, advance, state, width, source in onboard:
        phases, _ = histories[angle, advance]
        jobs.append((label, angle, advance, phases, state, (width,), source, nodes))
    if exact_check:
        reference = [job[:-1] + (None,) for job in jobs if job[-2] is None
                     and len(job[4].birth_ranks) == HOLDOUT + START_OFFSET]
        for width in WIDTHS:
            candidates = [job for job in jobs if job[-2] is not None
                          and job[-2]["center"] == CENTERS[1] and job[-2]["width"] == width
                          and (job[0], job[2]) == PRIMARY_GEOMETRY]
            chosen = min(candidates, key=lambda job: (job[-2]["replicate"], job[-2]["jump"]))
            reference.append(chosen[:-1] + (None,))
        run_jobs(reference, audit_job, output / "fraymus_v64_exact_checks.jsonl", workers, "exact comparison cases")
        return
    run_jobs(jobs, audit_job, output / "fraymus_v64_rates.jsonl", workers, "rate ledgers")


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def log_odds(probability):
    return np.log(probability / (1 - probability))


def rate_effects(row, prepared_up):
    driven, spectra, chemical, aligned, elastic, newest = (
        np.log(up / down) for up, down in (row["grow_loss"][key] for key in COUNTERFACTUALS))
    prepared = log_odds(prepared_up)
    thermal = log_odds(row["canonical_up"][str(row["width"])])
    growth, loss_rate = row["grow_loss"]["driven"]
    return {"driven": driven, "log_growth_rate": np.log(growth), "log_loss_rate": np.log(loss_rate),
            "prepared": prepared, "carry_excitation": driven - thermal,
            "carry_geometry": thermal - prepared, "history_shift": driven - prepared,
            "bath_spectral_centers": ((driven - spectra) + (chemical - aligned)) / 2,
            "bath_chemical_potentials": ((driven - chemical) + (spectra - aligned)) / 2,
            "elastic_energy_change": driven - elastic, "all_site_vs_newest": driven - newest}


def forecast_profile(fresh, adjustment):
    first_up = fresh[str(START_OFFSET)]
    upward = np.zeros(RADIUS + 1)
    for offset in range(1, RADIUS):
        upward[offset] = log_odds(fresh[str(offset)]) + adjustment
    kernel = JumpKernel(np.asarray(first_up), upward, np.zeros_like(upward))
    return {"first_up": first_up, "up_by_offset": {str(n): float(1 / (1 + np.exp(-upward[n])))
                                                  for n in range(1, RADIUS)},
            "reach": float(first_passage(kernel, START_OFFSET, JUMP_BUDGET))}


def compare_canonical(output, rates):
    def key(row):
        preparation = (row["center"], row["width"], row["replicate"], row["jump"]) if row["cohort"] == "carried" else ()
        return row["geometry"], row["radial_step"], row["size"], *preparation

    chosen = {key(row): row for row in rates}
    cases = list(stream_rows(output / "fraymus_v64_exact_checks.jsonl"))
    prefix = output / "fraymus_v64_exact_prefix.jsonl"
    if prefix.exists():
        cases.extend(stream_rows(prefix))
    measurements = []
    for reference in cases:
        current = chosen[key(reference)]
        for width, exact in reference["canonical_up"].items():
            estimate = current["canonical_up"][width]
            measurements.append({"geometry": reference["geometry"], "radial_step": reference["radial_step"],
                                 "size": reference["size"], "width": float(width), "cohort": reference["cohort"],
                                 "exact": exact, "estimate": estimate, "absolute_error": abs(exact - estimate)})
    worst = max(row["absolute_error"] for row in measurements)
    result = {"estimated_nodes": rates[0]["canonical_nodes"], "max_absolute_error": worst,
              "tolerance": CANONICAL_TOLERANCE, "passes": worst <= CANONICAL_TOLERANCE, "comparisons": measurements}
    output_json(output / "fraymus_v64_canonical_check.json", result)
    if not result["passes"]:
        raise ValueError(f"Canonical quadrature maximum error {worst:.6g} exceeds {CANONICAL_TOLERANCE:g}")
    return result


def save_prediction(output):
    rates = output / "fraymus_v64_rates.jsonl"
    ledgers = list(stream_rows(rates))
    check = compare_canonical(output, ledgers)
    prepared, carried = {}, []
    for row in ledgers:
        if row["cohort"] == "prepared":
            for width, value in row["canonical_up"].items():
                key = row["geometry"], row["radial_step"], float(width), row["size"]
                if key in prepared:
                    raise ValueError("Duplicated prepared reference rate")
                prepared[key] = value
        else:
            carried.append(row)

    seed_values = defaultdict(list)
    seen = set()
    for row in carried:
        key = tuple(row[name] for name in (*NAMES, "replicate"))
        key_jump = *key, row["jump"]
        if key_jump in seen:
            raise ValueError("Duplicated carried rate")
        seen.add(key_jump)
        fresh = prepared[(*key[1:4], row["size"])]
        seed_values[key].append(rate_effects(row, fresh))
    effect_names = tuple(next(iter(seed_values.values()))[0])

    predictions, training = [], []
    for geometry in GEOMETRY_KEYS:
        for width in WIDTHS:
            center_means, coverage = [], []
            for center in CENTERS:
                groups = [seed_values[center, *geometry, width, seed] for seed in range(CAPTURE_SEEDS)
                          if (center, *geometry, width, seed) in seed_values]
                if not groups:
                    raise ValueError(f"No carried rates for {center}, {geometry}, width {width}")
                seed_means = [[np.mean([row[effect] for row in group]) for effect in effect_names] for group in groups]
                mean = np.mean(seed_means, axis=0)
                center_means.append(mean)
                coverage.append({"center": center, "seeds": len(groups), "captures": sum(map(len, groups)),
                                 "mean_log_odds": dict(zip(effect_names, mean.tolist()))})
            effects = dict(zip(effect_names, np.mean(center_means, axis=0).tolist()))
            field = {"geometry": geometry[0], "radial_step": geometry[1], "width": width}
            training.append({**field, "mean_log_odds": effects, "coverage": coverage})
            fresh = {str(offset): prepared[(*geometry, width, HOLDOUT + offset)] for offset in range(1, RADIUS)}
            predictions.append({**field, "prepared_only": forecast_profile(fresh, 0.0),
                                "history_adjusted": forecast_profile(fresh, effects["history_shift"])})

    gaps, rate_contrasts = [], []
    for width in WIDTHS:
        group = [row for row in predictions if row["width"] == width]
        primary = next(row for row in group if (row["geometry"], row["radial_step"]) == PRIMARY_GEOMETRY)
        gaps.append({"width": width, **{name: float(np.mean([row[name]["reach"] for row in group if row is not primary])
                                                    - primary[name]["reach"])
                                      for name in ("prepared_only", "history_adjusted")}})
        group = [row for row in training if row["width"] == width]
        primary = next(row for row in group if (row["geometry"], row["radial_step"]) == PRIMARY_GEOMETRY)
        rate_contrasts.append({"width": width, "primary_minus_controls_log_odds": {
            key: float(primary["mean_log_odds"][key] - np.mean([row["mean_log_odds"][key]
                                                              for row in group if row is not primary]))
            for key in effect_names}})
    report = {"heldout_center": HOLDOUT, "training_centers": CENTERS, "jump_budget": JUMP_BUDGET,
              "start_offset": START_OFFSET, "radius": RADIUS, "capture_checkpoints": CAPTURE_JUMPS,
              "capture_seed": CAPTURE_SEED, "heldout_seed": HELDOUT_SEED, "heldout_seeds_per_group": FRESH_SEEDS,
              "maximum_gap_error": MAX_GAP_ERROR, "primary_predictor": "history_adjusted",
              "rate_ledger_sha256": sha256(rates), "carried_snapshots": len(carried),
              "canonical_nodes": check["estimated_nodes"], "maximum_canonical_error": check["max_absolute_error"],
              "prepared_rate_profiles": len(prepared), "training": training, "rate_contrasts": rate_contrasts,
              "predictions": predictions, "predicted_gaps": gaps}
    path = output / "fraymus_v64_prediction.json"
    output_json(path, report)
    print(f"Saved held-out prediction for {HOLDOUT} ({sha256(path)}).", flush=True)


def heldout_job(job):
    label, angle, advance, width, phases, initial, seed, forecast = job
    uniform = label == UNIFORM
    rng = np.random.default_rng([HELDOUT_SEED, seed])

    def stop(size, time, jumps):
        return size == HOLDOUT or jumps >= JUMP_BUDGET

    path = resolved_walk(initial, phases, angle, advance, uniform, width, rng, all_sites=True,
                         reset_rate=0.0, spectrum_for=cached_spectrum(uniform),
                         window=(HOLDOUT - RADIUS, HOLDOUT + RADIUS), horizon=SAFETY_HORIZON, stop_at_jump=stop)
    return {"center": HOLDOUT, "geometry": label, "radial_step": advance, "width": width, "replicate": seed,
            "prediction_sha256": forecast, "path": path}


def run_heldout(output, workers):
    path = output / "fraymus_v64_prediction.json"
    prediction = json.loads(path.read_text(encoding="utf-8"))
    if (prediction["heldout_center"] != HOLDOUT or prediction["jump_budget"] != JUMP_BUDGET
            or prediction["rate_ledger_sha256"] != sha256(output / "fraymus_v64_rates.jsonl")):
        raise ValueError("The held-out forecast or its rate ledger has changed")
    forecast = sha256(path)
    histories = prepare_rings((HOLDOUT + START_OFFSET,))
    jobs = [(label, angle, advance, width, phases, prepared[HOLDOUT + START_OFFSET], seed, forecast)
            for seed in range(FRESH_SEEDS) for label, angle, advance in GEOMETRY_SPECS
            for phases, prepared in (histories[angle, advance],) for width in WIDTHS]
    run_jobs(jobs, heldout_job, output / "fraymus_v64_heldout.jsonl", workers, "held-out walks")


def report_results(output):
    path = output / "fraymus_v64_prediction.json"
    prediction = json.loads(path.read_text(encoding="utf-8"))
    forecast = sha256(path)
    groups = defaultdict(dict)
    for row in stream_rows(output / "fraymus_v64_heldout.jsonl"):
        key = row["geometry"], row["radial_step"], row["width"]
        seed = row["replicate"]
        if row["prediction_sha256"] != forecast or row["center"] != HOLDOUT or seed in groups[key]:
            raise ValueError("Held-out archive must use the saved prediction with unique seeds")
        positions = np.asarray(row["path"]["sizes"]) - HOLDOUT
        groups[key][seed] = count_jumps(positions, START_OFFSET, RADIUS, JUMP_BUDGET)
    draws = np.random.default_rng(BOOTSTRAP_SEED).integers(FRESH_SEEDS, size=(BOOTSTRAPS, FRESH_SEEDS))
    outcomes = []
    for gap in prediction["predicted_gaps"]:
        width = gap["width"]
        estimates, samples, details = {}, {}, []
        for geometry in GEOMETRY_KEYS:
            batch = groups.pop((*geometry, width), {})
            if sorted(batch) != list(range(FRESH_SEEDS)):
                raise ValueError("Incomplete held-out cohort")
            counts, hits = zip(*(batch[seed] for seed in range(FRESH_SEEDS)))
            hits = np.asarray(hits)
            if not np.isfinite(hits).all():
                raise ValueError("A held-out path ended before resolving the 128-jump endpoint")
            estimates[geometry] = float(hits.mean())
            samples[geometry] = hits[draws].mean(axis=1)
            model = next(row for row in prediction["predictions"]
                         if (row["geometry"], row["radial_step"], row["width"]) == (*geometry, width))
            pooled = np.sum(counts, axis=0)[:-1]
            sizes = pooled[:, :2, :].sum(axis=(1, 2))
            observed_up = int(pooled[:, :, 1].sum())
            forecast_up = sum(sizes[n] * model["history_adjusted"]["up_by_offset"][str(n)] for n in range(1, RADIUS))
            forecast_up += pooled[:, 2, :].sum() * model["history_adjusted"]["first_up"]
            details.append({"geometry": geometry[0], "radial_step": geometry[1], "reached": int(hits.sum()),
                            "observed_reach": estimates[geometry], "observed_up": float(observed_up / pooled.sum()),
                            "predicted_up_on_observed_sizes": float(forecast_up / pooled.sum()),
                            "predicted_reach": {name: model[name]["reach"] for name in ("history_adjusted", "prepared_only")}})
        observed = float(np.mean([v for k, v in estimates.items() if k != PRIMARY_GEOMETRY])
                         - estimates[PRIMARY_GEOMETRY])
        interval = _interval(np.mean([v for k, v in samples.items() if k != PRIMARY_GEOMETRY], axis=0)
                             - samples[PRIMARY_GEOMETRY])
        expected = gap["history_adjusted"]
        outcome = {"width": width, "observed_gap": observed, "observed_gap_interval": interval,
                   "predicted_gap": expected, "prepared_only_gap": gap["prepared_only"],
                   "prediction_error": expected - observed,
                   "passes": (observed * expected > 0 and abs(expected - observed) <= MAX_GAP_ERROR
                              and interval[0] <= expected <= interval[1]), "groups": details}
        outcomes.append(outcome)
        print(f"Width {width}: predicted {expected:+.3f}, observed {observed:+.3f}, passes {outcome['passes']}.",
              flush=True)
    if groups:
        raise ValueError("Unexpected held-out conditions")
    report = {"prediction_sha256": forecast, "heldout_center": HOLDOUT, "outcomes": outcomes}
    output_json(output / "fraymus_v64_results.json", report)
    draw_summary(prediction, report, output)


def draw_summary(prediction, report, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, len(WIDTHS), figsize=(12, 7.5), sharey="row", layout="constrained")
    labels = ("Autonomous", "Uniform hopping", "Golden deposition", "Alternate rotation", "Near-golden front")
    drivers = ("carry_geometry", "carry_excitation", "bath_spectral_centers", "bath_chemical_potentials",
               "elastic_energy_change", "all_site_vs_newest")
    driver_labels = ("Geometry history", "Carried excitation", "Spectral centers", "Chemical potentials",
                     "Elastic energy", "All sites vs newest")
    for column, row in enumerate(report["outcomes"]):
        top, bottom = axes[:, column]
        x = np.arange(len(labels))
        for name, field, offset, color in (("Observed", None, -0.18, "#254766"),
                                            ("History-adjusted forecast", "history_adjusted", 0, "#ac4e2f"),
                                            ("Prepared-only forecast", "prepared_only", 0.18, "#557857")):
            values = [g["observed_reach"] if field is None else g["predicted_reach"][field] for g in row["groups"]]
            top.plot(x + offset, values, "o", label=name, color=color)
        top.set(title=f"Bath half-width {row['width']:g}", ylim=(0, 1), xticks=x, xticklabels=labels)
        top.tick_params(axis="x", labelrotation=20)
        contrasts = next(r["primary_minus_controls_log_odds"] for r in prediction["rate_contrasts"]
                         if r["width"] == row["width"])
        bottom.bar(np.arange(len(drivers)), [contrasts[name] for name in drivers], width=0.56, color="#457589")
        bottom.axhline(0, color="0.6", linewidth=0.8)
        bottom.set(xticks=np.arange(len(drivers)), xticklabels=driver_labels)
        bottom.tick_params(axis="x", labelrotation=20)
        top.grid(axis="y", alpha=0.15)
        bottom.grid(axis="y", alpha=0.15)
    axes[0, 0].set_ylabel(f"Fraction reaching {HOLDOUT} by {JUMP_BUDGET} jumps")
    axes[1, 0].set_ylabel("Primary minus controls (upward log odds)")
    axes[0, -1].legend(fontsize=8)
    fig.suptitle("v64 — held-out first passage and rate changes on captured training states")
    fig.savefig(output / "fraymus_v64_rate_audit.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Independent worker processes")
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--stage", default="all",
                        choices=("all", "capture", "audit", "ledger", "exact-check", "prediction", "held-out", "report"))
    parser.add_argument("--canonical-nodes", type=int, default=CANONICAL_NODES)
    args = parser.parse_args()
    if args.canonical_nodes < 1:
        parser.error("--canonical-nodes must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "capture"):
        capture_paths(args.output, args.workers)
    if args.stage in ("all", "audit", "ledger"):
        audit_rates(args.output, args.workers, args.canonical_nodes)
    if args.stage in ("all", "audit", "exact-check"):
        audit_rates(args.output, args.workers, args.canonical_nodes, exact_check=True)
    if args.stage in ("all", "audit", "prediction"):
        save_prediction(args.output)
    if args.stage in ("all", "held-out"):
        run_heldout(args.output, args.workers)
    if args.stage in ("all", "report"):
        report_results(args.output)


if __name__ == "__main__":
    main()
