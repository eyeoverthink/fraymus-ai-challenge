"""Swap elastic insertion costs across the frozen v72 birth channels."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np

from examples.v46_reservoir import SITE_COST, WIDTHS, biased_reservoirs
from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import GRID, STIFFNESS, TIME, _spectrum
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256, stream_rows, unpack_state
from examples.v70_live_detuning import ANGLES, GEOMETRY_KEYS, digest, identity, read_json
from examples.v71_exact_resize import RATE_TOLERANCE, link_strength, target_solver
from examples.v72_channel_attribution import (
    artifact as v72_artifact, keys_for, load_inputs as v72_inputs, profile_path as v72_profiles,
)
from fraymus.live_growth import birth
from fraymus.ring_dynamics import bounded_gap_hopping


BOOTSTRAP_SEED = 7301
BOOTSTRAP_DRAWS = 6000
SIDES = ("prepared", "live")
BIRTH_CASES = ("pp", "lp", "pl", "ll", "zero")
COMPONENTS = ("birth", "cost", "geometry", "spectral", "occupation")


def artifact(output, suffix):
    return output / ("fraymus_v73_" + suffix)


def load_inputs(v70, v71, v72):
    states, upstream, previous, _ = v72_inputs(v70, v71)
    files = {label: v72_artifact(v72, f"{label}.json") for label in ("protocol", "results")}
    files["receipts"] = v72_artifact(v72, "receipts.jsonl")
    spec, result = read_json(files["protocol"]), read_json(files["results"])
    checks = {path.name: sha256(path) for path in files.values()}
    if (spec["inputs_sha256"] != previous or result["protocol_sha256"] != checks[files["protocol"].name]
            or result["receipts_sha256"] != checks[files["receipts"].name]):
        raise ValueError("v72 receipts or inputs no longer match their archived protocol")
    for geometry in GEOMETRY_KEYS:
        path = v72_profiles(v72, geometry)
        checks[path.name] = sha256(path)
        if checks[path.name] != result["profile_sha256"][path.name]:
            raise ValueError("A v72 per-mode rate profile changed")
    baseline = {}
    for receipt in stream_rows(files["receipts"]):
        key = (*identity(receipt), receipt["origin_scale"])
        if key in baseline:
            raise ValueError("A v72 checkpoint receipt repeats")
        baseline[key] = receipt
    if len(baseline) != len(states) or result["checkpoints"] != len(states):
        raise ValueError("The v73 checkpoint set differs from the v72 archive")
    for key, prediction, point in states:
        recorded = baseline.get((*key, prediction["scale"]))
        fresh, live = keys_for(key, point)
        if (recorded is None or recorded["checkpoint_sha256"] != prediction["checkpoint_sha256"]
                or tuple(recorded["prepared_key"]) != fresh or tuple(recorded["live_key"]) != live):
            raise ValueError("A frozen v73 checkpoint differs from its v72 receipt")
    return states, upstream, {**previous, "v72": checks}, baseline


def protocol(upstream, dependencies, banded):
    fields = ("new_centers", "widths", "primary_width", "elastic_scales", "geometries", "fresh_seeds", "checkpoint",
              "method", "reset_rate")
    return {**{key: upstream[key] for key in fields}, "inputs_sha256": dependencies,
            "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_draws": BOOTSTRAP_DRAWS,
            "target_solver": "symmetric banded" if banded else "dense",
            "birth_case_order": list(BIRTH_CASES), "mode_pairing": "v72 common canonical energy quantiles",
            "intervention": "transplant only the scalar shift of birth transition frequencies into either fixed ring",
            "loss_background": "average the two native v72 loss backgrounds at matched canonical energy quantiles",
            "recovery": "one minus squared residual geometry contribution divided by squared total birth contribution",
            "primary_rule": "report loss-adjusted insertion-cost recovery for both full-shift narrow primary cohorts",
            "width_test": "test negative narrow and positive wider gap correlations at 245 on each fixed full-shift cohort; "
                          "change only the birth-side bath width and retain both native deletion vectors"}


def occupied(energy, bath):
    delta = (energy - bath.chemical_potential) / bath.temperature
    weight = np.exp(-np.abs(delta))
    return np.where(delta >= 0, weight, 1.0) / (1.0 + weight)


def birth_cube(energies, weights, shifts, widths=WIDTHS):
    """Sum birth rates while assigning independent costs to filter and occupancy."""
    if len(shifts) != 2 or not widths:
        raise ValueError("The birth swap needs two costs and at least one bath width")
    energies_by_cost = {shift: energies + shift for shift in {*shifts, 0.0}}
    cost = {"p": shifts[0], "l": shifts[1]}
    states = {case: (0.0, 0.0) if case == "zero" else (cost[case[0]], cost[case[1]]) for case in BIRTH_CASES}
    requests = tuple(dict.fromkeys(states.values()))
    outputs = {width: {pair: np.zeros(energies.shape[0]) for pair in requests} for width in widths}
    baths = {width: biased_reservoirs(width) for width in widths}
    for index, reference in enumerate(baths[widths[0]]):
        population = {shift: weights * occupied(e, reference) for shift, e in energies_by_cost.items()}
        detuning_squared = {shift: (e - reference.center)**2 for shift, e in energies_by_cost.items()}
        for width in widths:
            bath = baths[width][index]
            filter_by_cost = {shift: bath.strength / (1 + d / bath.width**2) for shift, d in detuning_squared.items()}
            for spectral, occupation in requests:
                outputs[width][spectral, occupation] += (
                    filter_by_cost[spectral] * population[occupation]).sum(axis=1)
    return {width: {case: outputs[width][pair].tolist() for case, pair in states.items()} for width in widths}


def birth_link(state, phases, angle, step, uniform, banded):
    source = _spectrum(state, uniform, bounded_gap_hopping)
    grown = birth(state, phases, angle, step, TIME, STIFFNESS, GRID, running=True)
    target = target_solver(uniform, banded=banded)(grown)
    overlap = link_strength(source, target, grown.ring.insertion, state.ring.coordinates, uniform)
    energy = SITE_COST + target.energies[None, :] - source.energies[:, None]
    shift = 0.0 if uniform else float(grown.ring.energy - state.ring.energy)
    gap = float(len(state.birth_ranks) * state.ring.gaps[(grown.ring.insertion - 1) % len(state.birth_ranks)])
    return shift, gap, int(grown.ring.insertion), energy, overlap


# Each prepared profile is shared by several live rings of the same size.
_PREPARED_BIRTHS = {}


@lru_cache(maxsize=6)
def cached_prepared(tag):
    return birth_link(*_PREPARED_BIRTHS[tag])


def compute_job(job):
    prepared_key, live_key, prepared_args, live_args, spec_hash = job
    cache_key = spec_hash, prepared_key
    _PREPARED_BIRTHS[cache_key] = prepared_args
    prepared = cached_prepared(cache_key)
    live = birth_link(*live_args)
    costs = prepared[0], live[0]
    trace = {}
    for label, (_, gap, slot, energy, overlap) in zip(SIDES, (prepared, live)):
        trace[label] = {"insertion_gap": gap, "insertion_slot": slot, "rates": birth_cube(energy, overlap, costs)}
    return {"prepared_key": list(prepared_key), "live_key": list(live_key), "protocol_sha256": spec_hash,
            "costs": dict(zip(SIDES, costs)), **trace}


def jobs_for(rows, spec_hash, banded):
    histories = prepare_rings(tuple(sorted({point["size"] for _, _, point in rows})))
    tasks = {}
    for key, _, point in rows:
        _, label, step, _, _ = key
        prepared_key, live_key = keys_for(key, point)
        if live_key not in tasks:
            angle = ANGLES[label, step]
            phases, prepared = histories[angle, step]
            options = phases, angle, step, label == UNIFORM, banded
            tasks[live_key] = (prepared_key, live_key, (prepared[point["size"]], *options),
                               (unpack_state(point["state"]), *options), spec_hash)
    return list(tasks.values())


def profile_path(output, geometry):
    return artifact(output, f"birth_profiles_{GEOMETRY_KEYS.index(geometry) + 1}.jsonl")


def compute(output, v70, v71, v72, workers, banded):
    source, upstream, dependencies, _ = load_inputs(v70, v71, v72)
    spec = artifact(output, "protocol.json")
    planned = protocol(upstream, dependencies, banded)
    if spec.exists() and read_json(spec) != planned:
        raise ValueError("The saved v73 protocol has different inputs or settings")
    output_json(spec, planned)
    spec_hash = sha256(spec)
    jobs = jobs_for(source, spec_hash, banded)
    for geometry in GEOMETRY_KEYS:
        group = [job for job in jobs if job[1][1:3] == geometry]
        path = profile_path(output, geometry)
        if path.exists():
            found = [(tuple(row["prepared_key"]), tuple(row["live_key"])) for row in stream_rows(path)
                     if row["protocol_sha256"] == spec_hash]
            if len(found) != len(group) or set(found) != {(job[0], job[1]) for job in group}:
                raise ValueError(f"Invalid archived birth profile set in {path.name}")
        else:
            run_jobs(group, compute_job, path, workers, f"birth-swap profiles for {geometry[0]} ({geometry[1]:g})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v70", type=Path, default=Path("outputs/v70_live_detuning"))
    parser.add_argument("--v71", type=Path, default=Path("outputs/v71_rate_oracle"))
    parser.add_argument("--v72", type=Path, default=Path("outputs/v72_channel_attribution"))
    parser.add_argument("--output", type=Path, default=Path("outputs/v73_birth_swaps"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--banded", action="store_true", help="Use the checked v71 banded target eigenmode solver")
    parser.add_argument("--stage", choices=("all", "rates", "report"), default="all")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "rates"):
        compute(args.output, args.v70, args.v71, args.v72, args.workers, args.banded)
    if args.stage in ("all", "report"):
        from examples.v73_birth_summary import report

        report(args.output, args.v70, args.v71, args.v72)


if __name__ == "__main__":
    main()
