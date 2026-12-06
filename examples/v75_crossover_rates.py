"""Freeze deletion backgrounds, then prepare forecasts and evaluate live birth."""

import numpy as np

from examples.v46_reservoir import SITE_COST, TEMPERATURE, biased_reservoirs
from examples.v52_growth_front import UNIFORM
from examples.v53_live_geometry import GRID, STIFFNESS, TIME, _spectrum
from examples.v58_finite_thermalization import destination_rates
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256, stream_rows, unpack_state
from examples.v70_live_detuning import ANGLES, GEOMETRY_KEYS, digest, read_json
from examples.v71_exact_resize import RATE_TOLERANCE, bath_reducer, compiled_totals, link_strength, target_solver
from examples.v72_channel_attribution import keys_for
from examples.v74_birth_crossover import job_worker, jobs_for as birth_jobs
from examples.v75_crossover_transfer import artifact, load_checkpoints
from fraymus.live_growth import birth, loss
from fraymus.reservoir_rates import canonical
from fraymus.ring_dynamics import bounded_gap_hopping


def fixed_deletion(state, phases, angle, step, uniform, requests, *, banded):
    """Evaluate every deletion site and the mechanical insertion cost only."""
    source = _spectrum(state, uniform, bounded_gap_hopping)
    weights, _ = canonical(source.energies, TEMPERATURE)
    size = len(weights)
    solve = target_solver(uniform, banded=banded)
    grown = birth(state, phases, angle, step, TIME, STIFFNESS, GRID, running=True)
    insertion = grown.ring.insertion
    shift = 0.0 if uniform else grown.ring.energy - state.ring.energy
    choices = [(w, biased_reservoirs(w)) for w in sorted(requests)]
    reduce = bath_reducer(choices, compiled_totals() if banded else None)
    rates = {w: np.zeros(size) for w in requests}
    newest = int(np.argmax(state.birth_ranks))
    residual = 0.0
    for slot in range(size):
        smaller = loss(state, TIME, STIFFNESS, slot=slot)
        below = solve(smaller)
        overlap = link_strength(below, source, slot, smaller.ring.coordinates, uniform)
        energy = SITE_COST + source.energies[None, :] - below.energies[:, None]
        if not uniform:
            energy += state.ring.energy - smaller.ring.energy
        totals = reduce(energy, overlap, False)
        for width, baths in choices:
            rates[width] += totals[width]
            if slot == newest:
                for mode in sorted(requests[width] | {0}):
                    expected = destination_rates(smaller, state, below, source, slot, mode, baths, growth=False,
                                                 uniform=uniform, elastic_scale=1.0).sum()
                    residual = max(residual, abs(float(expected - totals[width][mode])))
    if residual > RATE_TOLERANCE:
        raise ValueError(f"Full-shift deletion sums disagree with the walk kernel: {residual:g}")
    cells = [{"width": w, "scale": 1.0, "loss_by_mode": (rates[w] / size).tolist()} for w in sorted(rates)]
    profile = {"mode_energies": source.energies.tolist(), "mode_weights": weights.tolist(),
               "birth_shift": float(shift), "insertion_slot": insertion,
               "insertion_gap": float(size * state.ring.gaps[(insertion - 1) % size])}
    return cells, profile, residual


def loss_worker(job):
    key, args, requests, banded, binding = job
    cases, profile, residual = fixed_deletion(*args, requests, banded=banded)
    return {"key": list(key), "binding_sha256": binding, "max_loss_rate_difference": residual,
            "source": profile, "cases": cases}


def path_for(output, geometry, stage):
    return artifact(output, f"{stage}_{GEOMETRY_KEYS.index(geometry) + 1}.jsonl")


def snapshot_hashes(output):
    return {f"{name}_sha256": sha256(artifact(output, filename)) for name, filename in
            (("protocol", "protocol.json"), ("checkpoints", "checkpoints.jsonl"))}


def profile_requests(source):
    requests = {}
    for key, _, point in source:
        prepared, live = keys_for(key, point)
        requests.setdefault(prepared, {}).setdefault(key[3], set())
        requests.setdefault(live, {}).setdefault(key[3], set()).add(point["mode"])
    return requests


def loss_jobs(source, requests, histories, banded, binding, geometry):
    live_states = {keys_for(key, point)[1]: point["state"] for key, _, point in source if key[1:3] == geometry}
    angle = ANGLES[geometry]
    phases, prepared = histories[angle, geometry[1]]
    for key, widths in requests.items():
        if key[1:3] == geometry:
            state = prepared[key[3]] if key[0] == "prepared" else unpack_state(live_states[key])
            yield key, (state, phases, angle, geometry[1], geometry[0] == UNIFORM), widths, banded, binding


def load_loss_group(path, binding, requests, geometry):
    profiles = {}
    for row in stream_rows(path):
        key = tuple(row["key"])
        if key in profiles or key[1:3] != geometry or key not in requests or row["binding_sha256"] != binding:
            raise ValueError("An unexpected or duplicate deletion profile was archived")
        if not 0 <= row["max_loss_rate_difference"] <= RATE_TOLERANCE:
            raise ValueError("A fixed deletion profile differs from the walk kernel")
        source = row["source"]
        energies, weights = np.asarray(source["mode_energies"]), np.asarray(source["mode_weights"])
        if (energies.ndim != 1 or energies.size < 3 or weights.shape != energies.shape
                or not np.isfinite(energies).all() or not np.isfinite(weights).all()
                or np.any(weights < 0)
                or abs(weights.sum() - 1) > RATE_TOLERANCE
                or not 0 <= source["insertion_slot"] <= len(weights)
                or not np.isfinite([source["insertion_gap"], source["birth_shift"]]).all()):
            raise ValueError("A fixed deletion profile has invalid source data")
        if [c["width"] for c in row["cases"]] != sorted(requests[key]):
            raise ValueError("The native deletion bath widths changed")
        for cell in row["cases"]:
            down = np.asarray(cell["loss_by_mode"])
            if (cell["scale"] != 1.0 or "birth_by_mode" in cell or down.shape != weights.shape
                    or not np.isfinite(down).all() or np.any(down < 0)):
                raise ValueError("A deletion-only background changed")
        profiles[key] = row
    if profiles.keys() != {key for key in requests if key[1:3] == geometry}:
        raise ValueError("The fixed deletion profiles do not cover the fresh checkpoints")
    return profiles


def freeze_json(path, record):
    if path.exists() and read_json(path) != record:
        raise ValueError(f"The frozen inputs to {path.name} changed")
    if not path.exists():
        temporary = path.with_suffix(".json.tmp")
        output_json(temporary, record)
        temporary.replace(path)
    return sha256(path)


def loss_manifest(output, source, *, compute=False, histories=None, workers=1, banded=False):
    inputs = snapshot_hashes(output)
    binding = digest(inputs)
    manifest_path = artifact(output, "loss_manifest.json")
    requests, hashes, worst = profile_requests(source), {}, 0.0
    for geometry in GEOMETRY_KEYS:
        path = path_for(output, geometry, "loss")
        if compute and not manifest_path.exists() and not path.exists():
            jobs = list(loss_jobs(source, requests, histories, banded, binding, geometry))
            run_jobs(jobs, loss_worker, path, workers, f"fixed deletion profiles for {geometry[0]} ({geometry[1]:g})")
        profiles = load_loss_group(path, binding, requests, geometry)
        hashes[path.name] = sha256(path)
        worst = max(worst, max(row["max_loss_rate_difference"] for row in profiles.values()))
    record = {**inputs, "loss_sha256": hashes, "profile_count": len(requests), "max_loss_rate_difference": worst}
    if not compute and not manifest_path.exists():
        raise ValueError("Freeze the fixed deletion backgrounds before forecasting")
    return record, freeze_json(manifest_path, record)


def read_birth_records(output, stage, binding, source):
    cohort = {(*key, arm["scale"]): keys_for(key, point) for key, arm, point in source}
    records, hashes = {}, {}
    for geometry in GEOMETRY_KEYS:
        path = path_for(output, geometry, stage)
        hashes[path.name] = sha256(path)
        for trace in stream_rows(path):
            if trace["binding_sha256"] != binding or trace["max_native_rate_difference"] is not None:
                raise ValueError(f"A {stage} record has unexpected upstream inputs")
            pair = tuple(trace["prepared_key"]), tuple(trace["live_key"])
            for row in trace["records"]:
                key = tuple(row["key"])
                if key in records or key[1:3] != geometry or cohort.get(key) != pair:
                    raise ValueError(f"Unexpected or duplicate {stage} record")
                records[key] = row
    if records.keys() != cohort.keys():
        raise ValueError(f"The {stage} does not cover the fresh eligible checkpoints")
    return records, hashes


def verify_forecast(output, source, loss_hash):
    path = artifact(output, "forecast_manifest.json")
    locked = read_json(path)
    forecasts, files = read_birth_records(output, "forecast", loss_hash, source)
    if locked != {**snapshot_hashes(output), "loss_manifest_sha256": loss_hash,
                  "forecast_sha256": files, "checkpoints": len(forecasts)}:
        raise ValueError("A prepared-ring forecast changed after the freeze")
    return forecasts, sha256(path)


def birth_stage(output, source, histories, loss_hash, workers, banded, stage):
    path = artifact(output, "forecast_manifest.json")
    if stage == "evaluate" or path.exists():
        _, binding = verify_forecast(output, source, loss_hash)
        if stage == "forecast":
            return
        print(f"Evaluating live births against locked forecast {binding}.", flush=True)
    else:
        binding = loss_hash
    requests = profile_requests(source)
    profile_binding = digest(snapshot_hashes(output))
    for geometry in GEOMETRY_KEYS:
        target = path_for(output, geometry, stage)
        if not target.exists():
            profiles = load_loss_group(path_for(output, geometry, "loss"), profile_binding, requests, geometry)
            jobs = birth_jobs(source, geometry, profiles, histories, banded, binding, stage, archived_birth_rates=False)
            run_jobs(jobs, job_worker, target, workers, f"{stage} birth profiles for {geometry[0]} ({geometry[1]:g})")
    records, hashes = read_birth_records(output, stage, binding, source)
    if stage == "forecast":
        record = {**snapshot_hashes(output), "loss_manifest_sha256": loss_hash,
                  "forecast_sha256": hashes, "checkpoints": len(records)}
        print(f"Locked {len(records)} prepared forecasts ({freeze_json(path, record)}).", flush=True)


def advance(output, spec, workers, banded, stage):
    source, archived, counts = load_checkpoints(output)
    if archived != spec:
        raise ValueError("The archived protocol changed before computation")
    histories = (prepare_rings(tuple(sorted({point["size"] for _, _, point in source})))
                 if stage != "report" else None)
    loss_record, loss_hash = loss_manifest(output, source, compute=stage in ("all", "loss"),
                                           histories=histories, workers=workers, banded=banded)
    if stage in ("all", "loss"):
        print(f"Locked {loss_record['profile_count']} fixed deletion profiles ({loss_hash}).", flush=True)
    for phase in ("forecast", "evaluate"):
        if stage in ("all", phase):
            birth_stage(output, source, histories, loss_hash, workers, banded, phase)
    if stage in ("all", "report"):
        from examples.v75_crossover_summary import report

        report(output, source, spec, counts, loss_record, loss_hash)
