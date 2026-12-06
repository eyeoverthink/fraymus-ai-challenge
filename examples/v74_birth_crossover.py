"""Freeze prepared-ring birth forecasts, then evaluate the paired live births."""

import argparse
from pathlib import Path

import numpy as np

from examples.v46_reservoir import biased_reservoirs
from examples.v52_growth_front import UNIFORM
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256, stream_rows, unpack_state
from examples.v70_live_detuning import ANGLES, GEOMETRY_KEYS, identity, read_json
from examples.v71_exact_resize import RATE_TOLERANCE
from examples.v72_channel_attribution import canonical_transport, keys_for, profile_path as v72_path
from examples.v72_channel_summary import load_profiles
from examples.v72_channel_summary import load_profiles, rate_cells
from examples.v73_birth_swaps import artifact as v73_artifact, birth_link, load_inputs as load_frozen_source, occupied


WIDTH_GRID = (0.18, 0.21, 0.24, 0.27, 0.30, 0.33, 0.36)
BOOTSTRAP_SEED = 7401
BOOTSTRAP_DRAWS = 6000
FORECASTS = ("slope", "finite")
BENCHMARKS = ("exact_birth", "exact_cost")


def artifact(output, suffix):
    return output / ("fraymus_v74_" + suffix)


def archive_folders(archive):
    return tuple(archive / child for child in ("v70_live_detuning", "v71_rate_oracle", "v72_channel_attribution", "v73_birth_swaps"))


def load_inputs(archive):
    v70, v71, v72, v73 = archive_folders(archive)
    rows, upstream, dependencies, _ = load_frozen_source(v70, v71, v72)
    files = {label: v73_artifact(v73, suffix) for label, suffix in
             (("protocol", "protocol.json"), ("result", "results.json"), ("receipts", "receipts.jsonl"))}
    hashes = {label: sha256(path) for label, path in files.items()}
    spec, result = read_json(files["protocol"]), read_json(files["result"])
    if (spec["inputs_sha256"] != dependencies or result["protocol_sha256"] != hashes["protocol"]
            or result["receipts_sha256"] != hashes["receipts"] or len(rows) != result["checkpoints"]):
        raise ValueError("The archived v73 evidence no longer belongs to these frozen rings")
    return rows, upstream, {**dependencies, "v73": hashes}


def protocol(upstream, dependencies, banded):
    keys = ("new_centers", "widths", "primary_width", "elastic_scales", "geometries", "fresh_seeds", "checkpoint",
            "method", "reset_rate")
    return {**{key: upstream[key] for key in keys}, "input_sha256": dependencies, "birth_width_grid": list(WIDTH_GRID),
            "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_draws": BOOTSTRAP_DRAWS,
            "target_solver": "symmetric banded" if banded else "dense", "forecasts": list(FORECASTS),
            "benchmarks": list(BENCHMARKS), "deletion": "both native v72 full-shift deletion vectors fixed across every grid width",
            "primary": "insertion-gap correlation with the exact birth contribution, separately in each full-shift origin cohort",
            "crossover": "single upward crossing between neighboring grid widths, with negative and positive 95% endpoint intervals",
            "forecast_match": "supported exact and forecast crossings must share the same adjacent-width bracket"}


def rates_on_grid(energy, strength, costs, *, derivative):
    """Exact birth sums at two costs and spectral/occupation slopes at the first cost."""
    shape = len(WIDTH_GRID), len(energy)
    first, second = (np.zeros(shape) for _ in range(2))
    spectral, occupation = (np.zeros(shape) for _ in range(2)) if derivative else (None, None)
    reference = energy + costs[0]
    moved = energy + costs[1]
    baths = [biased_reservoirs(w) for w in WIDTH_GRID]
    for bath_index, nominal in enumerate(baths[0]):
        f0, f1 = occupied(reference, nominal), occupied(moved, nominal)
        r0, r1 = reference - nominal.center, moved - nominal.center
        square0, square1 = r0**2, r1**2
        weighted0, weighted1 = strength * f0, strength * f1
        if derivative:
            population_slope = -weighted0 * (1 - f0) / nominal.temperature
        for index, pair in enumerate(baths):
            bath = pair[bath_index]
            variance = bath.width**2
            d0, d1 = variance + square0, variance + square1
            s0, s1 = bath.strength * variance / d0, bath.strength * variance / d1
            first[index] += (weighted0 * s0).sum(axis=1)
            second[index] += (weighted1 * s1).sum(axis=1)
            if derivative:
                spectral[index] += (weighted0 * s0 * (-2 * r0 / d0)).sum(axis=1)
                occupation[index] += (population_slope * s0).sum(axis=1)
    return first, second, spectral, occupation


def probability_curve(rates, indices, weights, loss_backgrounds, slopes=()):
    g = rates[:, indices]
    probability = np.zeros(len(rates))
    factors = np.zeros_like(g) if slopes else None
    for loss in loss_backgrounds:
        denom = g + loss
        probability += (g / denom) @ weights
        if slopes:
            factors += loss / denom**2
    probability /= len(loss_backgrounds)
    responses = [(factor[:, indices] * factors) @ weights / len(loss_backgrounds) for factor in slopes]
    return probability, responses


def rate_cells(profiles, width):
    return next(cell for cell in profiles["cases"] if cell["width"] == width and cell["scale"] == 1.0)


def path_for(output, geometry, stage):
    return artifact(output, f"{stage}_{GEOMETRY_KEYS.index(geometry) + 1}.jsonl")


def job_worker(job):
    prepared, live, args, costs, contexts, binding, stage = job
    shift, gap, slot, energy, weight = birth_link(*args)
    active = 0 if stage == "forecast" else 1
    if abs(shift - costs[active]) > RATE_TOLERANCE:
        raise ValueError("The archived elastic insertion cost disagrees with the reconstructed proposal")
    a, b, spectral, occupation = rates_on_grid(energy, weight, costs, derivative=stage == "forecast")
    records, max_error = [], None
    for context in contexts:
        widths, labels, first, second, quantile, old, gaps = context
        p, l = first
        pp, delta = probability_curve(a, p if active == 0 else l, quantile, second,
                                      (spectral, occupation) if active == 0 else ())
        ll, _ = probability_curve(b, p if active == 0 else l, quantile, second)
        if old is not None:
            checked = a if active == 0 else b
            at_native = checked[WIDTH_GRID.index(widths)]
            residual = float(np.max(np.abs(at_native - old)))
            max_error = max(max_error or 0.0, residual)
            if residual > RATE_TOLERANCE:
                raise ValueError("The birth rates disagree with the archived v72 profile")
        if gap != gaps[active][0] or slot != gaps[active][1]:
            raise ValueError("The insertion gap or site disagrees with the frozen profile")
        for key in labels:
            row = {"key": list(key), "probability_at_prepared_cost": pp.tolist(), "probability_at_live_cost": ll.tolist()}
            if active == 0:
                spectral_term, occupation_term = (d * (costs[1] - costs[0]) for d in delta)
                row.update(slope=(spectral_term + occupation_term).tolist(), finite=(ll - pp).tolist(),
                           slope_spectral=spectral_term.tolist(), slope_occupation=occupation_term.tolist(),
                           gap_change=gaps[1][0] - gaps[0][0], cost_change=costs[1] - costs[0])
            records.append(row)
    return {"prepared_key": list(prepared), "live_key": list(live), "binding_sha256": binding,
            "max_native_rate_difference": max_error, "records": records}


def jobs_for(source, geometry, rates, histories, banded, binding, stage, *, archived_birth_rates=True):
    tasks = {}
    for key, pred, point in source:
        if key[1:3] != geometry:
            continue
        _, label, step, width, _ = key
        prepared, live = keys_for(key, point)
        if live not in tasks:
            angle = ANGLES[geometry]
            phases, prepared_states = histories[angle, step]
            state = prepared_states[point["size"]] if stage == "forecast" else unpack_state(point["state"])
            args = state, phases, angle, step, label == UNIFORM, banded
            p, l = rates[prepared]["source"], rates[live]["source"]
            costs = p["birth_shift"], l["birth_shift"]
            tasks[live] = (prepared, args, costs, canonical_transport(p, l), {},
                           [(r["insertion_gap"], r["insertion_slot"]) for r in (p, l)])
        tasks[live][4].setdefault(width, []).append((*key, pred["scale"]))
    result = []
    for live, (prepared, args, costs, (pi, li, weights), groups, gaps) in tasks.items():
        contexts = []
        for width, keys in groups.items():
            p, l = (rate_cells(rates[x], width) for x in (prepared, live))
            loss = np.asarray(p["loss_by_mode"])[pi], np.asarray(l["loss_by_mode"])[li]
            old = (p if stage == "forecast" else l)["birth_by_mode"] if archived_birth_rates else None
            contexts.append((width, keys, (pi, li), loss, weights, old, gaps))
        result.append((prepared, live, args, costs, contexts, binding, stage))
    return result


def indexed_records(output, stage, binding):
    records, files, worst = {}, {}, 0.0
    for geometry in GEOMETRY_KEYS:
        path = path_for(output, geometry, stage)
        files[path.name] = sha256(path)
        for trace in stream_rows(path):
            if trace["binding_sha256"] != binding:
                raise ValueError(f"A {stage} record has a different frozen binding")
            worst = max(worst, trace["max_native_rate_difference"])
            for row in trace["records"]:
                key = tuple(row["key"])
                if key in records or key[1:3] != geometry:
                    raise ValueError(f"Unexpected or duplicate {stage} record")
                records[key] = (tuple(trace["prepared_key"]), tuple(trace["live_key"]), row)
    return records, files, worst


def verify_freeze(output):
    freeze = artifact(output, "forecast_manifest.json")
    saved = read_json(freeze)
    spec_hash = sha256(artifact(output, "protocol.json"))
    forecasts, hashes, worst = indexed_records(output, "forecast", spec_hash)
    if (saved["protocol_sha256"] != spec_hash or saved["forecast_sha256"] != hashes
            or saved["checkpoints"] != len(forecasts) or saved["max_native_rate_difference"] != worst):
        raise ValueError("The prepared-ring forecast changed after the freeze")
    return forecasts, sha256(freeze), worst


def compute(output, archive, workers, banded, stage):
    rows, upstream, dependencies = load_inputs(archive)
    spec_path = artifact(output, "protocol.json")
    spec = protocol(upstream, dependencies, banded)
    if spec_path.exists() and read_json(spec_path) != spec:
        raise ValueError("Existing v74 protocol has different frozen inputs or parameters")
    if not spec_path.exists():
        if stage != "forecast":
            raise ValueError("Freeze the prepared-ring forecast before evaluating live births")
        output_json(spec_path, spec)
    expected_keys = {(*key, prediction["scale"]) for key, prediction, _ in rows}
    spec_hash = sha256(spec_path)
    manifest = artifact(output, "forecast_manifest.json")
    if stage == "evaluate" or manifest.exists():
        expected, freeze_hash, _ = verify_freeze(output)
        if expected.keys() != expected_keys:
            raise ValueError("The frozen forecast cohort has changed")
        if stage == "forecast":
            return
        print(f"Evaluating live births bound to forecast {freeze_hash}.", flush=True)
    binding = spec_hash if stage == "forecast" else freeze_hash
    _, _, v72, _ = archive_folders(archive)
    old_hash = sha256(v72 / "fraymus_v72_protocol.json")
    histories = prepare_rings(tuple(sorted({point["size"] for _, _, point in rows})))
    for geometry in GEOMETRY_KEYS:
        rates, _ = load_profiles(v72_path(v72, geometry), old_hash)
        jobs = jobs_for(rows, geometry, rates, histories, banded, binding, stage)
        path = path_for(output, geometry, stage)
        if not path.exists():
            run_jobs(jobs, job_worker, path, workers, f"{stage} birth profiles for {geometry[0]} ({geometry[1]:g})")
        del rates, jobs
    records, hashes, worst = indexed_records(output, stage, binding)
    if records.keys() != expected_keys:
        raise ValueError(f"The {stage} cohort does not contain the frozen checkpoint set")
    if stage == "forecast":
        output_json(manifest, {"protocol_sha256": spec_hash, "forecast_sha256": hashes,
                              "checkpoints": len(records), "max_native_rate_difference": worst})
        print(f"Froze {len(records)} prepared-ring forecasts ({sha256(manifest)}).", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path("outputs"), help="Parent folder of v70 through v73 archives")
    parser.add_argument("--output", type=Path, default=Path("outputs/v74_birth_crossover"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--banded", action="store_true", help="Reuse the verified banded birth target solver")
    parser.add_argument("--stage", choices=("all", "forecast", "evaluate", "report"), default="all")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for stage in ("forecast", "evaluate"):
        if args.stage in ("all", stage):
            compute(args.output, args.archive, args.workers, args.banded, stage)
    if args.stage in ("all", "report"):
        from examples.v74_crossover_summary import report

        report(args.output, args.archive)


if __name__ == "__main__":
    main()
