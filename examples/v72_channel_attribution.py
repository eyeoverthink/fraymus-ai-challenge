"""Attribute frozen-ring growth changes to birth and site-resolved deletion channels."""

import argparse
from pathlib import Path

import numpy as np

from examples.v52_growth_front import UNIFORM
from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256, stream_rows, unpack_state
from examples.v70_live_detuning import ANGLES, GEOMETRY_KEYS, SCALES, digest, identity, read_json
from examples.v71_exact_resize import RATE_TOLERANCE, compiled_totals, exact_resize
from examples.v71_rate_oracle import artifact as v71_artifact, load_source


BOOTSTRAP_SEED = 7201
BOOTSTRAP_DRAWS = 6000
GAP_BREAKS = (0.9, 1.1)
AGE_BREAKS = (0.25, 0.75)
GAP_LABELS = ("short", "typical", "long")
AGE_LABELS = ("young", "middle", "old")
TOP_SITE_FRACTION = 0.10


def artifact(output, suffix):
    return output / ("fraymus_v72_" + suffix)


def load_inputs(v70, v71):
    rows, upstream, hashes = load_source(v70)
    summary = read_json(v71_artifact(v71, "results.json"))
    receipt_path = v71_artifact(v71, "receipts.jsonl")
    if sha256(receipt_path) != summary["receipts_sha256"] or summary["checkpoints"] != len(rows):
        raise ValueError("The v71 checkpoint receipts changed")
    baseline = {}
    for row in stream_rows(receipt_path):
        key = (*identity(row), row["scale"])
        if key in baseline or row["v70_forecast_sha256"] != hashes["prediction.json"]:
            raise ValueError("A v71 receipt repeats or has a different frozen forecast")
        baseline[key] = row
    for key, prediction, _ in rows:
        old = baseline.get((*key, prediction["scale"]))
        if old is None or old["checkpoint_sha256"] != prediction["checkpoint_sha256"]:
            raise ValueError("A v72 checkpoint is absent from v71")
    dependencies = {"v70": hashes, "v71": {p.name: sha256(p) for p in (receipt_path, v71_artifact(v71, "results.json"))}}
    return rows, upstream, dependencies, baseline


def protocol(upstream, dependencies, banded):
    fields = ("new_centers", "widths", "primary_width", "elastic_scales", "geometries", "fresh_seeds", "checkpoint",
              "method", "reset_rate")
    return {**{key: upstream[key] for key in fields}, "inputs_sha256": dependencies, "canonical_modes": "all",
            "target_solver": "symmetric banded" if banded else "dense", "bootstrap_seed": BOOTSTRAP_SEED,
            "bootstrap_draws": BOOTSTRAP_DRAWS, "neighbor_gap_breaks": list(GAP_BREAKS),
            "lifetime_fraction_breaks": list(AGE_BREAKS), "top_site_fraction": TOP_SITE_FRACTION,
            "paired_source_modes": "exact common canonical energy quantiles with stable ties",
            "site_mass": "canonical mean deletion hazard divided by the number of possible deletion sites",
            "elastic_intervention": "re-evaluate both scales at each checkpoint with fixed geometry and overlaps",
            "primary_rule": "paired 95% intervals for loss RMS minus birth RMS share a nonzero sign at both centers "
                            "on the primary front, narrow width, full-shift cohort with full shift evaluated"}


def keys_for(key, point):
    _, geometry, step, _, _ = key
    return ("prepared", geometry, step, point["size"]), ("live", geometry, step, digest(point["state"]))


def jobs_for(rows, spec_hash, banded):
    histories = prepare_rings(tuple(sorted({point["size"] for _, _, point in rows})))
    tasks = {}
    for key, prediction, point in rows:
        _, label, step, width, _ = key
        angle = ANGLES[label, step]
        phases, prepared = histories[angle, step]
        fresh, live = keys_for(key, point)
        if fresh not in tasks:
            tasks[fresh] = (prepared[point["size"]], phases, angle, step, label == UNIFORM, {}, banded)
        if live not in tasks:
            tasks[live] = (unpack_state(point["state"]), phases, angle, step, label == UNIFORM, {}, banded)
        for scale in SCALES:
            tasks[fresh][-2].setdefault((width, scale), set())
            tasks[live][-2].setdefault((width, scale), set())
        tasks[live][-2][width, prediction["scale"]].add(point["mode"])
    return [(tag, args, spec_hash) for tag, args in tasks.items()]


def deletion_features(state):
    gaps = state.ring.gaps
    age = state.tick - state.deposit_ticks[state.birth_ranks]
    return {"birth_ranks": state.birth_ranks.tolist(), "age_ticks": age.tolist(),
            "age_fraction": (age / max(state.tick, 1)).tolist(), "left_gap": (len(gaps) * np.roll(gaps, 1)).tolist(),
            "right_gap": (len(gaps) * gaps).tolist()}


def rate_job(job):
    key, args, bound = job
    cells, residual, channels = exact_resize(*args[:-1], banded=args[-1], capture_channels=True)
    return {"key": list(key), "protocol_sha256": bound, "rate_check": residual,
            "reduction": "compiled scalar" if args[-1] and compiled_totals() is not None else "NumPy array",
            "source": {**channels, **deletion_features(args[0])}, "cases": cells}


def profile_path(output, geometry):
    return artifact(output, f"profiles_{GEOMETRY_KEYS.index(geometry) + 1}.jsonl")


def compute(output, v70, v71, workers, banded):
    rows, upstream, dependencies, _ = load_inputs(v70, v71)
    path = artifact(output, "protocol.json")
    plan = protocol(upstream, dependencies, banded)
    if path.exists() and read_json(path) != plan:
        raise ValueError("The saved v72 protocol has different settings or inputs")
    output_json(path, plan)
    bound = sha256(path)
    jobs = jobs_for(rows, bound, banded)
    for geometry in GEOMETRY_KEYS:
        group = [job for job in jobs if job[0][1:3] == geometry]
        target = profile_path(output, geometry)
        if target.exists():
            found = [tuple(row["key"]) for row in stream_rows(target) if row["protocol_sha256"] == bound]
            if len(found) != len(group) or set(found) != {job[0] for job in group}:
                raise ValueError(f"Unexpected profile set in {target.name}")
        else:
            run_jobs(group, rate_job, target, workers, f"channel profiles for {geometry[0]} ({geometry[1]:g})")


def canonical_transport(reference, live):
    """Couple the two canonical distributions by energy quantile without quadrature."""
    def sorted_steps(profile):
        ordered = np.argsort(profile["mode_energies"], kind="stable")
        cdf = np.cumsum(np.asarray(profile["mode_weights"])[ordered])
        return ordered, cdf / cdf[-1]

    ordered_ref, cdf_ref = sorted_steps(reference)
    ordered_live, cdf_live = sorted_steps(live)
    edges = np.unique(np.r_[0.0, cdf_ref, cdf_live])
    midpoints = (edges[1:] + edges[:-1]) / 2
    ref_index = np.minimum(np.searchsorted(cdf_ref, midpoints), len(ordered_ref) - 1)
    live_index = np.minimum(np.searchsorted(cdf_live, midpoints), len(ordered_live) - 1)
    return ordered_ref[ref_index], ordered_live[live_index], np.diff(edges)


def swapped_probability(birth_ref, loss_ref, birth_live, loss_live, weights):
    def probability(birth, loss):
        return float(weights @ (birth / (birth + loss)))

    q00 = probability(birth_ref, loss_ref)
    q10 = probability(birth_live, loss_ref)
    q01 = probability(birth_ref, loss_live)
    q11 = probability(birth_live, loss_live)
    birth = ((q10 - q00) + (q11 - q01)) / 2
    loss = ((q01 - q00) + (q11 - q10)) / 2
    return q00, q10, q01, q11, birth, loss


def require_rate_closure(record):
    """Every per-site rate sum must recover the canonical total loss hazard."""
    if record["rate_check"] > RATE_TOLERANCE:
        raise ValueError("A source-mode rate check failed")
    weights = np.asarray(record["source"]["mode_weights"])
    maximum = 0.0
    for arm in record["cases"]:
        g, d = np.array(arm["birth_by_mode"]), np.array(arm["loss_by_mode"])
        site = np.asarray(arm["deletion_hazards"])
        if len(site) != len(weights) or np.any(site < 0):
            raise ValueError("A deletion-site hazard is missing or negative")
        maximum = max(maximum, abs(float(site.mean() - weights @ d)), abs(float(weights @ (g / (g + d))) - arm["canonical"]))
    if maximum > RATE_TOLERANCE:
        raise ValueError("A channel ledger disagrees with its exact total")
    return maximum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v70", type=Path, default=Path("outputs/v70_live_detuning"))
    parser.add_argument("--v71", type=Path, default=Path("outputs/v71_rate_oracle"))
    parser.add_argument("--output", type=Path, default=Path("outputs/v72_channel_attribution"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--banded", action="store_true", help="Use the checked v71 banded eigenmode solver")
    parser.add_argument("--stage", choices=("all", "rates", "report"), default="all")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "rates"):
        compute(args.output, args.v70, args.v71, args.workers, args.banded)
    if args.stage in ("all", "report"):
        from examples.v72_channel_summary import report

        report(args.output, args.v70, args.v71)


if __name__ == "__main__":
    main()
