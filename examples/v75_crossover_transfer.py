"""Test frozen prepared-ring crossover forecasts on new live ring histories."""

import argparse
from itertools import pairwise, product
from pathlib import Path

from examples.v62_approach_edges import SAFETY_HORIZON
from examples.v64_rate_audit import output_json, prepare_rings, run_jobs, sha256
from examples.v70_live_detuning import (
    ANGLES, CHECKPOINT, FIELDS, FRESH_SEEDS, GEOMETRY_KEYS, RADIUS, SCALES, START_OFFSET, WIDTHS,
    digest, indexed, observe_walk, read_json,
)
from examples.v74_birth_crossover import WIDTH_GRID, artifact as v74_artifact


CENTERS = (221, 557)
CAPTURE_SEED, BOOTSTRAP_SEED = 7501, 7502
BOOTSTRAP_DRAWS = 6000


def artifact(output, suffix):
    return output / ("fraymus_v75_" + suffix)


def protocol(banded, v74):
    archived = v74_artifact(v74, "protocol.json")
    old = read_json(archived)
    source = {"widths": list(WIDTHS), "primary_width": WIDTHS[0], "elastic_scales": list(SCALES),
              "geometries": [list(g) for g in GEOMETRY_KEYS], "fresh_seeds": FRESH_SEEDS, "checkpoint": CHECKPOINT,
              "method": "all-site", "reset_rate": 0, "birth_width_grid": list(WIDTH_GRID)}
    if any(value != old[key] for key, value in source.items()):
        raise ValueError("v75 must match the v74 sampling controls and width grid")
    if tuple(CENTERS) != (old["new_centers"][0] - 24, old["new_centers"][-1] + 24):
        raise ValueError("v75 centers must extend the v74 grid by 24 sites at each end")
    return {**source, "new_centers": list(CENTERS), "v74_protocol_sha256": sha256(archived),
            "radius": RADIUS, "start_offset": START_OFFSET, "safety_horizon": SAFETY_HORIZON,
            "capture_seed": CAPTURE_SEED, "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_draws": BOOTSTRAP_DRAWS,
            "target_solver": "symmetric banded" if banded else "dense",
            "eligibility": "interior above target and below upper rim after 16 accepted jumps",
            "deletion": "both full-shift deletion vectors at the origin bath width fixed across all birth widths",
            "primary": "classify supported or unresolved exact birth crossovers in all four autonomous full-shift cohorts; "
                       "supported calls must predict the same adjacent-width bracket as the exact curve",
            "crossover": old["crossover"]}


def capture_job(job):
    return observe_walk(job, checkpoint_only=True, seed_base=CAPTURE_SEED, keep_prefix=True)


def capture(output, spec, workers):
    binding = sha256(artifact(output, "protocol.json"))
    histories = prepare_rings(tuple(c + START_OFFSET for c in spec["new_centers"]))
    jobs = []
    for seed, center, geometry, width in product(range(spec["fresh_seeds"]), spec["new_centers"], GEOMETRY_KEYS, WIDTHS):
        angle = ANGLES[geometry]
        phases, prepared = histories[angle, geometry[1]]
        meta = dict(zip(FIELDS, (center, *geometry, width, seed)), protocol_sha256=binding)
        jobs.append((meta, angle, phases, prepared[center + START_OFFSET]))
    path = artifact(output, "checkpoints.jsonl")
    if not path.exists():
        run_jobs(jobs, capture_job, path, workers, "fresh paired checkpoint walks")
    rows, _, counts = load_checkpoints(output)
    print(f"v75 captured {len(rows)} eligible checkpoints from {counts['attempted']} walk arms.", flush=True)


def validate_checkpoint(arm, center, spec):
    path, snapshot = arm["path"], arm["checkpoint"]
    sizes = path["sizes"]
    jump, radius = spec["checkpoint"], spec["radius"]
    if (not sizes or sizes[0] != center + spec["start_offset"] or path["resets"] or path["censored"]
            or len(sizes) > jump + 1 or (sizes[-1] != center and len(sizes) != jump + 1)
            or center in sizes[:-1] or not all(center <= n <= center + radius for n in sizes)
            or not all(abs(a - b) == 1 for a, b in pairwise(sizes))):
        raise ValueError("A fresh v75 trajectory does not match the checkpoint protocol")
    eligible = len(sizes) == jump + 1 and center < sizes[-1] < center + radius
    status = "eligible" if eligible else ("rim" if sizes[-1] == center + radius else "absorbed_before_probe")
    if (status != arm["status"] or eligible != (snapshot is not None)
            or arm["checkpoint_sha256"] != (digest(snapshot) if snapshot is not None else None)):
        raise ValueError("A fresh checkpoint or its eligibility record changed")
    if snapshot and (snapshot["size"] != sizes[-1] or len(snapshot["state"]["birth_ranks"]) != sizes[-1]
                     or not 0 <= snapshot["mode"] < sizes[-1]):
        raise ValueError("A checkpoint snapshot does not represent the archived trajectory")


def load_checkpoints(output):
    path = artifact(output, "protocol.json")
    spec = read_json(path)
    rows = indexed(artifact(output, "checkpoints.jsonl"))
    expected = {(c, *g, w, seed) for c, g, w, seed in product(
        spec["new_centers"], map(tuple, spec["geometries"]), spec["widths"], range(spec["fresh_seeds"]))}
    if rows.keys() != expected:
        raise ValueError("The v75 checkpoint grid is unbalanced")
    binding = sha256(path)
    source, counts = [], {"attempted": 0, "eligible": 0, "rim": 0, "absorbed_before_probe": 0}
    for key, row in sorted(rows.items()):
        if row["protocol_sha256"] != binding or tuple(a["scale"] for a in row["arms"]) != tuple(spec["elastic_scales"]):
            raise ValueError("A checkpoint pair has different protocol settings")
        for arm in row["arms"]:
            validate_checkpoint(arm, key[0], spec)
            counts["attempted"] += 1
            counts[arm["status"]] += 1
            if arm["checkpoint"] is not None:
                source.append((key, arm, arm["checkpoint"]))
    return source, spec, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v74", type=Path, default=Path("outputs/v74_birth_crossover"))
    parser.add_argument("--output", type=Path, default=Path("outputs/v75_crossover_transfer"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--banded", action="store_true", help="Reuse the tested banded target solver")
    parser.add_argument("--stage", choices=("all", "capture", "loss", "forecast", "evaluate", "report"), default="all")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    spec = protocol(args.banded, args.v74)
    path = artifact(args.output, "protocol.json")
    if path.exists() and read_json(path) != spec:
        raise ValueError("The saved v75 protocol uses other controls or numerical settings")
    if not path.exists():
        if args.stage not in ("all", "capture"):
            raise ValueError("Start with the fresh checkpoint stage")
        output_json(path, spec)
    if args.stage in ("all", "capture"):
        capture(args.output, spec, args.workers)
    if args.stage != "capture":
        from examples.v75_crossover_rates import advance

        advance(args.output, spec, args.workers, args.banded, args.stage)


if __name__ == "__main__":
    main()
