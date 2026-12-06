"""Separate spectral and occupation responses to the swapped elastic birth cost."""

from collections import defaultdict
import json

import numpy as np

from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, sha256, stream_rows
from examples.v65_elastic_shift import estimate
from examples.v70_live_detuning import GEOMETRY_KEYS, read_json
from examples.v71_exact_resize import RATE_TOLERANCE
from examples.v72_channel_attribution import canonical_transport, keys_for, profile_path as v72_profile_path
from examples.v72_channel_summary import finite_mean, joint_correlation, load_profiles, rate_cells, summaries
from examples.v73_birth_swaps import COMPONENTS, SIDES, artifact, load_inputs, profile_path


def split_birth(values):
    """Average the two geometry/cost orders and the two spectral/occupation orders."""
    p, l = (values[side] for side in SIDES)
    birth = l["ll"] - p["pp"]
    cost = ((p["ll"] - p["pp"]) + (l["ll"] - l["pp"])) / 2
    geometry = ((l["pp"] - p["pp"]) + (l["ll"] - p["ll"])) / 2
    spectral = sum(side["lp"] - side["pp"] + side["ll"] - side["pl"] for side in (p, l)) / 4
    occupation = sum(side["pl"] - side["pp"] + side["ll"] - side["lp"] for side in (p, l)) / 4
    return {"birth": birth, "cost": cost, "geometry": geometry, "spectral": spectral, "occupation": occupation,
            "geometry_cost_interaction": (l["ll"] - l["pp"]) - (p["ll"] - p["pp"])}


def growth_probability(birth, loss, weights):
    return float(weights @ (birth / (birth + loss)))


def grid_values(trace, test_width, alignment, loss_profiles):
    """Evaluate all eight births against the same two native deletion backgrounds."""
    prep_index, live_index, weights = alignment
    indices = dict(zip(SIDES, (prep_index, live_index)))
    backgrounds = {side: np.asarray(loss_profiles[side])[indices[side]] for side in SIDES}
    scenarios, paired = {}, {}
    for side in SIDES:
        scenarios[side], paired[side] = {}, {}
        for case, stored in trace[side]["rates"][str(test_width)].items():
            b = np.asarray(stored)[indices[side]]
            q = {loss: growth_probability(b, down, weights) for loss, down in backgrounds.items()}
            paired[side][case] = q
            scenarios[side][case] = sum(q.values()) / len(q)
    return scenarios, paired


def endpoint_error(paired, earlier, alignment, trace, width, archived):
    """Recover the v72 geometry-swap endpoints at full and zero shift."""
    p, l = (paired[side] for side in SIDES)
    actual = {"prepared": p["pp"]["prepared"], "birth_swap": l["ll"]["prepared"],
              "loss_swap": p["pp"]["live"], "live": l["ll"]["live"]}
    diff = [abs(actual[k] - earlier["full"][k]) for k in actual]
    pi, li, weights = alignment
    birth_p = np.asarray(trace["prepared"]["rates"][str(width)]["zero"])[pi]
    birth_l = np.asarray(trace["live"]["rates"][str(width)]["zero"])[li]
    loss_p = np.asarray(archived["prepared"][0.0]["loss_by_mode"])[pi]
    loss_l = np.asarray(archived["live"][0.0]["loss_by_mode"])[li]
    zero = {"prepared": growth_probability(birth_p, loss_p, weights), "birth_swap": growth_probability(birth_l, loss_p, weights),
            "loss_swap": growth_probability(birth_p, loss_l, weights), "live": growth_probability(birth_l, loss_l, weights)}
    diff.extend(abs(zero[k] - earlier["zero"][k]) for k in zero)
    return max(diff)


def checkpoint_receipt(key, prediction, trace, prepared, live, old, widths):
    center, geometry, step, width, seed = key
    earlier = {"prepared": prepared, "live": live}
    if (list(trace["live_key"]) != live["key"] or list(trace["prepared_key"]) != prepared["key"]
            or prediction["checkpoint_sha256"] != old["checkpoint_sha256"]):
        raise ValueError("Birth-swap trace does not belong to the frozen checkpoint")
    archived, differences = {}, []
    for side, own in (("prepared", "pp"), ("live", "ll")):
        profile = earlier[side]["source"]
        archived[side] = rate_cells(earlier[side], width)
        if trace[side]["insertion_slot"] != profile["insertion_slot"]:
            raise ValueError("The frozen birth insertion slot changed")
        differences.extend((abs(trace[side]["insertion_gap"] - profile["insertion_gap"]),
                            abs(trace["costs"][side] - profile["birth_shift"])))
        for shift, case in ((0.0, "zero"), (1.0, own)):
            archived_birth = archived[side][shift]["birth_by_mode"]
            calculated = trace[side]["rates"][str(width)][case]
            differences.append(float(np.max(np.abs(np.subtract(archived_birth, calculated)))))
    source_profiles = prepared["source"], live["source"]
    alignment = canonical_transport(*source_profiles)
    down = {side: archived[side][1.0]["loss_by_mode"] for side in SIDES}
    tests = []
    for test_width in widths:
        grid, paired = grid_values(trace, test_width, alignment, down)
        split = split_birth(grid)
        if test_width == width:
            differences.extend((endpoint_error(paired, old["geometry_swaps"], alignment, trace, width, archived),
                                abs(split["birth"] - old["geometry_swaps"]["full"]["birth"])))
        tests.append({"birth_width": test_width, "grid": grid, **split})
    residual = max(differences)
    if residual > RATE_TOLERANCE:
        raise ValueError(f"The birth swap no longer recovers the v72 endpoints: {residual:g}")
    return {"center": center, "geometry": geometry, "radial_step": step, "width": width, "replicate": seed,
            "origin_scale": prediction["scale"], "checkpoint_sha256": prediction["checkpoint_sha256"],
            "prepared_key": prepared["key"], "live_key": live["key"], "v72_endpoint_difference": residual,
            "gap_change": trace["live"]["insertion_gap"] - trace["prepared"]["insertion_gap"],
            "cost_change": trace["costs"]["live"] - trace["costs"]["prepared"], "birth_widths": tests}


def recovery(total, effect, draws):
    """Fraction of the squared birth contribution removed by one component."""
    baseline = finite_mean(total[draws]**2)
    residual = finite_mean((total[draws] - effect[draws])**2)
    ratio = np.divide(residual, baseline, out=np.full(baseline.shape, np.nan), where=baseline > 0)
    return estimate(1 - ratio)


def summarize_cell(rows, draws, seeds, widths):
    def from_values(values):
        series = np.full(seeds, np.nan)
        series[[row["replicate"] for row in rows]] = values
        return series

    gap = from_values([row["gap_change"] for row in rows])
    summary = []
    for index, width in enumerate(widths):
        cases = [row["birth_widths"][index] for row in rows]
        fields = {name: from_values([case[name] for case in cases]) for name in COMPONENTS}
        features = {name: summaries(v, draws) for name, v in fields.items()}
        difference = np.sqrt(finite_mean(fields["spectral"][draws]**2)) - np.sqrt(finite_mean(fields["occupation"][draws]**2))
        summary.append({"birth_width": width, "components": features,
                        "birth_recovery": {name: recovery(fields["birth"], fields[name], draws) for name in COMPONENTS[1:]},
                        "spectral_rms_minus_occupation_rms": estimate(difference),
                        "gap_correlation": {name: joint_correlation(gap, v, draws) for name, v in fields.items()},
                        "geometry_cost_interaction": summaries(from_values([case["geometry_cost_interaction"] for case in cases]),
                                                               draws)})
    return {"count": len(rows), "birth_widths": summary}


def native(cell):
    return next(x for x in cell["birth_widths"] if x["birth_width"] == cell["width"])


def primary_rows(cells, spec):
    return [row for row in cells if (row["geometry"], row["radial_step"], row["width"], row["origin_scale"]) ==
            (*PRIMARY_GEOMETRY, spec["primary_width"], 1.0)]


def gap_reversal(cells, spec):
    focus = sorted((row for row in cells if row["center"] == spec["new_centers"][0]
                    and (row["geometry"], row["radial_step"], row["origin_scale"]) == (*PRIMARY_GEOMETRY, 1.0)),
                   key=lambda row: row["width"])

    def spans_reversal(pair, name):
        if len(pair) != 2:
            return False
        a, b = (row["gap_correlation"][name]["interval"] for row in pair)
        return bool(a is not None and b is not None and a[1] < 0 < b[0])

    return {"center": spec["new_centers"][0],
            "native": {name: spans_reversal([native(row) for row in focus], name) for name in COMPONENTS},
            "fixed_cohorts": [{"width": row["width"], "components": {
                name: spans_reversal(row["birth_widths"], name) for name in COMPONENTS}} for row in focus]}


def load_birth_profiles(path, spec_hash):
    profiles = {}
    for row in stream_rows(path):
        key = tuple(row["live_key"])
        if key in profiles or row["protocol_sha256"] != spec_hash:
            raise ValueError("A birth profile repeats or has a different intervention protocol")
        profiles[key] = row
    return profiles


def report(output, v70, v71, v72):
    source, _, dependencies, baseline = load_inputs(v70, v71, v72)
    spec_path = artifact(output, "protocol.json")
    spec = read_json(spec_path)
    if spec["inputs_sha256"] != dependencies:
        raise ValueError("Frozen v72 inputs changed during the birth swap calculation")
    spec_hash = sha256(spec_path)
    v72_hash = sha256(v72 / "fraymus_v72_protocol.json")
    hashes, errors, by_cell = {}, [], defaultdict(list)
    receipts = artifact(output, "receipts.jsonl")
    partial = receipts.with_suffix(".jsonl.tmp")
    with partial.open("w", encoding="utf-8") as stream:
        for geometry in GEOMETRY_KEYS:
            path = profile_path(output, geometry)
            hashes[path.name] = sha256(path)
            traces = load_birth_profiles(path, spec_hash)
            v72_rates, _ = load_profiles(v72_profile_path(v72, geometry), v72_hash)
            for key, prediction, point in source:
                if key[1:3] != geometry:
                    continue
                prepared, live = keys_for(key, point)
                previous = baseline[(*key, prediction["scale"])]
                row = checkpoint_receipt(key, prediction, traces[live], v72_rates[prepared], v72_rates[live],
                                         previous, spec["widths"])
                errors.append(row["v72_endpoint_difference"])
                by_cell[(*key[:-1], prediction["scale"])].append(row)
                stream.write(json.dumps(row, allow_nan=False) + "\n")
            del traces, v72_rates
    partial.replace(receipts)
    seeds = spec["fresh_seeds"]
    draws = np.vstack((np.arange(seeds), np.random.default_rng(spec["bootstrap_seed"]).integers(
        seeds, size=(spec["bootstrap_draws"], seeds))))
    cells = [{"center": c, "geometry": label, "radial_step": step, "width": w, "origin_scale": s,
              **summarize_cell(group, draws, seeds, spec["widths"])}
             for (c, label, step, w, s), group in sorted(by_cell.items())]
    reversal = gap_reversal(cells, spec)
    output_json(artifact(output, "results.json"), {"protocol_sha256": spec_hash, "profile_sha256": hashes,
                "receipts_sha256": sha256(receipts), "checkpoints": len(source), "max_v72_endpoint_difference": max(errors),
                "gap_reversal": reversal, "cells": cells})
    for row in primary_rows(cells, spec):
        print(row["center"], "native insertion-cost recovery", native(row)["birth_recovery"]["cost"], flush=True)
    print("Gap sign reversal", reversal, flush=True)
    plot_results(cells, spec, output)


def plot_results(cells, spec, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.6), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.12, h_pad=0.08)
    recovered, components, *correlations = axes.flat
    colors = {"birth": "#433761", "spectral": "#206575", "occupation": "#ab603d", "geometry": "#727078"}

    def mark(axis, x, value, color, label, factor=1):
        if value["interval"] is not None:
            axis.vlines(x, *[factor * v for v in value["interval"]], color=color)
            axis.plot(x, factor * value["estimate"], "o", color=color, label=label)

    widths = spec["widths"]
    centers = spec["new_centers"]
    top = {(row["center"], row["width"]): row for row in cells
           if (row["geometry"], row["radial_step"], row["origin_scale"]) == (*PRIMARY_GEOMETRY, 1.0)}
    for index, center in enumerate(centers):
        for offset, width, color in ((-0.13, widths[0], "#206575"), (0.13, widths[1], "#ab603d")):
            values = native(top[center, width])
            mark(recovered, index + offset, values["birth_recovery"]["cost"], color,
                 f"Width {width:g}" if index == 0 else None, 100)
        values = native(top[center, widths[0]])
        for offset, name in ((-.21, "spectral"), (0, "occupation"), (.21, "geometry")):
            mark(components, index + offset, values["components"][name]["rms"], colors[name],
                 name.title() if index == 0 else None, 100)
    recovered.set(title="Insertion-cost recovery", ylabel="Squared birth contribution recovered (%)")
    recovered.axhline(100, color="#777777", linewidth=0.75, linestyle=":")
    components.set(title="Narrow-bath birth components", ylabel="RMS contribution (percentage points)")
    for axis in (recovered, components):
        axis.set(xticks=range(len(centers)), xticklabels=centers, xlim=(-0.42, len(centers) - 0.58), xlabel="Window center")
    for axis, origin in zip(correlations, widths):
        row = top[centers[0], origin]
        for index, scenario in enumerate(row["birth_widths"]):
            for offset, name in ((-.21, "birth"), (0, "spectral"), (.21, "occupation")):
                mark(axis, index + offset, scenario["gap_correlation"][name], colors[name], name.title() if index == 0 else None)
        axis.axhline(0, color="#777777", linewidth=0.75)
        axis.set(title=f"{centers[0]} · frozen width-{origin:g} cohort", ylabel="Correlation with insertion-gap change",
                 xticks=range(len(widths)), xticklabels=[f"{w:g}" for w in widths], xlabel="Birth-side half-width",
                 xlim=(-0.42, len(widths) - 0.58), ylim=(-1.08, 1.08))
    for axis in axes.flat:
        axis.grid(axis="y", alpha=0.22)
        if axis.get_legend_handles_labels()[0]:
            axis.legend(fontsize=8, loc="center")
    fig.suptitle("Elastic insertion-cost swaps · autonomous front at full shift")
    fig.savefig(artifact(output, "birth_swap_effects.png"), dpi=165)
    plt.close(fig)
