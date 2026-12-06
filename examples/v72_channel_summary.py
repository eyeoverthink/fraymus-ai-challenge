"""Score rate swaps and summarize the geometry of individual deletion channels."""

from collections import defaultdict
import json

import numpy as np

from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, sha256, stream_rows
from examples.v65_elastic_shift import estimate
from examples.v70_live_detuning import GEOMETRY_KEYS, SCALES, read_json
from examples.v71_exact_resize import RATE_TOLERANCE
from examples.v71_rate_oracle import mean_draws
from examples.v72_channel_attribution import (
    AGE_BREAKS, AGE_LABELS, BOOTSTRAP_DRAWS, BOOTSTRAP_SEED, GAP_BREAKS, GAP_LABELS, TOP_SITE_FRACTION,
    artifact, canonical_transport, keys_for, load_inputs, profile_path, require_rate_closure, swapped_probability,
)


CHANNELS = ("birth", "loss")
GROUPS = {"gap": GAP_LABELS, "age": AGE_LABELS}


def array(cell, feature):
    return np.asarray(cell[feature])


def geometry_attribution(prepared, live, alignment):
    prep_order, live_order, weights = alignment
    q00, q10, q01, q11, birth, loss = swapped_probability(
        array(prepared, "birth_by_mode")[prep_order], array(prepared, "loss_by_mode")[prep_order],
        array(live, "birth_by_mode")[live_order], array(live, "loss_by_mode")[live_order], weights)
    if max(abs(q00 - prepared["canonical"]), abs(q11 - live["canonical"])) > RATE_TOLERANCE:
        raise ValueError("Canonical alignment changed the endpoint probability")
    return {"prepared": q00, "birth_swap": q10, "loss_swap": q01, "live": q11, "birth": birth, "loss": loss}


def elastic_attribution(zero, full, weights):
    q00, q10, q01, q11, birth, loss = swapped_probability(
        array(zero, "birth_by_mode"), array(zero, "loss_by_mode"), array(full, "birth_by_mode"),
        array(full, "loss_by_mode"), weights)
    return {"zero": q00, "birth_shift_only": q10, "loss_shift_only": q01, "full": q11, "birth": birth, "loss": loss}


def site_statistics(source, zero, full):
    gap = (array(source, "left_gap") + array(source, "right_gap")) / 2
    age = array(source, "age_fraction")
    hz0, hz1 = array(zero, "deletion_hazards"), array(full, "deletion_hazards")
    response = hz1 - hz0
    absolute = np.abs(response)
    absolute_total = float(absolute.sum())
    size = len(response)
    k = int(np.ceil(TOP_SITE_FRACTION * size))
    concentration = float(np.partition(absolute, size - k)[size - k:].sum() / absolute_total) if absolute_total else None
    dimensions = {}
    for kind, features, breaks in (("gap", gap, GAP_BREAKS), ("age", age, AGE_BREAKS)):
        assigned = np.searchsorted(breaks, features, side="right")
        bins = []
        for i, label in enumerate(GROUPS[kind]):
            selected = assigned == i
            bins.append({"label": label, "site_share": float(selected.mean()),
                         "hazard_zero": float(hz0[selected].sum() / size), "hazard_full": float(hz1[selected].sum() / size),
                         "elastic_response_share": (float(absolute[selected].sum() / absolute_total)
                                                    if absolute_total else None)})
        dimensions[kind] = bins
    return {"site_count": size, "mean_hazard_zero": float(hz0.mean()), "mean_hazard_full": float(hz1.mean()),
            "absolute_elastic_change": absolute_total / size, "top_decile_response_share": concentration,
            "groups": dimensions}


def rate_cells(profile, width):
    result = {row["scale"]: row for row in profile["cases"] if row["width"] == width}
    if result.keys() != set(SCALES):
        raise ValueError("A ring is missing one of its elastic evaluations")
    return result


def checkpoint_receipt(key, prediction, prepared, live, old):
    center, label, step, width, seed = key
    old_scale = prediction["scale"]
    ref, carried = rate_cells(prepared, width), rate_cells(live, width)
    mode = next(row for row in carried[old_scale]["modes"] if row["level"] == old["source_mode_rates"]["level"])
    verification = max(abs(ref[old_scale]["canonical"] - old["prepared_canonical"]),
                       abs(carried[old_scale]["canonical"] - old["live_canonical"]),
                       *(abs(mode[field] - old["source_mode_rates"][field]) for field in ("growth_rate", "loss_rate")))
    if verification > RATE_TOLERANCE:
        raise ValueError("The traced channel sums disagree with the exact v71 receipt")
    alignment = canonical_transport(prepared["source"], live["source"])
    geometry = {scale: geometry_attribution(ref[scale], carried[scale], alignment) for scale in SCALES}
    sides = {"prepared": (prepared["source"], ref), "live": (live["source"], carried)}
    elastic, sites, births = {}, {}, {}
    for name, (source, arms) in sides.items():
        weights = array(source, "mode_weights")
        elastic[name] = elastic_attribution(arms[0.0], arms[1.0], weights)
        sites[name] = site_statistics(source, arms[0.0], arms[1.0])
        births[name] = {"insertion_slot": source["insertion_slot"], "insertion_gap": source["insertion_gap"],
                        "elastic_shift": source["birth_shift"],
                        "mean_hazard_zero": float(weights @ array(arms[0.0], "birth_by_mode")),
                        "mean_hazard_full": float(weights @ array(arms[1.0], "birth_by_mode"))}
    delta_elastic = {channel: elastic["live"][channel] - elastic["prepared"][channel] for channel in CHANNELS}
    change = (geometry[1.0]["live"] - geometry[1.0]["prepared"]) - (geometry[0.0]["live"] - geometry[0.0]["prepared"])
    if abs(sum(delta_elastic.values()) - change) > RATE_TOLERANCE:
        raise ValueError("The elastic interaction does not close")
    return {"center": center, "geometry": label, "radial_step": step, "width": width, "replicate": seed,
            "origin_scale": old_scale, "checkpoint_sha256": prediction["checkpoint_sha256"],
            "prepared_key": prepared["key"], "live_key": live["key"], "v71_difference": verification,
            "geometry_swaps": {"zero": geometry[0.0], "full": geometry[1.0]}, "elastic_swaps": elastic,
            "elastic_interaction": delta_elastic, "birth_channel": births, "deletion_sites": sites}


def finite_mean(values):
    valid = np.isfinite(values)
    n = valid.sum(axis=1)
    return np.divide(np.nansum(values, axis=1), n, out=np.full(len(n), np.nan), where=n > 0)


def summaries(values, draws):
    data = values[draws]
    return {"mean": estimate(finite_mean(data)), "rms": estimate(np.sqrt(finite_mean(data**2)))}


def joint_correlation(a, b, draws):
    x, y = a[draws], b[draws]
    common = np.isfinite(x) & np.isfinite(y)
    x, y = np.where(common, x, np.nan), np.where(common, y, np.nan)
    dx, dy = x - finite_mean(x)[:, None], y - finite_mean(y)[:, None]
    den = np.sqrt(np.nansum(dx**2, axis=1) * np.nansum(dy**2, axis=1))
    return estimate(np.divide(np.nansum(dx * dy, axis=1), den, out=np.full(len(den), np.nan), where=den > 0))


def summarize_cell(rows, draws, fresh_seeds):
    def series(get):
        out = np.full(fresh_seeds, np.nan)
        for row in rows:
            value = get(row)
            if value is not None:
                out[row["replicate"]] = value
        return out

    def summary(get):
        return estimate(finite_mean(series(get)[draws]))

    geometry = {}
    for scale in ("zero", "full"):
        fields = {name: series(lambda r: r["geometry_swaps"][scale][name]) for name in CHANNELS}
        fields["total"] = fields["birth"] + fields["loss"]
        geometry[scale] = {name: summaries(data, draws) for name, data in fields.items()}
        rms_difference = np.sqrt(finite_mean(fields["loss"][draws]**2)) - np.sqrt(finite_mean(fields["birth"][draws]**2))
        geometry[scale]["loss_rms_minus_birth_rms"] = estimate(rms_difference)
    shift_change = {name: summaries(series(lambda r: r["elastic_interaction"][name]), draws) for name in CHANNELS}
    site = {"live_top_decile": summary(lambda r: r["deletion_sites"]["live"]["top_decile_response_share"]),
            "prepared_top_decile": summary(lambda r: r["deletion_sites"]["prepared"]["top_decile_response_share"]),
            "live_response_mass": summary(lambda r: r["deletion_sites"]["live"]["absolute_elastic_change"]),
            "groups": {}}
    for axis, labels in GROUPS.items():
        bins = []
        for i, label in enumerate(labels):
            def group(row, side):
                return row["deletion_sites"][side]["groups"][axis][i]

            def elastic_mass(row, side):
                g = group(row, side)
                return g["hazard_full"] - g["hazard_zero"]

            bins.append({"label": label, "site_share": summary(lambda r: group(r, "live")["site_share"]),
                         "live_elastic_response_share": summary(lambda r: group(r, "live")["elastic_response_share"]),
                         "geometry_loss_rate_change_full": summary(lambda r: group(r, "live")["hazard_full"]
                                                                   - group(r, "prepared")["hazard_full"]),
                         "live_elastic_rate_change": summary(lambda r: elastic_mass(r, "live")),
                         "geometry_elastic_rate_interaction": summary(lambda r: elastic_mass(r, "live")
                                                                     - elastic_mass(r, "prepared"))})
        site["groups"][axis] = bins

    def birth_change(field):
        return series(lambda r: r["birth_channel"]["live"][field] - r["birth_channel"]["prepared"][field])

    birth_effect = series(lambda r: r["geometry_swaps"]["full"]["birth"])
    birth = {field: {"change": estimate(finite_mean(birth_change(field)[draws])),
                     "correlation_with_birth_contribution": joint_correlation(birth_change(field), birth_effect, draws)}
             for field in ("insertion_gap", "elastic_shift")}
    return {"count": len(rows), "geometry_contributions": geometry, "elastic_interaction": shift_change,
            "live_elastic_shift": {name: summaries(series(lambda r: r["elastic_swaps"]["live"][name]), draws)
                                   for name in CHANNELS},
            "birth_channel": birth, "deletion_sites": site}


def primary_cells(result, spec):
    return [row for row in result if (row["geometry"], row["radial_step"], row["width"], row["origin_scale"]) ==
            (*PRIMARY_GEOMETRY, spec["primary_width"], 1.0)]


def primary_direction(cells, centers):
    intervals = [row["geometry_contributions"]["full"]["loss_rms_minus_birth_rms"]["interval"] for row in cells]
    if len(intervals) == len(centers) and all(interval is not None for interval in intervals):
        if all(interval[0] > 0 for interval in intervals):
            return "loss"
        if all(interval[1] < 0 for interval in intervals):
            return "birth"
    return "unresolved"


def load_profiles(path, spec_hash):
    profiles, checks = {}, []
    for row in stream_rows(path):
        key = tuple(row["key"])
        if key in profiles or row["protocol_sha256"] != spec_hash:
            raise ValueError("A channel profile repeats or refers to another protocol")
        checks.append(require_rate_closure(row))
        profiles[key] = row
    return profiles, max(checks)


def report(output, v70, v71):
    source, _, dependencies, baseline = load_inputs(v70, v71)
    protocol_path = artifact(output, "protocol.json")
    spec = read_json(protocol_path)
    if spec["inputs_sha256"] != dependencies:
        raise ValueError("Frozen inputs changed since the channel calculation")
    spec_hash = sha256(protocol_path)
    hashes, rate_checks, endpoint_checks = {}, [], []
    by_cell = defaultdict(list)
    receipt_file = artifact(output, "receipts.jsonl")
    tmp = receipt_file.with_suffix(".jsonl.tmp")
    with tmp.open("w", encoding="utf-8") as stream:
        for geometry in GEOMETRY_KEYS:
            path = profile_path(output, geometry)
            hashes[path.name] = sha256(path)
            profiles, residual = load_profiles(path, spec_hash)
            rate_checks.append(residual)
            for key, prediction, point in source:
                if key[1:3] != geometry:
                    continue
                fresh, live = keys_for(key, point)
                old = baseline[(*key, prediction["scale"])]
                receipt = checkpoint_receipt(key, prediction, profiles[fresh], profiles[live], old)
                endpoint_checks.append(receipt["v71_difference"])
                cell = (*key[:-1], prediction["scale"])
                by_cell[cell].append(receipt)
                stream.write(json.dumps(receipt, allow_nan=False) + "\n")
            del profiles
    tmp.replace(receipt_file)
    seeds = spec["fresh_seeds"]
    draws = np.vstack((np.arange(seeds), np.random.default_rng(spec["bootstrap_seed"]).integers(
        seeds, size=(spec["bootstrap_draws"], seeds))))
    cells = [{"center": c, "geometry": label, "radial_step": step, "width": w, "origin_scale": s,
              **summarize_cell(group, draws, seeds)} for (c, label, step, w, s), group in sorted(by_cell.items())]
    primary = primary_cells(cells, spec)
    direction = primary_direction(primary, spec["new_centers"])
    output_json(artifact(output, "results.json"), {"protocol_sha256": spec_hash, "profile_sha256": hashes,
                "receipts_sha256": sha256(receipt_file), "checkpoints": len(source), "primary_direction": direction,
                "max_site_sum_difference": max(rate_checks), "max_v71_difference": max(endpoint_checks), "cells": cells})
    for row in primary:
        print(row["center"], "full-shift attribution", row["geometry_contributions"]["full"], "top-decile response",
              row["deletion_sites"]["live_top_decile"], flush=True)
    print("Primary attribution", direction, flush=True)
    plot_results(primary, output)


def plot_results(primary, output):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.2), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.11, h_pad=0.07)
    geometry, elastic, neighborhoods, concentration = axes.flat

    def plot_interval(axis, location, value, color, label):
        if value["interval"] is not None:
            axis.vlines(location, *[100 * v for v in value["interval"]], color=color)
            axis.plot(location, 100 * value["estimate"], "o", color=color, label=label)

    for index, cell in enumerate(primary):
        for offset, scale, channel, color in ((-0.24, "zero", "birth", "#a6674d"), (-0.08, "full", "birth", "#803d25"),
                                               (0.08, "zero", "loss", "#65979e"), (0.24, "full", "loss", "#286472")):
            value = cell["geometry_contributions"][scale][channel]["rms"]
            plot_interval(geometry, index + offset, value, color, f"{channel.title()} · {scale} shift" if index == 0 else None)
        for offset, name, color in ((-0.11, "birth", "#803d25"), (0.11, "loss", "#286472")):
            value = cell["live_elastic_shift"][name]["mean"]
            plot_interval(elastic, index + offset, value, color, name.title() if index == 0 else None)
        for offset, name, color in ((-0.11, "prepared", "#a6674d"), (0.11, "live", "#286472")):
            value = cell["deletion_sites"][f"{name}_top_decile"]
            plot_interval(concentration, index + offset, value, color, name.title() if index == 0 else None)
        long = cell["deletion_sites"]["groups"]["gap"][-1]
        for offset, key, label, color in ((-0.11, "site_share", "Share of sites", "#686668"),
                                           (0.11, "live_elastic_response_share", "Share of response", "#286472")):
            plot_interval(neighborhoods, index + offset, long[key], color, label if index == 0 else None)
    geometry.set(title="Geometry change · prepared to live", ylabel="RMS contribution (percentage points)")
    elastic.set(title="Elastic shift · fixed live geometry", ylabel="Mean contribution (percentage points)")
    neighborhoods.set(title="Long-gap sites on the live ring", ylabel="Share (%)")
    concentration.set(title="Most responsive 10% of deletion sites", ylabel="Share of absolute response (%)")
    concentration.axhline(10, color="#777777", linewidth=0.75, linestyle=":")
    for axis, legend_location in zip(axes.flat, ("upper center", "upper right", "center", "upper center")):
        axis.set(xlabel="Window center", xticks=range(len(primary)), xticklabels=[row["center"] for row in primary],
                 xlim=(-0.42, len(primary) - 0.58))
        axis.grid(axis="y", alpha=0.2)
        if axis.get_legend_handles_labels()[0]:
            axis.legend(loc=legend_location, fontsize=8)
    fig.suptitle("Carried-geometry attribution · narrow-bath autonomous front")
    fig.savefig(artifact(output, "channel_effects.png"), dpi=170)
    plt.close(fig)
