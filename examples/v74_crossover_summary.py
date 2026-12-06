"""Score the frozen birth forecasts and locate paired gap-response crossovers."""

from collections import defaultdict
import json

import numpy as np

from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, sha256, stream_rows
from examples.v65_elastic_shift import estimate
from examples.v70_live_detuning import identity, read_json
from examples.v71_exact_resize import RATE_TOLERANCE
from examples.v72_channel_attribution import keys_for
from examples.v73_birth_swaps import artifact as v73_artifact
from examples.v74_birth_crossover import (
    BENCHMARKS, FORECASTS, WIDTH_GRID, archive_folders, artifact, indexed_records, load_inputs, verify_freeze,
)


CURVES = (*FORECASTS, *BENCHMARKS)


def effects_at_checkpoint(key, prediction, point, frozen, observed, old):
    pkey, lkey = keys_for(key, point)
    if frozen[:2] != (pkey, lkey) or observed[:2] != (pkey, lkey) or old["checkpoint_sha256"] != prediction["checkpoint_sha256"]:
        raise ValueError("The live evaluation or forecast belongs to another frozen checkpoint")
    effect = birth_effects(key, prediction, frozen[2], observed[2])
    errors = []
    for pair in old["birth_widths"]:
        i = WIDTH_GRID.index(pair["birth_width"])
        errors.extend((abs(effect["exact_birth"][i] - pair["birth"]), abs(effect["exact_cost"][i] - pair["cost"])))
    worst = max(errors)
    if worst > RATE_TOLERANCE:
        raise ValueError("An exact width endpoint disagrees with v73")
    return {**effect, "max_v73_endpoint_difference": worst}


def birth_effects(key, prediction, f, o):
    """Compute direct birth and symmetric insertion-cost effects from the frozen curves."""
    p0, p1 = (np.asarray(f[k]) for k in ("probability_at_prepared_cost", "probability_at_live_cost"))
    l0, l1 = (np.asarray(o[k]) for k in ("probability_at_prepared_cost", "probability_at_live_cost"))
    finite = np.asarray(f["finite"])
    exact_birth = l1 - p0
    exact_cost = (finite + l1 - l0) / 2
    spectral = np.asarray(f["slope_spectral"])
    occupation = np.asarray(f["slope_occupation"])
    slope = np.asarray(f["slope"])
    pieces = (p0, p1, l0, l1, finite, exact_birth, exact_cost, spectral, occupation, slope)
    if any(x.shape != (len(WIDTH_GRID),) or not np.isfinite(x).all() for x in pieces):
        raise ValueError("A birth response curve is incomplete")
    if max(np.max(np.abs(finite - (p1 - p0))), np.max(np.abs(slope - spectral - occupation))) > RATE_TOLERANCE:
        raise ValueError("The slope or finite-cost forecast is inconsistent with its frozen values")
    if min(min(arr) for arr in (p0, p1, l0, l1)) < 0 or max(max(arr) for arr in (p0, p1, l0, l1)) > 1:
        raise ValueError("An exact growth probability is outside [0, 1]")
    return {"center": key[0], "geometry": key[1], "radial_step": key[2], "origin_width": key[3], "replicate": key[4],
            "origin_scale": prediction["scale"], "checkpoint_sha256": prediction["checkpoint_sha256"],
            "gap_change": f["gap_change"], "cost_change": f["cost_change"], "slope": f["slope"], "finite": f["finite"],
            "slope_spectral": f["slope_spectral"], "slope_occupation": f["slope_occupation"],
            "exact_birth": exact_birth.tolist(), "exact_cost": exact_cost.tolist()}


def load_receipt_inputs(output, archive):
    source, _, dependencies = load_inputs(archive)
    spec_path = artifact(output, "protocol.json")
    spec = read_json(spec_path)
    if spec["input_sha256"] != dependencies or spec["birth_width_grid"] != list(WIDTH_GRID):
        raise ValueError("The full-width benchmark has different frozen inputs")
    forecasts, binding, forecast_error = verify_freeze(output)
    observed, observed_hashes, observed_error = indexed_records(output, "evaluate", binding)
    _, _, _, v73 = archive_folders(archive)
    old = {}
    for row in stream_rows(v73_artifact(v73, "receipts.jsonl")):
        key = (*identity(row), row["origin_scale"])
        if key in old:
            raise ValueError("A v73 receipt repeats")
        old[key] = row
    cohort = {(*key, pred["scale"]) for key, pred, _ in source}
    if observed.keys() != cohort or forecasts.keys() != cohort or old.keys() != cohort:
        raise ValueError("The width-grid forecasts, live evaluations and v73 references have different checkpoints")
    return spec, source, forecasts, observed, old, binding, observed_hashes, max(forecast_error, observed_error)


def correlations(gap, values, draws):
    """Draw whole seed indices and preserve the same resampling at every width."""
    x, y = gap[draws], values[draws]
    valid = np.isfinite(x)
    counts = valid.sum(axis=1)
    xmean = np.divide(np.nansum(x, axis=1), counts, out=np.zeros(len(counts)), where=counts > 0)
    ymean = np.divide(np.nansum(y, axis=1), counts[:, None], out=np.zeros((len(counts), values.shape[1])),
                      where=counts[:, None] > 0)
    xd = np.where(valid, x - xmean[:, None], 0.0)
    yd = np.where(valid[:, :, None], y - ymean[:, None, :], 0.0)
    den = np.sqrt(np.sum(xd**2, axis=1)[:, None] * np.sum(yd**2, axis=1))
    return np.divide(np.einsum("ij,ijk->ik", xd, yd), den, out=np.full_like(den, np.nan), where=den != 0)


def upward_crossings(curves, widths):
    rising = (curves[:, :-1] < 0) & (curves[:, 1:] >= 0)
    flat_zero = np.any((curves[:, :-1] == 0) & (curves[:, 1:] == 0), axis=1)
    valid = (np.isfinite(curves).all(axis=1) & (curves[:, 0] < 0) & (curves[:, -1] > 0)
             & (rising.sum(axis=1) == 1) & ~flat_zero)
    left = np.where(valid, np.argmax(rising, axis=1), -1)
    roots = np.full(len(curves), np.nan)
    accepted = np.flatnonzero(valid)
    i = left[accepted]
    a, b = curves[accepted, i], curves[accepted, i + 1]
    grid = np.asarray(widths)
    roots[accepted] = grid[i] - a * (grid[i + 1] - grid[i]) / (b - a)
    return left, roots


def reversal(curves, grid):
    per_width = [estimate(curves[:, i]) for i in range(len(grid))]
    left, roots = upward_crossings(curves, grid)
    start, end = per_width[0]["interval"], per_width[-1]["interval"]
    point = int(left[0])
    robust = bool(point >= 0 and start is not None and end is not None and start[1] < 0 < end[0])
    return {"curve": per_width, "bracket": [grid[point], grid[point + 1]] if point >= 0 else None,
            "crossing": estimate(roots), "bootstrap_crossing_fraction": float(np.isfinite(roots[1:]).mean()), "supported": robust}


def summarize(rows, draws, seeds, grid):
    indices = [row["replicate"] for row in rows]
    gap = np.full(seeds, np.nan)
    gap[indices] = [row["gap_change"] for row in rows]
    by_model, reversals = {}, {}
    for model in CURVES:
        values = np.full((seeds, len(grid)), np.nan)
        values[indices] = [row[model] for row in rows]
        by_model[model] = values
        reversals[model] = reversal(correlations(gap, values, draws), grid)
    errors = {}
    for model in FORECASTS:
        errors[model] = {}
        for target in BENCHMARKS:
            diff = by_model[model] - by_model[target]
            per_seed = np.full(seeds, np.nan)
            per_seed[indices] = np.mean(diff[indices]**2, axis=1)
            sample = per_seed[draws]
            count = np.isfinite(sample).sum(axis=1)
            mse = np.divide(np.nansum(sample, axis=1), count, out=np.full(len(sample), np.nan), where=count > 0)
            errors[model][target] = estimate(np.sqrt(mse))
    exact = reversals["exact_birth"]
    matches = {name: bool(exact["supported"] and reversals[name]["supported"] and exact["bracket"] == reversals[name]["bracket"])
               for name in FORECASTS}
    return {"count": len(rows), "responses": reversals, "rmse": errors, "forecast_matches": matches}


def primary_cells(cells):
    return [row for row in cells if (row["geometry"], row["radial_step"], row["origin_scale"]) == (*PRIMARY_GEOMETRY, 1.0)]


def report(output, archive):
    spec, source, forecasts, evaluations, old, binding, hashes, native_error = load_receipt_inputs(output, archive)
    groups, errors = defaultdict(list), []
    path = artifact(output, "receipts.jsonl")
    temporary = path.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as stream:
        for key, pred, point in source:
            full_key = (*key, pred["scale"])
            row = effects_at_checkpoint(key, pred, point, forecasts[full_key], evaluations[full_key], old[full_key])
            errors.append(row["max_v73_endpoint_difference"])
            groups[(*key[:-1], pred["scale"])].append(row)
            stream.write(json.dumps(row, allow_nan=False) + "\n")
    temporary.replace(path)
    seeds = spec["fresh_seeds"]
    draws = np.vstack((np.arange(seeds), np.random.default_rng(spec["bootstrap_seed"]).integers(
        seeds, size=(spec["bootstrap_draws"], seeds))))
    cells = [{"center": c, "geometry": geo, "radial_step": step, "origin_width": w, "origin_scale": s,
              **summarize(group, draws, seeds, spec["birth_width_grid"])} for (c, geo, step, w, s), group in sorted(groups.items())]
    output_json(artifact(output, "results.json"), {"protocol_sha256": sha256(artifact(output, "protocol.json")),
                "frozen_forecast_sha256": binding, "evaluation_sha256": hashes, "receipts_sha256": sha256(path),
                "checkpoints": len(source), "max_v72_rate_difference": native_error, "max_v73_endpoint_difference": max(errors),
                "cells": cells})
    for row in primary_cells(cells):
        print(row["center"], row["origin_width"], "crossing estimates",
              {name: (curve["bracket"], curve["crossing"]["estimate"], curve["supported"])
               for name, curve in row["responses"].items()}, flush=True)
    plot_results(cells, spec, output)


def plot_results(cells, spec, output, *, destination=None):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10.1, 7.0), sharex=True, sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.11, h_pad=0.07)
    grid = spec["birth_width_grid"]
    for axis, cell in zip(axes.flat, primary_cells(cells)):
        exact = cell["responses"]["exact_birth"]
        band = exact["curve"]
        intervals = [v["interval"] or (np.nan, np.nan) for v in band]
        axis.fill_between(grid, [v[0] for v in intervals], [v[1] for v in intervals],
                          color="#356378", alpha=.15, label="Exact 95% interval")
        for name, label, color, style in (("exact_birth", "Exact birth", "#214e64", "-"),
                                          ("slope", "Prepared slope", "#993f29", "--"),
                                          ("finite", "Prepared finite cost", "#4a806c", ":")):
            curve = cell["responses"][name]["curve"]
            axis.plot(grid, [v["estimate"] for v in curve], style, marker="." if name == "exact_birth" else None,
                      linewidth=1.7, color=color, label=label)
        axis.axhline(0, color="#737575", linewidth=0.8)
        axis.set(title=f"{cell['center']} · origin width {cell['origin_width']:g}", ylim=(-1.02, 1.02), xticks=grid)
        axis.grid(axis="y", alpha=0.16)
    for axis in axes[:, 0]:
        axis.set_ylabel("Correlation with insertion-gap change")
    for axis in axes[-1]:
        axis.set_xlabel("Birth-side bath half-width")
    axes[0, 0].legend(fontsize=8, loc="center left")
    fig.suptitle("Frozen birth forecasts and live crossover tests · full-shift autonomous cohorts")
    fig.savefig(destination or artifact(output, "birth_width_crossover.png"), dpi=165)
    plt.close(fig)
