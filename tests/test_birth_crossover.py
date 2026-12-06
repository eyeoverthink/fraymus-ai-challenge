import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from examples.v64_rate_audit import output_json, sha256
from examples.v70_live_detuning import GEOMETRY_KEYS
from examples.v74_birth_crossover import artifact, path_for, probability_curve, rates_on_grid, verify_freeze
from examples.v74_crossover_summary import correlations, reversal, upward_crossings


class BirthCrossoverTests(TestCase):
    def test_spectral_and_occupation_derivatives_sum_to_the_finite_difference(self):
        energies = np.array([[.5, 1.6, 2.3], [.8, 1.3, 2.1]])
        strengths = np.array([[.3, .2, .4], [.2, .2, .3]])
        cost, increment = .17, 1e-6
        at_cost, _, spectral, occupation = rates_on_grid(energies, strengths, (cost, cost), derivative=True)
        low, high, _, _ = rates_on_grid(energies, strengths, (cost - increment, cost + increment), derivative=False)
        np.testing.assert_allclose((high - low) / (2 * increment), spectral + occupation, rtol=1e-8, atol=1e-9)
        indices, weights = np.array([1, 0, 1]), np.array([.15, .65, .2])
        loss = np.array([.8, .5, .7]), np.array([1.4, .1, .9])
        _, slopes = probability_curve(at_cost, indices, weights, loss, (spectral, occupation))
        p0, _ = probability_curve(low, indices, weights, loss)
        p1, _ = probability_curve(high, indices, weights, loss)
        np.testing.assert_allclose((p1 - p0) / (2 * increment), sum(slopes), rtol=1e-8, atol=1e-9)

    def test_crossing_requires_a_single_upward_bracket_and_keeps_missing_draws(self):
        grid = (.18, .21, .24, .27)
        curves = np.array([[-1, -.3, .6, .8], [-1, -.5, -.4, -.3], [-1, 1, -1, 1], [-1, 0, 0, 1]])
        left, roots = upward_crossings(curves, grid)
        np.testing.assert_equal(left, [1, -1, -1, -1])
        self.assertAlmostEqual(roots[0], .22)
        self.assertTrue(np.isnan(roots[1:]).all())
        summary = reversal(np.array([curves[0]] * 9 + [curves[1]]), grid)
        self.assertFalse(summary["supported"])
        self.assertEqual(summary["bracket"], [.21, .24])
        self.assertAlmostEqual(summary["bootstrap_crossing_fraction"], 8 / 9)

    def test_gap_correlations_keep_one_seed_draw_for_every_width(self):
        gap = np.array([0.0, np.nan, 2.0, 4.0])
        values = np.column_stack((-gap, gap, np.where(np.isfinite(gap), 0, np.nan)))
        draws = np.array([[0, 1, 2, 3], [1, 1, 1, 1], [0, 3, 3, 3]])
        result = correlations(gap, values, draws)
        np.testing.assert_allclose(result[[0, 2], :2], [[-1, 1], [-1, 1]])
        self.assertTrue(np.isnan(result[1]).all() and np.isnan(result[:, 2]).all())

    def test_forecast_manifest_rejects_a_rewritten_forecast(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec = artifact(root, "protocol.json")
            output_json(spec, {"widths": [.18, .36]})
            binding = sha256(spec)
            files = {}
            for geometry in GEOMETRY_KEYS:
                path = path_for(root, geometry, "forecast")
                key = [245, *geometry, .18, 0, 1.0]
                row = {"prepared_key": ["prepared"], "live_key": ["live"], "binding_sha256": binding,
                       "max_native_rate_difference": 0, "records": [{"key": key, "slope": [0.04]}]}
                path.write_text(json.dumps(row) + "\n", encoding="utf-8")
                files[path.name] = sha256(path)
            output_json(artifact(root, "forecast_manifest.json"), {"protocol_sha256": binding, "forecast_sha256": files,
                        "checkpoints": len(files), "max_native_rate_difference": 0})
            self.assertEqual(len(verify_freeze(root)[0]), len(GEOMETRY_KEYS))
            path.write_text(path.read_text().replace("0.04", "0.05"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "changed after the freeze"):
                verify_freeze(root)
