import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from examples.v61_arrival_retention import PRIMARY_GEOMETRY
from examples.v64_rate_audit import output_json, prepare_rings, sha256
from examples.v70_live_detuning import GEOMETRY_KEYS
from examples.v71_exact_resize import exact_resize, target_solver
from examples.v72_channel_attribution import keys_for
from examples.v75_crossover_rates import birth_stage, fixed_deletion, load_loss_group, path_for, snapshot_hashes, verify_forecast
from examples.v75_crossover_summary import primary_scores
from examples.v75_crossover_transfer import artifact, validate_checkpoint


class CrossoverTransferTests(TestCase):
    def test_fixed_native_losses_match_exact_resize_without_evaluating_a_birth_spectrum(self):
        size = 14
        phases, prepared = prepare_rings((size,))[None, .0625]
        for uniform in (False, True):
            args = prepared[size], phases, None, .0625, uniform
            widths = {.18: {2}, .36: {5}}
            expected, _, ref = exact_resize(*args, {(w, 1.0): modes for w, modes in widths.items()},
                                            banded=False, capture_channels=True)
            solve = target_solver(uniform, banded=False)
            sizes = []

            def deletion_only(state):
                sizes.append(len(state.birth_ranks))
                return solve(state)

            with patch("examples.v75_crossover_rates.target_solver", return_value=deletion_only):
                actual, profile, residual = fixed_deletion(*args, widths, banded=False)
            self.assertEqual(sizes, [size - 1] * size)
            self.assertLess(residual, 1e-13)
            for key, value in profile.items():
                self.assertEqual(value, ref[key])
            for a, e in zip(actual, expected):
                self.assertEqual(a["width"], e["width"])
                self.assertEqual(a["scale"], 1.0)
                self.assertNotIn("birth_by_mode", a)
                np.testing.assert_allclose(a["loss_by_mode"], e["loss_by_mode"], atol=1e-13)
            if uniform:
                geometry = next(g for g in GEOMETRY_KEYS if g[0] == "Uniform hopping")
                key = "prepared", *geometry, size
                with TemporaryDirectory() as directory:
                    path = path_for(Path(directory), geometry, "loss")
                    row = {"key": key, "binding_sha256": "checkpoint-binding", "max_loss_rate_difference": residual,
                           "source": profile, "cases": actual}
                    path.write_text(json.dumps(row) + "\n", encoding="utf-8")
                    self.assertIn(key, load_loss_group(path, "checkpoint-binding", {key: widths}, geometry))

    def test_a_partial_path_without_an_arrival_cannot_count_as_a_checkpoint(self):
        spec = {"checkpoint": 16, "start_offset": 8, "radius": 16}
        row = {"path": {"sizes": [229, 228], "resets": 0, "censored": False}, "checkpoint": None,
               "status": "absorbed_before_probe", "checkpoint_sha256": None}
        with self.assertRaisesRegex(ValueError, "trajectory"):
            validate_checkpoint(row, 221, spec)
        row["path"]["sizes"] = list(range(229, 220, -1))
        validate_checkpoint(row, 221, spec)

    def test_live_stage_requires_forecast_and_rejects_post_freeze_edits(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            output_json(artifact(root, "protocol.json"), {})
            artifact(root, "checkpoints.jsonl").write_text("", encoding="utf-8")
            with patch("examples.v75_crossover_rates.run_jobs") as worker:
                with self.assertRaises(FileNotFoundError):
                    birth_stage(root, [], {}, "loss-binding", 1, False, "evaluate")
                worker.assert_not_called()
            files, source = {}, []
            for geometry in GEOMETRY_KEYS:
                key = 221, *geometry, .18, 0
                point = {"size": 229, "state": {}}
                source.append((key, {"scale": 1.0}, point))
                prepared, live = keys_for(key, point)
                row = {"prepared_key": prepared, "live_key": live, "binding_sha256": "loss-binding",
                       "max_native_rate_difference": None, "records": [{"key": [*key, 1.0], "slope": [0.04]}]}
                path = path_for(root, geometry, "forecast")
                path.write_text(json.dumps(row) + "\n", encoding="utf-8")
                files[path.name] = sha256(path)
            output_json(artifact(root, "forecast_manifest.json"),
                        {**snapshot_hashes(root), "loss_manifest_sha256": "loss-binding", "forecast_sha256": files,
                         "checkpoints": len(source)})
            self.assertEqual(len(verify_forecast(root, source, "loss-binding")[0]), len(source))
            path.write_text(path.read_text().replace("0.04", "0.05"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "after the freeze"):
                verify_forecast(root, source, "loss-binding")

    def test_transfer_requires_the_same_support_call_and_supported_bracket(self):
        def cohort(center, width, supported, forecast, bracket_match):
            return {"center": center, "origin_width": width, "geometry": PRIMARY_GEOMETRY[0],
                    "radial_step": PRIMARY_GEOMETRY[1], "origin_scale": 1.0,
                    "responses": {"exact_birth": {"supported": supported},
                                  "slope": {"supported": forecast}, "finite": {"supported": forecast}},
                    "forecast_matches": {"slope": bracket_match, "finite": bracket_match}}

        cells = [cohort(221, .18, True, True, False), cohort(221, .36, False, False, False),
                 cohort(557, .18, True, True, True), cohort(557, .36, False, True, False)]
        spec = {"new_centers": [221, 557], "widths": [.18, .36]}
        score = primary_scores(cells, spec)
        self.assertEqual(score["exact_supported"], 2)
        self.assertEqual(score["forecasts"]["finite"]["classification_matches"], 3)
        self.assertEqual(score["forecasts"]["finite"]["supported_bracket_matches"], 1)
        self.assertEqual(score["forecasts"]["finite"]["matches"], 2)
