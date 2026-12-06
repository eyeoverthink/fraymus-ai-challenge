import importlib.util
from itertools import product
from unittest import TestCase, skipUnless

import numpy as np

from examples.v46_reservoir import biased_reservoirs
from examples.v53_live_geometry import GRID, STIFFNESS, TIME, _spectrum
from examples.v58_finite_thermalization import destination_rates
from examples.v64_rate_audit import prepare_rings, rate_ledger
from examples.v71_exact_resize import exact_resize
from examples.v71_rate_oracle import squared_errors, summarize
from fraymus.live_growth import birth, loss
from fraymus.ring_dynamics import bounded_gap_hopping


class RateOracleTests(TestCase):
    def test_exact_canonical_sum_matches_the_older_audit(self):
        for uniform, size in product((False, True), (13, 14)):
            phases, states = prepare_rings((size,))[None, 0.0625]
            args = states[size], phases, None, 0.0625, uniform
            requests = {(w, s): [2, 4] for w, s in product((0.18, 0.36), (0.0, 1.0))}
            rows, _ = exact_resize(*args, requests, banded=False)
            audit = rate_ledger(*args, (0.18, 0.36), nodes=None, scales=(0.0, 1.0))
            np.testing.assert_allclose([row["canonical"] for row in rows],
                                       [row["up_probability"] for row in audit["scale_probabilities"]], atol=1e-13)

    def test_carried_mode_uses_all_site_deletions_and_averages_their_hazards(self):
        n, mode = 14, 2
        phases, states = prepare_rings((n,))[None, 0.0625]
        state = states[n]
        args = state, phases, None, 0.0625, False
        baths = biased_reservoirs(0.18)
        source = _spectrum(state, False, bounded_gap_hopping)
        grown = birth(state, phases, None, 0.0625, TIME, STIFFNESS, GRID, running=True)
        above = _spectrum(grown, False, bounded_gap_hopping)
        rows, _ = exact_resize(*args, {(0.18, 1.0): [mode]}, banded=False)
        up = destination_rates(state, grown, source, above, grown.ring.insertion, mode, baths,
                               growth=True, uniform=False).sum()
        hazards = []
        for slot in range(n):
            smaller = loss(state, TIME, STIFFNESS, slot=slot)
            below = _spectrum(smaller, False, bounded_gap_hopping)
            hazards.append(destination_rates(smaller, state, below, source, slot, mode, baths,
                                             growth=False, uniform=False).sum())
        rates = rows[0]["modes"][0]
        self.assertAlmostEqual(rates["growth_rate"], up, places=13)
        self.assertAlmostEqual(rates["loss_rate"], np.mean(hazards), places=13)

    @skipUnless(importlib.util.find_spec("scipy"), "Optional banded solver is unavailable")
    def test_banded_destination_basis_preserves_all_odd_and_even_mode_sums(self):
        for n in (15, 16):
            phases, states = prepare_rings((n,))[None, 0.0625]
            args = states[n], phases, None, 0.0625, False, {(0.18, 0.0): [0, 1], (0.36, 1.0): [3, 5]}
            dense, _ = exact_resize(*args, banded=False)
            banded, _ = exact_resize(*args, banded=True)
            for left, right in zip(dense, banded):
                self.assertAlmostEqual(left["canonical"], right["canonical"], places=13)
                for d, b in zip(left["modes"], right["modes"]):
                    for rate in ("growth_rate", "loss_rate"):
                        self.assertAlmostEqual(d[rate], b[rate], places=13)

    def test_exact_brier_differences_equal_expected_sampled_brier_differences(self):
        forecasts = {"constant": 0.4, "prepared": 0.5, "live": 0.6}
        actual = 0.61
        uncentered = np.array([actual * (1 - p)**2 + (1 - actual) * p**2 for p in forecasts.values()])
        np.testing.assert_allclose(squared_errors(forecasts, actual), uncentered - actual * (1 - actual))
        totals = summarize({0: {"prepared_canonical": .57, "live_canonical": .59, "live_actual": actual,
                               "models": forecasts}}, np.zeros((4, 1), dtype=int))
        self.assertAlmostEqual(totals["single_jump_gain_se"]["constant"], .4 * np.sqrt(actual * (1 - actual)))
