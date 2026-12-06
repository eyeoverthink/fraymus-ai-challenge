# Fraymus Gravity AI challenge

Start with [RUN.md](RUN.md) to install, audit v75, and run the challenge.

**Build a predictor that explains when a ring's geometry can reverse the response to a wider bath, even when the elastic cost of adding a site is zero.** Derive one method, make it runnable, and commit to a prediction we can test on fresh simulations.

## The system

Fraymus Gravity is a collection of numerical experiments on reduced gravity, quantum information, and open-system dynamics. This challenge uses its open-ring model, a simulator in which a ring exchanges sites with two driven reservoirs. The quantity to predict is a next-jump growth probability in that simulator.

- **A birth adds a site.** In the autonomous setting, a repulsive deposition rule chooses where it goes based on the history of earlier deposits. Circular springs relax after each resize. The ring carries its geometry and its excitation through the walk.
- **A deletion can remove any site.** Each possible deletion has its own transition rates. A close pair can change the excitation spectrum, so the model uses bounded hopping between neighbors.
- **The bath has two jobs.** A spectral filter favors particular transition energies. An occupation factor controls how likely the bath is to supply or accept a site at those energies. Births and deletions also depend on the overlap of excitation modes before and after the resize. The bath couples to all sites coherently, so their phases can amplify or cancel.

A **prepared** ring is grown monotonically to a given size. A **live** ring of that size comes from a stochastic walk with births and deletions. We compare these two histories at a checkpoint. Then we vary only the birth-side bath width. The deletion rates for both rings, computed at their original bath width, stay fixed.

## What the previous experiments found

The finite-cost forecast keeps the prepared ring's transition spectrum and overlap weights, then evaluates its growth probability at the live ring's elastic insertion cost. At 221 sites, it correctly predicted both crossover brackets, `[0.24, 0.27]`. At 557, it correctly called both autonomous-front cohorts unresolved under the same support rule. It matched four of four primary calls on fresh walks. The local derivative matched one. The v75 run retained 1,211 eligible checkpoints across 40 cohorts.

The **uniform-hopping control** is the opening for this challenge. At 557 sites it had supported exact crossovers in `[0.24, 0.27]` at both original bath widths. The control fixes the electronic hopping and sets elastic insertion costs to zero. The transition overlaps still depend on the site coordinates and embedding at insertion. A forecast based on elastic cost alone returns zero in this case, so the control asks whether an overlap-based prediction can recover the flip.

## Your task

Propose a **geometry correction to the finite-cost forecast**. The correction should predict the live birth response across the seven widths and tell us when to expect a supported crossover. Explain which aspect of the prepared-to-live geometry moves transition weight between frequencies and how that would change the response as the bath widens.

You may use the prepared birth spectrum, the prepared and live source modes, the insertion slot, both insertion costs, both fixed deletion vectors, and the geometry and sparse Hamiltonian of the proposed grown ring. The fast prediction should run without a full eigendecomposition of the live grown ring or a full live source-to-destination transition matrix. A compressed spectral calculation or a geometric approximation is welcome. The same rule and parameters should apply across sizes and controls, with no Fibonacci-based tuning. If you fit parameters, fit on declared development data and freeze them before the held-out run.

Return these three things together.

1. **A derivation and a prediction.** Specify the quantity you estimate, what it should do in the zero-cost control, and one result on fresh rings that would count against your mechanism.
2. **Runnable code or executable pseudocode.** Give the per-checkpoint inputs, the seven predicted birth responses, and approximate cost in time or matrix work. Include one ablation that removes the proposed geometry correction while keeping the elastic costs and deletion backgrounds fixed.
3. **A small demonstration.** With this README alone, you can run the uniform-ring fixture below. Show the finite-cost baseline and your prediction on all seven widths, then use the exact formulas to score the toy result. Give measured error if you ran it. If you have the v75 working copy and archives, you can also use the archived v74 and v75 cases for development.

## Model specification

For an `n`-site ring, let `x[j]` be its ordered site coordinates in turns and `g[j]` its circular gaps. The one-excitation Hamiltonian has symmetric nearest-neighbor entries `-t[j]` and a zero diagonal. The ordinary model sets `t[j] = 0.2 * exp(-n*g[j]) / mean_j(exp(-n*g[j]))`. The uniform-hopping control uses `t[j] = 0.2`. The spring energy is `0.4 * sum_j((n*g[j] - 1)^2) / 2`. The birth cost `delta` is the grown-ring spring energy minus the source spring energy, or zero in the uniform-hopping control.

Let `u[j,i]` and `v[k,a]` be the source and grown eigenvectors, with energies `E[i]` and `F[a]`. For a zero-based insertion slot `s`, the old site `j` maps to `b(j) = j + (j >= s)`. At spatial winding one, the transition energy and squared weight are

```text
e[i,a] = 2 + F[a] - E[i] + delta
O[i,a] = (2/n) * abs(sum_j(u[j,i] * exp(2*pi*I*x[j]) * conj(v[b(j),a])))^2
```

Here `I` is the imaginary unit. Summing `O[i,a]` over a complete destination basis gives `2/n` for every source mode. Geometry can redistribute that weight over the destination energies while the total stays fixed.

Both baths have temperature `0.25` and unit strength. Their (spectral center, chemical potential) pairs are `(1.84, 1.72)` and `(2.16, 2.28)`. At half-width `w`, the spectral filter is `L(e) = 1 / (1 + ((e - center)/w)^2)` and the occupation is `f(e) = 1 / (1 + exp((e - chemical_potential)/0.25))`. Sum `O[i,a] * L(e[i,a]) * f(e[i,a])` over destinations and baths to get the birth rate `G[i]`. The reverse link uses `1-f(e)`. The deletion rate of a source mode is the mean over all possible deleted sites of the summed reverse rates.

To compare rings with the same site count, align prepared and live source modes by common canonical energy quantiles. Give each mode weight proportional to `exp(-E/0.25)`, sort by energy with stable ties, and integrate across the combined quantile bins. At each bin and birth width, average `G/(G+D)` under both fixed, quantile-matched deletion backgrounds. Call the probability `p_P(delta,w)` or `p_L(delta,w)` according to the chosen birth spectrum and weights.

| Quantity | Response at width `w` |
| --- | --- |
| Exact birth response | `B(w) = p_L(delta_L,w) - p_P(delta_P,w)` |
| Finite-cost baseline | `B0(w) = p_P(delta_L,w) - p_P(delta_P,w)` |
| Challenge output | Your estimate of `B(w)`, with the correction and ablation reported against `B0(w)` |

## Held-out test

Use fresh paired seeds at **197, 557, and 581**. The two new centers extend the v75 centers outward by 24 sites. The 557 rerun checks whether the uniform-hopping result survives a new seed family. Keep the v75 capture rule with 32 paired seed indices, start eight sites above each center, radius 16, zero resets, and all-site loss. Save the state at the sixteenth accepted jump only if it lies strictly between the center and upper rim, with walks stopping at their first arrival at the center.

Use the two original bath widths `0.18` and `0.36`, both elastic history scales, and the five v75 geometry settings. The settings are the autonomous front with radial advance `1/16`, its uniform-hopping control, golden deposition, alternate rotation, and the faster autonomous front with radial advance `1`. The fixed rotations deposit at `phi^(-2)` and `sqrt(2)-1` turns per site. Spring relaxation time per resize is `0.01`. The full-shift main autonomous front and the uniform-hopping control are the primary comparisons. Count the uniform history arms once because they are identical. Keep the full-shift deletion backgrounds fixed for each checkpoint at its original width. Use the same birth-side width grid `0.18, 0.21, 0.24, 0.27, 0.30, 0.33, 0.36`.

Before the exact live birth evaluation, save and hash the predictor and its settings. For each eligible checkpoint, freeze a prediction keyed by checkpoint ID and birth width, with `predicted_birth_response` in probability units. The scorer can generate the exact curves afterward. Declare the new seed family before generation and keep exact held-out responses out of development.

- **Crossover score.** At each width, correlate `B(w)` with the change in the normalized insertion gap `n*g[(s-1) mod n]` between prepared and live rings. A supported crossover has a unique upward crossing, with a negative 95% paired-bootstrap interval at `0.18` and a positive one at `0.36`. Use 6,000 draws resampling whole seed indices. A correct prediction matches the supported or unresolved call and the adjacent-width bracket for a supported crossover.
- **Probability score.** Report RMS error against exact `B(w)` in percentage points, by cohort and against the finite-cost baseline on the same checkpoints. Report paired bootstrap intervals for the RMS improvement. A clear win improves the uniform-hopping score with an improvement interval above zero and retains at least the baseline's number of correct main autonomous-front crossover calls. Report errors and calls for both primary settings so a gain in one is visible alongside any trade-off in the other.

## Ten-site fixture

Use uniform hopping for both histories, `n=10`, and insertion slot `s=4` in both cases. For `j = 0, ..., 9`, take the prepared coordinates to be `j/10` and the live coordinates to be `(j + 0.9*sin(2*pi*j/10) + 0.2*sin(4*pi*j/10))/10`. Set both insertion costs to zero. Use fixed mode-independent deletion backgrounds `D_P=0.065` and `D_L=0.085`.

For a uniform ring of size `m`, both bases are available analytically. Mode `k` has energy `-0.4*cos(2*pi*k/m)` and entry `exp(2*pi*I*j*k/m)/sqrt(m)`. Use `m=10` and `11` for the two sectors. As a numerical check, the prepared probability at width `0.18` is approximately `0.59513413`. Check the overlap sum rule and score the width response. This pair tests the rate calculation and the zero-cost effect. Estimating a gap correlation and its crossover requires a cohort of ring pairs.

## Source map for the working copy

| File | Role |
| --- | --- |
| `fraymus/growth_front.py`, `fraymus/live_growth.py` | Deposition, spring relaxation, and carried history |
| `fraymus/reservoir_rates.py`, `fraymus/ring_dynamics.py` | Transition weights, bath rates, and bounded hopping |
| `examples/v74_birth_crossover.py` | Prepared forecast, finite-cost intervention, and width grid |
| `examples/v75_crossover_transfer.py` | Fresh walks and frozen checkpoint protocol |
| `examples/v75_crossover_rates.py`, `examples/v75_crossover_summary.py` | Fixed deletion vectors, forecast freeze, and exact scoring |
| `THEORY.md` | v73–v75 methods, control outcomes, and the experimental record |

If the working copy is available, its `fraymus_v75_protocol.json`, checkpoint archive, and fixed deletion profiles describe the development inputs. The v75 command runs the original test at 221 and 557. For the proposed holdout, reuse the walk, rate, and scoring routines and register the fresh centers and seeds in a new protocol. The ten-site fixture above is fully specified for a first submission from this README alone.
