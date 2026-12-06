# Fraymus Field Theory — Axioms, Theorems, Open Problems

A toy harmonic-field / compact-dimension / conformal-metric framework built
iteratively in this repo (v1–v18). This document collects what the
experiments *proved* — each theorem is backed by a runnable check in
`examples/`. Items marked **[std]** reproduce known physics (consistency);
items marked **[new]** are statements derived inside the framework.

Constants: `phi = 1.618034`, `alpha = 2pi/phi^2 = 137.5 deg` (golden angle),
`F_n` = Fibonacci numbers, `w` = compact fiber coordinate.

---

## Axioms (what survived the experiments)

**A1 — Bundle structure.** The field lives on `base x fiber`: a 2-D/3-D
space times a compact circle `w ~ w + 2pi`, later promoted to a complex
fiber over `S^2` (Hopf bundle `S^3 -> S^2`). Motivation: the golden angle
is an *angular* step — it can only live on a compact direction. (v2, v17)

**A2 — Charge lattice = Z.** Fiber windings are quantized to integers by
single-valuedness — the Kaluza–Klein mechanism — and interactions force
the full integer tower (Theorem T11). Fibonacci selection is *excluded*.

**A3 — Couplings follow the golden ladder.** Mode amplitudes go as
`phi^-n` with constant log-spacing `ln phi = 0.4812`. Powers of phi are
closed under multiplication, so the ladder is algebraically consistent —
phi's legal home is structure constants, not quantum numbers. (v3, v18)

**A4 — Geometry is solved, not prescribed.** `laplacian(u) = kappa*rho`
(Poisson/Newtonian limit) with `ds^2 = e^{2u} dx^2` on the slice; for ray
physics, `g_00` gets its own job (v9 lapse / v12 isotropic Schwarzschild).

**A5 — Two-way loop.** Matter tells space how to curve; curved space
tells matter how to move. rho -> solve u -> forces -> new rho -> ...

---

## Theorems

**T1 — Irrational windings cut the slice; integers heal it.**
`sin(F_n phi theta)` is not single-valued around the origin (branch cut
through every 2-D slice). Requiring single-valuedness on `slice x S^1_w`
forces integer windings and integer w-charges; the golden angle survives
only as *constant* inter-mode phase offsets. The remaining singularity is
a vortex core (point defect), not a cut. **[new, v3]**
Check: `fraymus_v3_healed.png` — seam gone.

**T2 — Recurrence period `dw = phi^2`.**
All Fibonacci modes rephase simultaneously at `dw = 1/(alpha/2pi) = phi^2
= 2.618`. Self-overlap spectrum shows revivals exactly there. **[new, v2]**

**T3 — Gauss–Bonnet consistency.**
The periodic Poisson solve projects out the mean density and fixes zero
mean potential. With the periodic five-point Laplacian,
`sum(K e^{2u} dx^2)` vanishes to roundoff by telescoping.
Analytic-field tests check the curvature independently of that integral.
**[standard numerical check, v4]**

**T4 — Null geodesics deflect at exactly 2x the naive Newtonian ray.**
Fermat with `n = e^{2u}` (needs BOTH `g_00` and `g_ij` — each contributes
equally). Measured geodesic/Newtonian ratio **2.04** in the weak field —
the Eddington factor. Spatial geodesics alone give 6.5–12x (wrong physics,
instructive failure). **[std reproduced, v7]**

**T5 — A smooth conformal bump cannot trap light.**
0/40 rays bound for `u ~ 1.4` with `n = e^{2u}` alone: temporary
photon-sphere orbits, then slingshots. No horizon forms without
`g_00 -> 0`. **[new-ish theorem of the toy, v8C]**

**T6 — Lapse collapse forms a horizon; infall freezes.**
`f = 1 - 2u`, `n = e^u/sqrt(f)` diverges at `u = 0.5` -> true horizon
`r_h ~ 0.53`; 43/44 rays captured; accreted particles pile into a frozen
shell (frozen-infall picture). Coefficient inflated (`b_crit/r_h = 14.8`
vs 2.6) — mechanism right, metric toy. **[new mechanism, v9–v10]**

**T7 — Schwarzschild capture benchmark.**
The isotropic Schwarzschild rays start at a finite plane. For launch
offset `b` and plane distance `x_0`, the conserved impact parameter
is `b_inf = n(hypot(x_0, b)) b`. A locally refined scan brackets
`3 sqrt(3) M` at the tested step sizes 0.03 and 0.015.
**[standard benchmark, v12]**

**T8 — Hawking evaporation is a runaway M^-2 feedback.**
`dM/dt = -k/M^2` => `M^3` linear in t (fitted R^2 = 0.95; residual noise
= honest late accretion) and log-slope exactly **-2.00**; terminal flash
as the feedback diverges. Full lifecycle verified: accretion grows
`r_h = M/2` in real time. **[std reproduced, v13]**

**T9 — Dimensionality obstruction: a 1-D real fiber is classical.**
Three independent proofs in the framework:
- microstate counting on the horizon circle: `S ~ ln A` (binary) or
  `ln^2 A` (partitions) or `sqrt(A)` (ordered compositions — the best
  1-D counting, golden rate `rho = 0.5276` solving `sum rho^{F_n} = 1`)
- correlators: sign-outcomes on the fiber give the classical linear
  `E = -(1 - 2d/pi)` -> CHSH <= 2 exactly (Bell bound)
- entropy budget: `S_fib + S_rad` balloons during evaporation — the
  fiber can't hold the hole's information. **[new, v14–v16]**

**T10 — Hopf promotion: complex fiber over S^2 reaches the quantum bound.**
Spinor field `chi = (cos t/2, e^{i phi} sin t/2)` on `S^3 -> S^2` gives
`|<a|b>|^2 = cos^2(d/2)` (Malus, sampled), `E = -cos d`, CHSH -> **2.825
~ 2 sqrt(2)**; and a 2-D base can tile area — `S = A/4` unobstructed.
**[std geometry, new to framework, v17]**

**T11 — NO-GO: Fibonacci charge selection is algebraically impossible.**
Charged fields multiply and charges add: `q1 x q2 -> q1+q2`, so the
spectrum must be an additive semigroup. `{F_n}` isn't closed (`1+3=4`
not Fib); Zeckendorf completeness means its closure is ALL of Z —
120/120 integers in ~3 iterations. Real Gaunt coefficients confirm:
`Y_3 x Y_3 -> l3 in {0..6}` nonzero at every parity-allowed slot,
including non-Fibonacci 0,4,6. Consistent theory forces the full Dirac
tower. **[new, v18]**

**T12 — The golden ratio's legal home: couplings.**
`phi^-a x phi^-b = phi^{-(a+b)}` — powers of phi are a closed
multiplicative group with constant log-spacing `ln phi`. phi is a
structure constant of the theory, like theta or an RG eigenvalue —
it shapes amplitudes and resonances, never the charge set. **[new, v18]**

**T13 — Phyllotaxis microstates: the area law survives golden
quantization.**  (Staircase part CONDITIONAL on N = F_k — see T24.)  Golden-angle cells on the horizon sphere (spherical
Fibonacci lattice) are area-fair — measured cell-area dispersion
std/mean = 0.027 — so `S ∝ A` holds with no extra assumptions; the
v14–v16 dimensional wall is gone on a 2-D base.  If the cell count
quantizes to Fibonacci numbers, entropy becomes a golden staircase
hugging `A/4`: jumps at `M ∝ sqrt(F_n)`, relative step `-> sqrt(phi)`,
and worst-case undershoot `1/phi` (the Fibonacci gap ratio).  A
falsifiable-looking signature: BH entropy in golden quanta.
**[new, v19]**

**T14 — The merger trilogy.**  Two calibrated holes on a Peters-style
`a^4 = a0^4 - 4Ct` inspiral radiate quadrupole waves at `2*omega`:
far waveform chirps upward (rms x3 approaching merger — amp ~ a^-1,
freq ~ a^-3/2), then the remnant rings down damped.  The full
inspiral-merger-ringdown morphology is reproduced in the toy.
**[std morphology, v20]**

**T15 — The ladder IS the entropy.**  Hard-core lattice gas (no two
adjacent excited cells) on N sites is counted exactly by Fibonacci
numbers — verified by brute force to N=14 (`Omega_open = F_{N+2}`,
`Omega_ring = tr(T^N)` = Lucas numbers, `T = [[1,1],[1,0]]`).
Entropy/site -> **ln phi = 0.4812 — the same constant as the v3
coupling ladder's log-spacing.**  phi is the Perron eigenvalue of the
golden-mean shift (simplest subshift of finite type): the coupling
ladder is the topological entropy of the golden constraint, and the
subleading eigenvalue `-1/phi` decays as `phi^-2` per site — the v2
recurrence.  k-generalized constraints give the nacci constants
(0.481, 0.382, 0.322, ...) -> ln 2; phi is the minimal nontrivial
case.  **[std symbolic dynamics, new unification for the framework]**

**T16 — phi's three legal homes, unified.**  Frequency (ladder slope),
entropy (lattice-gas counting), and dynamics (transfer matrix) are
one object: the spectral data of `T`.  Golden structure in the model
is the **eigentheory of the adjacency constraint**, not a parameter.

**T17 — The ladder emerges dynamically.**  Scalar `Psi(x,y,w,t)` on
base x S^1 fiber with golden quasicrystal potential
`v(w) = sum phi^-n cos(F_n w)` under `Psi_tt = lap Psi + Psi_ww/R^2
- lam v Psi`: seeded with all energy in k=0, the excited-mode power
lands **100% on Fibonacci windings** k = +-F_n — the golden
potential is a perfect F_n filter; no non-Fibonacci mode is excited.
The ladder's measured slope (-2.87) is steeper than the naive
coupling ratio (-0.96) because KK mass denominators `1/k^2` modulate
the mixing — coupling structure selects WHICH modes, the mass tower
sets their weights.  **[new, v22]**

**T18 — Conformal 3+1 is exact in 2+1D, and the closed universe picks
its own Lambda.**  No gravitational waves in 2 spatial dims => every
slice is conformally flat, `gamma = e^{2u} delta` — not an
approximation.  The Hamiltonian constraint becomes the NONLINEAR
elliptic `lap u = -e^{2u}(8 pi rho + K^2/4 - Lambda)`, solvable on the
torus only when `Lambda = <e^{2u} Q0>/<e^{2u}>` — the constraint
fixes the cosmological constant self-consistently (Lambda drifted
0.80 -> 0.87 as structure formed).  Geodesic-slicing Raychaudhuri
`K_t = -(K^2/2 + 4 pi rho)` is a real Riccati blow-up: |K| grows
sigmoidally to the focusing singularity over ~70 frames — exactly the
caustic formation geodesic slicing is known to hit, capped here as
the toy's trapped-region criterion.  **[std structure, new toy
implementation, v23]**

**T19 — Collapse of the lapse: the frozen star arises from the
slicing.**  Adding a 1+log-type lapse `alpha_t = alpha^2 K` to the
v23 system: at collapse sites (K < 0) the lapse plummets
(0.03 < alpha_min < 0.1 observed), locally freezing u and K evolution
while the bulk keeps evolving.  Frozen regions form DYNAMICALLY —
the internal picture of the v9 frozen-star, generated by the slicing
condition rather than imposed.  The slice 'slows down' where gravity
wins: time stops first, geometry follows.  **[std mechanism, new toy
implementation, v24]**

**T20 — The golden ratio is a real quantum dimension.**  Fibonacci
anyons (`tau x tau = 1 + tau`) have fusion matrix `N_tau =
[[0,1],[1,1]]` — the SAME matrix as the v21 golden-mean shift and the
v3 coupling ladder.  Verified: fusion-space dims are `F_{n-1}`/`F_n`
exactly; topological entropy per anyon -> **ln phi = 0.4812** (third
appearance of the constant); `d_tau = phi`; F-symbol entries are
`1/phi, 1/sqrt(phi)`; R-symbols are pentagon phases
`e^{+-4pi i/5, 3pi i/5}`.  Braid orbit on the qubit space is dense
(max gap 0.0004) because the eigenphase ratio is irrational — the
v2 'most irrational => never closes' property is literally what makes
Fibonacci braiding UNIVERSAL for quantum computation (candidate
platform: nu = 12/5 FQH).  **[std anyon theory, new synthesis]**

**T21 — Fibonacci vacuum-channel entropy.**
With one tau anyon per cell and total vacuum charge, the state count
for `N >= 2` is exactly `F_{N-1}`. With `D^2 = phi sqrt(5) = phi + 2`,
Binet's formula gives
`S = N ln phi - 2 ln D + ln(1 - (-1)^(N-1) phi^(-2(N-1)))`.
The constant belongs to the log dimension of the chosen sector.
A ground-state entanglement calculation requires a specified state and
cut. Matching the leading `A/4` term sets `A_cell = 4 ln phi`.
**[exact count and area calibration, v26]**

**T22 — Golden thermodynamics: mass ladder, burst evaporation,
emergent T ~ 1/M.**  (CONDITIONAL on the N = F_k conjecture — see T24.)
N = F_k cells quantize the mass spectrum:
`M_k = sqrt(F_k ln phi / 4pi)`, `M_{k+1}/M_k -> sqrt(phi)` (measured
1.272020).  Evaporation descends the ladder in discrete bursts, each
radiating fraction `1 - 1/sqrt(phi) = 0.213849` of remaining mass
(~21% quanta), successive burst energies in ratio `1/sqrt(phi)`.
The secant `T_k = dM_k/dS_k` uses an exact entropy difference that
approaches `F_{k-2} ln phi` at large rungs. Its upper-endpoint product
satisfies `T*M -> phi^2(1-phi^{-1/2})/(4pi) = 0.0446 = 1.12 x` the
Hawking product `1/(8pi)`. T33 gives the evaluation-mass dependence
for the smooth calibrated relation. The exact log-count correction
`ln(1 - (-1)^n phi^{-2n})` to `n ln phi - ln sqrt5` is alternating
and exponentially small, so this vacuum-sector count contains no
logarithmic area term under the area calibration.
**[framework-derived, v27]**

**T23 — The golden category is IDENTIFIED: it is (G2)_1.**  Complete
modular data computed: `S = (1/D)[[1,phi],[phi,-1]]` with
`D = sqrt(phi+2)`, `T = diag(1, e^{4 pi i/5})`.  Verified: `S^2 = I`;
the Verlinde formula regenerates `tau x tau = 1 + tau` from S alone;
`(ST)^3 = Theta I` with `Theta = e^{i 7pi/10}` exactly -> the
Gauss-Milgram sum yields chiral central charge `c = 14/5 mod 8`
(measured 2.8000).  This modular data is precisely the (G2)_1 WZW
category (equivalently (F4)_1) — the Wess-Zumino-Witten model of an
EXCEPTIONAL Lie group at level 1, `c = 14k/(k+4)`.  The quantum
dimension of G2's 7-dimensional fundamental at level 1 IS phi: the
golden ratio is not an arbitrary parameter, it lives inside
exceptional Lie theory.  If the horizon is the edge of this phase,
its chiral edge CFT has `c = 14/5` -> quantized thermal Hall
conductance `kappa = (14/5) kappa_0 T` (kappa_0 = pi^2 k_B^2/3h).
**[std category theory, new synthesis, v28]**

**T24 — AUDIT: Fibonacci population quantization is conjecture, not
derivation.**  Adversarial test: measured nearest-neighbor-distance
CV of the golden-angle spherical lattice for EVERY N in [180,1200].
Fibonacci counts show NO systematic uniformity advantage — percentiles
86 (233), 80 (610), 19 (377), 9 (987).  The golden angle makes ALL N
fair; that is why it is the standard low-discrepancy sampler.
**Consequence — the claims split:**
- The vacuum count holds for every integer N >= 2 given one tau anyon
  per cell and total vacuum charge. Its asymptotic intercept is
  -2 ln D. Matching the area slope sets the cell area to 4 ln phi.
- CONDITIONAL on the N = F_k conjecture: mass ladder (T22) and the
  ~21% burst spectrum.  Only candidate mechanism: Fibonacci-sized
  transitions are self-preserving (F_k - F_{k-1} = F_{k-2}) —
  consistent, not derived.  Status: upgraded by T34 — lattice
  coherence records select exactly N = F_k (extremal principle;
  a full dynamics remains open).
**[audit theorem, v29]**

**T25 — The canonical ensemble does not exist; microcanonical is
forced.**  The grand-canonical partition function
`Z(beta) = sum_N F_{N-1} e^{-beta M_N}` DIVERGES at every
temperature: the summand `aN - beta c sqrt(N)` (a = ln phi,
c = sqrt(ln phi/4pi)) is convex — the saddle is a minimum and the
tail grows without bound.  Degeneracy exponential in area always
beats a Boltzmann factor in sqrt(area).  This is the EXACT
pathology of real black holes (negative heat capacity kills the
canonical ensemble) reproduced with the same mechanism.  With a
box cutoff, Z pins to a boundary layer ~1/ln phi ~ 2 states wide
with O(1) offset `ln phi^2 = 0.962` (measured 0.962 — the
geometric tail of phi^{-j} weights sums to phi^2); the ln-A
coefficient stays ~0 (measured -0.001).  => The T22 zero-log-term
prediction STANDS, strengthened: the alternative ensemble is
impossible, not merely unchosen.  **[framework-derived, v30]**

**T26 — The two-cell vacuum sector is one-dimensional.**
A single tau has no vacuum channel. Two tau anyons have one vacuum
channel, so the remaining entropy budget there is exactly zero. The
finite descent in v31 terminates there and defines a transferred budget
by subtraction from the entropy at its own initial rung. A radiation
state and a dynamical map are needed to test information recovery.
**[exact counting, v31]**

**T27 — The cloak and the hole: transformation optics and collapse
are one math.**  Transformation optics says materials can mimic
curved space (epsilon' = J eps J^T/det J); the framework's conformal
factor e^{2u} IS a refractive index, and the conductivity cloak's
div(sigma grad u) = 0 is the v4 elliptic family.  Demonstrated:
physical rays = F(straight virtual rays) under the Pendry blow-up
map r = R1 + (R2-R1)r'/R2 hug the cavity and exit unshifted — and a
GOLDEN-power map r ~ (r'/R2)^phi cloaks identically (any monotone
map does; phi supplies no advantage here — honest negative).  The
singular dictionary: the cloak's det J -> 0 at the inner boundary
is the same singular limit as the v24 lapse collapse alpha -> 0;
cavity <-> horizon, virtual point <-> singularity, regularized maps
<-> capped lapse.  The black hole is the cloak run to its maximal
singular limit: instead of guiding rays around, it captures them
(v12 physics).  **[synthesis with std transformation optics, v32]**

**T28 — The category is fully verified from within: pentagon exact,
R-symbols DERIVED.**  The Fibonacci F-symbol `M = [[phi^-1,
phi^-1/2],[phi^-1/2, -phi^-1]]` satisfies the Mac Lane pentagon
equation for ALL 50 valid channel-tuples with max deviation 1e-16.
More: leaving `R^{tt}_1, R^{tt}_t` as unknown phases and scanning
the phase torus for zeros of the hexagon residual returns a UNIQUE
solution `(e^{0.8 pi i}, e^{1.4 pi i}) = (e^{4 pi i/5},
e^{-3 pi i/5})` — the literature R-symbols emerge as OUTPUTS of
consistency, not inputs (plus the complex-conjugate mirror
chirality).  Status: S verified (v28), T verified (v28), F verified
(v33), R derived (v33).  The category's entire data is either
checked against or produced by its defining coherence equations.
**[std category theory, new internal audit, v33]**

**T29 — The sector theorem: a closed-edge horizon counts LUCAS
numbers, S = A/4 + (-1)^N phi^{-2N}.**  Periodic fusion chains of
tau-anyons are counted by `Omega_ring(N) = tr(N_tau^N) = phi^N +
(-phi)^{-N} = L_N` — Lucas numbers (the ring sector of the v21
golden-mean shift, same matrix).  `ln L_N = N ln phi +
ln(1+(-1)^N phi^{-2N})`: the area law with NO constant term, only
an alternating parity oscillation — the SAME +-phi^{-2N} residual
found in v27, one phenomenon in two sectors.  Boundary counting:
open chain -> -2 ln D (one -ln D per boundary, D^2 = phi+2;
identity phi sqrt5 = phi+2 verified to 1e-15); ring -> 0.
The model's entropy is robust to boundary topology at
O(phi^{-2N}).  Spherical sector = string-net count on the
phyllotactic triangulation — OPEN (the microscopic derivation).
**[framework-derived, v34]**

**T30 — The microscopic test: raw string-net labelings carry
~1.1 nats/cell, NOT ln phi.**  The Fibonacci string-net on the
golden sphere was built honestly: phyllotactic cells -> spherical
Delaunay (convex hull, 2N-4 triangles, 3N-6 edges) -> dual
trivalent net with vertex rule {0,2,3 tau-edges} = fusion
admissibility of the (G2)_1 data (F and R from T28/v33).
Counting admissible labelings by thermodynamic integration
(ln Omega = E ln2 - integral <E> d beta, Metropolis with
delta-evaluation) gives ln Omega/N = 1.09-1.12 nats/cell
(stable across N = 55, 89, 144), matching the naive local
estimate 3 ln2 - 2 ln(8/5) = 1.14 — NOT ln phi = 0.481.
Boundary-leg growth: ln(count) vs B slope 1.24/leg, again local
counting, not phi^B.  VERDICT (honest negative): the raw
configuration count is LOCAL constraint entropy; the anyonic
ln phi per dof lives in the QUOTIENT by F-moves (labelings
related by the F-matrix are one physical state), not in the
constraint count.  This resolves audit point (C) consistently:
cells carry anyons as TOPOLOGICAL degrees of freedom — the
framework's claim was never that cells = micro-labelings, and a
raw count of ln phi per cell would in fact have been suspicious.
Remaining microscopic question: count fusion channels (paths in
the fusion tree modulo F), which IS the boundary-leg sector —
the correct microscopic statement is that a punctured sphere
with B tau-legs has dim = F_{B-1} fusion states (T21 counting),
and the lattice merely provides the arena.  **[framework-derived
audit, honest negative, v35]**

**T31 — The quotient count: punctured-disk fusion channels =
F_{B-1} ON the real net, slope ln phi, intercept -2 ln D.**  T30
said the anyon count lives in the F-move quotient; v36 computes
it.  Disk patches of the v35 dual net carry B boundary legs
(cyclic order from embedding angles); the fusion-space basis is
labelings of a trivalent fusion tree on those legs, counted by
tree DP with the v25/v35 admissibility data.  Three different
tree shapes on the same cyclic boundary — comb (sequential
fusion), 3-arc balanced, reversed comb — give IDENTICAL counts
on every patch = the closed form `(N_tau^B)[1][1]` = F_{B-1},
where N_tau = [[0,1],[1,1]] is the SAME golden-mean-shift
matrix as v21/T15.  That tree-independence IS F-move invariance
demonstrated on the real geometry.  Mixed-boundary labelings
(some legs = 1) match the ordered fusion-matrix product on the
actual cyclic sequence for every shift — the embedding order is
the fusion order.  `ln count` vs B: slope 0.4811 = ln phi
(the anyonic dof per boundary leg, DERIVED from the lattice)
and intercept -1.285 ~ -2 ln D = -1.286 — T21's TEE constant
recovered from the quotient, closing T30's open item.  The
sub-constant correction is the Binet detuning
`dist(phi^{B-1}/sqrt5, Z)` = the library's PhiRes coordinate:
`PhiRes(phi^{B-2}/sqrt5) = 1 - 2*detune` exactly; its parity
oscillation is the open-chain image of T29's `+-phi^{-2N}` ring
residual.  Net of T30+T31: raw labelings carry ~1.1 nats/cell
of gauge volume; the physical anyon entropy `B ln phi - 2 ln D`
is the quotient — both halves now computed on the golden sphere.
**[framework-derived, v36]**

**T32 — Boundary counts and arc sector weights.**
The exact vacuum count depends on the number `B` of tau boundary legs.
The log count approaches `B ln d_tau - 2 ln D`, giving an analogy
with boundary-area formulas. In the uniform channel ensemble, cutting
the boundary into arcs with `m` and `B-m` legs weights each charge
sector by its number of channels on the two sides. As both arcs grow,
`p_a -> d_a^2/D^2 = |S_{0a}|^2` and the Shannon entropy of these two
sector weights approaches 0.590 nats. A full reduced-state spectrum
would also resolve the states within each sector.
**[framework-derived counting, v37]**

**T33 — Evaluating the entropy secant.**
For the smooth calibrated relation `S = 4 pi M^2 - 2 ln D`,
the secant `Delta M / Delta S` equals
`1 / (4 pi (M_high + M_low))`. It gives exactly `1/(8 pi)` for
`T*M` at the arithmetic mean mass. The upper and lower endpoints
give ratios approaching 1.120 and 0.880, respectively. The geometric
and entropy-midpoint masses give roughly 0.993 and 1.007. Those
differences measure the choice of evaluation mass.
**[smooth-entropy identity, v38]**

**T34 — Record-resonance stationarity: the horizon count is a
record of lattice coherence.**  Define coherence by the library
primitive `PhiRes(N) = 1 - 2 dist(N phi, Z)`.  The best-
approximant theorem (continued fractions, 2nd kind): for all
`N < F_{k+1}`, `dist(N phi, Z)` is minimized at `N = F_k` — i.e.
`PhiRes(N) <= PhiRes(F_k)`, verified exhaustively to `N = 2583`.
Record highs of PhiRes occur EXACTLY at `N = F_k`; non-Fibonacci
semiconvergents score high but are never records (threshold
gating alone admits impostors — record-taking is the correct
rule).  Exact residual: `F_k phi - F_{k+1} = (-1)^{k+1} phi^{-k}`
— alternating Lucas parity, the same family as T29's `+-phi^{-2N}`
ring residual and T31's Binet detuning. Record selection compares all
smaller counts. A local relaxation can stop at a non-record maximum,
so a dynamical rule that realizes record selection remains open.
**[framework-derived (extremal principle), v39]**

**T35 — A birth-death chain on prescribed records.**
Attempt 1 (HONEST NEGATIVE): coherence-gated state-weighting
`pi(N) ~ r^N e^{2 beta PhiRes}` gives appreciable weight to
off-record sizes and a Fibonacci share of 0.26 to 0.68 over the tested
beta values 2 to 16 at the specified bias. Raw
detuning is measured in absolute phase, but an N-cell lattice
resolves phase only to `1/N`.
Attempt 2: the resolution-normalized landscape
`Q(N) = N dist(N phi, Z)` (the Markov coordinate) — Fibonacci N
pin to the universal floor `1/sqrt5 = 0.4472` while EVERY
non-Fibonacci `N >= 1.7508` — a hard `3.9x` gap that NEVER
decays.  Sharper (verified to N = 10^5): the non-convergent
infimum converges to `Q* ~ 1.7889`, attained by the explicit
extremal family `F_k + F_{k-3}` (N = 6, 16, 42, 110, 288, 754,
...) — the second Markov level of the golden lattice.  The working rule is then RECORD-LATCHING: off-floor
populations decohere; updates latch only at records.  State
space = `{F_k}` exactly; a rung transition `k -> k-1` emits
`F_{k-2}` cells = the T22 21% burst; evaporation descends
rung-by-rung and terminates at `F_3 = 2`, the `Omega = 1`, `S = 0`
remnant of T28/T31. The chain assumes a Fibonacci-only state space
and a two-timescale separation. These are inputs to the chain.
**[framework-derived + one honest negative, v40]**

**T36 — Spectral participation on a closed golden-angle ring.**
Inverse-gap hopping gives local maxima of the mean participation
ratio at all seven interior Fibonacci counts in the v41 sweep. The
sweep also contains 70 off-Fibonacci local maxima. The highest-energy
mode has a mean participation ratio of 61.2 sites on the sampled
Fibonacci rings and 22.4 on the others. Individual off-record modes
can be extended, including the 232-site ring. These eigenvector
statistics motivated an open-system test. The v44 bath fails to
produce a robust Fibonacci dwell advantage.
**[spectral observation, v41; negative dynamical test, v44]**

**T37 — The Page-style entropy envelope on a prescribed ladder.**
For rung `k`, compute the exact count `Omega_k = F_{F_k-1}`
and use `S_k = ln Omega_k`. The drop across a step is
`S_k - S_{k-1}`, approaching `F_{k-2} ln phi` at large rungs.
The envelope is defined by `E_k = min(S_K - S_k, S_k)`.
At `K=20`, the two near-turnover rungs give normalized values of
`0.382116943` and `0.381721772`. Both approach `1/phi^2` as
`K` grows, with a finite absolute split approaching `2 ln D`.
At the two-cell endpoint, `Omega=1` and both remaining entropy and
the envelope are exactly zero. This is a budget model on an assumed
ladder. Computing the radiation entanglement requires a quantum state
and a dynamical map.
**[exact budgets and conditional envelope, v42]**

### v43 charge-preserving evaporation

The protocol represents the anyons by a left-associated fusion path.
An early burst transfers a suffix of that path into radiation and
keeps the charge at the cut. The ladder and the terminal coupling
are specified as part of the model.

On the five-to-three step, prepare the remaining three anyons in
the fixed path with the first two fusing to vacuum and the third
carrying tau. The emitted pair can have either vacuum or tau charge,
as long as fusing it with the remaining tau reproduces the original
five-anyon charge. The pair also carries a coherent register with
three orthogonal wave-packet modes of the same charge. These can be
interpreted as three distinguishable emission-time modes when they
are kept coherent and collected as part of the radiation.

The five-anyon sectors have dimensions 3 (vacuum) and 5 (tau). The
prepared remaining path leaves one allowed pair charge in the vacuum
sector and two in the tau sector. With the three modes the respective
output capacities are 3 and 6. Two modes are insufficient in either
sector. Within each sector, the encoder maps the input fusion path's
basis index to a distinct (pair charge, mode) word. This gives a local
isometry on the five remaining anyons, acting as the identity on
earlier radiation. The final step emits the prepared tau and keeps
the fixed two-anyon vacuum path.

At 21 initial anyons, there are 6,765 input basis states. The bare
19-anyon radiation has 2,584 vacuum states. With the mode register
it has room for 7,752, of which 6,765 form the code. The test checks
each emission and decodes every input path using radiation alone.
It also encodes a complex rank-3 reference-entangled state and
recovers it at unit fidelity to numerical precision. In a Bell-pair
control, two input paths have identical radiation labels outside
the mode register. Tracing out that register leaves the reference
uncorrelated with the accessible radiation. The maximum Bell
fidelity in that control is 1/4.

For the entropy benchmark, take Haar-random pure states in the
initial total-vacuum space. Before the terminal encoder, the two
sides of a cut with `m` remaining and `n` emitted anyons decompose
into matched vacuum and tau sectors. Their dimension pairs are
`(F_(m-1), F_(n-1))` and `(F_m, F_n)` when both sides are nonempty.
Use the ordinary reduced-state entropy of this charge-block
decomposition, including the Shannon entropy of the charge weights.
For sector dimensions `a_q,b_q` and total `D = sum_q a_q b_q`, the
sector-resolved Haar mean is

```text
H_D - sum over nonempty sectors q of
      (a_q b_q / D) [H_max(a_q,b_q) + (min(a_q,b_q)-1)/(2 max(a_q,b_q))]
```

Here `H_j` is the harmonic number. The formula uses the same
charge-block convention as the projected state-vector calculation.
See [Bianchi and Donà](https://doi.org/10.1103/PhysRevD.100.105010)
and [Sen](https://arxiv.org/abs/hep-th/9601132).
After terminal encoding, the remaining path is fixed and its
entanglement with radiation is zero for a pure input.

For 21 initial anyons, cuts with 13 and 8 remaining are complementary
sizes and tie in the Haar mean at 39.193% of the initial log dimension.
Individual sampled states fluctuate. For large initial rung `K`,
the early-cut entropy is `min(m,n) ln phi + O(1)`. The largest smaller
side on the ladder is `F_(K-2)`, giving the limit `1/phi^2`. At
46,368 initial anyons the mean peak is 38.197%, while a near-half cut
of the same Hilbert space gives 49.999%. The calculation tests
reversible information transfer and ladder sampling in this toy
protocol. A physical emission Hamiltonian and a mechanism for selecting
the Fibonacci rungs remain open.

### v44 open-ring dwell test

The bath protocol is fixed before the sweep. Every integer count in
each window of radius eight about 233, 377, 610, and 987 is available.
Growth adds one site. Detection by a local loss contact removes one
site. A visit starts in a uniform one-excitation state; growth and
loss both reset the ring state. A visit selects its loss contact
uniformly from six-site contacts starting at sorted-site fractions
0, 1/3, and 2/3. The ring evolves by nearest-neighbor hopping
proportional to inverse angular gap, normalized to mean hopping 1.
The same coupling rule applies to golden-angle rings, uniform rings,
and rings sampled with the irrational rotation `sqrt(2)-1`.

Each tick first attempts growth at rate 0.025, then evolves the
surviving amplitude by a symmetric ring propagator and a local loss
filter of rate 1.0 per contact site. Growth and loss end the visit.
The survival curve gives its mean dwell and the two event
probabilities. Repeat the golden sweep at time steps 0.4 and 0.2.
Finite-window occupation uses the derived renewal kernel and rejects
outward jumps at the endpoints by starting a new visit there.

The success criterion is a dwell at least 5% longer than **both**
immediate neighbors at every tested Fibonacci center, for every
contact position and both resolutions. The controls must fail to
show the same four-center pattern with the same bath. Fibonacci
labels enter only the evaluation and the choice of inspection windows.
The sweep measures selection under this specified reset-and-loss
model.

**Result.** None of the four golden centers passed at either
resolution. At 233 sites and step 0.4, the mean dwell ratio relative
to the slower neighbor was 1.001695. The weakest of the three
contacts gave 0.998064. The alternate rotation gave a slightly
larger mean ratio of 1.003041 at that same count. In the exploratory
highest-energy eigenmode preparation, the 233-site mean ratio was
1.008516 and the weakest contact gave 0.969906. That preparation
also missed the criterion at all four centers and both resolutions.
These runs leave the v43 Fibonacci schedule as an input to v43.

### v45 state through size changes

Use five consecutive sizes in each independent window centered at
89, 233, and 377. The sites are successive samples of an irrational
rotation. A birth inserts the next site with zero amplitude and keeps
the old state on the same labeled sites. Loss first measures whether
the excitation is in a local contact patch. A click removes the most
recently inserted site. A deletion has two recorded branches: the
surviving component is retained, or excitation on the deleted site is
transferred to its clockwise neighbor. The environment distinguishes
those branches. The two deletion operators form a trace-preserving
channel on the one-excitation space. Outside-window jumps start a new
visit at the same size, carrying the conditioned state.

Each visit chooses one of the three v44 contact starting fractions.
To avoid the strong upward drift measured in v44, this experiment
uses a contact of approximately one eighth of the center size, a
per-site loss rate of 0.2, and growth rate 0.025. The contact width is
fixed across sizes and geometries within each window. Compare carry
trajectories against the exact reset calculation at these same bath
settings. The uniform-hopping control uses the same insertion geometry
as the golden-angle model. The alternate-angle control uses its own
rotation for both the gaps and the insertion positions.

The planned measurements use 48 independent trajectories in every
condition, each with 1,024 units of burn-in and 8,192 units of recorded
time. Aggregate time spent at each size divided by the number of
visits ended there gives the mean dwell. Bootstrap whole trajectories
so the interval retains correlations between visits. The selection
criterion is a lower 95% interval bound above a 5% dwell advantage
over both immediate neighbors at all three golden centers and both
time steps (0.4 and 0.2). The two controls at step 0.4 must fail the
same three-center pattern. The outcome tests this specified
one-excitation channel and bath.

**Result.** All six golden-angle point estimates of the dwell
ratio are below 1. At 233 sites, the ratio to the slower adjacent
size is 0.835 at step 0.4 (95% interval 0.694–0.988) and 0.933
at step 0.2 (0.793–1.042). The matched reset ratio is about
1.000 at both steps. The absolute center dwell at step 0.4 is
28.83 time units with state carried, compared with 35.02 for
resetting. The smallest recorded sample in that window is 95
visits, so the uncertainty at a particular size can be substantial.
Carrying the state changes the dwell in this model, with no
consistent preference for the tested Fibonacci counts. The
criterion fails, leaving the v43 schedule prescribed.

### v46 reservoir-derived size transitions

Use the one-excitation space of each ring as a separate size sector.
In units with `hbar = k_B = 1`, sector `N` has energy
`2N + H_N`. The ring Hamiltonian has hopping `-0.2` times
the inverse-gap weights normalized to mean one. Let `B_N` embed
the old ring by inserting a site with zero amplitude, and `P_N`
project onto the two old sites bounding the insertion bond.
The system coupling is `A_N = B_N P_N`. With a fermionic particle
reservoir the interaction is
`lambda sum_N (A_N tensor c + A_N^dagger tensor c^dagger)`.
Growth consumes one reservoir particle and loss returns one.
The fermionic assumption applies to the exchange reservoir.

For ring energy eigenvectors `a` and `b`, the bath must supply
`omega = 2 + E_b(N+1) - E_a(N)` to attach a site. The occupied
and empty reservoir spectral weights are `J(omega) f(omega)`
and `J(omega) (1-f(omega))`, respectively. Golden-rule rates are
these weights multiplied by `|<b|A_N|a>|^2`, with the common
`2 pi lambda^2` absorbed into the rate unit. Contributions from
independent reservoirs add. A single bath at temperature `T`
and chemical potential `mu` has forward/reverse ratio
`exp(-(omega-mu)/T)`. See the weak-coupling construction of
[Davies](https://doi.org/10.1007/BF01608389).

The main sweep assumes rapid energy relaxation within each size,
so the growth and loss rates average over canonical ring states
at temperature 0.25. The equilibrium check uses one reservoir
at the same temperature, chemical potential 2, and a Lorentzian
center 2 of width 0.18. It must recover size weight `Z_N` when
the chemical potential cancels the constant site cost. With
driving, two equal-strength reservoirs at temperature 0.25
have chemical potentials `2 ± 0.28` and Lorentzian centers
`2 ± 0.16` with matching signs. Compare widths 0.18 and 0.36.
The reservoirs and interaction parameters are fixed independently
of the measured occupancy.

Include each integer in three reflected windows of radius eight
centered at 89, 233, and 377. Use golden-angle rings and, at width
0.18, compare with uniform hopping on the same insertion geometry
and with an alternate rotation `sqrt(2)-1`. The pass criterion
requires both stationary weight and mean dwell at each golden
center to exceed those of both immediate neighbors by 5% at
both widths. The controls must fail to show the same pattern.
As a separate approximation check, solve the energy-eigenstate
population equation in five-size golden windows at width 0.18
without imposing internal thermalization. This still uses the
weak-coupling secular approximation and tracks populations.

**Equilibrium check.** For a single reservoir, local detailed
balance gives `k_plus(N)/k_minus(N+1) =
exp(-(2-mu)/T) Z_(N+1)/Z_N` after thermal averaging. The expected
stationary size weight is therefore proportional to
`Z_N exp(-(2-mu)N/T)`. The size-level solve matches this to
an absolute error below `2e-16`. The energy-resolved calculation
starts from a canonical probability distribution at the center
size. It holds the initial mass fixed in each communicating
component and matches the corresponding equilibrium eigenstate
weights to within `1.2e-15`. There are two numerically isolated
states at each of the upper endpoints 235 and 379 in these
five-size windows. They receive no mass from that preparation.
The zeros are a property of the computed transition matrices
with those boundaries.

**Driven result.** At 233 sites and width 0.18, the growth and
loss rates are 0.002471 and 0.003165 in units of the common rate
prefactor. The stationary weight is 0.7293 times that of the
more occupied neighbor, and the dwell ratio is 0.9732. With
energy populations resolved, those ratios are 0.9460 and
0.8670 in the five-size window. Both thermalized widths and all
three energy-resolved checks miss the selection criterion.
The driven thermalized chain puts its mode at the smallest count
in each tested window. Starting at either endpoint, it reaches
within total variation distance `1.4e-4` of stationarity after ten
relaxation times. The one-bath identity explains why equilibrium
selection under these assumptions would have to come from the
ring free energies. The driven outcome tests the specified
spectra and contact operator. v43 still uses a prescribed ladder.

### v47 collective insertion coupling

Keep the v46 ring spectra, site cost, reservoir temperatures,
chemical potentials, spectral centers, widths, and reflected size
windows. Replace only the attachment operator. For an old site
`j`, write its vacancy-preserving insertion path as
`B_N |j><j|`. Couple every such path with the same phase to
one reservoir mode. The Golden-rule matrix element then uses the
coherent operator
`A_N = sqrt(2/N) sum_j B_N |j><j| = sqrt(2/N) B_N`.
Its squared Frobenius norm is two, as for the v46 bond projector.
The prefactor matches the total transition strength per link and
avoids giving larger rings an automatic advantage from more sites.
The inserted site is vacant in every path.

As a separate coherence control, let the bath distinguish the
old-site label and add the squared matrix elements of
`sqrt(2/N) B_N |j><j|` separately. This retains the full-ring
footprint, total coupling strength, and reservoir spectra, and
removes the interference terms between insertion paths.

Use the same three centers and both golden-angle widths as v46,
with uniform hopping and the alternate irrational geometry at the
narrow width. No counts are removed from the windows. The original
criterion requires stationary occupancy and dwell to beat both
neighbors by 5% at all golden centers and widths, with the geometry
controls failing that pattern. Repeat the equilibrium and
energy-resolved checks. A separate diagnostic compares how far the
matrix elements shift internal ring energy, using the RMS of
`omega - site_cost` weighted by the squared insertion amplitudes.

**Result.** Both v47 models reproduce the one-reservoir grand
canonical weights. Neither yields a local Fibonacci maximum in
occupancy or dwell in the driven sweeps. On the narrow golden-angle
233-site window, coherent coupling gives an occupancy ratio of
0.988463 and a dwell ratio of 0.992236 against the larger respective
neighbor. Resolving the energy-state populations gives ratios of
0.998240 and 0.995639. All three golden windows miss the 5% criterion
at both widths, as do the matched controls. The stationary modes
favor the upper boundary across the driven sweep. In an additional
boundary check with the center fixed at 233, expanding the radius
from 8 to 16 moves the most occupied size from 241 to 249.

At the 233-to-234 insertion link, the RMS internal energy mismatch
is 0.035755 for the common-mode coupling, 0.492490 for the local
v46 operator, and 0.411231 when the bath records the site. In
operator form the coherent RMS is
`||H_(N+1) B_N - B_N H_N||_F / sqrt(N)`.
On a uniform ring, splitting one bond changes two old-site matrix
entries and adds two new-site entries, each of magnitude equal to
the hopping. The coherent RMS is therefore exactly
`2 hopping / sqrt(N)` in that control. The v47 sweep demonstrates
energy matching from coherent insertion in the tested model, with
no Fibonacci preference.

### v48 spatial phase in the collective bath

Keep the v47 collective strength and all v46 controls. At old-site
angular coordinate `theta_j` in turns, give the shared reservoir
channel amplitude proportional to `exp(2 pi i m theta_j)`.
The insertion map is `A_N(m) = sqrt(2/N) B_N D_m`, with
`D_m` the diagonal matrix of site phases. The bath can interfere
between different site paths before their squared matrix element
is taken. This puts phase in the interaction while retaining the
same ring Hamiltonian, spectra, and vacancy insertion rule.

Use winding `m=1` as the primary test, `m=2` as a fixed
sensitivity check, and the equal-phase `m=0` run as the reference.
The integers are fixed for all sizes. The geometry control with
uniform hopping uses the same insertion coordinates as the golden
ring. The alternate rotation uses its own coordinates. Each winding
runs the original geometry controls, reservoir widths, equilibrium
verification, and energy-resolved checks. The original 5% criterion
on both occupancy and dwell applies to each winding separately.

With real ring Hamiltonians, reversing the winding conjugates
the insertion amplitudes and therefore leaves their squared
magnitudes invariant. Distinguishing site channels removes the
interference terms and cancels these phases. Check both identities
on the derived links. The tests also report the RMS internal energy
mismatch and the change in normalized transition weight to show
whether phase alters the spectrum independently of size selection.

For uniform hopping of magnitude `J`, the squared RMS internal
energy mismatch is
`J^2/N [4 + 2 sum_(j != split) |z_(j+1) - z_j|^2]`, where
`z_j = exp(2 pi i m theta_j)` and the index is cyclic.
The four entries from splitting the old bond and adding the new
site have magnitude `J`. Each surviving bond contributes two
entries of magnitude `J |z_(j+1) - z_j|` to
`H_(N+1) B_N D_m - B_N D_m H_N`. This gives the squared
norm identity used in the uniform-hopping regression. For the
same geometry, `m=0` reproduces v47's coupling.

**Result.** Neither winding produced a local Fibonacci peak in
occupancy or dwell at 89, 233, or 377, at either width. The
energy-resolved golden-angle checks also stayed below parity
with the larger adjacent value. The upper endpoints remained
the modes of the driven size windows. At 233 and width 0.18,
one winding gave occupancy ratio 0.988459 and dwell ratio
0.992226, compared with 0.988463 and 0.992236 in the equal-phase
run. On the 233-to-234 link, the total variation distances from
the equal-phase normalized transition weights were 0.6392 and
0.7831 for one and two windings, respectively. The corresponding
RMS mismatch moved from 0.035755 to 0.036470 and 0.038534.
Reversing the winding and resolving the site labels each gave
the predicted invariances. The evidence concerns the two fixed
windings and the tested reservoirs.

### v49 linewidth and transition resolution

Use the v48 winding, size, and geometry controls with the v46
reservoir temperatures, chemical potentials, and spectral centers.
Both Lorentzian peak heights stay fixed. In addition to the two
v48 widths, test half-widths 0.018, 0.0018, 0.00018, 0.000018,
and 0.0000018 in the same energy units as v48. This grid is fixed
independently of the transition frequencies and is the same at
every size. The primary winding is one; zero and two repeat the
sweep. Both geometry controls run at every width. For a separate
sensitivity check, shift both spectral centers by -0.017 or +0.017
at the two narrowest widths for winding one. The chemical
potentials remain fixed.

At each width and common spectral offset, the criterion for
selection is the v46 5% advantage over both immediate neighbors in
occupancy and dwell at all three golden centers, with neither
geometry control reproducing that pattern. Count qualifying
off-target interior sizes separately. Also solve the five-size
energy-resolved population model for the two narrowest fixed-center
widths at winding one, where the thermalized approximation may
especially affect the result.

On both links touching each target, group numerically coincident
transition frequencies at a fixed tolerance of 1e-12. For each
bath, sum the two directional rate contributions weighted by the
canonical source distribution in each size. A dominant resolved
line must lie inside one half-width of the bath center, be more
than two half-widths from any other supported line, and contribute
at least half of the combined rate weight for that bath and link.
Report the count of lines within the half-width, the contribution
from that interval, and the strongest line's detuning and weight.
This distinguishes a resolved resonance from a band that mostly
samples Lorentzian tails. These are stationary weak-coupling rate
models. The weak-coupling approximation presumes that relaxation
is slow compared with the bath correlation time, which grows as
the band narrows. See [Davies](https://doi.org/10.1007/BF01608389).

**Coverage follow-up.** The fixed-center run found sparse
dominant-line coverage on the primary links. To sample more
resonances, use a separate scan of 25 equally spaced common
offsets from -0.03 to +0.03, with winding one and half-width
0.0000018. Every size and geometry sees the same grid, and the
chemical potentials and selection criterion stay fixed. Report
all offsets, including those with no lines in the band. This
follow-up is separate from the fixed-center criterion.

**Result.** None of the 25 main settings passes across all
three golden windows. At the narrowest fixed-center width,
the four incident bands contain one in-core line at 89, one at
233, and none at 377 for winding one. Only the 89-site case
passes the dominant-line resolution check at those fixed
centers. It has a dwell ratio of about 0.00018 against the
longer immediate neighbor. A very narrow band can speed up
one exit channel when it hits a line, or sample mainly tails
when none is in band.

The common detuning scan gives 0/25 shared offsets passing.
In the golden winding-one windows, 17 of the 300 incident
band measurements contain a dominant resolved line. They
occur in 14 target-size/offset cases, and none passes both
local criteria. For example, at 233 and offset +0.030, one
line carries 98.1% of the weight in its band, and the
occupancy ratio is 1.796 while the dwell ratio is 0.684.
The scan has 89 qualifying off-target size/offset cases.

All six fixed-center energy-resolved checks miss the joint
criterion. Their equilibrium verification has a worst
absolute probability error of 7.25e-9 at the sharpest width,
where the population generator is stiff. The v48 results
are reproduced exactly at the shared widths. This is a
negative test of selection by the specified narrow
reservoir bands, including cases where an individual
transition actually dominates the sampled rate.

### v50 elastic free energy of rotation rings

Constrain the sites to the sampled rotation, and set the circumference
to `N` in units of a common rest spacing. Each neighboring pair has a
spring with that rest spacing. For the sorted circular gaps `g_j`
on the unit circumference, the resulting elastic energy is
`E_el(N) = (k/2) sum_j (N g_j - 1)^2`. The energy is zero when
the positions are evenly spaced. The [three-gap theorem](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/three-gap-theorem-steinhaus-conjecture/EA75E140919DEA9A55FEFD01EB2F677F)
describes the gap lengths of the constrained rotation. The model
uses actual gaps and applies the same spring to every bond at
every size. The rotation constraint and fixed mean density are
assumptions. Free spring positions would relax to equal spacing.

Shift every internal energy at size `N` by `E_el(N)`. Growth then
exchanges the original attachment energy plus `E_el(N+1)-E_el(N)`
with the bath. Use the v48 one-turn collective operator, chemical
potentials, temperature, and both original widths. The matrix
elements stay fixed. Test `k = 0`, `k = 0.2` (the hopping scale),
and `k = 0.4` (twice that scale) in the same 17-size windows.
Uniform hopping retains the v48 bath geometry and uses equal
spring lengths at each size. The alternate rotation uses its own
gaps. Check the 5% joint criterion for occupation and dwell with
both controls. Also run five-size energy-eigenstate population
checks at `k = 0.2` in the golden windows for both widths.
As a follow-up to the thermalized partial pass at `k = 0.4`
and width `0.36`, repeat the energy-eigenstate check for that
setting at all three centers. The first state-resolved result
cleared the threshold at the three golden centers. Repeat it
with nine-size windows and run both geometry controls in matched
five- and nine-size windows. These follow-ups use the same
coupling, parameters, and thresholds as the initial run.

For equilibrium, write `F_N = E_el(N) - T log Z_N` using the
unshifted internal partition function. Then
`P_N ~ exp(-(F_N - (mu - site_cost) N)/T)`. One bath at
`mu = site_cost` checks this identity against the actual rates.
Independently evaluate all sizes 32 through 420 for each geometry
and spring setting. At the same chemical potential, count interior
sizes with at least 5% more weight than both neighbors and compare
them with the continued-fraction denominators of each rotation.
Use those denominators only for scoring. Also solve the linear
inequalities against every size in the range to find where a
size can be at least 5% more occupied than every competitor at
any chemical potential. The global test is over that finite range.

**Equilibrium result.** At both positive stiffnesses, the only
interior sizes with a 5% advantage over both neighbors at
`mu = site_cost` are 34, 55, 89, 144, 233, and 377 for the
golden rotation, and 70, 169, and 408 for `sqrt(2)-1`.
These are all the corresponding continued-fraction denominators
in the sampled interior. Uniform hopping and the zero-spring
settings give no qualifying peaks. The same interior sizes can
each become the most occupied size by 5% at some chemical
potential in the 32–420 comparison. At `k = 0.2` with the
chemical potential fixed at the site cost, the golden mode is
55 and the six convergents carry 9.03% of the total probability.
The 5% global criterion for 233 holds over chemical potentials
of approximately 2.003507 through 2.003801. These intervals
and probabilities depend on the included sizes.

**Driven result.** All six thermalized settings miss the joint
criterion across three sizes. At `k = 0.4` and width `0.36`,
233 and 377 pass, and the dwell ratio at 89 is 1.04661. The
state-by-state follow-up at that setting passes at all three
golden centers in both window sizes. Neither geometry control
passes at any of those centers in the matched follow-up.
Ratios from the nine-size windows use the stronger neighbor
for each metric.

| Size | Occupancy ratio | Dwell ratio |
| --- | ---: | ---: |
| 89 | 1.08743 | 1.05378 |
| 233 | 1.09189 | 1.05900 |
| 377 | 1.09308 | 1.05573 |

The 18 no-spring driven comparisons reproduce v49 exactly.
Equilibrium probabilities match the single-bath rate equations
within `5.6e-16` for the thermalized size windows and `3.4e-15`
for the state-by-state checks. The positive driven result applies
to one tested setting and local windows under the secular
population model. The collective bath keeps the imposed rotation
geometry across transitions. This leaves the rotation's physical
origin and the evolution of the radiation state open.

### v51 finite anchoring and elastic relaxation

Give each site a movable arc coordinate and keep the same circumference
`N` and spring rest length one as v50. The reference positions `r_j`
are the sorted rotation samples on this circumference. A site keeps
its label and has displacement `u_j` from its reference. With
`(D u)_j = u_(j+1) - u_j` on the cycle and reference gap strain
`d_j`, minimize

```
E(u) = (k/2) ||d + D u||^2 + (p/2) ||u||^2.
(p I + k D^T D) u = -k D^T d.
```

Each well has the same stiffness `p`. At `p=0` the minimum is a
uniform ring, with mean displacement zero fixing the free rotation.
The rigid limit is v50. For positive `p`, the new gap vector is a
positive weighted average of the reference gaps, since it solves
`(p I + k D^T D) gaps = p reference_gaps`. Therefore the relaxed
geometry keeps the circular label order and the original insertion
mapping applies, even when an individual site moves across the
coordinate seam. The mechanics relax to their strain-only minima
at each size. This assumes cold coordinates, with no vibrational
entropy, excitation forces, or suppression of the resize matrix
element from the overlap of mechanical states.

Hold the bond spring at `k = 0.4`, the spring used in the v50
state-by-state positive case. Test `p/k = 0, 0.01, 0.1, 1, 10, 100`
and the rigid limit, fixed before the sweep and common to all
sizes and rotations. For a relaxed ring use its minimized energy,
inverse-gap hopping with the v50 mean, and the bath phase evaluated
at the displaced source sites. Uniform hopping keeps the matched
golden bath coordinates while giving the ring neither modulated
hopping nor elastic energy, as in v50. At zero anchoring use
translation eigenmodes for the uniform rings. This gives the free
ring an eigenbasis independent of the reference rotation.

Use both original reservoir widths, both geometry controls,
the same target counts and 5% criterion, and a wide equilibrium
sweep over 32–420. Run the driven size chain on the original
17-size windows and the state-by-state model on five-size windows
for every setting. Repeat the state-by-state test in nine-size
windows with matched controls at settings where it passes across
all three targets. The bath model keeps the prior weak-coupling
population approximation. No rotation angle, stiffness, or bath
parameter is fitted to a target size.

**Equilibrium result.** The free ring has zero elastic energy and no
5% peaks. At `p/k = 0.01`, neither rotation has any qualifying peaks.
At `0.1`, the golden rotation has all six Fibonacci peaks and six
other peaks. At `1`, `10`, and `100`, the golden peaks are exactly
34, 55, 89, 144, 233, and 377 throughout the interior of the sample.
The alternate rotation retains additional qualifying sizes at `1`
and `10`. At `100` its peaks again match its three convergents,
70, 169, and 408. The uniform-hopping control has no qualifying
equilibrium peaks across the sweep.

**Driven result.** None of the 14 thermalized settings passes
the joint test across all three centers. In the state-by-state
model the only passing settings use width `0.36` with `p/k = 100`
or rigid anchors. Both continue to pass in nine-size windows,
with neither geometry control passing in the matched windows.
At `p/k = 10` and width `0.36`, 233 and 377 clear the criterion.
The 89-site dwell is 1.04793 times the longer-dwelling neighbor's
in the five-size window. At `p/k = 100`, the nine-size windows give:

| Size | Occupancy ratio | Dwell ratio |
| --- | ---: | ---: |
| 89 | 1.08617 | 1.05321 |
| 233 | 1.09063 | 1.05835 |
| 377 | 1.09181 | 1.05510 |

The rigid baseline reproduces v50, and the released-ring size rates
agree across reference rotations. All 126 thermalized windows and
144 state-by-state windows match the corresponding equilibrium
probabilities within `1.1e-13`. Finite anchors can sustain the
driven preference, but only the strongest tested finite anchors
do so at all three centers. With those anchors the 89-site ring
retains about 97% of the rigid ring's RMS bond strain. The sweep
does not locate a continuous threshold or derive the wells that
impose the reference rotation.

### v52 repulsive growth front with free ring relaxation

Replace the site wells with a growing history. In a separate
plane, an earlier deposit casts a repulsive field while its
source moves radially outward at fixed speed and keeps its
deposit azimuth. A new source forms on the unit circle at a
minimum of the summed inverse-cube repulsion. Thus at birth
`n`, the source of age `a` has radius `1 + a G`, and a candidate
azimuth `theta` sees

```
U_n(theta) = sum_a [(a G)^2 + 2 (1 + a G) (1 - cos(theta - theta_(n-a)))]^(-3/2).
```

The first direction is arbitrary. A clockwise convention breaks
ties between equal minima. There is no prescribed divergence
angle in this front. The construction is inspired by the
repulsive deposition experiments of [Douady and Couder](https://doi.org/10.1103/PhysRevLett.68.2098).
Here the auxiliary source history is distinct from the ring
and exerts no force on occupied ring sites.

Insert a ring site at the new azimuth and let every site move under
the v50 neighbor springs. On the unit circle, subtract the evenly
spaced profile `j/N` from the lifted sorted coordinates. The
remaining displacement obeys the periodic heat equation on the
site indices, with Fourier multiplier
`exp(-4 tau sin^2(pi m/N))`. The lifted mean stays fixed. The gap
evolution preserves circular order, including when the seam moves.
The dimensionless time `tau` is the spring relaxation time spent
between successive insertions. Recompute bond energy, inverse-gap
hopping, and the bath phase at the relaxed coordinates. The resize
map uses the actual insertion slot. For each geometry keep one
prepared history of the rings at each size. The bath moves between
these snapshots and uses the adjoint embedding for removal. The
bath does not regenerate the deposition history on every jump.

Use `G = 1/16, 1/4, 1` and `tau = 0.01, 0.1, 1`, a fixed grid
common to every size. Also test full relaxation at `G = 1/4`.
The uniform-hopping control follows the autonomous front for the
phase and insertion mapping and has no elastic energy or hopping
modulation, as in v51. The prescribed golden and alternate angles
remain comparison runs with the same free relaxation. Use Bloch
eigenmodes for the uniform hopping spectra. Report the
folded divergence angle over the last 100 insertions and compare
the front at two angular search resolutions. The front searches
on 512 angles or 1024 for the check, then refines the candidate
minima. If the histories differ by more than `1e-7` turns, carry
both through to the bath calculations. Score Fibonacci counts only
after building the histories.

Use both v51 bath widths, its spring, weak-coupling population
model, 17-size windows, five-size state checks, and 5% joint
threshold at 89, 233, and 377. Expand passing state checks to
nine sizes with matched controls. The initial run found one
qualifying local state-by-state peak and no complete pass, so
also expand the setting with that local peak at all three centers.
In equilibrium use all sizes
32 through 420 and count qualifying Fibonacci and off-target
interior peaks. Read the Gibbs comparison as equilibrium of the
prepared size sectors and bath, with the externally driven growth
front treated as preparation.

**Generated angles.** The front at `G = 1` settles to a folded
divergence of `139.678562` degrees. For comparison the golden
angle is about `137.508` degrees. At `G = 1/4` the median is
`101.637746` degrees and is stable over the last 100 births.
At `G = 1/16` the late divergence varies from about `55.93`
to `127.12` degrees. Doubling the search grid changes deposited
phases by at most `5.2e-15` turns across these histories.

**Equilibrium result.** No autonomous setting has more than
one of the six Fibonacci counts as a qualifying local peak.
For example, the near-golden `G = 1` front gives one Fibonacci
peak and 48 off-target peaks at `tau = 0.01`, and one Fibonacci
peak and 35 off-target peaks at `tau = 0.1`. At `tau = 1`, no
autonomous setting has any qualifying peaks. Even prescribing
the golden angle with `tau = 0.01` produces four Fibonacci
peaks and 13 off-target peaks. Full relaxation reproduces the
released-ring result of v51.

**Driven result.** No setting in the 20-point thermalized or
five-size state-by-state sweep gives a joint pass at all three
target counts. There is one local state-by-state pass, at 377
with `G = 1/16`, `tau = 0.01`, and half-width `0.36`. In the
nine-size follow-up at the same setting, the occupancy and dwell
ratios at 377 are `1.25159` and `1.24106`. The 89- and 233-site
windows still miss the criterion. At this setting the late divergence
ranges from `55.93` to `127.12` degrees. The growth history supplies
one prepared sector per size for the bath calculation.

The largest absolute discrepancy between computed and Gibbs
probabilities is `2.16e-16` in the thermalized size chains and
`1.21e-9` in the state-by-state solves. Direct Gibbs weights satisfy
pairwise balance in the stiff windows. Scaling all rates by the
same factor changes the checked occupancy and dwell ratios by less
than `3e-9`.

### v53 carry the geometry through growth and loss

Start from the prepared v52 history, then carry all surviving
coordinates through each bath jump. A birth inserts one site.
A loss removes the newest surviving site, the label matched by
the v52 inverse embedding. Relax the actual remaining sites for
the same free-spring interval after either move. In the primary
version the auxiliary sources from past births keep drifting and
remain in the repulsive field after their ring sites are removed.
Advance the source clock by one step for each accepted jump.
A paired control reuses the original deposition azimuth at that
size, with the same carried ring coordinates and mechanical
relaxation. The fixed golden and alternate controls use the birth
index for a running source and the size index for a replayed source.

For a proposed size change, build the transition matrix from the
two geometries that the actual jump connects. The loss proposal
uses the adjoint embedding at the removed site's slot, with the
phase on the candidate smaller ring. Shift the Bohr frequencies
by the change in elastic energy. As in the thermalized v52 model,
average the outgoing rates over a canonical one-excitation state.
The mechanics is held fixed between jump events. The growing and
shrinking geometry maps include dissipation and need not undo each
other. The equilibrium identity on a single pair of frozen endpoint
geometries therefore does not imply detailed balance of the live
process on sizes alone.

Use the variable-angle `G = 1/16` case with the v52 local peak
and the near-golden `G = 1` case, both at `tau = 0.01`. Keep both
bath widths and the matched uniform-hopping, golden deposition,
and alternate rotation controls. At each of 89, 233, and 377,
apply identical forced tests to the target and both immediate
neighbors. Return to the starting count after one and four
growth–loss or loss–growth cycles. Measure the label-aligned RMS
gap distortion in units of the mean spacing, the elastic energy
change, and the ratio of mean conditional dwell at the center to
that of its longer-dwelling neighbor. Compare to v52's frozen
thermalized dwell benchmark. These equal-history probes do not
estimate stationary occupancy.

For the prior 377 peak case, also run paired bath-driven walks at
both widths, starting at 377 in the same nine-size reflected
window. Draw an exponential wait from the sum of the rates and
choose growth with its share of the rate, following the
[direct stochastic simulation rule](https://doi.org/10.1021/j100540a008).
Compare sixteen paired 16-jump trajectories for the running front
and the frozen v52 chain. Use matched random draws for waits and
directions and a fixed seed. Summarize finite-run time shares and
final sizes. The trajectory uses only local proposal rates and
does not aim to sample a stationary distribution.

**Return-cycle result.** No tested combination gives a 5% dwell
advantage at all three target counts. At 377 with half-width
`0.36`, the frozen thermalized dwell ratio is `1.41604`. With
the running front, the ratio is `1.02153` after one growth–loss
cycle and `0.88797` after four. With the loss–growth order,
it is `0.11259` after one cycle and `1.06989` after four.
Replaying the original birth phases retains the order sensitivity.
Its four-cycle ratios at 377 are `0.99012` and `1.29084` for
growth first and loss first, respectively. After four cycles with
the running front, the RMS gap change at 377 is `0.03196` or
`0.07380` of a mean bond length, depending on the order.

**Bath-driven result.** At width `0.18`, the mean fraction of
time spent at 377 over the 16 paths is `22.92%` on the frozen
chain and `15.34%` with conditions carried across jumps. At
width `0.36` the corresponding fractions are `21.37%` and
`12.43%`. Live time shares are lower in 11 and 13 of the 16
paired paths, respectively. These estimates are conditional on
starting at 377 and following 16 jumps. All 384 frozen dwell
comparisons agree with the archived v52 rates at relative
tolerance `1e-12`. The 64 sampled paths stay inside the same
reflected window.

### v54 site-resolved bath loss on long walks

Keep the v53 growth front and let every occupied site be a loss
channel. A candidate loss at site `i` removes that site, keeps the
other labels, and relaxes the surviving ring for the v53 interval.
The removal matrix is the adjoint of the phased vacancy embedding
for that candidate pair, including the change in minimized elastic
energy. Assign the channels independent bath labels and amplitude
`1/sqrt(N)` relative to the original single loss channel. The
sum of their squared matrix-element strengths is therefore matched
to v53. Let `I_i` embed the surviving site basis in the original
ring, with a vacancy at `i`, and let `P_i` be the winding-one
diagonal phase on the surviving ring. The attachment matrix for
the frozen pair is `sqrt(2/(N-1)) I_i P_i`. Its adjoint defines
`M_i(a,b)`, the removal amplitude from source eigenstate `b` to
survivor eigenstate `a`. Independent bath labels make the channel
probabilities add. Fermi's golden rule supplies the reservoir
spectral factor and the probability that the receiving bath mode
is empty. For an upper ring with canonical eigenstate weights
`pi_b`, the resulting channel hazard is

```
lambda_i = (1/N) sum_ab pi_b |M_i(a,b)|^2
                         sum_r J_r(omega_i(a,b)) [1 - f_r(omega_i(a,b))].
omega_i(a,b) = site_cost + E_el(N) - E_el(N-1,i) + e_b - e_(i,a).
```

Loss rates vary with the overlap and energy of the actual surviving
geometry. The growth front keeps the one birth channel from v53.
The active loss channels and the birth proposal form a driven
process. The birth rule does not reinsert removed sites at old
coordinates. Sources live on after ring sites disappear, and the
source clock advances only at accepted bath jumps.

Simulate these hazards by exact thinning. For a candidate parent
whose cyclic hopping matrix has spectral radius at most `B_i`,
the transition frequencies at a fixed source eigenstate lie in
`[omega_center - B_i, omega_center + B_i]`, where `omega_center`
excludes the parent's excitation energy. Use the maximum Lorentzian
on that interval and the empty-state Fermi factor at its upper
endpoint as an upper bound on the bath loss weight. The sum over
parent eigenstates of the squared embedding amplitude is exactly
`2/(N-1) * (1 - |psi_b(i)|^2)`. Together these give a computable
bound for each loss channel without diagonalizing every parent.
A rejected proposal adds waiting time and leaves the physical
state unchanged. Check the bound against a full site enumeration
on the prepared 376–378 rings for the v53 peak branch.

Use the same reflected interval 373–381, initial size 377, bath
chemical potentials, two widths, and spring relaxation as v53.
Use 128 jumps per path, with 16 replicates for the variable-angle
front at `G = 1/16` and four for each comparison. Keep the
uniform-hopping, prescribed golden deposition, alternate rotation,
and near-golden autonomous `G = 1` controls. At each width compare
all-site loss, newest-site loss, and the frozen size chain with
matched first-proposal random draws. Report the first 16, 64, and
128 jumps and the last 64 jumps. Measure the 377 time share and
test both occupancy and dwell against its immediate neighbors
with the existing 5% threshold. These are finite-horizon measures
conditioned on starting at 377. No rate or proposal parameter uses
a Fibonacci label or is fitted to a size outcome.

**Enumerated rates.** At the prepared 377-site state, the highest
and lowest site hazards differ by a factor of about 183 at width
`0.18` and 73 at width `0.36`. The exact initial all-site dwell
ratios at 377 are `1.198` and `1.163`, respectively. All 2,262
enumerated site-and-width hazards obey the thinning bounds.

**Long walks.** In the primary branch, all-site loss gives
higher mean time shares at 377 than both the newest-site and
frozen comparisons over the last 64 jumps. The occupancy ratio
compares with the more occupied immediate neighbor. The dwell ratio
compares with the neighbor having the greater mean dwell.

| Half-width | Frozen time share | Newest-site time share | All-site time share | All-site occupancy ratio | All-site mean dwell ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.18 | 13.45% | 0.72% | 18.70% | 1.090 | 0.00000267 |
| 0.36 | 13.52% | 12.90% | 22.93% | 2.232 | 0.00170 |

All-site loss misses the joint 5% criterion at both widths over
the complete 128-jump runs and over the last 64 jumps. At width
`0.18` it passes through jump 64, and the four-replicate alternate
rotation comparison also passes over the final 64 jumps. Thus
the short-run peak and individual passing settings have limited
specificity. A very long wait at 376 dominates the late dwell
comparison at width `0.18`, and a long wait at 378 dominates
at width `0.36`. Replaying those two geometries and summing all
rates directly gives conditional mean waits of `1.29e14` and
`1.70e9` in the common inverse-rate units. Resampling whole trajectories gives broad
intervals that cross the 5% threshold for both late all-site
ratios at each width. The runs show occupancy enhancement at
377, with no stable joint occupancy-and-mean-dwell preference.

All 192 walks stay in the reflected window. The matched frozen
and newest-site prefixes reproduce the 64 archived v53 paths,
and the sampler accepts 4,098 of 11,114 loss proposals across
the all-site walks. Run the same protocol with
`python -m examples.v54_site_loss --workers 8` using one OpenBLAS
thread per worker.

### v55 trap replay and fixed-time walks

Replay the two v54 long waits that dominated the late comparison,
at 376 for width `0.18` and 378 for width `0.36`. Record the
state immediately before each trap and the trapped state. Sum all
loss channels and the birth channel at the actual geometries.
Record the shortest gap, hopping spectrum, ground-state weight,
and the identity of the sites around the shortest gap. On the
same frozen states, recompute rates with each of the following
changes to the rate calculation alone. Remove the elastic step,
align the source and destination ground levels in the transition
frequency while retaining the original eigenstate weights and
matrix elements, replace the Lorentzian by its peak value, and
remove the reservoir occupation or vacancy factor. Also check
the matrix elements at zero winding. These interventions diagnose
the recorded waits. They do not alter the fixed-time walks.

Start fresh seeded walks at 377 in the v54 window 373–381. Keep
the v54 bath widths, three resize rules, and all geometry controls.
Use 16 primary replicates at each width and four for each control.
The time horizon is `10000` in the common inverse-rate units,
with an early window from `0` to `5000` and a late window from
`5000` to `10000`. Hold times are clipped at the observation
boundary and no jump is applied beyond it. Under thinning, only
proposal times strictly before the boundary can change the state.
Track occupancy by elapsed time, including the observed part of
any hold spanning a window boundary.

Use a common dwell limit of `1000` in the same time units. Score
the mean of `min(dwell, 1000)` for new visits that start during
each window and at least 1000 time units before its end. Every
such visit has its full restricted dwell observed, including
visits that are still in progress at the end of their window.
This statistic measures dwell on the declared time scale. The
unrestricted mean can depend on events beyond the horizon. Use
the 5% threshold against both immediate neighbors for occupancy
and the restricted dwell, and resample whole paths to assess
finite-run variation in the primary comparisons. Fix both time
limits and all reservoir and geometry settings before running,
independently of the Fibonacci counts.

**Trapped states.** Both extreme waits begin with a birth that
places a site very close to an existing one. The shortest gap
falls from `0.208` to `0.0110` of the mean gap at 376 and
from `0.137` to `0.0177` at 378. Inverse-gap hopping drives
the ground energy down from `-0.987` to `-13.230` and from
`-1.257` to `-8.648`, respectively. The canonical population
is concentrated almost entirely in that ground state. After
either growth or loss, the next relaxation weakens the short
bond. Even the lowest destination ground state is higher by
at least `5.56` or `3.32`, respectively, in excitation energy.

The large excitation-energy change puts the birth transition
above the occupied source levels of the reservoirs and the
loss transition below their vacant levels. The Lorentzian
tails produce additional suppression. Relative to the actual
total escape hazard, aligning the ground levels increases it
by about `7.04e11` at 376 and `1.33e7` at 378. Removing the
reservoir occupation factors gives increases of about `2.81e9`
and `3.86e5`. Flattening the bands increases the rates by
about 905 and 78. Dropping the elastic step changes either
total escape hazard by less than 20%, and removing the winding changes each
by less than one part in a million. These are numerical
interventions on the recorded links. They trace the long
waits to the close-pair hopping spectrum and Fermi suppression
under the model's assumed rapid canonical equilibration.

**Fixed-time result.** None of the three methods reaches the
joint threshold at either width in the late window on the
primary branch. In the all-site model the late ratios are:

| Half-width | 377 time share | Stronger neighbor time share | Occupancy ratio | Restricted dwell ratio |
| --- | ---: | ---: | ---: | ---: |
| 0.18 | 7.15% | 16.81% at 378 | 0.425 | 1.011 |
| 0.36 | 9.03% | 25.37% at 376 | 0.356 | 1.041 |

In the early window the frozen chain passes at both widths,
while the all-site model misses. The smaller, four-path control
groups have isolated passes at different widths. Resampling
whole paths gives broad 95% intervals for the primary all-site
ratios. Both metrics cross the 5% threshold in those intervals
at both widths. The figure shows these intervals and the point
estimates for the late window. The comparison is finite-time,
with no estimate of unrestricted mean dwell or stationary
occupancy.

### v56 bounded gap hopping

Replace the inverse-gap hopping by a normalized exponential.
For a bond with length `ell_j` in units of the mean bond length,
use `J_j = J_mean exp(-ell_j) / mean(exp(-ell))`. The decay
length is one mean bond length. The unnormalized relative law
`exp(1 - ell)` has the same value and slope at `ell = 1` as
`1/ell`. The normalization keeps `J_mean = 0.2`, and Jensen's
inequality gives `J_j <= e J_mean` at every size. The cyclic
hopping spectrum lies in `[-2e J_mean, 2e J_mean]` by the
absolute row-sum bound. Evaluate the actual row sums of the
bounded Hamiltonian when building the site-loss thinning bounds.
This prescription uses the mean spacing alone.

Reconstruct the two v54 trapped geometries and their immediate
predecessors with the original inverse-gap replay. Recompute
their full bath escape rates with bounded hopping on those same
geometries, including the v55 rate-factor checks. The elastic
energies, deletion proposals, spatial winding, and bath settings
stay fixed in the replay. This isolates a change to the excitation
Hamiltonian and its canonical population on the recorded states.

Run fresh fixed-time comparisons with bounded hopping in the
frozen, newest-site, and all-site methods. Use v55's unchanged
geometry controls, initial conditions, two bath widths, random
seeds, 10,000-unit horizon, and 1,000-unit restricted dwell limit.
Score the late window with the same 5% joint criterion and
whole-path bootstrap. Keep uniform hopping as a control. No
coupling parameter or observation time depends on a target count.

**Replayed traps.** Bounded hopping changes the largest bond
couplings at 376 and 378 from `13.224` and `8.642` to `0.508`
and `0.502`. The ground energies change from `-13.230` and
`-8.648` to `-0.684` and `-0.662`. Directly summing all escape
channels gives the following conditional mean waits in inverse-rate
units on the same two geometries.

| Size | Half-width | Inverse-gap mean wait | Bounded mean wait |
| --- | ---: | ---: | ---: |
| 376 | 0.18 | `1.29e14` | 184 |
| 378 | 0.36 | `1.70e9` | 128 |

These comparisons isolate the hopping law. They show that the
two recorded waits depended on the divergent inverse-gap spectrum.

**Fixed-time result.** No method on the primary front passes
the joint threshold at either width in either window. In the
late window the all-site model gives:

| Half-width | 377 time share | Occupancy ratio | Restricted dwell ratio |
| --- | ---: | ---: | ---: |
| 0.18 | 9.15% | 0.800 | 0.874 |
| 0.36 | 10.73% | 0.652 | 0.700 |

The 95% whole-path bootstrap intervals for the `0.18` ratios
include the 5% threshold. At `0.36`, the upper interval limits
are `0.920` for occupancy and `1.037` for dwell. Relative to v55,
the matched late all-site time-share differences are about
`+2.01` and `+1.70` percentage points, with paired intervals
spanning zero. The uniform-hopping, prescribed golden-angle,
and near-golden controls give isolated passes in their
four-path groups at width `0.18`. The 24 uniform-control
trajectories exactly reproduce v55. All 192 walks reached the
same observation boundary and their occupancy and restricted
dwell agree with independent time accounting.

### v57 spring relaxation during bath waits

Add free spring relaxation between accepted jumps. At elapsed
time `t` after a resize, evolve the coordinates with the same
cyclic heat operator as v52 for diffusion time `1e-4 t`. This
adds the diffusion of one v56 resize after 100 inverse-rate
time units. Keep the v56 relaxation at the resize itself, the
bounded hopping, and the deposition source clock, which advances
only on an accepted resize. With zero between-jump mobility the
rate law is v56. The mobility is fixed before the experiment and
has no dependence on site count.

Simulate the time-dependent hazards by Poisson thinning. For
each direction, bound the sum of the two bath factors over all
transition energies. On every energy interval, including the
two infinite tails, multiply each reservoir's largest Lorentzian
by its largest occupation or vacancy factor. The maximum across
intervals bounds the bath sum. The squared phased embedding
amplitudes sum to `2/N` for each source state of an `N`-site
growth candidate. In the loss direction their sum is bounded
by `2/(N-1)` for each candidate site of an `N`-site source.
All-site loss retains the `1/N` weight per candidate.
[Lewis and Shedler, nonhomogeneous Poisson thinning](https://doi.org/10.1002/nav.3800260304)

At a proposal time, relax the coordinates from the last accepted
resize, evaluate the actual selected channel, and accept with its
rate divided by the bound. A rejection advances elapsed time
without a resize or a source-clock tick. No step-size discretizes
spring motion between proposals. Measure the change in elastic
energy during holds so the effect of between-jump relaxation can
be separated from that of the size changes.

Use the v56 initial geometries, widths, resize rules, 10,000-unit
fixed-time horizon, late window, and restricted-dwell criterion.
Use 16 primary replicates per width and four for each comparison.
Run the two live resize rules with the same fresh proposal seeds.
Reuse the archived frozen v56 control and compare both live rules
with their corresponding zero-mobility v56 runs. The frozen
control retains its original geometry by construction. Comparisons
between mobile and zero-mobility ensembles use independent seeds.

**Fixed-time result.** The median elastic energy drop during an
observed primary all-site hold is `0.108` at width `0.18` and
`0.081` at width `0.36`. All observed holds lower the elastic
energy within numerical precision. Thinning accepts 8,395 of
9,870 proposals over the 128 live walks. The 64 frozen paths
exactly reproduce the v56 control. Independent time accounting
reproduces the fixed-time occupancy and restricted dwell.

| Half-width | 377 time share | Late occupancy ratio | Late restricted dwell ratio |
| --- | ---: | ---: | ---: |
| 0.18 | 8.22% | 0.634 | 0.836 |
| 0.36 | 12.51% | 1.062 | 0.954 |

The table uses the primary all-site front. No late comparison
with either loss rule clears the joint 5% criterion, including
the geometry controls. At width `0.36`, roughly 6.2% more time
at 377 than the stronger neighbor accompanies a lower restricted
mean dwell. The bootstrap intervals span the decision threshold
for both ratios there. The newest-site model clears the point
criterion in the early `0.36` window and misses it late.
Relative to the independent v56 runs, the changes in the late
all-site time share at 377 are `-0.93` and `+1.78` percentage
points. The path-bootstrap intervals for both differences
include zero. This comparison tests one mobility on the
fixed observation horizon.

### v58 finite internal thermalization

Keep the bounded hopping and between-jump geometry of v56.
Start with an eigenstate sampled from the canonical population.
At a size jump, use the Golden Rule rates out of that eigenstate
to sample the destination eigenstate. The next hold starts in
that sampled state. This is a secular population model, with
the fixed ring Hamiltonian during each hold and the same phase
and resize matrix elements as v56.

Compare no separate internal bath with a canonical reset
clock of rate `0.001`. At a reset, sample the canonical
population at the reservoir temperature on the current ring.
At fixed geometry that clock contributes `0.001 (pi - p)` to
the population equation, with `pi` the canonical weights and
`p` the current population. It exchanges internal energy and
leaves size, geometry, and the deposition source unchanged.
A mean reset time of 1,000 uses the existing restricted-dwell
scale. Both rates are fixed before running and have no size
dependence. Use the v56 canonical-on-every-hold result as the
instantaneous-thermalization comparison. The v57 between-jump
mechanical motion is a separate experiment.

Use the same bound on growth and loss proposals as v57. For
each accepted resize, sample the destination using the actual
row or column of the transition-rate matrix. Merge internal
reset proposals with the resize clock. A reset can change the
next resize hazard without starting a new size visit. Measure
time-weighted excitation energy relative to the canonical mean
in the late window, and keep all elapsed time inside each size
visit when measuring restricted dwell.

Use both resize rules, both bath widths, and all v56 geometry
controls. Use 16 replicates per primary width and four per
control at each reset rate with fresh seeds. As in v56, start at
377 and use the common 10,000-unit observation horizon with a
late window from 5,000 to 10,000. Score against both immediate
neighbors with the 5% occupancy and restricted-dwell criterion.
Resample whole paths for uncertainty on the primary front.

**State-carried result.** Over the late window the primary
all-site model gives the following ratios against the stronger
immediate neighbor for each metric.

| Half-width | Mean reset time | Occupancy ratio | Restricted dwell ratio |
| --- | ---: | ---: | ---: |
| 0.18 | No resets | 1.168 | 1.205 |
| 0.36 | No resets | 1.209 | 1.010 |
| 0.18 | 1,000 | 1.012 | 0.967 |
| 0.36 | 1,000 | 0.777 | 0.968 |

With no resets, the `0.18` point estimates pass the joint
criterion under both deletion rules. The intervals for both
ratios cross 1.05, and the uniform-hopping, golden-deposition,
and alternate autonomous histories also include isolated passes
in the small control groups. At width `0.36`, the primary
all-site point estimate passes only the occupancy part of the
test. With the finite reset clock, both primary deletion rules
miss the late criterion at both widths. The instantaneous
canonical comparison from v56 also misses it.

In the no-reset primary all-site runs, late excitation energy
averages `0.027` and `0.015` below the instantaneous canonical
means at widths `0.18` and `0.36`. With the finite reset clock,
the corresponding averages are `0.056` and `0.011` above them.
All 256 live walks reach the common horizon. The positive-rate
clock gives about `9.34` resets per path over the whole
observation interval. Independent accounting reproduces the
occupancy fractions and restricted dwell. The isolated point
pass at zero reset gives limited evidence for a sustained,
geometry-specific preference at 377.

### v59 reset-rate sweep with balanced controls

Keep the v58 bounded hopping, between-jump mechanics, and state
transition rules. Use reset rates `0`, `0.00025`, `0.00050`,
`0.00075`, and `0.001` for all-site loss. Check newest-site loss
at both endpoints. Run 32 fresh seeds for the primary history
and for each of the four v58 geometry controls at both widths
in every tested condition. Retain the initial 377-site ring,
the 373–381 window, the 10,000-unit horizon, the late window
5,000–10,000, and the 1,000-unit restricted-dwell limit.

Generate reset times from a Poisson clock independent of resize
proposals. For a given replicate, reuse the unit-rate clock and
scale its times by the inverse of each tested reset rate. Reuse
the resize seeds and reset-state seeds across conditions. This
matches the paths up to the first effective reset and permits
whole-seed resampling across conditions. Resets do not split a
size visit. The grid is evenly spaced across the requested
range. Rates, cohort sizes, and the decision rule are fixed
before examining the sweep.

The confirmatory setting is v58's all-site, no-reset, narrow-bath
pass at half-width `0.18`. Define the joint ratio as the smaller
of the occupancy and restricted-dwell ratios against the
stronger neighbor for each. Require its 95% lower bootstrap
limit to exceed `1.05` and the lower limit of the primary joint
ratio minus the best geometry-control joint ratio to exceed
zero. Resample matched whole seeds for both intervals. The rest
of the grid and the newest-site endpoints describe sensitivity.

**Balanced sweep result.** The no-reset, narrow-bath point pass
from v58 does not reproduce with the 32 fresh seeds. The
primary all-site sweep gives the following late ratios against
the stronger immediate neighbor for each metric.

| Reset rate | Occupancy, width 0.18 | Restricted dwell, width 0.18 | Occupancy, width 0.36 | Restricted dwell, width 0.36 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.699 | 1.064 | 0.774 | 0.874 |
| 0.00025 | 0.670 | 1.028 | 0.791 | 0.890 |
| 0.00050 | 0.667 | 1.037 | 0.763 | 0.864 |
| 0.00075 | 0.585 | 1.044 | 0.733 | 0.827 |
| 0.001 | 0.762 | 1.173 | 0.819 | 0.889 |

In the confirmatory setting the joint ratio is `0.699`, with
a 95% whole-seed interval of `0.452–0.989`. Its difference
from the best matched geometry control is `-0.347`, with a
95% interval of `-0.785` to `-0.077`. None of the ten primary
all-site conditions passes both thresholds. The four primary
newest-site endpoint comparisons also miss the joint threshold.
Six control conditions have joint point estimates above the
cutoff. These results apply to the late fixed-time window and
the tested reset grid.

All 2,240 trajectories complete the common horizon. Independent
accounting reproduces occupancy and restricted dwell and confirms
that the matched paths agree up to the first scheduled reset.
The original v58 clock still reproduces its archived zero-rate
and positive-rate paths.

### v60 wider windows with off-center starts

Repeat the v59 protocol in 33-size reflected windows centered
at 89, 233, and 377. Each window has radius 16, four times
the v59 radius. Start half of the 32 fresh seeds eight sites
below the center and half eight above it. Prepare each initial
ring by growing its front to that starting count. Every geometry
and bath condition uses the same start assignments. The birth and
loss rates see the current state and the reflection boundaries.
The target is used to place the window and score its center.

Use both bath widths, all five reset rates for all-site loss,
both newest-site endpoints, and the same four geometry controls
with balanced cohorts. Keep the v59 hopping, observation horizon,
late window, and restricted-dwell limit. Report how many paths
reach the target, how many occupy it in the late window, and
whether the target and both neighbors contribute eligible dwell
visits. Compute the same local ratios at every interior size
with sufficient observations and record off-target point peaks.
Report the pooled and start-side estimates.

Resample seeds within each start side, with matched draws across
windows and geometry controls. In the prespecified `0.18`
all-site, no-reset condition, assess whether the smallest joint
ratio across the three targets clears 1.05 and the smallest
advantage over a matched geometry control clears zero. Use the
lower 95% bootstrap limits and count undefined ratios against
confirmation. Report the other settings as sensitivity checks.
The wider windows and start offsets are shared across targets.
No rate or observation parameter is selected from the results.

**Confirmatory setting.** For the narrow bath with no resets
and all-site loss, the ratios compare the pooled target with
its stronger immediate neighbor for each metric. Reach counts
include the full 10,000-unit run.

| Target | Reached from below | Reached from above | Late occupancy ratio | Late restricted dwell ratio |
| --- | ---: | ---: | ---: | ---: |
| 89 | 16/16 | 5/16 | 0.711 | 0.845 |
| 233 | 11/16 | 1/16 | 1.202 | 1.676 |
| 377 | 9/16 | 0/16 | 0.457 | 0.562 |

At 233 the pooled estimate clears the two cutoffs, while the
joint ratios from below and above are `1.026` and `0.980`.
The pooled 95% joint interval is `0.557–1.857`. At 377 all
late target observations come from below. The target dwell
from above cannot be estimated on this horizon.

**Wide-window sweep.** No shared setting clears the joint
criterion at all three centers, even on the pooled point
estimates. Of the 42 primary target-and-condition comparisons,
five clear the pooled point cutoff. One is at 89, four are
at 233, and none is at 377. Only the 89 result at half-width
`0.36`, all-site loss and reset rate `0.001`, also clears the
point cutoff in both start groups. Its pooled 95% joint
interval, `0.823–1.488`, spans the cutoff. Eight of the 84
primary start-side comparisons have unavailable joint ratios.
The 42 primary profiles contain 111 qualifying off-target
size-and-condition comparisons by the same point criterion.

In the confirmatory setting, all three target ratios are
available in `95.1%` of bootstrap draws and all three matched
control differences are available in `91.5%`. In the draws
with defined values, the 95% intervals for the minimum target
joint ratio and minimum control advantage are `0.180–0.778`
and `-1.285` to `-0.454`, respectively. The prespecified lower
limits count the undefined draws against confirmation. This
exercise measures finite-time selection from off-center
starts, including the cases with no observed target visits.
Independent accounting verifies all 6,720 paths and the
reported occupancy, restricted dwell, reach, and peak counts.

### v61 first arrival and local retention

Repeat the v60 radius-16 windows at 89, 233, and 377 with the
same autonomous front and four geometry controls. Use the
all-site, no-reset setting at each v60 bath half-width. The
narrower width, 0.18, is the primary setting. The wider bath,
0.36, is a sensitivity check. The simulator uses v60's bath
and bounded hopping rules. Ring size sets the observation
window and the scored sizes.

Use 16 fresh seeds per starting side in every geometry and
bath setting. Measure how many walks first reach the center
by 10,000, 20,000 and 40,000 time units from starts eight
and one sites away. The denominator at each checkpoint
includes every seed assigned to that start. For the far
starts, measure the same probabilities at each successive
size along the approach to the center.

For retention, start one site from each member of the
center-and-neighbors triplet, with equal starts from each
side of each scored size. Use the first new arrival by time
9,000, allowing every eligible visit 1,000 units of
follow-up. Average the first dwell capped at 1,000 and
record exits toward larger and smaller sizes within the
cap. The longer center runs also give a center-only
retention estimate for arrivals through time 39,000.
Retention is conditional on arrival under the stated
preparation. Reach is reported alongside it.

Resample seeds within each starting side and use matched
draws across geometries, centers and distance cohorts.
For each side, compare the center's restricted dwell to
the larger of its two neighbor means. Confirmation requires
the lower 95% bootstrap limit of this ratio to clear 1.05
and the lower limit of its advantage over the strongest
geometry control to clear zero. Use the minima across the
two sides for a center and across all sides and centers for
a shared effect. Count undefined draws against confirmation.
Require at least eight eligible arrivals per side for every
probe in the comparison. Wilson intervals describe individual
reach proportions at fixed checkpoints.

**Primary setting.** Each count is out of 16. The four
reach columns count arrivals by time 40,000. The dwell
columns give ratios to the stronger neighbor by starting side.

| Target | Eight below | Eight above | One below | One above | Dwell ratio from below | Dwell ratio from above |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 89 | 16 | 5 | 16 | 15 | 1.058 | 1.648 |
| 233 | 15 | 3 | 16 | 12 | 0.807 | 0.912 |
| 377 | 14 | 2 | 16 | 12 | 1.055 | 0.797 |

Starting at 385, reach to 377 is 0/16 at 10,000 and 20,000,
then 2/16 at 40,000. The four controls reach 377 in 3 to 10
paths by 40,000. From 385, 14 of the 16 primary paths reach
384, nine reach 383, four reach 380 and two reach 378.
Both paths that get to 378 then reach 377 by the endpoint.
The drop in reach accumulates along the approach.

At 377, the first-dwell ratio from below is 1.055 with a
95% interval of 0.686–1.588. From above it is 0.797 with a
95% interval of 0.429–1.118. In the longer adjacent probe
from 378, all 12 eligible arrivals exit within 1,000 time
units. Ten exit upward to 378 and two exit downward to 376.

**Wider bath.** From 385, 4/16 reach 377 by 40,000, compared
with 6 to 13 of 16 for the controls. From 378, 15/16 reach
377. The local dwell ratios at 377 are 0.795 from below
and 0.709 from above. No center meets the retention
criterion at either width. Every probe has enough eligible
arrivals for the prespecified support threshold. The runs
support a finite-time, direction-dependent approach
problem at 377 and give no confirmed local retention peak
under these bath settings. Independent accounting verifies
all 3,840 trajectories and reproduces the reach, dwell and
exit counts.

### v62 approach under equal jump budgets

Center the same radius-16 window at 377 and two comparison
sizes, 365 and 389, chosen by shifting the center 12 sites in
each direction. Use the autonomous front and four v61
geometry controls at both bath widths, with all-site loss
and zero resets. Keep the bath, hopping and resize rules
fixed. Width 0.18 is the primary case and 0.36 is a
sensitivity check.

**Approach.** Start eight sites above each center with 32
fresh matched seeds per geometry and width. On each
trajectory, record first passage at 10,000 and 20,000 time
units and at 32, 64 and 128 accepted size changes. Stop once
the target is reached or both observation budgets have
been met. An unobserved jump checkpoint at the 160,000-unit
safety limit is unknown. Compare the primary reach fraction
with the mean of the four geometry controls in each
window. Use matched bootstrap intervals for the difference
and for its change between the longest clock and jump budgets.

**Local edges.** Probe the downward edge into each center
and its two flanking downward edges. Use 64 matched seeds
per preparation, width, geometry and edge. In the fresh
preparation the ring is grown to the source size. In the
carried preparation, grow it to one site above the source
and allow up to 16 accepted jumps to first reach the
source. Keep the resulting coordinates, source history
and excitation state. For each ring that enters, measure
its first exit direction and the time at the source
capped at 1,000 units. Unsuccessful arrivals and
unobserved exits are counted separately.

Call a direction effect large and isolated if the upper
95% bootstrap bound on the center edge's downward
probability divided by the smaller flank probability is
below one half in both preparations. Require it to be
below the corresponding ratios in all four geometry
controls and both shifted windows of the autonomous
front. For a large and isolated slow clock, use the lower
95% bound on the center wait divided by the larger flank
wait, require it to exceed two, and require it to exceed
the analogous control ratios. Both joint decisions
require at least 16 usable probes in every compared group.
Undefined resamples count against confirmation.

**Results.** Counts are out of 32 per condition. Control
ranges span the four geometry controls in the same window.
Every clock and jump checkpoint is resolved.

| Bath half-width | Center | Primary by time 20,000 | Controls by time 20,000 | Primary by jump 128 | Controls by jump 128 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.18 | 365 | 3 | 12–19 | 3 | 13–19 |
| 0.18 | 377 | 4 | 15–22 | 5 | 17–22 |
| 0.18 | 389 | 4 | 14–19 | 5 | 14–19 |
| 0.36 | 365 | 4 | 10–19 | 4 | 8–16 |
| 0.36 | 377 | 3 | 10–19 | 2 | 6–16 |
| 0.36 | 389 | 8 | 9–19 | 7 | 9–16 |

At 377 the paired 95% interval for the reach difference
at jump 128 relative to the mean geometry control is
−57.8 to −27.3 percentage points at width 0.18 and
−41.4 to −18.0 at width 0.36. The intervals for the
change in that gap between the time and jump endpoints
include zero at both widths. At width 0.18 both shifted
centers also have a reach deficit by jump 128, with
paired intervals below zero.

For width 0.18, the fresh downward exit counts from
377, 378 and 379 are 24/64, 24/64 and 25/64. The carried
counts conditional on first reaching each source are
19/45, 24/47 and 20/45. The corresponding capped waits
for fresh rings are 171, 172 and 184 time units. For
carried rings they are 187, 159 and 169. Neither the
direction nor the waiting-time criterion confirms a
large isolated barrier at 378→377 at either width.

The deficit persists when paths get equal numbers of jumps,
so physical waiting times alone cannot explain it. Its
occurrence at both shifted centers under the narrow bath
supports a transport effect shared across nearby sizes.
The edge comparisons address large local effects under these
preparations. Smaller effects and other arrival histories
remain open. Independent accounting verifies 12,480 paths
and reproduces all reach and local probe summaries.

### v63 upward bias and backtracking

Keep the v62 centers, both bath widths, zero resets and
all-site loss. Start eight sites above each center with the
same radius-16 reflecting window and stop at first passage or
128 accepted jumps. Fit on the 960 v62 approach trajectories
and validate on 960 fresh ones. Each geometry and width
receives 32 seeds per center in each batch. The bath and
resize rules stay fixed.

For each interior size, fit the odds of an upward jump
after a downward jump and after an upward jump, using a
half-count per direction. The mean of the two log odds
measures upward bias, with the two preceding directions
weighted equally. Half their difference measures the
tendency to reverse the previous jump. At the size just
above the target, only arrival from above is possible, so
the fit uses one probability. It estimates a separate
first-jump probability for the fresh initial state. These
two probabilities are assigned to the bias component.
The upper wall gives a forced downward jump in every model.

Calculate exact first-passage probabilities for the reduced
walk with states consisting of size and previous direction.
For each primary–control pair, evaluate four combinations
of the fitted bias and reversal terms. Attribute the
predicted control advantage by averaging each term's effect
when swapped first and when swapped second. The two
contributions add to the fitted gap. Also calculate the
contributions with the first jump and the final entry
edge held fixed to each matched control's probabilities.
Report percentage-point effects averaged over the four
geometry controls.

Use matched whole-seed bootstrap samples within the training
and validation cohorts, with the two cohorts resampled
independently. The gap validation check requires the
predicted minus the observed gap to be within 10 percentage
points and its paired 95% interval to include zero. Report
the observed gap alongside the fitted one. The swaps
measure model-based contributions inside the reduced walk.

**Results.** Deficits are the control mean minus the primary
reach probability at 128 accepted jumps. Positive contributions
increase that deficit. Figures are percentage points.

| Half-width | Center | Fresh deficit | Fitted deficit | Upward-bias contribution | Immediate-backtracking contribution |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.18 | 365 | 35.9 | 40.3 | 37.4 | 2.9 |
| 0.18 | 377 | 37.5 | 43.9 | 43.7 | 0.2 |
| 0.18 | 389 | 43.0 | 36.5 | 35.7 | 0.8 |
| 0.36 | 365 | 21.1 | 25.5 | 26.1 | −0.6 |
| 0.36 | 377 | 35.9 | 27.2 | 31.4 | −4.2 |
| 0.36 | 389 | 19.5 | 13.3 | 9.6 | 3.7 |

All six fitted gaps meet the validation check. Their point
errors range from −8.7 to +6.4 percentage points. All
validation paths resolve the 128-jump endpoint.

At 377 in the narrow bath, 55.3% of eligible interior
jumps in the fresh primary walks go upward, compared
with 49.9–50.2% in the controls. In the fitted model the
bias contribution is 43.7 points with a 95% interval of
25.6–58.2. The immediate reversal contribution is 0.2
points with an interval of −4.9 to +7.2. All six reversal
intervals include zero. The bias interval also includes
zero for 389 at the wider width.

With the first and final step probabilities fixed to their
matched controls, the narrow-width bias contributions at
365, 377 and 389 are 32.6, 41.3 and 31.0 points. This
supports a distributed upward bias across the nearby
windows. The reversal comparison captures dependence on
the immediately preceding jump. Longer excursions can
also reflect the local bias and additional memory.
Independent accounting verifies all 1,920 approach paths
and reproduces the six reach gaps and decompositions.

### v64 resolved rates and held-out transport

**Reversible benchmark.** Use fixed pairs of consecutive
ring geometries with the same phased attachment matrix
for each forward link and its adjoint for the reverse.
With one reservoir at chemical potential equal to the
site cost, compare the rate ratios with
`exp[-(frequency - chemical_potential)/temperature]`.
Check grand-canonical population fluxes including elastic
energy. Use two small reference sizes, all five geometries
and both widths. Also measure how far the live geometry
changes after deleting the newly added site.

**Rate audit.** Use the v63 controls, both bath widths,
all-site loss and zero resets. Capture the complete live
state at jumps 16 and 64 while it is still approaching the
target in the discretionary interior. Use four matched
capture seeds per center, geometry and width at 365, 377
and 389. For each state, compute the growth rate and the
individual loss rates at every site. The rate used by the
simulator is the arithmetic mean of those loss rates.
Cross-check the stored rates against the resolved simulator
and against the separate contributions from its two baths.

Measure directional effects in log odds of a growth jump.
Compare the carried excitation with the canonical mean of
the conditional jump probability on the same geometry.
Keep every destination mode and every loss site. Estimate
the canonical average with 48 equal-probability midpoints
over source excitation energies. The carried excitation's
own rates use its exact source mode. Check the sampled
canonical probabilities against full sums, allowing at
most 0.5 percentage point of discrepancy.
Compare that canonical mean with the one for a freshly
grown geometry at the same size. Separately, on the frozen
carried state, align the bath spectral centers and
chemical potentials to the site cost in both swap orders.
Audit the Bohr-frequency contribution of the elastic energy
by removing its shift from the same transition matrix
elements. Compare arithmetic-mean loss to newest-site loss
at matched total channel weight. These last comparisons
are local rate substitutions, so their effects can overlap.

**Held-out forecast.** Set the center at 413, two more of
the v62 twelve-site spacings above the largest training
center. The scored approach corridor is disjoint from the
training corridors. Evaluate the canonical mean
growth-jump probability on freshly grown rings across the
held-out corridor. Add a single history correction in log
odds per geometry and width. Estimate it from the captured
minus freshly prepared odds, averaging captures within
seed, then seeds within center, then the three training
centers equally. Use the unadjusted fresh-state probability
for the first jump. Compute the exact 128-jump first-passage
probability of this size-only model with the same reflection
boundary. Also record the prepared-only forecast. Neither
forecast fits first-passage counts.

Write and hash the forecasts before the 32 fresh held-out
walks per width and geometry run. Call the history-adjusted
control gap accurate if it has the observed sign, is within
10 percentage points of the observed gap, and falls within
the matched-seed 95% interval. Both widths use the same
rule. Width 0.18 is primary.

**Rate results.** The 20 frozen-link checks have maximum log
ratio error `3.6e-15` and maximum relative population-flux
error `1.2e-15`. Running a live birth and then deleting the
new site changes the gaps by 0.012–0.030 mean gap lengths
in RMS. The reversible check applies to the shared frozen
endpoints.

The rate audit uses 187 captured states and 280 prepared
size–geometry–width comparisons. Across 78 exact-sum
comparisons, the 48-node canonical estimate differs by at
most 0.150 percentage points. The carried-state growth and
loss rates include every destination mode.

| Bath half-width | Primary minus control growth log odds | Same links with elastic shift omitted | Primary minus control log growth rate | Primary minus control log loss rate |
| ---: | ---: | ---: | ---: | ---: |
| 0.18 | +0.3498 | −0.0015 | +0.0864 | −0.2634 |
| 0.36 | +0.1389 | +0.0014 | +0.0010 | −0.1379 |

The strongest rate difference is the lower deletion rate
on the primary front. The removal of the elastic part of
the transition frequency almost eliminates the growth
odds contrast on the captured states. The contrast from
changing the carried excitation to canonical weighting
is below 0.001 log odds at either width. The arithmetic
mean over all deletion channels versus the newest-site
channel changes the contrast by approximately zero at
width 0.18 and by +0.0882 at width 0.36. The spectral
centers and chemical potentials also change the contrast
in opposite directions under the local bath substitutions.

**Held-out result.** The control gap is the mean fraction
reaching 413 in the four controls minus that in the primary
front at 128 accepted jumps. Intervals use matched held-out
seeds, and all 320 endpoints resolve.

| Bath half-width | Prepared-only forecast | History-adjusted forecast | Observed gap | Observed 95% interval | Adjusted forecast error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.18 | 52.4 pp | 47.8 pp | 42.2 pp | 28.1–56.3 pp | +5.6 pp |
| 0.36 | 21.9 pp | 22.7 pp | 13.3 pp | 2.3–25.0 pp | +9.5 pp |

Both forecast gaps pass the prespecified rule. At width 0.18,
4 of 32 primary walks reach 413, and the controls reach it
in 15 to 20 of 32. At width 0.36, the model predicts a
primary reach fraction of 16.9%, compared with 31.3%
observed. Accuracy at the wider width is better for the
control gap than for the primary fraction itself.

The held-out run supports the rate-based prediction of the
transport deficit. The elastic substitution tests the
mechanism at fixed states. A walk with the elastic shift
removed could visit different states and gives a separate
test of the mechanism. Independent accounting reproduces
the forecast, verifies its hash in every held-out path, and
checks the per-site and per-bath rate sums.

### v65 elastic shift intervention

Multiply the elastic part of the growth and loss transition
frequency by 1, 1/2 or 0 inside the bath rates. In every
condition the ring geometry and its carried excitation evolve
through the usual resize rules. The shifted frequency changes
the bath weighting of each transition. This is a diagnostic
intervention on those rates for a live ring.

Use the five v64 geometries, both bath widths, all-site loss
with its existing channel weights, and zero resets. Run
matched batches at centers 365, 377, 389 and 413. For every
geometry and width use 32 fresh seeds per center, reusing
the seed across the three scales. Start eight sites above the
center in the same radius-16 window and stop at first passage
or 128 accepted jumps. The 160,000-unit safety time remains in
place. An unresolved jump endpoint is counted separately.
The uniform-hopping paths must be exactly equal across the
three scales since their elastic shift is already zero.

The four-control mean minus the primary reach fraction
defines the gap at each scale and center. The primary test
at width 0.18 averages the gaps equally across the four
centers. Use matched whole-seed bootstrap samples for
all scales and geometry controls. Require the lower 95%
limit of the full-shift gap to exceed zero and the lower
limit of half the full gap minus the zero-shift gap to
exceed zero. Report the simultaneous four-window check
using the minimum across centers, with width 0.36 as
a sensitivity analysis. For the upward-jump diagnostic,
exclude forced reflections and compare the fraction of
remaining accepted jumps that go upward.

**Results.** The four-center mean reach gaps are in percentage
points. A negative gap means the primary front reaches the
center more often than the control mean.

| Bath half-width | Full shift | Half shift | Zero shift | Full minus zero (95% interval) |
| ---: | ---: | ---: | ---: | ---: |
| 0.18 | +31.6 | +7.8 | −3.1 | 34.8 (24.4–45.5) |
| 0.36 | +22.3 | +15.4 | +0.8 | 21.5 (10.2–32.8) |

At width 0.18 the halving criterion passes on the four-window
mean and in the simultaneous test across all four centers.
The zero-shift gap has a 95% interval of −9.4 to +1.0
percentage points. The primary front made 5.2 percentage
points more upward jumps than the controls with the full
shift, and 0.24 points fewer with zero shift. Primary reach
across the four windows increases from 10/128 to 52/128.
At width 0.36 the mean passes the halving criterion, and
the simultaneous four-window test remains inconclusive.

The intervention supports the elastic frequency term as a
driver of the transport deficit in this ring–bath model.
The observed trajectory response includes changes in the
states the walks subsequently visit. Independent accounting
verifies all 3,840 paths, reproduces the paired gap estimates,
and confirms exact agreement across the shifts in all
256 matched uniform-hopping batches.

### v66 loss detuning and new-window growth

Trace the first available capture for each of seeds 0 and 1
in every v64 training group at 365, 377 and 389. Keep the
carried excitation, the geometry, all destination levels
and the v65 all-site weight. For each candidate deletion
and bath, the loss weight is the product of the phased
transition strength, the Lorentzian spectrum, and the
empty-state probability. Shift the bath frequency by the
elastic energy in each bath factor on its own and in both
factors together. Calculate all four rate sums and check
the full and omitted sums against the v64 ledger.

Split the log change in total loss into spectral and
empty-state parts by averaging each factor's effect in the
two swap orders. Also count the spectral rate removed by
transitions that move farther from each bath center and
the rate recovered by transitions that move closer.
A shift toward higher frequency opens empty bath states.
Its spectral effect depends on which side of the band each
transition occupies.

Use two new centers, 341 and 437, by extending the v65
endpoints by two twelve-site steps on each side. Use the
same five geometry groups, both widths, all-site loss,
zero resets and all three elastic shifts. Prepare the
canonical growth-jump probability at every discretionary
size using 48 source-mode quadrature nodes. At the two
starting sizes, check the primary and uniform rates against
full sums at both widths and all three shift multipliers.
The allowed discrepancy is 0.5 percentage point.

Before starting the held-out walks, use these prepared-size
probabilities in a size-only calculation. Predict the
expected number of upward jumps divided by the expected
number of discretionary jumps until arrival or the
128-jump cutoff, counting upper-wall exits as forced.
The prediction is fixed before the 32 paired seeds per
condition are run, and uses neither a fitted history
correction nor held-out trajectory outcomes.

The primary quantity is the excess upward fraction of the
autonomous front over the mean of the four controls at
width 0.18 and full elastic shift. Score each new center.
Require a positive predicted and observed contrast, an
error within two percentage points, and the prediction
inside the observed matched-seed 95% interval. Also report
the wider bath and the effect of reducing the shift. After
the scored runs, reweight the prepared-size probabilities
by the actual size visits to diagnose forecast error. This
diagnostic uses the observed walks and leaves the saved
forecast intact.

**Loss trace.** The 60 captures contain 23,078 candidate
deletions. Reconstructed loss rates agree with the archived
v64 rates to within `2.5e-17` in absolute rate. The
table gives primary-minus-control log-loss effects of the
elastic frequency shift. Positive values increase loss.

| Bath half-width | Spectral detuning | Empty-state factor | Combined shift |
| ---: | ---: | ---: | ---: |
| 0.18 | −0.411 | +0.115 | −0.296 |
| 0.36 | −0.253 | +0.103 | −0.150 |

On primary rings in the narrower bath, spectral motion
away from the lower-frequency center takes away 46.3% of
that bath's baseline loss rate, while motion toward it
restores 8.9%. These percentages use the mean of the two
orders of changing the spectral and empty-state factors.
Including both factors, the lower-frequency bath loses
33.6% of the combined baseline deletion rate, and the
higher-frequency bath adds back 11.1%, averaged over the
six primary captures. The summed loss suppression comes
principally from detuning at the lower-frequency bath.
Deletions that lower the ring's elastic energy shift their
emission frequencies upward. They contribute 84.5% of the
lower bath's away-from-center spectral loss at width 0.18
and 85.6% at width 0.36.

**Held-out result.** The full-shift contrasts are primary
minus the mean of the four geometry controls, in percentage
points of discretionary jumps going upward.

| Center | Bath half-width | Predicted | Observed (95% interval) | Forecast passes |
| ---: | ---: | ---: | ---: | --- |
| 341 | 0.18 | +9.46 | +5.88 (4.36–7.73) | No |
| 437 | 0.18 | +9.09 | +4.95 (3.55–6.55) | No |
| 341 | 0.36 | +3.48 | +3.49 (1.76–5.31) | Yes |
| 437 | 0.36 | +3.15 | +3.10 (1.41–4.92) | Yes |

The narrow-bath forecasts miss the magnitude at both new
sizes. Reweighting the prepared rates by the walks' actual
size visits changes each full-shift narrow prediction by
less than 0.1 percentage point. The remaining forecast
error is therefore associated with jump probabilities
within sizes in this diagnostic. The largest exact-check
discrepancy is 0.013 percentage points across 24 cases.

Removing the elastic shift reduces the observed upward
contrast at both sizes and widths. The reductions are 5.42
and 5.18 percentage points at 341 and 437 in the narrow
bath. They are 2.77 and 3.15 in the wider bath. All four
paired intervals for these reductions are above zero.
Independent accounting verifies the loss traces, the
frozen forecasts, and 1,920 held-out walks.

### v67 carried geometry and excitation

Replay the first eight v66 seeds per center, geometry and
bath width at 341 and 437, with the full elastic shift.
Use a separate fixed random seed to select one discretionary
jump after preparation from each archived trajectory.
Exclude the forced upper-wall exit and the final state.
Recover the complete geometry and excitation at the source
of that jump. Require every replay to reproduce the archived
trajectory. Weight each state by the number of eligible
jumps in its trajectory. Average separately by training
center and then give the two centers equal weight.

For a captured ring, calculate three growth-jump
probabilities at its current size. First take the canonical
mean on the freshly prepared ring from the v66 profile.
Then take the canonical mean on the carried geometry.
Finally evaluate its actual carried excitation. The first
difference measures the geometry effect at the same size
and temperature. The second measures the excitation effect
on the same carried geometry. These differences add on the
probability scale. Both use all deletion channels and the
same phased bath. Check the canonical mode sampling by
repeating selected sums over every mode.

Freeze predictions for 317 and 461 by extending the same
grid again by two twelve-site steps on each side. Use both
widths, the full elastic shift, all five geometries,
all-site loss and zero resets. For each geometry and width,
predict growth from fresh probabilities alone, with only
the geometry correction, with only the excitation correction,
and with both. Apply the trained corrections to later jumps.
The initial jump always uses the freshly prepared probability.
There is no fitted correction from the new windows.

Compare the primary-minus-control upward fraction at 128
jumps or first arrival, excluding the forced reflection
from the denominator. The main improvement criterion is
smaller absolute forecast error with both corrections at
each new center at width 0.18. Also report the matched-seed
interval for the improvement and the v66 forecast check.
The wider bath is a sensitivity comparison.

**Fixed-size comparisons.** All 160 replays reproduce their
v66 trajectories. The corrections below are primary minus
the mean of the four controls in percentage points of
growth probability. Intervals resample the matched replay
seeds.

| Bath half-width | Carried geometry effect (95% interval) | Carried excitation effect (95% interval) |
| ---: | ---: | ---: |
| 0.18 | −3.11 (−5.15 to −0.83) | −0.05 (−0.22 to +0.06) |
| 0.36 | −0.53 (−1.22 to +0.18) | −0.02 (−0.06 to +0.01) |

In the narrow bath, the estimated drop in upward bias
comes mainly from the ring geometry and its carried
deposition history. The excitation effect is measured
conditional on that geometry.

**Held-out results.** Entries are upward-jump gaps relative
to the controls, in percentage points.

| Center | Width | Fresh only | Geometry | Excitation | Both | Observed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 317 | 0.18 | 8.21 | 5.26 | 8.16 | 5.21 | 5.09 |
| 461 | 0.18 | 8.29 | 5.30 | 8.24 | 5.24 | 5.39 |
| 317 | 0.36 | 3.34 | 2.81 | 3.32 | 2.79 | 3.21 |
| 461 | 0.36 | 3.15 | 2.62 | 3.13 | 2.60 | 3.08 |

Both corrections together meet the prespecified point-error
improvement criterion at each narrow-bath center. The
geometry-only and combined forecasts also pass the v66
accuracy rule at both centers. The combined forecast errors
are 0.12 and 0.14 percentage points, compared with 3.12
and 2.90 for the fresh-only forecasts. The matched-seed
95% intervals for the reduction in absolute error are
−0.89 to +3.00 points at 317 and −0.64 to +3.05 at 461.
The held-out sampling uncertainty includes zero improvement.

In the wider bath, the fresh-only predictions were already
close. The combined correction increases both point errors,
and all four models meet the original accuracy rule at both
centers. The largest canonical sampling discrepancy is
0.055 percentage points across 12 exact checks. Independent
accounting reproduces the fixed-size effects, the frozen
forecasts and the estimates from 640 fresh trajectories.

### v68 elastic dependence of carried geometry

Use the 160 v67 captures at 341 and 437. Compare the
canonical jump probability on each carried geometry to
the fresh geometry at the same size, with full and zero
elastic shift in the bath transition frequencies. Preserve
the phase, spectra, allowance for all-site loss, and the
individual candidate rings within each comparison. Reuse
the full-shift carried rates from v67 and compute the
zero-shift rates on the saved states. Weight each capture
by its number of eligible jumps and give the training
centers equal weight as in v67.

The geometry contrast is the v67 geometry correction for
the primary front minus the mean of the four geometry
controls. At narrow width, require a negative full-shift
contrast and a zero-shift residual smaller in magnitude
than half of the full contrast. Use matched seed resamples
and require the lower 95% limits for both inequalities
to remain above zero. The difference between the full
and zero geometry contrasts measures their interaction
with the elastic shift.

Freeze forecasts for 293 and 485, extending the existing
grid by two twelve-site steps at each end. Keep both bath
widths, all five geometries, the same reflected windows,
all-site loss and zero resets. Predict the fraction of
discretionary jumps going upward using the fresh profiles
with and without the carried-geometry correction trained
at the corresponding shift. The first jump continues to
use the freshly prepared probability. Both forecasts are
fixed before running the 32 fresh paired seeds per group.

For each shift, compare the primary-minus-control upward
fraction to the forecast. Require an absolute error at
most two percentage points and the forecast within the
observed matched-seed 95% interval. Use this same accuracy
rule on either side of zero, since disabled-shift forecasts
can be close to zero. Report the observed and predicted
change when the full elastic shift is restored.

**Fixed-state results.** The corrections below are primary
minus the mean of the four geometry controls, in percentage
points of upward-jump probability.

| Bath half-width | Full shift (95% interval) | Zero shift (95% interval) | Full minus zero (95% interval) |
| ---: | ---: | ---: | ---: |
| 0.18 | −3.11 (−5.11 to −0.86) | +0.002 (−0.027 to +0.032) | −3.11 (−5.12 to −0.86) |
| 0.36 | −0.53 (−1.21 to +0.19) | +0.013 (−0.002 to +0.030) | −0.55 (−1.22 to +0.16) |

The narrow-bath half-residual criterion passes. Its lower
paired limit is +0.42 percentage points. The wider-bath
interval for the full-shift correction includes zero and
the wider case misses the criterion.

**Held-out results.** Entries are upward-jump gaps relative
to the controls, in percentage points. Forecasts use the
full shift in this table.

| Center | Bath half-width | Fresh forecast | Geometry-adjusted forecast | Observed |
| ---: | ---: | ---: | ---: | ---: |
| 293 | 0.18 | 9.47 | 6.52 | 5.37 |
| 485 | 0.18 | 7.22 | 4.17 | 6.23 |
| 293 | 0.36 | 3.37 | 2.82 | 1.39 |
| 485 | 0.36 | 3.51 | 2.96 | 2.69 |

In the narrow bath the correction improves the prediction
at 293 and falls 2.05 points below the observation at 485.
At 485 the fresh-only error is 0.99 points. With the shift
disabled, the narrow-bath observed gaps are +0.06 and +0.25
points. The forecast at 485 is near zero and lies below
the observed paired 95% interval. The narrow-bath upward
gap increases by 5.31 points at 293 and 5.98 at 485 when
the full shift is restored. The corresponding predicted
increases are 6.52 and 4.17 points. All four observed
full-minus-zero intervals are positive.

The same-state comparison ties the geometry correction to
elastic shifts in the narrow bath. A single correction
learned across two windows transfers unevenly to other
sizes. Independent accounting reproduces 160 state
comparisons, both-scale forecasts and 1,280 held-out paths.
The result includes a labeled view of the frozen per-geometry
values recovered from the saved run order.

### v69 detuning-dependent geometry forecast

For every prepared ring at a candidate size, define its
elastic detuning score as the log of the canonical all-site
loss rate with only the spectral filter shifted, divided by
the loss rate with the shift off. Keep the empty-bath-state
factor at its zero-shift frequency in both rates. Use the
same phase, couplings, site weights and destination modes.
Separate scores are computed for each bath width. At
uniform hopping the elastic shift and its score are zero.

Train on the 160 v68 carried-state comparisons at 341 and
437. For each capture, calculate the carried-minus-prepared
growth log odds at zero shift. Subtract that residual from
the corresponding full-shift difference to isolate the
elastic geometry correction. Fit that correction against
the detuning score of the same-size prepared ring, using a
line through zero for each geometry and width. Weight by
eligible jumps within each training center, and give the
two centers equal weight. An identically zero predictor
has zero slope. The comparison model uses the same
zero-shift residual and a constant elastic log-odds
correction from the same captures. Preserve the v68
probability correction and fresh-only model as references.

Freeze all four forecasts for 269 and 509 before running
the held-out walks. These centers extend the same grid by
two more twelve-site steps in each direction. Apply each
correction to later jumps at its current size. The first
jump uses the fresh canonical probability in all models.
There is no fitting on the new sizes. Record where a
new detuning score falls outside its training range.
Check the canonical estimates against exact source-mode
sums at the starting size for the autonomous and uniform
rings in each new window and both widths. Require errors
at these checks below 0.5 percentage points in the upward
probability and 0.01 in the log loss ratio.

Use the same five geometries, both widths, full and zero
elastic shifts, all-site loss, zero resets and the v68
128-jump endpoint. Use 32 fresh paired seeds per group.
The primary comparison is absolute error in the full-shift
upward-jump gap at each new narrow-bath center. Success
requires the detuning model to improve on the matched
constant log-odds model at both centers. Report the
absolute errors, matched-seed error-reduction intervals,
and the original two-percentage-point accuracy check.

#### Verified numerical and calibration checks

The 48-node profiles passed all eight comparisons with
exact source-mode sums. The largest absolute errors were
0.049 percentage points in the upward probability and
0.00033 in the log loss ratio. On the primary geometry at
width 0.18, the detuning fit reduced the weighted training
RMSE from 0.11762 to 0.11716 in growth log odds. At 509,
all 15 primary-geometry scores were outside their training
range at both widths. At 269, one of 15 was outside at
width 0.18 and all 15 were inside at width 0.36.

#### Held-out growth bias

All 1,280 walks reached their target or the jump budget,
with all 128 uniform full/zero pairs identical. The table
gives the autonomous front's upward-jump fraction minus
the mean of its four controls. Entries are percentage points.
The observed intervals use 6,000 matched-seed bootstrap draws.

| Center | Half-width | Observed at full shift (95% interval) | Fresh only | v68 constant probability | Constant log odds | Per-ring detuning |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 269 | 0.18 | 5.49 [3.88, 7.14] | 9.07 | 6.19 | 6.20 | 6.11 |
| 509 | 0.18 | 3.23 [1.95, 4.69] | 7.88 | 4.68 | 4.67 | 4.59 |
| 269 | 0.36 | 2.09 [0.69, 3.45] | 3.64 | 3.10 | 3.10 | 3.08 |
| 509 | 0.36 | 2.69 [1.69, 3.80] | 2.96 | 2.44 | 2.44 | 2.72 |

The detuning model met the predeclared point-estimate rule
at both narrow-bath centers. Absolute error fell from 0.714
to 0.626 percentage points at 269 and from 1.441 to 1.359
at 509. The error reductions were 0.089 with a 95% interval
of [−0.089, 0.089] and 0.082 with an interval of
[−0.082, 0.082]. Both corrected models passed the original
accuracy check at both narrow-bath centers. The point gains
at width 0.36 were 0.016 and 0.221 percentage points, also
with intervals including zero. With the shift disabled,
all four observed growth-gap intervals included zero.

The constant correction already captures most of the forecast
gain. These walks leave the incremental predictive value of
the prepared ring's detuning uncertain, especially where the
509 forecasts rely on extrapolation. The archived protocol
includes the detuning tolerance added to the saved record
after profiling and before any forecast or held-out walk.

### v70 live-ring detuning and the next jump

v69 used the detuning of a separately prepared ring at the
same size. v70 measures the detuning of the ring that arrives
at the prediction checkpoint. Evaluate both with the same
canonical excitation rule. This lets the predictor use the
geometry changed by past jumps while the outcome still comes
from the state-resolved walk, with its actual carried excitation.

Reuse the 160 archived v67 snapshots, their v68 full/zero
rates and the v69 prepared profiles. For each training
snapshot, compute `ΔD = D_live − D_prepared` using the
spectral-only loss ratio from v69. Subtract the v69 elastic
forecast from the measured elastic log-odds correction.
Fit that residual against `ΔD` with zero intercept and one
coefficient per bath width. Give centers and geometries equal
weight and weight snapshots within each group by eligible
jumps. The matched constant and prepared-ring predictions
retain their v69 fits. The live forecast adds the new term to
the prepared-ring log odds at full shift. At zero shift all
three models make the same predictions.

Use new window centers 245 and 533, the next points obtained
by extending the v69 grid 24 sites in both directions. Keep
the five balanced geometries, both bath widths, full and zero
elastic shifts, all-site loss, zero resets and 32 paired seeds
per group. Each walk starts eight sites above its center.
Stop the first pass after jump 16 or at first arrival. Score
only states still above the target and below the upper rim at
jump 16, where the next jump has two possible directions.
Report eligibility out of the 32 original seeds in each
cell. The score averages the eligible outcomes. Check the canonical
profile sums against exact mode sums at the prepared start
and at preselected live checkpoints.

Freeze the calibration before collecting these checkpoints.
Freeze predictions linked to the saved ring-state fingerprints
before replaying the full walks to first arrival or 128 jumps.
Each next-jump receipt links the saved ring state and frozen
prediction to the actual jump direction. Score each prediction
with Brier loss `(p_up − observed_up)^2`. Use one outcome per
eligible trajectory and 6,000 paired bootstrap draws over the
original seed indices. The primary criterion requires both
95% intervals for Brier improvement to lie above zero at
each new narrow-bath center with full shift on the autonomous
front. This tests direction forecasts at the checkpoint.

#### Verified calibration and frozen forecasts

The live coefficients were −0.166 at width 0.18 and +0.044
at width 0.36. They reduced the training residual RMSE from
0.08062 to 0.07837 and from 0.03390 to 0.03383, respectively,
in growth log odds. The 48-node profiles passed all eight
prepared-ring and four live full-sum checks. The largest
checked discrepancies were 0.0635 percentage points in
upward probability and 0.000138 in the log loss ratio.
The added live term changed the narrow-bath autonomous
front's frozen growth probabilities by at most 0.409 and
0.277 percentage points at 245 and 533, respectively.

#### Held-out next-jump scores

All 1,280 replays reached the target or the jump budget, and
all 128 uniform full/zero pairs matched. The replay reproduced
the frozen snapshots for all 1,108 scored predictions. At
jump 16, 73 walks had already arrived at their target and 99
were at the upper rim. The following table gives the reduction
in Brier loss from adding the live term, with 95% matched-seed
intervals, for the autonomous front at full elastic shift.
Positive values favor the live forecast.

| Center | Bath half-width | Eligible seeds | Gain over constant | Gain over prepared detuning |
| ---: | ---: | ---: | ---: | ---: |
| 245 | 0.18 | 26/32 | −0.000339 [−0.001070, 0.000395] | −0.000259 [−0.000839, 0.000292] |
| 533 | 0.18 | 28/32 | −0.000553 [−0.001504, 0.000410] | +0.000242 [−0.000338, 0.000802] |
| 245 | 0.36 | 31/32 | −0.000045 [−0.000219, 0.000124] | −0.000041 [−0.000167, 0.000081] |
| 533 | 0.36 | 32/32 | −0.000240 [−0.000795, 0.000372] | −0.000018 [−0.000113, 0.000077] |

v70 missed the primary criterion at both centers. The
constant correction gave the lowest point loss at all four
autonomous full-shift comparisons. Live detuning slightly
improved on prepared detuning at 533 in the narrow bath.
Every improvement interval in the table included zero.
The result applies to this linear correction at a single
checkpoint. Predictive value later in a ring's history
remains open.

### v71 exact rates on frozen checkpoints

Score the three frozen v70 forecasts on all 1,108 eligible
checkpoints. Reuse both centers, both bath widths, both
elastic shifts, and all five geometries with their original
seed assignments. Keep the v70 forecasts and model weights
fixed. The saved walks already identify the checkpoints.
The exact-rate calculation uses the checkpoint state and
bath settings with the original simulator rules.

At each eligible interior state, the next accepted jump has
probability `Γ+ / (Γ+ + Γ−)` of growth. Sum the birth
transition rates over all target modes. Form `Γ−` by
averaging the target-mode loss sums over every possible
deleted site, consistent with the simulator's thinning
rule. Keep the actual source basis used by the original
walk. Use all source modes in the canonical comparisons,
averaging the conditional probabilities with their canonical
weights. This is distinct from averaging hazards before
taking their ratio.

Compute three probabilities for each snapshot. Use the same-size
prepared geometry with canonical excitation, the live geometry
with canonical excitation, and the live geometry at its
actual carried mode. The first difference measures geometry's
effect under the canonical rule. The second measures the
effect of carrying the source excitation at fixed geometry.
Report signed means and RMS shifts of each component.

For a forecast `p` and exact conditional probability `q`,
the expected Brier loss is `q(1 − q) + (p − q)^2`. All three
forecasts share the first term. Compare their excess loss
against the actual-mode probability and also against the
live canonical probability. Bootstrap paired seed indices
with 6,000 draws. The primary criterion requires a positive
95% lower bound for the live forecast against both baselines
on the narrow primary front at full elastic shift, in both
windows. This tests prediction inside the specified simulator.

#### Narrow-bath comparison

The full-shift primary results use 26 frozen checkpoints at
245 and 28 at 533. Positive gains in the table indicate lower
expected Brier loss for the live forecast. The paired 95%
intervals are shown in brackets.

| Center | Geometry RMS (pp) | Excitation RMS (pp) | Gain over constant × 10⁶ | Gain over prepared × 10⁶ |
| ---: | ---: | ---: | ---: | ---: |
| 245 | 2.528 | 0.255 | −58.4 [−100.2, −18.4] | −30.0 [−60.3, −2.3] |
| 533 | 2.277 | 0.043 | +28.1 [−3.2, 62.5] | +0.27 [−22.79, 22.47] |

At 245, the live correction increased expected error against
both baselines. At 533, the closest point scores came from
the prepared and live forecasts, whose expected losses differed
by about `2.7 × 10⁻⁷`. Scoring against the live canonical
probability gives the same pattern. The geometry differences
dominate carried excitation in RMS at both centers. Their
signed means were −0.100 and −1.101 percentage points at
245 and 533, respectively.

Conditioning on the saved states, the standard error from
scoring one binary jump per state was 284–482 in units of
`10⁻⁶` Brier loss over these four comparisons. The exact
expected gains had magnitudes of 0.27–58.4 in the same units.
This sampling error is separate from the uncertainty over
checkpoint seeds reported in the table.

#### Wider bath and control checks

The full audit covers 1,108 frozen checkpoints and 857
distinct ring profiles. The dense and banded benchmark
sums agree at 257 and 545 sites. The maximum discrepancy
against the simulator's checked source-mode channel sums
was `9.85 × 10⁻¹⁷` in rate units.

On the wider-bath primary front, geometry RMS was 1.581
percentage points at 245 and 2.191 at 533, compared with
0.237 and 0.037 for excitation. All four wider-bath gain
intervals on the primary front included zero. With the
elastic shift at zero, the primary geometry RMS ranged
from 0.021 to 0.063 percentage points across the two widths
and centers in their respective trajectories. All uniform
full-shift and zero-shift probabilities agreed exactly.
The fast-step 245 and golden-deposition 533 controls each
showed an isolated positive comparison against both
baselines in the wider bath. These are exploratory cells
outside the narrow-bath primary criterion.

### v72 birth and deletion channel attribution

Reuse the 1,108 frozen v70 checkpoints at 245 and 533 and
the exact v71 rate receipts. Keep both widths, the five
geometries, the original seed assignments, and the two
elastic-shift cohorts. Evaluate full and zero elastic
shift on every checkpoint and its same-size prepared
ring. Each intervention holds the geometry and the
transition overlaps fixed and alters the elastic term
in the transition frequencies. No Fibonacci sizes or
Fibonacci-based settings enter the group definitions.

Align the two source-mode distributions by common canonical
energy quantiles. Integrate each interval of their combined
CDF breaks exactly. This preserves the canonical probabilities
of the prepared and live rings at both endpoints. Recompute
the intermediate probabilities with only the birth hazard
swapped or only the all-site loss hazard swapped. Average
each channel's marginal contribution across both swap
orders. Birth and loss contributions add to the full change
in growth probability. The intermediate rates are mathematical
swaps used for attribution.

Apply the same two-order split to the elastic intervention
on each frozen ring. The difference between the resulting
live and prepared elastic responses measures the interaction
of geometry and frequency shifts. Separately report the
geometry contributions at each fixed shift setting.

For birth, save the insertion gap in units of mean spacing
and the elastic shift of the birth transition. For each
deletion site, save the left and right gaps, birth rank,
age, elastic shift, and canonical mean hazard. Use the
arithmetic mean of the two normalized gaps to define short,
typical, and long neighborhoods with fixed cutoffs of 0.9
and 1.1. Divide site age in resize ticks by the ring's
current tick and cut at 0.25 and 0.75 for young, middle,
and old sites. A group's loss
contribution is the sum of its site hazards divided by the
total number of possible deletion sites in the ring.
Summarize the share of absolute elastic loss response from
the most responsive 10% of sites. This share is undefined
when the elastic response is identically zero.

Use 6,000 paired seed draws. The primary comparison is
loss RMS minus birth RMS in the 0.18 full-shift cohort
on the primary front, with full shift evaluated. Name a
leading channel if both 95% intervals exclude zero in
the same direction. Use change in insertion gap and birth
elastic shift as associations with the birth attribution.
Site grouping and associations characterize where the
observed shifts occur.

#### Narrow-bath attribution

The primary full-shift cohort uses 26 checkpoints at 245
and 28 at 533. Each checkpoint is evaluated with both
elastic settings. The birth and loss columns give RMS
contributions in percentage points. The bracketed values
give paired 95% intervals for the full-shift RMS difference.

| Center | Birth full | Loss full | Loss minus birth full | Birth zero | Loss zero |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 245 | 2.518 | 0.508 | −2.010 [−2.597, −1.350] | 0.035 | 0.0022 |
| 533 | 2.090 | 0.467 | −1.623 [−2.019, −1.174] | 0.018 | 0.0023 |

Birth has the larger contribution in both windows. In the
narrow bath, the live-minus-prepared change in insertion gap
is negatively associated with the birth contribution
at 245 and 533 (`r = −0.90` and `−0.49`). The change in
elastic frequency shift is positively associated with it
(`r = +0.97` and `+0.59`). The two geometric descriptors
are associations measured on the same snapshots.

The signed mean loss contribution is −0.416 percentage
points at 245 and −0.424 at 533, with paired intervals
[−0.535, −0.307] and [−0.499, −0.353]. Swapping in the
live loss rates therefore lowers the mean growth probability.
The corresponding birth
means are +0.316 and −0.677 percentage points, with both
intervals crossing zero.

In the fixed live geometry intervention, both channels give
positive mean contributions. The mean birth
contribution is +2.285 percentage points at 245 and +0.598
at 533. The mean contribution from suppressing deletion is
+6.553 and +4.558 percentage points, respectively. This
intervention holds the coordinates and transition overlaps
fixed for every channel.

The most responsive 10% of sites account for 33.7% of the
absolute live elastic loss response at 245 and 40.3% at 533.
This concentration is measured within each ring before
averaging over seeds.

Sites in long-gap neighborhoods make up 39.8% and 35.5%
of the live rings at 245 and 533, and account for 74.6%
and 82.7% of the absolute loss response. The oldest age
group makes up 26.0% and 25.6% of the sites and accounts
for 46.0% and 49.6% of the response. The gap and age
groupings use the same deletion channels, so their shares
can overlap.

#### Wider bath and control checks

The wider-bath primary birth contributions are 1.606 and
2.196 percentage points RMS at 245 and 533. Loss contributes
0.349 and 0.274, respectively. The insertion-gap association
reverses sign at 245 in the wider bath. The signed association
at 533 spans zero in that bath.

In the narrow bath, the golden-deposition, alternate-rotation,
and faster-step front controls also give larger birth RMS
in both windows, with paired intervals favoring birth.
All 114 uniform-hopping profiles give identical birth and
site-resolved deletion rates across the two elastic settings.

The audit covered 857 ring profiles and 1,108 frozen
checkpoints in 40 cells. The largest discrepancy between
summed site and total loss rates was `3.47 × 10⁻¹⁸` in rate
units. The largest difference from an archived v71 endpoint
or source-mode rate was `2.22 × 10⁻¹⁶`.

### v73 elastic insertion-cost swaps

Reuse every eligible frozen v72 checkpoint at 245 and 533.
Retain both original bath widths, both elastic history
cohorts, all five geometries, and the original seeds.
For each prepared/live pair, take the two elastic insertion
costs from their frozen birth proposals. Recalculate each
birth under both costs, keeping its insertion slot,
electronic spectrum, matrix overlaps, and source weights.
Keep the two v72 deletion vectors as fixed backgrounds
and average the growth probability over both backgrounds
using v72's canonical energy-quantile pairing.

Average the two orders of switching the geometry and the
insertion cost. Their contributions sum to the v72 birth
attribution at the original bath width. Within each fixed
geometry, apply the two costs independently to the Lorentzian
filter and the Fermi occupation. Average the two orders of
switching these factors, then average over the two geometries.
The two factor contributions sum to the insertion-cost
contribution. The remaining geometry effect combines the
changes in electronic mode energies, excitation weights, and
transition overlaps.

Let `B` be the total birth contribution and `C` the
insertion-cost contribution. Recovery means
`1 − mean((B − C)^2) / mean(B^2)`. Bootstrap the original
seed indices in 6,000 paired draws. For the width test at
245, also evaluate both birth widths on each fixed cohort
using its original v72 deletion rates. A reproduced sign
reversal has a wholly negative interval for gap correlation
at width 0.18 and a wholly positive interval at width 0.36.
The widths and two insertion costs are prescribed by the
archived experiments.

#### Insertion-cost recovery

Across 787 distinct prepared/live birth-profile pairs and
1,108 frozen checkpoints, the largest discrepancy from
the original v72 rate or probability endpoints was
`3.33 × 10⁻¹⁶`. The insertion-cost contribution is exactly
zero on all 220 uniform-hopping checkpoints. The primary
narrow-bath results are below.
The RMS columns are in percentage points of growth
probability. The recovery interval is a paired 95% interval.

| Center | Squared birth contribution recovered | Spectral RMS | Occupation RMS | Geometry remainder RMS |
| ---: | ---: | ---: | ---: | ---: |
| 245 | 99.919% [99.841%, 99.956%] | 6.383 | 3.920 | 0.072 |
| 533 | 99.983% [99.972%, 99.990%] | 6.151 | 4.909 | 0.027 |

#### Width reversal at 245

Changing the birth-side width reproduces the sign reversal
on both frozen cohorts. The associations of the spectral
and occupation terms with the insertion-gap change keep
opposite signs at both widths. On the frozen 0.18 cohort,
widening the birth bath changes the spectral RMS from
6.38 to 2.25 percentage points and occupation RMS from
3.92 to 3.55. The wider-bath cohort shows the same ordering
change. The spectral term has larger RMS in the narrow
setting, and occupation has larger RMS in the wider setting.
Both settings use the same deletion background for each
checkpoint.

### v74 frozen birth-width crossover

On every v73 checkpoint, evaluate birth half-widths of
0.18, 0.21, 0.24, 0.27, 0.30, 0.33, and 0.36. Keep the
recorded walk width as a cohort label. Use both archived
full-shift v72 deletion vectors at the cohort's native
width as fixed backgrounds. Average over those backgrounds
using the same common canonical energy quantiles as v73.
The geometry conditions, original elastic history arms,
and matched seeds remain those of the frozen checkpoints.

In the forecast stage, reconstruct each prepared ring's
birth transition spectrum and take both insertion costs from
the archived profiles. The slope forecast multiplies the
change in insertion cost by the prepared-ring probability's
local derivative. Differentiate the spectral filter and
occupation factor separately, sum their rate derivatives,
and apply `D G′ / (G + D)^2` for each fixed deletion
background `D`. The finite-cost forecast evaluates the same
prepared spectrum at both costs and takes the difference.
Freeze these curves and their input hashes before evaluating
any live birth spectrum on the width grid.

Evaluate the live birth at both costs in the second stage.
The exact birth contribution compares the live ring at its
own cost with the prepared ring at its own cost. The exact
cost contribution averages the finite-cost changes in the
prepared and live geometries. Both recover their v73 endpoint
values at widths 0.18 and 0.36.

Measure the seed-paired correlation between insertion-gap
change and each birth response across the fixed grid. A
supported crossover has one upward crossing and 95%
paired-bootstrap intervals below zero at 0.18 and above
zero at 0.36. Interpolate the crossing within its adjacent
grid bracket. Report the fraction of 6,000 bootstrap draws
with a single upward crossover, and give the interval
conditional on such draws. Compare each forecast with the
exact birth benchmark using the bracket, separately in
each full-shift origin cohort. The grid and analysis were
specified without Fibonacci-based tuning.

#### Forecast and live crossover results

The audit covers 1,108 checkpoints and seven birth-side
widths in each of 40 seed cohorts. The largest discrepancy
from the archived v73 birth or cost endpoints was below
`2.45 × 10⁻¹⁵`. The table gives the supported full-shift
autonomous-front crossovers and paired 95% crossing
intervals conditional on draws with a unique upward flip.

| Center | Origin half-width | Exact birth crossover | Finite-cost forecast | Exact grid bracket |
| ---: | ---: | ---: | ---: | ---: |
| 245 | 0.18 | 0.2567 [0.2545, 0.2594] | 0.2583 | [0.24, 0.27] |
| 245 | 0.36 | 0.2565 [0.2517, 0.2636] | 0.2585 | [0.24, 0.27] |
| 533 | 0.18 | 0.2871 [0.2851, 0.2915] | 0.2879 | [0.27, 0.30] |
| 533 | 0.36 | Unresolved | Unresolved | Point bracket [0.33, 0.36] |

The finite-cost forecast locates all three supported
brackets. The local slope misses both supported 245
crossovers and places the supported 533 crossover one grid
interval too high. Across the four primary-front cohorts
and all seven widths, the finite-cost RMS error against
exact birth spans 0.022–0.061 percentage points, compared
with 1.54–2.95 for the local slope forecast.

At 533 in the wider-origin cohort, the exact birth curve
has an interpolated point crossing at 0.3498. Only 62.4%
of draws have a unique upward crossover, and the exact
correlation at width 0.36 has an interval of [−0.354, 0.917].
Both origin cohorts at 245 have one upward crossing in every
bootstrap draw. The crossover locations describe frozen
ring histories and the birth-side width intervention with
their native deletion rates.

### v75 crossover transfer to 221 and 557

Extend the v74 centers outward by 24 sites to 221 and 557.
Use a fresh seed family (7501, 32 replicate indices) paired
across both centers, both origin widths (0.18 and 0.36),
both elastic history scales (0 and 1), and the same five
geometry controls. Start eight sites above each center
with a radius-16 reflecting window, all-site loss, and zero
resets. A walk contributes a checkpoint when its sixteenth
accepted jump leaves it in the interior above the center.
The run archives the full sampled prefix and the eligible
state. Centers, widths, sampling, and scoring are fixed
before the live outcomes, with no Fibonacci-based tuning.

At each eligible checkpoint, prepare a reference ring of
the same size and geometry class. Evaluate each ring's
mode-resolved deletion rates at its origin bath width with
full elastic shifts. Sum over every distinct deletion site
and divide by the site count. Hold the two resulting rate
vectors fixed across all seven birth widths. Measure the
mechanical insertion cost in each ring during this step.

Use v74's common canonical energy quantiles to evaluate
the prepared birth probability at the prepared and live
insertion costs. Freeze both the local linear forecast and
the finite-cost difference. The live birth spectra are
evaluated after that freeze. The exact birth response is
the live probability at its own cost minus the prepared
probability at its own cost, on the same deletion backgrounds.

Use the v74 correlation with insertion-gap change and
resample whole paired seeds (6,000 draws, seed 7502). The
same single upward crossing and endpoint sign intervals
define support. Score all four full-shift autonomous
cohorts by agreement on support and, for each supported
benchmark, the adjacent-width bracket. Failure to establish
support is recorded as unresolved. Each of the other
geometry and history cohorts also has its own result.

#### Held-out crossover results

The run retained 1,211 of 1,280 walk arms across 40 cohorts.
Fifty-eight arms reached the center by the checkpoint jump
and eleven ended on the upper rim. The 936 distinct fixed
deletion profiles and both prepared forecasts were frozen
before evaluating the live birth responses. The largest
discrepancy from the walk kernel at the newest deletion site
was `1.13 × 10⁻¹⁶` across the checked source modes.

| Center | Origin half-width | Checkpoints | Exact birth crossover (95% interval) | Finite-cost forecast | Local slope forecast |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 221 | 0.18 | 28 | 0.2644 [0.2538, 0.2816] | 0.2678 | Unresolved |
| 221 | 0.36 | 28 | 0.2586 [0.2547, 0.2626] | 0.2610 | 0.2200 |
| 557 | 0.18 | 31 | Unresolved | Unresolved | Unresolved |
| 557 | 0.36 | 30 | Unresolved | Unresolved | 0.2622 |

Crossing intervals are conditional on bootstrap draws with
a unique upward crossing. At 221 both exact and finite-cost
forecasts cross inside [0.24, 0.27] in the observed sample.
Every draw finds a unique upward crossover in both cohorts.
At 557 the narrow-origin exact curve stays negative at every
tested width. The wider-origin curve has an interpolated
point crossing of 0.3493, with only 63.1% of draws giving a
unique upward crossing and a width-0.36 correlation interval
of [−0.373, 0.940]. The finite-cost point crossing there is
0.3507 and also unresolved.

The finite-cost forecast matches both supported brackets
and both unresolved calls. The local slope matches one of
four calls and neither supported bracket. Across the four
primary cohorts, the finite-cost RMS errors in the exact
birth response range from 0.019 to 0.076 percentage points.
The local slope errors range from 1.83 to 3.88 percentage
points. At 557, low probability error coexists with weak
evidence for a sign reversal.

The controls show a second route to a crossover. Both 557
origin-width cohorts with uniform hopping have supported
exact crossovers in [0.24, 0.27]. The elastic insertion cost
is zero in that control, and the prepared and live ring
shapes still affect overlap weights. The two elastic history
arms are identical there. The faster autonomous front also
has a bracket miss at 221 in the wider-origin full-shift
cohort. The exact bracket is [0.24, 0.27] and the finite-cost
forecast brackets it one interval higher.

---

## Why everything settles to `2 sqrt(2)` (the v16 answer)

Tsirelson's bound: CHSH `S <= 2 sqrt(2)` for any quantum theory.
Mechanism: correlators are unit-vector inner products; the optimum
places four settings `pi/4` apart, giving `S = 4 cos(pi/4) = 2 sqrt(2)` —
the square's diagonal (classical = side `2`, algebraic limit = `4`).
Operator view: `B^2 = 4I + [A1,A2][B1,B2]`, `||B^2|| <= 8`, saturated at
maximal commutators => 2-sqrt(2) is **maximal incompatibility**.
Deep view: information causality / macroscopic locality single out
exactly this value — the most nonlocality consistent with non-trivial
information processing. **[std]**

Structural parallel inside the framework: phi and sqrt(2) are both
extremal quadratic irrationals — phi maximizes non-closure (hardest to
rationally approximate), sqrt(2) maximizes nonlocality (hardest to
classically reproduce). Same kind of object: the largest departure a
consistency constraint allows.

---

## Ledger — what's standard vs new

| claimed phenomenon | status | where |
|---|---|---|
| Eddington factor-2 | std, reproduced 2.04 | v7 |
| Shapiro delay curve | std, reproduced | v8A |
| quadrupole 2w radiation | std, reproduced | v8B |
| critical impact parameter 3 sqrt(3) M | std, bracketed at two step sizes | v12 |
| Hawking M^-2 / M^3 linear | std, reproduced | v13 |
| Malus cos^2(d/2), Tsirelson 2 sqrt(2) | std, reproduced | v16–v17 |
| branch cut -> KK charge healing | new framing | v3 |
| recurrence dw = phi^2 | new | v2 |
| no-horizon-from-smooth-bump | new (toy theorem) | v8C |
| 1-D fiber = classical (3 proofs) | new synthesis | v14–v16 |
| Fibonacci charge no-go | new | v18 |
| golden coupling ladder as phi's home | new | v3, v18 |

---

## Open problems

1. ~~Dynamical bundle.~~ **Done — T17**: wave dynamics on base x S^1
   with a golden potential excites only Fibonacci modes; KK mass tower
   modulates the ladder. (Full S^3 dynamics still open.)
2. ~~Phyllotaxis microstates.~~ **Done — T13**: golden cells are
   area-fair; Fibonacci cell counts give a golden staircase hugging
   A/4 with worst-case undershoot 1/phi.
3. ~~Binary merger.~~ **Done — T14**: inspiral chirp -> merger ->
   ringdown reproduced; quadrupole `2*omega` radiation throughout.
4. ~~3+1 ADM.~~ **Done — T18**: conformally flat is exact in 2+1D;
   nonlinear Hamiltonian constraint with self-determined Lambda;
   Raychaudhuri focusing blow-up reproduced. (Full BSSN/shift/lapse
   slicing conditions remain open.)
5. ~~Running coupling / ladder origin.~~ **Done — T15/T16**: the
   ladder is the Perron eigenvalue of the golden-mean-shift transfer
   matrix; ln phi = 0.4812 is simultaneously the coupling slope and
   the topological entropy per site.
6. ~~Spherical-sector microstates (string-net).~~ **Done — T30/T31**:
   raw admissible labelings carry ~1.1 nats/cell of LOCAL constraint
   entropy (gauge volume), while the F-move quotient on punctured
   patches counts exactly F_{B-1} fusion channels — slope ln phi,
   intercept -2 ln D — the TEE constant derived from the lattice.
7. **N = F_k mechanism remains open.** T34 gives the record property,
   T35 assumes a ladder, and T36 gives spectral evidence. The v44
   reset model and the v45 state-carrying channel fail their dwell
   criteria. v46 derives rates for one local reservoir interaction
   and also fails its selection criterion. v47 narrows the energy
   mismatch by coherent full-ring coupling. v48 redistributes
   transition weights through fixed spatial phases, and v49
   isolates lines at shared detunings. Neither produces robust
   Fibonacci selection. v50 supplies a size preference through
   local elastic energy on a pinned rotation. v51 releases the
   sites against finite anchors. Equal-strength anchors preserve
   the Fibonacci equilibrium peaks, while the driven criterion
   survives only at the strongest tested anchoring. v52 replaces the
   wells with a history-dependent repulsive front and free springs.
   The front can generate an angle close to the golden angle, yet
   the joint size criterion still fails. v53 carries the geometry
   through jumps and finds a history-dependent dwell advantage
   at 377. v54 resolves bath-driven losses by site and finds
   elevated time share at 377 with highly variable dwell and
   no robust joint peak in longer walks. v55 traces its rare
   neighboring stalls to close-pair hopping and reservoir
   occupation, and the primary peak misses the fixed-time
   criterion. v56 removes those replayed stalls with a
   size-independent hopping ceiling and still misses the
   primary fixed-time criterion. v57 allows the springs to
   relax during bath waits. It gives a small late occupancy
   advantage at one width and misses the joint criterion. v58
   carries excitation states through size changes. Its
   narrow-bath no-reset point pass is accompanied by broad
   intervals and passes in controls. v59 tests a balanced
   reset-rate grid and fails to reproduce that late peak with
   fresh seeds. v60 widens the windows and starts away from
   each target. Its occasional local peaks are sensitive to
   the starting side and fail the common three-size criterion.
   v61 measures access and first-arrival dwell separately.
   The 377-site ring is slow to reach from eight sites above
   at both widths. Adjacent starts improve reach and give
   no confirmed local retention peak.
   v62 finds the narrow-bath approach deficit after equal
   numbers of jumps at 377 and both shifted comparison sizes.
   The direct edge probes miss the large local barrier criterion.
   v63 attributes most of the fitted narrow-bath deficit
   to bias toward growth. The immediate reversal
   contributions have intervals that include zero.
   v64 identifies elastic transition-energy shifts as the
   main rate-odds contrast on the captured states and
   predicts the reach deficit in a held-out window.
   v65 changes that term during full walks and reduces the
   reach deficit at the four tested centers in the narrow bath.
   v66 locates the loss suppression in the bath spectrum and
   predicts the wider-bath growth bias at two new sizes.
   Its size-only predictions overestimate the narrow-bath bias.
   v67 recovers the carried ring state at fixed size and
   identifies the geometry correction as the main improvement
   to the narrow-bath forecasts at two further sizes.
   v68 shows the correction depends on elastic frequency
   shifts, with mixed accuracy from a single correction
   across two further windows.
   v69 gives small point gains using per-ring detuning at
   two new centers, with improvement intervals spanning zero.
   v70 measures live detuning before a held-out jump and
   misses the paired improvement rule at 245 and 533.
   The emergence of a ladder under evaporation remains open.
8. ~~T*M prefactor~~ **Done — T33**: the 12% is a secant-vs-endpoint
   artifact.  T_k is the rung secant; quoting it at endpoint M_k
   gives 1.12 x Hawking, at M_{k-1} gives 0.88, at midpoint
   conventions ~1.000, and at the mean-value mass M* = 0.893 M_k
   exactly 1/(8 pi) for the smooth calibrated entropy.
