# M7 briefing - bifurcations of cycles in two parameters (Stage 5). Start here.

Written in December 2026, after M6. Read this, then `CLAUDE.md`
("Direction", "Numerical facts", especially the M6 entries), then the
plan's section 8 (`D:\Documents\rust\GUITest\docs\bifurcation-rust-plan.md`).
The crate is a reusable library for desktop and web front ends (a separate
project wraps it in a C API): results as owned plain data, no threads, wasm
must build. websim was a prototype; nothing here is for it.

## Goal

**M7: follow a fold of cycles, a period doubling and a Neimark-Sacker in
two parameters**, and detect the codimension-2 points of cycles on those
curves. Specification Stage 5 (section 7.5, "Two-parameter continuation of
these curves"):

- three extended defining systems sharing one layout: the LPC curve
  (unknowns x, T, v, h, lambda_p, lambda_q), the PD curve (antiperiodic v,
  no h, no phase row for v) and the NS curve (complex v, the rotation angle
  theta as an unknown);
- each started at a bifurcation located on an M6 cycle branch, with its
  null vector seeded there;
- codimension-2 points on them: multiplier collisions (LPPD, LPNS, PDNS,
  NSNS), the strong resonances R1-R4 on an NS curve (theta reaching 0, pi,
  2 pi/3, pi/2), and the coefficient zeros CPC (cusp of cycles) and GPD
  (generalised period doubling);
- the normal-form coefficients of a fold of cycles and of a period
  doubling, which Delphi computes in this stage and which CPC and GPD need;
- a library entry point (a cycle counterpart of `CurveRun`) and the harness
  `curve --type lpc|pd|ns`, with the `cycles` seeding options.

Out of scope unless decided otherwise (decision 1): the Neimark-Sacker
coefficient and the Chenciner point CH, which Delphi deferred for want of a
reference value. That reference now exists (below).

## What is new since Delphi: independent reference values

Delphi had no outside check on any cycle normal-form coefficient, left the
period-doubling coefficient's MAGNITUDE "unpinned" (only its sign trusted),
deferred CH for want of a single reference value, and never ran an NS curve
("no bundled model has a Neimark-Sacker"). The MatCont manual (August 2019,
already used in M4 and M6; read it with the Read tool's `pages` parameter,
PDF page = printed page) supplies all of these:

| Where | System | Printed values |
|---|---|---|
| 7.7, 8.3.5 (pp. 60-62, 80-82) | adaptive control `adaptx` (in `tests/matcont_cycles.rs`) | PD coefficient -4.267675e-2 at alpha = 0.6303020 and +4.268472e-2 at -0.6303020; the PD curve in (alpha, beta) is a closed loop with two R2 points: (5.317604e-9, 1.698711), period 4.841835, (a,b) = (-7.330657e-2, 5.220090e-9), and (-3.045539e-7, 0.6782783), period 9.058318, (a,b) = (-1.060571e+1, -3.537444e-4) |
| 8.4.4 (pp. 85-89) | fast Morris-Lecar `MLfast` (in `tests/matcont_cycles.rs`) | LPC coefficient -2.334578e-1 at y = 8.456948e-2; the LPC curve in (y, z) "shrinks to a single point" (it should end where M4's Hopf curve has its Bautin point: a cross-check between M4 and M7) |
| 8.5.4 (pp. 92-97) | autonomous electronic circuit `torBPC` (new) | Hopf at nu = -0.589286, l1 = -4.549030e-1; on the cycle branch (N = 25, m = 4): LPC at nu = -5.844928e-1, period 8.41187, coefficient 1.788366e-1 (1.788080e-1 in the other printing: MatCont's own spread is 1.6e-4); **NS at nu = -5.957504e-1, period 8.861100, coefficient 2.674115e-3**; PD at nu = -6.146817e-1, period 9.256846, coefficient -6.068982e-3; on the NS curve in (nu, epsilon) the point E0 at nu = -0.591612, epsilon = -0.000006, period 8.793572, kappa = cos(theta) = 0.822406 |

`torBPC` (manual equation (80), with z' = y + epsilon):

```text
x' = (-(beta + nu) x + beta y - a3 x^3 + b3 (y - x)^3) / r
y' = beta x - (beta + gamma) y - z - b3 (y - x)^3
z' = y + epsilon
p = [beta, gamma, r, a3, b3, nu, epsilon] = [0.5, -0.6, 0.6, 0.32858, 0.93358, -0.9, 0.001]
start (0.00125, -0.001, 0.00052502), free parameter nu
```

Its one-parameter cycle branch is an M6 check that M6 never had: our NS
detection has only been tested on closed forms. **Do it first** (step 0).

## Read first (all read-only)

Delphi project: `D:\Documents\Embarcadero\Studio\Projects\Bifurcation_Delphi`

| What | Where |
|---|---|
| Spec: Stage 5 | `BifurcationSpec.md` section 7.5, lines ~916-1100 (the three systems, the closed-form targets, why a PD has none, the deferred CH, the cusp-of-cycles model, the coefficient and the phase reference) |
| The systems, seeding, test functions, coefficients | `src\Bifurcata.CycleCodim2.pas` (2,487 lines; the header, lines 1-200, is the design) |
| Tests | `tests\Bifurcata.Tests.CycleCodim2.pas` (1,214 lines, 7 suites, 59 checks) |
| Lessons | Delphi `CLAUDE.md` lines ~186-300 (PD coefficient, cusp of cycles, the phase reference, mesh independence, the identically zero test function, the NS sign at theta = pi, PD has no closed form, the Jacobian colouring) and ~630-800 (what ran end to end, the fold re-solve bug) |
| Baseline recipes | `baselines\regen.bat`: `:cyccurveh` (line ~143) and `:cyccurve` (~300); `morris_lecar_lpc.opts.json` |
| MatCont's formulations | manual sections 8.3-8.5 (pp. 78-97): minimally extended systems for all three curves, the test functions on each, the coefficient formulas (b for LPC, c for PD, d for NS) |

## Tests to port (7 suites, 59 checks)

1. the fold-of-cycles system against a closed form (the residual at the
   Bautin normal form's exactly known fold: orbit, period, null vector and
   h written down; order-4 convergence; four orders larger 0.05 away);
2. continuing a fold-of-cycles curve (Bautin: m1 = -m2^2/4, r^2 = m2/2,
   T = 2 pi / w, along the whole curve);
3. a period doubling, located and then followed (Rossler: against
   `floquet_multipliers`, an independent construction, and the published
   c = 2.8324);
4. a Neimark-Sacker curve against a closed form (`TNSExact`: locus a = 0,
   theta = 2 pi W, eigenfunction known; at an angle clear of 0 and pi);
5. the fold-of-cycles coefficient (mesh independence first);
6. a cusp of cycles on a fold-of-cycles curve (`TCuspCycles`:
   r' = r[-(r^2-1)^3 + al(r^2-1) + be], LPC curve 4 al^3 = 27 be^2, CPC at
   the origin, the coefficient changing sign);
7. strong resonances on a Neimark-Sacker curve.

## Baselines for M7

| File | Recipe (regen.bat) | Content |
|---|---|---|
| `ccyc_morris_lecar_lpc` | `curve morris_lecar --param Iapp --param2 gCa --type lpc --range 60:250 --intervals 20 --max-points 400 --settings morris_lecar_lpc.opts.json` (maxPoints 60 for the curve) | 60 points, Iapp 88.2926 -> 105.832, gCa 4.400 -> 3.569, direction +, no codim-2 points |
| `ccyc_rossler_pd` | `curve rossler --param c --param2 a --type pd --range 2:4 --seed trajectory --max-points 200` | 138 points, c 2.83245 -> 4.00894, a 0.2 -> 0.14703, direction +, no codim-2 points |

Both files start with a UTF-8 BOM and CRLF (`load_run` already copes).
Delphi's Morris-Lecar curve starts at Iapp = 88.29257, not at its cycle
branch's LPC (88.29325): Delphi hands over the last accepted orbit at its own
parameter (no square system exists at a fold to re-solve on). Ours will
start elsewhere, so compare as curves, as M6 did. Delphi's own independent
checks are worth repeating: a point of each curve (gCa = 4.257057725 ->
Iapp = 90.7812427; a = 0.1656675455 -> c = 3.4893811) against an M6 cycle
branch with the second parameter pinned there.

## Decisions to make at the start

All eight decided by the user in December 2026: each recommendation below
was accepted, decision 3 with the libroadrunner_nitro constraint noted
under it.

1. **Scope of normal forms.** LPC and PD coefficients: in (CPC and GPD need
   them; MatCont now pins their conventions). The NS coefficient and CH:
   Delphi deferred them because the only constructible test decouples the
   quadratic path; `torBPC`'s 2.674115e-3 removes that obstacle.
   Recommend: in, as the LAST numerical step, so the rest of M7 does not
   wait on it, and only if it matches MatCont; otherwise recorded as
   deferred again with the reason.
2. **Extended or minimally augmented systems.** Delphi carries the null
   vector as unknowns (system size about 2n nodes, 3n for NS) because a
   minimally augmented system's gradient of g needs a second-derivative
   contraction of the collocation operator. MatCont uses minimally extended
   systems (one bordered scalar G for LPC and PD, a 2 x 2 G for NS), whose
   gradient is that contraction against the adjoint, which carries the
   quadrature weights: exactly the trap behind Delphi's mesh-dependent
   coefficient. Recommend Delphi's extended systems: proven, tested, and the
   baselines and closed-form suites were made with them.
3. **The Jacobian.** Delphi finite-differences the whole extended Jacobian
   with a LEARNED Curtis-Powell-Reid colouring (24 residual pairs, with the
   three integral rows written down), after measuring 98% of a curve's time
   in dense FD assembly. Ours can do better: the x block IS the orbit
   Jacobian (analytic already), the v block uses the same collocation
   coefficients with f_x, and the only new term is the derivative of
   f_x(x) v in x, a node-local second derivative (B(v, e_k) from
   `derivatives`, or a difference of two Jacobians per node). Recommend
   analytic blocks plus that node-local term, checked against a full
   central-difference Jacobian in the tests (`check_def_jacobian`).
   **Decided** (December 2026), with the user's constraint that the crate is
   also used by `D:\Documents\Rust\libroadrunner_nitro`, whose
   `BifurcationProblem` (`src/rr/bif.rs`) supplies an EXACT Jacobian from
   libroadrunner's elasticities (no second derivatives). So everything goes
   through `BifurcationProblem::jacobian`: the x and v blocks call it at
   each node, and the new term, being symmetric (f_xx(v, e_k) =
   f_xx(e_k, v)), is per node ONE central difference of the Jacobian along
   v, (J(x + eps v) - J(x - eps v)) / (2 eps), two `jacobian` calls per
   node, accurate to eps^2 on an exact Jacobian. It goes behind a new
   optional trait method, e.g. `jacobian_directional_derivative(u, lambda,
   v, out)`, defaulting to that difference, so a model with a real
   second-derivative differentiator can override it. Every new trait method
   keeps a default: nitro vendors a copy of this crate (`crates/UPSTREAM`,
   taken at M3) and must keep compiling when it syncs. The normal-form
   coefficients can use the same Jacobian differences for B where that is
   more accurate than the residual stencil.
4. **Condensation.** Delphi's unknowns are blocked (all x, then all v), so
   condensation did not apply, and at 80 intervals its dense factorisation
   became the cost. Recommend interleaving per node (x_k, v_k [, w_k]) so
   our `CondensedLu` applies, which needs `BlockShape` generalised from 0-2
   trailing border columns to k (T, h or theta, lambda_p, lambda_q, and the
   arclength row's). Measure before and after, as in M6 step 5.
5. **Starting a curve.** A located LPC on our branch is a point x of the
   branch system, so it is already on the curve's x-part: seed the null
   vector there (SVD of the BVP Jacobian in (x, T); `SeedNullVector`) and
   let the extended system correct. Do not re-solve at a fold (Delphi's bug:
   singular by definition). PD: the antiperiodic operator's null vector. NS:
   theta from the multipliers FIRST, then the null vector of the operator
   with that rotation.
6. **Library API.** Recommend a `CycleCurveRun` (seed as `CycleRun`: Hopf or
   trajectory; the first bifurcation of the requested kind on the cycle
   branch; the curve both ways, each with a fresh system), returning owned
   branches whose points carry period, u_min/u_max, both parameters, and
   for NS theta. The harness's `curve` gains `--type lpc|pd|ns` with
   `--seed`, `--intervals`, `--coll-points` (Delphi's syntax).
7. **Which codim-2 points.** Delphi's slots: on an LPC curve LPPD, LPNS,
   CPC; on a PD curve LPPD, PDNS, GPD; on an NS curve R1-R4, LPNS, PDNS,
   NSNS. MatCont also reports R2 on a PD curve, with two printed points on
   `adaptx` (where a second multiplier joins the critical one at -1).
   Recommend Delphi's set plus R2 on a PD curve, since it has a target.
   R2's (a, b): no, unless cheap.
8. **Recording coefficients on the one-parameter branch.** MatCont prints
   the LPC, PD and NS coefficients at points located on a CYCLE BRANCH, and
   that is where its reference values are. Recommend computing them there
   too (in the `normal_form` of LPC/PD/NS points, as M3 did for equilibria),
   which needs the coefficient machinery callable from `PeriodicOrbitCurve`.

## Suggested order

0. `torBPC` on an M6 cycle branch against MatCont (Hopf, LPC, NS, PD with
   periods); the adaptive control and fast Morris-Lecar coefficients stay
   for step 5. Tests our NS detection on a real model for the first time.
1. The shared extended-system layout, its Jacobian (decision 3) and the LPC
   system; suites 1 and 2 (Bautin closed form, residual order, the curve).
2. The PD system; suite 3 (Rossler, against Floquet); the `adaptx` PD curve
   in (alpha, beta) against MatCont's closed loop.
3. The NS system; suite 4 (`TNSExact`); `torBPC`'s NS curve in
   (nu, epsilon) to MatCont's E0 (nu, period, kappa).
4. Codim-2 test functions on the three curves (decision 7); suite 7; R2 on
   `adaptx`'s PD curve; the fast Morris-Lecar LPC curve ending at M4's
   Bautin point.
5. LPC and PD coefficients (mesh independence FIRST); suites 5 and 6;
   against MatCont (fast Morris-Lecar, `torBPC`, `adaptx`), Rossler's sign;
   on the one-parameter branch too (decision 8).
6. Condensation for the extended systems (decision 4), measured.
7. `CycleCurveRun`, `curve --type lpc|pd|ns`, the 2 `ccyc_*` baselines and
   the pinned-parameter cross-checks.
8. If decided: the NS coefficient and CH against `torBPC`.
9. README, the plan's table, CLAUDE.md.

## Risks and pitfalls already known

1. **Coefficients on a collocation system: mesh independence first.** The
   fold-of-cycles coefficient first came out proportional to NInt^2 (the
   left null vector indexes residual rows and carries quadrature weights;
   normalise against v at the COLLOCATION POINTS). Right sign, clean
   convergence, wrong.
2. **Conventions.** MatCont's b, c, d have their own normalisations (its
   PD c divides by T in places; its v is normalised by a weighted sum).
   Delphi's magnitudes were never pinned. Match MatCont's convention
   explicitly and say so; agreement of sign alone is not the check.
   MatCont's own printings differ by up to 1.6e-4 (torBPC's LPC
   coefficient): set tolerances from that.
3. **An identically zero test function hangs the engine**: remove the
   CRITICAL multiplier (or pair) along with the trivial one on a curve.
4. **A Neimark-Sacker sign error hides at theta = pi** (sin theta = 0): test
   at an angle clear of 0 and pi.
5. **A period doubling has no closed form**: check PD curves against
   `floquet_multipliers` (a different construction).
6. **The phase reference must not move inside test functions** (they run at
   bisection trials too); the null vector's phase reference likewise.
7. **h is not decoration**: the Bautin form has h = 0, so a test there
   cannot tell if h is wired in. Use a case where the period changes along
   the fold (Delphi's tests do; keep that check).
8. **A curve's second parameter is unbounded** (M4 follow-up) and curves
   can close (`adaptx`'s PD curve is a loop): set point limits, and consider
   doing the M4 follow-ups (second-parameter range, closed-curve detection)
   here, where they now matter.
9. **Cost.** Delphi took 13.7 s for Morris-Lecar's LPC curve at 20
   intervals after colouring (106.7 s before). Measure ours, and time wasm
   at last (an M6 follow-up).
10. **torBPC's unperturbed system has a branch point of cycles** (manual
   8.5.4): that is why MatCont adds epsilon. Use the perturbed system.

## Progress

One entry per step, written when the step ends: what was done, what it was
checked against (with the numbers), and what was left open. The detail of
each finding is in `CLAUDE.md` ("Numerical facts") and the step's commit.

**Step 0** (commit ca85549). MatCont's electronic circuit `torBPC` (manual
8.5.4) on an M6 cycle branch, in `tests/matcont_cycles.rs`. The Hopf point
to the printed six decimals (nu = -0.589286), l1 to 1e-5; on the cycle
branch LPC, NS and PD in that order at nu = -0.5844928, -0.5957506,
-0.6146817 (ours within 5e-9 of each), periods 8.411855, 8.861103,
9.256846 to 1e-6. The first Neimark-Sacker on a real model: requiring four
multipliers on the circle instead of two passed every earlier test. Open:
past MatCont's 50 points our branch runs on to nu ~ -0.76 with poorly
resolved orbits and further PD/LPC pairs nothing checks.

**Step 1** (commit 632c451). `src/cycle_codim2.rs`: `CycleCurveSystem`,
the fold of cycles as an extended system (x and v interleaved per node, so
condensation applies with 4 border columns); an analytic block Jacobian
through `BifurcationProblem::jacobian`, with two new defaulted trait methods
(`jacobian_directional_derivative`, `jacobian_parameter_derivative`) for
libroadrunner_nitro's exact Jacobian; `start_fold_cycle_curve` from a
located fold, no re-solve. Located cycle bifurcations now carry their
`mesh`. Checked against the Bautin closed form AND a twisted variant with
h = dT/dr nonzero (Delphi's has h = 0, so cannot see h): residual order 4,
the curve to m1 = -m2^2/4 at 1e-8, amplitude 1e-7, period 1e-6, both
directions from a located fold. 19 mutations, all caught (the mesh and
phase-reference survivors needed a non-uniform-mesh start and a reference
check). Open: the curve does not adapt its mesh (nor did Delphi's).

**Step 2** (commit fd9334e). The period-doubling curve: no h, v(1) =
-v(0), no phase row for v; `start_cycle_curve(kind, ...)` seeds the
antiperiodic null vector. Rossler's PD from a trajectory followed in
(c, a): at the far end an independently computed multiplier is at -1 to
1e-8. MatCont's adaptive control PD loop: its two printed 1:2 resonances
are points on the curve at alpha = 0 (pinned by Newton on the extended
system plus alpha = 0): beta 1.6987107 and 0.67827831, periods 4.8418351
and 9.0583182, against 1.698711, 0.6782783, 4.841835, 9.058318. Deviation:
the start is not re-solved (orbit block 9.6e-9 against Delphi's 5e-13).

**Step 3** (commit 8a35c4e). The Neimark-Sacker curve: 3n per node,
theta an unknown, v(1) = exp(i theta) v(0), a row pinning the complex null
vector's phase against a reference that follows the curve; the seed takes
theta from the multipliers first. Delphi's `TNSExact` to a = 0 at 1e-12
and theta = 2 pi W at 1e-9 (at theta = 0.6 pi; a reversed rotation fails
the residual). MatCont's `torBPC` NS curve to its point E0, compared at
MatCont's own epsilon = -6e-6 (the curve is steep there: kappa moves 2.2e-3
between -6e-6 and 0): nu -0.5916122804, period 8.7935725, kappa 0.8224046
against -0.591612, 8.793572, 0.822406. The first NS curve on a model in
this library or Delphi. Starts are checked block by block (the orbit's own
phase row is 8.4e-7 there). All 8 NS mutations caught after a test that the
null vector's reference follows the curve; 9 step 1-2 mutations re-run on
the rewritten code, all caught.

**Step 4** (this commit). Codimension-2 points on the three curves:
LPPD, LPNS on a fold-of-cycles curve; LPPD, PDNS and MatCont's R2 on a
period-doubling curve; R1-R4, LPNS, PDNS, NSNS on a Neimark-Sacker curve,
each collision confirmed from the spectrum. Delphi's strong resonances at
their exact W; built positive cases for collisions Delphi never tested
(LPNS at W = 0.4 and NSNS at W = 0.2 on `TNSExact` plus decoupled blocks,
LPNS at m2 = 1.5 on the Bautin fold, a real pair declined); the adaptive
control loop reports R2 at both of MatCont's points (alpha = 0 to 1e-7).
Open: LPPD and PDNS have no positive case (a constant block reaches -1
only doubly); three guards unreached (listed in CLAUDE.md); a 7-state test
problem costs about 0.2 s a point, for step 6 to look at.

**Step 5** (this commit). The normal-form coefficients of the fold of
cycles and the period doubling, with CPC and GPD on the curves and the
coefficients recorded on cycle-branch points (decision 8). Mesh
independence first: the fold coefficient to 2e-7 (30 against 60
intervals), the period-doubling one to 1e-8 (10, 20, 40). Conventions
pinned (decision 1, risk 2) from Kuznetsov's published normalisations
(his lecture slides, LC2.pdf, pp. 9-16):
- fold of cycles, b = -a/h: MatCont's printed -0.2334578 (fast
  Morris-Lecar) and 0.1788080 (circuit) to all digits; Delphi's closed
  form for a (sqrt(2) T m2^(3/2), with its exponent) on the Bautin form;
- period doubling, c = c_ours / T^2: checked against the doubled orbit it
  predicts, measured/predicted amplitude 0.99861, 0.99965, 0.99991 at
  eps = 0.04, 0.02, 0.01 (adaptive control, error falling like eps^2) and
  to 2e-4 on the cubic circuit. MatCont's printed PD coefficients do NOT
  agree with this by any one factor (7.2 and 1342): unresolved, recorded,
  not used.
A pole guard declines a coefficient sign change where the adjoint loses its
overlap with the null vector: both of the adaptive control loop's R2 points
(overlaps 7.8e-7, 7.4e-6). Delphi's cusp of cycles at be = 0 on the unit
orbit. Rossler's first PD classified supercritical (the cycle baseline
test now checks that; Delphi's baseline said "unknown"). 11 mutations, all
caught (the C-term factor only by the cubic circuit). Open: the NS
coefficient (step 8); the CPC function's cost (an SVD per evaluation: one
test went from 11 s to 26 s), for step 6.

**Step 6** (this commit). Performance, measured before anything changed
(a counting `DefiningSystem` wrapper, timings of each linear-algebra piece;
probes removed afterwards). Assembly was cheap; the cost was the
coefficients' SVD and the solves.
- Left null vectors for the coefficients by one dense LU of a bordered
  matrix and a transposed solve instead of an SVD: 124 ms to 6.7 ms at 486
  unknowns; the CPC-detecting test 26 s to 8 s; `matcont_cycles` 21 s to
  13 s. All coefficient tests unchanged (MatCont's b to 1e-5, the doubled
  orbit, the pole guard).
- Column slices in `Matrix::mul_vec`, `mul_transpose_vec` and Newton's row
  scaling: 3.0 to 0.72 ms at 865 unknowns, bit-identical (no baseline
  moved).
- Condensation on the extended systems measured: 1.2x at 20 intervals and
  1.6x at 40 on the fast Morris-Lecar fold curve (12.5 against 15.4, 42.3
  against 66.4 ms/point), the same curve either way (decision 4).
- **wasm timed** (the M6 follow-up): release, `wasm32-wasip1` under Node's
  WASI, the fast Morris-Lecar: 60-point cycle branch 0.31 s (native
  0.45-0.5 s), 30-point fold-of-cycles curve with detection 0.58-0.64 s
  (native 0.49-0.52 s), identical results to ten digits. Not a problem.
4 mutations: 3 caught (one only by the full suite, through M4's fold-curve
test); the survivor replaces the bordered matrix's border column with e_0,
which also works whenever J is singular (q is there so the bordered matrix
is nonsingular wherever the coefficient is defined). Open: reusing the
corrector's factorisation for the tangent (would move every branch's
points slightly, baselines included); a 21-unknowns-per-node curve still
costs about 100 ms a point, dominated by the condensed factorisation.

**Step 7** (this commit). `CycleCurveRun` in `run.rs` (a `CycleRun`, the
first LPC, PD or NS on its branch, the curve both ways on fresh systems)
and the harness's `curve --type lpc|pd|ns` with the `cycles` seeding
options (decision 6): `--max-points` bounds the cycle branch, the settings
file and the model's block the curve, the Hopf search the model's own limit
or the default. The two Delphi baselines, compared as curves with Delphi's
first point skipped (its starting orbit; with it the check read 8.4e-3):
Morris-Lecar's fold-of-cycles curve, 59 points within 4.7e-5 of ours;
Rossler's period-doubling curve, 136 points within 2e-10 and 138 points to
the bound as in Delphi; no codim-2 points in either. Delphi's independent
cross-check redone with ours (the curve against a cycle branch with the
second parameter pinned): Morris-Lecar 90.7812293 / 90.7812423 (Delphi
90.7812426), Rossler 3.48938105 / 3.48938092 (Delphi 3.4893805), the curve
interpolated quadratically (a chord was 7e-4 out on Morris-Lecar's steep
curve, which first looked like a curve error). A closed-form CI test of the
whole route on the Bautin form (subcritical Hopf, the fold at m1 = -1/4,
the curve m1 = -m2^2/4), and the "no PD on this branch" message. 4
mutations, all caught; "the curve kind ignored" only by the Delphi
baseline, so not in CI. Open: a Neimark-Sacker curve has no Delphi baseline
(Delphi never ran one); MatCont's circuit covers it (step 3).

**Step 8** (this commit). The Neimark-Sacker coefficient d and the
Chenciner point CH (decision 1), which Delphi had deferred for want of a
check. Kuznetsov's formulas (LC2.pdf pp. 17-21) mapped onto our
collocation with no new operators: the curve's Floquet-form null vector,
the left null vector of the rotated operator (bordered LU), h11 and a from
the orbit Jacobian, h20 from the 2-theta-rotated operator. Checked against a
closed form built for the purpose, exercising every path: a unit circle
with radial forcing p|z|^2 + p2 Re z^2, phase speed 1 + e|z|^2, and
z' = (a + iW)z - kappa|z|^2 z + q(r^2 - 1)z + s(r^2 - 1) conj z, whose
centre-manifold reduction gives d = [-kappa + qp + s p2/(2(1 + iW))]/pi
exactly; ours to 1e-8 in seven combinations (including complex d, and e
for a nonzero a). MatCont's printed 2.674115e-3 for the circuit is 83 times
smaller than ours (0.2224755), same sign: like its PD values, it matches no
convention; recorded, used as a regression value only. A d that vanishes
because every term does (Delphi's `TNSExact`) is refused as degenerate: its
round-off signs otherwise reported CH all along the curve. CH is a new kind
(`Chenciner`, "CH"), located at W = 0.35 to 1e-6 on a variant where it is
exact; not reported at a 1:2 resonance. NS points on a cycle branch record
d and the classification. 12 mutations: 11 caught (a's own sign only by the
circuit's regression value); the CH guard at strong resonances is
unreached. Open: R2's normal form (a, b) on a PD curve, not computed.

**Step 9** (this commit). M7 closed: the README (what it can do, how well it
agrees, the command line, layout, status), the plan's milestone table in
websim (M7 done, M8 next; `Tests.CycleCodim2` and the `ccyc_*` baselines in
the validation tables), and CLAUDE.md (M7 done, the next session's M8, the
M7 follow-ups). No code changed.
