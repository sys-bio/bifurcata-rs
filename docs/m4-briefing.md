# M4 briefing - start here

Written in December 2026, before any M4 code, so that a session can do M4
without the conversation that produced this. Read this, then `CLAUDE.md`
(especially "Direction" and "Numerical facts"), then the plan's section 8
(`D:\Documents\rust\GUITest\docs\bifurcation-rust-plan.md`).

## Goal

**M4: codimension-2 continuation of equilibria.** Fold (LP) and Hopf (H)
curves in two parameters; detection and location of the codim-2 points on
them (cusp CP, Bogdanov-Takens BT, zero-Hopf ZH, Bautin GH, Hopf-Hopf HH);
switching between the fold and Hopf curves at ZH and BT; a `curve` command
in the harness. Specification section 6.6 (Stage 3).

The crate is a reusable library (web and desktop; a separate project wraps
it in a C API), so the new results must be **owned plain data** reachable
without callbacks: a codim-2 run returns `Branch`es and `BifurcationInfo`s
like an equilibrium run, with both active parameters in each point's
`lambda`.

Exit criteria (plan section 8):

- `Tests.Codim2` ported, passing, mutation-tested.
- Baselines `bistable_fold`, `lorenz84_hopf` (and `lorenz84_hopf_switch`)
  agree: kinds, counts, locations to 6 s.f., sampled points to 1e-6.
- MatCont manual section 8.1.5 values (see decision 4: not yet in hand).
- CP/BT/ZH normal forms (see decision 1: Delphi does not compute them).

## Read first (all read-only)

Delphi project: `D:\Documents\Embarcadero\Studio\Projects\Bifurcation_Delphi`

| What | Where |
|---|---|
| Spec: codim-2 | `BifurcationSpec.md` section 6.6 (lines ~689-736) |
| Spec: directional derivatives | section 3.3 (~222-284) |
| Fold functional g, fold curve, Hopf functional h, Hopf curve, switching | `src\Bifurcata.Codim2.pas` (2,345 lines; interface comments 1-520 are the design) |
| Tests | `tests\Bifurcata.Tests.Codim2.pas` (2,153 lines) |
| Harness `curve` (seeding, `--switch`) | `harness\bifurcata.dpr` lines ~822-1260 (`FindSeedPoint`, `CurveCommand`) |
| Baseline recipe | `baselines\regen.bat` lines 22-24 and the `:curve` label (~64) |
| Lessons | Delphi `CLAUDE.md`: "Testing discipline" (~530; the codim-2 Jacobian test passed broken code until mutated), the comparator note on definitionally-zero coefficients (~661) |

Ignore `Bifurcata.CycleCodim2.pas` (LPC/PD/NS curves of periodic orbits):
that is Stage 4+, not M4.

## What Delphi actually does

**Fold curve** (`TFoldCurveSystem`). Unknowns x = (u, lambda_p, lambda_q),
N = n+2. Residual (F, g) where g comes from the bordered solve

    [ A  w ] [ phi ]   [ 0 ]
    [ v' 0 ] [  g  ] = [ 1 ],   A = F_u

and psi from the transposed one. Gradients:

- g_u, closed form: `(g_u)_j = -<psi, B(e_j, phi)>` (n B-form evaluations;
  B from `derivatives.rs`).
- g_lambda: `-psi' (dA/dlambda_m) phi`, with dA/dlambda_m by **central
  differences of the problem's Jacobian** (relative step 1e-6).
- FD versions of both (`GradientUByFD`, `GradientLambdaByFD`), public, used
  only by tests as the independent check.
- Borders v, w are **state**: re-bordered on (phi, psi) at each accepted
  point (`Decode` calls `ReborderFromLast` when `AutoRebord`), never inside a
  corrector. Tests turn `AutoRebord` off to make g one function.

Test functions on the fold curve (3):

| Slot | Function | Confirmation in `ProcessSingularity` |
|---|---|---|
| CP | a = 1/2 <psi^, B(phi^,phi^)> / <psi^,phi^> (unit vectors) | \|a\| <= 1e-3, else it is a's POLE at a BT: decline |
| BT | <psi^, phi^> | second-smallest \|eigenvalue\| <= sqrt(eigTol) |
| ZH | normalised bialternate determinant of F_u | double zero -> decline (BT reports it); Hopf spectrum -> ZH with omega; real pair summing to 0 -> neutral saddle |

All three first require the smallest \|eigenvalue\| <= sqrt(eigTol).

**Hopf curve** (`THopfCurveSystem`). **Not** the spec's (u, l1, l2, kappa)
formulation: the bordered functional h on the bialternate product
M = 2A (.) I (m = n(n-1)/2), so N = n+2 again and omega comes from the
spectrum. The curve carries Hopf points and neutral saddles together.
h_x = -psi' (dM/dx_j) phi, and M is linear in A, so dM/dx_j = 2 (dA/dx_j) (.) I
with dA/dx_j by central differences of the Jacobian (all n+2 components).
`SeedFromNullSpace` takes borders from the SVD null space of M (needed at
codim-2 points where the bootstrap solve is ill-conditioned).

Test functions on the Hopf curve (4):

| Slot | Function | Confirmation |
|---|---|---|
| GH | l1 (from `NormalFormCalculator`) | Hopf spectrum; smallest \|eig\| > sqrt(eigTol) (l1 has a POLE at ZH); \|l1\| <= `BAUTIN_L1_TOL` = 1.0. Reports l1, omega |
| BT | product of the critical pair (pair whose sum is nearest 0): +omega^2 on Hopf part, -mu^2 on neutral-saddle part | smallest \|eig\| <= sqrt(eigTol) |
| ZH | normalised det F_u | Hopf spectrum still present and pair product not ~0 |
| HH | real part of the complex eigenvalue (outside the critical pair) nearest the axis | count >= 2 pairs on the axis; deliberately weak, detected only |

`Decode` counts unstable dimension **with a tolerance** sqrt(eigTol) on both
curves: the critical eigenvalues sit on the axis by construction.

**Switching** (`StartFoldCurveAt`, `StartHopfCurveAt`, `CanSwitchAt`): at ZH
and BT both g = 0 and h = 0 hold exactly, so the located point already lies
on the other curve; switching = re-border the other functional and start,
after **checking the point against the target residual**. No normal-form
predictor. (Homoclinic from BT and NS from ZH are periodic-orbit objects:
not M4.)

**Harness** `curve <model> --param p --param2 q --type fold|hopf --range a:b
[--switch] --detect`: `FindSeedPoint` runs an ordinary equilibrium
continuation in p (both directions) and takes the first bifurcation of the
wanted kind; the curve is then continued both ways. `--switch` starts the
other curve at each switchable point on the PRIMARY branches only (no
recursion), as child branches in the same file. Output: the `bifurcata/1`
schema with two `activeParameters`.

**Normal-form values reported**: CP `a` (~0 by definition), BT
`innerProduct` or `pairProduct`, ZH `omega`, GH `l1` and `omega`, HH
`secondPairRealPart`, `omega`. These are diagnostics, not normal-form
coefficients.

## Tests to port (about 135 checks, 9 suites)

| Suite | Checks |
|---|---|
| the bordered functional on a known case (cusp NF, g = 3u^2 - l2 by hand) | 9 |
| gradients against finite differences of g (`TCoupled2`) | 5 |
| a real model and a documented degenerate one (Brusselator) | 11 |
| borders orthogonal to the null vector | 2 |
| continuing a fold curve | 18 |
| cusp, BT and ZH detection | 18 |
| the bialternate functional | 10 |
| continuing a Hopf curve | 33 |
| Bautin, BT and Hopf-Hopf on a Hopf curve | 17 |
| switching to the other curve | 12 |

Test problems defined in the test unit (port into `tests/codim2.rs` or
`test_problems.rs`): `TCuspNF` (u' = l1 + l2 u - u^3), `TCoupled2`
(non-diagonal, non-symmetric second derivatives: catches a transposed
index), `TCuspPlusSlave` (cusp with a second variable: n = 1 is vacuous),
`TBogdanovTakensNF`, `TZeroHopfModel`, `TBrusselator3` (third, slaved
variable), `TBautinNF`, `TTwoOscillators` (HH).

## Decisions to make at the start

1. **CP/BT/ZH normal forms: port Delphi, or go further?** The plan says
   "CP/BT/ZH normal forms"; Delphi computes none (see above). The user wants
   new numerical functionality in the library. **Recommend:** port Delphi
   first (baselines need its outputs), then add real coefficients as a
   second step, each against a normal-form test problem with a known answer:
   - CP: the cubic coefficient c = 1/6 <p, C(q,q,q) + 3 B(q,h2)>, h2 the
     solution of A h2 = -(B(q,q) - <p,B(q,q)> q) on the complement of q
     (Kuznetsov 8.7; MatCont's `c`). Needs a bordered solve, no new
     derivatives.
   - BT: (a, b) from the generalised eigenvectors q0, q1 and p0, p1 (A q0 = 0,
     A q1 = q0, and the transposed pair), a = 1/2 <p1, B(q0,q0)>,
     b = <p0, B(q0,q0)> + <p1, B(q0,q1)> (Kuznetsov 8.4 / MatCont; check the
     normalisation against the source before coding). Sign of a*b decides
     the picture.
   - ZH: MatCont's (B, C, D, E) or Kuznetsov's (s, theta) via complex B and C
     forms (`derivatives.rs` has complex polarisation). The most involved;
     last.
   Report them in `normalForm` under new keys; keep the Delphi keys so
   baselines still compare. Ask the user before the second step if the
   effort looks large.
2. **Borders are mutable state; trait methods take `&self`.** The engine
   owns its system by value (`ContinuationEngine<S>`), so **recommend** a
   trait method `fn point_accepted(&mut self, x: &[f64]) {}` (default no-op),
   called by the engine after each accepted point and never during
   correction or bisection, instead of `RefCell` inside `decode`. Check that
   bisection trials and `refine_and_locate` do not call it.
   **Done (step 2) as `point_accepted(&self, x)`**: evaluating g mutates the
   functional even from `residual(&self)`, so the curve needs a `RefCell`
   anyway, and `&self` lets the hook forward through `&T`. Called from
   `record_point`, after decode, before detection.
3. **Hopf curve formulation**: follow Delphi (bialternate, n+2), not the
   spec's kappa form. Deviation from the spec, documented in Delphi.
4. **MatCont section 8.1.5 values**: Delphi has no codim-2 MatCont checks;
   the manual's printed values (catalytic oscillator `ant_MatCont_Manual_815`,
   fold and Hopf curves in two parameters, with their BT/CP/ZH/GH points)
   must be transcribed from the manual itself. **Do not guess them**: ask the
   user for the manual or a page, or fetch it, and record the source.
5. **Library API**: a `run_curve` in `run.rs` (seed, primary curve both
   ways, optional switching) returning owned branches, used by the harness;
   seeding from an already-located `BifurcationInfo` public too, so a front
   end can start a curve from a point the user picked.

## Baselines for M4

Read in place from `baselines\`:

- `bistable_fold.json`: `curve bistable --param kdeg --param2 v0 --type fold
  --range 0.3:1.6`. Two branches (26 and 19 points), one **Cusp at
  (kdeg, v0) = (1.29903810529, 0.12499999989)** - looks like (3 sqrt 3 / 4,
  1/8): check for a closed form in the model and test it.
- `lorenz84_hopf.json`: `curve lorenz84 --param F --param2 G --type hopf
  --range 1:2.2`. Two branches (93, 200 points), **two ZH at F =
  1.68405172, G = +/-1.68296855, omega = 4.52577627**.
- `lorenz84_hopf_switch.json`: the same with `--switch`; six branches (the
  fold curves through each ZH, both directions).
- Model files: websim `crates\model\models\bistable.ant`, `lorenz84.ant`
  (Delphi used `GUIApp\Win64\Debug\models\`; check they are the same text).

The comparator already has `coefficient_zero_tolerance` (1e-6) for the
cusp's definitionally-zero `a`.

## Suggested order

1. `BorderedFunctional` (g, phi, psi, dual g, both gradients, FD versions,
   reborder) + its suites (known case, FD gradients, Brusselator, bad
   borders). Mutate: transpose the B index, drop the minus sign, swap phi
   and psi.
2. The trait hook (decision 2), `FoldCurveSystem` without test functions;
   "continuing a fold curve" suite (cusp NF: every point must satisfy
   u = +/- sqrt(l2/3), l1 = -/+ 2 (l2/3)^(3/2), a closed form).
3. Fold-curve test functions and confirmation; detection suite.
4. `BialternateFunctional` and `HopfCurveSystem`; their suites.
5. Hopf-curve test functions; GH/BT/HH suite.
6. Switching; its suite.
7. `run_curve`, the harness `curve` command, baseline tests for the three
   files.
8. MatCont 8.1.5 (decision 4).
9. Real CP/BT/ZH coefficients (decision 1).
10. Update the plan's section 8 table, `CLAUDE.md` and README.

## Pitfalls already known

- **Poles that look like zeros**: a has a pole at BT; l1 has a pole at ZH.
  Each sign change must be confirmed by magnitude and spectrum, or a
  "cusp" or "Bautin" is reported beside every BT or ZH (Lorenz-84 reported a
  Bautin with l1 = 691 before the guard).
- **Vacuous checks** (Delphi CLAUDE.md): the Brusselator's g is identically
  1, so its gradient is 0 and agreement with FD proves nothing; its Jacobian
  is symmetric, so swapping phi and psi changes nothing; at n = 2 the
  bialternate product is 1x1. Use `TCoupled2`, `TCuspPlusSlave`,
  `TBrusselator3`.
- **The codim-2 Jacobian test passed broken code** in Delphi until mutated.
  Mutate every gradient.
- **Re-bordering changes g.** Never compare g values across points as one
  function; never re-border inside a corrector or a bisection.
- **dA/dlambda by FD of the Jacobian**: if the Antimony adapter's Jacobian
  is itself finite-differenced (check `Model::reduced_jacobian`), this is a
  difference of differences; watch the accuracy on the baselines.
- **Bialternate cost** is O(m^3), m = n(n-1)/2: fine at n <= 30 (Delphi
  measured ~26 ms per build and factorisation at n = 30), but no threads in
  the browser, so do not add per-point work casually.
- `CurvePoint.lambda` carries every parameter; read the active ones by
  index.
- The unstable dimension on a codim-2 curve uses a tolerance (see above).
