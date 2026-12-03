# bifurcata-rs

A pure-Rust rewrite of the Delphi bifurcation library **Bifurcata**, crate
name `bifurcata`. https://github.com/sys-bio/bifurcata-rs

## Direction (December 2026)

The focus is the crate as a **reusable library** for desktop and web front
ends alike. websim's Bifurcation view was a **prototype** (it showed the
library running in a browser) and is no longer a priority: do not spend
effort on it. Keep the API free of any one front end's needs; numerical
functionality comes first.
A **separate project** wraps this crate in a C API; that wrapper lives there,
not here. Keep public results as owned plain data (no borrowed lifetimes,
no callback-only access) so they cross that boundary easily.

**`D:\Documents\Rust\libroadrunner_nitro` uses this crate too**, as a
vendored copy (`crates/bifurcata`, see its `crates/UPSTREAM`; taken at M3,
synced by hand). Its `BifurcationProblem` (`src/rr/bif.rs`) supplies an
EXACT Jacobian from libroadrunner's elasticities, and no second
derivatives. So: route derivative needs through `BifurcationProblem::
jacobian` where possible (a difference of exact Jacobians beats a second
difference of residuals), and give every new trait method a default, so a
sync never breaks its implementation.

## Sources of truth

- **The plan and its progress**: `docs/bifurcation-rust-plan.md` in websim
  (`D:\Documents\rust\GUITest`, https://github.com/sys-bio/websim). Its
  milestone table (§8) is the status record; update it when a milestone ends.
- **The specification**: `BifurcationSpec.md` in the Delphi project at
  `D:\Documents\Embarcadero\Studio\Projects\Bifurcation_Delphi`. It is the
  authority on what the library does. Follow its intent, not its Delphi shapes.
- **The Delphi `CLAUDE.md`** in the same folder: numerical lessons and
  conventions to carry over deliberately. Read the relevant part before
  writing each module.
- **The Delphi source** (`src\`) and **tests** (`tests\`): read for detail and
  expected values; port tests check by check.
- **The Delphi project is read-only.** Never modify it.

## Layout

- `src/types.rs` — status codes, bifurcation kinds, curve points, branches.
  The `as_str` names are the `bifurcata/1` wire format: do not change them.
- `src/complex.rs` — complex numbers; division by Smith's algorithm.
- `src/matrix.rs` — dense matrix wrapping `faer::Mat` (column-major).
- `src/linalg.rs` — our own LU (completes on singular matrices; signed log
  determinant; transposed solve; Hager condition estimate), eigenvalues and
  left/right eigenvectors via faer, SVD and null vectors.
- `src/bordered.rs` — the bordered solver (`DirectBordered`).
- `src/problem.rs` — the `BifurcationProblem` trait and finite-difference helpers.
- `src/test_problems.rs` — hand-written problems with known answers.
- `src/newton.rs` — the one Newton (§2.1): Armijo line search, relative
  Levenberg–Marquardt fallback, both scalings (`typical_f_from_residual`,
  Delphi's; `scale_from_jacobian`, websim's); `EquilibriumSystem` (fixed λ).
- `src/continuation.rs` — `ContinuationOptions`, the `DefiningSystem` trait,
  `PalcSystem`, and `ContinuationEngine` (an iterator: `step()`), with both
  correctors, refinement and bisection, and the point/attempt/declined callbacks.
- `src/equilibrium.rs` — `EquilibriumCurve`: the equilibrium defining system,
  spectrum per point, ψ_LP / ψ_BP / ψ_H and their classification.
- `src/bialternate.rs` — `2A ⊙ I`, the normalised Hopf test function, Hopf vs
  neutral-saddle spectra.
- `src/derivatives.rs` — `FdDirectional`: the five-point stencil for D2/D3 of
  F along a direction, the forms B and C by polarisation (real and complex),
  and `find_hidden_conservation`.
- `src/normal_forms.rs` — `NormalFormCalculator`: the fold coefficient `a` and
  the first Lyapunov coefficient `l1` (and `l1_matcont()` = l1·ω); since M4
  the cusp coefficient `c` and the Bogdanov-Takens `(a, b)` (Kuznetsov 8.7,
  MatCont's conventions; the BT Jordan chain from bordered solves, not
  eigenvectors), recorded on located CP and BT points.
- `src/branch_switch.rs` — `BranchSwitcher`: the algebraic branching equation
  and the checked first step onto the other branch.
- `src/codim2.rs` — codimension-2 (M4): `BorderedFunctional` (the fold's g)
  and `BialternateFunctional` (the Hopf curve's h on 2A (.) I), each with
  closed-form and finite-difference gradients; `FoldCurveSystem` (CP, BT, ZH)
  and `HopfCurveSystem` (GH, BT, ZH, HH), sharing a private `CurveFrame`;
  `start_fold_curve_at` / `start_hopf_curve_at` / `can_switch_at`. The
  curves re-border through the `DefiningSystem::point_accepted` hook.
- `src/collocation.rs` — periodic orbits (M6): `GaussRule`, `LagrangeBasis`,
  `PeriodicOrbitSystem` (orthogonal collocation at fixed parameters, integral
  phase condition, mesh adaptation), `PeriodicOrbitCurve` (the cycle branch:
  Floquet multipliers, LPC/PD/NS/BPC), `start_cycle_branch_at_hopf` (AUTO's
  start) and `start_cycle_at_hopf` (Delphi's corrected circle),
  `seed_cycle_from_trajectory`.
- `src/condensation.rs` — `BlockShape`, `CondensedLu`, `Factorization`:
  condensation of parameters for block-structured Jacobians.
- `src/cycle_codim2.rs` — bifurcations of cycles in two parameters (M7):
  `CycleCurveSystem` (the extended system, x and v interleaved per node so
  condensation applies), `start_cycle_curve` from a bifurcation located on
  a cycle branch: the fold of cycles, the period doubling and the
  Neimark-Sacker (complex null vector, theta an unknown); their
  codimension-2 points (LPPD, LPNS, PDNS, NSNS, R1-R4, R2 on a PD curve,
  CPC, GPD); the LPC and PD normal-form coefficients (`fold_cycle_normal_form`
  b, `period_doubling_normal_form` c, Kuznetsov's conventions).
- `src/diagram.rs` — the automatic bifurcation diagram (M8): `Diagram`
  (a queue of tasks, breadth first; `step()` one continuation step at a
  time, `current_branch()` for drawing as it grows), `DiagramOptions` (count
  budgets only: the library reads no clock), duplicate detection on the
  branch points switched at. Engines own their systems as
  `Rc<dyn DefiningSystem>`. `interrupt()` stops it keeping the branch
  being traced (a time limit is the caller's). With `follow_cycles`, the
  cycle branch from every Hopf point, a leaf, on its own budgets
  (`cycle_branch_ids()` says which branches are cycles).
- `src/serialise.rs` — `bifurcata/1` JSON (write, load), settings files, CSV,
  the comparator.
- `src/run.rs` — an equilibrium run as the harness does it (both directions,
  exit codes; `run_switching` adds the children of each branch point, one
  level deep); `CurveRun` a codim-2 run (seed from the equilibrium branch in
  the first parameter, the curve both ways, `switch` for the other kind at
  ZH/BT); `CycleRun` a cycle branch (from the first Hopf point on the
  equilibrium branch, or from a trajectory both ways); `CycleCurveRun` a
  bifurcation of cycles in two parameters (a `CycleRun`, the first LPC, PD
  or NS on it, the curve both ways); `DiagramRun` an automatic diagram as
  a `RunResult` (`run`, `run_until` with the caller's stop, or `start` and
  `finish` around the caller's own stepping);
  `src/models.rs` — the built-in models;
  `src/bin/bifurcata.rs` — the console harness (`run [--switch]`,
  `curve --param2 Q --type fold|hopf [--switch]`, `cycles [--seed
  hopf|trajectory[:x,..]] [--intervals n] [--coll-points m]`,
  `curve --param2 Q --type lpc|pd|ns` with the `cycles` options, `diagram
  [--depth n] [--max-branches n|none] [--max-total-points n|none]
  [--max-seconds s] [--dup-tol x] [--cycles]`, `compare`, `models`),
  which also refuses a model with a hidden conservation law.
- `src/runspec.rs` — `RunSpec`, the `[bifurcation]` block a model carries in a
  comment (parameter, range, ds, dsMax, maxSteps, plot); the harness and
  websim's Bifurcation view both apply it.
- `src/antimony.rs` (feature `antimony`) — `AntimonyProblem` over websim's
  model crate (git dependency): reduced state, conserved totals as `_CSUM0…`.
- `examples/` — one runnable program per part of the library, each
  printing what it finds beside the known value: `equilibria`,
  `branch_switching`, `two_parameter_curves`, `periodic_orbits`,
  `cycle_curves`, `diagram`, all on hand-coded models, and `antimony`
  (`required-features`). CI runs them all, not only builds them.
- `models/` — the Antimony models the README's command lines use (pp2,
  selkov, lorenz84, rossler, edelstein), copied from the Delphi project's
  `GUIApp\Win64\Debug\models` (LF, ASCII; comments that described the
  Delphi project updated). The baseline tests still read the Delphi copies.
- `README.md` — its one Rust code block is a doctest (`ReadmeDoctests` in
  `lib.rs`, `cfg(doctest)` only); command blocks are fenced `text`.
- `tests/` — one file per ported Delphi suite (`stage0`, `newton`,
  `continuation`, `bialternate`, `scale`, `serialise`, `derivatives`,
  `normal_forms`, `branch_switch`, `codim2`, `collocation`, `cycle_codim2`,
  `diagram`), `test_problems`,
  `baselines` (Delphi baselines, read in place; skip if absent), the
  closed-form `pp2` and `lab2` (feature `antimony`), and `matcont`: the
  MatCont manual's catalytic oscillator (August 2019 manual, sections 8.1.5
  and 8.2.5, pp. 70-77), hand-coded, against its printed H/LP/CP/BT/GH
  points; `matcont_cycles`: the manual's periodic-orbit examples, the
  adaptive control system (7.7 and 8.3.5, pp. 60-62, 80-81) and the fast
  Morris-Lecar equations (8.4.4, pp. 85-88), hand-coded.

## Conventions

- **Pure Rust, browser-compatible.** No C dependencies, no threads, no
  `std::time::Instant`. faer is used with `default-features = false` (its
  `rayon` feature does not compile for wasm), and
  `faer::set_global_parallelism(Par::Seq)` is set before faer routines. CI
  checks the wasm build, runs the doctests (`--all-targets` leaves them
  out) and runs every example.
- **faer is pre-1.0**: only `matrix.rs` and `linalg.rs` touch it.
- **Eigen conventions match LAPACK's `dgeev`**, so nothing downstream depends
  on the library: conjugate pairs adjacent, +Im first, the second member's
  eigenvectors exactly conjugate; each eigenvector unit-norm with its largest
  component (lowest index on a tie) real and positive. Eigenvalues are NOT
  sorted. Left eigenvectors satisfy `Aᵀ p = conj(μ) p`.
- **Errors** are `Result<_, SolveStatus>`; the codes and their wire names match
  the Delphi version (`LinAlgError` is `lapackError` on the wire).
- **Finite differences, not symbolic derivatives**, for rate-law Jacobians.
- **Testing discipline** (from the Delphi CLAUDE.md): after writing a test,
  break the code on purpose and watch it fail. Prefer independently known
  targets (closed forms, published values) over comparing two runs. Watch for
  vacuous checks.
- **When mutating, make cargo rebuild.** Restoring a file by `mv`-ing a backup
  over it gives it the backup's older mtime, so cargo keeps the mutant's build.
  Copy back and `touch`. And `cargo test` builds the `bifurcata` binary too:
  after a mutation run, `cargo build` before running `target/debug/bifurcata`.
  Both bit in M2 and produced convincing wrong numbers.
- **The source code is not rustfmt-formatted**; match the surrounding style.
- **Line endings are LF.** Python on Windows writes CRLF in text mode (the M2
  commit needed a follow-up for it): write bytes, or check `git diff --stat`.
- **websim uses this crate** (git dependency, feature `antimony`) for its
  Bifurcation view, so a change here reaches the app once it is pushed.

## Numerical facts

- **serde_json needs `float_roundtrip`** for an exact JSON round trip; its
  default parser is not correctly rounded.
- **Compare states by name.** libRoadRunner orders the independent species
  its own way, websim in model order; `compare_runs` maps by `stateNames`.
- **Location trials check the tangent angle** (`correct_on_branch`), as each
  step does: near a branch point a bisection trial can converge onto the
  crossing branch at a small |ψ|. A deviation from Delphi; no baseline moved.
- **The fold confirmation's eigenvalue tolerance is absolute**
  (√`eigenvalue_zero_tol`), as in Delphi, so a model with rates ~1e12 has its
  folds declined. Known limitation; worth a relative tolerance some day.
- **B and C are the raw contractions** (D2(v) = B(v,v), no ½): a factorial
  hidden in B leaves the sign of l1 — the classification — alone and silently
  scales its magnitude. The stencil normalises the direction and scales back
  by |q|² or |q|³, without which polarisation is wrong.
- **Checks that are vacuous at n = 1.** With one state, "a fold is not a
  hidden conservation law" passes by an early return, and the branching
  equation's left null vector is the only one there is. Both now have
  two-state cases; any new check of a "which vector" choice needs one too.
- **The Brusselator hides the middle term of l1**: B(q, q̄) = 0 there, so
  dropping the factor 2 on ⟨p, B(q, A⁻¹B(q, q̄))⟩ passes it. Selkov's l1,
  checked against the Delphi value, is what catches that.
- **The fold sign convention is applied twice**: `linalg::eigen` already
  returns the null vector with its largest component positive, and
  `normal_forms` applies it again. faer returns the off-axis test fold's
  vector already oriented (dgeev did not), so the test asserts the reported
  `q`'s orientation rather than relying on a = +4.02 alone.
- **Delphi's `ant_pp2_switch` branch 3 jumped branches**: continuing the
  fish-only branch down through its crossing with the trivial one (p1 = 0.6),
  it landed on the trivial branch. Ours stays on the fish-only curve (checked
  against the closed form in `tests/pp2.rs`); the baseline test compares that
  run's first three branches only. **Until M4 ours stayed by luck.** The child
  starts `initial_step` from the branch point and steps back by
  `initial_step`, so it lands within 1e-6 of the crossing; there the bordered
  tangent solve is ill-conditioned and swung 29.6 degrees towards the trivial
  branch, just inside the 30-degree acceptance. The engine's
  `tangent_through_branch_point` now takes the previous tangent projected
  onto DG's two-dimensional near-null space, but only when the solve is
  ill-conditioned (rcond < 1e-4) AND the tangent turned AND DG's smallest
  singular value is tiny. Badly scaled models (Morris-Lecar, Tyson 2001)
  are ill-conditioned routinely, and projecting there moved their
  baselines; in M4 a turn bar of a third of the angle limit kept them out.
  Since an M8 follow-up the bar is 1 degree and they are kept out by DG's
  smallest singular value having COLLAPSED against the previous point's
  (see "Branch-point rule: the n = 1 and shallow-crossing gaps").
- **The Antimony Jacobian is a five-point stencil** (M4), not websim's
  three-point `reduced_jacobian`. Codim-2 defining functions are built from
  the Jacobian, so its noise is their noise: with three points Newton could
  not reach 1e-10 on Lorenz-84's Hopf curve (3 to 10 iterations a step where
  an exact Jacobian takes 1 or 2) and the curve's points left Delphi's. With
  five, the codim-2 baselines match point for point, and every equilibrium
  baseline still does.
- **Fold-curve borders are seeded from the null space** (M4 step 6), not
  bootstrapped from e_0 as Delphi does. Where e_0 is orthogonal to the
  fold's null vector the bootstrap solve is nearly singular yet returns
  numbers, and re-bordering on them gives g = 1 at a genuine fold, so the
  start is refused (`starting_a_fold_curve_seeds_its_borders`). The Hopf
  curve already seeded this way in Delphi. A deviation; g's scaling at the
  start differs from Delphi's, the curve does not.
- **Against MatCont's printed catalytic oscillator** (M4 step 8): every
  codim-2 point (CP, two BT, two GH with their omega^2) to MatCont's six
  printed decimals; l1 to 1.5e-4 relative (our third derivatives are finite
  differences). Two differences that are MatCont's, not ours: its fold
  coefficient `a` has the opposite sign (null vector oriented the other way;
  Delphi's sign is ours), and its first LP's STATE is 3e-6 off in y. At a
  fold the state is the poorly determined direction (the parameter varies
  quadratically along it); ours satisfies the fold system F = 0, g = 0 to
  1e-8, which the test checks.
- **CP and BT normal forms match MatCont** (M4 step 9): c = 0.3627887
  against 0.3627908, both BT (a, b) to 3e-6, signs included (our q0
  orientation gives MatCont's there; a b is the convention-free part). The
  two kinds of test cover each other: closed forms (c = -1, c = 2 through
  the B(q,h2) term, BT (a, b) = (1, 1)) catch the cusp formula; MatCont
  catches the BT normalisation (p0's scaling and orthogonality), which the
  BT normal form makes vacuous. ZH coefficients are not computed: no
  independent value to check them against.
- **Condensation (M6 step 5)** is in `src/condensation.rs`: `BlockShape`,
  `CondensedLu`, and `Factorization` (condensed when a system reports a
  `block_shape()`, dense otherwise, with a counted decline). Newton, the
  engine's tangent and the Floquet multipliers all factor through it.
  Exact: agrees with the dense LU to 1e-10 relative and satisfies the
  original matrix to 1e-9 on a real Jacobian (all three shapes).
- **Our LU is column-major on a plain buffer** (M6): same pivots, same
  subtractions in the same order, so solutions are BIT-identical to the old
  row-indexed version (checked on 21 dense, sparse and near-singular
  cases); a dense 1290 x 1290 factorisation went from 5 s to 0.57 s. The
  Levenberg-Marquardt normal equations go to faer's Cholesky
  (`linalg::solve_spd`, LU fallback): a cycle branch's start at n = 8 on 40
  intervals went from 53 s to 2.3 s, and the 60-point branch from 60 s to
  9.7 s (18.5 s dense). No baseline moved. What dominates now is assembling
  the Jacobian (17 ms there, several times a step), as Delphi found after
  condensing; wasm has not been timed.
- **The branch-point tangent rule is opt-in** (M6 step 6):
  `DefiningSystem::branch_point_tangent_rule()`, true only for
  `EquilibriumCurve`. On Tyson's cycle branch, near its Hopf point, all
  three conditions held (DG has two small singular values there: the cycle
  and the constant family), the rule swung the tangent, and the branch died
  at 14 points with StepTooSmall. Without it, 150 points at 2 iterations a
  step. Only the Delphi baselines (Tyson) catch the rule switched on for
  every system; no closed-form problem here trips it.
- **A cycle branch starts AT its Hopf point** (M6 step 6, AUTO's way, a
  deviation from Delphi): `start_cycle_branch_at_hopf` gives the constant
  orbit there (it satisfies the equations exactly) and the predicted
  circle's shape as the tangent, and `ContinuationEngine::
  initialise_with_tangent` starts from both without correcting or taking
  a null vector. Delphi's start (correct a small circle, take DG's null
  vector, probe six steps for the direction) failed on the catalytic
  oscillator: the corrected circle landed beside the trivial family and the
  null vector was pure period, so the branch never moved. Now every model
  runs at 1-2 Newton iterations a step, one branch, no direction probe. The
  constant orbit cannot be a phase reference (zero derivative), so
  `point_accepted` keeps the circle until the orbit has an amplitude.
- **The cycle baselines are compared as curves** (`tests/baselines.rs`):
  our points cannot coincide with Delphi's (different first point), so the
  bifurcations are compared by location and each Delphi point by its
  distance to our branch in (parameter, period), scaled by the branch's
  extent: all eight within 1e-5 (Rossler 1e-11). Delphi's first point is
  skipped: it is its corrected circle, off the curve (Goodwin's period
  8.6509 there against the Hopf's 8.6481). Interpolating the period at
  Delphi's parameter values failed on Goodwin and the catalytic oscillator,
  whose branches are nearly vertical in the parameter. Two coefficients
  depend on the mesh history: `trivialMultiplierError` is not compared, and
  `amplitude` (peak to peak over the nodes; Morris-Lecar's spike, 0.19%
  apart) only to 1%. Morris-Lecar's LPC agrees to 9e-7 in Iapp.
- **Against MatCont's printed cycle examples** (M6 step 7,
  `tests/matcont_cycles.rs`): the adaptive control system's two period
  doublings at alpha = +-0.6303020 to its seven printed figures (ours
  0.6303020075), period 6.364071; the neutral-saddle cycle at alpha ~ 0
  (MatCont labels it "Neimark-Sacker" and its manual says it is a neutral
  saddle) declined as a real pair, with MatCont's period 6.433818 to 1e-5;
  nothing at the Hopf point, where MatCont prints a degenerate LPC and BPC.
  The fast Morris-Lecar: every equilibrium point to the printed six
  decimals, l1 to 4e-5, |a| to 1e-5 (MatCont's sign again opposite), and
  the fold of cycles at y = 0.0845694838 against 8.456948e-2 (within half
  the last digit), period 4.222010 against 4.222012. Past the fold the
  branch turns back below the Hopf point towards a homoclinic orbit near
  y = 0.0729. The electronic circuit `torBPC` (8.5.4, M7 step 0): the
  Hopf point to the printed six decimals, l1 to 1e-5, and on the cycle
  branch LPC, **NS** and PD in that order at nu = -0.5844928, -0.5957506,
  -0.6146817 (ours within 5e-9 of each) with their periods to 1e-6. The
  first Neimark-Sacker on a real model here: until then only closed forms
  had one, and requiring four multipliers on the unit circle instead of
  two passed every other test. MatCont's own two printings of this run
  differ in the last digits (NS at -5.957506e-1 and -5.957504e-1);
  ours match the first. Past MatCont's 50 points our branch runs on to
  nu ~ -0.76, where orbits on 25 intervals are poorly resolved (trivial
  multiplier off by up to 4e-2) and further PD/LPC pairs appear that
  nothing checks. Not checked: the normal-form coefficients of the LPC and PD
  (Delphi computes them in Stage 5, `CycleCodim2.pas`, so they come with
  M7; MatCont's printed values are references for it: LPC -0.2334578 on
  the fast Morris-Lecar, PD -4.267675e-2 and +4.268472e-2 on the adaptive
  control) and the period-doubled branch (switching at a PD exists neither
  in Delphi nor here).
- **The fold-of-cycles curve** (M7 step 1). Delphi's closed-form target,
  the Bautin normal form, has h = dT/dr = 0, so it cannot see whether h is
  in the system at all. Ours adds a rotation speeding up with the radius
  (omega + b r^2): the fold is still exact, with h = -4 pi b r / Omega^2,
  and "h dropped from the null-vector rows" is caught by four tests. The
  Jacobian's new term, d(f_x v)/dx, comes from the trait method
  `jacobian_directional_derivative` (default: one central difference of
  the model's Jacobian along v; nitro's Jacobian is exact, so that is
  accurate to the step squared), and d(f_x)/dlambda likewise from
  `jacobian_parameter_derivative`. The engine discards condensation
  declines, so a wrong block shape would silently factor densely and an
  "agrees with the dense solve" check passes anyway: the shape is tested
  by factoring the augmented matrix with `CondensedLu` directly. Located
  cycle bifurcations now carry their `mesh` (raw_x alone cannot be read
  back on an adapted mesh); the Bautin circles keep a uniform mesh, so
  that is tested on a deliberately non-uniform one. The curve does not
  adapt its own mesh (neither did Delphi's).
- **The period-doubling curve** (M7 step 2): no h, v(1) = -v(0), no phase
  row for v (an antiperiodic v cannot absorb the periodic x'). Rossler's PD
  from a trajectory, then followed in (c, a): at the far end a multiplier
  from `floquet_multipliers` (a different construction) sits at -1 to
  1e-8. MatCont's adaptive control PD curve in (alpha, beta) is a closed
  loop; its two printed 1:2 resonances are points on it at alpha = 0, found
  here by Newton on the extended system plus alpha = 0 (the engine stops
  past a bound, not on it): beta 1.6987107 and 0.67827831, periods
  4.8418351 and 9.0583182, against MatCont's 1.698711, 0.6782783, 4.841835,
  9.058318. The start is the located point as the engine's corrector left
  it (orbit block 9.6e-9), not re-solved as Delphi did (5e-13).
- **The Neimark-Sacker curve** (M7 step 3): 3n per node (x, v_re, v_im),
  theta an unknown, v(1) = exp(i theta) v(0), and a row pinning the
  complex null vector's phase against a reference refreshed at each
  accepted point. The seed takes theta from the multipliers first; the
  rotated operator's null space is 2-dimensional (v and i v), any vector
  in it will do. Delphi's `TNSExact` (decoupled transverse block) to a = 0
  at 1e-12 and theta = 2 pi W at 1e-9, at theta = 0.6 pi (a reversed
  rotation hides at pi); MatCont's electronic circuit (8.5.4) for a null
  vector coupled to the orbit: its point E0 is at epsilon = -6e-6, not 0,
  and the curve is steep in epsilon there (kappa moves 2.2e-3, nu 3.8e-5
  between -6e-6 and 0), so it is compared at MatCont's own epsilon: nu
  -0.5916122804, period 8.7935725, kappa 0.8224046 against -0.591612,
  8.793572, 0.822406 (the first Neimark-Sacker curve this library or
  Delphi has run on a model). A start's orbit phase row is measured
  against the orbit itself, whose derivative jumps at mesh points: 8.4e-7
  there with everything else below 1e-8, so starts are checked block by
  block.
- **Codimension-2 points on the cycle curves** (M7 step 4): the strong
  resonances R1-R4 are theta itself (an unknown); the collisions LPPD,
  LPNS, PDNS, NSNS are products over the multipliers left once the trivial
  and the critical one (or pair) are removed, confirmed from the spectrum
  (a pair must be complex and on the unit circle). Plus MatCont's R2 on a
  period-doubling curve (a second multiplier at -1), which Delphi lacked:
  the adaptive control loop reports it at both of MatCont's points. Delphi's
  suite had no POSITIVE case of a collision; ours builds exact ones from
  decoupled transverse blocks whose growth is tied to the curve's
  parameter (LPNS at W = 0.4 and NSNS at W = 0.2 on `TNSExact`, LPNS at
  m2 = 1.5 on the Bautin fold, plus a real pair whose product passes
  through 1, declined). LPPD and PDNS have no such case: a constant block
  reaches -1 only doubly. Guards no test reaches (mutation-tested): the
  pair's "complex" filter (a real pair is already off the circle unless it
  sits at +-1 together, degenerate), the trivial-multiplier gate on a curve
  (no poorly resolved orbit here), and the confirmation distance (the
  collision products are real, so a sign change puts a multiplier exactly
  there). **Slow at 7 states**: `TNSExact` plus two blocks (21 unknowns per
  node) takes about 0.2 s a point at ten intervals, about ten Jacobian
  and factorisation passes a point (13 ms and 24 ms at twenty intervals):
  for step 6 (performance) to look at.
- **Normal-form coefficients of cycle bifurcations** (M7 step 5), in
  `cycle_codim2`: Delphi's formulas (the left null vector paired with the
  null vector at the collocation points, so the quadrature weights cancel:
  mesh-independent to 1e-6 and better; B through
  `jacobian_directional_derivative`, C through the five-point stencil).
  REPORTED in Kuznetsov's convention (Kuznetsov, Govaerts, Doedel, Dhooge,
  SIAM J. Numer. Anal. 43 (2005); his lecture slides
  webspace.science.uu.nl/~kouzn101/NBA/LC2.pdf give the normalisations):
  - the fold of cycles: **b = -a/h** (the generalised eigenfunction
    v' - f_x v = f is ours scaled to h = T), free of v's orientation and
    scale; it matches MatCont to all printed digits (fast Morris-Lecar
    -0.2334578, the circuit 0.1788080). Undefined where h = 0 (the period
    does not change along the family, as on the Bautin form), so Delphi's a
    stays the CPC test function (b has a pole there); a checked against
    Delphi's closed form sqrt(2) T m2^(3/2), with the exponent.
  - the period doubling: **c = c_ours / T^2** (Kuznetsov's normalisation
    int_0^T |v|^2 = 1 and physical time; xi^2 = T eps^2 for the same doubled
    orbit). Checked against what it PREDICTS: the period-2 orbit at alpha0 -
    eps^2 c / (d sigma/d alpha) has an antiperiodic part of amplitude eps,
    measured to O(eps^2) (adaptive control: 0.99861, 0.99965, 0.99991 at
    eps 0.04, 0.02, 0.01; the cubic circuit, which exercises C, to 2e-4).
    **MatCont's printed PD coefficients do not match** (factors 7.2 and 1342
    on the two models after conversion, so not a convention): unresolved,
    and not used. Delphi's magnitude was "unpinned"; this pins ours.
  - recorded on located LPC ("b") and PD ("c", with the classification:
    negative is supercritical) points of a cycle branch; Rossler's first PD
    is supercritical (the cycle baseline test now checks it, where Delphi's
    baseline says "unknown").
  - CPC and GPD on the curves, with a **pole guard**: at a 1:2 resonance the
    period doubling's critical multiplier becomes double, the adjoint loses
    its overlap with the null vector, and c changes sign through a POLE;
    the adaptive control loop's R2 points both do this (overlaps 7.8e-7 and
    7.4e-6 against a 1e-3 threshold), and are declined. Delphi's cusp of
    cycles (`TCuspCycles`) reports CPC at be = 0 on the unit orbit. The CPC
    function costs an SVD per evaluation: the Bautin-with-pair test went
    from 11 s to 26 s, for step 6.
- **Performance of the cycle curves** (M7 step 6), MEASURED first with a
  counting `DefiningSystem` wrapper: Jacobian assembly is cheap (4-5 ms at
  865 unknowns); the time is in the solves and in the coefficient's SVD.
  - The coefficients' left null vectors now come from ONE dense LU of the
    bordered matrix [J q; v^T 0] and a transposed solve (q the
    coefficient's own denominator vector, so it fails exactly where the
    coefficient is undefined), not an SVD: 124 ms to 6.7 ms at 486
    unknowns; the CPC test from 26 s to 8 s. Every coefficient test still
    holds (MatCont's b to 1e-5, the doubled orbit, the pole guard).
  - `Matrix::mul_vec`/`mul_transpose_vec` and Newton's row scaling use
    column slices (`col_slice`), not element indexing: 3.0 to 0.72 ms at
    865; same summation order, so bit-identical (no baseline moved).
  - Condensation on the extended systems: 1.2x at 20 intervals, 1.6x at 40
    (fast Morris-Lecar fold curve: 12.5 against 15.4, 42.3 against 66.4
    ms/point, the same curve either way); little at 21 unknowns per node
    on 10 intervals (wide blocks), where one Newton iteration is about
    25 ms (factorisation 11.6).
  - **wasm, timed at last** (an M6 follow-up), release builds, the fast
    Morris-Lecar: a 60-point cycle branch on 30 intervals 0.31 s under
    Node's WASI against 0.45-0.5 s native; its 30-point fold-of-cycles
    curve with detection 0.58-0.64 s against 0.49-0.52 s. Identical
    results to ten digits on both. Not a problem for the browser. (The
    bench crate lives outside the repo; it is a `wasm32-wasip1` binary run
    by `node:wasi`.)
  - Not done: reusing the corrector's factorisation for the tangent (it
    would change every branch's points slightly, baselines included).
- **`CycleCurveRun` and the two cycle codim-2 baselines** (M7 step 7). The
  harness's `curve --type lpc|pd|ns` seeds the cycle branch as `cycles`
  does; `--max-points` bounds that branch, the settings file and the
  model's block bound the curve, and the Hopf search keeps the model's
  own limit or the default (a settings file's maxPoints of 60 would
  otherwise stop the search). Both baselines are compared as CURVES (ours
  starts at the located point, Delphi's from its last accepted orbit; our
  two directions joined, since which way "+" runs is a tangent's
  orientation), and **Delphi's first point is skipped**: it is the
  starting orbit, not a curve point (Morris-Lecar's period there 135.0896
  against 135.42 at its own next point), as on the cycle baselines; with
  it the check read 8.4e-3. Morris-Lecar's 59 points within 4.7e-5 of
  ours, Rossler's 136 within 2e-10 (and 138 points to the bound, as
  Delphi). Delphi's independent check done with ours, the curve against
  an M6 cycle branch with the second parameter pinned: Morris-Lecar at
  gCa = 4.257057725, curve 90.7812293, branch 90.7812423, Delphi
  90.7812426; Rossler at a = 0.1656675455, 3.48938105, 3.48938092,
  3.4893805. Interpolate the curve QUADRATICALLY there: on Morris-Lecar's
  steep, curved fold curve (dIapp/dgCa ~ -17, points 0.3 apart) a chord is
  7e-4 out, which first looked like a curve error and survived mesh
  refinement (it was not the mesh).
- **The Neimark-Sacker coefficient d and the Chenciner point** (M7 step
  8; Delphi deferred both for want of a check). Kuznetsov's formulas
  (LC2.pdf pp. 17-21) mapped onto our [0, 1] collocation without new
  operators: the curve's null vector is the Floquet form w (w(1) =
  exp(i theta) w(0)) and v = exp(-i theta s) w / sqrt(T); every term of d
  carries v's phase, so the pairings are phase-free. v* is the left null
  vector of the real split of the theta-rotated operator (the bordered LU);
  h11 comes from the ORBIT Jacobian, whose T column also gives a = -sigma/T
  (no separate adjoint); h20 = exp(-2 i theta s) G from the 2-theta-rotated
  operator. **Checked against a closed form that exercises every path**,
  built for the purpose: the unit circle with r' = r(1 - r^2) + (p|z|^2 +
  p2 Re z^2) r, phase speed 1 + e|z|^2, and z' = (a + iW)z - kappa|z|^2 z
  + q(r^2 - 1)z + s(r^2 - 1) conj z. On the centre manifold r - 1 is slaved
  (with a 2W-oscillating part from p2), giving d = [-kappa + qp +
  s p2/(2(1 + iW))]/pi exactly: q, p test h11 and B(h11, w); p2, s test
  h20 and B(h20, conj w) and make d complex; e makes a = 2e/T nonzero while
  d is unchanged, so -a<u, f_x w> and i a theta/T must cancel. Ours to
  1e-8 in every combination. **MatCont's printed NS coefficient
  (2.674115e-3 for the circuit) does not match ours (Re d = 0.2224755,
  83x, same sign), as for its PD coefficients**: recorded, regression
  only. A d that vanishes because EVERY term does (Delphi's `TNSExact`:
  decoupled, no cubic) is refused as degenerate (terms below 1e-10 of
  2 pi/T): its round-off signs otherwise reported CH all along the curve.
  CH is new (`BifurcationKind::Chenciner`, wire "Chenciner", "CH"),
  declined at theta near 0 or pi (the h20 operator is singular there; R1
  and R2 are reported instead), and located at an exact place on a
  `kappa = W - 0.35` variant (W = 0.35 to 1e-6). Located NS points on a
  cycle branch record d ("d", "dImaginary") and the classification.
  Mutation-tested (12): a's own SIGN is caught only by the circuit's
  regression value (in the closed form both a-terms flip together and still
  cancel; the closed form pins their relation), and the CH guard at theta
  near 0 or pi is unreached (a curve through R2 with B(w, w) nonzero shows
  no sign change of Re d there; the test that it reports R2 and no CH is
  kept).
- **`CurveRun` bounds only its first parameter.** The catalytic oscillator's
  fold curve runs off to k -> infinity while q2 levels out, so it ends only
  at the point limit. A range for the second parameter is worth adding.
- **Codim-2 guards no test reaches** (mutation-tested in M4 step 5; each
  removal passes every test): on the Hopf curve, the |l1| <= 1 bound on a
  Bautin (the pole guard always fires first on Lorenz-84; with the old
  three-point Antimony Jacobian the bound did fire once, 3e-3 from a
  zero-Hopf, so it is not dead code), "a Bautin only
  where the pair is imaginary", ZH's "no imaginary pair" decline (the
  located BT keeps a tiny pair, so the pair-at-zero guard declines it), and
  HH's two-pairs count (the second-pair test only jumps in cases no model
  here produces). Defensive, kept from Delphi; a model that reaches one is
  worth adding. On a cycle branch (M6 step 3): the Hopf-origin guard (an
  orbit within 3x the predictor's amplitude is the Hopf itself). Where a
  branch from a Hopf point turns at zero amplitude, the shrinking-orbit
  guard declines it first; the origin guard is for a turn located at an
  amplitude near the starting one, which no test here produces (the
  adaptive control's BPC at its Hopf point is declined by it, but the
  shrinking-orbit guard would decline it too). On a
  re-mesh (M6 step 4): the collapse-onto-the-trivial-orbit revert (no
  re-solve here collapses), and in the engine, dropping the secant (only
  the secant predictor reads it) and re-evaluating the test functions (a
  stale value matters only when one is near zero as the mesh changes).
- **`--trace` is not implemented.** The baseline tests take their options
  from the baseline's own `run.options`, not from the model's block.
- **The automatic diagram's core** (M8 step 1). Breadth first, duplicate
  detection as Delphi's (relative componentwise 1e-4 on the raw unknown
  vector of each branch point switched at), ids unique across the diagram
  (the engine's next bifurcation id carried from branch to branch). Budgets
  are checked BETWEEN branches (Delphi checked at every step, so the last
  allowed branch was cut off after its first point). A deviation found by
  a new test: Delphi reported "depth reached" whenever a branch at the
  depth limit had any branch point, even one already explored, so the
  transcritical at depth 1 (whose children only rediscover the origin) was
  "cut short" though closed; ours notes the limit only for a NEW branch
  point there.
- **The diagram's budgets** (M8 step 2). The branch budget is exact
  (Delphi's test asked for "at most 3"), checked before a task is popped,
  so the branch left over stays queued (`queued()`). The POINT budget is
  exact too, a deviation: Delphi counted finished branches only, so the
  branch being traced could overshoot by up to `max_points`; ours checks
  finished plus current before every step, cuts the branch that reaches it
  and keeps it (a prefix of the whole branch, point for point). Reaching
  the budget exactly counts as reached, even if the branch would have ended
  there. `Some(0)` stops before anything starts (status the budget's, not
  Failed). Time is not in the library: `interrupt()` files the branch being
  traced and reports `Interrupted` (wire "interrupted"; the harness will
  map its `--max-seconds` onto it in step 4).
- **Cycles in the diagram** (M8 step 3). Started AT the Hopf point (M6's
  start: one branch, no direction probe; Delphi probed six steps), so the
  first orbit's period is 2 pi / omega to 1e-10 on the Brusselator (Delphi
  checked 1e-3). Cycle branches are leaves, one level below the branch
  carrying their Hopf point (so the depth limit applies, and a NEW Hopf
  point at the limit counts as cut, as a branch point does). Their budgets
  are their own, and the equilibrium budgets now count equilibria only (a
  deviation: Delphi's point budget counted cycle points too). The cycle
  branch budget is counted when QUEUED, so several Hopf points on one
  branch cannot exceed it (Delphi counted started branches); the cycle
  point budget is exact, as the equilibria's. An equilibrium budget leaves
  queued cycle tasks to run. New status `CycleBudget` (partial) when only a
  cycle budget left something out; the depth limit and the equilibrium
  budgets outrank it. Checked independently of the collocation: each orbit
  integrated by RK4 over its period closes to 1e-6 (a period 1e-4 off
  fails). A richer tree for the purpose (`BrusselatorWithExchange` in
  `tests/diagram.rs`: the Brusselator plus a decoupled transcritical in w)
  gives a cycle branch off a CHILD, on which w = B - 2.5 exactly. Guards no
  test reaches (mutation-tested): deduplicating Hopf points (as Delphi; no
  model here finds one Hopf point twice) and not harvesting cycle branches
  (they carry no branch-point or Hopf kinds).
- **`DiagramRun`, `diagram` and the two diagram baselines** (M8 step 4).
  Exit codes as Delphi's: 0 closed or at the depth asked for, 1 a budget or
  the caller (`--max-seconds` is the harness's clock, checked between
  steps, reported as Delphi's "timeBudget"), no start an error. A branch
  the diagram cuts short is marked `userAborted`, not left "running". The
  engine's `initialise` did not check that its start was corrected onto
  the curve, so a diagram with no equilibrium at its start called itself
  "complete"; fixed in the engine since (see "The start is checked").
  `diag_pp2`: the tree's shape exactly (6
  branches, every parent and origin kind, origins to 1e-6); branches 0, 1,
  2, 4 point for point (6e-12); **branch 3 differs on purpose**: Delphi's
  fish-only branch continued below its crossing at p1 = 0.6 jumped onto
  the trivial branch (the M3 `ant_pp2_switch` finding), ours stays on it
  into negative fish, where p1 tends to 0 only asymptotically (1e-9 at fish
  = -5), so it ends at the 600-point limit: 871 points against Delphi's
  306, both closed. It is checked on its closed form to 1e-8, except the
  one point ON the crossing (fish -4.6e-7, 9e-7 off in p1: the residual
  there is fish times the fish-only factor). Branch 5, the coexistence
  branch, is the same curve with a different step history (our first step
  lands on the branch point at 0.8219 and is accepted; Delphi's was halved):
  its bifurcations by location, its points on fish = 1/p4 to 1e-8.
  `diagc_pp2`: plus the cycle branch, 197 of Delphi's points within 1.3e-6
  of ours as a curve in (p1, period).
- **Curves reached twice** (M8 step 5, found by the independent checks).
  Point duplicate detection cannot see ONE curve reached from two
  DIFFERENT branch points (two decoupled transcriticals: the curve (lambda
  - a, lambda - b) crosses each child at its own branch point; a parabola
  v = lambda^2 - b is met from the trivial branch at both +-sqrt(b)), so
  Delphi's diagram traces such a curve once per route (10 branches for 8,
  14 for 8 on the curved model). Now a branch about to leave branch point
  B is skipped if a traced branch (not its sibling) has LOCATED B, with
  its tangent there closer to this branch's way off B than to the
  parent's tangent (`skip_retraced`, default on; the harness's `--retrace`
  turns it off, Delphi's behaviour). A first, geometric version (the start
  within a tenth of the switch step of a traced chord, within 25 degrees)
  failed on a curved branch at default steps: chords sag past any
  tolerance that does not also swallow a shallow crossing. Located
  tangents are exact, so the test holds at any step and crossing angle,
  independently of the duplicate tolerance; a trace that passed B without
  locating it just costs a second trace. Either check alone closes the
  transcritical (`duplicate_detection_is_load_bearing` turns both off).
  The match radius (0.1 x switch step) is pinned from below by a run with
  coarse bisection (copies of a branch point 1e-4 apart), not from above;
  the sibling exclusion, BranchPoint-only and no-cycle-branch filters are
  guards no test here reaches (in every model the first sibling heads away
  from B). PP2's diagram is unchanged.
- **A child jumping branches at a shallow crossing** (M8 step 5): u = 0
  and u = 0.3 lambda cross at 16.7 degrees, and the child continued back
  through the crossing ended on u = 0. Put down at first to the 30-degree
  step acceptance; it was the branch-point rule's gaps (next entry), fixed
  in an M8 follow-up, and the test now runs at the default 30 degrees.
- **Branch-point rule: the n = 1 and shallow-crossing gaps** (M8 follow-up
  2). A step that lands ON a branch point (within ~1e-9: the residual is
  quadratic there, the corrector stops on neither curve) computes its
  tangent from an ill-conditioned solve that can swing towards the crossing
  branch, and the next step leaves along it. The rule meant for this had
  two gaps. (1) For ONE state DG is 1 x 2, has a single singular value,
  and "second-smallest tiny against the largest" compared it with itself:
  never fired. (2) The turn bar (a third of the 30-degree limit): at a
  crossing of angle theta the swing is at most ~theta, so below 10 degrees
  it never fired while the limit let the swing through. Measured by a
  sweep of 120 starts landing within 3e-8 of the crossing (perturbed
  offsets and tangents; `steps_through_a_shallow_crossing_stay_on_their_
  branch`): before, 2 jumped at 45 degrees, 6 and 4 at 16.7, 20 and 16 at
  5.7 (one and two states); after, none. Lowering the bar alone let
  Morris-Lecar and Tyson through (their small singular value is small all
  along the branch: badly scaled, not singular); equilibrating DG instead
  hid PP2's branch point (there a ROW of DG vanishes and row scaling puts
  it back). What works: DG's smallest singular value COLLAPSED against the
  previous point's (bar 1e-2: it scales as landing distance over step,
  1.5e-4 at PP2's crossing), and for two or more rows also tiny against
  DG's largest (1e-4, M4's); turn bar 1 degree. Two more pieces were
  needed: the rule is kept OUT of location trials (their own tangent
  turning is what reveals a trial on the crossing branch; with the rule
  there PP2's branch point at 0.6 was located 7.5e-8 off), and the
  tangent RECORDED at a located branch point goes through the rule (the
  plain solve there is arbitrary; the switcher and the diagram's retrace
  check read it). A step landing within ~a hundredth of a step of a branch
  point is now accepted there (it was rejected and halved when the rule
  failed to fire), a point on neither curve to better than that distance:
  the closed-form checks exempt points within 1e-5 of a located branch
  point. No baseline moved. Mutation-tested (7): M4's tiny-against-the-largest test is
  a guard no test reaches (the collapse test alone covers every case
  here); every other piece is caught.
- **PP2's whole diagram on its closed forms** (M8 step 5, hand-coded, no
  Antimony): every branch on one of its three curves to 1e-8 (points ON a
  crossing exempt, as above); every bifurcation at its closed-form place to
  5e-8 (BP 0.6 and (2/3)/(1 - e) = 0.8219043454 both ways, NS0 0.4, the fold at
  the maximum of p1 on the fish-only curve, the Hopf 1/(3(1 - e) - 5e) with
  e = exp(-5/3), omega^2 = sharks there to 1e-7; the fish-only curve's two
  neutral saddles by a vanishing trace); the cycle branch's first period
  2 pi / omega to 1e-6. A NaN trap on the way: the fish-only closed form is
  0/0 at fish = 0, and `f64::max` silently drops a NaN, which made trivial
  points "lie on" the fish-only curve.

- **The start is checked** (M8 follow-up 1). `ContinuationEngine::
  initialise` ignored its correction's outcome and judged a start by its
  tangent alone (Delphi's design), so a start with no equilibrium near it
  "started" a branch of one non-solution point that failed at its first
  step (`EquilibriumRun`: exit 2 instead of 3; the diagram: "complete").
  Now it refuses a start whose scaled residual after the correction is
  above sqrt(tol_residual) (the corrector's own looser acceptance), and the
  correction is scaled by DG's row norms as every later step is (it ran
  unscaled, so a start on the curve to rounding in a model with rates of
  1e12 read 4e-4; `corrector_scaling_survives_large_rates` catches that).
  The strict version (Newton must converge) failed the two cycle-curve
  baselines' starts unscaled (4e-10 and 8e-6); scaled they pass even
  strictly, so the looser margin is a guard no test here needs (mutation
  survives). No baseline moved. The diagram's workaround (dropping a
  one-point branch that failed at once) is gone with its cause.

## Next session

**M8 is done, and with it the plan's milestones** (stages 0-6 of the
specification). No milestone is planned beyond it: the next work is the
user's choice, among the follow-ups below (both engine problems M8 found
are fixed), the specification's later items (curves launched from
the diagram's folds and Hopf points; switching on cycle branches, at a
period doubling or a branch point of cycles; homoclinic and
Neimark-Sacker curves from BT and ZH points), or the C API project's needs.
websim (M5) was a prototype: the focus is the library.

Small M8 follow-ups, to fit in where convenient:

- ~~branch-jumping at shallow crossings~~: done (see "Branch-point rule:
  the n = 1 and shallow-crossing gaps");

- ~~the engine's `initialise` should fail when its correction does~~:
  done (see "The start is checked");

Small M7 follow-ups, to fit in where convenient:

- the **1:2 resonance's normal form (a, b)** on a period-doubling curve
  (located, not computed; MatCont prints both of `adaptx`'s);
- **MatCont's printed PD and NS coefficients** disagree with ours by no
  single factor (see "Normal-form coefficients of cycle bifurcations" and
  the Neimark-Sacker entry): worth one more look if MatCont's source turns
  up; ours are independently verified;
- **reusing the corrector's factorisation** for the tangent (one
  factorisation a step; would move every branch's points slightly, so the
  baselines would need re-checking);
- the Newton **row-scaling and matrix copies** are now cheap; the condensed
  factorisation dominates wide systems (21 unknowns per node).

Small M6 follow-ups, to fit in where convenient:

- ~~time the cycle solves in wasm~~: done in M7 step 6 (about native
  speed; see "Performance of the cycle curves");
- the **Jacobian assembly** dominates a cycle step now (17 ms at n = 8 on
  40 intervals), not the factorisation. (On the M7 curves it is the other
  way round: the solves dominate.)

Small M4 follow-ups, to fit in where convenient:

- a range for a codim-2 curve's **second parameter** (`CurveRun` bounds only
  the first; see "Numerical facts");
- **closed-curve detection** on a codim-2 curve (MatCont stops a Hopf curve
  that comes back on itself; ours runs to its bounds or point limit);
- the **ZH normal form**, if an independent reference value turns up (the
  plan's M4 row records why it was left out); the GH second Lyapunov
  coefficient l2 has one (MatCont's catalytic oscillator prints it).

`docs/m4-briefing.md`, `docs/m6-briefing.md`, `docs/m7-briefing.md` and
`docs/m8-briefing.md` are now history (the M7 and M8 ones keep a per-step
Progress record); the plan's §8 and this file are the record.

## Progress

**M1 done** (October 2026): Stage 0 ported (8 suites, all passing; mutation-
tested), test problems checked against finite differences and closed forms,
CI with tests, clippy and the wasm build.

**M2 done** (October 2026): Newton, PALC and Moore–Penrose, equilibria with
stability, LP/BP/H/neutral-saddle detection with refinement and bisection,
`bifurcata/1` serialisation, settings, CSV, comparator, harness, Antimony
adapter. Delphi suites Newton, Continuation, Bialternate, Scale and Serialise
(equilibrium parts) ported; every mutation tried is caught. All 24 equilibrium
baselines (4 built-in, 19 `ant_*`, `csum_edelstein`) match in kinds, counts
and locations to 6 s.f. and in every sampled point to 1e-6; PP2's closed forms
and Lab 2's branch point to 1e-8.

**M3 done** (October 2026): directional derivatives, the fold coefficient and
the first Lyapunov coefficient (with super/subcritical classification and
degeneracy), the branching equation and `run --switch`. Delphi suites
Derivatives, NormalForms and BranchSwitch ported, mutation-tested. All 25
equilibrium baselines (now including `ant_pp2_switch`, first three branches)
match **including normal forms** — every `a` and `l1` to 1e-3 with the same
sign; the Brusselator's l1 = −1/2; PP2 reached by switching, to 1e-8.

**M4 done** (December 2026): fold and Hopf curves in two parameters
(minimally augmented, the Hopf curve on the bialternate product), CP/BT/ZH
on fold curves and GH/BT/ZH/HH on Hopf curves, each confirmed from the
spectrum; cusp `c` and BT `(a,b)`; switching at ZH and BT; `CurveRun` and
`curve [--switch]`. Delphi `Tests.Codim2` ported and mutation-tested (new
tests wherever a mutation survived: the Delphi suite's problems were
symmetric or decoupled in several places); the three codim-2 baselines
agree point for point; MatCont's catalytic oscillator to its six printed
decimals, `c` and `(a,b)` to 3e-6. ZH normal form left out (no reference).
Fixed on the way: fold-curve border seeding (Delphi's bootstrap), the
Antimony Jacobian's accuracy (five-point), and branch-point crossing (the
luck behind M3's PP2 result).

**M6 done** (December 2026): periodic orbits by orthogonal collocation;
cycle branches from a Hopf point (started AT it, AUTO's way) or a
trajectory; Floquet multipliers; LPC/PD/NS/BPC with their guards; in-loop
mesh adaptation; condensation of parameters; `CycleRun` and `cycles`. All
12 Delphi collocation suites ported and mutation-tested; the 8 `cyc_*`
baselines agree (bifurcations by location, branches as curves to 1e-5);
MatCont's adaptive control and fast Morris-Lecar examples to the printed
digits. Fixed on the way: a slow LU (now column-major, bit-identical),
Levenberg-Marquardt through Cholesky, and the branch-point tangent rule
(now opt-in). Not done: wasm timing (done in M7).

**M7 done** (December 2026): bifurcations of cycles in two parameters.
Fold-of-cycles, period-doubling and Neimark-Sacker curves as extended
systems (the null vector carried, interleaved per node so condensation
applies; the Jacobian through the model's own, with two defaulted trait
methods for libroadrunner_nitro's exact Jacobian); LPPD, LPNS, PDNS, NSNS,
R1-R4 (and R2 on a PD curve), CPC, GPD and the new CH on them; the LPC,
PD and NS coefficients in Kuznetsov's conventions, on curves and on
cycle-branch points; `CycleCurveRun` and `curve --type lpc|pd|ns`. All 7
Delphi `Tests.CycleCodim2` suites ported, plus positive cases it lacked,
every step mutation-tested; both `ccyc_*` baselines agree as curves;
MatCont's adaptive control, fast Morris-Lecar and electronic circuit
examples to their printed digits, except its PD and NS coefficients
(ours verified against the doubled orbit and closed forms instead). Also:
left null vectors by bordered LU (18x faster than the SVD), column slices
in the dense passes, and wasm timed (about native speed). Each step's
record is in `docs/m7-briefing.md`, "Progress".

**M8 done** (December 2026): automatic bifurcation diagrams. `Diagram`
(breadth first over an explicit queue, `step()` one continuation step at
a time, `current_branch()` for drawing it as it grows, `interrupt()`),
the tree in each branch's parent and origin with ids unique across it,
exact count budgets with the reason reported (the library reads no
clock), cycle branches from Hopf points as separately budgeted leaves,
`DiagramRun` and the harness's `diagram`. All 7 Delphi `Tests.Diagram`
suites ported, every step mutation-tested; both `diag*` baselines (the
same tree, four branches point for point, the cycle branch as a curve;
the fourth branch deliberately different, Delphi's having jumped); PP2's
whole diagram on its closed forms. Deviations from Delphi, each found by
a test: exact point budgets, equilibrium budgets counting equilibria
only, the depth limit reported only for new branch points, and a curve
reached from two different branch points traced once. Each step's record
is in `docs/m8-briefing.md`, "Progress".
**The plan's milestones are complete.**

**Examples and models** (December 2026, after M8 and its two follow-ups):
`examples/` with seven runnable programs covering the feature set (each
checked against the value known for it: the Brusselator's Hopf point and
l1 exactly, PP2's closed forms, MatCont's catalytic oscillator and fast
Morris-Lecar to their printed digits, the PP2 diagram's tree), `models/`
with the five Antimony models the README uses (every README command line
run against them), the README's Rust snippets (fragments nothing
compiled) replaced by a table of the examples plus one complete program
compiled as a doctest, and CI running the doctests and the examples.
