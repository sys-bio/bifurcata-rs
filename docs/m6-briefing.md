# M6 briefing - periodic orbits (Stage 4). Start here.

Written in December 2026, after M4, when the plan's Review was decided in
favour of periodic orbits. Read this, then `CLAUDE.md` ("Direction",
"Numerical facts"), then the plan's section 8
(`D:\Documents\rust\GUITest\docs\bifurcation-rust-plan.md`). The crate is a
reusable library for web and desktop (a separate project wraps it in a C
API): results as owned plain data, no threads, wasm must build.

## Goal

**M6: periodic orbits of equilibria's Hopf points, continued in one
parameter.** Specification Stage 4 (section 7):

- the collocation boundary value problem (Gauss-Legendre, m = 4 default,
  Lagrange basis on equally spaced local nodes, integral phase condition);
- continuation of cycle branches (a `DefiningSystem`), started at a located
  Hopf point (small-amplitude predictor from l1) or from a trajectory
  (fixed-step RK4 integration to a stable cycle);
- Floquet multipliers, and detection of folds of cycles (LPC), period
  doublings (PD), Neimark-Sacker points (NS) and branch points of cycles
  (BPC) from them;
- mesh adaptation inside the continuation loop (section 7.3);
- the structured factorisation ("condensation", section 7.4): not optional
  in the browser, where a dense LU of a 1300 x 1300 Jacobian per Newton
  iteration is far too slow;
- a `cycles` harness command and a `CycleRun` library entry point.

Out of scope, later milestones (to be added to the plan): **M7** = Stage 5,
the cycle codim-2 curves (LPC, PD, NS curves; `Tests.CycleCodim2`, the
`ccyc_*` baselines); **M8** = Stage 6, automatic diagrams. The
Neimark-Sacker coefficient (CH) stays deferred, as in Delphi, for want of a
reference value.

Exit criteria (proposed):

- `Tests.Collocation` (12 suites, 1,906 lines) ported, passing,
  mutation-tested.
- The 8 `cyc_*` baselines agree: kinds, counts and locations of cycle
  bifurcations to 6 s.f.; sampled points (period, uMin, uMax, state at the
  sampled phase) to 1e-6 where the mesh history matches (see risk 1).
- Independent targets where they exist: closed-form orbits (Delphi's tests
  have them), and MatCont manual periodic-orbit examples, transcribed from
  the manual as in M4 (candidates: section 7.7 "Adaptive control example",
  pp. 60-62; 8.3.5 period doubling, pp. 80-81; 8.4.4 fast Morris-Lecar
  fold of cycles, pp. 85-88). The copy fetched in M4 is the August 2019
  manual, https://webspace.science.uu.nl/~kouzn101/NBA/ManualMatcontAug2019.pdf
  (the PDF reads page by page with the Read tool's `pages` parameter).

## Read first (all read-only)

Delphi project: `D:\Documents\Embarcadero\Studio\Projects\Bifurcation_Delphi`

| What | Where |
|---|---|
| Spec: periodic orbits | `BifurcationSpec.md` section 7 (lines ~737-1256) |
| Discretisation, orbit system, continuation def, Hopf start, Floquet, trajectory seed, mesh adaptation | `src\Bifurcata.Collocation.pas` (2,732 lines; header comment lines 1-60 is the design) |
| Structured factorisation | `src\Bifurcata.Condensation.pas` (504) |
| Engine hooks for re-meshing and block structure | `src\Bifurcata.Continuation.pas` (`IAdaptiveMesh`, `IBlockStructured`, `AdaptMeshEvery`) |
| Harness `cycles` (`--seed hopf|trajectory`, `--seed-at`, `--max-points`) | `harness\bifurcata.dpr` (`cycles` usage ~264-300; the command itself further down) |
| Baseline recipes | `baselines\regen.bat` lines 42-57 and the `:cycles`, `:cyclesn`, `:cycseed`, `:cycstart` labels |
| Lessons | Delphi `CLAUDE.md` lines ~99-260 (numerical facts on cycles: trivial solution, in-loop adaptation, phase-condition jump, condensation, mesh independence of coefficients, Van der Pol's degenerate Hopf) |
| Tests | `tests\Bifurcata.Tests.Collocation.pas` (1,906 lines) |

## Tests to port (12 suites)

Gauss-Legendre rule; an orbit known in closed form; refinement improves the
answer (convergence order); continuing a periodic orbit; a cycle branch from
a located Hopf point; Floquet multipliers; cycle test functions; a fold of
cycles; mesh adaptation; a relaxation oscillator; re-meshing inside the
continuation; the structured factorisation.

## Baselines for M6

| File | Recipe (regen.bat) | Bifurcations |
|---|---|---|
| `cyc_selkov` | `cycles selkov --param v0 --range 0.02:1.2` (direction +) | none |
| `cyc_tyson` | `cycles tyson --param m --range 0:2` | none |
| `cyc_lorenz84` | `cycles lorenz84 --param F --range 0:4` | none |
| `cyc_goodwin` | `cycles goodwin --param p --range 1:60` | none (23 points, bound) |
| `cyc_MatCont_Manual_815_Chemical_Oscil` | `cycles ... --param q2 --range 0.08:2.2` | none |
| `cyc_rossler_traj` | `cycles rossler --param c --range 2:4 --seed trajectory`, 250 points | PD at c = 2.832445, doubled period 11.5396 |
| `cyc_morris_lecar` | `cycles morris_lecar --param Iapp --range 60:250 --max-points 400` | LPC at Iapp = 88.29325, period 135.39 |
| `cyc_pp2` | `cycles pp2 --param p1 --range 0:1 --start 0.33333333333333,2`, 200 points | none |

A cycle point in `bifurcata/1` carries `period`, `uMin`, `uMax`, and
`unstableDim` = -1 (no equilibrium spectrum); cycle bifurcations carry
`period`, `amplitude`, `trivialMultiplierError`, `multiplierDistance` in
`normalForm`. `CurvePoint` already has `u_min` / `u_max`; it needs `period`
(and the serialiser its fields). Rossler is only in Delphi's models folder,
which is where the baseline tests read models from.

## Decisions to make at the start

1. **One milestone, ordered steps** (recommended), as M4 had ten: Stage 4
   is large (the spec estimates 4,000 lines), but its parts only make sense
   together, and the baselines need adaptation on.
2. **The re-meshing hook.** The mesh is part of what x means, so the engine
   must let a system replace x and tau at an accepted point (every
   `adapt_mesh_every` points, default 3 as AUTO's NADAPT), then drop the
   secant, recompute the tangent and re-evaluate the test functions. Our
   `point_accepted(&self, x)` cannot change x. Recommend a separate trait
   method with a default of "no change", e.g.
   `fn adapt(&self, x: &[f64], tau: &[f64]) -> Option<(Vec<f64>, Vec<f64>)>`.
3. **The structured solve.** The engine and Newton factor the bordered
   Jacobian with our dense `Lu`. Recommend an optional trait method through
   which a system supplies its own factorisation of the (augmented) Jacobian
   (the block shape: 0, 1 or 2 trailing dense columns), with the dense LU as
   the fallback when a local block is singular, counted as in Delphi. Port
   Delphi's choice of condensing the ASSEMBLED matrix (assembly is under 1%
   of the cost), so the Jacobian code and its tests stay as they are.
4. **Floquet multipliers** through the variational system (Phi(0) = I, shape
   0) as Delphi does, reported with the trivial multiplier's error as an
   accuracy diagnostic. Check Delphi's notes on the accuracy limit of this
   route before porting (the spec mentions Fairgrieve-Gladwell as the sound
   route; read what was actually implemented).
5. **Trajectory seeding** needs an ODE integrator: fixed-step RK4 as in
   Delphi (pure Rust, deterministic, wasm-safe). Not a dependency.
6. **Library API**: `CycleRun` in `run.rs` (seed at a Hopf point or from a
   trajectory, then the branch), returning owned branches; the cycle's
   profile (node values on the mesh) available for plotting an orbit.
7. **Normal-form coefficients of cycle bifurcations.** Delphi computes a
   fold-of-cycles coefficient and a period-doubling coefficient; find out
   whether they belong to Stage 4 or 5 in Delphi's code before porting, and
   heed the mesh-independence lesson (CLAUDE.md: the LPC coefficient first
   came out proportional to NInt squared).

## Suggested order

1. Gauss rule, Lagrange basis, the square orbit system at fixed lambda;
   closed-form orbit and convergence-order suites.
2. The continuation defining system, Hopf start (predictor from l1), the
   continuation suite; cycle points in the types and the serialiser.
3. Floquet multipliers and the cycle test functions (LPC from the tangent;
   PD, NS, BPC from the multipliers with the trivial one removed); fold of
   cycles suite.
4. Mesh adaptation (plan / interpolate / adopt, re-solve with the collapse
   guard), the engine hook (decision 2); adaptation, relaxation oscillator
   and in-loop re-meshing suites.
5. Condensation and the solver hook (decision 3); its suite; timing on a
   native and a wasm build.
6. Trajectory seeding; `CycleRun`, the `cycles` command; the 8 baselines.
7. MatCont manual periodic-orbit examples, transcribed and tested.
8. README, the plan's table, CLAUDE.md.

## Risks and pitfalls already known

1. **Baselines depend on the mesh history.** In-loop adaptation re-meshes
   every 3 points, so point-for-point agreement needs the same adaptation
   decisions as Delphi. Expect bifurcation locations to match before
   sampled points do; compare locations first, as in M2.
2. **The trivial constant solution** satisfies the BVP exactly and is a
   strong attractor: a standalone solve that returns a collapsed orbit is a
   failure however cleanly it converged.
3. **The phase condition is not satisfied by its own reference** (the
   derivative jumps at mesh points): read a cycle residual block by block.
4. **`active_parameter_index` indexes the unknown vector**, not the model's
   parameters (Delphi bug: a node value was bounds-checked as the parameter).
5. **Coefficients on a collocation system: test mesh independence first.**
6. **An identically zero test function hangs the engine** (sign flips at
   random, a "bifurcation" at every point): remove the trivial multiplier
   and, on a curve, the critical one.
7. **Van der Pol's Hopf is degenerate** (a centre at mu = 0): the
   small-amplitude predictor cannot start it; trajectory seeding can.
8. **Performance in wasm** has not been measured for anything this size.
   Measure after step 5; Delphi found that once condensed, matrix copying
   and row scaling (stride) dominated, not the factorisation.
