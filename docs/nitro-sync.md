# Syncing libroadrunner_nitro's copy of bifurcata

Written in December 2026, at upstream commit `346f088`, for whoever next
syncs `D:\Documents\Rust\libroadrunner_nitro\crates\bifurcata`. Nothing in
nitro was changed in writing it; the facts about nitro below were read from
its repository at commit `4980132`.

## Where nitro stands

- **Its copy is upstream `b9bcbb2`, the end of M3** (equilibria, folds,
  branch points and Hopf points with their normal forms, branch switching).
  The only differences from upstream at that commit: `lib.rs` drops
  `#[cfg(feature = "antimony")] pub mod antimony;`, `Cargo.toml` drops the
  `antimony` feature and its `websim-model` dependency, `LICENSE` (MIT) is
  added, and `src/antimony.rs`, `src/bin/` and the tests that need Antimony
  (`baselines`, `lab2`, `pp2`) are left out. `crates/UPSTREAM` records this.
- **How it uses the crate.** `src/rr/bif.rs` implements
  `BifurcationProblem` over nitro's engine (reduced system, exact Jacobian,
  parameters and conserved totals `_CSUMk`), runs `EquilibriumRun::run` or
  `run_switching` in one call, and copies the `RunResult` into its own owned
  `BifDiagram`. `capi/src/bif.rs` and `capi/include/rrc_bif.h` expose that as
  about 20 `bif*` functions (one-shot `bifRun` returning a result handle,
  accessors, `bifGetJSON`); every entry point already goes through
  `api::run`, which catches panics. Python: `python/roadrunner_nitro/
  bifurcation.py`. Tests: `tests/bif.rs`, `tests/test_bifurcation.py`, the C
  example `capi/examples/bif.c`.

## What upstream has added since

| Milestone | What | Module | Entry point |
|---|---|---|---|
| M4 | Fold and Hopf curves in two parameters; cusp, Bogdanov-Takens, zero-Hopf, generalised Hopf, double Hopf on them, with coefficients; switching between the curves at ZH and BT | `codim2.rs` | `run::CurveRun` |
| M6 | Periodic orbits by collocation, from a Hopf point or a simulated trajectory; Floquet multipliers; folds, period doublings, Neimark-Sacker and branch points of cycles; mesh adaptation; condensation | `collocation.rs`, `condensation.rs` | `run::CycleRun` |
| M7 | Fold-of-cycles, period-doubling and Neimark-Sacker curves in two parameters, their codimension-2 points and coefficients | `cycle_codim2.rs` | `run::CycleCurveRun` |
| M8 | The automatic bifurcation diagram (switching at every branch point to a depth, cycles from Hopf points, budgets, steppable) | `diagram.rs` | `run::DiagramRun`, `diagram::Diagram` |
| Follow-ups | `initialise` refuses a start it cannot correct; the branch-point tangent rule fixed for one-state problems and shallow crossings | `continuation.rs` | |

Each milestone's record is in `docs/m4-briefing.md` to `docs/m8-briefing.md`
and in `CLAUDE.md` ("Numerical facts").

## Step 1: re-copy the crate

From upstream at `346f088` (or later):

- **`src/`**: everything except `src/antimony.rs` and `src/bin/`. New files:
  `codim2.rs`, `collocation.rs`, `condensation.rs`, `cycle_codim2.rs`,
  `diagram.rs`.
- **`src/lib.rs`**: remove the two `antimony` lines, as now. It also ends with
  a `ReadmeDoctests` item (`#[cfg(doctest)]`, `include_str!("../README.md")`)
  that compiles the README's one Rust block as a doctest. Keep it if
  upstream's `README.md` is copied too (its block is self-contained); delete
  it otherwise.
- **`tests/`**: everything except `baselines.rs`, `lab2.rs` and `pp2.rs` (they
  need the `antimony` feature; nitro's `tests/bif.rs` checks PP2's closed
  forms through its own models). New files, none needing model files:
  `codim2.rs`, `collocation.rs`, `cycle_codim2.rs`, `diagram.rs`,
  `matcont.rs`, `matcont_cycles.rs`. Two existing ones have changed too
  (`continuation.rs`, `stage0.rs`): copy them over.
- **`examples/`**: optional. If copied, leave out `examples/antimony.rs`.
- **`models/`, `docs/`**: not needed.
- **`Cargo.toml`**: keep nitro's. The dependencies have not changed (faer
  0.24 without default features, serde_json 1.0.151 with `preserve_order`
  and `float_roundtrip`). Upstream's new `[[example]] antimony` and
  `[profile.*]` sections are not wanted (see step 2).
- **`crates/UPSTREAM`**: the new commit, and the same "left out" line.

## Step 2: optimise the crate in dev builds

Upstream builds itself at `opt-level = 2` even in debug: the cycle code
factors matrices of a few hundred rows thousands of times, and its tests
took 80 to 90 s unoptimised against under a second optimised. In nitro's
workspace a member's `[profile]` is ignored, so add to nitro's root
`Cargo.toml`:

```toml
[profile.dev.package.bifurcata]
opt-level = 2
```

(nitro's release profile is already `opt-level = 3`.)

## Step 3: what changes for nitro's existing code

**Nothing has to change to compile.**

- `EquilibriumRun` and `RunResult` are unchanged.
- `ContinuationOptions` has new fields; nitro builds it with
  `..Default::default()`.
- `BifurcationProblem` has two new methods, both with defaults:
  `jacobian_directional_derivative` and `jacobian_parameter_derivative`. They
  give the derivatives of the Jacobian, which the cycle curves (M7) need. The
  defaults take one central difference of `jacobian`, so with nitro's exact
  Jacobian they are accurate to the step squared. Override them only if the
  engine can give them analytically.
- `BifurcationKind` has new variants (the codimension-2 and cycle kinds,
  including `Chenciner`). nitro only uses `as_str`, `abbreviation` and a
  comparison with `None`.
- `CurvePoint` has a new field, `mesh` (it is built with `Default`).

**Behaviour that nitro's tests may notice:**

1. **A start that cannot be corrected onto the curve is now an error**
   (follow-up 1). Before, `initialise` ignored the correction's outcome, so
   such a start began a branch of one point that was not a steady state, and
   the run ended with exit code 2. Now `EquilibriumRun::run` returns `Err`,
   and `bifRun` returns NULL with the reason in `getLastError`. The header's
   "exit code 2 when the continuation failed" still holds for failures after
   the start. nitro starts from its own steady-state solve, so this should
   only show on a bad start.
2. **Steps through branch points** (M4, extended in follow-up 2). A branch
   continued through a branch point now keeps to its own curve where it
   could jump onto the crossing one. A step can now be accepted ON the
   crossing (within about a hundredth of a step), a point that satisfies the
   equations to tolerance. Points and located branch points near crossings
   can move in their last digits. The baselines upstream did not move.
3. **`run_switching` still numbers bifurcations per branch** (each child's
   from 0), so nitro's remapping of `origin_bifurcation_id` in
   `RoadRunner::bifurcation` is still needed. `DiagramRun` numbers them
   uniquely across the diagram (the remapping is harmless there).

## Step 4 (when wanted): the new analyses through the C API

Each new run follows nitro's existing pattern: a one-shot call that takes
nitro's `Problem` as `&dyn BifurcationProblem` and returns a `RunResult` to
copy out.

| C function (suggested) | Upstream | Inputs beyond `bifRun`'s | What the result adds |
|---|---|---|---|
| `bifRunCurve` | `CurveRun` (`find_seed` then `run_from` to start from a chosen point) | a second parameter; fold or Hopf; switch at ZH/BT | two active parameters per point; CP, BT, ZH, GH, HH with coefficients (`c`, `a`, `b`, `l1`, `omega`, ...) |
| `bifRunCycles` | `CycleRun` | mesh (`intervals` 20, `collPoints` 4); seed: Hopf point or trajectory | per point the period and each state's min and max over the orbit; LPC, PD, NS, BPC with `b`, `c`, `d` |
| `bifRunCycleCurve` | `CycleCurveRun` | the cycle run's inputs, a second parameter, `lpc`, `pd` or `ns` | as `bifRunCurve`, for cycles; LPPD, LPNS, PDNS, NSNS, R1-R4, CPC, GPD, CH |
| `bifRunDiagram` | `DiagramRun` | depth, branch and point budgets, cycles on/off with their budgets, a time limit | a tree (parent and origin per branch, as now); which branches are cycles (`Diagram::cycle_branch_ids`); why it stopped (`meta.message`, exit 1 for a budget) |

`BifDiagram` would need widening for these: a second parameter column for
the two-parameter curves; per point the period and per-state minimum and
maximum for cycle branches; and a branch kind (equilibria or cycles).
`bifGetJSON` already carries all of it unchanged, through
`run_to_json_string`.

**Two pitfalls when copying cycle points out:**

- A cycle point's `unstable_dim` is 0 because it is not computed (the
  stability of an orbit is its Floquet multipliers, not the spectrum at one
  point of it). nitro's branch matrix puts that count in its last column,
  where 0 reads as "stable". Report it as unknown (or leave the column out)
  for cycle branches.
- A cycle point's `eigenvalues` is empty, and its `u` is the orbit's state
  at one phase, which moves along the branch: plot `u_min` and `u_max`, or
  the period.

**A time limit** in a one-shot call: `DiagramRun::run_until(stop)` asks
`stop` before every continuation step and interrupts the diagram when it
says yes, keeping the branch being traced. nitro is native, so the closure
can read `std::time::Instant`. The library itself reads no clock.

## Not possible as a one-shot call: stepping from C

Drawing a diagram as it grows, or stepping and interrupting it from C, needs
a handle that lives across calls. Today the upstream types borrow the
problem (`Diagram<'a>` holds `&'a dyn BifurcationProblem`), and nitro's
`Problem` borrows the `RoadRunner` instance's compiled model. Both would
have to change: upstream, variants of `Diagram` (and of stepping a
`ContinuationEngine`) that own their problem; in nitro, a problem that owns
a copy of the model. The upstream half is small and can be added on
request. Until then, a one-shot call with a C callback inside `run_until`'s
`stop` gives progress reports and cancellation within a call.

## Checks after the sync

- `cargo test -p bifurcata` (after step 2), and `cargo clippy -p bifurcata`.
- nitro's own: `tests/bif.rs`, `tests/test_bifurcation.py`, and
  `capi/examples/bif.c`.
- If any result moved, compare it with the closed forms in nitro's
  `tests/bif.rs` before suspecting the sync: upstream's equilibria near
  branch points changed by design (step 3, item 2).
