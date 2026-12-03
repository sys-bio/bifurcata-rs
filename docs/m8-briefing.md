# M8 briefing - automatic bifurcation diagrams (Stage 6). Start here.

Written in December 2026, after M7. Read this, then `CLAUDE.md`
("Direction", "Numerical facts"), then the plan's section 8
(`D:\Documents\rust\GUITest\docs\bifurcation-rust-plan.md`). The crate is a
reusable library for desktop and web front ends (a separate project wraps it
in a C API; `libroadrunner_nitro` vendors it): results as owned plain data,
no threads, wasm must build, every new trait method defaulted. websim was a
prototype; nothing here is for it.

## Goal

**M8: an automatic bifurcation diagram.** Specification section 8 (lines
~1257-1276), Delphi `Bifurcata.Diagram`: continue a branch; at every simple
branch point on it, switch and continue the emanating branch both ways;
repeat to a bounded depth. Optionally grow the branch of periodic orbits
from every Hopf point found (a leaf: nothing is switched at on it). The
result is a TREE of branches (each child with its parent and the
bifurcation it came from), and the four requirements of section 8 are real
constraints:

1. **Depth and budget limits**, enforced, with the reason a run stopped
   reported (closed, depth reached, branch budget, point budget, time).
2. **Duplicate detection**: a branch point found walking curve A is found
   again walking curve B, because they cross there. Without it PP2 grows 14
   branches and 1702 points and never closes; with it, 6 branches, 306
   points, closed (Delphi, measured).
3. **The tree preserved**: `Branch` already carries `parent_id` and
   `origin_bifurcation_id`, and `bifurcata/1` already writes them; bifurcation
   ids must be unique across the whole diagram for the links to mean
   anything.
4. **Interruptible**: an explicit queue, not the call stack; `step()`
   advances ONE continuation step, so a front end can draw the diagram as it
   grows and stop it at any time.

Plus the harness `diagram` command and a library entry point.

Our starting point: M3's `EquilibriumRun::run_switching` is the one-level
version (switch at every branch point of the root branches, no recursion,
no duplicate detection); `branch_switch::BranchSwitcher` does the switch;
M6's `start_cycle_branch_at_hopf` and the engine's `initialise_with_tangent`
grow a cycle branch from a Hopf point.

## Read first (all read-only)

Delphi project: `D:\Documents\Embarcadero\Studio\Projects\Bifurcation_Delphi`

| What | Where |
|---|---|
| Spec | `BifurcationSpec.md` section 8 (lines ~1257-1276) |
| The diagram | `src\Bifurcata.Diagram.pas` (928 lines; the header, lines 1-80, is the design: budgets, duplicates, breadth first, cycles as leaves) |
| Tests | `tests\Bifurcata.Tests.Diagram.pas` (423 lines, 7 suites) |
| Lessons | Delphi `CLAUDE.md`, "The automatic diagram" (lines ~325-400): duplicate detection measured, breadth first, `Step` and `CurrentBranch` for drawing while it grows |
| Harness | `harness\bifurcata.dpr`, `diagram` usage (~349-376): `--depth`, `--max-branches`, `--max-total-points`, `--max-seconds`, `--cycles`, `--dup-tol` |
| Baseline recipes | `baselines\regen.bat`, `:diagram` and `:diagramc` (~176-220) |

## Tests to port (7 suites)

1. the transcritical, whose whole tree is known (u = 0 and u = lambda: four
   branches, two roots and two children of the branch point, closed; a
   duplicate is skipped);
2. duplicate detection is load-bearing (asserted by BREAKING it: tolerance 0
   gives more branches);
3. the pitchfork (c11 = c22 = 0 at its branch point);
4. the budgets are enforced (branches; depth);
5. the cycle branch a Hopf point spawns (its period 2 pi at the start, its
   parent and origin set);
6. cycles asked for but not supplied (reported, not silently dropped; may
   not apply if the Rust API makes it impossible by construction);
7. cycles are budgeted apart from equilibria (a zero cycle budget grows no
   cycle branch and leaves the equilibria alone).

## Baselines for M8

| File | Recipe (regen.bat) | Content |
|---|---|---|
| `diag_pp2` | `diagram pp2 --param p1 --range 0:1 --start 0,0 --depth 3` | 6 branches (2 roots on the trivial branch, 2 children at BP 0.6, 2 at BP 0.8219), 306 points, closed; 11 bifurcations including the BP at 0.6 found three times (0.600000002, 0.6000001, 0.5999978), the fold at 0.8329293 and the Hopf at 0.6715938 |
| `diagc_pp2` | the same with `--cycles` | the same 6 plus one cycle branch from the Hopf point, 200 points (the cycle point cap), p1 0.6716 -> 0.6896 |

Bifurcations sit in a top-level `bifurcations` list with `branchId`. The
equilibrium branches should match point for point (M3's PP2 switching
did); the cycle branch starts differently (ours AT the Hopf point, AUTO's
way, since M6), so compare it as a curve, as the M6 cycle baselines are.

## Decisions to make at the start

All eight accepted by the user in December 2026 as recommended (decision 2
after discussion: count budgets in the library, time left to the caller,
who steps the diagram; the harness keeps `--max-seconds` with its own
clock).

1. **Scope.** Delphi's: recursion over equilibria at simple branch points;
   cycle branches from Hopf points as leaves, opt-in and separately
   budgeted. Not: switching at branch points of cycles or period doublings
   (nothing in the library does that yet), nor launching codim-2 curves
   from the diagram's folds and Hopf points (a natural later extension).
   Recommend Delphi's scope.
2. **The time budget.** `std::time::Instant` panics in wasm, and the crate
   avoids it. Recommend count budgets (branches, points, cycle branches,
   cycle points, depth) in the library, time left to the caller, who steps
   the diagram and can stop between any two steps; the harness implements
   `--max-seconds` with its own clock (native). Alternative: an injected
   clock callback.
3. **API and ownership.** A `Diagram` that holds an engine across calls
   must own the systems it traces (an equilibrium curve per root, a
   `PeriodicOrbitCurve` per cycle task). `ContinuationEngine<S>` already
   takes its system by value; recommend boxed systems
   (`impl DefiningSystem for Box<dyn DefiningSystem>`, as `&T` has), the
   problem held as `&dyn BifurcationProblem`. `step() -> DiagramStatus`,
   `run()`, `branches()` (owned), `current_branch()` (for drawing as it
   grows), counters; plus a `DiagramRun` in `run.rs` returning a `RunResult`
   like the other runs, for the harness and the C API.
4. **Order.** Breadth first (a queue), as Delphi: with budgets that can
   stop the run at any moment, it spends them evenly instead of pouring
   everything down one arm.
5. **Duplicate detection.** Delphi's: a branch point is not switched at if
   it is within a relative componentwise tolerance (default 1e-4) of one
   already switched at; a linear scan (diagrams are small). Recommend as
   Delphi, tested by breaking it.
6. **Ids.** Branch ids and bifurcation ids unique across the diagram
   (renumbered as branches are added), so `parent_id` and
   `origin_bifurcation_id` resolve.
7. **Cycles from a Hopf point.** M6's start (AT the Hopf point, one
   branch, no direction probe), not Delphi's probe; the cycle branch's own
   point cap, step and mesh options as Delphi's (`CycleMaxPointsPerBranch`
   200, `CycleMaxStep`, intervals, collocation points).
8. **`run_switching`.** Keep it (one level, its own tests and baseline), or
   re-express it as a diagram of depth 1 without duplicate detection.
   Recommend keeping it, unless the diagram makes it redundant at no cost to
   its baseline.

## Suggested order

1. Owned systems for the engine (decision 3); the diagram's queue, tasks,
   ids and the equilibrium recursion with duplicate detection; suites 1-3
   (transcritical, duplicates by breaking, pitchfork).
2. Budgets and status (decision 2), `step()`/`current_branch()`
   interruptibility; suite 4; a test that stepping and running give the
   same tree.
3. Cycle leaves at Hopf points, separately budgeted; suites 5-7.
4. `DiagramRun`, the harness `diagram` command (`--depth`,
   `--max-branches`, `--max-total-points`, `--max-seconds`, `--cycles`,
   `--dup-tol`, `--intervals`, `--coll-points`); the two baselines.
5. Independent checks beyond Delphi's: PP2's closed forms (every branch of
   the diagram on its known curve; the branch points, fold and Hopf at their
   closed-form values), and a model with a richer tree.
6. README, the plan's table, CLAUDE.md.

## Risks and pitfalls already known

1. **Duplicate tolerance.** PP2's BP at 0.6 is located 5e-6 apart from three
   directions; distinct bifurcations are orders of magnitude further apart.
   Too tight re-explores (and never closes), too loose merges genuinely
   different points. Keep Delphi's 1e-4 and test both failure modes.
2. **Switching quality on children.** The M3/M4 lesson: PP2's child branch
   once stayed on its curve by luck, and the engine's branch-point tangent
   rule (opt-in, equilibria only) exists because of it. A diagram switches at
   many more points than one run does: watch for a child jumping branches,
   and check every branch against a closed form where one exists.
3. **Ids.** The engine numbers bifurcations per engine; repeated ids make the
   parent links ambiguous (Delphi made its engine's next id settable).
4. **Interruptibility must not change results**: stepping by hand and
   running to completion must give the same tree.
5. **Budgets reported, not inferred**: which limit stopped a run is part of
   the result (exit 1 in the harness, as a bound, not an error).
6. **Cycle branches are expensive**: hundreds of times an equilibrium
   branch; they get their own budgets so one cannot fill the diagram.
7. **Borrowing**: an interruptible struct that holds engines over systems it
   also owns is self-referential if done with references; owned (boxed)
   systems avoid it (decision 3).
8. **wasm**: no `Instant` in the library (decision 2).

## Progress

One entry per step, written when the step ends: what was done, what it was
checked against (with the numbers), and what was left open. The detail of
each finding is in `CLAUDE.md` ("Numerical facts") and the step's commit.

**Step 1** (commit 5159ee3). `src/diagram.rs`: `Diagram` with a breadth-first
queue of tasks, `step()` one continuation step at a time, `run()`,
`branches()`, `current_branch()`; `DiagramOptions` (depth, branch and point
budgets, duplicate tolerance, switch step); duplicate detection on the
branch points switched at; branch and bifurcation ids unique across the
diagram. Engines own their systems through a new `Rc<T>` forwarding of
`DefiningSystem` (decision 3). Tests (`tests/diagram.rs`): Delphi's
transcritical (4 branches, children on u = lambda to 1e-8, closed, the
origin's rediscovery skipped), duplicate detection by breaking it (tolerance
0: more branches, only the depth limit stops it), the pitchfork (children on
lambda = u^2 to 1e-8); and new ones: the tree's links resolve, stepping
gives the same tree as running, the depth limit is exact. One deviation
from Delphi, found by the depth test: a branch point already explored at
the depth limit no longer makes a closed diagram report "depth reached". 9
mutations, all caught. Open: budgets (step 2), cycles (step 3).

**Step 2** (commit 34c036b). Budgets and status. The branch budget exact (a
budget of 3 on the transcritical's tree of four: 3 branches, the fourth
left queued, the third run to its own end; 4 fits and reports Complete;
0 gives no branches and BranchBudget, not Failed). The point budget made
EXACT, a deviation from Delphi (which counted finished branches only, so
the branch being traced overshot): budgets of 1, 5, the first branch's
length, one and seven past it, and one short of the whole all hold exactly
that many points, every branch a prefix of the unbounded run's; one to
spare reports Complete. `interrupt()` for the caller's time limit: keeps
the branch being traced as far as it got, nothing more starts, a stopped
diagram's status is left alone; new status `Interrupted` (partial).
`queued()` for a front end's progress display. No budget at all (None)
stops only at the depth limit. Tests (`tests/diagram.rs`, 4 new, 10 in
all): Delphi's suite 4 (its depth half was already in step 1). 10
mutations, all caught. Open: cycles (step 3); the harness's
`--max-seconds` (step 4).

**Step 3** (commit a06c494). Cycle branches from Hopf points, opt-in
(`follow_cycles`), as leaves on their own budgets: `max_cycle_branches`
(counted when queued), `max_cycle_points` (exact), and per branch
`cycle_max_points_per_branch`, `cycle_max_step`, the mesh (Delphi's
defaults: 4, 4000, 200, 0, 20 x 4). Started AT the Hopf point (decision
7). Two deviations: the equilibrium budgets count equilibria only (Delphi's
point budget counted cycles too, which is what separate budgets were meant
to prevent), and an equilibrium budget lets queued cycle branches run. New
status `CycleBudget`, outranked by the depth limit and the equilibrium
budgets; `cycle_branch_ids()`, `cycle_points()`, `cycle_failures()`,
`current_is_cycle()`. Tests: Delphi's suites 5 and 7 on the Brusselator
(one cycle branch hanging off the Hopf point at B = 2 to 1e-6, its first
period 2 pi to 1e-8 where Delphi allowed 1e-3, every orbit at B > 2,
supercritical), suite 6 recast (it cannot happen here: the diagram holds
the problem; cycles not asked for leave the equilibria unchanged), and new
ones: an RK4 integration of every seventh orbit closes over its period to
1e-6; the cycle point budget exact (10 points, a prefix of the whole
branch); an equilibrium point budget the equilibria fit in is not used up
by cycles; a branch budget of 1 leaves the queued cycle branch to run; a
richer tree (`BrusselatorWithExchange`: the Brusselator plus a decoupled
transcritical) with a cycle branch off a child at depth 2 on w = B - 2.5
to 1e-8, and the depth limit outranking a cycle budget. 17 tests in all.
14 mutations: 12 caught; 2 are guards no model here reaches (Hopf
deduplication, as Delphi's; cycle branches not harvested), recorded in
CLAUDE.md. Open: `DiagramRun`, the harness and the baselines (step 4).

**Step 4** (commit 1c8c591). `DiagramRun` in `run.rs` (`run`, `run_until`
with the caller's stop, `start`/`finish` around the caller's own
stepping) returning a `RunResult` like the other runs; the harness's
`diagram` command (`--depth`, `--max-branches n|none`,
`--max-total-points n|none`, `--max-seconds` on the harness's own clock,
`--dup-tol`, `--cycles` with `--intervals`/`--coll-points`; the run options
otherwise; Delphi's exit codes: 0 closed or depth, 1 a budget, "timeBudget"
for the clock). Both baselines pass (`tests/baselines.rs`,
`diagram_baselines_match_delphi`): the tree's shape exactly; branches 0,
1, 2, 4 point for point to 6e-12; branch 3 deliberately different
(Delphi's jumped onto the trivial branch, the M3 finding; ours on the
fish-only closed form to 1e-8 into negative fish, ending at the point
limit: 871 points to Delphi's 306, both closed); branch 5 the same curve
with a different first step (on fish = 1/p4 to 1e-8, its BP and Hopf by
location); the cycle branch 197 points within 1.3e-6 as a curve. Found on
the way: the engine's `initialise` never checks its correction, so a start
with no equilibrium "started" two one-point branches and the diagram said
"complete"; the diagram now drops a branch that fails without leaving its
first point (reason recorded), so that is `Failed` (an engine fix is left
as a follow-up). Branches the diagram cuts short are marked `userAborted`.
Tests: 3 new for `DiagramRun` (exit codes and messages, the stop, no
start), 20 in `tests/diagram.rs`; the harness checked by hand (budget exit
1, a 0.05 s limit gives timeBudget with the cut cycle branch kept, `none`
budgets, diagram options refused by the other commands and vice versa). 9
mutations, all caught. Open: step 5's independent checks (PP2's closed
forms on every branch, which this step's baseline test already does for
branches 3 and 5) and step 6's docs.

**Step 5** (commit 4b7fc4d). Independent checks, which found a gap Delphi
has. (1) PP2's whole diagram, hand-coded (no Antimony), on its closed
forms derived in the test: each branch on one of the three curves to
1e-8, each curve traced both ways once, every bifurcation at its
closed-form place to 5e-8 (both BPs from both sides, NS0 0.4, the fold,
the Hopf with omega to 1e-7, the fish-only curve's neutral saddles by a
vanishing trace), the cycle branch's first period 2 pi / omega to 1e-6.
(2) Richer trees: two decoupled transcriticals (four curves, three
levels) showed one curve reached from two different branch points traced
twice (10 branches for 8; Delphi's behaviour, invisible to point
detection). New: `skip_retraced` (default on; harness `--retrace` for
Delphi's): a branch about to leave branch point B is skipped when a traced
branch, not its sibling, has located B with its tangent there closer to
this branch's way off B than to the parent's. A first, geometric version
(start near a traced chord) failed on the curved variant (a parabola met
from two branch points, the last curve curved): chord sag at default
steps; located tangents are exact. Curved model: 8 branches for Delphi's
14; still 8 with copies of a branch point located only to 1e-4. A shallow
crossing (16.7 degrees) is not taken for the same curve, and showed that
the ENGINE jumps branches at crossings below its 30-degree step
acceptance (recorded; the test uses 10 degrees). 24 tests in
`tests/diagram.rs`; mutations: 9 on the final check, 6 caught after the
coarse-location test was added; the sibling exclusion, the kind filter
and the cycle filter are guards no model reaches, and a looser match
radius is not pinned (recorded in CLAUDE.md). PP2's baselines unchanged.
Open: step 6 (README, the plan's table, CLAUDE.md).

**Step 6** (commit d11b67f). README: the automatic diagram among what the
library does (duplicates both ways, the budgets, stepping), the `diagram`
command and its options, exit code 1 for a budget, a Rust example
(`DiagramRun`, and stepping a `Diagram` yourself), the agreement with
Delphi's two diagrams and PP2's closed forms; under "Not yet", the
diagram's reach (no curves launched from it, no switching on cycle
branches) and branch-jumping at shallow crossings. The plan (websim
`docs/bifurcation-rust-plan.md`): the module table (`cycle_codim2`,
`diagram`, the harness's `diagram`), `Tests.Diagram` in the test table,
the `diag*` baselines, and the M8 row marked done. CLAUDE.md: M8 done,
the plan's milestones complete, the next work left to the user with the
follow-ups listed. M8 is complete.

## Follow-ups

The two engine problems M8 found, worked on after the milestone.

**Follow-up 1** (commit 1a09a4d): the engine's `initialise` now refuses a
start it cannot correct onto the curve. It ignored the correction's
outcome (Delphi's design), so a start with no equilibrium near it began a
branch of one point that was not a solution. The criterion is the scaled
residual after the correction, refused above sqrt(tol_residual) (the
corrector's own looser acceptance); and the correction is now scaled by
DG's row norms like every later step (unscaled, a start on the curve to
rounding in a model with rates of 1e12 read 4e-4). Tried first: refusing
whenever Newton did not converge, which failed the two cycle-curve
baselines' starts (scaled residuals 4e-10 and 8e-6 unscaled); with the
scaling those now pass strictly too, so the margin is kept as a guard (its
mutation survives). Every baseline unchanged. The diagram's step-4
workaround (dropping one-point branches that failed at once) removed; a
diagram whose roots will not start now reports the engine's reason. Tests:
two new in `tests/continuation.rs` (a start with no equilibrium refused,
and `EquilibriumRun` returning no start; a start 5% off still corrected),
the diagram's no-start test updated. 3 mutations on the full suite with
`antimony`: 2 caught, the margin survives (recorded).

**Follow-up 2** (this commit): branch-jumping at crossings. Step 5's
diagnosis ("the engine cannot tell apart branches crossing below its
30-degree acceptance") was wrong. Traced step by step: the child's first
step lands ON the branch point (within 1e-9; the residual is quadratic
there, so the corrector stops on neither curve), the tangent there comes
from an ill-conditioned solve and swings towards the other branch (11
degrees in the case found), and the next step leaves along it. The
engine's M4 branch-point rule (tangent continuity through the point) is
meant for exactly this and had two gaps: for ONE state its
two-dimensional-null-space test compared DG's only singular value with
itself and never fired; and its turn bar (10 degrees) is above the
largest swing a crossing under 10 degrees can produce. (Follow-up 1's
scaled start correction had hidden the found case by luck: the landing
moved by 1e-9.) A sweep of 120 starts landing within 3e-8 of the
crossing, offsets and tangents perturbed: 2, 6 and 20 jumps at 45, 16.7
and 5.7 degrees for one state, 4 and 16 at 16.7 and 5.7 for two. Fixed:
turn bar 1 degree; the null-space test is DG's smallest singular value
COLLAPSED against the previous point's (1e-2), and for two or more rows
also tiny against DG's largest (M4's 1e-4). Tried and dropped on the way:
the lower bar alone (Morris-Lecar and Tyson moved: badly scaled, their
small singular value is small everywhere), and equilibrating DG (it hid
PP2's branch point, where a row of DG vanishes). Also needed: the rule
kept out of location trials (PP2's branch point was located 7.5e-8 off),
and the tangent recorded at a located branch point taken through the
rule (the diagram's retrace check traced the curved model's curves twice
without it). Every baseline unchanged; all 1440 probe starts and the
regression test's 720 stay on their branch; the shallow-crossing diagram
test back at the default 30 degrees; the pitchfork test exempts the one
point accepted at its crossing (6e-6 off the parabola, within tolerance
of the equations). README's "branches crossing at a shallow angle"
caveat removed. 7 mutations on the full suite with `antimony`, 6 caught
(no collapse test: Morris-Lecar and Tyson's baselines; the collapse bar at
1e-4: PP2's diagram and switching tests; the old turn bar or the n = 1
test against itself: the sweep; the rule in location trials: PP2's closed
form; the arrival tangent unruled: the curved diagram). M4's tiny-against-
the-largest test survives: the collapse test alone covers every case here;
kept as a guard for two or more rows.
