//! Automatic bifurcation diagrams (specification section 8, Stage 6; M8),
//! ported check by check from the Delphi `Bifurcata.Tests.Diagram`.
//!
//! The transcritical is the right first test because its ENTIRE diagram is
//! known: du/dt = lambda u - u^2 has exactly two branches of equilibria,
//! u = 0 and u = lambda, crossing at the origin and nowhere else. A diagram
//! started on u = 0 must contain FOUR branches (two directions along each)
//! and then CLOSE: fewer means the switch failed, more means a branch was
//! traced twice (duplicate detection failed), and not closing means only a
//! budget stopped it. Duplicate detection is asserted by BREAKING it: with a
//! zero tolerance the same diagram must grow MORE branches, or a detector
//! that never fires would pass.

use bifurcata::continuation::ContinuationOptions;
use bifurcata::diagram::{Diagram, DiagramOptions, DiagramStatus};
use bifurcata::matrix::Matrix;
use bifurcata::problem::BifurcationProblem;
use bifurcata::test_problems::TranscriticalProblem;
use bifurcata::types::{BifurcationKind, Branch};

/// du/dt = lambda u - u^3: branches u = 0 and lambda = u^2 (Delphi's
/// `TPitchforkProblem2`). c11 = c22 = 0 at its branch point.
struct Pitchfork;

impl BifurcationProblem for Pitchfork {
    fn state_dim(&self) -> usize {
        1
    }
    fn parameter_count(&self) -> usize {
        1
    }
    fn residual(&self, u: &[f64], l: &[f64], r: &mut [f64]) {
        r[0] = l[0] * u[0] - u[0].powi(3);
    }
    fn jacobian(&self, u: &[f64], l: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(1, 1, &[l[0] - 3.0 * u[0] * u[0]]);
    }
}

fn options() -> ContinuationOptions {
    ContinuationOptions { parameter_min: -1.0, parameter_max: 1.0, max_points: 400, ..ContinuationOptions::default() }
}

/// A diagram started at u = 0, lambda = -0.5, run to the end.
fn diagram<'a>(problem: &'a dyn BifurcationProblem, dopts: DiagramOptions) -> Diagram<'a> {
    let mut d = Diagram::new(problem, &[-0.5], 0, &[0.0], options(), dopts).unwrap();
    d.run();
    d
}

/// The worst |residual of the closed form| over every child branch's points.
fn worst_on_children(branches: &[Branch], f: impl Fn(f64, f64) -> f64) -> f64 {
    branches.iter().filter(|b| b.parent_id.is_some()).flat_map(|b| b.points.iter()).map(|p| f(p.u[0], p.lambda[0]).abs()).fold(0.0, f64::max)
}

#[test]
fn the_transcritical_whose_whole_tree_is_known() {
    let d = diagram(&TranscriticalProblem, DiagramOptions::default());
    assert_eq!(d.status(), DiagramStatus::Complete, "the diagram CLOSES rather than running out of budget ({})", d.detail());
    let bs = d.branches();
    assert_eq!(bs.len(), 4, "exactly four branches: two directions along u = 0 and two along u = lambda");
    assert_eq!(bs.iter().filter(|b| b.parent_id.is_none()).count(), 2, "two are roots");
    assert_eq!(bs.iter().filter(|b| b.parent_id.is_some()).count(), 2, "and two are children of a branch point");
    // The children lie ON u = lambda: the whole content of the switch having
    // worked, checked against the closed form, not against the parent.
    let worst = worst_on_children(bs, |u, l| u - l);
    assert!(worst < 1e-8, "every point of both children satisfies u = lambda to {worst:.2e}");
    assert!(d.duplicates_skipped() > 0, "the branch point at the origin is rediscovered from a child and skipped ({} skipped)", d.duplicates_skipped());
    assert_eq!(d.deepest_reached(), 1);
}

#[test]
fn duplicate_detection_is_load_bearing() {
    // With the tolerance at zero nothing is ever recognised as visited: the
    // origin is switched at again from each child, and from their children,
    // until the depth limit stops it. If this came out at four as well, the
    // detector would not be what produced four above.
    let d = diagram(&TranscriticalProblem, DiagramOptions { duplicate_tolerance: 0.0, ..DiagramOptions::default() });
    assert!(d.branches().len() > 4, "with the tolerance at zero the diagram grows to {} branches instead of 4", d.branches().len());
    assert_eq!(d.duplicates_skipped(), 0, "and nothing is skipped");
    assert_eq!(d.status(), DiagramStatus::DepthReached, "and only the depth limit stops it ({})", d.detail());
}

#[test]
fn the_pitchfork_where_c11_and_c22_vanish() {
    let d = diagram(&Pitchfork, DiagramOptions::default());
    let bs = d.branches();
    assert!(bs.len() >= 3, "the diagram finds the parabola off the trivial branch ({} branches)", bs.len());
    let worst = worst_on_children(bs, |u, l| l - u * u);
    assert!(worst < 1e-8, "every child point satisfies lambda = u^2 to {worst:.2e}");
    assert_eq!(d.status(), DiagramStatus::Complete, "{}", d.detail());
}

#[test]
fn the_tree_links_resolve() {
    // Branch and bifurcation ids are unique across the diagram, and every
    // child's parent exists and holds the bifurcation it came from (the
    // engine numbers bifurcations per engine; the diagram continues the
    // count from one to the next).
    let d = diagram(&TranscriticalProblem, DiagramOptions::default());
    let bs = d.branches();
    let ids: Vec<usize> = bs.iter().map(|b| b.id).collect();
    assert_eq!(ids, (0..bs.len()).collect::<Vec<_>>(), "branch ids are 0, 1, 2, ... in the order traced");
    let mut bif_ids: Vec<usize> = bs.iter().flat_map(|b| b.bifurcations.iter().map(|i| i.id)).collect();
    let count = bif_ids.len();
    bif_ids.sort();
    bif_ids.dedup();
    assert_eq!(bif_ids.len(), count, "bifurcation ids are unique across the diagram");
    for b in bs.iter().filter(|b| b.parent_id.is_some()) {
        let parent = &bs[b.parent_id.unwrap()];
        let origin = parent.bifurcations.iter().find(|i| Some(i.id) == b.origin_bifurcation_id).expect("the origin bifurcation is on the parent");
        assert_eq!(origin.kind, BifurcationKind::BranchPoint);
        assert_eq!(origin.branch_id, parent.id);
    }
}

#[test]
fn stepping_gives_the_same_tree_as_running() {
    // Interruptibility must not change the result: step by step, looking at
    // the branch being traced after each step as a front end drawing it
    // would, the same tree as run().
    let run = diagram(&TranscriticalProblem, DiagramOptions::default());
    let problem = TranscriticalProblem;
    let mut stepped = Diagram::new(&problem, &[-0.5], 0, &[0.0], options(), DiagramOptions::default()).unwrap();
    let (mut steps, mut seen) = (0, 0);
    while stepped.step() == DiagramStatus::Running {
        steps += 1;
        if let Some(b) = stepped.current_branch() {
            seen = seen.max(b.points.len());
        }
    }
    assert!(steps > 10 && seen > 1, "it advanced a step at a time ({steps} steps, a branch seen growing to {seen} points)");
    assert_eq!(stepped.status(), run.status());
    assert_eq!(stepped.branches().len(), run.branches().len());
    for (a, b) in stepped.branches().iter().zip(run.branches()) {
        assert_eq!(a.points.len(), b.points.len());
        assert_eq!((a.parent_id, a.origin_bifurcation_id), (b.parent_id, b.origin_bifurcation_id));
        assert!(a.points.iter().zip(&b.points).all(|(p, q)| p.u == q.u && p.lambda == q.lambda), "branch {}: the same points", a.id);
    }
}

#[test]
fn the_depth_limit_is_exact() {
    // Depth 0 is the roots only, and says it stopped at the limit (there was
    // a branch point to follow); depth 1 is the transcritical's whole tree.
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_depth: 0, ..DiagramOptions::default() });
    assert_eq!(d.branches().len(), 2, "depth 0 gives the root branches only");
    assert_eq!(d.status(), DiagramStatus::DepthReached, "and reports the depth limit, not a closed diagram ({})", d.detail());
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_depth: 1, ..DiagramOptions::default() });
    assert_eq!((d.branches().len(), d.status()), (4, DiagramStatus::Complete), "depth 1 reaches the children, and the diagram closes");
}

/// Every branch of `a` equals the same branch of `b` point for point, over
/// `a`'s points (a branch cut short is a prefix of the whole one).
fn is_prefix_of(a: &[Branch], b: &[Branch]) {
    assert!(a.len() <= b.len());
    for (x, y) in a.iter().zip(b) {
        assert!(x.points.len() <= y.points.len(), "branch {}: {} points against {}", x.id, x.points.len(), y.points.len());
        assert_eq!((x.parent_id, x.origin_bifurcation_id), (y.parent_id, y.origin_bifurcation_id));
        assert!(x.points.iter().zip(&y.points).all(|(p, q)| p.u == q.u && p.lambda == q.lambda), "branch {}: the same points as far as it went", x.id);
    }
}

#[test]
fn the_branch_budget_is_enforced() {
    // Delphi's suite 4: a budget of 3 stops the transcritical's tree of four
    // and says so. Ours is exact (Delphi checked "at most 3").
    let whole = diagram(&TranscriticalProblem, DiagramOptions::default());
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_branches: Some(3), ..DiagramOptions::default() });
    assert_eq!(d.status(), DiagramStatus::BranchBudget, "a branch budget of 3 stops the run and says so ({})", d.detail());
    assert!(d.status().is_partial());
    assert_eq!(d.branches().len(), 3, "and it is honoured exactly");
    assert_eq!(d.queued(), 1, "the fourth branch is left waiting");
    is_prefix_of(d.branches(), whole.branches());
    assert_eq!(d.branches()[2].points.len(), whole.branches()[2].points.len(), "the last branch allowed runs to its own end");
    // A budget the tree fits in is not reported as reached.
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_branches: Some(4), ..DiagramOptions::default() });
    assert_eq!((d.branches().len(), d.status()), (4, DiagramStatus::Complete), "{}", d.detail());
    // Zero is none at all: not a failure to start.
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_branches: Some(0), ..DiagramOptions::default() });
    assert_eq!((d.branches().len(), d.status()), (0, DiagramStatus::BranchBudget), "{}", d.detail());
}

#[test]
fn the_point_budget_is_exact() {
    // The diagram never holds more points than the budget: the branch that
    // reaches it is cut there, kept, and is the start of the whole branch.
    let whole = diagram(&TranscriticalProblem, DiagramOptions::default());
    let first = whole.branches()[0].points.len();
    let all = whole.total_points();
    assert_eq!(all, whole.branches().iter().map(|b| b.points.len()).sum::<usize>());
    assert!(first > 10 && all > first + 10, "{first} points on the first branch, {all} in all");
    for budget in [1, 5, first, first + 1, first + 7, all - 1] {
        let d = diagram(&TranscriticalProblem, DiagramOptions { max_total_points: Some(budget), ..DiagramOptions::default() });
        assert_eq!(d.status(), DiagramStatus::PointBudget, "a budget of {budget}: {}", d.detail());
        let held: usize = d.branches().iter().map(|b| b.points.len()).sum();
        assert_eq!(held, budget, "a budget of {budget} points holds exactly that many");
        assert_eq!(d.total_points(), held);
        is_prefix_of(d.branches(), whole.branches());
    }
    // A budget the diagram fits in, with a point to spare.
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_total_points: Some(all + 1), ..DiagramOptions::default() });
    assert_eq!((d.status(), d.total_points()), (DiagramStatus::Complete, all), "{}", d.detail());
    let d = diagram(&TranscriticalProblem, DiagramOptions { max_total_points: Some(0), ..DiagramOptions::default() });
    assert_eq!((d.branches().len(), d.status()), (0, DiagramStatus::PointBudget), "{}", d.detail());
}

#[test]
fn no_budget_at_all() {
    // None is no limit: with duplicate detection broken only the depth stops
    // it, at the same tree as Delphi's generous defaults give.
    let unbounded = DiagramOptions { duplicate_tolerance: 0.0, max_branches: None, max_total_points: None, ..DiagramOptions::default() };
    let d = diagram(&TranscriticalProblem, unbounded);
    let defaults = diagram(&TranscriticalProblem, DiagramOptions { duplicate_tolerance: 0.0, ..DiagramOptions::default() });
    assert_eq!(d.status(), DiagramStatus::DepthReached, "{}", d.detail());
    assert_eq!(d.branches().len(), defaults.branches().len());
    assert_eq!(d.deepest_reached(), 3);
}

#[test]
fn interrupting_keeps_the_branch_being_traced() {
    // A caller with a time limit steps, looks at its clock and interrupts:
    // the branch being traced is kept as far as it got, nothing more starts.
    let whole = diagram(&TranscriticalProblem, DiagramOptions::default());
    let problem = TranscriticalProblem;
    let mut d = Diagram::new(&problem, &[-0.5], 0, &[0.0], options(), DiagramOptions::default()).unwrap();
    let target = whole.branches()[0].points.len() + 6;
    while d.branches().is_empty() || d.current_branch().map_or(0, |b| b.points.len()) < 6 {
        assert_eq!(d.step(), DiagramStatus::Running);
    }
    let seen = d.current_branch().unwrap().points.len();
    d.interrupt();
    assert_eq!(d.status(), DiagramStatus::Interrupted);
    assert!(d.status().is_partial());
    assert!(d.current_branch().is_none());
    assert_eq!(d.branches().len(), 2, "the finished root and the one being traced");
    assert_eq!(d.branches()[1].points.len(), seen, "kept as far as it got");
    assert_eq!(d.total_points(), target);
    is_prefix_of(d.branches(), whole.branches());
    assert_eq!(d.step(), DiagramStatus::Interrupted, "and stepping does nothing more");
    assert_eq!(d.branches().len(), 2);
    // Interrupting a diagram that has stopped leaves its status alone.
    let mut done = diagram(&TranscriticalProblem, DiagramOptions::default());
    done.interrupt();
    assert_eq!(done.status(), DiagramStatus::Complete);
    assert_eq!(done.branches().len(), 4);
}
