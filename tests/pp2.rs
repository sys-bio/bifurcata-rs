//! PP2, AUTO-07p's predator–prey demo (`demos/pp2`), whose first three
//! equilibrium branches are solvable in closed form — a target known
//! independently of any discretisation (the Delphi CLAUDE.md, "PP2 is the
//! closed-form model"):
//!
//! ```text
//! trivial branch      BP  p1 = (p2/p3)            = 0.6
//!                     NS0 p1 = (p2 − 1)/p3        = 0.4  (a neutral saddle, NOT a Hopf)
//! fish-only branch    BP  p1 = (2/3)/(1 − e^(−5/3)) = 0.821904345374
//!                     LP                          = 0.832929322234
//!                     BP  p1 = p2/p3              = 0.6  (crossing the trivial branch)
//! coexistence branch  H   p1 = 0.671593847479, ω = 0.604782221942
//! ```
//!
//! The trivial branch's Jacobian is diag(p2 − p1 p3, −1); on the fish-only
//! branch sharks = 0 leaves a scalar equation; on the coexistence branch fish
//! is pinned at 1/p4. Each branch is started explicitly, as the Delphi
//! `regen.bat` did: switching between them is M3. The fish-only branch passes
//! through (1, 0) at p1 = 0.
#![cfg(feature = "antimony")]

use bifurcata::antimony::AntimonyProblem;
use bifurcata::continuation::ContinuationOptions;
use bifurcata::run::EquilibriumRun;
use bifurcata::types::*;

const PP2: &str = "
model pp2
    -> fish;    p2*fish*(1 - fish) - fish*sharks - p1*(1 - exp(-p3*fish));
    -> sharks;  -sharks + p4*fish*sharks;
    p1 = 0;
    p2 = 3;
    p3 = 5;
    p4 = 3;
    fish   = 0;
    sharks = 0;
end";

/// The bifurcations on the branches from `u0` at p1 = 0, both directions, with
/// the model's own [bifurcation] settings (ds 0.01, dsMax 0.02, 600 steps).
fn bifurcations_from(u0: &[f64]) -> Vec<BifurcationInfo> {
    let problem = AntimonyProblem::parse(PP2).unwrap();
    let options = ContinuationOptions { initial_step: 0.01, max_step: 0.02, max_points: 600, parameter_min: 0.0, parameter_max: 1.0, ..Default::default() };
    let run = EquilibriumRun {
        problem: &problem,
        model_name: "pp2".into(),
        model_source: "pp2.ant".into(),
        lambda0: problem.parameter_values(),
        active: problem.parameter_index("p1").unwrap(),
        u0: u0.to_vec(),
        direction: 0,
        options,
    }
    .run()
    .unwrap();
    run.branches.into_iter().flat_map(|b| b.bifurcations).collect()
}

fn located(bifurcations: &[BifurcationInfo], kind: BifurcationKind) -> Vec<f64> {
    bifurcations.iter().filter(|b| b.kind == kind).map(|b| b.point.lambda[0]).collect()
}

fn close(actual: f64, expected: f64, tol: f64, what: &str) {
    assert!((actual - expected).abs() <= tol, "{what}: got {actual:.12}, expected {expected:.12} (tolerance {tol:e})");
}

#[test]
fn trivial_branch() {
    let b = bifurcations_from(&[0.0, 0.0]);
    assert_eq!(b.len(), 2, "two records on the trivial branch: {:?}", b.iter().map(|i| i.kind).collect::<Vec<_>>());
    let bp = located(&b, BifurcationKind::BranchPoint);
    assert_eq!(bp.len(), 1, "one branch point");
    close(bp[0], 0.6, 1e-8, "BP at p1 = p2/p3");
    // The bialternate discrimination on a case where the answer is known exactly.
    assert!(located(&b, BifurcationKind::Hopf).is_empty(), "the zero of ψ_H at 0.4 is not a Hopf");
    let ns = located(&b, BifurcationKind::NeutralSaddle);
    assert_eq!(ns.len(), 1, "one neutral saddle");
    close(ns[0], 0.4, 1e-8, "neutral saddle at p1 = (p2 − 1)/p3");
}

#[test]
fn fish_only_branch() {
    let b = bifurcations_from(&[1.0, 0.0]);
    // Two branch points: where the coexistence branch leaves (closed form), and
    // at the far end, where the fish-only branch crosses the trivial one at
    // p1 = p2/p3 = 0.6. The corrector fails on the trials nearest a branch
    // point, so the second is located less sharply (Delphi: 0.599998 and
    // 0.60000005). A trial landing on the trivial branch would put it nearer
    // 0.596.
    let mut bp = located(&b, BifurcationKind::BranchPoint);
    bp.sort_by(f64::total_cmp);
    assert_eq!(bp.len(), 2, "two branch points on the fish-only branch: {:?}", b.iter().map(|i| (i.kind, i.point.lambda[0])).collect::<Vec<_>>());
    close(bp[1], (2.0 / 3.0) / (1.0 - (-5.0f64 / 3.0).exp()), 1e-8, "BP at p1 = (2/3)/(1 − e^(−5/3))");
    close(bp[0], 0.6, 1e-5, "BP where the fish-only branch crosses the trivial one");
    let lp = located(&b, BifurcationKind::Fold);
    assert_eq!(lp.len(), 1, "one fold on the fish-only branch");
    close(lp[0], 0.832929322234, 1e-8, "the fold");
    assert!(located(&b, BifurcationKind::Hopf).is_empty(), "no Hopf on the fish-only branch");
}

#[test]
fn coexistence_branch() {
    let b = bifurcations_from(&[1.0 / 3.0, 2.0]);
    let hopf: Vec<&BifurcationInfo> = b.iter().filter(|i| i.kind == BifurcationKind::Hopf).collect();
    assert_eq!(hopf.len(), 1, "one Hopf on the coexistence branch: {:?}", b.iter().map(|i| (i.kind, i.point.lambda[0])).collect::<Vec<_>>());
    close(hopf[0].point.lambda[0], 0.671593847479, 1e-8, "the Hopf");
    // ω comes from the eigenvalues of a finite-difference Jacobian; it is
    // 1.0e-8 high, exactly as the Delphi baseline's 0.6047822324 is.
    close(hopf[0].normal_form.get_or("omega", 0.0), 0.604782221942, 1e-7, "ω at the Hopf");
    close(hopf[0].point.u[0], 1.0 / 3.0, 1e-9, "fish pinned at 1/p4 on the coexistence branch");
    let bp = located(&b, BifurcationKind::BranchPoint);
    assert_eq!(bp.len(), 1, "where it meets the fish-only branch");
    close(bp[0], 0.821904345374, 1e-8, "BP at the same p1 as from the fish-only side");
}

/// M3: switching at the trivial branch's branch point (p1 = 0.6) reaches the
/// fish-only branch, as AUTO's demo does, and finds its branch point and fold
/// there to their closed forms. Both children must lie on the fish-only curve
/// sharks = 0, p1 = p2·f(1 − f)/(1 − e^(−p3·f)) — including the one continued
/// down through the crossing, where the Delphi version jumped onto the
/// trivial branch instead.
///
/// That child starts `initial_step` from p1 = 0.6 and steps back by
/// `initial_step`, so its first point lands within 1e-6 of the crossing. The
/// residual is quadratic in the distance there, so Newton's 1e-10 tolerance
/// places it only to about 1e-6: within 1e-4 of the crossing the check is
/// 1e-5, elsewhere 1e-7. (Until M4 it passed by luck: the noisier three-point
/// Jacobian happened to land it elsewhere. The tangent rule at branch points
/// in `continuation.rs` is what carries it through now.)
#[test]
fn switching_at_the_trivial_branch_point_reaches_the_fish_only_branch() {
    let problem = AntimonyProblem::parse(PP2).unwrap();
    let options = ContinuationOptions { initial_step: 0.01, max_step: 0.02, max_points: 600, parameter_min: 0.0, parameter_max: 1.0, ..Default::default() };
    let run = EquilibriumRun {
        problem: &problem,
        model_name: "pp2".into(),
        model_source: "pp2.ant".into(),
        lambda0: problem.parameter_values(),
        active: problem.parameter_index("p1").unwrap(),
        u0: vec![0.0, 0.0],
        direction: 0,
        options,
    }
    .run_switching()
    .unwrap();
    assert!(run.switch_failures.is_empty(), "every switch succeeded: {:?}", run.switch_failures);
    assert_eq!(run.branches.len(), 4, "two trivial branches, then two children of the branch point");
    for child in &run.branches[2..] {
        assert_eq!(child.parent_id, Some(0), "the children's parent is the branch the BP was found on");
        let off = |p: &bifurcata::types::CurvePoint| {
            let (f, sharks) = (p.u[0], p.u[1]);
            let on_curve = if f.abs() < 1e-9 { 0.6 } else { 3.0 * f * (1.0 - f) / (1.0 - (-5.0 * f).exp()) };
            sharks.abs().max((p.lambda[0] - on_curve).abs())
        };
        let near = |p: &bifurcata::types::CurvePoint| (p.lambda[0] - 0.6).abs() < 1e-4;
        let worst = child.points.iter().filter(|p| !near(p)).map(off).fold(0.0, f64::max);
        let worst_near = child.points.iter().filter(|p| near(p)).map(off).fold(0.0, f64::max);
        assert!(worst < 1e-7, "branch {}: every point lies on the fish-only curve (worst {worst:.3e})", child.id);
        assert!(worst_near < 1e-5, "branch {}: and within Newton's reach of it next to the crossing (worst {worst_near:.3e})", child.id);
        // Through the crossing, not stopped at it: the child continued down
        // must reach fish < 0, the fish-only curve's other side.
        let lowest_fish = child.points.iter().map(|p| p.u[0]).fold(f64::INFINITY, f64::min);
        let highest_fish = child.points.iter().map(|p| p.u[0]).fold(f64::NEG_INFINITY, f64::max);
        assert!(lowest_fish > 0.0 || lowest_fish < -0.05, "branch {}: a child that crosses p1 = 0.6 carries on along the fish-only curve (fish down to {lowest_fish:.3e})", child.id);
        assert!(highest_fish > 0.0, "branch {}: it started on the fish > 0 side", child.id);
    }
    let children: Vec<BifurcationInfo> = run.branches[2..].iter().flat_map(|b| b.bifurcations.clone()).collect();
    let bp: Vec<f64> = located(&children, BifurcationKind::BranchPoint);
    assert!(bp.iter().any(|p| (p - 0.821904345374).abs() < 1e-8), "the switched branch finds the BP at 0.821904345374: {bp:?}");
    let lp = located(&children, BifurcationKind::Fold);
    assert_eq!(lp.len(), 1, "and one fold");
    close(lp[0], 0.832929322234, 1e-8, "the fold on the switched branch");
}
