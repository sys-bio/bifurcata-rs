//! MatCont's own printed results for periodic orbits (manual, August 2019,
//! for MatCont 7.1; Govaerts, Kuznetsov, Meijer et al.,
//! https://webspace.science.uu.nl/~kouzn101/NBA/ManualMatcontAug2019.pdf):
//!
//! - section 7.7 "Adaptive control example", pages 60-62, and section 8.3.5,
//!   pages 80-81 (the same run printed again): the cycle branch from the Hopf
//!   point of
//!
//!       x' = y,  y' = z,  z' = -alpha z - beta y - x + x^2
//!
//!   in alpha at beta = 1;
//! - section 8.4.4 "the fast Morris-Lecar equations", pages 85-88: the
//!   equilibrium branch in y at z = 0.1, and the cycle branch from its first
//!   Hopf point (N = 30 intervals, m = 4 collocation points).
//!
//! Independent targets: another tool, its own collocation and mesh. The
//! manual prints seven significant figures for cycle bifurcations.

use bifurcata::continuation::ContinuationOptions;
use bifurcata::matrix::Matrix;
use bifurcata::problem::BifurcationProblem;
use bifurcata::run::{CycleRun, CycleSeed, EquilibriumRun, RunResult};
use bifurcata::types::{BifurcationInfo, BifurcationKind};

/// MatCont's `adaptx`. Parameters [alpha, beta].
struct AdaptiveControl;

impl BifurcationProblem for AdaptiveControl {
    fn state_dim(&self) -> usize {
        3
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], p: &[f64], r: &mut [f64]) {
        r[0] = u[1];
        r[1] = u[2];
        r[2] = -p[0] * u[2] - p[1] * u[1] - u[0] + u[0] * u[0];
    }
    fn jacobian(&self, u: &[f64], p: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(3, 3, &[0.0, 1.0, 0.0, 0.0, 0.0, 1.0, -1.0 + 2.0 * u[0], -p[1], -p[0]]);
    }
    fn state_name(&self, i: usize) -> String {
        ["x", "y", "z"][i].to_owned()
    }
    fn parameter_name(&self, k: usize) -> String {
        ["alpha", "beta"][k].to_owned()
    }
}

/// MatCont's `MLfast`. States [v, w], parameters [y, z].
struct MorrisLecarFast;

impl BifurcationProblem for MorrisLecarFast {
    fn state_dim(&self) -> usize {
        2
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], p: &[f64], r: &mut [f64]) {
        let (v, w, y, z) = (u[0], u[1], p[0], p[1]);
        let m_inf = (1.0 + ((v + 0.01) / 0.15).tanh()) / 2.0;
        let w_inf = (1.0 + ((v - z) / 0.145).tanh()) / 2.0;
        let tau = ((v - 0.1) / 0.29).cosh();
        r[0] = y - 0.5 * (v + 0.5) - 2.0 * w * (v + 0.7) - m_inf * (v - 1.0);
        r[1] = 1.15 * (w_inf - w) * tau;
    }
    fn jacobian(&self, u: &[f64], p: &[f64], j: &mut Matrix) {
        let (v, w, z) = (u[0], u[1], p[1]);
        let tm = ((v + 0.01) / 0.15).tanh();
        let tw = ((v - z) / 0.145).tanh();
        let (m_inf, dm) = ((1.0 + tm) / 2.0, (1.0 - tm * tm) / (2.0 * 0.15));
        let (w_inf, dw) = ((1.0 + tw) / 2.0, (1.0 - tw * tw) / (2.0 * 0.145));
        let (tau, dtau) = (((v - 0.1) / 0.29).cosh(), ((v - 0.1) / 0.29).sinh() / 0.29);
        *j = Matrix::from_row_major(
            2,
            2,
            &[-0.5 - 2.0 * w - dm * (v - 1.0) - m_inf, -2.0 * (v + 0.7), 1.15 * (dw * tau + (w_inf - w) * dtau), -1.15 * tau],
        );
    }
    fn state_name(&self, i: usize) -> String {
        ["v", "w"][i].to_owned()
    }
    fn parameter_name(&self, k: usize) -> String {
        ["y", "z"][k].to_owned()
    }
}


fn found(result: &RunResult) -> Vec<&BifurcationInfo> {
    result.branches.iter().flat_map(|b| b.bifurcations.iter()).collect()
}

/// The one bifurcation of `kind` nearest `at` in the active parameter.
fn nearest<'a>(result: &'a RunResult, kind: BifurcationKind, at: f64, active: usize, what: &str) -> &'a BifurcationInfo {
    found(result)
        .into_iter()
        .filter(|b| b.kind == kind)
        .min_by(|a, b| (a.point.lambda[active] - at).abs().total_cmp(&(b.point.lambda[active] - at).abs()))
        .unwrap_or_else(|| panic!("{what}: no {kind:?} was found"))
}

/// Agreement to MatCont's last printed digit: `tol` absolute.
fn printed(got: f64, matcont: f64, tol: f64, what: &str) {
    assert!((got - matcont).abs() <= tol, "{what}: {got:.10} against MatCont's {matcont} (tolerance {tol:e})");
}

fn relative(got: f64, matcont: f64, tol: f64, what: &str) {
    assert!(((got - matcont) / matcont).abs() <= tol, "{what}: {got:.8e} against MatCont's {matcont:e} (relative tolerance {tol:e})");
}

fn adaptive_control(seed: CycleSeed) -> CycleRun<'static> {
    // MatCont starts the equilibrium at the origin, alpha = -10, beta = 1.
    CycleRun {
        problem: &AdaptiveControl,
        model_name: "adaptx".into(),
        model_source: "MatCont manual 7.7".into(),
        lambda0: vec![-10.0, 1.0],
        active: 0,
        u0: vec![0.0, 0.0, 0.0],
        direction: 0,
        seed,
        intervals: 20,
        coll_points: 4,
        options: ContinuationOptions { parameter_min: -12.0, parameter_max: 1.5, ..ContinuationOptions::default() },
        // MatCont's MaxNumPoints for this run.
        cycle_max_points: Some(200),
    }
}

#[test]
fn the_adaptive_control_cycles_match_matcont() {
    let run = adaptive_control(CycleSeed::Hopf);
    // The Hopf point the branch grows from (page 60): at the origin, alpha =
    // 1.000002 as printed (the exact value is 1), l1 = -0.3 (omega = 1, so
    // both normalisations agree).
    let equilibria = EquilibriumRun {
        problem: run.problem,
        model_name: run.model_name.clone(),
        model_source: run.model_source.clone(),
        lambda0: run.lambda0.clone(),
        active: 0,
        u0: run.u0.clone(),
        direction: 1,
        options: run.options.clone(),
    }
    .run()
    .unwrap();
    let hopf = nearest(&equilibria, BifurcationKind::Hopf, 1.0, 0, "adaptive control equilibria");
    printed(hopf.point.lambda[0], 1.0, 1e-6, "the Hopf point's alpha");
    relative(hopf.normal_form.get("l1MatCont").unwrap(), -0.3000001, 1e-5, "the first Lyapunov coefficient");

    // The cycle branch (pages 61 and 81): period doubling at alpha =
    // +-0.6303020, both with period 6.364071 (the system is reversible:
    // alpha -> -alpha with time reversed), and nothing else. MatCont also
    // prints a "Limit point cycle" and a "Branch Point cycle" at alpha = 1,
    // which the manual says "reduce to the Hopf point itself", and a
    // "Neimark-Sacker" at alpha = 1.9e-8 that "is, in reality, a Neutral
    // Saddle" (two real multipliers with product 1). Ours reports none of
    // those three.
    let cycles = run.run().unwrap();
    let kinds: Vec<_> = found(&cycles).iter().map(|b| (b.kind, b.point.lambda[0])).collect();
    assert_eq!(kinds.len(), 2, "two period doublings and nothing else: {kinds:?}");
    for at in [0.6303020, -0.6303020] {
        let pd = nearest(&cycles, BifurcationKind::PeriodDoubling, at, 0, "adaptive control cycles");
        printed(pd.point.lambda[0], at, 1e-7, "a period doubling's alpha");
        relative(pd.point.period, 6.364071, 1e-6, "its period");
        relative(pd.normal_form.get("period").unwrap(), 6.364071, 1e-6, "its period, as recorded");
    }
    // The neutral saddle is declined, and found where MatCont prints it.
    let ns: Vec<_> = cycles.declined.iter().filter(|d| d.kind == BifurcationKind::NeimarkSacker).collect();
    assert_eq!(ns.len(), 1, "the neutral saddle near alpha = 0 is declined: {:?}", cycles.declined);
    printed(ns[0].parameter, 1.895460e-8, 1e-7, "the neutral saddle's alpha");
    assert!(ns[0].detail.contains("real pair"), "declined as a real pair: {}", ns[0].detail);
    // Its period, MatCont's 6.433818, read off the branch either side of it.
    let b = &cycles.branches[0];
    let k = b.points.windows(2).position(|w| w[0].lambda[0] * w[1].lambda[0] <= 0.0).expect("the branch crosses alpha = 0");
    let (p, q) = (&b.points[k], &b.points[k + 1]);
    let f = p.lambda[0] / (p.lambda[0] - q.lambda[0]);
    relative(p.period + f * (q.period - p.period), 6.433818, 1e-5, "the period at alpha = 0");
}

#[test]
fn the_fast_morris_lecar_equilibria_match_matcont() {
    // Page 85, from MatCont's start (found by time integration), y going down.
    let equilibria = EquilibriumRun {
        problem: &MorrisLecarFast,
        model_name: "MLfast".into(),
        model_source: "MatCont manual 8.4.4".into(),
        lambda0: vec![0.11047, 0.1],
        active: 0,
        u0: vec![0.047222, 0.32564],
        direction: -1,
        options: ContinuationOptions { parameter_min: -0.1, parameter_max: 0.15, max_step: 0.01, ..ContinuationOptions::default() },
    }
    .run()
    .unwrap();
    let kinds: Vec<_> = found(&equilibria).iter().map(|b| (b.kind, b.point.lambda[0])).collect();
    assert_eq!(kinds.len(), 4, "H, LP, the neutral saddle and LP: {kinds:?}");
    // MatCont prints (v, w, y) to six decimals.
    let check = |kind, x: [f64; 3], what: &str| {
        let b = nearest(&equilibria, kind, x[2], 0, what);
        let got = [b.point.u[0], b.point.u[1], b.point.lambda[0]];
        for (c, (g, m)) in got.iter().zip(&x).enumerate() {
            printed(*g, *m, 2e-6, &format!("{what}, component {c}"));
        }
        b
    };
    let h = check(BifurcationKind::Hopf, [0.036756, 0.294770, 0.075658], "the Hopf point");
    // "First Lyapunov coefficient = 8.238955": subcritical (cycles born unstable).
    relative(h.normal_form.get("l1MatCont").unwrap(), 8.238955, 1e-4, "the first Lyapunov coefficient");
    // The folds; MatCont's a has the opposite sign (its null vector is
    // oriented the other way; see the catalytic oscillator in matcont.rs).
    let lp1 = check(BifurcationKind::Fold, [-0.033738, 0.136501, -0.020727], "the first fold");
    relative(lp1.normal_form.get("a").unwrap(), 10.36700, 1e-5, "the first fold's |a|");
    check(BifurcationKind::NeutralSaddle, [-0.119894, 0.045956, 0.033207], "the neutral saddle");
    let lp2 = check(BifurcationKind::Fold, [-0.244914, 0.008514, 0.083257], "the second fold");
    relative(lp2.normal_form.get("a").unwrap(), 2.697425, 1e-5, "the second fold's |a|");
}

#[test]
fn the_fast_morris_lecar_cycles_match_matcont() {
    // Pages 86-87: the cycle branch from that first Hopf point on N = 30
    // intervals with m = 4, to MatCont's MaxNumPoints of 50 and beyond: a
    // fold of cycles at y = 8.456948e-2 with period 4.222012, where the
    // unstable cycles gain stability; then the period grows towards a
    // homoclinic orbit.
    let run = CycleRun {
        problem: &MorrisLecarFast,
        model_name: "MLfast".into(),
        model_source: "MatCont manual 8.4.4".into(),
        lambda0: vec![0.11047, 0.1],
        active: 0,
        u0: vec![0.047222, 0.32564],
        direction: 0,
        seed: CycleSeed::Hopf,
        intervals: 30,
        coll_points: 4,
        options: ContinuationOptions { parameter_min: -0.1, parameter_max: 0.15, ..ContinuationOptions::default() },
        cycle_max_points: Some(200),
    };
    let cycles = run.run().unwrap();
    let kinds: Vec<_> = found(&cycles).iter().map(|b| (b.kind, b.point.lambda[0])).collect();
    assert_eq!(kinds.len(), 1, "one fold of cycles and nothing else: {kinds:?}");
    let lpc = nearest(&cycles, BifurcationKind::FoldCycle, 0.08456948, 0, "fast Morris-Lecar cycles");
    // Half a unit in the last printed digit (8.456948e-02).
    printed(lpc.point.lambda[0], 0.08456948, 5e-9, "the fold of cycles' y");
    relative(lpc.point.period, 4.222012, 1e-6, "its period");
    // The branch's shape (page 87, Figure 21): it starts at the Hopf point
    // and the cycles, born unstable (l1 > 0), first exist for y > 0.075658;
    // the fold is the largest y on the branch; past it the period grows
    // without bound towards a homoclinic orbit (here near y = 0.0729, below
    // the Hopf point: the branch turns back across it).
    let b = &cycles.branches[0];
    printed(b.points[0].lambda[0], 0.075658, 2e-6, "the branch starts at the Hopf point");
    assert!(b.points[1].lambda[0] > b.points[0].lambda[0], "the cycles are born on the y > y_Hopf side");
    let top = b.points.iter().map(|p| p.lambda[0]).fold(f64::NEG_INFINITY, f64::max);
    let fold = lpc.point.lambda[0];
    assert!(top <= fold + 1e-12 && top > fold - 1e-4, "the fold is the branch's largest y: no point beyond {fold}, the nearest at {top}");
    assert!(b.points.windows(2).all(|w| w[1].period > w[0].period), "the period grows along the whole branch");
    let last = b.points.last().unwrap();
    assert!(last.period > 4.0 * lpc.point.period && last.lambda[0] < 0.0735, "towards the homoclinic orbit (period {}, y = {})", last.period, last.lambda[0]);
}
