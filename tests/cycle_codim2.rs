//! Bifurcations of cycles in two parameters (specification section 7.5,
//! Stage 5; M7), ported check by check from the Delphi
//! `Bifurcata.Tests.CycleCodim2`, with additions where a check could not
//! see what it claimed to.
//!
//! The fold of cycles has a closed form, and an unusually complete one: the
//! Bautin normal form's cycles merge on m1 = -m2^2/4 with r^2 = m2/2, and the
//! null vector is known too, the family being parameterised by its radius.
//! **Delphi's version has h = 0** (its period does not depend on the radius),
//! so it cannot tell whether h is wired into the system at all. Here the
//! rotation speeds up with the radius, omega + b r^2, which changes the
//! period along the family and makes h = dT/dr nonzero, still exactly known.

use bifurcata::collocation::PeriodicOrbitCurve;
use bifurcata::continuation::{ContinuationEngine, ContinuationOptions, DefiningSystem};
use bifurcata::cycle_codim2::{CycleCurveKind, CycleCurveSystem, start_cycle_curve};
use bifurcata::matrix::Matrix;
use bifurcata::problem::{BifurcationProblem, fd_jacobian_directional_derivative};
use bifurcata::types::{BifurcationKind, Branch, CurvePoint};
use std::f64::consts::PI;

const OMEGA: f64 = 1.3;

/// The Bautin normal form in the plane with a radius-dependent rotation,
/// r' = r (m1 + m2 r^2 - r^4), theta' = omega + b r^2. Parameters [m1, m2].
/// b = 0 is Delphi's `TBautinPlane`.
struct BautinPlane {
    b: f64,
}

impl BifurcationProblem for BautinPlane {
    fn state_dim(&self) -> usize {
        2
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], l: &[f64], r: &mut [f64]) {
        let rr = u[0] * u[0] + u[1] * u[1];
        let g = l[0] + l[1] * rr - rr * rr;
        let om = OMEGA + self.b * rr;
        r[0] = g * u[0] - om * u[1];
        r[1] = om * u[0] + g * u[1];
    }
    fn jacobian(&self, u: &[f64], l: &[f64], j: &mut Matrix) {
        let (x, y) = (u[0], u[1]);
        let rr = x * x + y * y;
        let g = l[0] + l[1] * rr - rr * rr;
        let dg = l[1] - 2.0 * rr;
        let (om, b) = (OMEGA + self.b * rr, self.b);
        *j = Matrix::from_row_major(
            2,
            2,
            &[
                g + 2.0 * x * x * dg - 2.0 * b * x * y,
                2.0 * x * y * dg - om - 2.0 * b * y * y,
                2.0 * x * y * dg + om + 2.0 * b * x * x,
                g + 2.0 * y * y * dg + 2.0 * b * x * y,
            ],
        );
    }
}

/// The exact fold of cycles at m2: (orbit, period, v, h) on a uniform mesh of
/// `nint` intervals of 4 points. The orbit r (cos 2 pi t, sin 2 pi t) with
/// r^2 = m2/2 and T = 2 pi / (omega + b r^2); the null vector is the family's
/// derivative in r, (cos, sin) with h = dT/dr = -4 pi b r / (omega + b r^2)^2,
/// scaled so that int |v|^2 + h^2 = 1 (int |(cos, sin)|^2 = 1 over [0, 1]).
fn exact_fold(b: f64, m2: f64, nint: usize) -> (Vec<f64>, f64, Vec<f64>, f64) {
    let r = (m2 / 2.0).sqrt();
    let om = OMEGA + b * r * r;
    let period = 2.0 * PI / om;
    let h0 = -4.0 * PI * b * r / (om * om);
    let scale = (1.0 + h0 * h0).sqrt();
    let nodes = nint * 4 + 1;
    let (mut orbit, mut v) = (vec![0.0; 2 * nodes], vec![0.0; 2 * nodes]);
    for k in 0..nodes {
        let t = 2.0 * PI * k as f64 / (nint * 4) as f64;
        orbit[2 * k] = r * t.cos();
        orbit[2 * k + 1] = r * t.sin();
        v[2 * k] = t.cos() / scale;
        v[2 * k + 1] = t.sin() / scale;
    }
    (orbit, period, v, h0 / scale)
}

fn fold_system(b: f64, m2: f64, nint: usize) -> CycleCurveSystem<BautinPlane> {
    CycleCurveSystem::new(CycleCurveKind::FoldCycle, BautinPlane { b }, &[-m2 * m2 / 4.0, m2], 0, 1, nint, 4).unwrap()
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0f64, |m, x| m.max(x.abs()))
}

/// The extended residual at the exact fold, the first parameter displaced
/// by dm1.
fn exact_fold_residual(b: f64, nint: usize, dm1: f64) -> f64 {
    let m2 = 1.0;
    let sys = fold_system(b, m2, nint);
    let (orbit, period, v, h) = exact_fold(b, m2, nint);
    let x = sys.pack(&orbit, period, &v, h, -m2 * m2 / 4.0 + dm1, m2);
    let mut g = vec![0.0; sys.system_dim() - 1];
    sys.residual(&x, &mut g);
    max_abs(&g)
}

#[test]
fn the_fold_of_cycles_system_against_a_closed_form() {
    // No solve: orbit, period, null vector and h are written down, and the
    // only question is whether the extended system says they satisfy it. (A
    // converged solve would not test this: Newton converges as neatly to the
    // root of a wrong system.) Both with h = 0 (Delphi's case) and with h
    // nonzero.
    for b in [0.0, 0.4] {
        let at = exact_fold_residual(b, 20, 0.0);
        assert!(at < 1e-4, "b = {b}: at the exact fold the residual is {at:.3e}");
        let off = exact_fold_residual(b, 20, 0.05);
        assert!(off > 1e-2, "b = {b}: 0.05 away in m1 it is {off:.3e}, so the first number means something");
        // The orbit is SAMPLED, so this is interpolation error, and the
        // collocation row holds x': the derivative of a degree-m interpolant
        // converges at h^m, order 4.
        let (e1, e2, e4) = (exact_fold_residual(b, 10, 0.0), exact_fold_residual(b, 20, 0.0), exact_fold_residual(b, 40, 0.0));
        for (coarse, fine, what) in [(e1, e2, "10 to 20"), (e2, e4, "20 to 40")] {
            let order = (coarse / fine).ln() / 2f64.ln();
            assert!((order - 4.0).abs() < 0.2, "b = {b}: order {order:.2} from {what} intervals ({coarse:.3e} to {fine:.3e})");
        }
    }
    // h is wired in: with b nonzero, h = 0 is NOT a solution.
    let m2 = 1.0;
    let sys = fold_system(0.4, m2, 20);
    let (orbit, period, v, h) = exact_fold(0.4, m2, 20);
    assert!(h.abs() > 0.1, "the twisted form's h is far from zero ({h:.4})");
    let x = sys.pack(&orbit, period, &v, 0.0, -m2 * m2 / 4.0, m2);
    let mut g = vec![0.0; sys.system_dim() - 1];
    sys.residual(&x, &mut g);
    assert!(max_abs(&g) > 1e-2, "dropping h breaks the null-vector equation ({:.3e})", max_abs(&g));
}

/// The analytic Jacobian against central differences of the residual, at a
/// point off the curve (so no term vanishes by luck) with h nonzero.
#[test]
fn the_jacobian_against_central_differences() {
    let m2 = 1.3;
    let sys = fold_system(0.4, m2, 6);
    sys.set_auto_phase(false);
    let (orbit, period, v, h) = exact_fold(0.4, m2, 6);
    // Distort everything: the orbit, v, h, T and both parameters.
    let distorted_orbit: Vec<f64> = orbit.iter().enumerate().map(|(k, o)| o * (1.0 + 0.1 * ((k as f64) * 0.7).sin())).collect();
    let distorted_v: Vec<f64> = v.iter().enumerate().map(|(k, o)| o + 0.2 * ((k as f64) * 1.3).cos()).collect();
    let x = sys.pack(&distorted_orbit, period * 1.05, &distorted_v, h + 0.3, -0.3, m2 + 0.1);
    let dim = sys.system_dim();
    let mut analytic = Matrix::zeros(dim - 1, dim);
    sys.jacobian(&x, &mut analytic);
    let (mut gp, mut gm) = (vec![0.0; dim - 1], vec![0.0; dim - 1]);
    let mut worst: f64 = 0.0;
    for col in 0..dim {
        let step = 1e-6 * x[col].abs().max(1.0);
        let (mut xp, mut xm) = (x.clone(), x.clone());
        xp[col] += step;
        xm[col] -= step;
        sys.residual(&xp, &mut gp);
        sys.residual(&xm, &mut gm);
        for row in 0..dim - 1 {
            let fd = (gp[row] - gm[row]) / (2.0 * step);
            worst = worst.max((analytic[(row, col)] - fd).abs() / fd.abs().max(1.0));
        }
    }
    assert!(worst < 1e-6, "every entry agrees with central differences (worst {worst:.3e})");
}

/// The default `jacobian_directional_derivative` (a difference of exact
/// Jacobians) against the second derivative written down: for the Bautin
/// plane, d/ds J(u + s v) at s = 0.
#[test]
fn the_directional_derivative_of_the_jacobian() {
    let p = BautinPlane { b: 0.4 };
    let (u, l, v) = ([0.3, -0.7], [-0.2, 1.1], [0.9, 0.4]);
    let mut fd = Matrix::zeros(2, 2);
    fd_jacobian_directional_derivative(&p, &u, &l, &v, &mut fd);
    // Richardson on the analytic Jacobian with a much smaller step as the
    // reference: accurate to ~1e-10.
    let reference = |s: f64| {
        let (mut jp, mut jm) = (Matrix::zeros(2, 2), Matrix::zeros(2, 2));
        p.jacobian(&[u[0] + s * v[0], u[1] + s * v[1]], &l, &mut jp);
        p.jacobian(&[u[0] - s * v[0], u[1] - s * v[1]], &l, &mut jm);
        [(jp[(0, 0)] - jm[(0, 0)]) / (2.0 * s), (jp[(0, 1)] - jm[(0, 1)]) / (2.0 * s), (jp[(1, 0)] - jm[(1, 0)]) / (2.0 * s), (jp[(1, 1)] - jm[(1, 1)]) / (2.0 * s)]
    };
    let (r1, r2) = (reference(1e-3), reference(5e-4));
    for (k, (i, j)) in [(0, 0), (0, 1), (1, 0), (1, 1)].into_iter().enumerate() {
        let exact = (4.0 * r2[k] - r1[k]) / 3.0;
        assert!((fd[(i, j)] - exact).abs() < 1e-8, "entry ({i},{j}): {} against {exact}", fd[(i, j)]);
    }
    // A zero direction gives zero, not a division by zero.
    fd_jacobian_directional_derivative(&p, &u, &l, &[0.0, 0.0], &mut fd);
    assert!(fd[(0, 0)] == 0.0 && fd[(1, 1)] == 0.0);
}

fn continue_fold_curve(b: f64, condensed: bool) -> Branch {
    // The first parameter is m1, the curve m1 = -m2^2/4: bounding m1 to
    // [-2.25, -0.0625] keeps m2 in [0.5, 3]. The lower end matters: as m2 -> 0
    // the fold runs into the Bautin point, where the cycle shrinks to nothing
    // and the construction degenerates (Delphi: half a percent out at
    // m2 = 0.023, the degeneracy, not a defect).
    let opts = ContinuationOptions {
        parameter_min: -2.25,
        parameter_max: -0.0625,
        initial_step: 0.05,
        max_step: 0.2,
        max_points: 41,
        detect_bifurcations: false,
        use_condensation: condensed,
        ..ContinuationOptions::default()
    };
    let m2 = 1.0;
    let sys = fold_system(b, m2, 20);
    let (orbit, period, v, h) = exact_fold(b, m2, 20);
    let x0 = sys.pack(&orbit, period, &v, h, -m2 * m2 / 4.0, m2);
    let mut engine = ContinuationEngine::new(&sys, opts);
    engine.initialise(&x0, 1).expect("the fold-of-cycles curve starts from the exact point");
    engine.run();
    engine.into_branch()
}

/// Every point of a fold-of-cycles curve against the closed form.
fn worst_against_closed_form(b: f64, branch: &Branch) -> (f64, f64, f64) {
    let (mut wm1, mut wr, mut wt) = (0.0f64, 0.0f64, 0.0f64);
    for p in &branch.points {
        let m2 = p.lambda[1];
        let r = (m2 / 2.0).sqrt();
        wm1 = wm1.max((p.lambda[0] + m2 * m2 / 4.0).abs());
        wr = wr.max((0.5 * (p.u_max[0] - p.u_min[0]) - r).abs());
        wt = wt.max((p.period - 2.0 * PI / (OMEGA + b * r * r)).abs());
    }
    (wm1, wr, wt)
}

#[test]
fn continuing_a_fold_of_cycles_curve() {
    for b in [0.0, 0.4] {
        let branch = continue_fold_curve(b, true);
        let (first, last) = (branch.points[0].lambda[1], branch.points.last().unwrap().lambda[1]);
        assert!(branch.points.len() > 10, "b = {b}: {} points, m2 from {first:.4} to {last:.4}", branch.points.len());
        assert!((last - first).abs() > 0.5, "b = {b}: the curve gets somewhere in m2 ({first:.4} to {last:.4})");
        let (wm1, wr, wt) = worst_against_closed_form(b, &branch);
        assert!(wm1 < 1e-8, "b = {b}: every point satisfies m1 = -m2^2/4 to {wm1:.3e}");
        // The parameter relation alone would not catch a curve of the right
        // shape carrying the wrong orbit.
        assert!(wr < 1e-7, "b = {b}: with amplitude sqrt(m2/2) to {wr:.3e}");
        assert!(wt < 1e-6, "b = {b}: and period 2 pi / (omega + b r^2) to {wt:.3e}");
        let iterations = branch.points[1..].iter().map(|p| p.newton_iterations).max().unwrap();
        assert!(iterations <= 4, "b = {b}: the corrector converges quickly ({iterations} iterations at most)");
    }
}

#[test]
fn the_condensed_and_dense_solves_agree() {
    // The block shape (2n per node, four border columns) is what condensation
    // relies on: if it were wrong the condensed solve would decline or differ.
    let (condensed, dense) = (continue_fold_curve(0.4, true), continue_fold_curve(0.4, false));
    assert_eq!(condensed.points.len(), dense.points.len());
    let worst = condensed
        .points
        .iter()
        .zip(&dense.points)
        .map(|(a, b)| (a.lambda[0] - b.lambda[0]).abs().max((a.lambda[1] - b.lambda[1]).abs()).max((a.period - b.period).abs()))
        .fold(0.0, f64::max);
    assert!(worst < 1e-9, "the same curve either way (worst difference {worst:.3e})");
}

#[test]
fn a_fold_curve_from_a_fold_located_on_a_cycle_branch() {
    // The whole route: a cycle branch in m1 at m2 = 1.2 from the outer cycle,
    // the fold of cycles located on it, the curve started there (no re-solve:
    // at a fold the square system is singular) and continued in (m1, m2).
    let (b, m2) = (0.4, 1.2);
    let branch_opts = ContinuationOptions { parameter_min: -1.0, parameter_max: 1.0, max_points: 300, ..ContinuationOptions::default() };
    let cycles = PeriodicOrbitCurve::new(BautinPlane { b }, &[0.5, m2], 0, 20, 4).unwrap();
    // The outer cycle at m1 = 0.5: r^2 = (m2 + sqrt(m2^2 + 2))/2.
    let r = ((m2 + (m2 * m2 + 2.0f64).sqrt()) / 2.0).sqrt();
    let x0 = cycles.predict_from_hopf(&[0.0, 0.0], &[1.0, 0.0], &[0.0, -1.0], OMEGA + b * r * r, r, 0.5);
    let mut engine = ContinuationEngine::new(&cycles, branch_opts);
    engine.initialise(&x0, -1).unwrap();
    engine.run();
    let located = engine.into_branch();
    let lpc: &CurvePoint = &located.bifurcations.iter().find(|i| i.kind == BifurcationKind::FoldCycle).expect("a fold of cycles on the branch").point;
    assert_eq!(lpc.mesh.len(), 21, "the located point carries its mesh");
    assert!((lpc.lambda[0] + m2 * m2 / 4.0).abs() < 1e-6, "located at m1 = -m2^2/4 ({})", lpc.lambda[0]);

    let (curve, x0, sigma) = start_cycle_curve(CycleCurveKind::FoldCycle, BautinPlane { b }, lpc, 0, 1, 4).unwrap();
    assert!(sigma < 1e-6, "the orbit Jacobian is singular there (smallest singular value {sigma:.3e})");
    let (_, _, h) = curve.unpack(&x0);
    let r_fold = (m2 / 2.0).sqrt();
    let om = OMEGA + b * r_fold * r_fold;
    let h0 = -4.0 * PI * b * r_fold / (om * om);
    let h_exact = h0 / (1.0 + h0 * h0).sqrt();
    assert!((h.abs() - h_exact.abs()).abs() < 1e-4, "the seeded h is the family's dT/dr, normalised ({h:.6} against +-{h_exact:.6})");
    let mut g = vec![0.0; curve.system_dim() - 1];
    curve.residual(&x0, &mut g);
    assert!(max_abs(&g) < 1e-6, "the start satisfies the extended system already ({:.3e})", max_abs(&g));

    let opts = ContinuationOptions { parameter_min: -2.25, parameter_max: -0.0625, initial_step: 0.05, max_step: 0.2, max_points: 30, detect_bifurcations: false, ..ContinuationOptions::default() };
    for direction in [1, -1] {
        let mut engine = ContinuationEngine::new(&curve, opts.clone());
        engine.initialise(&x0, direction).unwrap();
        engine.run();
        let branch = engine.into_branch();
        assert!(branch.points.len() > 10, "direction {direction}: {} points", branch.points.len());
        let (wm1, wr, wt) = worst_against_closed_form(b, &branch);
        assert!(wm1 < 1e-8 && wr < 1e-7 && wt < 1e-6, "direction {direction}: on the closed form (m1 {wm1:.3e}, r {wr:.3e}, T {wt:.3e})");
    }
}

#[test]
fn the_block_shape_condenses_the_augmented_jacobian() {
    // Directly, because the engine falls back to the dense LU silently when
    // condensation declines, so an agreeing curve alone does not show the
    // shape is right: the arclength-augmented matrix [DG; tau] must condense
    // with the system's own block shape, and solve as the dense LU does.
    let m2 = 1.0;
    let sys = fold_system(0.4, m2, 8);
    let (orbit, period, v, h) = exact_fold(0.4, m2, 8);
    let x = sys.pack(&orbit, period, &v, h, -m2 * m2 / 4.0, m2);
    let dim = sys.system_dim();
    let mut dg = Matrix::zeros(dim - 1, dim);
    sys.jacobian(&x, &mut dg);
    let mut a = Matrix::zeros(dim, dim);
    for i in 0..dim - 1 {
        for j in 0..dim {
            a[(i, j)] = dg[(i, j)];
        }
    }
    for j in 0..dim {
        a[(dim - 1, j)] = 1.0 / (1.0 + j as f64);
    }
    let shape = sys.block_shape().expect("a block shape");
    assert_eq!(shape.dim(), dim, "the shape's dimension is the augmented matrix's");
    let condensed = bifurcata::condensation::CondensedLu::factor(&a, shape).expect("condensation accepts the shape");
    let dense = bifurcata::linalg::Lu::new(&a).unwrap();
    let rhs: Vec<f64> = (0..dim).map(|k| ((k as f64) * 0.37).sin()).collect();
    let (xc, xd) = (condensed.solve(&rhs).unwrap(), dense.solve(&rhs).unwrap());
    let scale = max_abs(&xd);
    let worst = xc.iter().zip(&xd).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max) / scale;
    assert!(worst < 1e-9, "the condensed solve agrees with the dense one (relative {worst:.3e})");
}

#[test]
fn a_start_on_a_non_uniform_mesh_keeps_its_mesh() {
    // A cycle branch's mesh adapts, so a located point's node values are
    // only meaningful on ITS mesh. On the Bautin circles the monitor function
    // is constant and the mesh stays uniform, which hides a starter that
    // ignores it; so here the exact fold is sampled on a deliberately
    // non-uniform mesh, t = s + 0.5 sin(2 pi s) / (2 pi).
    let (b, m2, nint, m) = (0.4, 1.0, 20, 4);
    let mesh: Vec<f64> = (0..=nint).map(|j| {
        let s = j as f64 / nint as f64;
        s + 0.5 * (2.0 * PI * s).sin() / (2.0 * PI)
    }).collect();
    let r = (m2 / 2.0f64).sqrt();
    let period = 2.0 * PI / (OMEGA + b * r * r);
    let mut raw_x = Vec::new();
    for node in 0..nint * m + 1 {
        let (j, k) = if node == nint * m { (nint - 1, m) } else { (node / m, node % m) };
        let t = mesh[j] + (k as f64 / m as f64) * (mesh[j + 1] - mesh[j]);
        raw_x.extend_from_slice(&[r * (2.0 * PI * t).cos(), r * (2.0 * PI * t).sin()]);
    }
    raw_x.extend_from_slice(&[period, -m2 * m2 / 4.0]);
    let lpc = CurvePoint { raw_x, mesh: mesh.clone(), lambda: vec![-m2 * m2 / 4.0, m2], ..Default::default() };
    let (curve, x0, _) = start_cycle_curve(CycleCurveKind::FoldCycle, BautinPlane { b }, &lpc, 0, 1, m).unwrap();
    assert_eq!(curve.orbit().mesh(), mesh.as_slice(), "the curve adopts the located point's mesh");
    let mut g = vec![0.0; curve.system_dim() - 1];
    curve.residual(&x0, &mut g);
    assert!(max_abs(&g) < 1e-3, "and the start satisfies the extended system on it ({:.3e})", max_abs(&g));
}

#[test]
fn the_phase_reference_follows_the_curve() {
    // After a run the phase reference is the last accepted orbit. A stale one
    // still pins the phase on the Bautin circles, so nothing else notices
    // (found by mutation, as on a cycle branch in M6).
    let m2 = 1.0;
    let sys = fold_system(0.4, m2, 10);
    let (orbit, period, v, h) = exact_fold(0.4, m2, 10);
    let x0 = sys.pack(&orbit, period, &v, h, -m2 * m2 / 4.0, m2);
    let opts = ContinuationOptions { parameter_min: -2.25, parameter_max: -0.0625, max_points: 8, detect_bifurcations: false, ..ContinuationOptions::default() };
    let mut engine = ContinuationEngine::new(&sys, opts);
    engine.initialise(&x0, 1).unwrap();
    engine.run();
    let last = engine.current_x().to_vec();
    let (inner, _, _) = sys.unpack(&last);
    let mut fresh = bifurcata::collocation::PeriodicOrbitSystem::new(BautinPlane { b: 0.4 }, &[last[sys.index_p()], last[sys.index_q()]], 10, 4).unwrap();
    fresh.set_reference(&inner);
    let held = sys.orbit().reference_derivative().unwrap().to_vec();
    let d = held.iter().zip(fresh.reference_derivative().unwrap()).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
    assert!(d < 1e-12, "the phase reference is the last accepted orbit (max |diff| = {d:.3e})");
}

// ---- Period doubling ----

/// Rossler, parameters [c, a, b] (Delphi's `TRossler`).
struct Rossler;

impl BifurcationProblem for Rossler {
    fn state_dim(&self) -> usize {
        3
    }
    fn parameter_count(&self) -> usize {
        3
    }
    fn residual(&self, u: &[f64], l: &[f64], r: &mut [f64]) {
        r[0] = -u[1] - u[2];
        r[1] = u[0] + l[1] * u[1];
        r[2] = l[2] + u[2] * (u[0] - l[0]);
    }
    fn jacobian(&self, u: &[f64], l: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(3, 3, &[0.0, -1.0, -1.0, 1.0, l[1], 0.0, u[2], 0.0, u[0] - l[0]]);
    }
}

/// Rossler's first period doubling, located on the period-1 cycle branch
/// from a trajectory at c = 2.5 (a = b = 0.2), as Delphi's suite does.
fn rossler_period_doubling() -> CurvePoint {
    use bifurcata::run::{CycleRun, CycleSeed};
    let run = CycleRun {
        problem: &Rossler,
        model_name: "rossler".into(),
        model_source: "test".into(),
        lambda0: vec![2.5, 0.2, 0.2],
        active: 0,
        u0: vec![1.0, 1.0, 1.0],
        direction: 1,
        seed: CycleSeed::Trajectory { at: None, start: Some(vec![1.0, 1.0, 1.0]), settle: 400.0, search: 60.0, step: 1e-3 },
        intervals: 20,
        coll_points: 4,
        options: ContinuationOptions { parameter_min: 2.0, parameter_max: 4.0, max_step: 0.03, max_points: 400, ..ContinuationOptions::default() },
        cycle_max_points: None,
    }
    .run()
    .unwrap();
    let pd = run.branches[0].bifurcations.iter().find(|i| i.kind == BifurcationKind::PeriodDoubling).expect("a period doubling on Rossler's cycle branch");
    pd.point.clone()
}

#[test]
fn a_period_doubling_located_and_then_followed() {
    let pd = rossler_period_doubling();
    // The published value (Delphi located 2.8324453540).
    assert!((pd.lambda[0] - 2.8324).abs() < 1e-3, "located at c = {:.10}, against the published 2.8324", pd.lambda[0]);

    let (curve, x0, sigma) = start_cycle_curve(CycleCurveKind::PeriodDoubling, Rossler, &pd, 0, 1, 4).unwrap();
    // The antiperiodic operator is singular HERE (and its smallest singular
    // vector is a null vector, not just the least regular direction).
    assert!(sigma < 1e-6, "the antiperiodic operator is singular at the PD (smallest singular value {sigma:.3e})");
    assert_eq!(curve.system_dim(), 6 * curve.orbit().node_count() + 3, "x and v per node, then T, c, a: no h");
    // The residual BY BLOCK: the phase row carries the reference's own
    // error (its derivative jumps at mesh points), so lumping it in sets the
    // check to the loosest thing in it (Delphi: 5e-13 against 1.7e-5).
    let mut g = vec![0.0; curve.system_dim() - 1];
    curve.residual(&x0, &mut g);
    let nodes = curve.orbit().node_count();
    let coll_rows = 6 * (nodes - 1);
    let orbit_part = (0..coll_rows).filter(|r| r % 6 < 3).map(|r| g[r].abs()).fold(0.0, f64::max);
    let null_part = (0..coll_rows).filter(|r| r % 6 >= 3).map(|r| g[r].abs()).fold(0.0, f64::max);
    let boundary = g[coll_rows..coll_rows + 6].iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let norm = g[g.len() - 1].abs();
    // The orbit is the located point as the engine's corrector left it (to
    // its scaled tolerance; measured 9.6e-9), not re-solved as Delphi did
    // (5e-13): the curve's first correction finishes the job.
    assert!(orbit_part < 1e-7, "the orbit solves its own collocation there ({orbit_part:.3e})");
    assert!(null_part < 1e-10, "and the null vector its antiperiodic problem ({null_part:.3e}): which is what says this is a period doubling at all");
    assert!(boundary < 1e-9 && norm < 1e-12, "periodic x, antiperiodic v, unit v ({boundary:.3e}, {norm:.3e})");

    let opts = ContinuationOptions { parameter_min: 1.0, parameter_max: 6.0, initial_step: 0.01, max_step: 0.05, max_points: 26, detect_bifurcations: false, ..ContinuationOptions::default() };
    let mut engine = ContinuationEngine::new(&curve, opts);
    engine.initialise(&x0, 1).unwrap();
    engine.run();
    let last_x = engine.current_x().to_vec();
    let branch = engine.into_branch();
    let (first, last) = (&branch.points[0], branch.points.last().unwrap());
    assert!(branch.points.len() > 10, "{} points, c {:.5} -> {:.5}, a {:.5} -> {:.5}", branch.points.len(), first.lambda[0], last.lambda[0], first.lambda[1], last.lambda[1]);
    // Both parameters move (measured: c 2.8324 -> 2.9256, a 0.2 -> 0.1940 in
    // 25 steps, the direction of Delphi's baseline curve, c up and a down).
    assert!(last.lambda[0] - first.lambda[0] > 0.05 && first.lambda[1] - last.lambda[1] > 1e-3, "c rises and a falls along the curve (c {:.5} -> {:.5}, a {:.5} -> {:.5})", first.lambda[0], last.lambda[0], first.lambda[1], last.lambda[1]);

    // THE INDEPENDENT CHECK. The curve is an antiperiodic null vector in an
    // extended BVP; the multipliers come from the variational system with
    // Phi(0) = I, eigen-decomposed. At the far end of the curve a multiplier
    // computed that way sits at -1.
    let (inner, _, _) = curve.unpack(&last_x);
    let mut orbit = bifurcata::collocation::PeriodicOrbitSystem::new(Rossler, &[last.lambda[0], last.lambda[1], 0.2], 20, 4).unwrap();
    orbit.adopt_mesh(curve.orbit().mesh());
    orbit.set_reference(&inner);
    let (mult, trivial) = bifurcata::collocation::floquet_multipliers(&orbit, &inner).unwrap();
    let nearest = mult.iter().map(|z| ((z.re + 1.0).powi(2) + z.im * z.im).sqrt()).fold(f64::INFINITY, f64::min);
    assert!(nearest < 1e-8, "at the far end an independently computed multiplier sits at -1 to {nearest:.3e}");
    assert!(trivial < 1e-6, "with the trivial multiplier off by {trivial:.3e}, so the orbit is well resolved and that is worth reading");
}

#[test]
fn the_period_doubling_jacobian_and_shape() {
    // Central differences and a direct condensation, for the PD layout (no h,
    // three border columns, the antiperiodic row).
    let pd = rossler_period_doubling();
    let (curve, x0, _) = start_cycle_curve(CycleCurveKind::PeriodDoubling, Rossler, &pd, 0, 1, 4).unwrap();
    curve.set_auto_phase(false);
    let x: Vec<f64> = x0.iter().enumerate().map(|(k, v)| v * (1.0 + 0.05 * ((k as f64) * 0.9).sin())).collect();
    let dim = curve.system_dim();
    let mut analytic = Matrix::zeros(dim - 1, dim);
    curve.jacobian(&x, &mut analytic);
    let (mut gp, mut gm) = (vec![0.0; dim - 1], vec![0.0; dim - 1]);
    let mut worst: f64 = 0.0;
    for col in 0..dim {
        let step = 1e-6 * x[col].abs().max(1.0);
        let (mut xp, mut xm) = (x.clone(), x.clone());
        xp[col] += step;
        xm[col] -= step;
        curve.residual(&xp, &mut gp);
        curve.residual(&xm, &mut gm);
        for row in 0..dim - 1 {
            let fd = (gp[row] - gm[row]) / (2.0 * step);
            worst = worst.max((analytic[(row, col)] - fd).abs() / fd.abs().max(1.0));
        }
    }
    assert!(worst < 1e-6, "every entry agrees with central differences (worst {worst:.3e})");
    let mut a = Matrix::zeros(dim, dim);
    for i in 0..dim - 1 {
        for j in 0..dim {
            a[(i, j)] = analytic[(i, j)];
        }
    }
    for j in 0..dim {
        a[(dim - 1, j)] = 1.0 / (1.0 + j as f64);
    }
    let shape = curve.block_shape().unwrap();
    assert_eq!((shape.border_cols, shape.dim()), (3, dim));
    let condensed = bifurcata::condensation::CondensedLu::factor(&a, shape).expect("condensation accepts the PD shape");
    let rhs: Vec<f64> = (0..dim).map(|k| ((k as f64) * 0.37).sin()).collect();
    let (xc, xd) = (condensed.solve(&rhs).unwrap(), bifurcata::linalg::Lu::new(&a).unwrap().solve(&rhs).unwrap());
    let rel = xc.iter().zip(&xd).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max) / max_abs(&xd);
    assert!(rel < 1e-9, "the condensed solve agrees with the dense one ({rel:.3e})");
}
