//! Periodic orbits by collocation (specification section 7), ported check by
//! check from the Delphi `Bifurcata.Tests.Collocation`.
//!
//! The load-bearing check is an orbit whose shape, radius and period are all
//! known in closed form. The Hopf normal form
//!
//! ```text
//! x' = mu x - w y - x (x^2 + y^2)
//! y' = w x + mu y - y (x^2 + y^2)
//! ```
//!
//! has, for mu > 0, the exact solution x = sqrt(mu) cos(w t),
//! y = sqrt(mu) sin(w t): a circle of radius sqrt(mu) with period 2 pi / w.
//! Nothing there is approximate, so the solve is checked against it outright.
//! The other checks are of the pieces the assembly rests on: the Gauss rule
//! must integrate exactly to its order, because an error there gives a solve
//! that converges neatly to slightly the wrong answer.

use bifurcata::collocation::{GaussRule, LagrangeBasis, PeriodicOrbitSystem};
use bifurcata::matrix::Matrix;
use bifurcata::newton::{NewtonOptions, NewtonSolver, NonlinearSystem};
use bifurcata::problem::BifurcationProblem;

fn close(actual: f64, expected: f64, tol: f64, what: &str) {
    assert!((actual - expected).abs() <= tol, "{what}: got {actual}, expected {expected} (tolerance {tol:e})");
}

/// The Hopf normal form. Parameters [mu, omega].
struct HopfCircle;

impl BifurcationProblem for HopfCircle {
    fn state_dim(&self) -> usize {
        2
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], l: &[f64], r: &mut [f64]) {
        let rr = u[0] * u[0] + u[1] * u[1];
        r[0] = l[0] * u[0] - l[1] * u[1] - u[0] * rr;
        r[1] = l[1] * u[0] + l[0] * u[1] - u[1] * rr;
    }
    fn jacobian(&self, u: &[f64], l: &[f64], j: &mut Matrix) {
        let rr = u[0] * u[0] + u[1] * u[1];
        *j = Matrix::from_row_major(
            2,
            2,
            &[l[0] - rr - 2.0 * u[0] * u[0], -l[1] - 2.0 * u[0] * u[1], l[1] - 2.0 * u[1] * u[0], l[0] - rr - 2.0 * u[1] * u[1]],
        );
    }
}

/// The analytic Jacobian against central differences of the residual.
fn check_jacobian(sys: &dyn NonlinearSystem, x: &[f64], what: &str) {
    let n = sys.dim();
    let mut j = Matrix::zeros(n, n);
    sys.jacobian(x, &mut j);
    let (mut worst, mut at) = (0.0, (0, 0));
    let (mut rp, mut rm) = (vec![0.0; n], vec![0.0; n]);
    for col in 0..n {
        let h = 1e-7 * x[col].abs().max(1.0);
        let (mut xp, mut xm) = (x.to_vec(), x.to_vec());
        xp[col] += h;
        xm[col] -= h;
        sys.residual(&xp, &mut rp);
        sys.residual(&xm, &mut rm);
        for row in 0..n {
            let d = (j[(row, col)] - (rp[row] - rm[row]) / (2.0 * h)).abs();
            if d > worst {
                worst = d;
                at = (row, col);
            }
        }
    }
    assert!(worst < 1e-5, "{what}: the collocation Jacobian matches central differences of its residual (worst |diff| = {worst:.3e} at row {}, column {})", at.0, at.1);
}

fn solve(sys: &dyn NonlinearSystem, x: &mut [f64]) -> Result<(), String> {
    NewtonSolver::new(NewtonOptions::default()).solve(sys, x).map(|_| ()).map_err(|e| e.detail)
}

// ---- Collocation: the Gauss-Legendre rule ----

#[test]
fn the_gauss_legendre_rule() {
    for k in 1..=6 {
        let g = GaussRule::new(k).unwrap();
        assert_eq!(g.len(), k, "{k}-point rule built");
        // A k-point rule integrates degree 2k-1 exactly; one degree more
        // would fail, which is what pins the order.
        let worst = (0..2 * k as i32).map(|deg| (g.nodes.iter().zip(&g.weights).map(|(z, w)| w * z.powi(deg)).sum::<f64>() - 1.0 / (deg + 1) as f64).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-13, "the {k}-point rule integrates every polynomial up to degree {} exactly (worst error {worst:.3e})", 2 * k - 1);
        let beyond = (g.nodes.iter().zip(&g.weights).map(|(z, w)| w * z.powi(2 * k as i32)).sum::<f64>() - 1.0 / (2 * k + 1) as f64).abs();
        // The error one degree past is small for larger k (9e-8 at k = 6),
        // but well clear of round-off, which is the distinction.
        assert!(beyond > 1e-11, "and NOT degree {} (error {beyond:.3e}): the order is exactly what it claims", 2 * k);
        close(g.weights.iter().sum(), 1.0, 1e-13, &format!("the {k}-point weights sum to 1 over [0,1]"));
        assert!(g.nodes.iter().all(|&z| z > 0.0 && z < 1.0) && g.nodes.windows(2).all(|w| w[0] < w[1]), "the {k} nodes are interior and increasing: {:?}", g.nodes);
    }
    assert!(GaussRule::new(0).is_err() && GaussRule::new(13).is_err(), "outside 1..12 is refused");
}

#[test]
fn the_lagrange_basis() {
    // Not in Delphi's suite as such, but the header names it: the basis must
    // sum to one (a partition of unity) and its derivatives to zero, at every
    // collocation point; and it must reproduce t^m exactly.
    for m in 1..=6 {
        let g = GaussRule::new(m).unwrap();
        let b = LagrangeBasis::new(m, &g);
        for (c, &z) in g.nodes.iter().enumerate() {
            close(b.value[c].iter().sum(), 1.0, 1e-12, &format!("m = {m}: the basis sums to 1 at point {c}"));
            close(b.deriv[c].iter().sum(), 0.0, 1e-10, &format!("m = {m}: its derivatives sum to 0 at point {c}"));
            let tm: f64 = (0..=m).map(|k| b.value[c][k] * (k as f64 / m as f64).powi(m as i32)).sum();
            let dtm: f64 = (0..=m).map(|k| b.deriv[c][k] * (k as f64 / m as f64).powi(m as i32)).sum();
            close(tm, z.powi(m as i32), 1e-12, &format!("m = {m}: it reproduces t^m"));
            close(dtm, m as f64 * z.powi(m as i32 - 1), 1e-10, &format!("m = {m}: and its derivative"));
        }
    }
}

// ---- Collocation: an orbit known in closed form ----

const MU: f64 = 0.64;
const OMEGA: f64 = 1.7;

#[test]
fn an_orbit_known_in_closed_form() {
    let (exact_r, exact_t) = (MU.sqrt(), 2.0 * std::f64::consts::PI / OMEGA);
    let mut sys = PeriodicOrbitSystem::new(HopfCircle, &[MU, OMEGA], 20, 4).unwrap();
    // q = (1, -i), the eigenvector for +i omega; the guess 5% off in radius
    // and 2% in period, so the solve has work to do.
    let mut x = sys.guess_from_circle(&[0.0, 0.0], &[1.0, 0.0], &[0.0, -1.0], 0.95 * exact_r, 1.02 * exact_t);
    check_jacobian(&sys, &x, "at the initial guess");
    solve(&sys, &mut x).expect("the collocation system converged");
    // On the SIGNED period: the conjugate eigenvector would give -T.
    close(sys.period_of(&x), exact_t, 1e-8, "the period is 2 pi / omega");
    close(sys.max_radius(&x, &[0.0, 0.0]), exact_r, 1e-8, "the orbit radius is sqrt(mu)");
    // A solve that got the period right but distorted the shape would pass
    // both checks above and fail this one.
    close(sys.max_radius(&x, &[0.0, 0.0]) - sys.min_radius(&x, &[0.0, 0.0]), 0.0, 1e-8, "and it is a circle: max radius - min radius");
    check_jacobian(&sys, &x, "at the solution");
}

#[test]
fn the_conjugate_direction_gives_the_negative_period() {
    // Not in Delphi's suite: the trap the predictor sets, shown springing.
    // With q's conjugate the guess circles the other way and the solve finds
    // the same circle with T < 0, a valid solution of the boundary value
    // problem.
    let exact_t = 2.0 * std::f64::consts::PI / OMEGA;
    let mut sys = PeriodicOrbitSystem::new(HopfCircle, &[MU, OMEGA], 20, 4).unwrap();
    let mut x = sys.guess_from_circle(&[0.0, 0.0], &[1.0, 0.0], &[0.0, 1.0], 0.95 * MU.sqrt(), -1.02 * exact_t);
    solve(&sys, &mut x).expect("converged");
    close(sys.period_of(&x), -exact_t, 1e-8, "the reversed circle has period -2 pi / omega");
}

#[test]
fn the_phase_reference_derivative() {
    // Not in Delphi's suite (found by mutation: a wrong reference derivative
    // still pins the phase, so the orbit tests cannot see it). On the circle
    // r (cos 2 pi t, sin 2 pi t) sampled at the nodes, the stored derivative
    // must be 2 pi r (-sin 2 pi t, cos 2 pi t) to the interpolation error of
    // a degree-4 polynomial on 20 intervals (h^4 ~ 6e-6 relative).
    let mut sys = PeriodicOrbitSystem::new(HopfCircle, &[MU, OMEGA], 20, 4).unwrap();
    let r = MU.sqrt();
    let x = sys.guess_from_circle(&[0.0, 0.0], &[1.0, 0.0], &[0.0, -1.0], r, 1.0);
    let d = sys.reference_derivative().expect("a reference is set").to_vec();
    let tau = 2.0 * std::f64::consts::PI;
    let mut worst = 0.0f64;
    for node in 0..sys.node_count() {
        let t = tau * sys.node_time(node);
        worst = worst.max((d[2 * node] + tau * r * t.sin()).abs()).max((d[2 * node + 1] - tau * r * t.cos()).abs());
    }
    assert!(worst < 1e-4 * tau * r, "the reference derivative at every node matches the circle's (worst |diff| = {worst:.3e})");
    assert!(x.len() == sys.dim(), "the guess is a full unknown vector");
}

// ---- Collocation: refinement improves the answer ----

#[test]
fn refinement_improves_the_answer() {
    // Collocation at m Gauss points is superconvergent at the mesh points, at
    // order 2m = 8, against m + 1 = 5 for a plain degree-m interpolant. The
    // order from the coarsest and finest meshes is asserted loosely (round-
    // off floors the error, and the period is one functional of the
    // solution): anything above 6 rules out the h^5 behaviour.
    let exact_t = 2.0 * std::f64::consts::PI / OMEGA;
    let mut errors = Vec::new();
    for nint in 5..=8 {
        let mut sys = PeriodicOrbitSystem::new(HopfCircle, &[MU, OMEGA], nint, 4).unwrap();
        let mut x = sys.guess_from_circle(&[0.0, 0.0], &[1.0, 0.0], &[0.0, -1.0], 0.9 * MU.sqrt(), 1.05 * exact_t);
        solve(&sys, &mut x).unwrap_or_else(|e| panic!("NInt = {nint}: did not converge ({e})"));
        let err = (sys.period_of(&x) - exact_t).abs();
        assert!(err < 1e-6, "NInt = {nint}: the period is right to {err:.3e}");
        if let Some(&(_, prev)) = errors.last() {
            assert!(err <= prev * 1.5, "NInt = {nint}: refining did not make it worse (error {err:.3e}, previous {prev:.3e})");
        }
        errors.push((nint, err));
    }
    let ((n0, e0), (n1, e1)) = (errors[0], errors[errors.len() - 1]);
    let order = (e0 / e1).ln() / (n1 as f64 / n0 as f64).ln();
    assert!(order > 6.0, "the observed order of convergence is {order:.2}: the 2m = 8 superconvergence of collocation at Gauss points, not the m + 1 = 5 of a degree-m interpolant");
}
