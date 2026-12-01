//! Codimension-2 continuation (specification section 6.6), ported check by
//! check from the Delphi `Bifurcata.Tests.Codim2`.
//!
//! The specification calls the gradient of the bordered functional g "the
//! single most error-prone derivation in the library" and asks for it to be
//! tested against finite differences of g itself. The problems are chosen so
//! the checks are independent of each other:
//!
//! * `CuspNF`, u' = l1 + l2 u - u^3: one variable, so g is known by hand
//!   (g = 3u^2 - l2 with borders 1) - the only closed-form value of g.
//! * `Coupled2`: non-diagonal Jacobian, non-symmetric second derivatives, both
//!   parameters inside A, so a transposed index or swapped phi/psi shows.
//! * Goodwin(4): a real model at n = 4 with no special structure.
//! * The Brusselator, kept for the opposite reason: its g is identically 1
//!   with borders e_0, so its gradient proves nothing, and the test says so.

use bifurcata::codim2::{BorderedFunctional, FoldCurveSystem};
use bifurcata::continuation::{ContinuationEngine, ContinuationOptions, DefiningSystem};
use bifurcata::matrix::{Matrix, norm_inf};
use bifurcata::types::{BifurcationKind, Branch};
use bifurcata::problem::BifurcationProblem;
use bifurcata::test_problems::{Brusselator, GoodwinProblem};

fn close(actual: f64, expected: f64, tol: f64, what: &str) {
    assert!((actual - expected).abs() <= tol, "{what}: got {actual}, expected {expected} (tolerance {tol:e})");
}

fn max_abs_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
}

/// du/dt = l1 + l2 u - u^3. Parameters [l1, l2].
struct CuspNF;

impl BifurcationProblem for CuspNF {
    fn state_dim(&self) -> usize {
        1
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], lambda: &[f64], r: &mut [f64]) {
        r[0] = lambda[0] + lambda[1] * u[0] - u[0] * u[0] * u[0];
    }
    fn jacobian(&self, u: &[f64], lambda: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(1, 1, &[lambda[1] - 3.0 * u[0] * u[0]]);
    }
}

/// du/dt = l1 u v - u^2 + 3uv,  dv/dt = l2 u - v + 2v^2.
///
/// A = [[l1 v - 2u + 3v, l1 u + 3u], [l2, -1 + 4v]]: not symmetric, not
/// diagonal, and both parameters appear in A, so both components of g_lambda
/// are non-trivial (an earlier Delphi version had l1 additive, making g_l1
/// identically zero and half the check vacuous).
struct Coupled2;

impl BifurcationProblem for Coupled2 {
    fn state_dim(&self) -> usize {
        2
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], lambda: &[f64], r: &mut [f64]) {
        r[0] = lambda[0] * u[0] * u[1] - u[0] * u[0] + 3.0 * u[0] * u[1];
        r[1] = lambda[1] * u[0] - u[1] + 2.0 * u[1] * u[1];
    }
    fn jacobian(&self, u: &[f64], lambda: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(
            2,
            2,
            &[lambda[0] * u[1] - 2.0 * u[0] + 3.0 * u[1], lambda[0] * u[0] + 3.0 * u[0], lambda[1], -1.0 + 4.0 * u[1]],
        );
    }
}

/// The cusp normal form with a slaved second variable, dv/dt = -v. The fold
/// curve is the same cusp, but n = 2 exercises the block copy of F_u into DG,
/// the n-fold B contraction in g_u and the transpose behind psi; at n = 1 all
/// three are scalars and a mistake in any of them can hide.
struct CuspPlusSlave;

impl BifurcationProblem for CuspPlusSlave {
    fn state_dim(&self) -> usize {
        2
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], lambda: &[f64], r: &mut [f64]) {
        r[0] = lambda[0] + lambda[1] * u[0] - u[0] * u[0] * u[0];
        r[1] = -u[1];
    }
    fn jacobian(&self, u: &[f64], lambda: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(2, 2, &[lambda[1] - 3.0 * u[0] * u[0], 0.0, 0.0, -1.0]);
    }
}

/// The Bogdanov-Takens normal form: dx/dt = y, dy/dt = b1 + b2 x + x^2 + x y.
/// Parameters [b1, b2].
///
/// On equilibria A = [[0, 1], [b2 + 2x, x]], so folds have b2 = -2x and
/// b1 = x^2: the parabola b1 = b2^2/4. There A = [[0,1],[0,x]] with
/// eigenvalues 0 and x, so the zero is double at x = 0: the BT at (0, 0).
/// <p, q> = -x vanishes linearly there, and the fold coefficient, carrying
/// 1/<p,q>, has a pole: the trap the cusp test must not fall into.
struct BogdanovTakensNF;

impl BifurcationProblem for BogdanovTakensNF {
    fn state_dim(&self) -> usize {
        2
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], lambda: &[f64], r: &mut [f64]) {
        r[0] = u[1];
        r[1] = lambda[0] + lambda[1] * u[0] + u[0] * u[0] + u[0] * u[1];
    }
    fn jacobian(&self, u: &[f64], lambda: &[f64], j: &mut Matrix) {
        *j = Matrix::from_row_major(2, 2, &[0.0, 1.0, lambda[1] + 2.0 * u[0] + u[1], u[0]]);
    }
}

/// Zero-Hopf by construction: the cusp normal form in x, plus a decoupled
/// (y, z) block with eigenvalues (l2 - c) +/- i w. On the fold curve at
/// l2 = c a zero coexists with +/- i w: a ZH placed where it is wanted, at
/// l2 = 1.5 with omega = 2. The null vectors stay (1, 0, 0), so the BT test
/// is 1 and the fold coefficient is -3x: only the ZH branch is exercised.
struct ZeroHopfModel;

const ZH_C: f64 = 1.5;
const ZH_W: f64 = 2.0;

impl BifurcationProblem for ZeroHopfModel {
    fn state_dim(&self) -> usize {
        3
    }
    fn parameter_count(&self) -> usize {
        2
    }
    fn residual(&self, u: &[f64], lambda: &[f64], r: &mut [f64]) {
        let mu = lambda[1] - ZH_C;
        r[0] = lambda[0] + lambda[1] * u[0] - u[0] * u[0] * u[0];
        r[1] = mu * u[1] - ZH_W * u[2];
        r[2] = ZH_W * u[1] + mu * u[2];
    }
    fn jacobian(&self, u: &[f64], lambda: &[f64], j: &mut Matrix) {
        let mu = lambda[1] - ZH_C;
        *j = Matrix::from_row_major(3, 3, &[lambda[1] - 3.0 * u[0] * u[0], 0.0, 0.0, 0.0, mu, -ZH_W, 0.0, ZH_W, mu]);
    }
}

/// The closed-form gradients against finite differences of g, under whatever
/// borders the functional carries. `require_non_trivial` guards against two
/// zeros agreeing.
fn check_gradients_agree<P: BifurcationProblem>(bf: &mut BorderedFunctional<P>, u: &[f64], lambda: &[f64], what: &str, tol: f64, require_non_trivial: bool) {
    let g = bf.evaluate(u, lambda).unwrap_or_else(|e| panic!("{what}: g evaluates ({e})"));
    close(bf.dual_g(), g, 1e-9, &format!("{what}: the primal and transposed solves agree on g"));

    let gu = bf.gradient_u(u, lambda).unwrap_or_else(|e| panic!("{what}: g_u closed form ({e})"));
    let gu_fd = bf.gradient_u_by_fd(u, lambda).unwrap_or_else(|e| panic!("{what}: g_u by finite differences ({e})"));
    let d = max_abs_diff(&gu, &gu_fd);
    assert!(d < tol, "{what}: g_u closed form {gu:?} matches finite differences {gu_fd:?} (max |diff| = {d:.3e} < {tol:e})");
    if require_non_trivial {
        assert!(norm_inf(&gu) > 1e-3, "{what}: g_u is not identically zero (|g_u|_inf = {:.3e}), so that comparison is not two zeros agreeing", norm_inf(&gu));
    }

    let gl = bf.gradient_lambda(u, lambda).unwrap_or_else(|e| panic!("{what}: g_lambda ({e})"));
    let gl_fd = bf.gradient_lambda_by_fd(u, lambda).unwrap_or_else(|e| panic!("{what}: g_lambda by finite differences ({e})"));
    let d = max_abs_diff(&gl, &gl_fd);
    assert!(d < tol, "{what}: g_lambda {gl:?} matches finite differences {gl_fd:?} (max |diff| = {d:.3e} < {tol:e})");
}

// ---- Codim-2: the bordered functional on a known case ----

#[test]
fn bordered_functional_on_the_cusp_normal_form() {
    let mut bf = BorderedFunctional::new(CuspNF).unwrap();

    // Away from the fold: A = l2 - 3u^2 = 0.25, so g = -0.25.
    let (u, lambda) = ([0.5], [0.0, 1.0]);
    let g = bf.evaluate(&u, &lambda).expect("cusp: g evaluates");
    close(g, 3.0 * 0.25 - 1.0, 1e-12, "cusp: g = 3u^2 - l2, by hand from the 2x2 bordered system");

    let gu = bf.gradient_u(&u, &lambda).expect("cusp: g_u computed");
    close(gu[0], 6.0 * 0.5, 1e-6, "cusp: g_u = 6u = 3, the hand-computed value");

    let gl = bf.gradient_lambda(&u, &lambda).expect("cusp: g_lambda computed");
    close(gl[0], 0.0, 1e-6, "cusp: g_l1 = 0 - the fold condition does not see l1");
    close(gl[1], -1.0, 1e-6, "cusp: g_l2 = -1, the hand-computed value");

    // AT the fold A = 0; the bordered solve is perfectly ordinary there.
    let u = [(1.0f64 / 3.0).sqrt()];
    let g = bf.evaluate(&u, &lambda).expect("cusp: the bordered solve succeeds AT the fold, where A is singular");
    close(g, 0.0, 1e-12, "cusp: g = 0 at the fold, which makes it the fold test function");

    check_gradients_agree(&mut bf, &u, &lambda, "cusp at the fold", 1e-6, true);
}

// ---- Codim-2: gradients against finite differences of g ----

#[test]
fn gradients_against_finite_differences_of_g() {
    let mut bf = BorderedFunctional::new(Coupled2).unwrap();
    let (u, lambda) = ([0.7, -0.4], [0.3, 1.5]);
    check_gradients_agree(&mut bf, &u, &lambda, "coupled, default borders", 1e-6, true);

    // The borders define g; after re-bordering g and its gradients change
    // together and must stay consistent.
    let v_before = bf.border_v().to_vec();
    bf.reborder_from_last().expect("coupled: re-bordering on phi and psi");
    assert!(max_abs_diff(&v_before, bf.border_v()) > 1e-3, "coupled: re-bordering actually changed the borders");
    check_gradients_agree(&mut bf, &u, &lambda, "coupled, adaptive borders", 1e-6, true);

    // A different point, to be sure nothing was memoised.
    check_gradients_agree(&mut bf, &[-1.1, 0.9], &[-0.2, 0.6], "coupled, second point", 1e-6, true);
}

// ---- A real model, and a documented degenerate one ----

#[test]
fn gradients_on_goodwin() {
    // Goodwin(4), dimension 4, no special structure at this point. (The
    // Delphi test passes lambda = (1, 6); Goodwin reads only lambda[0], so
    // the second gradient entry is zero both ways.)
    let mut bf = BorderedFunctional::new(GoodwinProblem::new(4)).unwrap();
    check_gradients_agree(&mut bf, &[0.6, 0.7, 0.8, 0.9], &[1.0, 6.0], "Goodwin(4)", 1e-5, true);
}

#[test]
fn brusselator_g_is_identically_one() {
    // A = [[a, b], [-a-1, -b]]: with borders e_0 the solve gives
    // g = -(a + b phi_1) = 1 whatever u, A and B are, so g_u = 0 exactly and
    // comparing it against finite differences proves nothing. Asserted so
    // that nobody reads a passing Brusselator line as evidence.
    let mut bf = BorderedFunctional::new(Brusselator).unwrap();
    let u = Brusselator::equilibrium(1.0, 2.0);
    let lambda = [1.0, 2.0];
    let g = bf.evaluate(&u, &lambda).expect("Brusselator: g evaluates");
    close(g, 1.0, 1e-12, "Brusselator: g = 1 identically with borders e_0, NOT evidence about the gradient");
    let gu = bf.gradient_u(&u, &lambda).expect("Brusselator: g_u computed");
    close(norm_inf(&gu), 0.0, 1e-8, "Brusselator: g_u is exactly zero, so this model cannot test the gradient");
}

// ---- Codim-2: borders orthogonal to the null vector ----

#[test]
fn bad_borders_are_reported() {
    // For n = 1 the only degenerate border is the zero vector, which
    // set_borders accepts but the solve cannot use.
    let mut bf = BorderedFunctional::new(CuspNF).unwrap();
    bf.set_borders(&[0.0], &[0.0]).unwrap();
    let e = bf.evaluate(&[0.5], &[0.0, 1.0]).expect_err("a zero border makes the bordered matrix singular and the failure is reported");
    assert!(e.detail.contains("border"), "the message points at the borders rather than at the model: {}", e.detail);
}

// ---- Codim-2: continuing a fold curve ----
//
// The cusp normal form has its fold curve in closed form: F = 0 and
// F_u = l2 - 3u^2 = 0 give u = +/- sqrt(l2/3) and l1 = -2u^3, so
//
//     l1 = -2 (l2/3)^(3/2) on u = +sqrt(l2/3),   l1 = +2 (l2/3)^(3/2) on u < 0,
//
// meeting at the origin. Every accepted point must land on it: an external
// check that nothing in the library knows.

/// The defining system's Jacobian against central differences of its own
/// residual. The curve tests do NOT cover it: Newton converges with a wrong
/// Jacobian, only more slowly (Delphi zeroed the fold row's parameter columns
/// and every curve check still passed; only the point count moved, 33 to 49).
fn check_defining_jacobian(sys: &dyn DefiningSystem, x: &[f64], what: &str, tol: f64) {
    let n = sys.system_dim();
    let mut dg = Matrix::zeros(n - 1, n);
    sys.jacobian(x, &mut dg);
    let (mut worst, mut at) = (0.0, (0, 0));
    for col in 0..n {
        let h = 1e-6 * x[col].abs().max(1.0);
        let (mut xp, mut xm) = (x.to_vec(), x.to_vec());
        xp[col] += h;
        xm[col] -= h;
        let (mut rp, mut rm) = (vec![0.0; n - 1], vec![0.0; n - 1]);
        sys.residual(&xp, &mut rp);
        sys.residual(&xm, &mut rm);
        for row in 0..n - 1 {
            let d = (dg[(row, col)] - (rp[row] - rm[row]) / (2.0 * h)).abs();
            if d > worst {
                worst = d;
                at = (row, col);
            }
        }
    }
    assert!(
        worst < tol,
        "{what}: the defining-system Jacobian matches central differences of its residual (worst |diff| = {worst:.3e} at row {}, column {}; tol {tol:e})",
        at.0,
        at.1
    );
}

fn cusp_options() -> ContinuationOptions {
    ContinuationOptions { parameter_min: 0.05, parameter_max: 3.0, max_points: 400, ..ContinuationOptions::default() }
}

/// Trace a fold curve of a cusp-type problem from (u0, l2 = 1) with x =
/// (u, l2, l1): parameter p = 1 (l2) primary, q = 0 (l1).
fn trace_cusp<P: BifurcationProblem>(problem: P, u0: &[f64], direction: i32, check_jacobian: bool, what: &str) -> Branch {
    let opts = cusp_options();
    let sys = FoldCurveSystem::new(problem, &[0.0, 1.0], 1, 0, &opts).unwrap();
    let x0 = sys.pack(u0, 1.0, -2.0 * u0[0].powi(3));
    sys.seed_borders(&x0).unwrap_or_else(|e| panic!("{what}: borders seeded from the null vector at the start ({e})"));
    if check_jacobian {
        check_defining_jacobian(&sys, &x0, what, 1e-6);
    }
    let mut engine = ContinuationEngine::new(sys, opts);
    engine.initialise(&x0, direction).unwrap_or_else(|e| panic!("{what}: the starting point corrects onto the curve ({e})"));
    engine.run();
    engine.into_branch()
}

/// Worst deviations from the closed form on the half of sign `half`:
/// (|u - u*| and any slaved variable, |l1 - l1*|), skipping l2 < 0.
fn worst_against_cusp(branch: &Branch, half: f64) -> (f64, f64) {
    let (mut wu, mut wl) = (0.0f64, 0.0f64);
    for p in &branch.points {
        let (l1, l2) = (p.lambda[0], p.lambda[1]);
        if l2 < 0.0 {
            continue;
        }
        let u_star = half * (l2 / 3.0).sqrt();
        wu = wu.max((p.u[0] - u_star).abs());
        for v in &p.u[1..] {
            wu = wu.max(v.abs());
        }
        wl = wl.max((l1 + 2.0 * u_star.powi(3)).abs());
    }
    (wu, wl)
}

fn span_l2(branch: &Branch) -> (f64, f64) {
    branch.points.iter().map(|p| p.lambda[1]).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)))
}

#[test]
fn fold_curve_of_the_cusp_against_its_closed_form() {
    let branch = trace_cusp(CuspNF, &[(1.0f64 / 3.0).sqrt()], 1, true, "fold curve at the start");
    assert!(branch.points.len() > 20, "fold curve: the curve was traced ({} points)", branch.points.len());
    let (lo, hi) = span_l2(&branch);
    assert!(hi - lo > 1.0, "fold curve: it covered a real span of l2 ({lo:.4} to {hi:.4}), so the check is not about one point");
    let (wu, wl) = worst_against_cusp(&branch, 1.0);
    assert!(wu < 1e-8, "fold curve: u = sqrt(l2/3) at every point (worst |diff| = {wu:.3e})");
    assert!(wl < 1e-8, "fold curve: l1 = -2 (l2/3)^(3/2) at every point (worst |diff| = {wl:.3e})");
}

#[test]
fn fold_curve_from_the_other_side_finds_the_other_half() {
    // If the sign of the null vector or of g leaked into the answer, both
    // starts would converge onto the same half.
    let branch = trace_cusp(CuspNF, &[-(1.0f64 / 3.0).sqrt()], 1, false, "fold curve (lower half)");
    assert!(branch.points.len() > 20, "fold curve (lower half): traced ({} points)", branch.points.len());
    let (_, wl) = worst_against_cusp(&branch, -1.0);
    assert!(wl < 1e-8, "fold curve: the u < 0 start traces the OTHER half, l1 = +2 (l2/3)^(3/2) (worst |diff| = {wl:.3e})");
}

#[test]
fn fold_curve_toward_the_cusp() {
    // The demanding direction: as l2 -> 0 the two fold branches merge and the
    // curve's own tangent turns.
    let branch = trace_cusp(CuspNF, &[(1.0f64 / 3.0).sqrt()], -1, false, "toward the cusp");
    let (lo, _) = span_l2(&branch);
    assert!(lo < 0.2, "toward the cusp: it got close to l2 = 0 (reached {lo:.4}), where the two fold branches merge");
    let (_, wl) = worst_against_cusp(&branch, 1.0);
    assert!(wl < 1e-8, "toward the cusp: still on l1 = -2 (l2/3)^(3/2) (worst |diff| = {wl:.3e})");
}

#[test]
fn fold_curve_in_two_variables() {
    let branch = trace_cusp(CuspPlusSlave, &[(1.0f64 / 3.0).sqrt(), 0.0], 1, true, "cusp in 2 variables");
    let (_, hi) = span_l2(&branch);
    assert!(hi > 2.0, "cusp in 2 variables: traced out to l2 = {hi:.4}");
    let (wu, wl) = worst_against_cusp(&branch, 1.0);
    assert!(wu < 1e-8, "cusp in 2 variables: u = sqrt(l2/3) and v = 0 throughout (worst |diff| = {wu:.3e})");
    assert!(wl < 1e-8, "cusp in 2 variables: l1 matches the closed form (worst |diff| = {wl:.3e}), so the n>1 indexing in DG and the n-fold B contraction are right");
}

#[test]
fn fold_curve_jacobian_on_a_non_symmetric_problem() {
    // Not in Delphi's suite. Every cusp problem above has a symmetric F_u
    // (1x1, or diagonal), so a transposed F_u block in DG passed all of them;
    // found by mutation. Coupled2's Jacobian is neither symmetric nor
    // diagonal. The point need not be on a fold: the identity holds anywhere.
    let sys = FoldCurveSystem::new(Coupled2, &[0.3, 1.5], 0, 1, &ContinuationOptions::default()).unwrap();
    let x = sys.pack(&[0.7, -0.4], 0.3, 1.5);
    sys.seed_borders(&x).unwrap();
    check_defining_jacobian(&sys, &x, "Coupled2 fold system", 1e-6);
    // And with the parameters the other way round, x = (u, l2, l1).
    let sys = FoldCurveSystem::new(Coupled2, &[0.3, 1.5], 1, 0, &ContinuationOptions::default()).unwrap();
    let x = sys.pack(&[-1.1, 0.9], 0.6, -0.2);
    sys.seed_borders(&x).unwrap();
    check_defining_jacobian(&sys, &x, "Coupled2 fold system, parameters swapped", 1e-6);
}

// ---- Codim-2: cusp, Bogdanov-Takens and zero-Hopf detection ----

fn run_fold_curve<P: BifurcationProblem>(problem: P, lambda0: &[f64], u0: &[f64], (value_p, value_q): (f64, f64), direction: i32, opts: ContinuationOptions, what: &str) -> Branch {
    let sys = FoldCurveSystem::new(problem, lambda0, 1, 0, &opts).unwrap();
    let x0 = sys.pack(u0, value_p, value_q);
    sys.seed_borders(&x0).unwrap_or_else(|e| panic!("{what}: borders seeded ({e})"));
    let mut engine = ContinuationEngine::new(sys, opts);
    engine.initialise(&x0, direction).unwrap_or_else(|e| panic!("{what}: initialised ({e})"));
    engine.run();
    engine.into_branch()
}

fn count(branch: &Branch, kind: BifurcationKind) -> usize {
    branch.bifurcations.iter().filter(|b| b.kind == kind).count()
}

#[test]
fn cusp_detected_on_the_cusp_normal_form() {
    // Parametrised by u the fold curve is l2 = 3u^2, l1 = -2u^3: smooth
    // through the origin, so continuation runs straight through the cusp and
    // a = -3u changes sign there.
    let opts = ContinuationOptions { parameter_min: -0.5, parameter_max: 1.5, max_points: 600, ..ContinuationOptions::default() };
    let u_star = (1.0f64 / 3.0).sqrt();
    let branch = run_fold_curve(CuspNF, &[0.0, 1.0], &[u_star], (1.0, -2.0 * u_star.powi(3)), -1, opts, "cusp detection");
    let cusps: Vec<_> = branch.bifurcations.iter().filter(|b| b.kind == BifurcationKind::Cusp).collect();
    assert!(!cusps.is_empty(), "cusp detection: a cusp was found ({} bifurcations in all)", branch.bifurcations.len());
    let best = cusps.iter().map(|b| b.point.lambda[1].abs()).fold(f64::INFINITY, f64::min);
    assert!(best < 1e-4, "cusp detection: it sits at l2 = 0, the analytic cusp point (|l2| = {best:.3e})");
}

#[test]
fn bogdanov_takens_detected_and_not_mistaken_for_a_cusp() {
    // Through (b1, b2) = (0, 0) the fold coefficient changes sign through its
    // POLE: a BT must be reported and a cusp must not.
    let opts = ContinuationOptions { parameter_min: -1.5, parameter_max: 1.5, max_points: 600, ..ContinuationOptions::default() };
    // x = 0.5 gives b2 = -1, b1 = 0.25, y = 0.
    let branch = run_fold_curve(BogdanovTakensNF, &[0.25, -1.0], &[0.5, 0.0], (-1.0, 0.25), 1, opts, "BT detection");

    let worst = branch.points.iter().map(|p| (p.lambda[0] - p.lambda[1] * p.lambda[1] / 4.0).abs()).fold(0.0, f64::max);
    assert!(worst < 1e-8, "BT detection: the curve is the parabola b1 = b2^2/4 (worst |diff| = {worst:.3e})");

    let bts: Vec<_> = branch.bifurcations.iter().filter(|b| b.kind == BifurcationKind::BogdanovTakens).collect();
    assert!(!bts.is_empty(), "BT detection: a Bogdanov-Takens point was found");
    let best = bts.iter().map(|b| b.point.lambda[1].abs()).fold(f64::INFINITY, f64::min);
    assert!(best < 1e-4, "BT detection: it sits at b2 = 0, the analytic BT point (|b2| = {best:.3e})");
    assert_eq!(count(&branch, BifurcationKind::Cusp), 0, "BT detection: NO cusp reported - the fold coefficient changes sign through its pole, not through zero");
    assert_eq!(count(&branch, BifurcationKind::ZeroHopf), 0, "BT detection: no zero-Hopf either - the bialternate determinant vanishes at a double zero too");
    // The bialternate zero at the double eigenvalue would otherwise come out
    // as a neutral saddle (two real eigenvalues, both 0, summing to zero).
    // Counting everything is what makes its suppression visible.
    let kinds: Vec<_> = branch.bifurcations.iter().map(|b| b.kind).collect();
    assert_eq!(branch.bifurcations.len(), 1, "BT detection: exactly one bifurcation on the whole curve, the bialternate zero suppressed rather than relabelled: {kinds:?}");
}

#[test]
fn bogdanov_takens_declines_name_their_reasons() {
    // Not in Delphi's suite. At the BT both the cusp and the ZH test
    // functions change sign too; each must be declined for the RIGHT reason.
    // (Without the ZH double-zero guard the later spectrum checks still
    // decline it, so the count above cannot tell; found by mutation.)
    let opts = ContinuationOptions { parameter_min: -1.5, parameter_max: 1.5, max_points: 600, ..ContinuationOptions::default() };
    let sys = FoldCurveSystem::new(BogdanovTakensNF, &[0.25, -1.0], 1, 0, &opts).unwrap();
    let x0 = sys.pack(&[0.5, 0.0], -1.0, 0.25);
    sys.seed_borders(&x0).unwrap();
    let mut engine = ContinuationEngine::new(sys, opts);
    let declined = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
    let sink = declined.clone();
    engine.on_declined(move |d| sink.borrow_mut().push((d.kind, d.detail.clone())));
    engine.initialise(&x0, 1).unwrap();
    engine.run();
    let declined = declined.borrow();
    let cusp = declined.iter().find(|(k, _)| *k == BifurcationKind::Cusp).expect("the cusp test's sign change at the BT was declined");
    assert!(cusp.1.contains("pole"), "the cusp candidate is declined as a's pole: {}", cusp.1);
    let zh = declined.iter().find(|(k, _)| *k == BifurcationKind::ZeroHopf).expect("the ZH test's sign change at the BT was declined");
    assert!(zh.1.contains("double"), "the ZH candidate is declined because the zero is double: {}", zh.1);
}

#[test]
fn fold_coefficient_along_the_bogdanov_takens_curve() {
    // Not in Delphi's suite: the VALUE of the cusp test function, which no
    // detection test reads (dropping the division by <p,q>, or forming
    // B(p,p) for B(q,q), passed them all; found by mutation). On the BT
    // normal form's fold curve q = (1,0), p ~ (-x, 1), B(q,q) = (0, 2), so
    // a = 1/2 <p,B(q,q)> / <p,q> = -1/x: |a| = 1/|x| whatever the signs of p
    // and q. <p,q> != 1 here, unlike the cusp normal form's.
    let opts = ContinuationOptions { parameter_min: -1.5, parameter_max: 1.5, max_points: 600, ..ContinuationOptions::default() };
    let branch = run_fold_curve(BogdanovTakensNF, &[0.25, -1.0], &[0.5, 0.0], (-1.0, 0.25), 1, opts, "fold coefficient");
    let mut checked = 0;
    for p in branch.points.iter().filter(|p| p.u[0].abs() > 0.1) {
        let a = p.test_functions[0];
        let expected = 1.0 / p.u[0].abs();
        assert!((a.abs() - expected).abs() < 1e-5 * expected, "fold coefficient at x = {:.4}: |a| = {:.8}, closed form 1/|x| = {expected:.8}", p.u[0], a.abs());
        checked += 1;
    }
    assert!(checked > 10, "fold coefficient: checked at {checked} points");
}

#[test]
fn zero_hopf_detected_where_it_was_built() {
    let opts = ContinuationOptions { parameter_min: 0.5, parameter_max: 2.5, max_points: 600, ..ContinuationOptions::default() };
    let u_star = (1.0f64 / 3.0).sqrt();
    let branch = run_fold_curve(ZeroHopfModel, &[0.0, 1.0], &[u_star, 0.0, 0.0], (1.0, -2.0 * u_star.powi(3)), 1, opts, "ZH detection");
    let zhs: Vec<_> = branch.bifurcations.iter().filter(|b| b.kind == BifurcationKind::ZeroHopf).collect();
    assert!(!zhs.is_empty(), "ZH detection: a zero-Hopf point was found");
    let best_l = zhs.iter().map(|b| (b.point.lambda[1] - ZH_C).abs()).fold(f64::INFINITY, f64::min);
    let best_w = zhs.iter().map(|b| (b.normal_form.get_or("omega", 0.0) - ZH_W).abs()).fold(f64::INFINITY, f64::min);
    assert!(best_l < 1e-5, "ZH detection: at l2 = {ZH_C}, where the pair becomes imaginary by construction (|diff| = {best_l:.3e})");
    assert!(best_w < 1e-5, "ZH detection: with omega = {ZH_W}, the frequency the model was built with (|diff| = {best_w:.3e})");
    assert_eq!(count(&branch, BifurcationKind::BogdanovTakens), 0, "ZH detection: not mistaken for a BT - the zero eigenvalue here is simple");
}

#[test]
fn fold_curve_reborders_at_each_point() {
    // Not in Delphi's suite: the hook itself. From deliberately skewed
    // borders (0.8, 0.6), re-bordering brings v back to the null direction
    // (1, 0) of CuspPlusSlave; with it off, v stays put.
    let opts = cusp_options();
    let u_star = (1.0f64 / 3.0).sqrt();
    for on in [true, false] {
        let sys = FoldCurveSystem::new(CuspPlusSlave, &[0.0, 1.0], 1, 0, &opts).unwrap();
        let x0 = sys.pack(&[u_star, 0.0], 1.0, -2.0 * u_star.powi(3));
        sys.set_borders(&[0.8, 0.6], &[0.8, 0.6]).unwrap();
        sys.set_auto_reborder(on);
        let mut engine = ContinuationEngine::new(&sys, opts.clone());
        engine.initialise(&x0, 1).unwrap();
        for _ in 0..5 {
            engine.step();
        }
        let v = sys.functional().border_v().to_vec();
        if on {
            assert!((v[0] - 1.0).abs() < 1e-9 && v[1].abs() < 1e-9, "re-bordering on: v follows the null vector (1, 0): {v:?}");
        } else {
            assert!(v == [0.8, 0.6], "re-bordering off: v stays where it was put: {v:?}");
        }
    }
}
