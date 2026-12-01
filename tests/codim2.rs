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

use bifurcata::codim2::BorderedFunctional;
use bifurcata::matrix::{Matrix, norm_inf};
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
