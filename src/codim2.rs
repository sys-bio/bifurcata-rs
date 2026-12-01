//! Codimension-2 continuation (specification section 6.6, milestone M4).
//!
//! This module starts with the piece everything else stands on: the scalar
//! functional g whose vanishing marks a fold, obtained from a bordered solve
//! rather than from a determinant.
//!
//! **Why a bordered functional.** A fold is where F_u is singular. det(F_u)
//! scales like the product of the eigenvalues, so it underflows for a stiff
//! model and its size says nothing about how near the fold is. The minimally
//! augmented alternative solves
//!
//! ```text
//! [ A   w ] [ phi ]   [ 0 ]
//! [ v'  0 ] [  g  ] = [ 1 ],     A = F_u,
//! ```
//!
//! with fixed borders v, w. The bordered matrix stays nonsingular where A goes
//! singular, so g is smooth through the fold and zero there. A fold curve is
//! then F = 0, g = 0: dimension n+2, against 2n+2 for the standard augmented
//! system.
//!
//! **The gradient** (Kuznetsov section 10.4.2, the specification's "single
//! most error-prone derivation in the library"). Differentiating the bordered
//! system with v and w fixed, and pairing with (psi, .), the solution of the
//! TRANSPOSED bordered system with the same right-hand side (0, 1):
//!
//! ```text
//! dg/dx_j = -psi' (dA/dx_j) phi
//! ```
//!
//! For a state component (dA/du_j) phi = B(e_j, phi), so
//! `(g_u)_j = -<psi, B(e_j, phi)>`: n B-form evaluations. For a parameter the
//! mixed derivative (dA/dlambda_m) phi is taken by central differences of the
//! problem's own Jacobian, two evaluations per parameter.
//!
//! Both gradients also exist by central differences of g itself
//! ([`BorderedFunctional::gradient_u_by_fd`],
//! [`BorderedFunctional::gradient_lambda_by_fd`]): slower, less accurate, and
//! a structurally different computation, so the tests can hold the closed
//! forms against them.
//!
//! **The borders are part of g.** Change them and g changes. A continuation
//! re-borders on the current phi and psi as it goes (Govaerts: the null
//! vectors are the borders that keep the bordered matrix best conditioned),
//! and must never mix values or gradients computed under different borders.

use std::cell::{Cell, RefCell};

use crate::bialternate::{hopf_test_function, is_hopf_spectrum, is_neutral_saddle_spectrum};
use crate::bordered::{BorderedSolver, DirectBordered};
use crate::continuation::{ContinuationOptions, DefiningSystem};
use crate::derivatives::FdDirectional;
use crate::linalg::{eigenvalues, unstable_dimension};
use crate::matrix::{Matrix, dot, norm2};
use crate::problem::BifurcationProblem;
use crate::types::{BifurcationInfo, BifurcationKind, Confidence, CurvePoint, SolveCode, SolveStatus};

/// Relative step for the finite-difference paths: the parameter derivative of
/// the Jacobian and the reference gradients of g. Absolute below magnitude 1.
pub const DEFAULT_REL_STEP: f64 = 1e-6;

fn step_for(value: f64, relative_step: f64) -> f64 {
    relative_step * value.abs().max(1.0)
}

fn normalised(v: &[f64]) -> Option<Vec<f64>> {
    let norm = norm2(v);
    if norm == 0.0 || !norm.is_finite() {
        return None;
    }
    Some(v.iter().map(|x| x / norm).collect())
}

/// The bordered functional g of section 6.6, with its gradients.
///
/// One instance is bound to one problem and carries its own borders.
pub struct BorderedFunctional<P: BifurcationProblem> {
    problem: P,
    n: usize,
    solver: DirectBordered,
    v: Vec<f64>,
    w: Vec<f64>,
    phi: Vec<f64>,
    psi: Vec<f64>,
    g: f64,
    dual_g: f64,
    have_last: bool,
    /// Relative step for the finite-difference paths.
    pub relative_step: f64,
    /// Relative step of the five-point stencil behind the B-form.
    pub derivative_step: f64,
}

impl<P: BifurcationProblem> BorderedFunctional<P> {
    /// Borders default to e_0 for both: legal, and deliberately not clever. A
    /// continuation should set them from the null vectors.
    pub fn new(problem: P) -> Result<Self, SolveStatus> {
        let n = problem.state_dim();
        if n == 0 {
            return Err(SolveStatus::fail(SolveCode::InvalidInput, "bordered functional: the state dimension is zero"));
        }
        let mut e0 = vec![0.0; n];
        e0[0] = 1.0;
        Ok(Self {
            problem,
            n,
            solver: DirectBordered::new(),
            v: e0.clone(),
            w: e0,
            phi: Vec::new(),
            psi: Vec::new(),
            g: 0.0,
            dual_g: 0.0,
            have_last: false,
            relative_step: DEFAULT_REL_STEP,
            derivative_step: crate::derivatives::DEFAULT_RELATIVE_STEP,
        })
    }

    pub fn problem(&self) -> &P {
        &self.problem
    }

    pub fn state_dim(&self) -> usize {
        self.n
    }

    /// Set the borders: v borders the primal system (it must not be orthogonal
    /// to phi), w the transposed one (not orthogonal to psi).
    pub fn set_borders(&mut self, v: &[f64], w: &[f64]) -> Result<(), SolveStatus> {
        if v.len() != self.n || w.len() != self.n {
            return Err(SolveStatus::fail(
                SolveCode::InvalidInput,
                format!("bordered functional: expected two borders of length {}, got {} and {}", self.n, v.len(), w.len()),
            ));
        }
        self.v = v.to_vec();
        self.w = w.to_vec();
        self.have_last = false;
        Ok(())
    }

    /// Borders from a right null vector q and a left null vector p, normalised.
    pub fn set_borders_from_null_vectors(&mut self, q: &[f64], p: &[f64]) -> Result<(), SolveStatus> {
        let v = normalised(q).ok_or_else(|| SolveStatus::fail(SolveCode::InvalidInput, "bordered functional: the null vector q is zero"))?;
        let w = normalised(p).ok_or_else(|| SolveStatus::fail(SolveCode::InvalidInput, "bordered functional: the adjoint vector p is zero"))?;
        self.set_borders(&v, &w)
    }

    /// g at (u, lambda), with phi and psi kept for [`phi`](Self::phi),
    /// [`psi`](Self::psi) and the gradients. An error means the bordered
    /// matrix itself is singular: the borders are a bad choice here, not
    /// that anything is wrong with u.
    pub fn evaluate(&mut self, u: &[f64], lambda: &[f64]) -> Result<f64, SolveStatus> {
        self.have_last = false;
        let mut a = Matrix::zeros(self.n, self.n);
        self.problem.jacobian(u, lambda, &mut a);
        let zero = vec![0.0; self.n];

        let primal = self.solver.solve(&a, &self.w, &self.v, 0.0, &zero, 1.0).map_err(|e| {
            SolveStatus::fail(e.code, format!("the bordered system is singular with these borders: {}. Re-border on the current null vectors.", e.detail))
        })?;
        let dual = self
            .solver
            .solve(&a.transpose(), &self.v, &self.w, 0.0, &zero, 1.0)
            .map_err(|e| SolveStatus::fail(e.code, format!("the transposed bordered system is singular with these borders: {}", e.detail)))?;

        self.phi = primal.x;
        self.psi = dual.x;
        self.g = primal.y;
        self.dual_g = dual.y;
        self.have_last = true;
        Ok(self.g)
    }

    /// dg/du in closed form, `(g_u)_j = -<psi, B(e_j, phi)>`. Evaluates g at
    /// (u, lambda) first rather than trusting an earlier call.
    pub fn gradient_u(&mut self, u: &[f64], lambda: &[f64]) -> Result<Vec<f64>, SolveStatus> {
        self.evaluate(u, lambda)?;
        let mut fd = FdDirectional::new(&self.problem);
        fd.relative_step = self.derivative_step;
        let mut e = vec![0.0; self.n];
        let mut gu = vec![0.0; self.n];
        for j in 0..self.n {
            e[j] = 1.0;
            gu[j] = -dot(&self.psi, &fd.b(u, lambda, &e, &self.phi));
            e[j] = 0.0;
        }
        Ok(gu)
    }

    /// dg/dlambda, `-psi' (dA/dlambda_m) phi`, with dA/dlambda_m by central
    /// differences of the problem's Jacobian. One entry per parameter.
    pub fn gradient_lambda(&mut self, u: &[f64], lambda: &[f64]) -> Result<Vec<f64>, SolveStatus> {
        self.evaluate(u, lambda)?;
        let mut a = Matrix::zeros(self.n, self.n);
        let mut gl = vec![0.0; lambda.len()];
        let mut l = lambda.to_vec();
        for m in 0..lambda.len() {
            let h = step_for(lambda[m], self.relative_step);
            l[m] = lambda[m] + h;
            self.problem.jacobian(u, &l, &mut a);
            let plus = a.mul_vec(&self.phi);
            l[m] = lambda[m] - h;
            self.problem.jacobian(u, &l, &mut a);
            let minus = a.mul_vec(&self.phi);
            l[m] = lambda[m];
            let da_phi: Vec<f64> = plus.iter().zip(&minus).map(|(p, q)| (p - q) / (2.0 * h)).collect();
            gl[m] = -dot(&self.psi, &da_phi);
        }
        Ok(gl)
    }

    /// dg/du by central differences of g: the independent reference for
    /// [`gradient_u`](Self::gradient_u). Leaves phi and psi from the last
    /// shifted evaluation.
    pub fn gradient_u_by_fd(&mut self, u: &[f64], lambda: &[f64]) -> Result<Vec<f64>, SolveStatus> {
        let mut x = u.to_vec();
        let mut gu = vec![0.0; self.n];
        for j in 0..self.n {
            let h = step_for(u[j], self.relative_step);
            x[j] = u[j] + h;
            let gp = self.evaluate(&x, lambda)?;
            x[j] = u[j] - h;
            let gm = self.evaluate(&x, lambda)?;
            x[j] = u[j];
            gu[j] = (gp - gm) / (2.0 * h);
        }
        Ok(gu)
    }

    /// dg/dlambda by central differences of g.
    pub fn gradient_lambda_by_fd(&mut self, u: &[f64], lambda: &[f64]) -> Result<Vec<f64>, SolveStatus> {
        let mut l = lambda.to_vec();
        let mut gl = vec![0.0; lambda.len()];
        for m in 0..lambda.len() {
            let h = step_for(lambda[m], self.relative_step);
            l[m] = lambda[m] + h;
            let gp = self.evaluate(u, &l)?;
            l[m] = lambda[m] - h;
            let gm = self.evaluate(u, &l)?;
            l[m] = lambda[m];
            gl[m] = (gp - gm) / (2.0 * h);
        }
        Ok(gl)
    }

    /// Re-border on phi and psi from the last successful evaluation.
    pub fn reborder_from_last(&mut self) -> Result<(), SolveStatus> {
        if !self.have_last {
            return Err(SolveStatus::fail(SolveCode::InvalidInput, "no successful evaluation to re-border from"));
        }
        let (phi, psi) = (self.phi.clone(), self.psi.clone());
        self.set_borders_from_null_vectors(&phi, &psi)
            .map_err(|_| SolveStatus::fail(SolveCode::InvalidInput, "the bordered solve returned a zero vector"))
    }

    /// The right vector from the last evaluation (pinned by v'phi = 1).
    pub fn phi(&self) -> &[f64] {
        &self.phi
    }

    /// The left vector from the last evaluation (pinned by w'psi = 1).
    pub fn psi(&self) -> &[f64] {
        &self.psi
    }

    /// g from the last evaluation.
    pub fn g(&self) -> f64 {
        self.g
    }

    /// g from the transposed solve. Equal to g in exact arithmetic; their
    /// difference is a free conditioning diagnostic.
    pub fn dual_g(&self) -> f64 {
        self.dual_g
    }

    pub fn border_v(&self) -> &[f64] {
        &self.v
    }

    pub fn border_w(&self) -> &[f64] {
        &self.w
    }
}

// ---- The fold curve (section 6.6) ------------------------------------------------

/// A curve of folds in two parameters, by the minimally augmented system
///
/// ```text
/// F(u, lambda) = 0     n equations
/// g(u, lambda) = 0     1 equation
/// ```
///
/// in x = (u, lambda_p, lambda_q), so N = n+2: exactly the shape
/// [`DefiningSystem`] wants, and the PALC engine continues it unchanged.
/// lambda_p is the primary parameter (`active_parameter_index`), the one the
/// engine's parameter bounds apply to.
///
/// **The borders are state.** g is defined relative to its borders, so the
/// system re-borders on the current phi and psi at each recorded point
/// ([`DefiningSystem::point_accepted`]), keeping the bordered matrix well
/// conditioned as the null direction rotates. Never inside a corrector:
/// Newton would chase a moving target. The functional sits in a `RefCell`
/// because evaluating g updates phi and psi even from `&self` methods.
pub struct FoldCurveSystem<P: BifurcationProblem> {
    functional: RefCell<BorderedFunctional<P>>,
    /// The full parameter vector; slots p and q are overwritten from x.
    lambda: Vec<f64>,
    p: usize,
    q: usize,
    n: usize,
    eigenvalue_zero_tol: f64,
    auto_reborder: Cell<bool>,
}

impl<P: BifurcationProblem> FoldCurveSystem<P> {
    /// Continue folds of `problem` in parameters `p` (primary) and `q`, the
    /// others held at `lambda0`.
    pub fn new(problem: P, lambda0: &[f64], p: usize, q: usize, options: &ContinuationOptions) -> Result<Self, SolveStatus> {
        if p == q {
            return Err(SolveStatus::fail(
                SolveCode::InvalidInput,
                format!("fold curve: the two parameters must differ (both are {p}); a fold curve needs two independent parameters to unfold in"),
            ));
        }
        if lambda0.len() != problem.parameter_count() {
            return Err(SolveStatus::fail(
                SolveCode::InvalidInput,
                format!("fold curve: lambda has {} entries, the problem has {} parameters", lambda0.len(), problem.parameter_count()),
            ));
        }
        if p >= lambda0.len() || q >= lambda0.len() {
            return Err(SolveStatus::fail(
                SolveCode::InvalidInput,
                format!("fold curve: parameter index out of range ({p}, {q}; {} parameters)", lambda0.len()),
            ));
        }
        let n = problem.state_dim();
        Ok(Self {
            functional: RefCell::new(BorderedFunctional::new(problem)?),
            lambda: lambda0.to_vec(),
            p,
            q,
            n,
            eigenvalue_zero_tol: options.eigenvalue_zero_tol,
            auto_reborder: Cell::new(true),
        })
    }

    pub fn state_dim(&self) -> usize {
        self.n
    }

    pub fn parameter_p(&self) -> usize {
        self.p
    }

    pub fn parameter_q(&self) -> usize {
        self.q
    }

    /// x from a state and the values of parameters p and q.
    pub fn pack(&self, u: &[f64], value_p: f64, value_q: f64) -> Vec<f64> {
        let mut x = u.to_vec();
        x.push(value_p);
        x.push(value_q);
        x
    }

    /// The full parameter vector at x.
    pub fn lambda_at(&self, x: &[f64]) -> Vec<f64> {
        let mut l = self.lambda.clone();
        l[self.p] = x[self.n];
        l[self.q] = x[self.n + 1];
        l
    }

    /// Set the borders from the vectors of a bordered solve at x. Call before
    /// starting a curve: the default borders e_0 are poor whenever the null
    /// direction is nearly orthogonal to the first coordinate.
    pub fn seed_borders(&self, x: &[f64]) -> Result<(), SolveStatus> {
        let mut bf = self.functional.borrow_mut();
        bf.evaluate(&x[..self.n], &self.lambda_at(x))?;
        bf.reborder_from_last()
    }

    /// Set the borders explicitly (v for the primal solve, w for the dual).
    pub fn set_borders(&self, v: &[f64], w: &[f64]) -> Result<(), SolveStatus> {
        self.functional.borrow_mut().set_borders(v, w)
    }

    /// Re-border at each recorded point (on by default). Off holds g fixed,
    /// which tests use when they need g to be one function, not a family.
    pub fn set_auto_reborder(&self, on: bool) {
        self.auto_reborder.set(on);
    }

    /// The functional, for inspection (phi, psi, borders).
    pub fn functional(&self) -> std::cell::Ref<'_, BorderedFunctional<P>> {
        self.functional.borrow()
    }

    fn state_jacobian(&self, x: &[f64]) -> Matrix {
        let mut a = Matrix::zeros(self.n, self.n);
        self.functional.borrow().problem().jacobian(&x[..self.n], &self.lambda_at(x), &mut a);
        a
    }

    /// phi and psi from a bordered solve at x, as unit vectors, with their
    /// inner product. Their signs are not the eigensolver's lottery: phi is
    /// pinned by v'phi = 1 and psi by w'psi = 1 with borders carried along the
    /// curve, so both vary continuously, which is what lets quantities built
    /// on them serve as test functions at all.
    fn null_vectors_at(&self, x: &[f64]) -> Option<NullVectors> {
        let mut bf = self.functional.borrow_mut();
        bf.evaluate(&x[..self.n], &self.lambda_at(x)).ok()?;
        let q = normalised(bf.phi())?;
        let p = normalised(bf.psi())?;
        let inner = dot(&p, &q);
        Some(NullVectors { q, p, inner })
    }
}

/// Test-function slots on a fold curve.
const TF_CUSP: usize = 0;
const TF_BT: usize = 1;
const TF_ZH: usize = 2;

/// A cusp has a = 0; a sign change with |a| above this is a's pole at a BT.
const CUSP_A_TOL: f64 = 1e-3;

/// Unit right and left null vectors (q, p) and <p, q>.
struct NullVectors {
    q: Vec<f64>,
    p: Vec<f64>,
    inner: f64,
}

impl NullVectors {
    /// a = 1/2 <p, B(q,q)> / <p, q>: the fold coefficient with p scaled so
    /// that <p, q> = 1. At a BT, <p, q> -> 0 and a has a POLE, not a zero;
    /// rescaling does not help (a <p,q> vanishes there too), so the
    /// ambiguity is resolved in process_singularity by the size of a.
    fn fold_coefficient<P: BifurcationProblem>(&self, sys: &FoldCurveSystem<P>, x: &[f64]) -> Option<f64> {
        if self.inner == 0.0 {
            return None;
        }
        let bf = sys.functional.borrow();
        let mut fd = FdDirectional::new(bf.problem());
        fd.relative_step = bf.derivative_step;
        let bqq = fd.d2(&x[..sys.n], &sys.lambda_at(x), &self.q);
        Some(0.5 * dot(&self.p, &bqq) / self.inner)
    }
}

impl<P: BifurcationProblem> DefiningSystem for FoldCurveSystem<P> {
    fn system_dim(&self) -> usize {
        self.n + 2
    }

    fn active_parameter_index(&self) -> usize {
        self.n
    }

    fn residual(&self, x: &[f64], g: &mut [f64]) {
        let (u, lambda) = (&x[..self.n], self.lambda_at(x));
        let mut bf = self.functional.borrow_mut();
        bf.problem().residual(u, &lambda, &mut g[..self.n]);
        // A failed bordered solve is not a zero residual: something large and
        // finite makes the corrector reject the step and the engine cut it.
        g[self.n] = bf.evaluate(u, &lambda).unwrap_or(1e30);
    }

    fn jacobian(&self, x: &[f64], dg: &mut Matrix) {
        let n = self.n;
        let (u, lambda) = (&x[..n], self.lambda_at(x));
        let mut bf = self.functional.borrow_mut();
        dg.resize_zeroed(n + 1, n + 2);

        // Rows 0..n: the equilibrium condition [F_u | dF/dp | dF/dq].
        let mut a = Matrix::zeros(n, n);
        bf.problem().jacobian(u, &lambda, &mut a);
        for j in 0..n {
            for i in 0..n {
                dg[(i, j)] = a[(i, j)];
            }
        }
        let mut col = vec![0.0; n];
        for (k, param) in [(n, self.p), (n + 1, self.q)] {
            bf.problem().parameter_derivative(u, &lambda, param, &mut col);
            for i in 0..n {
                dg[(i, k)] = col[i];
            }
        }

        // Row n: the fold condition [g_u | g_p | g_q]; zero if it fails.
        if let Ok(gu) = bf.gradient_u(u, &lambda) {
            for j in 0..n {
                dg[(n, j)] = gu[j];
            }
            if let Ok(gl) = bf.gradient_lambda(u, &lambda) {
                dg[(n, n)] = gl[self.p];
                dg[(n, n + 1)] = gl[self.q];
            }
        }
    }

    fn test_function_count(&self) -> usize {
        3
    }

    fn test_functions(&self, x: &[f64], _tau: &[f64], psi: &mut [f64]) {
        psi.iter_mut().for_each(|v| *v = 0.0);
        let Some(nv) = self.null_vectors_at(x) else {
            return;
        };
        // CP: the fold coefficient, zero where the fold degenerates into a cusp.
        psi[TF_CUSP] = nv.fold_coefficient(self, x).unwrap_or(0.0);
        // BT: <psi^, phi^>. Where the right and left null vectors go
        // orthogonal the zero eigenvalue is no longer simple (a 2x2 Jordan
        // block). Both are unit vectors, so this stays in [-1, 1].
        psi[TF_BT] = nv.inner;
        // ZH: the normalised bialternate determinant of F_u. It also vanishes
        // at a BT (the double zero is a pair summing to zero) and for a real
        // pair mu, -mu: process_singularity sorts these apart.
        psi[TF_ZH] = hopf_test_function(&self.state_jacobian(x));
    }

    fn test_function_kind(&self, i: usize) -> BifurcationKind {
        match i {
            TF_CUSP => BifurcationKind::Cusp,
            TF_BT => BifurcationKind::BogdanovTakens,
            TF_ZH => BifurcationKind::ZeroHopf,
            _ => BifurcationKind::None,
        }
    }

    fn process_singularity(&self, i: usize, x: &[f64], _tau: &[f64]) -> Result<BifurcationInfo, String> {
        let values = eigenvalues(&self.state_jacobian(x)).map_err(|e| format!("the eigenvalue computation failed at the located point: {}", e.detail))?;
        // The two eigenvalues nearest zero separate the three kinds.
        let mut moduli: Vec<f64> = values.iter().map(|z| z.modulus()).collect();
        moduli.sort_by(f64::total_cmp);
        let smallest = moduli.first().copied().unwrap_or(f64::INFINITY);
        let second = moduli.get(1).copied().unwrap_or(f64::INFINITY);
        let tol = self.eigenvalue_zero_tol.sqrt();
        if smallest > tol {
            return Err(format!("this is meant to be a fold curve, but the smallest eigenvalue modulus here is {smallest:.3e}, so F_u is not singular"));
        }

        let mut info = BifurcationInfo { point: self.decode(x), confidence: Confidence::Spectrum, ..Default::default() };
        let nv = self.null_vectors_at(x).ok_or("the bordered solve failed at the located point")?;

        match i {
            TF_CUSP => {
                // a changes sign at a genuine cusp and ALSO through its pole at
                // a BT, where <psi, phi> -> 0. Only the first has a small |a|.
                let a = nv.fold_coefficient(self, x).ok_or("the fold coefficient could not be formed here")?;
                if a.abs() > CUSP_A_TOL {
                    return Err(format!(
                        "the fold coefficient changed sign through its pole rather than through zero (a = {a:.3e}, inner product = {:.3e}): a Bogdanov-Takens point is being passed, not a cusp",
                        nv.inner
                    ));
                }
                info.kind = BifurcationKind::Cusp;
                info.normal_form.set("a", a);
                info.confidence = Confidence::Coefficient;
                info.detail = format!("cusp: the fold coefficient a = {a:.3e} vanishes, so the two folds meeting here annihilate");
            }
            TF_BT => {
                // A genuine BT has a DOUBLE zero; otherwise the null vectors
                // went orthogonal for some other reason.
                if second > tol {
                    return Err(format!(
                        "the null vectors became orthogonal but the second smallest eigenvalue modulus is {second:.3e}, so the zero eigenvalue is still simple and this is not a Bogdanov-Takens point"
                    ));
                }
                info.kind = BifurcationKind::BogdanovTakens;
                info.normal_form.set("innerProduct", nv.inner);
                info.detail = format!(
                    "Bogdanov-Takens: a double zero eigenvalue (moduli {smallest:.3e} and {second:.3e}), with the null vectors orthogonal to {:.3e}",
                    nv.inner
                );
            }
            TF_ZH => {
                // Three possible causes of a bialternate zero, in turn.
                if second <= tol {
                    return Err(format!(
                        "the bialternate determinant vanished because the zero eigenvalue is double (moduli {smallest:.3e} and {second:.3e}), which is a Bogdanov-Takens point and is reported by its own test function"
                    ));
                }
                if let Some(omega) = is_hopf_spectrum(&values, self.eigenvalue_zero_tol) {
                    info.kind = BifurcationKind::ZeroHopf;
                    info.normal_form.set("omega", omega);
                    info.detail = format!("zero-Hopf: a zero eigenvalue coexists with an imaginary pair, omega = {omega:.6}");
                } else if is_neutral_saddle_spectrum(&values, self.eigenvalue_zero_tol) {
                    info.kind = BifurcationKind::NeutralSaddle;
                    info.detail = "neutral saddle on the fold curve: two real eigenvalues sum to zero, which is not a bifurcation".to_owned();
                } else {
                    return Err("the bialternate determinant vanished but the spectrum is neither an imaginary pair nor a real pair summing to zero".to_owned());
                }
            }
            _ => return Err(format!("fold curve: unknown test function {i}")),
        }
        Ok(info)
    }

    fn decode(&self, x: &[f64]) -> CurvePoint {
        let mut p = CurvePoint { u: x[..self.n].to_vec(), lambda: self.lambda_at(x), ..Default::default() };
        let mut a = Matrix::zeros(self.n, self.n);
        self.functional.borrow().problem().jacobian(&p.u, &p.lambda, &mut a);
        if let Ok(values) = eigenvalues(&a) {
            // With a tolerance: the critical eigenvalue sits ON the axis by
            // construction, and counting it against zero makes round-off
            // flicker into the unstable dimension. The count is of the
            // directions unstable BESIDES the critical one.
            p.unstable_dim = unstable_dimension(&values, self.eigenvalue_zero_tol.sqrt());
            p.eigenvalues = values;
        }
        p
    }

    fn point_accepted(&self, x: &[f64]) {
        if self.auto_reborder.get() {
            let mut bf = self.functional.borrow_mut();
            if bf.evaluate(&x[..self.n], &self.lambda_at(x)).is_ok() {
                let _ = bf.reborder_from_last();
            }
        }
    }
}
