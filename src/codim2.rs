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

use crate::bordered::{BorderedSolver, DirectBordered};
use crate::derivatives::FdDirectional;
use crate::matrix::{Matrix, dot, norm2};
use crate::problem::BifurcationProblem;
use crate::types::{SolveCode, SolveStatus};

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
