//! Bifurcations of periodic orbits followed in two parameters (specification
//! section 7.5, Stage 5; M7). Delphi: `Bifurcata.CycleCodim2`.
//!
//! **The formulation is the EXTENDED system** (M7 decision 2): the null
//! vector is carried as unknowns, as AUTO and Delphi do. A minimally
//! augmented system would need the gradient of its bordered scalar for every
//! node value, a contraction of the collocation operator's second derivative
//! against an adjoint that carries the quadrature weights: the trap that once
//! made Delphi's fold-of-cycles coefficient mesh-dependent.
//!
//! **The fold of cycles.** Unknowns (x, T, v, h, lambda_p, lambda_q):
//!
//! ```text
//! x' - T f(x, lambda) = 0               x(1) - x(0) = 0     int <x, xref'> = 0
//! v' - T f_x(x, lambda) v - h f = 0     v(1) - v(0) = 0     int <v, xref'> = 0
//!                                                           int <v, v> + h^2 = 1
//! ```
//!
//! The second block is the first differentiated in (x, T) along (v, h), so a
//! nonzero (v, h) says the boundary value problem's Jacobian in (x, T) is
//! singular: a fold of cycles. h is not decoration: the null direction lives
//! in (x, T), and a fold can turn with the period changing.
//!
//! **The period doubling** is the same with h dropped, v(1) = -v(0), and no
//! phase row for v: an antiperiodic v cannot absorb a multiple of x' (which
//! is periodic), so there is no translation freedom for a phase row to
//! remove. Unknowns (x, T, v, lambda_p, lambda_q). It has no closed form: a
//! multiplier at -1 needs time-varying transverse dynamics, so a PD curve is
//! checked against `floquet_multipliers`, a different construction.
//!
//! **The layout interleaves x and v per node** (M7 decision 4): node k holds
//! (x_k, v_k), so the matrix has the almost-block-diagonal shape of an orbit
//! of dimension 2n with trailing columns (T, h, lambda_p, lambda_q; no h for
//! a period doubling), and condensation applies to it unchanged. Rows: per interval, per collocation
//! point, the n orbit rows then the n null-vector rows; then x's
//! periodicity, v's boundary condition, the two phase rows and the
//! normalisation (the engine appends the arclength row).
//!
//! **The Jacobian is analytic in its blocks** (M7 decision 3). The x block is
//! the orbit Jacobian; the v block uses the same collocation coefficients
//! with f_x; the one new term, the derivative of f_x(x) v in x, comes from
//! [`BifurcationProblem::jacobian_directional_derivative`] (by default one
//! central difference of the model's own Jacobian along v, so a model with an
//! exact Jacobian, libroadrunner_nitro's, gets an accurate second derivative
//! without supplying one).

use std::cell::{Cell, RefCell};

use crate::collocation::PeriodicOrbitSystem;
use crate::condensation::BlockShape;
use crate::continuation::DefiningSystem;
use crate::linalg::null_vector;
use crate::matrix::Matrix;
use crate::newton::NonlinearSystem;
use crate::problem::BifurcationProblem;
use crate::types::{BifurcationInfo, BifurcationKind, CurvePoint, SolveCode, SolveStatus};

/// Which bifurcation of cycles a curve follows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CycleCurveKind {
    /// A fold of cycles (LPC): a multiplier at +1 with the branch turning.
    FoldCycle,
    /// A period doubling (PD): a multiplier at -1.
    PeriodDoubling,
}

impl CycleCurveKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            CycleCurveKind::FoldCycle => "foldCycle",
            CycleCurveKind::PeriodDoubling => "periodDoubling",
        }
    }

    /// Whether the null vector carries a period component h.
    fn has_h(&self) -> bool {
        *self == CycleCurveKind::FoldCycle
    }

    /// The null vector's boundary condition, v(1) = sign v(0).
    fn boundary_sign(&self) -> f64 {
        match self {
            CycleCurveKind::FoldCycle => 1.0,
            CycleCurveKind::PeriodDoubling => -1.0,
        }
    }
}

/// A bifurcation of cycles continued in two parameters: the extended system
/// above, as a [`DefiningSystem`] for the ordinary engine.
pub struct CycleCurveSystem<P: BifurcationProblem> {
    kind: CycleCurveKind,
    orbit: RefCell<PeriodicOrbitSystem<P>>,
    /// The parameters in the model's list: the first (bounded) and the second.
    p: usize,
    q: usize,
    n: usize,
    nodes: usize,
    auto_phase: Cell<bool>,
}

impl<P: BifurcationProblem> CycleCurveSystem<P> {
    /// A curve of `kind` in parameters `p` (the first, bounded by the
    /// continuation's range) and `q`, the others at `lambda0`, on a uniform
    /// mesh of `nint` intervals of `m` collocation points.
    pub fn new(kind: CycleCurveKind, problem: P, lambda0: &[f64], p: usize, q: usize, nint: usize, m: usize) -> Result<Self, SolveStatus> {
        if p >= lambda0.len() || q >= lambda0.len() || p == q {
            return Err(SolveStatus::fail(
                SolveCode::InvalidInput,
                format!("cycle curve: parameters {p} and {q} must be two different ones of the {}", lambda0.len()),
            ));
        }
        let orbit = PeriodicOrbitSystem::new(problem, lambda0, nint, m)?;
        let (n, nodes) = (orbit.state_dim(), orbit.node_count());
        Ok(Self { kind, orbit: RefCell::new(orbit), p, q, n, nodes, auto_phase: Cell::new(true) })
    }

    pub fn kind(&self) -> CycleCurveKind {
        self.kind
    }

    /// The orbit system (mesh, reference, node layout).
    pub fn orbit(&self) -> std::cell::Ref<'_, PeriodicOrbitSystem<P>> {
        self.orbit.borrow()
    }

    /// The orbit system, mutably: to adopt a mesh or a reference before a
    /// run. Not during one.
    pub fn orbit_mut(&self) -> std::cell::RefMut<'_, PeriodicOrbitSystem<P>> {
        self.orbit.borrow_mut()
    }

    pub fn state_dim(&self) -> usize {
        self.n
    }

    /// Unknowns per node: x and v.
    fn width(&self) -> usize {
        2 * self.n
    }

    pub fn index_t(&self) -> usize {
        self.width() * self.nodes
    }

    /// h's index (a fold of cycles only).
    pub fn index_h(&self) -> Option<usize> {
        self.kind.has_h().then(|| self.index_t() + 1)
    }

    pub fn index_p(&self) -> usize {
        self.index_t() + 1 + usize::from(self.kind.has_h())
    }

    pub fn index_q(&self) -> usize {
        self.index_p() + 1
    }

    /// Trailing columns: T, h (fold only), lambda_p, lambda_q.
    fn border_cols(&self) -> usize {
        self.index_q() + 1 - self.index_t()
    }

    /// Re-point the phase reference at each accepted point (on by default).
    /// Off holds the residual fixed, as a Jacobian check needs.
    pub fn set_auto_phase(&self, on: bool) {
        self.auto_phase.set(on);
    }

    /// Pack a point from its parts (`orbit` and `v` node-major, n per node),
    /// adopting the orbit as the phase reference, as a start must. `h` is
    /// ignored for a period doubling.
    pub fn pack(&self, orbit: &[f64], period: f64, v: &[f64], h: f64, value_p: f64, value_q: f64) -> Vec<f64> {
        let (n, w) = (self.n, self.width());
        let mut x = vec![0.0; self.system_dim()];
        for k in 0..self.nodes {
            x[k * w..k * w + n].copy_from_slice(&orbit[k * n..(k + 1) * n]);
            x[k * w + n..(k + 1) * w].copy_from_slice(&v[k * n..(k + 1) * n]);
        }
        x[self.index_t()] = period;
        if let Some(ih) = self.index_h() {
            x[ih] = h;
        }
        x[self.index_p()] = value_p;
        x[self.index_q()] = value_q;
        let mut inner = orbit[..n * self.nodes].to_vec();
        inner.push(period);
        self.sync_lambda(&x);
        self.orbit.borrow_mut().set_reference(&inner);
        x
    }

    /// The pieces back: (orbit node values with T appended, as the orbit
    /// system's unknowns; v; h, 0 for a period doubling).
    pub fn unpack(&self, x: &[f64]) -> (Vec<f64>, Vec<f64>, f64) {
        let (n, w) = (self.n, self.width());
        let mut inner = vec![0.0; n * self.nodes + 1];
        let mut v = vec![0.0; n * self.nodes];
        for k in 0..self.nodes {
            inner[k * n..(k + 1) * n].copy_from_slice(&x[k * w..k * w + n]);
            v[k * n..(k + 1) * n].copy_from_slice(&x[k * w + n..(k + 1) * w]);
        }
        inner[n * self.nodes] = x[self.index_t()];
        (inner, v, self.index_h().map_or(0.0, |ih| x[ih]))
    }

    /// Move the orbit system's parameters to x's.
    fn sync_lambda(&self, x: &[f64]) {
        let mut orbit = self.orbit.borrow_mut();
        let mut l = orbit.lambda().to_vec();
        l[self.p] = x[self.index_p()];
        l[self.q] = x[self.index_q()];
        orbit.set_lambda(&l);
    }
}

impl<P: BifurcationProblem> DefiningSystem for CycleCurveSystem<P> {
    fn system_dim(&self) -> usize {
        self.width() * self.nodes + self.border_cols()
    }

    /// The first parameter's index in x (not in the model's list).
    fn active_parameter_index(&self) -> usize {
        self.index_p()
    }

    fn residual(&self, x: &[f64], g: &mut [f64]) {
        self.sync_lambda(x);
        let orbit = self.orbit.borrow();
        let n = self.n;
        let (inner, v, h) = self.unpack(x);
        let t_period = inner[n * self.nodes];
        let lambda = orbit.lambda().to_vec();
        let (mut f, mut a) = (vec![0.0; n], Matrix::zeros(n, n));
        let mut row = 0;
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (xv, dx) = orbit.state_at(&inner, j, c);
                let (vv, dv) = orbit.state_at(&v, j, c);
                orbit.problem().residual(&xv, &lambda, &mut f);
                orbit.problem().jacobian(&xv, &lambda, &mut a);
                for i in 0..n {
                    g[row + i] = dx[i] - t_period * f[i];
                    let av: f64 = (0..n).map(|k| a[(i, k)] * vv[k]).sum();
                    g[row + n + i] = dv[i] - t_period * av - h * f[i];
                }
                row += 2 * n;
            }
        }
        let last = (self.nodes - 1) * n;
        let sign = self.kind.boundary_sign();
        for i in 0..n {
            g[row + i] = inner[last + i] - inner[i];
            g[row + n + i] = v[last + i] - sign * v[i];
        }
        row += 2 * n;
        g[row] = orbit.phase_integral(&inner);
        row += 1;
        if self.kind.has_h() {
            g[row] = orbit.phase_integral(&v);
            row += 1;
        }
        g[row] = orbit.integral_inner(&v, &v) + h * h - 1.0;
    }

    fn jacobian(&self, x: &[f64], dg: &mut Matrix) {
        self.sync_lambda(x);
        let orbit = self.orbit.borrow();
        let problem = orbit.problem();
        let (n, w) = (self.n, self.width());
        let dim = self.system_dim();
        dg.resize_zeroed(dim - 1, dim);
        dg.fill(0.0);
        let (inner, v, h) = self.unpack(x);
        let t_period = inner[n * self.nodes];
        let lambda = orbit.lambda().to_vec();
        let (ct, ch, cp, cq) = (self.index_t(), self.index_h(), self.index_p(), self.index_q());
        let has_h = ch.is_some();
        let (mut f, mut fp, mut fq) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut a, mut dav, mut ap, mut aq) = (Matrix::zeros(n, n), Matrix::zeros(n, n), Matrix::zeros(n, n), Matrix::zeros(n, n));
        let mut row = 0;
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (lv, ld, _) = orbit.coll_coeffs(j, c);
                let (xv, _) = orbit.state_at(&inner, j, c);
                let (vv, _) = orbit.state_at(&v, j, c);
                problem.residual(&xv, &lambda, &mut f);
                problem.jacobian(&xv, &lambda, &mut a);
                problem.jacobian_directional_derivative(&xv, &lambda, &vv, &mut dav);
                problem.parameter_derivative(&xv, &lambda, self.p, &mut fp);
                problem.parameter_derivative(&xv, &lambda, self.q, &mut fq);
                problem.jacobian_parameter_derivative(&xv, &lambda, self.p, &mut ap);
                problem.jacobian_parameter_derivative(&xv, &lambda, self.q, &mut aq);
                let (rx, rv) = (row, row + n);
                for i in 0..n {
                    for (k, (&l, &d)) in lv.iter().zip(&ld).enumerate() {
                        let col = orbit.node_of(j, k) * w;
                        // x rows: d/dx of x' - T f(x).
                        dg[(rx + i, col + i)] += d;
                        // v rows: d/dv of v' - T f_x v, and d/dx of
                        // -T f_x(x) v - h f(x).
                        dg[(rv + i, col + n + i)] += d;
                        for p in 0..n {
                            dg[(rx + i, col + p)] -= t_period * a[(i, p)] * l;
                            dg[(rv + i, col + n + p)] -= t_period * a[(i, p)] * l;
                            dg[(rv + i, col + p)] -= (t_period * dav[(i, p)] + h * a[(i, p)]) * l;
                        }
                    }
                    let av: f64 = (0..n).map(|k| a[(i, k)] * vv[k]).sum();
                    let apv: f64 = (0..n).map(|k| ap[(i, k)] * vv[k]).sum();
                    let aqv: f64 = (0..n).map(|k| aq[(i, k)] * vv[k]).sum();
                    dg[(rx + i, ct)] = -f[i];
                    dg[(rx + i, cp)] = -t_period * fp[i];
                    dg[(rx + i, cq)] = -t_period * fq[i];
                    dg[(rv + i, ct)] = -av;
                    if let Some(ch) = ch {
                        dg[(rv + i, ch)] = -f[i];
                    }
                    dg[(rv + i, cp)] = -t_period * apv - h * fp[i];
                    dg[(rv + i, cq)] = -t_period * aqv - h * fq[i];
                }
                row += 2 * n;
            }
        }
        // Boundary conditions: x(1) = x(0), v(1) = +-v(0).
        let last = (self.nodes - 1) * w;
        let sign = self.kind.boundary_sign();
        for i in 0..n {
            dg[(row + i, last + i)] += 1.0;
            dg[(row + i, i)] -= 1.0;
            dg[(row + n + i, last + n + i)] += 1.0;
            dg[(row + n + i, n + i)] -= sign;
        }
        row += 2 * n;
        // The phase rows (linear, against the reference; v's for a fold only)
        // and the normalisation (quadratic in v and h).
        let (phase_x, phase_v, norm) = (row, row + 1, row + 1 + usize::from(has_h));
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (lv, _, wq) = orbit.coll_coeffs(j, c);
                let (vv, _) = orbit.state_at(&v, j, c);
                let reference = orbit.reference_at(j, c);
                for (k, &l) in lv.iter().enumerate() {
                    let col = orbit.node_of(j, k) * w;
                    for i in 0..n {
                        if let Some(r) = &reference {
                            dg[(phase_x, col + i)] += wq * l * r[i];
                            if has_h {
                                dg[(phase_v, col + n + i)] += wq * l * r[i];
                            }
                        }
                        dg[(norm, col + n + i)] += 2.0 * wq * l * vv[i];
                    }
                }
            }
        }
        if let Some(ch) = ch {
            dg[(norm, ch)] = 2.0 * h;
        }
    }

    /// No codimension-2 points yet (M7 step 4).
    fn test_function_count(&self) -> usize {
        0
    }

    fn test_functions(&self, _x: &[f64], _tau: &[f64], _psi: &mut [f64]) {}

    fn test_function_kind(&self, _i: usize) -> BifurcationKind {
        BifurcationKind::None
    }

    fn process_singularity(&self, _i: usize, _x: &[f64], _tau: &[f64]) -> Result<BifurcationInfo, String> {
        Err("no codimension-2 points are detected on a cycle curve yet".to_owned())
    }

    /// The orbit as a cycle branch reports it (u at t = 0, the range of each
    /// state, the period), with both parameters in `lambda`.
    fn decode(&self, x: &[f64]) -> CurvePoint {
        self.sync_lambda(x);
        let (n, w) = (self.n, self.width());
        let mut pt = CurvePoint { u: x[..n].to_vec(), lambda: self.orbit.borrow().lambda().to_vec(), period: x[self.index_t()], ..Default::default() };
        pt.u_min = vec![f64::INFINITY; n];
        pt.u_max = vec![f64::NEG_INFINITY; n];
        for k in 0..self.nodes {
            for i in 0..n {
                pt.u_min[i] = pt.u_min[i].min(x[k * w + i]);
                pt.u_max[i] = pt.u_max[i].max(x[k * w + i]);
            }
        }
        pt
    }

    /// An orbit of dimension 2n (x and v per node) with the border columns.
    fn block_shape(&self) -> Option<BlockShape> {
        let orbit = self.orbit.borrow();
        Some(BlockShape { state_dim: self.width(), intervals: orbit.intervals(), coll_points: orbit.collocation_points(), border_cols: self.border_cols() })
    }

    /// The phase reference follows the curve, as on a cycle branch.
    fn point_accepted(&self, x: &[f64]) {
        if self.auto_phase.get() {
            let (inner, _, _) = self.unpack(x);
            self.orbit.borrow_mut().set_reference(&inner);
        }
    }
}

/// Start a curve of `kind` in parameters (`p`, `q`) at a bifurcation of that
/// kind located on a cycle branch continued in `p` (`at.raw_x`: node values,
/// T, lambda_p, on the mesh `at.mesh`; `at.lambda`: every parameter). `m`
/// must be the branch's collocation points. No re-solve: the located point
/// already satisfies the orbit system, and at a fold that system is singular
/// by definition (Delphi's bug was to re-solve there). The null vector is the
/// smallest singular vector (its singular value is returned third: near zero
/// at a genuine bifurcation) of
///
/// - a fold of cycles: the orbit Jacobian in (x, T), whose null vector is
///   (v, h);
/// - a period doubling: the same collocation rows in x alone, with the
///   antiperiodic boundary condition v(1) + v(0) = 0 and no phase row;
///
/// scaled to int <v,v> + h^2 = 1.
pub fn start_cycle_curve<P: BifurcationProblem>(
    kind: CycleCurveKind,
    problem: P,
    at: &CurvePoint,
    p: usize,
    q: usize,
    m: usize,
) -> Result<(CycleCurveSystem<P>, Vec<f64>, f64), SolveStatus> {
    let n = problem.state_dim();
    let what = kind.as_str();
    if at.mesh.len() < 2 {
        return Err(SolveStatus::fail(SolveCode::InvalidInput, format!("{what} curve: the located point carries no mesh (it must come from a cycle branch)")));
    }
    let nint = at.mesh.len() - 1;
    let curve = CycleCurveSystem::new(kind, problem, &at.lambda, p, q, nint, m)?;
    curve.orbit_mut().adopt_mesh(&at.mesh);
    let nodes = curve.orbit().node_count();
    let nv = n * nodes;
    if at.raw_x.len() != nv + 2 {
        return Err(SolveStatus::fail(
            SolveCode::InvalidInput,
            format!("{what} curve: the located point has {} unknowns, a cycle branch on this mesh has {}", at.raw_x.len(), nv + 2),
        ));
    }
    let inner = &at.raw_x[..nv + 1];
    let (v, h, sigma) = {
        let mut orbit = curve.orbit_mut();
        orbit.set_reference(inner);
        let mut jac = Matrix::zeros(nv + 1, nv + 1);
        orbit.jacobian(inner, &mut jac);
        let (null, sigma) = match kind {
            CycleCurveKind::FoldCycle => null_vector(&jac)?,
            CycleCurveKind::PeriodDoubling => {
                // The collocation rows' x columns, then v(1) + v(0) = 0.
                let ncoll = nv - n;
                let mut a = Matrix::zeros(nv, nv);
                for r in 0..ncoll {
                    for c in 0..nv {
                        a[(r, c)] = jac[(r, c)];
                    }
                }
                for i in 0..n {
                    a[(ncoll + i, nv - n + i)] = 1.0;
                    a[(ncoll + i, i)] += 1.0;
                }
                null_vector(&a)?
            }
        };
        let mut v = null[..nv].to_vec();
        let mut h = if kind.has_h() { null[nv] } else { 0.0 };
        let norm = (orbit.integral_inner(&v, &v) + h * h).sqrt();
        if norm == 0.0 {
            return Err(SolveStatus::fail(SolveCode::NotConverged, format!("{what} curve: the null vector came back zero")));
        }
        v.iter_mut().for_each(|e| *e /= norm);
        h /= norm;
        (v, h, sigma)
    };
    let x0 = curve.pack(&inner[..nv], inner[nv], &v, h, at.lambda[p], at.lambda[q]);
    Ok((curve, x0, sigma))
}
