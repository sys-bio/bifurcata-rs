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
//! **The Neimark-Sacker** carries a COMPLEX null vector v_re + i v_im and the
//! rotation angle theta as one more unknown: v(1) = exp(i theta) v(0). f_x is
//! real, so the two parts obey the same collocation equation and mix only at
//! the boundary. A complex null vector is fixed only up to a complex scalar:
//! the normalisation int |v|^2 = 1 settles its modulus, and one more row its
//! phase (the imaginary part of the inner product with a reference, refreshed
//! at each accepted point). Unknowns (x, T, v_re, v_im, theta, lambda_p,
//! lambda_q), 3n per node. A sign error in the rotation hides at theta = pi,
//! where sin theta = 0 and the condition is the period doubling's: test away
//! from 0 and pi.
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

use crate::collocation::{PeriodicOrbitSystem, floquet_multipliers};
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
    /// A Neimark-Sacker (NS): a complex pair exp(+-i theta) on the unit
    /// circle.
    NeimarkSacker,
}

impl CycleCurveKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            CycleCurveKind::FoldCycle => "foldCycle",
            CycleCurveKind::PeriodDoubling => "periodDoubling",
            CycleCurveKind::NeimarkSacker => "neimarkSacker",
        }
    }

    /// Whether the null vector carries a period component h.
    fn has_h(&self) -> bool {
        *self == CycleCurveKind::FoldCycle
    }

    /// Whether the null vector is complex, with the angle theta an unknown.
    fn is_complex(&self) -> bool {
        *self == CycleCurveKind::NeimarkSacker
    }

    /// Null-vector blocks per node: 1, or 2 (real and imaginary parts).
    fn null_blocks(&self) -> usize {
        1 + usize::from(self.is_complex())
    }
}

/// The parts of a point: the orbit's unknowns (node values with T appended),
/// the null vector's real part, its imaginary part (empty unless complex), h
/// (0 unless a fold) and theta (0 unless complex).
pub struct CurveParts {
    pub orbit: Vec<f64>,
    pub v: Vec<f64>,
    pub v_im: Vec<f64>,
    pub h: f64,
    pub theta: f64,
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
    /// A complex null vector's phase reference (real, imaginary), refreshed
    /// at each accepted point as the orbit's is.
    v_ref: RefCell<Option<(Vec<f64>, Vec<f64>)>>,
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
        Ok(Self { kind, orbit: RefCell::new(orbit), p, q, n, nodes, auto_phase: Cell::new(true), v_ref: RefCell::new(None) })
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

    /// Unknowns per node: x and the null vector's blocks.
    fn width(&self) -> usize {
        self.n * (1 + self.kind.null_blocks())
    }

    pub fn index_t(&self) -> usize {
        self.width() * self.nodes
    }

    /// h's index (a fold of cycles only).
    pub fn index_h(&self) -> Option<usize> {
        self.kind.has_h().then(|| self.index_t() + 1)
    }

    /// theta's index (a Neimark-Sacker only).
    pub fn index_theta(&self) -> Option<usize> {
        self.kind.is_complex().then(|| self.index_t() + 1)
    }

    pub fn index_p(&self) -> usize {
        self.index_t() + 1 + usize::from(self.kind.has_h()) + usize::from(self.kind.is_complex())
    }

    pub fn index_q(&self) -> usize {
        self.index_p() + 1
    }

    /// Trailing columns: T, h (fold) or theta (NS), lambda_p, lambda_q.
    fn border_cols(&self) -> usize {
        self.index_q() + 1 - self.index_t()
    }

    /// A complex null vector's phase reference (real, imaginary parts), for
    /// a Neimark-Sacker: the last accepted null vector, or the start's.
    pub fn null_reference(&self) -> Option<(Vec<f64>, Vec<f64>)> {
        self.v_ref.borrow().clone()
    }

    /// Re-point the phase references at each accepted point (on by default).
    /// Off holds the residual fixed, as a Jacobian check needs.
    pub fn set_auto_phase(&self, on: bool) {
        self.auto_phase.set(on);
    }

    /// Pack a point from its parts (`orbit` and `v` node-major, n per node),
    /// adopting the orbit as the phase reference, as a start must. For a
    /// Neimark-Sacker use [`pack_complex`](Self::pack_complex). `h` is
    /// ignored for a period doubling.
    pub fn pack(&self, orbit: &[f64], period: f64, v: &[f64], h: f64, value_p: f64, value_q: f64) -> Vec<f64> {
        assert!(!self.kind.is_complex(), "a Neimark-Sacker point is packed with pack_complex");
        self.pack_parts(orbit, period, &[v], h, value_p, value_q)
    }

    /// Pack a Neimark-Sacker point: the null vector v_re + i v_im with
    /// v(1) = exp(i theta) v(0), at parameter values `values` (lambda_p,
    /// lambda_q). The null vector also becomes the reference
    /// that fixes its phase, so that condition holds exactly at the point
    /// packed.
    pub fn pack_complex(&self, orbit: &[f64], period: f64, v_re: &[f64], v_im: &[f64], theta: f64, values: (f64, f64)) -> Vec<f64> {
        assert!(self.kind.is_complex(), "pack_complex is for a Neimark-Sacker");
        let mut x = self.pack_parts(orbit, period, &[v_re, v_im], 0.0, values.0, values.1);
        x[self.index_theta().unwrap()] = theta;
        *self.v_ref.borrow_mut() = Some((v_re.to_vec(), v_im.to_vec()));
        x
    }

    fn pack_parts(&self, orbit: &[f64], period: f64, nulls: &[&[f64]], h: f64, value_p: f64, value_q: f64) -> Vec<f64> {
        let (n, w) = (self.n, self.width());
        let mut x = vec![0.0; self.system_dim()];
        for k in 0..self.nodes {
            x[k * w..k * w + n].copy_from_slice(&orbit[k * n..(k + 1) * n]);
            for (b, v) in nulls.iter().enumerate() {
                x[k * w + (b + 1) * n..k * w + (b + 2) * n].copy_from_slice(&v[k * n..(k + 1) * n]);
            }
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
    /// system's unknowns; v, its real part for a Neimark-Sacker; h, 0 unless
    /// a fold). [`parts`](Self::parts) has everything.
    pub fn unpack(&self, x: &[f64]) -> (Vec<f64>, Vec<f64>, f64) {
        let parts = self.parts(x);
        (parts.orbit, parts.v, parts.h)
    }

    /// Every part of a point.
    pub fn parts(&self, x: &[f64]) -> CurveParts {
        let (n, w) = (self.n, self.width());
        let complex = self.kind.is_complex();
        let mut orbit = vec![0.0; n * self.nodes + 1];
        let mut v = vec![0.0; n * self.nodes];
        let mut v_im = if complex { vec![0.0; n * self.nodes] } else { Vec::new() };
        for k in 0..self.nodes {
            orbit[k * n..(k + 1) * n].copy_from_slice(&x[k * w..k * w + n]);
            v[k * n..(k + 1) * n].copy_from_slice(&x[k * w + n..k * w + 2 * n]);
            if complex {
                v_im[k * n..(k + 1) * n].copy_from_slice(&x[k * w + 2 * n..k * w + 3 * n]);
            }
        }
        orbit[n * self.nodes] = x[self.index_t()];
        CurveParts { orbit, v, v_im, h: self.index_h().map_or(0.0, |i| x[i]), theta: self.index_theta().map_or(0.0, |i| x[i]) }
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

    /// Rows: per collocation point, x's n then each null block's n; then x's
    /// periodicity, the null vector's boundary condition, x's phase, v's phase
    /// (fold) or the complex null vector's phase (NS), the normalisation.
    fn residual(&self, x: &[f64], g: &mut [f64]) {
        self.sync_lambda(x);
        let orbit = self.orbit.borrow();
        let n = self.n;
        let parts = self.parts(x);
        let nulls: Vec<&[f64]> = if self.kind.is_complex() { vec![&parts.v, &parts.v_im] } else { vec![&parts.v] };
        let (inner, h) = (&parts.orbit, parts.h);
        let t_period = inner[n * self.nodes];
        let lambda = orbit.lambda().to_vec();
        let (mut f, mut a) = (vec![0.0; n], Matrix::zeros(n, n));
        let width = self.width();
        let mut row = 0;
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (xv, dx) = orbit.state_at(inner, j, c);
                orbit.problem().residual(&xv, &lambda, &mut f);
                orbit.problem().jacobian(&xv, &lambda, &mut a);
                for i in 0..n {
                    g[row + i] = dx[i] - t_period * f[i];
                }
                for (b, v) in nulls.iter().enumerate() {
                    // f_x is real, so the real and imaginary parts obey the
                    // same equation and mix only at the boundary.
                    let (vv, dv) = orbit.state_at(v, j, c);
                    for i in 0..n {
                        let av: f64 = (0..n).map(|k| a[(i, k)] * vv[k]).sum();
                        g[row + (b + 1) * n + i] = dv[i] - t_period * av - h * f[i];
                    }
                }
                row += width;
            }
        }
        let last = (self.nodes - 1) * n;
        for i in 0..n {
            g[row + i] = inner[last + i] - inner[i];
        }
        row += n;
        // The one row that differs between the three: the null vector returns
        // multiplied by the critical multiplier, +1, -1 or exp(i theta).
        match self.kind {
            CycleCurveKind::FoldCycle | CycleCurveKind::PeriodDoubling => {
                let sign = if self.kind == CycleCurveKind::FoldCycle { 1.0 } else { -1.0 };
                for i in 0..n {
                    g[row + i] = parts.v[last + i] - sign * parts.v[i];
                }
                row += n;
            }
            CycleCurveKind::NeimarkSacker => {
                let (ct, st) = (parts.theta.cos(), parts.theta.sin());
                for i in 0..n {
                    g[row + i] = parts.v[last + i] - (ct * parts.v[i] - st * parts.v_im[i]);
                    g[row + n + i] = parts.v_im[last + i] - (st * parts.v[i] + ct * parts.v_im[i]);
                }
                row += 2 * n;
            }
        }
        g[row] = orbit.phase_integral(inner);
        row += 1;
        match self.kind {
            // A periodic v inherits the orbit's translation freedom (v + eps x'
            // solves the same equations): this, the phase condition
            // differentiated, removes it. An antiperiodic v has none.
            CycleCurveKind::FoldCycle => {
                g[row] = orbit.phase_integral(&parts.v);
                row += 1;
            }
            CycleCurveKind::PeriodDoubling => {}
            // exp(i phi) v solves the same problem for any phi, and the
            // normalisation fixes only the modulus: drive the imaginary part
            // of <v, v_ref> to zero, which pins the rotation and nothing else.
            CycleCurveKind::NeimarkSacker => {
                g[row] = match &*self.v_ref.borrow() {
                    Some((re, im)) => orbit.integral_inner(&parts.v_im, re) - orbit.integral_inner(&parts.v, im),
                    None => 0.0,
                };
                row += 1;
            }
        }
        // Without this the null block is homogeneous and v = 0 solves it.
        let mut norm = orbit.integral_inner(&parts.v, &parts.v) + h * h - 1.0;
        if self.kind.is_complex() {
            norm += orbit.integral_inner(&parts.v_im, &parts.v_im);
        }
        g[row] = norm;
    }

    fn jacobian(&self, x: &[f64], dg: &mut Matrix) {
        self.sync_lambda(x);
        let orbit = self.orbit.borrow();
        let problem = orbit.problem();
        let (n, w) = (self.n, self.width());
        let dim = self.system_dim();
        dg.resize_zeroed(dim - 1, dim);
        dg.fill(0.0);
        let parts = self.parts(x);
        let nulls: Vec<&[f64]> = if self.kind.is_complex() { vec![&parts.v, &parts.v_im] } else { vec![&parts.v] };
        let (inner, h) = (&parts.orbit, parts.h);
        let t_period = inner[n * self.nodes];
        let lambda = orbit.lambda().to_vec();
        let (ct, ch, cp, cq) = (self.index_t(), self.index_h(), self.index_p(), self.index_q());
        let (mut f, mut fp, mut fq) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut a, mut dav, mut ap, mut aq) = (Matrix::zeros(n, n), Matrix::zeros(n, n), Matrix::zeros(n, n), Matrix::zeros(n, n));
        let mut row = 0;
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (lv, ld, _) = orbit.coll_coeffs(j, c);
                let (xv, _) = orbit.state_at(inner, j, c);
                problem.residual(&xv, &lambda, &mut f);
                problem.jacobian(&xv, &lambda, &mut a);
                problem.parameter_derivative(&xv, &lambda, self.p, &mut fp);
                problem.parameter_derivative(&xv, &lambda, self.q, &mut fq);
                problem.jacobian_parameter_derivative(&xv, &lambda, self.p, &mut ap);
                problem.jacobian_parameter_derivative(&xv, &lambda, self.q, &mut aq);
                // x rows: d/dx of x' - T f(x).
                for i in 0..n {
                    for (k, (&l, &d)) in lv.iter().zip(&ld).enumerate() {
                        let col = orbit.node_of(j, k) * w;
                        dg[(row + i, col + i)] += d;
                        for p in 0..n {
                            dg[(row + i, col + p)] -= t_period * a[(i, p)] * l;
                        }
                    }
                    dg[(row + i, ct)] = -f[i];
                    dg[(row + i, cp)] = -t_period * fp[i];
                    dg[(row + i, cq)] = -t_period * fq[i];
                }
                // Each null block's rows: d/dv of v' - T f_x v, and d/dx of
                // -T f_x(x) v - h f(x).
                for (b, v) in nulls.iter().enumerate() {
                    let (vv, _) = orbit.state_at(v, j, c);
                    problem.jacobian_directional_derivative(&xv, &lambda, &vv, &mut dav);
                    let (rv, off) = (row + (b + 1) * n, (b + 1) * n);
                    for i in 0..n {
                        for (k, (&l, &d)) in lv.iter().zip(&ld).enumerate() {
                            let col = orbit.node_of(j, k) * w;
                            dg[(rv + i, col + off + i)] += d;
                            for p in 0..n {
                                dg[(rv + i, col + off + p)] -= t_period * a[(i, p)] * l;
                                dg[(rv + i, col + p)] -= (t_period * dav[(i, p)] + h * a[(i, p)]) * l;
                            }
                        }
                        let av: f64 = (0..n).map(|k| a[(i, k)] * vv[k]).sum();
                        let apv: f64 = (0..n).map(|k| ap[(i, k)] * vv[k]).sum();
                        let aqv: f64 = (0..n).map(|k| aq[(i, k)] * vv[k]).sum();
                        dg[(rv + i, ct)] = -av;
                        if let Some(ch) = ch {
                            dg[(rv + i, ch)] = -f[i];
                        }
                        dg[(rv + i, cp)] = -t_period * apv - h * fp[i];
                        dg[(rv + i, cq)] = -t_period * aqv - h * fq[i];
                    }
                }
                row += w;
            }
        }
        // Boundary conditions: x(1) = x(0), then the null vector's.
        let last = (self.nodes - 1) * w;
        for i in 0..n {
            dg[(row + i, last + i)] += 1.0;
            dg[(row + i, i)] -= 1.0;
        }
        row += n;
        match self.kind {
            CycleCurveKind::FoldCycle | CycleCurveKind::PeriodDoubling => {
                let sign = if self.kind == CycleCurveKind::FoldCycle { 1.0 } else { -1.0 };
                for i in 0..n {
                    dg[(row + i, last + n + i)] += 1.0;
                    dg[(row + i, n + i)] -= sign;
                }
                row += n;
            }
            CycleCurveKind::NeimarkSacker => {
                let (cs, sn) = (parts.theta.cos(), parts.theta.sin());
                let cth = self.index_theta().unwrap();
                let (re0, im0) = (&parts.v[..n], &parts.v_im[..n]);
                for i in 0..n {
                    // v_re(1) - (cos v_re(0) - sin v_im(0))
                    dg[(row + i, last + n + i)] += 1.0;
                    dg[(row + i, n + i)] -= cs;
                    dg[(row + i, 2 * n + i)] += sn;
                    dg[(row + i, cth)] = sn * re0[i] + cs * im0[i];
                    // v_im(1) - (sin v_re(0) + cos v_im(0))
                    dg[(row + n + i, last + 2 * n + i)] += 1.0;
                    dg[(row + n + i, n + i)] -= sn;
                    dg[(row + n + i, 2 * n + i)] -= cs;
                    dg[(row + n + i, cth)] = -(cs * re0[i] - sn * im0[i]);
                }
                row += 2 * n;
            }
        }
        // The phase rows (linear) and the normalisation (quadratic).
        let phase_x = row;
        let second = (self.kind != CycleCurveKind::PeriodDoubling).then_some(row + 1);
        let norm = row + 1 + usize::from(second.is_some());
        let v_ref = self.v_ref.borrow();
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (lv, _, wq) = orbit.coll_coeffs(j, c);
                let reference = orbit.reference_at(j, c);
                let (vv, _) = orbit.state_at(&parts.v, j, c);
                let vim = self.kind.is_complex().then(|| orbit.state_at(&parts.v_im, j, c).0);
                let refs = v_ref.as_ref().filter(|_| self.kind.is_complex()).map(|(re, im)| (orbit.state_at(re, j, c).0, orbit.state_at(im, j, c).0));
                for (k, &l) in lv.iter().enumerate() {
                    let col = orbit.node_of(j, k) * w;
                    for i in 0..n {
                        if let Some(r) = &reference {
                            dg[(phase_x, col + i)] += wq * l * r[i];
                            if self.kind == CycleCurveKind::FoldCycle {
                                dg[(row + 1, col + n + i)] += wq * l * r[i];
                            }
                        }
                        if let (Some(s), Some((rre, rim))) = (second, &refs) {
                            // d/dv of int <v_im, ref_re> - <v_re, ref_im>.
                            dg[(s, col + n + i)] -= wq * l * rim[i];
                            dg[(s, col + 2 * n + i)] += wq * l * rre[i];
                        }
                        dg[(norm, col + n + i)] += 2.0 * wq * l * vv[i];
                        if let Some(vi) = &vim {
                            dg[(norm, col + 2 * n + i)] += 2.0 * wq * l * vi[i];
                        }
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

    /// An orbit of dimension 2n or 3n (x and the null blocks per node) with
    /// the border columns.
    fn block_shape(&self) -> Option<BlockShape> {
        let orbit = self.orbit.borrow();
        Some(BlockShape { state_dim: self.width(), intervals: orbit.intervals(), coll_points: orbit.collocation_points(), border_cols: self.border_cols() })
    }

    /// The phase references follow the curve, as on a cycle branch: the
    /// orbit's, and a complex null vector's (it must stay close to the current
    /// vector or its condition stops being a mild one).
    fn point_accepted(&self, x: &[f64]) {
        if self.auto_phase.get() {
            let parts = self.parts(x);
            self.orbit.borrow_mut().set_reference(&parts.orbit);
            if self.kind.is_complex() {
                *self.v_ref.borrow_mut() = Some((parts.v, parts.v_im));
            }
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
/// - a Neimark-Sacker: theta FIRST, from the multipliers (the pair nearest
///   the unit circle with a nonzero imaginary part, the one with positive
///   imaginary part), because it appears in the matrix whose null space is
///   wanted: the collocation rows for v_re and v_im, with the boundary
///   condition v(1) = exp(i theta) v(0) split into real and imaginary parts.
///   That null space is two-dimensional (v and i v), and any vector in it
///   will do;
///
/// scaled to int |v|^2 + h^2 = 1.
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
    let seeded = {
        let mut orbit = curve.orbit_mut();
        orbit.set_reference(inner);
        let mut jac = Matrix::zeros(nv + 1, nv + 1);
        orbit.jacobian(inner, &mut jac);
        let ncoll = nv - n;
        let mut theta = 0.0;
        let (null, sigma) = match kind {
            CycleCurveKind::FoldCycle => null_vector(&jac)?,
            CycleCurveKind::NeimarkSacker => {
                let (mult, _) = floquet_multipliers(&orbit, inner).map_err(|e| SolveStatus::fail(SolveCode::NotConverged, format!("{what} curve: {e}")))?;
                let pair = mult
                    .iter()
                    .filter(|z| z.im > 1e-6)
                    .min_by(|a, b| (a.modulus() - 1.0).abs().total_cmp(&(b.modulus() - 1.0).abs()))
                    .ok_or_else(|| SolveStatus::fail(SolveCode::InvalidInput, format!("{what} curve: no complex pair of multipliers at the located point")))?;
                theta = pair.im.atan2(pair.re);
                let (cs, sn) = (theta.cos(), theta.sin());
                let mut a = Matrix::zeros(2 * nv, 2 * nv);
                for r in 0..ncoll {
                    for c in 0..nv {
                        a[(r, c)] = jac[(r, c)];
                        a[(ncoll + r, nv + c)] = jac[(r, c)];
                    }
                }
                let (br, bi) = (2 * ncoll, 2 * ncoll + n);
                for i in 0..n {
                    // v_re(1) - (cos v_re(0) - sin v_im(0)) = 0
                    a[(br + i, nv - n + i)] = 1.0;
                    a[(br + i, i)] -= cs;
                    a[(br + i, nv + i)] += sn;
                    // v_im(1) - (sin v_re(0) + cos v_im(0)) = 0
                    a[(bi + i, 2 * nv - n + i)] = 1.0;
                    a[(bi + i, i)] -= sn;
                    a[(bi + i, nv + i)] -= cs;
                }
                null_vector(&a)?
            }
            CycleCurveKind::PeriodDoubling => {
                // The collocation rows' x columns, then v(1) + v(0) = 0.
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
        let mut v_im = if kind.is_complex() { null[nv..2 * nv].to_vec() } else { Vec::new() };
        let mut h = if kind.has_h() { null[nv] } else { 0.0 };
        let im_norm = if kind.is_complex() { orbit.integral_inner(&v_im, &v_im) } else { 0.0 };
        let norm = (orbit.integral_inner(&v, &v) + im_norm + h * h).sqrt();
        if norm == 0.0 {
            return Err(SolveStatus::fail(SolveCode::NotConverged, format!("{what} curve: the null vector came back zero")));
        }
        v.iter_mut().chain(v_im.iter_mut()).for_each(|e| *e /= norm);
        h /= norm;
        (v, v_im, h, theta, sigma)
    };
    let (v, v_im, h, theta, sigma) = seeded;
    let x0 = if kind.is_complex() {
        curve.pack_complex(&inner[..nv], inner[nv], &v, &v_im, theta, (at.lambda[p], at.lambda[q]))
    } else {
        curve.pack(&inner[..nv], inner[nv], &v, h, at.lambda[p], at.lambda[q])
    };
    Ok((curve, x0, sigma))
}
