//! Orthogonal collocation for periodic orbits (specification section 7.2,
//! milestone M6).
//!
//! **The problem.** A periodic orbit of period T is written on [0, 1] by
//! scaling time, which turns the period into an unknown instead of a moving
//! boundary:
//!
//! ```text
//! x'(t) = T F(x(t), lambda),   t in [0, 1]
//! x(0)  = x(1)
//! integral over [0,1] of <x(t), xref'(t)> dt = 0
//! ```
//!
//! The last is the phase condition. Without it the problem is singular (a
//! time-translate of a solution is a solution, so the Jacobian has a null
//! vector along the orbit). The integral form stays smooth as the orbit
//! deforms under continuation, where a Poincare section can be grazed or
//! missed. Writing (x - xref) instead of x changes nothing: the extra term is
//! half the change of |xref|^2 over a period, zero for a periodic reference.
//!
//! **The discretisation.** [0, 1] is cut into `nint` intervals; on each, x is
//! a polynomial of degree m given by its values at m + 1 equally spaced local
//! nodes, so the last node of one interval IS the first of the next and
//! continuity costs nothing. The equation is imposed at the m Gauss-Legendre
//! points of each interval, where a degree-m approximation is
//! superconvergent (order 2m at the mesh points).
//!
//! ```text
//! unknowns:   n (nint m + 1) node values, and T
//! equations:  n nint m collocation, n periodicity, 1 phase
//! ```
//!
//! **The trivial solution.** The constant orbit at an equilibrium satisfies
//! all three exactly (x' = 0 = F, and the phase integral of a constant
//! against a periodic derivative is zero) and is a strong attractor for a
//! square solve. Continuation's arclength condition forbids it; a standalone
//! solve does not, so a caller must check the result has not collapsed.
//!
//! **Node order.** Unknowns are node-major: node k's state is
//! `x[k n .. (k+1) n]`, and T is last.

use std::cell::{Cell, RefCell};

use crate::continuation::DefiningSystem;
use crate::complex::{Complex, cx};
use crate::linalg::{Lu, eigen, eigenvalues};
use crate::matrix::Matrix;
use crate::newton::NonlinearSystem;
use crate::problem::BifurcationProblem;
use crate::types::{BifurcationInfo, BifurcationKind, Confidence, CurvePoint, SolveCode, SolveStatus};

/// Gauss-Legendre nodes and weights on [0, 1].
#[derive(Clone, Debug, PartialEq)]
pub struct GaussRule {
    pub nodes: Vec<f64>,
    pub weights: Vec<f64>,
}

impl GaussRule {
    /// The m-point rule, 1 <= m <= 12: Newton on the Legendre polynomial by
    /// its three-term recurrence, mapped from [-1, 1] to [0, 1], nodes sorted
    /// increasing (the assembly pairs basis rows with weights by index).
    pub fn new(m: usize) -> Result<Self, SolveStatus> {
        if !(1..=12).contains(&m) {
            return Err(SolveStatus::fail(SolveCode::InvalidInput, format!("Gauss rule: {m} points is outside the supported range 1..12")));
        }
        let mut pairs = Vec::with_capacity(m);
        for i in 0..m {
            let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (m as f64 + 0.5)).cos();
            let mut pp = 0.0;
            for _ in 0..100 {
                let (mut p1, mut p2) = (1.0, 0.0);
                for j in 1..=m {
                    let p0 = p2;
                    p2 = p1;
                    p1 = ((2.0 * j as f64 - 1.0) * z * p2 - (j as f64 - 1.0) * p0) / j as f64;
                }
                // p1 = P_m(z); its derivative by the standard identity.
                pp = m as f64 * (z * p1 - p2) / (z * z - 1.0);
                let z1 = z;
                z = z1 - p1 / pp;
                if (z - z1).abs() < 1e-15 {
                    break;
                }
            }
            // The weight on [-1,1] is 2/((1-z^2) P'^2); halved for [0,1].
            pairs.push((0.5 * (1.0 - z), 1.0 / ((1.0 - z * z) * pp * pp)));
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(Self { nodes: pairs.iter().map(|p| p.0).collect(), weights: pairs.iter().map(|p| p.1).collect() })
    }

    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }
}

/// The Lagrange basis on m + 1 equally spaced local nodes of [0, 1], sampled
/// at the collocation points: `value[c][k] = L_k(zeta_c)`,
/// `deriv[c][k] = L_k'(zeta_c)`. Neither depends on the mesh or the
/// solution, so both are computed once.
#[derive(Clone, Debug, PartialEq)]
pub struct LagrangeBasis {
    pub m: usize,
    pub value: Vec<Vec<f64>>,
    pub deriv: Vec<Vec<f64>>,
}

impl LagrangeBasis {
    pub fn new(m: usize, gauss: &GaussRule) -> Self {
        let local: Vec<f64> = (0..=m).map(|k| k as f64 / m as f64).collect();
        let mut value = vec![vec![0.0; m + 1]; gauss.len()];
        let mut deriv = vec![vec![0.0; m + 1]; gauss.len()];
        for (c, &zeta) in gauss.nodes.iter().enumerate() {
            for k in 0..=m {
                let (mut num, mut den) = (1.0, 1.0);
                for j in (0..=m).filter(|&j| j != k) {
                    num *= zeta - local[j];
                    den *= local[k] - local[j];
                }
                value[c][k] = num / den;
                // L_k' as a sum of products, never dividing by (zeta - t_j).
                let mut term = 0.0;
                for i in (0..=m).filter(|&i| i != k) {
                    term += (0..=m).filter(|&j| j != k && j != i).map(|j| zeta - local[j]).product::<f64>();
                }
                deriv[c][k] = term / den;
            }
        }
        Self { m, value, deriv }
    }
}

/// L_q'(t_k) for the m + 1 equally spaced local nodes of [0, 1].
fn lagrange_deriv_at_node(m: usize, q: usize, k: usize) -> f64 {
    let t = |j: usize| j as f64 / m as f64;
    let den: f64 = (0..=m).filter(|&j| j != q).map(|j| t(q) - t(j)).product();
    let term: f64 = (0..=m).filter(|&i| i != q).map(|i| (0..=m).filter(|&j| j != q && j != i).map(|j| t(k) - t(j)).product::<f64>()).sum();
    term / den
}

/// The discretised periodic-orbit problem as a square system in
/// (node values, T) at a FIXED parameter vector.
pub struct PeriodicOrbitSystem<P: BifurcationProblem> {
    problem: P,
    n: usize,
    nint: usize,
    m: usize,
    lambda: Vec<f64>,
    gauss: GaussRule,
    basis: LagrangeBasis,
    /// `nint + 1` mesh points from 0 to 1.
    mesh: Vec<f64>,
    /// The reference orbit's derivative at the nodes, for the phase condition.
    ref_deriv: Option<Vec<f64>>,
}

impl<P: BifurcationProblem> PeriodicOrbitSystem<P> {
    /// `nint` intervals of `m` collocation points (Delphi's defaults: 20, 4)
    /// on a uniform mesh, at parameters `lambda`.
    pub fn new(problem: P, lambda: &[f64], nint: usize, m: usize) -> Result<Self, SolveStatus> {
        if nint < 1 {
            return Err(SolveStatus::fail(SolveCode::InvalidInput, "periodic orbit: at least one mesh interval is needed"));
        }
        let gauss = GaussRule::new(m)?;
        let basis = LagrangeBasis::new(m, &gauss);
        let n = problem.state_dim();
        Ok(Self {
            problem,
            n,
            nint,
            m,
            lambda: lambda.to_vec(),
            gauss,
            basis,
            mesh: (0..=nint).map(|j| j as f64 / nint as f64).collect(),
            ref_deriv: None,
        })
    }

    pub fn problem(&self) -> &P {
        &self.problem
    }

    pub fn state_dim(&self) -> usize {
        self.n
    }

    pub fn intervals(&self) -> usize {
        self.nint
    }

    pub fn collocation_points(&self) -> usize {
        self.m
    }

    /// `nint m + 1`.
    pub fn node_count(&self) -> usize {
        self.nint * self.m + 1
    }

    pub fn mesh(&self) -> &[f64] {
        &self.mesh
    }

    pub fn lambda(&self) -> &[f64] {
        &self.lambda
    }

    pub fn set_lambda(&mut self, lambda: &[f64]) {
        self.lambda = lambda.to_vec();
    }

    /// The time t in [0, 1] of node `node`.
    pub fn node_time(&self, node: usize) -> f64 {
        let (j, k) = if node == self.node_count() - 1 { (self.nint - 1, self.m) } else { (node / self.m, node % self.m) };
        self.mesh[j] + (k as f64 / self.m as f64) * (self.mesh[j + 1] - self.mesh[j])
    }

    fn node_index(&self, interval: usize, local: usize) -> usize {
        interval * self.m + local
    }

    pub fn period_of(&self, x: &[f64]) -> f64 {
        x[self.n * self.node_count()]
    }

    /// The state at node `node`.
    pub fn node_value<'a>(&self, x: &'a [f64], node: usize) -> &'a [f64] {
        &x[node * self.n..(node + 1) * self.n]
    }

    /// The state and its t-derivative at collocation point c of interval j.
    pub fn state_at(&self, x: &[f64], interval: usize, c: usize) -> (Vec<f64>, Vec<f64>) {
        let n = self.n;
        let h = self.mesh[interval + 1] - self.mesh[interval];
        let (mut xv, mut dv) = (vec![0.0; n], vec![0.0; n]);
        for k in 0..=self.m {
            let g = self.node_index(interval, k) * n;
            let (lv, ld) = (self.basis.value[c][k], self.basis.deriv[c][k] / h);
            for i in 0..n {
                xv[i] += lv * x[g + i];
                dv[i] += ld * x[g + i];
            }
        }
        (xv, dv)
    }

    /// The small-amplitude guess of section 7.6,
    /// `x(t) = centre + amplitude (dir_re cos 2 pi t - dir_im sin 2 pi t)`,
    /// i.e. `centre + amplitude 2 Re(q e^{2 pi i t})` with q = dir_re + i dir_im.
    /// q must be the eigenvector for +i omega: with its conjugate the guess
    /// circles the other way and the solve converges to the same orbit with a
    /// NEGATIVE period - a correct solution of the problem, and not the one
    /// wanted. For dx/dt = -w y, dy/dt = w x it is (1, -i). Returns the
    /// packed unknowns, adopted as the phase reference.
    pub fn guess_from_circle(&mut self, centre: &[f64], dir_re: &[f64], dir_im: &[f64], amplitude: f64, period: f64) -> Vec<f64> {
        let n = self.n;
        let mut x = vec![0.0; n * self.node_count() + 1];
        for node in 0..self.node_count() {
            let t = 2.0 * std::f64::consts::PI * self.node_time(node);
            for i in 0..n {
                x[node * n + i] = centre[i] + amplitude * (dir_re[i] * t.cos() - dir_im[i] * t.sin());
            }
        }
        x[n * self.node_count()] = period;
        self.set_reference(&x);
        x
    }

    /// Adopt `x` as the phase reference: its t-derivative at every node, from
    /// the interval polynomial. A shared node takes the derivative from the
    /// interval that reaches it last. The derivative of a collocation
    /// solution JUMPS across a mesh point, so that value is one side's: the
    /// reference does not satisfy its own phase condition, and re-pointing it
    /// at the current solution moves the phase row by itself (Delphi measured
    /// 6.6e-1 on van der Pol with the orbit unchanged to 1e-11). A residual
    /// must be read block by block: collocation and periodicity say whether
    /// the orbit is right, the phase row only where t = 0 sits.
    pub fn set_reference(&mut self, x: &[f64]) {
        let n = self.n;
        let mut d = vec![0.0; self.node_count() * n];
        for j in 0..self.nint {
            let h = self.mesh[j + 1] - self.mesh[j];
            for k in 0..=self.m {
                let node = self.node_index(j, k);
                for i in 0..n {
                    d[node * n + i] = 0.0;
                }
                for q in 0..=self.m {
                    let g = self.node_index(j, q) * n;
                    let w = lagrange_deriv_at_node(self.m, q, k) / h;
                    for i in 0..n {
                        d[node * n + i] += w * x[g + i];
                    }
                }
            }
        }
        self.ref_deriv = Some(d);
    }

    pub fn has_reference(&self) -> bool {
        self.ref_deriv.is_some()
    }

    /// The reference orbit's t-derivative at the nodes (node-major), which
    /// the phase integral is taken against.
    pub fn reference_derivative(&self) -> Option<&[f64]> {
        self.ref_deriv.as_deref()
    }

    /// The largest distance of a node from `centre`.
    pub fn max_radius(&self, x: &[f64], centre: &[f64]) -> f64 {
        (0..self.node_count()).map(|k| self.radius(x, k, centre)).fold(0.0, f64::max)
    }

    /// The smallest distance of a node from `centre`.
    pub fn min_radius(&self, x: &[f64], centre: &[f64]) -> f64 {
        (0..self.node_count()).map(|k| self.radius(x, k, centre)).fold(f64::INFINITY, f64::min)
    }

    fn radius(&self, x: &[f64], node: usize, centre: &[f64]) -> f64 {
        self.node_value(x, node).iter().zip(centre).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt()
    }

    /// The reference derivative interpolated to collocation point c of
    /// interval j (the phase integrand's second factor).
    fn ref_at(&self, d: &[f64], interval: usize, c: usize) -> Vec<f64> {
        let n = self.n;
        let mut r = vec![0.0; n];
        for k in 0..=self.m {
            let g = self.node_index(interval, k) * n;
            for i in 0..n {
                r[i] += self.basis.value[c][k] * d[g + i];
            }
        }
        r
    }
}

impl<P: BifurcationProblem> NonlinearSystem for PeriodicOrbitSystem<P> {
    fn dim(&self) -> usize {
        self.n * self.node_count() + 1
    }

    fn residual(&self, x: &[f64], r: &mut [f64]) {
        let n = self.n;
        let t_period = self.period_of(x);
        let mut row = 0;
        let mut f = vec![0.0; n];
        // Collocation: x'(zeta) - T F(x(zeta)) = 0 at every Gauss point.
        for j in 0..self.nint {
            for c in 0..self.m {
                let (xv, dv) = self.state_at(x, j, c);
                self.problem.residual(&xv, &self.lambda, &mut f);
                for i in 0..n {
                    r[row] = dv[i] - t_period * f[i];
                    row += 1;
                }
            }
        }
        // Periodicity: the duplicated end node equals the first.
        let last = (self.node_count() - 1) * n;
        for i in 0..n {
            r[row] = x[last + i] - x[i];
            row += 1;
        }
        // Phase: the integral of <x, xref'> by the same Gauss rule.
        let mut phase = 0.0;
        if let Some(d) = &self.ref_deriv {
            for j in 0..self.nint {
                let h = self.mesh[j + 1] - self.mesh[j];
                for c in 0..self.m {
                    let (xv, _) = self.state_at(x, j, c);
                    let rv = self.ref_at(d, j, c);
                    phase += self.gauss.weights[c] * h * xv.iter().zip(&rv).map(|(a, b)| a * b).sum::<f64>();
                }
            }
        }
        r[row] = phase;
    }

    fn jacobian(&self, x: &[f64], jm: &mut Matrix) {
        let n = self.n;
        let dim = self.dim();
        jm.resize_zeroed(dim, dim);
        jm.fill(0.0);
        let t_period = self.period_of(x);
        let t_col = n * self.node_count();
        let mut a = Matrix::zeros(n, n);
        let mut f = vec![0.0; n];
        let mut row = 0;
        for j in 0..self.nint {
            let h = self.mesh[j + 1] - self.mesh[j];
            for c in 0..self.m {
                let (xv, _) = self.state_at(x, j, c);
                self.problem.residual(&xv, &self.lambda, &mut f);
                self.problem.jacobian(&xv, &self.lambda, &mut a);
                for i in 0..n {
                    // d/d(node values) of x'(zeta) - T F(x(zeta)).
                    for k in 0..=self.m {
                        let g = self.node_index(j, k) * n;
                        let (lv, ld) = (self.basis.value[c][k], self.basis.deriv[c][k] / h);
                        jm[(row, g + i)] += ld;
                        for p in 0..n {
                            jm[(row, g + p)] -= t_period * a[(i, p)] * lv;
                        }
                    }
                    jm[(row, t_col)] = -f[i];
                    row += 1;
                }
            }
        }
        // Periodicity.
        let last = (self.node_count() - 1) * n;
        for i in 0..n {
            jm[(row, last + i)] += 1.0;
            jm[(row, i)] -= 1.0;
            row += 1;
        }
        // Phase: linear in x; quadrature weight times the reference derivative.
        if let Some(d) = &self.ref_deriv {
            for j in 0..self.nint {
                let h = self.mesh[j + 1] - self.mesh[j];
                for c in 0..self.m {
                    let w = self.gauss.weights[c] * h;
                    let rv = self.ref_at(d, j, c);
                    for k in 0..=self.m {
                        let g = self.node_index(j, k) * n;
                        let lv = self.basis.value[c][k];
                        for i in 0..n {
                            jm[(row, g + i)] += w * lv * rv[i];
                        }
                    }
                }
            }
        }
    }
}

// ---- Cycle branches: continuation in one parameter (section 7) ------------------

/// A periodic orbit continued in ONE parameter. The unknowns are the
/// collocation unknowns with the active parameter appended,
/// x = (node values, T, lambda_active), so N = n (nint m + 1) + 2 and the
/// equations (collocation, periodicity, phase) number N - 1: the shape
/// [`DefiningSystem`] wants, continued by the same engine as everything else.
///
/// **Arclength is what makes this work.** The square system at a fixed
/// parameter has the trivial constant orbit as a competing solution, always
/// there and a strong attractor; a step of prescribed arclength cannot land
/// on it.
///
/// **The phase reference moves**: it is re-pointed at the accepted point
/// (`point_accepted`), between corrector steps and never inside one.
pub struct PeriodicOrbitCurve<P: BifurcationProblem> {
    orbit: RefCell<PeriodicOrbitSystem<P>>,
    active: usize,
    n: usize,
    nodes: usize,
    auto_phase: Cell<bool>,
    largest_amplitude: Cell<f64>,
    /// Peak-to-peak amplitude of the predictor when the branch was started at
    /// a Hopf point; 0 otherwise.
    start_amplitude: Cell<f64>,
    /// Orbits smaller than this fraction of the largest seen are the branch
    /// shrinking onto an equilibrium: nothing is reported on them.
    min_amplitude_fraction: Cell<f64>,
    /// Orbits within this factor of the Hopf predictor's amplitude are the
    /// Hopf itself, where every test function fires.
    origin_factor: Cell<f64>,
    last_trivial_error: Cell<f64>,
}

impl<P: BifurcationProblem> PeriodicOrbitCurve<P> {
    /// Continue cycles of `problem` in parameter `active`, the others held at
    /// `lambda0`, on `nint` intervals of `m` collocation points.
    pub fn new(problem: P, lambda0: &[f64], active: usize, nint: usize, m: usize) -> Result<Self, SolveStatus> {
        if active >= lambda0.len() {
            return Err(SolveStatus::fail(SolveCode::InvalidInput, format!("cycle branch: active parameter {active} is out of range ({} parameters)", lambda0.len())));
        }
        let orbit = PeriodicOrbitSystem::new(problem, lambda0, nint, m)?;
        let (n, nodes) = (orbit.state_dim(), orbit.node_count());
        Ok(Self {
            orbit: RefCell::new(orbit),
            active,
            n,
            nodes,
            auto_phase: Cell::new(true),
            largest_amplitude: Cell::new(0.0),
            start_amplitude: Cell::new(0.0),
            min_amplitude_fraction: Cell::new(1e-3),
            origin_factor: Cell::new(3.0),
            last_trivial_error: Cell::new(f64::NAN),
        })
    }

    /// The orbit system (mesh, reference, node layout).
    pub fn orbit(&self) -> std::cell::Ref<'_, PeriodicOrbitSystem<P>> {
        self.orbit.borrow()
    }

    pub fn state_dim(&self) -> usize {
        self.n
    }

    /// The orbit's unknowns within x (node values and T).
    fn inner<'a>(&self, x: &'a [f64]) -> &'a [f64] {
        &x[..self.n * self.nodes + 1]
    }

    fn parameter(&self, x: &[f64]) -> f64 {
        x[self.n * self.nodes + 1]
    }

    /// Move the orbit system's parameters to x's.
    fn sync_lambda(&self, x: &[f64]) {
        let mut orbit = self.orbit.borrow_mut();
        let mut l = orbit.lambda().to_vec();
        l[self.active] = self.parameter(x);
        orbit.set_lambda(&l);
    }

    pub fn period_of(&self, x: &[f64]) -> f64 {
        x[self.n * self.nodes]
    }

    /// Peak-to-peak over all nodes and components: how big the orbit is,
    /// without needing a centre.
    pub fn amplitude_of(&self, x: &[f64]) -> f64 {
        (0..self.n)
            .map(|i| {
                let values = (0..self.nodes).map(|k| x[k * self.n + i]);
                let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)));
                hi - lo
            })
            .fold(0.0, f64::max)
    }

    /// The largest amplitude accepted so far on this branch.
    pub fn largest_amplitude_seen(&self) -> f64 {
        self.largest_amplitude.get()
    }

    /// The predictor's peak-to-peak amplitude if the branch started at a Hopf
    /// point, else 0. Orbits that small are the Hopf itself, not cycles.
    pub fn start_amplitude(&self) -> f64 {
        self.start_amplitude.get()
    }

    /// The fraction of the largest amplitude seen below which an orbit counts
    /// as the branch shrinking onto an equilibrium (default 1e-3; relative,
    /// because units differ between models). Zero shows everything, which is
    /// worth doing when a branch behaves oddly.
    pub fn set_min_amplitude_fraction(&self, f: f64) {
        self.min_amplitude_fraction.set(f);
    }

    /// The trivial multiplier's distance from 1 at the last test-function
    /// evaluation: the accuracy diagnostic of section 7.5.
    pub fn trivial_multiplier_error(&self) -> f64 {
        self.last_trivial_error.get()
    }

    /// The Floquet multipliers of the cycle at x, and the trivial one's error.
    pub fn multipliers_at(&self, x: &[f64]) -> Result<(Vec<Complex>, f64), String> {
        self.sync_lambda(x);
        floquet_multipliers(&self.orbit.borrow(), self.inner(x))
    }

    /// Re-point the phase reference at each accepted point (on by default).
    /// Off holds the residual fixed, as a Jacobian check needs.
    pub fn set_auto_phase(&self, on: bool) {
        self.auto_phase.set(on);
    }

    /// The small-amplitude predictor of section 7.6, packed for the engine:
    /// a circle around `centre` in the plane of q = q_re + i q_im (the
    /// eigenvector for +i omega), of the given amplitude, period 2 pi / omega,
    /// at parameter value `value`. Adopted as the phase reference.
    pub fn predict_from_hopf(&self, centre: &[f64], q_re: &[f64], q_im: &[f64], omega: f64, amplitude: f64, value: f64) -> Vec<f64> {
        let mut x = self.orbit.borrow_mut().guess_from_circle(centre, q_re, q_im, amplitude, 2.0 * std::f64::consts::PI / omega);
        x.push(value);
        x
    }
}

impl<P: BifurcationProblem> DefiningSystem for PeriodicOrbitCurve<P> {
    fn system_dim(&self) -> usize {
        self.n * self.nodes + 2
    }

    /// The index of the parameter in x - NOT in the model's parameter list.
    /// (Delphi returned the model index once, and the engine bounds-checked a
    /// node value as the parameter: one step, then "parameter bound".)
    fn active_parameter_index(&self) -> usize {
        self.n * self.nodes + 1
    }

    fn residual(&self, x: &[f64], g: &mut [f64]) {
        self.sync_lambda(x);
        self.orbit.borrow().residual(self.inner(x), g);
    }

    fn jacobian(&self, x: &[f64], dg: &mut Matrix) {
        self.sync_lambda(x);
        let orbit = self.orbit.borrow();
        let rows = self.system_dim() - 1;
        let mut square = Matrix::zeros(rows, rows);
        orbit.jacobian(self.inner(x), &mut square);
        dg.resize_zeroed(rows, rows + 1);
        for j in 0..rows {
            for i in 0..rows {
                dg[(i, j)] = square[(i, j)];
            }
        }
        // The parameter column: only the collocation rows contain lambda,
        // as -T dF/dlambda at each collocation point.
        let t_period = self.period_of(x);
        let mut dfdp = vec![0.0; self.n];
        let mut row = 0;
        for j in 0..orbit.intervals() {
            for c in 0..orbit.collocation_points() {
                let (xv, _) = orbit.state_at(x, j, c);
                orbit.problem().parameter_derivative(&xv, orbit.lambda(), self.active, &mut dfdp);
                for v in &dfdp {
                    dg[(row, rows)] = -t_period * v;
                    row += 1;
                }
            }
        }
    }

    fn test_function_count(&self) -> usize {
        4
    }

    /// LPC is the tangent's parameter component (the branch turning, as for
    /// an equilibrium fold); PD, NS and BPC come from the multipliers. Must
    /// not touch the phase reference: this runs at every bisection trial too.
    fn test_functions(&self, x: &[f64], tau: &[f64], psi: &mut [f64]) {
        psi.iter_mut().for_each(|v| *v = 0.0);
        psi[TF_LPC] = tau[self.active_parameter_index()];
        if let Ok((mult, trivial_error)) = self.multipliers_at(x) {
            self.last_trivial_error.set(trivial_error);
            let (pd, ns, bpc) = multiplier_test_functions(&mult);
            psi[TF_PD] = pd;
            psi[TF_NS] = ns;
            psi[TF_BPC] = bpc;
        }
    }

    fn test_function_kind(&self, i: usize) -> BifurcationKind {
        match i {
            TF_LPC => BifurcationKind::FoldCycle,
            TF_PD => BifurcationKind::PeriodDoubling,
            TF_NS => BifurcationKind::NeimarkSacker,
            TF_BPC => BifurcationKind::BranchPointCycle,
            _ => BifurcationKind::None,
        }
    }

    fn process_singularity(&self, i: usize, x: &[f64], tau: &[f64]) -> Result<BifurcationInfo, String> {
        let (mult, trivial_error) = self.multipliers_at(x).map_err(|e| format!("the Floquet multipliers could not be computed at the located point: {e}"))?;
        // The trivial multiplier's error says how far the others can be
        // trusted - but NOT for the fold, which uses no multiplier. Delphi
        // gated the fold too and lost Morris-Lecar's fold of cycles: its
        // location agreed to ten figures at 40, 80 and 160 intervals while the
        // error ran 1.1e-3, 6.1e-4, 1.3e-4.
        if i != TF_LPC && trivial_error > TRIVIAL_MULTIPLIER_TOL {
            return Err(format!("the trivial multiplier is off by {trivial_error:.3e}, so the orbit is too poorly resolved for its multipliers to be classified"));
        }
        let amplitude = self.amplitude_of(x);
        // A branch BEGINS at its Hopf point with zero amplitude, where it turns
        // in the parameter and every multiplier is at 1: every test fires and
        // none of it is a bifurcation of cycles. This has to be TOLD (by
        // start_cycle_at_hopf), not inferred: a branch that starts large and
        // shrinks (the Bautin normal form, continued down to its fold) would
        // have exactly the fold suppressed by a rule like "near the starting
        // amplitude".
        let start = self.start_amplitude.get();
        if start > 0.0 && amplitude < self.origin_factor.get() * start {
            return Err(format!(
                "the orbit here has amplitude {amplitude:.3e}, still within {:.1} times the {start:.3e} the branch started with: this is the Hopf point the cycles grow out of, where every one of these test functions fires, and not a bifurcation on the branch",
                self.origin_factor.get()
            ));
        }
        // A branch ending by shrinking onto an equilibrium fires them all too
        // (the multipliers tend to exp(T lambda_i), which is 1 at a Hopf).
        // Relative to the largest orbit seen: units differ between models.
        let largest = self.largest_amplitude.get();
        if largest > 0.0 && amplitude < self.min_amplitude_fraction.get() * largest {
            return Err(format!(
                "the orbit amplitude here is {amplitude:.3e}, a fraction {:.1e} of the largest on this branch ({largest:.3e}): the cycle is shrinking back onto an equilibrium, so this is the end of the branch rather than a bifurcation on it",
                amplitude / largest
            ));
        }

        let mut info = BifurcationInfo { point: self.decode(x), confidence: Confidence::Spectrum, ..Default::default() };
        let period = self.period_of(x);
        info.normal_form.set("trivialMultiplierError", trivial_error);
        info.normal_form.set("period", period);
        info.normal_form.set("amplitude", amplitude);
        let t = trivial_index(&mult);
        let others = || mult.iter().enumerate().filter(move |(k, _)| *k != t).map(|(_, z)| *z);
        match i {
            TF_LPC => {
                info.kind = BifurcationKind::FoldCycle;
                info.detail = format!("fold of cycles: the branch turns in the parameter, period {period:.6}");
            }
            TF_PD => {
                let nearest = others().map(|z| (z + cx(1.0, 0.0)).modulus()).fold(f64::INFINITY, f64::min);
                if nearest > MULTIPLIER_CONFIRM_TOL {
                    return Err(format!("the period-doubling function changed sign but no multiplier is near -1 (nearest is {nearest:.3e} away)"));
                }
                info.kind = BifurcationKind::PeriodDoubling;
                info.normal_form.set("multiplierDistance", nearest);
                info.detail = format!("period doubling: a multiplier is at -1 to {nearest:.3e}; the doubled orbit has period {:.6}", 2.0 * period);
            }
            TF_NS => {
                // A COMPLEX pair on the unit circle. The product also vanishes
                // for a real pair mu, 1/mu: the cycle analogue of a neutral
                // saddle, not a bifurcation.
                let on_circle = others().filter(|z| (z.modulus() - 1.0).abs() < MULTIPLIER_CONFIRM_TOL && z.im.abs() > 1e-6).count();
                if on_circle < 2 {
                    return Err(format!("the Neimark-Sacker function vanished but only {on_circle} complex multipliers are on the unit circle; a real pair mu, 1/mu does this too and is not a bifurcation"));
                }
                info.kind = BifurcationKind::NeimarkSacker;
                info.detail = "Neimark-Sacker: a complex pair of multipliers crosses the unit circle, so an invariant torus is born".to_owned();
            }
            TF_BPC => {
                let nearest = others().map(|z| (z - cx(1.0, 0.0)).modulus()).fold(f64::INFINITY, f64::min);
                if nearest > MULTIPLIER_CONFIRM_TOL {
                    return Err(format!("the branch-point function changed sign but no second multiplier is near +1 (nearest is {nearest:.3e} away)"));
                }
                // At a FOLD of cycles a second multiplier is at +1 too; as for
                // equilibria, the tangent tells them apart.
                let turning = tau[self.active_parameter_index()];
                if turning.abs() < 1e-4 {
                    return Err(format!("a second multiplier is at +1, but the tangent's parameter component is {turning:.3e}, so the branch is turning here: this is a fold of cycles and is reported as one"));
                }
                info.kind = BifurcationKind::BranchPointCycle;
                info.detail = format!("branch point of cycles: a second multiplier is at +1 to {nearest:.3e}, with the branch passing through rather than turning");
            }
            _ => return Err(format!("cycle branch: unknown test function {i}")),
        }
        Ok(info)
    }

    /// `u` is the orbit at t = 0, so a cycle point has an equilibrium point's
    /// shape and anything that plots one can plot the other; `period`,
    /// `u_min` and `u_max` describe the orbit independently of its phase
    /// (what a diagram of cycles plots). No spectrum: F_u at one point of the
    /// orbit is not what stability of a cycle means (that is the Floquet
    /// multipliers), so the unstable dimension is written as "not known".
    fn decode(&self, x: &[f64]) -> CurvePoint {
        self.sync_lambda(x);
        let orbit = self.orbit.borrow();
        let n = self.n;
        let mut p = CurvePoint { u: x[..n].to_vec(), lambda: orbit.lambda().to_vec(), period: self.period_of(x), ..Default::default() };
        p.u_min = vec![f64::INFINITY; n];
        p.u_max = vec![f64::NEG_INFINITY; n];
        for k in 0..self.nodes {
            for i in 0..n {
                p.u_min[i] = p.u_min[i].min(x[k * n + i]);
                p.u_max[i] = p.u_max[i].max(x[k * n + i]);
            }
        }
        p
    }

    fn point_accepted(&self, x: &[f64]) {
        self.largest_amplitude.set(self.largest_amplitude.get().max(self.amplitude_of(x)));
        if self.auto_phase.get() {
            self.orbit.borrow_mut().set_reference(self.inner(x));
        }
    }
}

/// Start a cycle branch at a located Hopf point: the eigenvector q for the
/// eigenvalue with POSITIVE imaginary part nearest the axis (which fixes the
/// direction of travel; its conjugate gives a negative period), normalised
/// so the predicted circle has the requested `amplitude` whatever the
/// eigensolver's scaling, at the Hopf's parameter value (the corrector moves
/// it). q's phase is arbitrary and the phase condition fixes it. The
/// amplitude is the caller's: a numerically comfortable one depends on the
/// model's state scale (Delphi's harness uses a hundredth of the largest
/// state at the Hopf, at least 1e-4).
pub fn start_cycle_at_hopf<P: BifurcationProblem>(
    problem: P,
    hopf: &CurvePoint,
    active: usize,
    amplitude: f64,
    nint: usize,
    m: usize,
) -> Result<(PeriodicOrbitCurve<P>, Vec<f64>), SolveStatus> {
    let n = problem.state_dim();
    let mut a = Matrix::zeros(n, n);
    problem.jacobian(&hopf.u, &hopf.lambda, &mut a);
    let e = eigen(&a, false, true).map_err(|s| SolveStatus::fail(s.code, format!("the eigenvectors could not be computed at the Hopf point: {}", s.detail)))?;
    let k = (0..e.values.len())
        .filter(|&k| e.values[k].im > 0.0)
        .min_by(|&a, &b| e.values[a].re.abs().total_cmp(&e.values[b].re.abs()))
        .ok_or_else(|| SolveStatus::fail(SolveCode::InvalidInput, "there is no eigenvalue pair with nonzero imaginary part here, so this is not a Hopf point"))?;
    let omega = e.values[k].im;
    let q = &e.right[k];
    let scale = q.iter().map(|z| z.re * z.re + z.im * z.im).sum::<f64>().sqrt();
    if scale == 0.0 {
        return Err(SolveStatus::fail(SolveCode::LinAlgError, "the critical eigenvector is zero"));
    }
    let q_re: Vec<f64> = q.iter().map(|z| z.re / scale).collect();
    let q_im: Vec<f64> = q.iter().map(|z| z.im / scale).collect();
    let curve = PeriodicOrbitCurve::new(problem, &hopf.lambda, active, nint, m)?;
    let x0 = curve.predict_from_hopf(&hopf.u, &q_re, &q_im, omega, amplitude, hopf.lambda[active]);
    // Peak-to-peak: twice the requested radius.
    curve.start_amplitude.set(2.0 * amplitude.abs());
    Ok((curve, x0))
}

// ---- Floquet multipliers and the cycle test functions (section 7.5) ------------

/// The Floquet multipliers of the orbit `x` (node values and T): the
/// eigenvalues of the monodromy matrix M = Phi(1), where
/// Phi' = T F_u(x(t)) Phi, Phi(0) = I. Returned with the trivial multiplier's
/// distance from 1, the accuracy diagnostic section 7.5 asks for (one
/// multiplier is always exactly 1: translation along the orbit).
///
/// **How.** The collocation rows of the orbit's own Jacobian ARE the
/// discretised operator d/dt - T F_u, so no new assembly is needed: take
/// them, replace the periodicity and phase rows by Phi(0) = e_j, and the
/// solution is column j of Phi at every node; its value at the last node is
/// column j of M. One factorisation serves all n columns.
///
/// **Accuracy.** This is the straightforward assembly, which section 7.5
/// warns loses accuracy for strongly stable orbits (Fairgrieve and Gladwell
/// is the remedy). Delphi measured it on the Hopf normal form, whose
/// nontrivial multiplier is exp(-2 mu T): relative error 7e-13 at 0.48,
/// 3e-11 at 1.5e-5, 1e-8 at 9.4e-9. Detection only needs multipliers near the
/// unit circle, where it is accurate to ~1e-13.
pub fn floquet_multipliers<P: BifurcationProblem>(orbit: &PeriodicOrbitSystem<P>, x: &[f64]) -> Result<(Vec<Complex>, f64), String> {
    let n = orbit.state_dim();
    let nodes = orbit.node_count();
    let dim = n * nodes;
    let ncoll = n * orbit.intervals() * orbit.collocation_points();
    let mut j = Matrix::zeros(dim + 1, dim + 1);
    orbit.jacobian(x, &mut j);
    // The variational operator from the collocation rows; Phi(0) = I below.
    let mut a = Matrix::zeros(dim, dim);
    for col in 0..dim {
        for row in 0..ncoll {
            a[(row, col)] = j[(row, col)];
        }
    }
    for i in 0..n {
        a[(ncoll + i, i)] = 1.0;
    }
    let lu = Lu::new(&a).map_err(|e| format!("the variational system is singular; the multipliers cannot be obtained here ({})", e.detail))?;
    let mut m = Matrix::zeros(n, n);
    let mut rhs = vec![0.0; dim];
    for cj in 0..n {
        rhs.iter_mut().for_each(|v| *v = 0.0);
        rhs[ncoll + cj] = 1.0;
        let sol = lu.solve(&rhs).map_err(|e| format!("the variational solve failed for column {cj}: {}", e.detail))?;
        for i in 0..n {
            m[(i, cj)] = sol[(nodes - 1) * n + i];
        }
    }
    let mult = eigenvalues(&m).map_err(|e| format!("the monodromy eigenvalues could not be computed: {}", e.detail))?;
    let trivial_error = mult.iter().map(|z| (*z - cx(1.0, 0.0)).modulus()).fold(f64::INFINITY, f64::min);
    Ok((mult, trivial_error))
}

/// The index of the multiplier nearest 1: the trivial one.
fn trivial_index(mult: &[Complex]) -> usize {
    (0..mult.len()).min_by(|&a, &b| (mult[a] - cx(1.0, 0.0)).modulus().total_cmp(&(mult[b] - cx(1.0, 0.0)).modulus())).unwrap_or(0)
}

/// `sign(Re p) |p|^(1/k)`: a product of k factors reduced to its signed
/// geometric mean, which neither overflows nor underflows and keeps the zeros
/// and sign changes, all a test function needs. A product of conjugate pairs
/// is real; any imaginary part is round-off.
fn signed_geometric_mean(p: Complex, k: usize) -> f64 {
    let magnitude = p.modulus();
    if k == 0 || magnitude == 0.0 {
        return 0.0;
    }
    let g = magnitude.powf(1.0 / k as f64);
    if p.re < 0.0 { -g } else { g }
}

/// The three multiplier test functions (PD, NS, BPC):
///
/// ```text
/// PD   prod (mu + 1)            a multiplier through -1
/// NS   prod_{i<j} (mu_i mu_j - 1)  a pair through the unit circle
/// BPC  prod (mu - 1)            a SECOND multiplier through +1
/// ```
///
/// over the multipliers with the trivial one removed ONCE first: left in,
/// BPC is identically zero and fires everywhere; removed twice, a genuine BPC
/// (two multipliers at 1) is hidden. LPC is not here: it is the tangent's
/// parameter component, which only the engine knows. Zeros where there are
/// too few multipliers for a test (NS needs two besides the trivial one).
pub fn multiplier_test_functions(mult: &[Complex]) -> (f64, f64, f64) {
    if mult.is_empty() {
        return (0.0, 0.0, 0.0);
    }
    let t = trivial_index(mult);
    let rest: Vec<Complex> = mult.iter().enumerate().filter(|(k, _)| *k != t).map(|(_, z)| *z).collect();
    if rest.is_empty() {
        return (0.0, 0.0, 0.0);
    }
    let one = cx(1.0, 0.0);
    let pd = signed_geometric_mean(rest.iter().fold(one, |p, z| p * (*z + one)), rest.len());
    let bpc = signed_geometric_mean(rest.iter().fold(one, |p, z| p * (*z - one)), rest.len());
    let mut ns = 0.0;
    if rest.len() >= 2 {
        let (mut p, mut k) = (one, 0);
        for i in 0..rest.len() {
            for j in i + 1..rest.len() {
                p *= rest[i] * rest[j] - one;
                k += 1;
            }
        }
        ns = signed_geometric_mean(p, k);
    }
    (pd, ns, bpc)
}

/// Test-function slots on a cycle branch.
const TF_LPC: usize = 0;
const TF_PD: usize = 1;
const TF_NS: usize = 2;
const TF_BPC: usize = 3;

/// The trivial multiplier's error above which the others are not trusted.
const TRIVIAL_MULTIPLIER_TOL: f64 = 1e-4;
/// How near -1 / +1 / the unit circle a multiplier must be to confirm.
const MULTIPLIER_CONFIRM_TOL: f64 = 1e-3;
