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

use crate::matrix::Matrix;
use crate::newton::NonlinearSystem;
use crate::problem::BifurcationProblem;
use crate::types::{SolveCode, SolveStatus};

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
