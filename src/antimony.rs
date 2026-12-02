//! Antimony models, through websim's model crate (feature `antimony`).
//!
//! The state is the **reduced** state, the independent species only (§3.2): a
//! network with conserved moieties has a structurally singular full Jacobian.
//! The residual is websim's `N_R v(L u + T)` and the Jacobian its `N_R ε L`,
//! with elasticities by finite differences — never symbolic derivatives, which
//! blow up on enzyme rate laws.
//!
//! The parameters are the model's own (rules excluded), in the order the model
//! declares them, followed by one per conservation law, named `_CSUM0`,
//! `_CSUM1`, … as libRoadRunner names them, so a conserved total can be the
//! continuation parameter. Their values are the totals of the initial state.

use websim_model::model::Model;
use websim_model::steady::find_steady_state;

use crate::matrix::Matrix;
use crate::problem::BifurcationProblem;

pub struct AntimonyProblem {
    model: Model,
    /// The model's variable values (`Model::parameter_values`), rule slots included.
    base: Vec<f64>,
    /// For each model parameter exposed here, its slot in `base`.
    slots: Vec<usize>,
    names: Vec<String>,
    totals: Vec<f64>,
    state_names: Vec<String>,
}

impl AntimonyProblem {
    pub fn parse(text: &str) -> Result<Self, String> {
        Ok(Self::new(Model::parse(text).map_err(|e| e.to_string())?))
    }

    pub fn new(model: Model) -> Self {
        let species = model.species.len();
        // symbols() lists the species, then the parameters (rules excluded).
        let mut names: Vec<String> = model.symbols().skip(species).map(|s| s.name.clone()).collect();
        let slots = names.iter().map(|n| model.parameter_index(n).expect("a listed parameter has a slot")).collect();
        let conservation = model.conservation();
        let totals = conservation.totals(&model.initial_state());
        names.extend((0..totals.len()).map(|k| format!("_CSUM{k}")));
        let all = model.species_names();
        let state_names = conservation.independent.iter().map(|&i| all[i].clone()).collect();
        Self { base: model.parameter_values(), slots, names, totals, state_names, model }
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    /// Every parameter's current value, conserved totals last.
    pub fn parameter_values(&self) -> Vec<f64> {
        self.slots.iter().map(|&s| self.base[s]).chain(self.totals.iter().copied()).collect()
    }

    /// The index of a parameter by name (case-sensitive: `k` and `K` differ).
    pub fn parameter_index(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|n| n == name)
    }

    pub fn is_conserved_total(&self, k: usize) -> bool {
        k >= self.slots.len()
    }

    /// The model's variable vector and the conserved totals for `lambda`.
    fn split<'a>(&self, lambda: &'a [f64]) -> (Vec<f64>, &'a [f64]) {
        let mut params = self.base.clone();
        for (&slot, v) in self.slots.iter().zip(lambda) {
            params[slot] = *v;
        }
        (params, &lambda[self.slots.len()..])
    }

    /// The model's declared initial condition, reduced to the independent
    /// species: where a trajectory seed integrates from (NOT the steady
    /// state - an integration started at an equilibrium stays there).
    pub fn initial_state(&self) -> Vec<f64> {
        self.model.conservation().reduce(&self.model.initial_state())
    }

    /// A steady state at `lambda` by websim's solver (Newton, then integration
    /// to an attractor and polishing), from the model's initial values with the
    /// totals `lambda` sets. Returns the independent species.
    pub fn find_steady_state(&self, lambda: &[f64]) -> Result<Vec<f64>, String> {
        let (params, totals) = self.split(lambda);
        let conservation = self.model.conservation();
        let x0 = conservation.full_state(&conservation.reduce(&self.model.initial_state()), totals);
        Ok(find_steady_state(&self.model, &x0, &params)?.reduced)
    }
}

impl BifurcationProblem for AntimonyProblem {
    fn state_dim(&self) -> usize {
        self.state_names.len()
    }

    fn parameter_count(&self) -> usize {
        self.names.len()
    }

    fn residual(&self, u: &[f64], lambda: &[f64], r: &mut [f64]) {
        let (params, totals) = self.split(lambda);
        r.copy_from_slice(&self.model.reduced_rates(0.0, u, totals, &params));
    }

    /// The reduced Jacobian by a FIVE-point stencil on the reduced rates.
    ///
    /// websim's `reduced_jacobian` (three-point elasticities, relative error
    /// about 1e-11) is accurate enough for equilibria but not for codim-2
    /// curves, whose defining functions (the bordered g and h) are built FROM
    /// the Jacobian: its noise becomes their noise, and Newton's residual
    /// tolerance of 1e-10 sits below it. On Lorenz-84's Hopf curve Newton then
    /// took 3 to 10 iterations a step where an exact Jacobian takes 1 or 2,
    /// and the step sequence (and so the points) departed from Delphi's. The
    /// five-point stencil (error ~ h^4, h ~ eps^(1/5)) restores both. Still
    /// finite differences: never symbolic, which blows up on enzyme rate laws.
    ///
    /// The step is relative to each species' typical size (its value, or a
    /// thousandth of the largest, or 1 for an all-zero state), and a
    /// non-negative species is not pushed below zero, where rate laws with
    /// roots or logarithms are undefined: a one-sided five-point formula
    /// instead (websim's elasticities make the same choices).
    fn jacobian(&self, u: &[f64], lambda: &[f64], j: &mut Matrix) {
        let (params, totals) = self.split(lambda);
        let n = u.len();
        let rates = |x: &[f64]| self.model.reduced_rates(0.0, x, totals, &params);
        let scale = u.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        *j = Matrix::zeros(n, n);
        let mut x = u.to_vec();
        for c in 0..n {
            let typical = u[c].abs().max(1e-3 * scale);
            let h = 1e-3 * if typical > 0.0 { typical } else { 1.0 };
            let mut at = |t: f64| {
                x[c] = u[c] + t * h;
                let r = rates(&x);
                x[c] = u[c];
                r
            };
            let column: Vec<f64> = if u[c] >= 0.0 && u[c] - 2.0 * h < 0.0 {
                let f: Vec<Vec<f64>> = (0..5).map(|k| at(k as f64)).collect();
                (0..n).map(|i| (-25.0 * f[0][i] + 48.0 * f[1][i] - 36.0 * f[2][i] + 16.0 * f[3][i] - 3.0 * f[4][i]) / (12.0 * h)).collect()
            } else {
                let (p2, p1, m1, m2) = (at(2.0), at(1.0), at(-1.0), at(-2.0));
                (0..n).map(|i| (-p2[i] + 8.0 * p1[i] - 8.0 * m1[i] + m2[i]) / (12.0 * h)).collect()
            };
            for (i, v) in column.into_iter().enumerate() {
                j[(i, c)] = v;
            }
        }
    }

    fn state_name(&self, i: usize) -> String {
        self.state_names[i].clone()
    }

    fn parameter_name(&self, k: usize) -> String {
        self.names[k].clone()
    }
}
