//! Automatic bifurcation diagrams (specification section 8, Stage 6; M8).
//! Delphi: `Bifurcata.Diagram`.
//!
//! Continue a branch; at every simple branch point on it, switch and continue
//! the emanating branch both ways; repeat to a bounded depth. The result is a
//! TREE of branches, each child recording its parent (`parent_id`) and the
//! bifurcation it came from (`origin_bifurcation_id`), ids unique across the
//! whole diagram.
//!
//! **Duplicate detection is the whole difficulty.** A branch point found
//! walking curve A is found again walking curve B, because they cross there
//! (PP2's at p1 = 0.6 is located at 0.600000002, 0.6000001 and 0.5999978 from
//! three directions). Without detection the same pair of branches is grown
//! over and over until a budget stops it (Delphi measured 14 branches and
//! 1702 points, never closing, against 6 branches and 306 points, closed).
//! A branch point within a relative, componentwise tolerance (default 1e-4,
//! deliberately loose: the question is "have I been here") of one already
//! switched at is skipped.
//!
//! **Interruptible**: [`Diagram::step`] advances ONE continuation step of the
//! branch being traced (or starts the next), so a front end can draw the
//! diagram as it grows ([`Diagram::current_branch`]) and stop between any two
//! steps. The work waits in an explicit queue, BREADTH first: with budgets
//! that can stop a run at any moment, every branch at depth 1 is traced
//! before any at depth 2, instead of the whole budget going down one arm.
//!
//! **Budgets are counts** (depth, branches, points). The branch budget is
//! checked between branches: a branch once started runs to its own end
//! (`max_points` bounds it). The point budget is exact: the diagram never
//! holds more points than it allows, so the branch that reaches it is cut
//! there and kept (Delphi counted finished branches only, so the branch being
//! traced could overshoot by up to `max_points`). Time is the caller's, who
//! steps the diagram and can stop when it likes, or call
//! [`Diagram::interrupt`] to keep the branch being traced: the library reads
//! no clock (wasm has none it can use).

use std::collections::VecDeque;
use std::rc::Rc;

use crate::branch_switch::BranchSwitcher;
use crate::continuation::{ContinuationEngine, ContinuationOptions, Declined, DefiningSystem};
use crate::equilibrium::EquilibriumCurve;
use crate::problem::BifurcationProblem;
use crate::types::{BifurcationKind, Branch, SolveStatus, StepResult};

/// The diagram's own limits; the continuation's are in `ContinuationOptions`
/// (`max_points` bounds each branch). A count budget of `None` is no limit;
/// `Some(0)` is none at all.
#[derive(Clone, Debug, PartialEq)]
pub struct DiagramOptions {
    /// Levels below the root branches (0: the roots only).
    pub max_depth: usize,
    pub max_branches: Option<usize>,
    /// Points over the whole diagram.
    pub max_total_points: Option<usize>,
    /// Two points are the same place if every component agrees to this,
    /// relatively (scaled by the larger magnitude, at least 1).
    pub duplicate_tolerance: f64,
    /// The step off a branch point along the other branch; 0 uses the
    /// continuation's `initial_step`.
    pub switch_step: f64,
}

impl Default for DiagramOptions {
    /// Delphi's defaults.
    fn default() -> Self {
        Self { max_depth: 3, max_branches: Some(32), max_total_points: Some(20000), duplicate_tolerance: 1e-4, switch_step: 0.0 }
    }
}

/// Where a diagram stands.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiagramStatus {
    /// More to do: call [`Diagram::step`] again.
    Running,
    /// The queue emptied: nothing further emanates from the diagram.
    Complete,
    /// Stopped only by `max_depth` (there was more to follow below it).
    DepthReached,
    BranchBudget,
    PointBudget,
    /// The caller stopped it ([`Diagram::interrupt`]), for a time limit, say.
    Interrupted,
    /// The root branch would not start in either direction.
    Failed,
}

impl DiagramStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            DiagramStatus::Running => "running",
            DiagramStatus::Complete => "complete",
            DiagramStatus::DepthReached => "depthReached",
            DiagramStatus::BranchBudget => "branchBudget",
            DiagramStatus::PointBudget => "pointBudget",
            DiagramStatus::Interrupted => "interrupted",
            DiagramStatus::Failed => "failed",
        }
    }

    /// A budget, the depth limit or the caller stopped it: the diagram is
    /// partial (the harness's exit 1, a bound, not an error).
    pub fn is_partial(self) -> bool {
        matches!(self, DiagramStatus::DepthReached | DiagramStatus::BranchBudget | DiagramStatus::PointBudget | DiagramStatus::Interrupted)
    }
}

/// One piece of pending work: where to start, which way, and where from.
struct Task<'a> {
    x0: Vec<f64>,
    direction: i32,
    parent: Option<usize>,
    origin: Option<usize>,
    depth: usize,
    system: Rc<dyn DefiningSystem + 'a>,
}

/// The branch being traced.
struct Current<'a> {
    engine: ContinuationEngine<Rc<dyn DefiningSystem + 'a>>,
    depth: usize,
}

/// An automatic bifurcation diagram of a problem in one parameter. Step it
/// ([`step`](Self::step)) or run it ([`run`](Self::run)); the branches are
/// owned plain data ([`branches`](Self::branches)).
pub struct Diagram<'a> {
    problem: &'a dyn BifurcationProblem,
    curve: Rc<EquilibriumCurve<&'a dyn BifurcationProblem>>,
    options: ContinuationOptions,
    dopts: DiagramOptions,
    queue: VecDeque<Task<'a>>,
    current: Option<Current<'a>>,
    branches: Vec<Branch>,
    /// Branch points already switched at, as raw unknown vectors.
    visited: Vec<Vec<f64>>,
    declined: Rc<std::cell::RefCell<Vec<Declined>>>,
    switch_failures: Vec<String>,
    next_bifurcation_id: usize,
    total_points: usize,
    deepest: usize,
    depth_cut: bool,
    duplicates_skipped: usize,
    status: DiagramStatus,
    detail: String,
}

impl<'a> Diagram<'a> {
    /// A diagram of `problem` in parameter `active`, the others at `lambda0`,
    /// started at the equilibrium `u0` in both directions (the two roots).
    pub fn new(
        problem: &'a dyn BifurcationProblem,
        lambda0: &[f64],
        active: usize,
        u0: &[f64],
        options: ContinuationOptions,
        dopts: DiagramOptions,
    ) -> Result<Self, SolveStatus> {
        let curve = Rc::new(EquilibriumCurve::new(problem, lambda0, active, &options)?);
        let x0 = curve.pack(u0, lambda0[active]);
        let system: Rc<dyn DefiningSystem + 'a> = curve.clone();
        let mut queue = VecDeque::new();
        // Both directions from the start: a branch with folds has features on
        // both sides of wherever the run begins.
        for direction in [1, -1] {
            queue.push_back(Task { x0: x0.clone(), direction, parent: None, origin: None, depth: 0, system: system.clone() });
        }
        Ok(Self {
            problem,
            curve,
            options,
            dopts,
            queue,
            current: None,
            branches: Vec::new(),
            visited: Vec::new(),
            declined: Rc::new(std::cell::RefCell::new(Vec::new())),
            switch_failures: Vec::new(),
            next_bifurcation_id: 0,
            total_points: 0,
            deepest: 0,
            depth_cut: false,
            duplicates_skipped: 0,
            status: DiagramStatus::Running,
            detail: String::new(),
        })
    }

    /// ONE continuation step of the branch being traced, or the start of the
    /// next one. `Running` while there is more to do.
    pub fn step(&mut self) -> DiagramStatus {
        if self.status != DiagramStatus::Running {
            return self.status;
        }
        if self.current.is_none() {
            self.start_next_task();
            return self.status;
        }
        // Checked before stepping, so the branch that reaches the budget (its
        // first point included) stops exactly there.
        if let Some(max) = self.dopts.max_total_points
            && self.total_points + self.current_points() >= max
        {
            self.finish_current_branch();
            self.status = DiagramStatus::PointBudget;
            self.detail = format!("the point budget of {max} was reached (the last branch was cut short there)");
            return self.status;
        }
        let current = self.current.as_mut().unwrap();
        if current.engine.step() != StepResult::Ok {
            self.finish_current_branch();
        }
        self.status
    }

    /// Stop now, keeping the branch being traced as far as it got (a time
    /// limit is the caller's: step, look at the clock, interrupt). Nothing
    /// more is started; the status is `Interrupted` unless the diagram had
    /// already stopped.
    pub fn interrupt(&mut self) {
        if self.status != DiagramStatus::Running {
            return;
        }
        self.finish_current_branch();
        self.status = DiagramStatus::Interrupted;
        self.detail = "the caller stopped it".to_owned();
    }

    /// Points on the branch being traced.
    fn current_points(&self) -> usize {
        self.current.as_ref().map_or(0, |c| c.engine.branch().points.len())
    }

    /// Step to the end.
    pub fn run(&mut self) -> DiagramStatus {
        while self.step() == DiagramStatus::Running {}
        self.status
    }

    /// The finished branches in the order they were traced (roots first,
    /// then depth 1, and so on).
    pub fn branches(&self) -> &[Branch] {
        &self.branches
    }

    /// The branch being traced now, if any: a front end drawing the diagram
    /// as it grows plots its newest point after each step.
    pub fn current_branch(&self) -> Option<&Branch> {
        self.current.as_ref().map(|c| c.engine.branch())
    }

    pub fn status(&self) -> DiagramStatus {
        self.status
    }

    /// Why it stopped, in words.
    pub fn detail(&self) -> &str {
        &self.detail
    }

    /// Points on the finished branches.
    pub fn total_points(&self) -> usize {
        self.total_points
    }

    /// Branches waiting to be traced (two per branch point switched at,
    /// one per direction).
    pub fn queued(&self) -> usize {
        self.queue.len()
    }

    pub fn deepest_reached(&self) -> usize {
        self.deepest
    }

    pub fn duplicates_skipped(&self) -> usize {
        self.duplicates_skipped
    }

    pub fn switch_failures(&self) -> &[String] {
        &self.switch_failures
    }

    /// Located zeros the systems declined, with their reasons.
    pub fn declined(&self) -> Vec<Declined> {
        self.declined.borrow().clone()
    }

    /// The finished branches, owned (the diagram is consumed).
    pub fn into_branches(self) -> Vec<Branch> {
        self.branches
    }

    /// A budget stops the diagram before another branch is started.
    fn budget_exceeded(&mut self) -> bool {
        if let Some(max) = self.dopts.max_branches
            && self.branches.len() >= max
        {
            self.status = DiagramStatus::BranchBudget;
            self.detail = format!("the branch budget of {max} was reached");
            return true;
        }
        if let Some(max) = self.dopts.max_total_points
            && self.total_points >= max
        {
            self.status = DiagramStatus::PointBudget;
            self.detail = format!("the point budget of {max} was reached");
            return true;
        }
        false
    }

    /// Pops tasks until one starts (a direction that will not start is
    /// normal: at a fold, or where the other branch exists on one side only),
    /// or sets the final status.
    fn start_next_task(&mut self) {
        while !self.queue.is_empty() {
            if self.budget_exceeded() {
                return;
            }
            let task = self.queue.pop_front().unwrap();
            // Ids in the order traced (no branch is current while a task starts).
            let mut branch = Branch::new(self.branches.len());
            branch.parent_id = task.parent;
            branch.origin_bifurcation_id = task.origin;
            let mut engine = ContinuationEngine::with_branch(task.system.clone(), self.options.clone(), branch);
            engine.set_next_bifurcation_id(self.next_bifurcation_id);
            let sink = Rc::clone(&self.declined);
            engine.on_declined(move |d| sink.borrow_mut().push(d.clone()));
            if engine.initialise(&task.x0, task.direction).is_err() {
                continue;
            }
            self.deepest = self.deepest.max(task.depth);
            self.current = Some(Current { engine, depth: task.depth });
            return;
        }
        if self.branches.is_empty() {
            self.status = DiagramStatus::Failed;
            self.detail = "the starting point could not be continued in either direction".to_owned();
        } else if self.depth_cut {
            self.status = DiagramStatus::DepthReached;
            self.detail = format!("every branch was followed to the depth limit of {}", self.dopts.max_depth);
        } else {
            self.status = DiagramStatus::Complete;
            self.detail = "the diagram is closed: nothing further emanates from it".to_owned();
        }
    }

    /// The branch is done: file it, and queue what emanates from it.
    fn finish_current_branch(&mut self) {
        let Some(current) = self.current.take() else { return };
        self.next_bifurcation_id = current.engine.next_bifurcation_id();
        let mut branch = current.engine.into_branch();
        let p = self.problem;
        branch.state_names = (0..p.state_dim()).map(|i| p.state_name(i)).collect();
        branch.parameter_names = (0..p.parameter_count()).map(|k| p.parameter_name(k)).collect();
        self.total_points += branch.points.len();
        self.harvest(&branch, current.depth);
        self.branches.push(branch);
    }

    /// Switch at every branch point on `branch` not already explored, and
    /// queue the other branch both ways, one level deeper.
    fn harvest(&mut self, branch: &Branch, depth: usize) {
        let points: Vec<_> = branch.bifurcations.iter().filter(|b| b.kind == BifurcationKind::BranchPoint).collect();
        if depth >= self.dopts.max_depth {
            // Noted only where there was something NEW to follow: a branch
            // point already explored (the transcritical's children find the
            // origin again) leaves the diagram closed, not cut short. Delphi
            // counted any branch point here.
            if points.iter().any(|i| !i.point.raw_x.is_empty() && !self.already_visited(&i.point.raw_x)) {
                self.depth_cut = true;
            }
            return;
        }
        let step = if self.dopts.switch_step > 0.0 { self.dopts.switch_step } else { self.options.initial_step };
        let system: Rc<dyn DefiningSystem + 'a> = self.curve.clone();
        for info in points {
            // The switch works from the raw point and the tangent the branch
            // arrived on; the engine records both on located bifurcations.
            if info.point.raw_x.is_empty() || info.point.tangent.is_empty() {
                continue;
            }
            if self.already_visited(&info.point.raw_x) {
                self.duplicates_skipped += 1;
                continue;
            }
            self.visited.push(info.point.raw_x.clone());
            let start = match BranchSwitcher::new(&*self.curve, &self.options).switch_from(&info.point.raw_x, &info.point.tangent, step) {
                Ok(x) => x,
                Err(e) => {
                    self.switch_failures.push(format!("the branch point on branch {} at {:.10}: {e}", branch.id, info.point.lambda[self.curve.active_parameter()]));
                    continue;
                }
            };
            for direction in [1, -1] {
                self.queue.push_back(Task { x0: start.clone(), direction, parent: Some(branch.id), origin: Some(info.id), depth: depth + 1, system: system.clone() });
            }
        }
    }

    /// Componentwise and RELATIVE: the state and the parameter are in
    /// different units.
    fn already_visited(&self, x: &[f64]) -> bool {
        let tol = self.dopts.duplicate_tolerance;
        self.visited.iter().any(|v| v.len() == x.len() && v.iter().zip(x).all(|(a, b)| (a - b).abs() <= tol * a.abs().max(b.abs()).max(1.0)))
    }
}
