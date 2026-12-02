//! Runs checked against the Delphi version's baselines, read in place from the
//! Delphi project (nothing there is changed). Skipped when that project is not
//! on this machine; set `BIFURCATA_DELPHI_DIR` to point elsewhere.
//!
//! Compared: branch and bifurcation counts, kinds, and locations to six
//! significant figures (plan §8's exit criterion), the termination reasons,
//! and the curves themselves (point counts, and every 5th point and the last
//! to 1e-6).
//! Not compared: confidence, classification and normal-form coefficients,
//! which are milestone M3.

use std::path::PathBuf;

use bifurcata::continuation::ContinuationOptions;
use bifurcata::models::{builtin_start_point, create_builtin};
use bifurcata::run::EquilibriumRun;
use bifurcata::serialise::*;

fn baselines_dir() -> Option<PathBuf> {
    let dir = std::env::var("BIFURCATA_DELPHI_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from(r"D:\Documents\Embarcadero\Studio\Projects\Bifurcation_Delphi"))
        .join("baselines");
    if dir.is_dir() {
        Some(dir)
    } else {
        eprintln!("skipped: the Delphi baselines are not at {}", dir.display());
        None
    }
}

/// Run a built-in model as the baseline's `run` section describes, and return
/// our run reloaded from its JSON (so both sides carry active parameters only).
fn rerun_builtin(baseline: &LoadedRun, baseline_text: &str) -> LoadedRun {
    let name = &baseline.meta.model_name;
    let (problem, lambda0) = create_builtin(name).unwrap_or_else(|| panic!("{name} is not a built-in model"));
    let param = &baseline.meta.active_parameter_names[0];
    let active = (0..problem.parameter_count()).find(|&k| &problem.parameter_name(k) == param).unwrap();
    let mut options = ContinuationOptions::default();
    let unknown = apply_options_json(baseline_text, &mut options).unwrap();
    assert!(unknown.is_empty(), "{name}: unrecognised options {unknown:?}");
    let u0 = builtin_start_point(name, &lambda0).unwrap();
    let run = EquilibriumRun {
        problem: problem.as_ref(),
        model_name: name.clone(),
        model_source: format!("builtin:{name}"),
        lambda0,
        active,
        u0,
        direction: baseline.meta.direction,
        options: options.clone(),
    }
    .run()
    .unwrap_or_else(|e| panic!("{name}: {e}"));
    load_run(&run_to_json_string(&run.branches, &run.meta, &options, &SerialiseOptions::default())).unwrap()
}

fn summary(run: &LoadedRun) -> String {
    run.branches
        .iter()
        .map(|b| {
            let bifs: Vec<String> = b.bifurcations.iter().map(|i| format!("{} {:.9}", i.kind.abbreviation(), i.point.lambda[0])).collect();
            format!("branch {}: {} points, {}, [{}]", b.id, b.points.len(), b.termination.as_str(), bifs.join(", "))
        })
        .collect::<Vec<_>>()
        .join("\n    ")
}

#[test]
fn builtin_models_match_the_delphi_baselines() {
    let Some(dir) = baselines_dir() else { return };
    let locations = CompareOptions { compare_points: false, ..Default::default() };
    let mut failures = Vec::new();
    for name in ["brusselator", "selkov", "saddlenode", "transcritical"] {
        let text = std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap();
        let baseline = load_run(&text).unwrap();
        let ours = rerun_builtin(&baseline, &text);
        if let Err(why) = compare_runs(&ours, &baseline, &locations) {
            failures.push(format!("{name}: {why}\n    ours:     {}\n    baseline: {}", summary(&ours), summary(&baseline)));
        }
    }
    assert!(failures.is_empty(), "mismatches against the Delphi baselines:\n{}", failures.join("\n"));
}

/// The curve as well: every 5th point and the last, to the same tolerance.
/// Finite-difference details could in principle change the step sequence; on
/// these closed-form models they should not.
#[test]
fn builtin_model_points_match_the_delphi_baselines() {
    let Some(dir) = baselines_dir() else { return };
    let with_points = CompareOptions::default();
    let mut failures = Vec::new();
    for name in ["brusselator", "selkov", "saddlenode", "transcritical"] {
        let text = std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap();
        let baseline = load_run(&text).unwrap();
        let ours = rerun_builtin(&baseline, &text);
        if let Err(why) = compare_runs(&ours, &baseline, &with_points) {
            failures.push(format!("{name}: {why}"));
        }
    }
    assert!(failures.is_empty(), "point mismatches against the Delphi baselines:\n{}", failures.join("\n"));
}

/// The Antimony baselines (`ant_*.json`, and `csum_edelstein.json`, whose
/// parameter is a conserved total): each run's model, parameter and options
/// from the baseline's own `run` section; the start from the steady-state
/// solver, or from the explicit `--start` the Delphi `regen.bat` used.
///
/// `ant_pp2_switch` is run with branch switching and compared on its first
/// three branches only. Its fourth — the fish-only branch continued down
/// through its crossing with the trivial branch at p1 = 0.6 — jumped onto the
/// trivial branch in the Delphi run (fish ≈ 0 while p1 falls to the neutral
/// saddle at 0.4), where ours stays on the fish-only curve; `tests/pp2.rs`
/// checks ours against that curve's closed form.
#[cfg(feature = "antimony")]
#[test]
fn antimony_models_match_the_delphi_baselines() {
    use bifurcata::antimony::AntimonyProblem;

    let Some(dir) = baselines_dir() else { return };
    let models = dir.parent().unwrap().join("GUIApp").join("Win64").join("Debug").join("models");
    let mut files: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|f| f.starts_with("ant_") || f == "csum_edelstein.json")
        .collect();
    files.sort();
    assert!(files.len() >= 21, "expected the Antimony baselines, found {}", files.len());

    let locations = CompareOptions::default();
    let mut report = Vec::new();
    let mut failures = 0;
    for file in &files {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        let baseline = load_run(&text).unwrap();
        let name = baseline.meta.model_name.clone();
        let problem = AntimonyProblem::parse(&std::fs::read_to_string(models.join(format!("{name}.ant"))).unwrap()).unwrap();
        let param = &baseline.meta.active_parameter_names[0];
        let active = problem.parameter_index(param).unwrap_or_else(|| panic!("{file}: no parameter {param}"));
        let lambda0 = problem.parameter_values();
        let start: Option<Vec<f64>> = match file.as_str() {
            "ant_pp2_trivial.json" | "ant_pp2_switch.json" => Some(vec![0.0, 0.0]),
            "ant_pp2_coexist.json" => Some(vec![0.33333333333333, 2.0]),
            _ => None,
        };
        let u0 = match start {
            Some(u) => u,
            None => match problem.find_steady_state(&lambda0) {
                Ok(u) => u,
                Err(e) => {
                    failures += 1;
                    report.push(format!("{file}: no steady state: {e}"));
                    continue;
                }
            },
        };
        let mut options = ContinuationOptions::default();
        apply_options_json(&text, &mut options).unwrap();
        let switching = file == "ant_pp2_switch.json";
        let request = EquilibriumRun {
            problem: &problem,
            model_name: name.clone(),
            model_source: format!("{name}.ant"),
            lambda0,
            active,
            u0,
            direction: baseline.meta.direction,
            options: options.clone(),
        };
        let run = if switching { request.run_switching() } else { request.run() };
        let mut baseline = baseline;
        let ours = match run {
            Ok(mut r) => {
                if switching {
                    // See the note above: Delphi's fourth branch jumped branches.
                    r.branches.truncate(3);
                    baseline.branches.truncate(3);
                }
                load_run(&run_to_json_string(&r.branches, &r.meta, &options, &SerialiseOptions::default())).unwrap()
            }
            Err(e) => {
                failures += 1;
                report.push(format!("{file}: {e}"));
                continue;
            }
        };
        match compare_runs(&ours, &baseline, &locations) {
            Ok(()) => report.push(format!("{file}: ok ({} bifurcations)", baseline.total_bifurcations())),
            Err(why) => {
                failures += 1;
                report.push(format!("{file}: {why}\n    ours:     {}\n    baseline: {}", summary(&ours), summary(&baseline)));
            }
        }
    }
    eprintln!("{}", report.join("\n"));
    assert_eq!(failures, 0, "Antimony baselines that do not match:\n{}", report.join("\n"));
}

/// The codimension-2 baselines (`bifurcata curve`, Delphi `regen.bat`'s
/// `:curve` calls): a fold curve of `bistable` in (kdeg, v0), and Lorenz-84's
/// Hopf curve in (F, G), alone and with `--switch` (the fold curves through
/// each zero-Hopf as children). Compared like the equilibrium baselines:
/// kinds, counts and locations to 6 s.f., every 5th point and the last to
/// 1e-6. They match point for point only because the Antimony adapter's
/// Jacobian is a five-point stencil (see `antimony.rs`).
///
/// And one independent target: `bistable`'s cusp in closed form. With
/// f(X) = v1 X^2 / (Kh^2 + X^2) (v1 = 1, Kh = 0.5) a cusp needs f'' = 0 as
/// well as the fold conditions, which gives X = Kh/sqrt(3), kdeg =
/// 9/(8 sqrt(3) Kh) = 3 sqrt(3)/4 and v0 = 1/8 exactly.
#[cfg(feature = "antimony")]
#[test]
fn codim2_models_match_the_delphi_baselines() {
    use bifurcata::antimony::AntimonyProblem;
    use bifurcata::run::{CurveKind, CurveRun};
    use bifurcata::types::BifurcationKind;

    let Some(dir) = baselines_dir() else { return };
    let models = dir.parent().unwrap().join("GUIApp").join("Win64").join("Debug").join("models");
    let mut failures = Vec::new();
    for (file, kind, switch) in [
        ("bistable_fold.json", CurveKind::Fold, false),
        ("lorenz84_hopf.json", CurveKind::Hopf, false),
        ("lorenz84_hopf_switch.json", CurveKind::Hopf, true),
    ] {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        let baseline = load_run(&text).unwrap();
        let name = baseline.meta.model_name.clone();
        let problem = AntimonyProblem::parse(&std::fs::read_to_string(models.join(format!("{name}.ant"))).unwrap()).unwrap();
        let [p, q] = [0, 1].map(|k| {
            let param = &baseline.meta.active_parameter_names[k];
            problem.parameter_index(param).unwrap_or_else(|| panic!("{file}: no parameter {param}"))
        });
        let lambda0 = problem.parameter_values();
        let u0 = problem.find_steady_state(&lambda0).unwrap_or_else(|e| panic!("{file}: no steady state: {e}"));
        let mut options = ContinuationOptions::default();
        apply_options_json(&text, &mut options).unwrap();
        let run = CurveRun {
            problem: &problem,
            model_name: name.clone(),
            model_source: format!("{name}.ant"),
            lambda0,
            active: p,
            second: q,
            u0,
            direction: baseline.meta.direction,
            kind,
            switch,
            options: options.clone(),
        }
        .run()
        .unwrap_or_else(|e| panic!("{file}: {e}"));
        if file == "bistable_fold.json" {
            let cusp = run.branches.iter().flat_map(|b| &b.bifurcations).find(|b| b.kind == BifurcationKind::Cusp).expect("bistable: a cusp");
            let (kdeg, v0) = (cusp.point.lambda[p], cusp.point.lambda[q]);
            assert!((kdeg - 0.75 * 3f64.sqrt()).abs() < 1e-8, "bistable: the cusp at kdeg = 3 sqrt(3)/4 (got {kdeg:.12})");
            assert!((v0 - 0.125).abs() < 1e-8, "bistable: the cusp at v0 = 1/8 (got {v0:.12})");
        }
        let ours = load_run(&run_to_json_string(&run.branches, &run.meta, &options, &SerialiseOptions::default())).unwrap();
        if let Err(why) = compare_runs(&ours, &baseline, &CompareOptions::default()) {
            failures.push(format!("{file}: {why}\n    ours:     {}\n    baseline: {}", summary(&ours), summary(&baseline)));
        }
    }
    assert!(failures.is_empty(), "codim-2 mismatches against the Delphi baselines:\n{}", failures.join("\n"));
}

/// The cycle baselines (`bifurcata cycles`, Delphi `regen.bat`'s `:cycles`,
/// `:cyclesn`, `:cycstart` and `:cycseed` calls): a branch of periodic
/// orbits grown from the first Hopf point on the equilibrium branch, or for
/// Rossler (no Hopf point on its branch) from a trajectory, both ways.
/// `--max-points` bounds the cycle branch only; the Hopf search runs with
/// the model's own block or the default limit, as Delphi's harness does.
#[cfg(feature = "antimony")]
#[test]
fn cycle_models_match_the_delphi_baselines() {
    use bifurcata::antimony::AntimonyProblem;
    use bifurcata::run::{CycleRun, CycleSeed};
    use bifurcata::runspec::RunSpec;

    let Some(dir) = baselines_dir() else { return };
    let models = dir.parent().unwrap().join("GUIApp").join("Win64").join("Debug").join("models");
    let mut report = Vec::new();
    let mut failures = 0;
    for (file, start, trajectory) in [
        ("cyc_selkov.json", None, false),
        ("cyc_tyson.json", None, false),
        ("cyc_lorenz84.json", None, false),
        ("cyc_goodwin.json", None, false),
        ("cyc_MatCont_Manual_815_Chemical_Oscil.json", None, false),
        ("cyc_morris_lecar.json", None, false),
        ("cyc_pp2.json", Some(vec![0.33333333333333, 2.0]), false),
        ("cyc_rossler_traj.json", None, true),
    ] {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        let baseline = load_run(&text).unwrap();
        let name = baseline.meta.model_name.clone();
        let source = std::fs::read_to_string(models.join(format!("{name}.ant"))).unwrap();
        let problem = AntimonyProblem::parse(&source).unwrap();
        let param = &baseline.meta.active_parameter_names[0];
        let active = problem.parameter_index(param).unwrap_or_else(|| panic!("{file}: no parameter {param}"));
        let lambda0 = problem.parameter_values();
        let u0 = match (&start, trajectory) {
            (Some(u), _) => u.clone(),
            (None, true) => problem.initial_state(),
            (None, false) => problem.find_steady_state(&lambda0).unwrap_or_else(|e| panic!("{file}: no steady state: {e}")),
        };
        let mut options = ContinuationOptions::default();
        apply_options_json(&text, &mut options).unwrap();
        let cycle_max_points = options.max_points;
        options.max_points = RunSpec::parse(&source).max_steps.unwrap_or(ContinuationOptions::default().max_points);
        let run = CycleRun {
            problem: &problem,
            model_name: name.clone(),
            model_source: format!("{name}.ant"),
            lambda0,
            active,
            u0,
            direction: baseline.meta.direction,
            seed: if trajectory { CycleSeed::trajectory() } else { CycleSeed::Hopf },
            intervals: 20,
            coll_points: 4,
            options,
            cycle_max_points: Some(cycle_max_points),
        };
        let mut opts_out = run.options.clone();
        opts_out.max_points = cycle_max_points;
        let ours = match run.run() {
            Ok(r) => load_run(&run_to_json_string(&r.branches, &r.meta, &opts_out, &SerialiseOptions::default())).unwrap(),
            Err(e) => {
                failures += 1;
                report.push(format!("{file}: {e}"));
                continue;
            }
        };
        // The branch starts AT the Hopf point (AUTO's start, see CycleRun), so
        // its points cannot coincide with Delphi's: the bifurcations are
        // compared by location, and the branch itself by each Delphi point's
        // distance from ours as a curve in (parameter, period).
        let locations = CompareOptions { compare_points: false, ..CompareOptions::default() };
        let (worst, checked) = period_along(&ours, &baseline);
        // Two coefficients are properties of the MESH, not of the orbit, and
        // the mesh histories differ (Delphi starts from a corrected circle,
        // ours at the Hopf point): the trivial multiplier's error (an
        // accuracy diagnostic; Morris-Lecar's fold: 0.061 here, 0.041 in
        // Delphi at 20 intervals) is dropped, and the amplitude (peak to peak
        // over the nodes, so it depends on where they fall on Morris-Lecar's
        // spike: 0.19% apart) is compared to 1% here instead of 1e-3 there.
        let (mut ours, mut baseline) = (ours, baseline);
        let mut amplitudes = Vec::new();
        for run in [&mut ours, &mut baseline] {
            let mut a = Vec::new();
            for b in run.branches.iter_mut() {
                for info in b.bifurcations.iter_mut() {
                    info.normal_form.remove("trivialMultiplierError");
                    a.push(info.normal_form.remove("amplitude"));
                }
            }
            amplitudes.push(a);
        }
        let amplitude_gap = amplitudes[0]
            .iter()
            .zip(&amplitudes[1])
            .map(|(o, b)| match (o, b) {
                (Some(o), Some(b)) => (o - b).abs() / b.abs().max(1e-12),
                (None, None) => 0.0,
                _ => f64::INFINITY,
            })
            .fold(0.0, f64::max);
        if amplitude_gap > 1e-2 {
            failures += 1;
            report.push(format!("{file}: a bifurcation's amplitude differs by {amplitude_gap:.3e} relative"));
            continue;
        }
        // Delphi did not classify bifurcations on a cycle branch; ours does
        // where a normal-form coefficient exists (M7 step 5: a period
        // doubling by the sign of c). Where the baseline says "unknown" ours
        // is left out of the comparison, and checked here instead: Rossler's
        // period-doubling cascade runs through stable doubled orbits, so its
        // first period doubling is supercritical (Delphi's own expectation).
        let mut classified = Vec::new();
        for (bo, bb) in ours.branches.iter_mut().zip(&baseline.branches) {
            for (io, ib) in bo.bifurcations.iter_mut().zip(&bb.bifurcations) {
                if ib.classification == bifurcata::types::Classification::Unknown {
                    classified.push((io.kind, io.classification));
                    io.classification = bifurcata::types::Classification::Unknown;
                }
            }
        }
        if file.contains("rossler")
            && !classified.contains(&(bifurcata::types::BifurcationKind::PeriodDoubling, bifurcata::types::Classification::Supercritical))
        {
            failures += 1;
            report.push(format!("{file}: Rossler's period doubling should be supercritical: {classified:?}"));
            continue;
        }
        match compare_runs(&ours, &baseline, &locations) {
            Ok(()) if checked > 0 && worst < PERIOD_TOL => {
                report.push(format!("{file}: ok ({} bifurcations; the period at {checked} points to {worst:.2e})", baseline.total_bifurcations()))
            }
            Ok(()) => {
                failures += 1;
                report.push(format!("{file}: the period along the branch differs by {worst:.3e} relative ({checked} points compared)"));
            }
            Err(why) => {
                failures += 1;
                report.push(format!("{file}: {why}\n    ours:     {}\n    baseline: {}", summary(&ours), summary(&baseline)));
            }
        }
    }
    eprintln!("{}", report.join("\n"));
    assert_eq!(failures, 0, "cycle baselines that do not match:\n{}", report.join("\n"));
}

/// Tolerance on a baseline point's distance from our branch, as a fraction
/// of the branch's extent (see `period_along`).
#[cfg(feature = "antimony")]
const PERIOD_TOL: f64 = 1e-4;

/// The largest distance of a baseline point (all but the first) from our branch as a
/// curve in the (parameter, period) plane, each coordinate divided by the
/// baseline branch's extent in it; points beyond our branch's ends are
/// skipped. A distance to the curve, not a difference at a parameter value:
/// near a Hopf point a branch can be almost vertical in the parameter (the
/// catalytic oscillator's period goes from 124 to 138 while q2 moves 8e-4),
/// where interpolating by the parameter is ill-conditioned. Returns (worst,
/// number compared).
#[cfg(feature = "antimony")]
fn period_along(ours: &LoadedRun, baseline: &LoadedRun) -> (f64, usize) {
    let (mut worst, mut checked) = (0.0f64, 0usize);
    for (bo, bb) in ours.branches.iter().zip(&baseline.branches) {
        let span = |f: &dyn Fn(&bifurcata::types::CurvePoint) -> f64| {
            let (lo, hi) = bb.points.iter().map(f).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)));
            if hi > lo { hi - lo } else { 1.0 }
        };
        let (sl, sp) = (span(&|p| p.lambda[0]), span(&|p| p.period));
        let xy = |p: &bifurcata::types::CurvePoint| (p.lambda[0] / sl, p.period / sp);
        // Delphi's first point is its starting circle (corrected at a fixed
        // amplitude), off the branch: Goodwin's period there is 8.6509, the
        // Hopf's and its own next point's 8.6481. Ours starts AT the Hopf.
        for pb in bb.points.iter().skip(1) {
            let (bx, by) = xy(pb);
            // Distance to each segment of our branch; only a projection that
            // falls inside a segment counts, so points past our ends are skipped.
            let best = bo
                .points
                .windows(2)
                .filter_map(|w| {
                    let ((ax, ay), (cx, cy)) = (xy(&w[0]), xy(&w[1]));
                    let (dx, dy) = (cx - ax, cy - ay);
                    let len2 = dx * dx + dy * dy;
                    if len2 == 0.0 {
                        return None;
                    }
                    let f = ((bx - ax) * dx + (by - ay) * dy) / len2;
                    (0.0..=1.0).contains(&f).then(|| ((ax + f * dx - bx).powi(2) + (ay + f * dy - by).powi(2)).sqrt())
                })
                .fold(f64::INFINITY, f64::min);
            if best.is_finite() {
                worst = worst.max(best);
                checked += 1;
            }
        }
    }
    (worst, checked)
}
