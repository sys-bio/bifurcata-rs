//! An Antimony model, read from a file: conservation laws found
//! automatically, the analysis on the reduced system, and a conserved total
//! continued like any other parameter.
//!
//! `models/edelstein.ant`, Edelstein's bistable system: autocatalysis of X
//! with an enzyme E that sequesters it as C. E + C is conserved, so of the
//! three species only two are independent; the full Jacobian would be
//! singular everywhere. The adapter reduces the system itself and exposes
//! the conserved total as a parameter, `_CSUM0`. In A the branch is
//! S-shaped, with two folds (bistability); in the total E + C it has one.
//!
//! Needs the `antimony` feature (it reads models through websim's model
//! crate): `cargo run --features antimony --example antimony`.

use bifurcata::antimony::AntimonyProblem;
use bifurcata::continuation::ContinuationOptions;
use bifurcata::problem::BifurcationProblem;
use bifurcata::run::EquilibriumRun;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/models/edelstein.ant");
    let problem = AntimonyProblem::parse(&std::fs::read_to_string(path)?)?;
    let lambda0 = problem.parameter_values();

    let states: Vec<String> = (0..problem.state_dim()).map(|i| problem.state_name(i)).collect();
    println!("independent species: {states:?} (C follows from the conserved total)");
    let total = problem.parameter_index("_CSUM0").ok_or("no conserved total")?;
    println!("conserved total _CSUM0 = {} (E + C, from the initial values)", lambda0[total]);

    for (parameter, lo, hi) in [("A", 0.0, 12.0), ("_CSUM0", 0.2, 3.0)] {
        let active = problem.parameter_index(parameter).ok_or("no such parameter")?;
        let run = EquilibriumRun {
            problem: &problem,
            model_name: "edelstein".into(),
            model_source: path.into(),
            u0: problem.find_steady_state(&lambda0)?, // websim's steady-state solver
            lambda0: lambda0.clone(),
            active,
            direction: 0,
            options: ContinuationOptions { parameter_min: lo, parameter_max: hi, ..Default::default() },
        }
        .run()?;
        println!("\nin {parameter} over [{lo}, {hi}]:");
        for b in &run.branches {
            for i in &b.bifurcations {
                println!("  {} at {parameter} = {:.8}, X = {:.6}   {}", i.kind.abbreviation(), i.point.lambda[active], i.point.u[0], i.detail);
            }
        }
        println!("  {}", run.meta.message);
    }
    Ok(())
}
