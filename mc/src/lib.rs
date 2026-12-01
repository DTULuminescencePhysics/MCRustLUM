// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Kinetic Monte Carlo model setup and event-time generation.
//!
//! [`system_setup::MonteCarloSimulation`] turns the grouped input values from
//! the `io` crate into the crystal, time/temperature profile, and transition
//! selections used during a run.

#![warn(missing_docs)]

/// Per-repetition Monte Carlo state and experiment dispatch.
pub mod experiment;
/// Construction and resetting of Monte Carlo simulation state.
pub mod system_setup;

/// Event-rate construction, lifetime sampling, and kinetic Monte Carlo stepping.
pub mod calculate_times;

/// Streaming consolidation of repeated fill trajectories and event counts.
pub mod average;

use std::time::Instant;
use std::error::Error;

use crate::system_setup::MonteCarloSimulation;
use crate::average::process_experiment_results;
use io::filesystem::FileSystemControl;
use io::inputs::{read_inputs, ResolvedExperiment};
use io::plotting::build_default_plots;
use io::output_csv::export_fill_csv;

/// Main call function to run the required Monte Carlo experiments

pub fn monte_carlo_run(
    filesystem_control: &FileSystemControl,
    repetitions: usize, 
    experiments: usize 
) -> Result<(), Box<dyn Error>> {
    
    let start = Instant::now();

    let inputs = read_inputs(filesystem_control.get_input(), experiments)?;
    eprintln!("read inputs:       {:?}", start.elapsed());

    monte_carlo_experiment(filesystem_control, &inputs, repetitions, experiments)?;

    monte_carlo_result(filesystem_control, &inputs, experiments, repetitions)?;
    Ok(())

}

/// Main call function to run the required Monte Carlo experiments
fn monte_carlo_experiment(
    filesystem_control: &FileSystemControl, 
    inputs: &Vec<ResolvedExperiment>, 
    repetitions: usize, 
    experiments: usize
) -> Result<(), Box<dyn Error>> {

    let start = Instant::now();
    let mut monte_carlo = MonteCarloSimulation::new(&inputs, repetitions, experiments)?;
    eprintln!("system setup:      {:?}", start.elapsed());

    let start = Instant::now();
    monte_carlo.run_to_directory(filesystem_control)?;
    eprintln!("Monte Carlo:       {:?}", start.elapsed());

    Ok(())
}

/// Function that creates the default set of results for the Monte Carlo experiments
fn monte_carlo_result(
    filesystem_control: &FileSystemControl, 
    inputs: &Vec<ResolvedExperiment>, 
    experiments: usize, 
    repetitions: usize
) -> Result<(), Box<dyn Error>>{
    
    let start = Instant::now();
    let rolling_divisor = 10;

    for exp in 0..experiments{
        let start_time = *inputs[exp].time_temperature.times.value.first().expect("value is empty");
        let end_time = *inputs[exp].time_temperature.times.value.last().expect("value is empty");
        process_experiment_results(filesystem_control, start_time, end_time, repetitions, exp, rolling_divisor)?;
        export_fill_csv(filesystem_control,exp)?;
    }

    eprintln!("Experiment results files produced:      {:?}", start.elapsed());
    
    let start = Instant::now();

    for exp in 0..experiments{
        build_default_plots(filesystem_control, &inputs[exp], exp)?;
    }   
    
    eprintln!("Plotting:          {:?}", start.elapsed());

    Ok(())
}
