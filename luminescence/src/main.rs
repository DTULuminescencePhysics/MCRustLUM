// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Command-line entry point for a luminescence Monte Carlo run.
//!
//! The program creates a directory under `run/`, copies `input.toml` into it,
//! and runs the simulation from that directory.

use std::{error::Error, time::Instant};


/// Prepare the requested run directory and execute the default simulation workflow.
fn main() -> Result<(), Box<dyn Error>> {    
    let (filesystem_control, arguments) = io::filesystem::FileSystemControl::start()?;
    
    common::random::set_seed(arguments.seed);

    let total_start = Instant::now();

    if arguments.mc{
        let start = Instant::now();
        mc::monte_carlo_run(
            &filesystem_control,
            arguments.repetitions, arguments.experiments
        )?;
        eprintln!("Monte Carlo Complete:             {:?}", start.elapsed());
    }
    // if arguments.tc{
    //     let start = Instant::now();
    //     chronology::thermo_chronology_experiment(
    //         arguments.repetitions, arguments.experiments, arguments.profiles,true)?;
    //     eprintln!("Thermochronology Complete:             {:?}", start.elapsed());
    // }
    
    eprintln!("total:             {:?}", total_start.elapsed());

    Ok(())

}
