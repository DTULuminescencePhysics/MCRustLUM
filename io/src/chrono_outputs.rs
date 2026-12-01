// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Export accepted-profile occupancy grids as CSV for chronology plotting.
//!
//! The CSV stores profile count, axis bounds and units, a representative path,
//! and occupancy rows in display order. Compressed accepted-profile streams
//! are handled by [`crate::temp_output_read_write`].

use std::{fs::File,
    io::{BufWriter, Write}};
use crate::errors::{CsvOutputError};
use crate::filesystem::FileSystemControl;
use common::constants::{temperature::TemperatureUnit, time::TimeUnit};
use common::numeric::{Float, TimeFloat};


/// Accepted-profile occupancy counts and a representative path on a regular grid.
///
/// Coordinates retain the stored units. Internal rows/columns ascend in physical
/// order, while CSV output reverses temperature rows and geological time columns.
/// A profile contributes at most one count to each cell it crosses.
pub struct ProfileGrid {
    /// Number of accepted profiles contributing to this grid.
    pub accepted_profiles: u64,

    /// Ascending minimum and maximum grid times in `time_unit`.
    pub time_bounds: (TimeFloat, TimeFloat),
    /// Ascending minimum and maximum temperatures in `temperature_unit`.
    pub temperature_bounds: (Float, Float),

    /// Time unit used to interpret the associated coordinates.
    pub time_unit: TimeUnit,
    /// Temperature unit used by this grid and associated profile coordinates.
    pub temperature_unit: TemperatureUnit,

    /// Number of grid columns along the time axis.
    pub time_cells: usize,
    /// Number of grid rows along the temperature axis.
    pub temperature_cells: usize,

    /// Row-major: `weights[temp_index * time_cells + time_index]`.
    ///
    /// Both indices are stored internally in ascending physical order.
    pub weights: Vec<u64>,
    /// Most-supported profile selected from the ensemble by mean cell weight.
    /// These rows are written immediately before the occupancy grid in CSV.
    pub best_fit_times: Vec<TimeFloat>,
    /// Temperature coordinates paired with `best_fit_times`.
    pub best_fit_temperatures: Vec<Float>,
}

/// Write grid metadata, best-fit coordinates, and occupancy rows to a new CSV file.
///
/// Replaces an existing file. Metadata includes accepted count, axis bounds,
/// and units; temperature rows run high to low and geological time runs
/// old to young. Rejects zero/overflowing dimensions, mismatched weights, or
/// invalid best-fit vector lengths, and reports creation/write errors.
pub fn write_profile_grid_csv(
    filesystem_control: &FileSystemControl,
    grid: &ProfileGrid,
) -> Result<(), CsvOutputError> {
    
    let expected_cells = grid
        .time_cells
        .checked_mul(grid.temperature_cells)
        .filter(|&cells| cells > 0)
        .ok_or_else(|| CsvOutputError::SourceData {
            path: filesystem_control.get_chronology_grid_file(),
            message: "grid dimensions must be non-zero and must not overflow".to_string(),
        })?;
    if grid.weights.len() != expected_cells {
        return Err(CsvOutputError::SourceData {
            path: filesystem_control.get_chronology_grid_file(),
            message: format!(
                "grid has {} weights but its dimensions require {expected_cells}",
                grid.weights.len()
            ),
        });
    }
    if grid.best_fit_times.len() != grid.best_fit_temperatures.len()
        || grid.best_fit_times.len() < 2
    {
        return Err(CsvOutputError::SourceData {
            path: filesystem_control.get_chronology_grid_file(),
            message: "best-fit profile must contain matching time and temperature vectors with at least two points".to_string(),
        });
    }

    let file = File::create(filesystem_control.get_chronology_grid_file()).map_err(|source| CsvOutputError::Create {
        path: filesystem_control.get_chronology_grid_file(),
        source,
    })?;

    let mut writer = BufWriter::new(file);

    // First line: accepted-profile count.
    writeln!(writer, "{}", grid.accepted_profiles).map_err(|source| CsvOutputError::Write {
        path: filesystem_control.get_chronology_grid_file(),
        source,
    })?;

    let reverse_time = grid.time_unit.is_ka_or_ma();

    let (time_start, time_end) = if reverse_time {
        (grid.time_bounds.1, grid.time_bounds.0)
    } else {
        (grid.time_bounds.0, grid.time_bounds.1)
    };

    // Second line: start time, end time, unit.
    writeln!(writer, "{time_start},{time_end},{:?}", grid.time_unit).map_err(|source| {
        CsvOutputError::Write {
            path: filesystem_control.get_chronology_grid_file(),
            source,
        }
    })?;

    // Third line: minimum temperature, maximum temperature, unit.
    writeln!(
        writer,
        "{},{},{:?}",
        grid.temperature_bounds.0, grid.temperature_bounds.1, grid.temperature_unit
    )
    .map_err(|source| CsvOutputError::Write {
        path: filesystem_control.get_chronology_grid_file(),
        source,
    })?;

    // Fourth and fifth rows store the best-fit path for the heatmap renderer.
    for (index, value) in grid.best_fit_times.iter().enumerate() {
        if index != 0 {
            write!(writer, ",").map_err(|source| CsvOutputError::Write {
                path: filesystem_control.get_chronology_grid_file(),
                source,
            })?;
        }
        write!(writer, "{value}").map_err(|source| CsvOutputError::Write {
            path: filesystem_control.get_chronology_grid_file(),
            source,
        })?;
    }
    writeln!(writer).map_err(|source| CsvOutputError::Write {
        path: filesystem_control.get_chronology_grid_file(),
        source,
    })?;
    for (index, value) in grid.best_fit_temperatures.iter().enumerate() {
        if index != 0 {
            write!(writer, ",").map_err(|source| CsvOutputError::Write {
                path: filesystem_control.get_chronology_grid_file(),
                source,
            })?;
        }
        write!(writer, "{value}").map_err(|source| CsvOutputError::Write {
            path: filesystem_control.get_chronology_grid_file(),
            source,
        })?;
    }
    writeln!(writer).map_err(|source| CsvOutputError::Write {
        path: filesystem_control.get_chronology_grid_file(),
        source,
    })?;

    // Highest-temperature row first, as with a conventional y-axis.
    for temperature_index in (0..grid.temperature_cells).rev() {
        for output_column in 0..grid.time_cells {
            if output_column != 0 {
                write!(writer, ",").map_err(|source| CsvOutputError::Write {
                    path: filesystem_control.get_chronology_grid_file(),
                    source,
                })?;
            }

            // Geological time runs t -> 0, so reverse its columns.
            let time_index = if reverse_time {
                grid.time_cells - 1 - output_column
            } else {
                output_column
            };

            let index = temperature_index * grid.time_cells + time_index;
            write!(writer, "{}", grid.weights[index]).map_err(|source| CsvOutputError::Write {
                path: filesystem_control.get_chronology_grid_file(),
                source,
            })?;
        }

        writeln!(writer).map_err(|source| CsvOutputError::Write {
            path: filesystem_control.get_chronology_grid_file(),
            source,
        })?;
    }

    writer.flush().map_err(|source| CsvOutputError::Write {
        path: filesystem_control.get_chronology_grid_file(),
        source,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use bincode::{Decode, Encode};
    use crate::temp_output_read_write::{MeasurementReader, MeasurementWriter};
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};
    use std::path::PathBuf;

    #[derive(Debug, PartialEq, Encode, Decode)]
    /// Minimal serializable profile payload used to verify chronology batch storage.
    struct TestProfile {
        /// Variable-length time coordinates used to check serialization order.
        times: Vec<f64>,
        /// Temperature coordinates paired with the fixture times.
        temps: Vec<f64>,
    }

    /// Create a unique temporary file path for an isolated output test.
    fn temporary_output_path() -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("system clock should follow the Unix epoch")
            .as_nanos();
        std::env::temp_dir().join(format!(
            "mcrustlum_chronology_{}_{}.bin.zst",
            std::process::id(),
            unique,
        ))
    }

    #[test]
    /// Verify that units and variable-length profiles survive full and partial batches.
    fn writes_units_once_and_streams_profiles_across_batches() {
        let path = temporary_output_path();
        let first = vec![TestProfile {
            times: vec![0.0, 1.0],
            temps: vec![280.0, 281.0],
        }];
        let second = vec![
            TestProfile {
                times: vec![2.0],
                temps: vec![282.0],
            },
            TestProfile {
                times: vec![3.0, 4.0, 5.0],
                temps: vec![283.0, 284.0, 285.0],
            },
        ];

        let mut writer = MeasurementWriter::create(
            path.clone(), 2, &TimeUnit::KAnnum, TemperatureUnit::Celsius,
        ).unwrap();
        let expected: Vec<_> = first.into_iter().chain(second).collect();
        for profile in &expected {
            writer.push(TestProfile { times: profile.times.clone(), temps: profile.temps.clone() }).unwrap();
        }
        writer.finish().unwrap();

        let mut reader = MeasurementReader::<TestProfile>::create(path.clone()).unwrap();
        assert_eq!(*reader.time_units(), TimeUnit::KAnnum);
        assert_eq!(reader.temp_units(), TemperatureUnit::Celsius);
        let mut profiles = Vec::new();
        while let Some(profile) = reader.next_record().unwrap() {
            profiles.push(profile);
        }
        assert!(reader.is_finished());
        assert!(reader.next_record().unwrap().is_none());
        drop(reader);
        fs::remove_file(path).unwrap();

        assert_eq!(profiles, expected);
    }

    #[test]
    /// Verify that writes grid in display axis order.
    fn writes_grid_in_display_axis_order() {
        let directory = temporary_output_path();
        fs::create_dir(&directory).unwrap();
        let filesystem = FileSystemControl {
            temporary_directory: directory.join("tmp"),
            input_file: directory.join("input.toml"),
            chron_input_file: None,
            experiment_directory: directory.clone(),
        };
        let path = filesystem.get_chronology_grid_file();
        let grid = ProfileGrid {
            accepted_profiles: 7,
            time_bounds: (0.0, 10.0),
            temperature_bounds: (20.0, 40.0),
            time_unit: TimeUnit::KAnnum,
            temperature_unit: TemperatureUnit::Celsius,
            time_cells: 2,
            temperature_cells: 2,
            // Ascending temperature rows and ascending time columns.
            weights: vec![1, 2, 3, 4],
            best_fit_times: vec![0.0, 10.0],
            best_fit_temperatures: vec![20.0, 40.0],
        };

        write_profile_grid_csv(&filesystem, &grid).unwrap();
        let output = fs::read_to_string(&path).unwrap();
        fs::remove_dir_all(directory).unwrap();

        assert_eq!(output, "7\n10,0,KAnnum\n20,40,Celsius\n0,10\n20,40\n4,3\n2,1\n");
    }

    #[test]
    /// Verify that rejects inconsistent grid dimensions.
    fn rejects_inconsistent_grid_dimensions() {
        let directory = temporary_output_path();
        fs::create_dir(&directory).unwrap();
        let filesystem = FileSystemControl {
            temporary_directory: directory.join("tmp"),
            input_file: directory.join("input.toml"),
            chron_input_file: None,
            experiment_directory: directory.clone(),
        };
        let path = filesystem.get_chronology_grid_file();
        let grid = ProfileGrid {
            accepted_profiles: 0,
            time_bounds: (0.0, 1.0),
            temperature_bounds: (0.0, 1.0),
            time_unit: TimeUnit::Second,
            temperature_unit: TemperatureUnit::Kelvin,
            time_cells: 2,
            temperature_cells: 2,
            weights: vec![0; 3],
            best_fit_times: vec![0.0, 1.0],
            best_fit_temperatures: vec![0.0, 1.0],
        };

        let error = write_profile_grid_csv(&filesystem, &grid).unwrap_err();

        assert!(matches!(error, CsvOutputError::SourceData { .. }));
        assert!(!path.exists());
        fs::remove_dir_all(directory).unwrap();
    }
}
