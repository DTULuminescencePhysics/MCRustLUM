// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Streaming consolidation of repeated Monte Carlo trajectories.
//!
//! Fill trajectories are step functions because occupancy changes only at
//! discrete events. Their union of record times is traversed without loading
//! complete files, carrying each repetition's last fill forward before
//! calculating ensemble statistics. Event trajectories are instead grouped
//! into fixed-width bins and normalized into observed frequencies.
use std::path::PathBuf;
use common::numeric::{Float, TimeFloat};
use common::results::{Event, RecordedEvent, AverageRow, EventCounts, record_event};
use io::errors::OutputError;
use io::filesystem::FileSystemControl;
use io::temp_output_read_write:: MeasurementReader;
use io::parquet_write::{AverageParquetWriter, EventCountWriter};

#[derive(Clone, Copy)]
/// Ordering used to merge elapsed-time or decreasing geological-age trajectories.
enum Direction {
    /// Increasing elapsed time.
    Ascending,
    /// Decreasing geological age.
    Descending,
}

impl Direction {
    /// Check whether a timestamp follows the previous one, allowing equal times.
    fn accepts(self, previous: Float, next: Float) -> bool {
        match self {
            Self::Ascending => next >= previous,
            Self::Descending => next <= previous,
        }
    }

    /// Choose the next timestamp in the merge direction using total floating-point ordering.
    fn closest(self, a: Float, b: Float) -> Float {
        match self {
            Self::Ascending if a.total_cmp(&b).is_lt() => a,
            Self::Ascending => b,
            Self::Descending if a.total_cmp(&b).is_gt() => a,
            Self::Descending => b,
        }
    }
}
/// Wrap an aggregation validation failure in an output-data error.
fn invalid_input(message: impl Into<String>) -> OutputError {
    OutputError::InvalidData {
        message: message.into(),
    }
}
/// One repetition reader with its pending record, carried fill, and last checked time.
struct Cursor {
    /// Streaming source for one repetition.
    reader: MeasurementReader<RecordedEvent>,
    /// Pending event or boundary sample, or none at the end of the stream.
    next: Option<RecordedEvent>,
    /// Last consumed fill fraction carried forward between events.
    fill: Float,
    /// Most recent timestamp checked for directional ordering.
    last_time: Float,
}

/// Open each repetition stream and initialize its cursor from a required finite-time first record.
fn open_cursors(paths: Vec<PathBuf>,) -> Result<Vec<Cursor>, OutputError> {
    let mut cursors = Vec::with_capacity(paths.len());

    for path in paths {
        let mut reader = MeasurementReader::<RecordedEvent>::create(path.clone())?;
        let next = reader.next_record()?;

        let Some(first) = next.as_ref() else {
            return Err(invalid_input(format!(
                "temporary result file {} contains no records",
                path.display(),
            )));
        };

        if !first.time.is_finite() {
            return Err(invalid_input(format!(
                "temporary result file {} contains a non-finite time",
                path.display(),
            )));
        }
        let fill = first.fill;
        let last_time = first.time;
        cursors.push(Cursor {
            reader,
            next,
            fill: fill,
            last_time: last_time,
        });
    }

    Ok(cursors)
}

/// Read the next record and reject non-finite or incorrectly ordered timestamps.
fn advance_cursor(
    cursor: &mut Cursor,
    direction: Direction,
) -> Result<(), OutputError> {
    cursor.next = cursor.reader.next_record()?;

    if let Some(record) = &cursor.next {
        if !record.time.is_finite() {
            return Err(invalid_input("an input record contains a non-finite time"));
        }

        if !direction.accepts(cursor.last_time, record.time) {
            return Err(invalid_input(format!(
                "input times are out of order: previous time was {}, next time is {}",
                cursor.last_time, record.time,
            )));
        }

        cursor.last_time = record.time;
    }

    Ok(())
}


/// Merge repetition trajectories at their union of timestamps and write fill-statistics Parquet rows.
///
/// Carries each repetition's last fill forward between events and records
/// cumulative repetition checkpoints spaced by `rolling`, including the full
/// ensemble. Inputs must share units and initial time; subsequent times must
/// follow the unit's direction and agree on temperature at shared timestamps.
/// Repetition and checkpoint counts must be positive.
pub fn process_continuous_results(
    filesystem_control: &FileSystemControl, 
    repetitions: usize, 
    exp_num: usize, 
    rolling: usize
) -> Result<(), OutputError> {
    
    if repetitions == 0 {
        return Err(invalid_input("at least one repetition is required"));
    }
    if rolling == 0 {
        return Err(invalid_input("rolling must be greater than zero"));
    }

    let paths = filesystem_control.get_all_temp_mc_files(exp_num, repetitions);
    if paths.is_empty() {
        return Err(invalid_input("no input files"));
    }

    let mut cursors = open_cursors(paths)?;
    let first_reader = &cursors[0].reader;
    let time_units = *first_reader.time_units();
    let temp_units = first_reader.temp_units();
    
     // The direction applies to every repetition, so their file headers must agree.
    for cursor in &cursors {
        if cursor.reader.time_units() != &time_units {
            return Err(invalid_input("input files use different time units"));
        }
        if cursor.reader.temp_units() != temp_units {
            return Err(invalid_input("input files use different temperature units"));
        }
    }
    let direction = if time_units.is_ka_or_ma() {
        Direction::Descending
    } else {
        Direction::Ascending
    };

    let first_time = cursors[0]
        .next
        .as_ref()
        .expect("open_cursors rejects empty files")
        .time;


    // All repetitions must begin at exactly the same time.
    for cursor in &cursors {
        let record = cursor
            .next
            .as_ref()
            .expect("open_cursors rejects empty files");

        if record.time != first_time {
            return Err(invalid_input(format!(
                "input files have different initial times: expected {first_time}, got {}",
                record.time,
            )));
        }
    }
    let mut output = AverageParquetWriter::create(
        filesystem_control.get_average_fill_file(exp_num),
        cursors.len(),
        rolling,
        &format!("{time_units:?}"),
        &format!("{temp_units:?}"),
    )?;

    // Emit the shared initial time.
    let initial_temperature = cursors[0]
        .next
        .as_ref()
        .expect("open_cursors rejects empty files")
        .temperature;

    let mut values = Vec::with_capacity(cursors.len());

    for cursor in &mut cursors {
        let first = cursor
            .next
            .take()
            .expect("open_cursors rejects empty files");

        cursor.fill = first.fill;
        values.push(cursor.fill);
        advance_cursor(cursor, direction)?;
    }

    output.push(AverageRow::new(
        first_time,
        initial_temperature,
        &values,
        rolling,
    ))?;

    loop {
        // Pick the next time in the direction of travel: minimum for ordinary
        // time units, maximum for ka/Ma.
        let next_time = cursors
            .iter()
            .filter_map(|cursor| cursor.next.as_ref().map(|record| record.time))
            .reduce(|a, b| direction.closest(a, b));

        let Some(time) = next_time else {
            break;
        };

        let mut temperature = None;

        // Apply every record at this time from every file. This handles
        // repeated timestamps in one file as well as ties across files.
        for cursor in &mut cursors {
            while cursor.next.as_ref().is_some_and(|record| record.time == time) {
                let record = cursor
                    .next
                    .take()
                    .expect("the while condition confirmed a record exists");

                cursor.fill = record.fill;

                if let Some(previous_temperature) = temperature {
                    if previous_temperature != record.temperature {
                        return Err(invalid_input(format!(
                            "input files disagree on temperature at time {time}",
                        )));
                    }
                } else {
                    temperature = Some(record.temperature);
                }

                advance_cursor(cursor, direction)?;
            }
        }

        values.clear();
        values.extend(cursors.iter().map(|cursor| cursor.fill));

        let temperature = temperature
            .ok_or_else(|| invalid_input("no record found at the selected time"))?;

        output.push(AverageRow::new(time, temperature, &values, rolling))?;
    }

    output.finish()

} 


/// Aggregate completed events per repetition into Parquet counts using bins of width `1e-6`.
///
/// Bin width and start/end bounds use the stored profile time unit. The bounds
/// set inclusive bin metadata; the reader later filters events to that range.
/// Requires a positive repetition count, matching time units, and finite
/// nonnegative event times whose bin indices fit in `u64`.
pub fn process_event_results(
    filesystem_control: &FileSystemControl,
    start_time: TimeFloat,
    end_time:TimeFloat,
    repetitions: usize, 
    exp_num: usize
) -> Result<(), OutputError> {

    if repetitions == 0 {
        return Err(invalid_input("at least one repetition is required"));
    }
    
    let paths = filesystem_control.get_all_temp_mc_files(exp_num, repetitions);
    if paths.is_empty() {
        return Err(invalid_input("no input files"));
    }

    // Width is expressed in the input profile time unit; no seconds conversion occurs.
    let bin_width = 1e-6;
    let first_bin = (start_time.min(end_time) / bin_width).floor() as u64;
    let last_bin = (start_time.max(end_time) / bin_width).floor() as u64;

    let time_units = MeasurementReader::<RecordedEvent>::create(
        paths[0].clone(),
    )?.time_units;

    let mut output = EventCountWriter::create(
        filesystem_control.get_average_event_file(exp_num),
        bin_width,
        &format!("{time_units:?}"),
        first_bin,
        last_bin,
        repetitions,
    )?;
    
    for (run_id, path) in paths.into_iter().enumerate() {
        let run_id = u32::try_from(run_id)
            .map_err(|_| invalid_input("too many repetitions for u32 run IDs"))?;

        let mut reader = MeasurementReader::<RecordedEvent>::create(path)?;

        if reader.time_units != time_units {
            return Err(invalid_input("input files use different time units"));
        }

        // This map belongs only to the current repetition.
        let mut counts = EventCounts::new();

        while let Some(record) = reader.next_record()? {
            // Ignore boundary markers and unfinished event selections.
            if matches!(
                record.event,
                Event::None | Event::FillingSelect | Event::Delocalised { .. }
            ) {
                continue;
            }
            let bin = (record.time / bin_width).floor();
            if !record.time.is_finite()
                || record.time < 0.0
                || bin >= u64::MAX as f64
            {
                return Err(invalid_input("event time is outside the binning range"));
            }

            record_event(&mut counts, run_id, bin_width, &record);
        }

        output.write_repetition(&counts)?;
    }

    // Writes the footer required to read the completed Parquet file.
    output.finish()?;


    Ok(())

}

/// Write consolidated filling statistics and then binned event counts for an experiment.
///
/// `rolling` sets cumulative repetition checkpoint spacing for filling statistics.
/// Errors propagate immediately; completed output files are retained.
pub fn process_experiment_results( 
    filesystem_control: &FileSystemControl,
    start_time: TimeFloat,
    end_time:TimeFloat, 
    repetitions: usize, 
    exp_num: usize, 
    rolling: usize
) -> Result<(), OutputError> {

    process_continuous_results(filesystem_control, repetitions, exp_num, rolling)?;
    process_event_results(filesystem_control, start_time, end_time, repetitions, exp_num)?;

    Ok(())



}


