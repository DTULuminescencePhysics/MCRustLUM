// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only


use crate::errors::CsvOutputError;
use crate::filesystem::FileSystemControl;

use crate::parquet_read::read_fill_points;

/// Function that exports the Time, Mean fill, sample and population standard deviation
/// to a human readable csv file 
pub fn export_fill_csv(
    filesystem_control: &FileSystemControl,
    exp_num: usize,
) -> Result<(), CsvOutputError> {

    // None selects the full experiment repetition checkpoint.
    let (time, mean) =
        read_fill_points(filesystem_control.get_average_fill_file(exp_num), "time", "mean", None)
        .map_err(|error|CsvOutputError::SourceData { path: filesystem_control.get_average_fill_file(exp_num), message: error.to_string() })?;

    let (pop_time, pop_sd) = read_fill_points(
        filesystem_control.get_average_fill_file(exp_num),
        "time",
        "pop_standard_deviation",
        None,
    )
    .map_err(|error|CsvOutputError::SourceData { path: filesystem_control.get_average_fill_file(exp_num), message: error.to_string() })?;
    let (sample_time, sample_sd) = read_fill_points(
        filesystem_control.get_average_fill_file(exp_num),
        "time",
        "sample_standard_deviation",
        None,
    )
    .map_err(|error|CsvOutputError::SourceData { path: filesystem_control.get_average_fill_file(exp_num), message: error.to_string() })?;

    // Check alignment before writing rows.
    let len = time.value.len();
    if time.value != pop_time.value
        || time.value != sample_time.value
        || mean.value.len() != len
        || pop_sd.value.len() != len
        || sample_sd.value.len() != len
    {
        return Err(CsvOutputError::SourceData { path: filesystem_control.get_average_fill_file(exp_num), 
            message: "fill statistics have inconsistent times or lengths".into() })
    }

    let mut writer = csv::Writer::from_path(filesystem_control.get_continuous_csv_file(exp_num)).map_err(|error| 
        CsvOutputError::Create { path: filesystem_control.get_continuous_csv_file(exp_num), source: error.into() })?;

    writer.write_record([
        format!("time ({})", time.unit),
        "mean".to_string(),
        "pop_standard_deviation".to_string(),
        "sample_standard_deviation".to_string(),
    ]).map_err(|error| CsvOutputError::Write { path: filesystem_control.get_continuous_csv_file(exp_num), source: error.into() })?;

    for i in 0..len {
        writer.serialize((
            time.value[i],
            mean.value[i],
            pop_sd.value[i],
            sample_sd.value[i],
        )).map_err(|error| CsvOutputError::Write { path: filesystem_control.get_continuous_csv_file(exp_num), source: error.into() })?;
    }

    writer.flush().map_err(|error| CsvOutputError::Write { path: filesystem_control.get_continuous_csv_file(exp_num), source: error.into() })?;
    Ok(())
}