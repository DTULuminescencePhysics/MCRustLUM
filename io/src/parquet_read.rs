// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only
use std::{fs::File,  path::PathBuf,};
use arrow::array::{
    Array, RecordBatch, 
    StringArray, UInt8Array, 
    UInt64Array, Float64Array
};
use parquet::arrow::{
    arrow_reader::ParquetRecordBatchReaderBuilder,
    ProjectionMask,
};
use crate::errors::OutputError;
use crate::parquet_write::STAT_NAMES; 

use common::results::{ElectronicState, EventType};
use common::quantities::Quantity;
use common::units::{Unit, Dimension};
use common::constants::{metric::MetricAbbrev, time::TimeUnit, temperature::TemperatureUnit};


/// Function for retrieving statistics data
/// x_column can be either `time` or `temperature`
/// A statistic is specified from `[STAT_NAMES]`
/// if a number of repetitions is given then the value up to that
/// number of repetitions will be returned otherwise just the full
/// experiment average will be returned 
pub fn read_fill_points(
    path: PathBuf,
    x_column: &str,
    statistic: &str,
    repetitions: Option<u64>,
) -> Result<(Quantity<Vec<f64>>, Quantity<Vec<f64>>), OutputError> {

    if !matches!(x_column, "time" | "temperature") {
        return Err(OutputError::InvalidData { message: "x_column must be time or temperature".into() });
    }
    if !STAT_NAMES.contains(&statistic) {
        return Err(OutputError::InvalidData { message: "unknown fill statistic".into() });
    }
    let file = File::open(&path).map_err(|source| OutputError::Open {
            path: path.clone(),
            source,
        })?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)
        .map_err(|source| 
            OutputError::ParquetWrite { path: path.clone(), source })?;
    
    let time_unit: TimeUnit = builder.schema().metadata()
            .get("time_unit")
            .ok_or(OutputError::InvalidData { message: "missing time unit metadata".into() })?
            .parse()
            .map_err(|source| 
                OutputError::InvalidData { message: source })?;
    
    let temp_unit: TemperatureUnit = builder.schema().metadata()
            .get("temperature_unit")
            .ok_or(OutputError::InvalidData { message: "missing temperature unit metadata".into() })?
            .parse()
            .map_err(|source| 
                OutputError::InvalidData { message: source })?;



    let selected_repetitions = match repetitions {
        Some(n) => n,
        None => builder.schema().metadata()
            .get("total_repetitions")
            .ok_or(OutputError::InvalidData { message: "missing total_repetitions metadata".into() })?
            .parse()
            .map_err(|_| 
                OutputError::InvalidData { message: format!("Problem parsing the number of repetitions from parquet file") })?
    };


    // Read only the columns needed for selection, ordering and plotting.
    let column_names = ["time", x_column, "repetitions", statistic];
    let mut indices = column_names.iter()
        .map(|name| builder.schema().index_of(name))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|source| 
            OutputError::ArrowWrite { path: path.clone(), source })?;
    
    indices.sort_unstable();
    indices.dedup();

    let projection = ProjectionMask::roots(builder.parquet_schema(), indices);

    let reader = builder.with_projection(projection)
        .build()
        .map_err(|source| 
            OutputError::ParquetWrite { path: path.clone(), source }
    )?;

    let mut selected = Vec::new();

    for batch in reader {
        let batch = batch
            .map_err(|source| 
                OutputError::ArrowWrite { path: path.clone(), source })?;

        let float_column = |name: &str| {
            batch.column_by_name(name)
                .and_then(|a| a.as_any().downcast_ref::<Float64Array>())
                .ok_or("missing or invalid floating-point column")
        };

        let times = float_column("time")
            .map_err(|source|
                OutputError::InvalidData { message: format!("Problem reading in {source} data") })?;

        let xs = float_column(x_column)
            .map_err(|source|
                OutputError::InvalidData { message: format!("Problem reading in {source} data") })?;

        let ys = float_column(statistic)
            .map_err(|source|
                OutputError::InvalidData { message: format!("Problem reading in {source} data") })?;

        let ns = batch.column_by_name("repetitions")
            .and_then(|a| a.as_any()
            .downcast_ref::<UInt64Array>())
            .ok_or(OutputError::InvalidData { message: "missing or invalid repetitions column".into()})?;

        for index in 0..batch.num_rows() {
            if ns.value(index) == selected_repetitions {
                selected.push((
                    times.value(index),
                    xs.value(index),
                    ys.value(index),
                ));
            }
        }
    }

    if selected.is_empty() {
        return  Err(OutputError::InvalidData { message: format!("no results for {selected_repetitions} repetitions") }); 
    }

    // Preserve trajectory order for temperature plots too.
    selected.sort_by(|a, b| a.0.total_cmp(&b.0));

    let (x, y): (Vec<f64>, Vec<f64>) = selected
        .into_iter()
        .map(|(_, x, y)| (x, y))
        .unzip();

    let x_out = if x_column == "time" {
        Quantity{value: x, 
            unit: Unit{
                metric: MetricAbbrev::STANDARD, 
                dimension: Dimension::Time{ 
                    kind: time_unit}},
                distribute: false, 
                function: None 
        }
    } else {
        Quantity{value: x, 
            unit: Unit{
                metric: MetricAbbrev::STANDARD, 
                dimension: Dimension::Temperature{ 
                    kind: temp_unit}},
                distribute: false, 
                function: None 
        }
    };

    let y_out =  Quantity{value: y, 
            unit: Unit{
                metric: MetricAbbrev::STANDARD, 
                dimension: Dimension::Dimensionless},
            distribute: false, 
            function: None 
    };
    Ok((x_out, y_out))


}

/// Select one event type or combine both recombination types.
#[derive(Debug, Clone, Copy)]
pub enum EventSelection {
    /// Match exactly the supplied physical transition category.
    Exact(EventType),
    /// Combine localised and delocalised recombination.
    Recombination,
    /// Combine localised and delocalised retrapping.
    Retrapping, 
    /// Combine standard, loss, hole-only, and trap-only filling events.
    Filling,
}

impl EventSelection {
    /// Check a stored event name against the selected exact type or event family.
    fn matches(self, name: &str) -> bool {
        match self {
            Self::Exact(event) => name == event.get_name(),
            Self::Recombination => {
                name == EventType::LocalisedRecombination.get_name()
                    || name == EventType::DelocalisedRecombination.get_name()
            }
            Self::Retrapping => {
                name == EventType::LocalisedRetrapping.get_name()
                    || name == EventType::DelocalisedRetrapping.get_name()
            }
            Self::Filling => {
                name == EventType::FillingStandard.get_name() 
                    || name == EventType::FillingLoss.get_name()
                    || name == EventType::FillingHoleOnly.get_name()
                    || name == EventType::FillingTrapOnly.get_name()
            }
        }
    }
}
/// Every specified field must match.
#[derive(Debug, Clone, Copy, Default)]
pub struct EventFilters {
    /// Required first site-family index; none accepts every index.
    pub place_1: Option<u64>,
    /// Required second site-family index; none accepts every index.
    pub place_2: Option<u64>,
    /// Required ground or excited state; none accepts either stored state code.
    pub state: Option<ElectronicState>,
}

/// Read a required, non-null column of the expected Arrow type.
fn event_column<'a, T: Array + 'static>(
    batch: &'a RecordBatch,
    name: &str,
) -> Result<&'a T, OutputError> {
    let column = batch.column_by_name(name)
        .ok_or_else(|| OutputError::InvalidData { message: format!("missing column: {name}")})?;

    if column.null_count() != 0 {
        return Err(OutputError::InvalidData { message: format!("unexpected null values in column: {name}")});
    }

    column.as_any()
        .downcast_ref::<T>()
        .ok_or_else(|| OutputError::InvalidData { message: format!("invalid type for column: {name}")})
}


/// Return bin-centre time versus mean event count per repetition.
///
/// All repetitions contribute to the denominator, including repetitions
/// with zero matching events.
pub fn read_event_series(
    path: PathBuf,
    selection: EventSelection,
    filters: EventFilters,
) -> Result<(Quantity<Vec<f64>>, Quantity<Vec<f64>>), OutputError>  {

    let file = File::open(&path).map_err(|source| OutputError::Open {
            path: path.clone(),
            source,
        })?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)
        .map_err(|source| 
            OutputError::ParquetWrite { path: path.clone(), source })?;

   

    let schema = builder.schema();
    let metadata = schema.metadata();
    

    let first_bin: u64 = metadata.get("first_bin")
        .ok_or(OutputError::InvalidData { message: "missing first bin metadata".into()})?
        .parse()
        .map_err(|_| 
            OutputError::InvalidData { message: format!("Problem parsing the first bin from parquet file") })?;
    
    let last_bin: u64 = metadata.get("last_bin")
        .ok_or(OutputError::InvalidData { message: "missing last bin metadata".into()})?
        .parse()
        .map_err(|_| 
            OutputError::InvalidData { message: format!("Problem parsing the last bin from parquet file") })?;
    
    let bin_count = last_bin
        .checked_sub(first_bin)
        .and_then(|difference| difference.checked_add(1))
        .and_then(|count| usize::try_from(count).ok())
        .ok_or_else(|| 
            OutputError::InvalidData {message: "invalid or excessively large bin range".into(),})?;


    let width: f64 = metadata.get("bin_width")
        .ok_or(OutputError::InvalidData { message: "missing bin_width metadata".into()})?
        .parse()
        .map_err(|_| 
            OutputError::InvalidData { message: format!("Problem parsing the bin width from parquet file") })?;

    let repetitions: u64 = metadata.get("repetitions")
        .ok_or(OutputError::InvalidData { message: "missing repetitions metadata".into()})?
        .parse()
        .map_err(|_| 
            OutputError::InvalidData { message: format!("Problem parsing repetitions from parquet file") })?;

    if !width.is_finite() || width <= 0.0 || repetitions == 0 {
        return Err(OutputError::InvalidData { message: format!("invalid file metadata")});
    }
    let time_unit: TimeUnit = metadata
            .get("time_unit")
            .ok_or(OutputError::InvalidData { message: "missing time unit metadata".into()})?
            .parse()
            .map_err(|source| 
                OutputError::InvalidData { message: source })?;

    let selected_state = filters.state.map(|state| match state {
        ElectronicState::Ground => 0_u8,
        ElectronicState::Excited => 1_u8,
    });

    // Only load optional columns when their filters are active.
    let mut column_names = vec!["bin", "event_type", "count"];

    if filters.place_1.is_some() {
        column_names.push("place_1");
    }
    if filters.place_2.is_some() {
        column_names.push("place_2");
    }
    if selected_state.is_some() {
        column_names.push("ground_excited");
    }

    let indices = column_names.iter()
        .map(|name| schema.index_of(name))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|source| 
            OutputError::ArrowWrite { path: path.clone(), source })?;

    let projection =
        ProjectionMask::roots(builder.parquet_schema(), indices);

    let reader = builder.with_projection(projection)
        .build()
        .map_err(|source| 
            OutputError::ParquetWrite { path: path.clone(), source } )?;

    // Allocate once: one integer total per requested time bin.
    let mut totals: Vec<u64> = Vec::new();
    totals.try_reserve_exact(bin_count).map_err(|_|OutputError::InvalidData { message: "Error on try_ reserve extract of totals".into() })?;
    totals.resize(bin_count, 0);

    for batch in reader {
        let batch = batch.map_err(|source| 
                OutputError::ArrowWrite { path: path.clone(), source })?;

        let bins = event_column::<UInt64Array>(&batch, "bin")
            .map_err(|source|
                OutputError::InvalidData { message: format!("Problem reading in {source} data") })?;

        let types = event_column::<StringArray>(&batch, "event_type")
            .map_err(|source|
                OutputError::InvalidData { message: format!("Problem reading in {source} data") })?;

        let counts = event_column::<UInt64Array>(&batch, "count")
            .map_err(|source|
                OutputError::InvalidData { message: format!("Problem reading in {source} data") })?;


        let places_1 = if filters.place_1.is_some() {
            Some(event_column::<UInt64Array>(&batch, "place_1")?)
        } else {
            None
        };

        let places_2 = if filters.place_2.is_some() {
            Some(event_column::<UInt64Array>(&batch, "place_2")?)
        } else {
            None
        };

        let states = if selected_state.is_some() {
            Some(event_column::<UInt8Array>(&batch, "ground_excited")?)
        } else {
            None
        };

        for row in 0..batch.num_rows() {
            let bin = bins.value(row);

            if bin < first_bin || bin > last_bin {
                continue;
            }

            if !selection.matches(types.value(row)) {
                continue;
            }

            if let (Some(expected), Some(column)) =
                (filters.place_1, places_1)
            {
                if column.value(row) != expected {
                    continue;
                }
            }

            if let (Some(expected), Some(column)) =
                (filters.place_2, places_2)
            {
                if column.value(row) != expected {
                    continue;
                }
            }

            if let (Some(expected), Some(column)) =
                (selected_state, states)
            {
                if column.value(row) != expected {
                    continue;
                }
            }

            let index = usize::try_from(bin - first_bin).map_err(|_|OutputError::InvalidData { message: "Error on try from bin - first bin".into() })?;

            totals[index] = totals[index]
                .checked_add(counts.value(row))
                .ok_or(OutputError::InvalidData { message:"event count overflow".into()})?;
        }
    }

    let (x,y) =totals.into_iter()
        .enumerate()
        .map(|(index, total)| {
            let bin = first_bin + index as u64;
            let time = (bin as f64 + 0.5) * width;
            let mean = total as f64 / repetitions as f64;

            (time, mean)
        })
        .collect();
    
    let x_out = Quantity{value: x, 
            unit: Unit{
                metric: MetricAbbrev::STANDARD, 
                dimension: Dimension::Time{ 
                    kind: time_unit}},
                distribute: false, 
                function: None 
    };

    let y_out =  Quantity{value: y, 
            unit: Unit{
                metric: MetricAbbrev::STANDARD, 
                dimension: Dimension::Dimensionless},
            distribute: false, 
            function: None 
    };

    Ok((x_out, y_out))


}
