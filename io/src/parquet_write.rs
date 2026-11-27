use std::{
    sync::Arc,
    fs::File,  path::PathBuf,
};
use arrow::array::{
    ArrayRef, RecordBatch, 
    StringArray, UInt8Array, 
    UInt32Array, UInt64Array, 
    Float64Array
};
use parquet::{
    arrow::ArrowWriter,
    basic::Compression,
    file::properties::WriterProperties,
};
use crate::errors::OutputError;
use common::results::{EventCounts, EventKey, AverageRow};

/// Maximum number of flattened rows or event groups per Arrow write batch.
const BATCH_SIZE: usize = 8_192;

/// Stable fill-statistic column names in the same order as the flattened statistics array.
pub const STAT_NAMES: [&str; 8] = [
    "mean",
    "pop_standard_deviation",
    "sample_standard_deviation",
    "median",
    "quantile_0_1",
    "quantile_0_9",
    "quantile_0_25",
    "quantile_0_75",
];

/// One flattened fill-statistics checkpoint, ready for conversion into Arrow columns.
struct FlatRow {
    /// Sample time in the unit recorded in the file metadata.
    time: f64,
    /// Sample temperature in the unit recorded in the file metadata.
    temperature: f64,
    /// Number of repetitions included in this cumulative checkpoint.
    repetitions: u64,
    /// Values ordered to match the eight columns in [`STAT_NAMES`].
    statistics: [f64; 8],
}

/// Build typed Arrow columns from fill rows, retaining the path for schema errors.
fn make_continuous_batch(
    rows: &[FlatRow],
    path: &PathBuf,
) -> Result<RecordBatch, OutputError> {
    let mut columns: Vec<(&str, ArrayRef)> = vec![
        ("time", Arc::new(Float64Array::from_iter_values(
            rows.iter().map(|r| r.time),
        ))),
        ("temperature", Arc::new(Float64Array::from_iter_values(
            rows.iter().map(|r| r.temperature),
        ))),
        ("repetitions", Arc::new(UInt64Array::from_iter_values(
            rows.iter().map(|r| r.repetitions),
        ))),
    ];

    for (index, name) in STAT_NAMES.iter().enumerate() {
        columns.push((
            *name,
            Arc::new(Float64Array::from_iter_values(
                rows.iter().map(|r| r.statistics[index]),
            )),
        ));
    }

    RecordBatch::try_from_iter(columns).map_err(|source| {
        OutputError::ArrowWrite {
            path: path.clone(),
            source,
        }
    })
}

/// Buffered writer for fill statistics with one row per time and repetition checkpoint.
///
/// The Parquet schema stores time and temperature unit labels and the total
/// repetition count. Call `finish` to flush rows and write the footer.
pub struct AverageParquetWriter {
    /// Destination retained for contextual write errors.
    path: PathBuf,
    /// Arrow-backed Parquet writer with compression and schema metadata.
    writer: ArrowWriter<File>,
    /// Flattened checkpoint rows awaiting the next Arrow batch.
    buffer: Vec<FlatRow>,
    /// Cumulative repetition counts, including the final ensemble size.
    checkpoints: Vec<u64>,
}

impl AverageParquetWriter {
    /// Create or replace a Zstandard-compressed Parquet file for cumulative fill statistics.
    ///
    /// `rolling` sets repetition checkpoint spacing; the total repetition count is
    /// always included. Both counts must be positive. Unit strings are stored as
    /// metadata without converting data. The parent directory must exist.
    pub fn create(
        path: PathBuf,
        repetitions: usize,
        rolling: usize,
        time_unit: &str,
        temperature_unit: &str,
    ) -> Result<Self, OutputError> {
        if repetitions == 0 || rolling == 0 {
            return Err(OutputError::InvalidData {
                message: "repetitions and rolling must be positive"
                    .into(),
            });
        }

        // Exactly the same endpoints as FillStatistics::from_values.
        let checkpoints = (rolling..repetitions)
            .step_by(rolling)
            .chain(std::iter::once(repetitions))
            .map(|n| n as u64)
            .collect();

        let mut template = make_continuous_batch(&[], &path)?;
        template.schema_metadata_mut()
            .insert("time_unit", time_unit.to_owned());
        template.schema_metadata_mut()
            .insert("temperature_unit", temperature_unit.to_owned());
        template.schema_metadata_mut()
            .insert("total_repetitions", repetitions.to_string());

        let properties = WriterProperties::builder()
            .set_compression(Compression::ZSTD(Default::default()))
            .set_max_row_group_bytes(Some(64 * 1024 * 1024))
            .set_max_row_group_row_count(Some(1_000_000))
            .build();

        let file = File::create(&path).map_err(|source| OutputError::Open {
            path: path.clone(),
            source,
        })?;

        let writer = ArrowWriter::try_new(
            file,
            template.schema(),
            Some(properties),
        )
        .map_err(|source| OutputError::ParquetWrite {
            path: path.clone(),
            source,
        })?;

        Ok(Self {
            path,
            writer,
            buffer: Vec::with_capacity(BATCH_SIZE),
            checkpoints,
        })
    }

    /// Flatten all checkpoints in a summary row, flushing each full output buffer.
    ///
    /// Every statistics vector must match the configured checkpoint count.
    /// Time and temperature values are stored without conversion.
    pub fn push(&mut self, row: AverageRow) -> Result<(), OutputError> {
        let fill = &row.fill;
        let statistics: [&[f64]; 8] = [
            &fill.mean,
            &fill.pop_standard_deviation,
            &fill.sample_standard_deviation,
            &fill.median,
            &fill.quantile_0_1,
            &fill.quantile_0_9,
            &fill.quantile_0_25,
            &fill.quantile_0_75,
        ];

        if statistics.iter().any(|s| s.len() != self.checkpoints.len()) {
            return Err(OutputError::InvalidData {
                message: format!(
                    "expected {} values in each FillStatistics vector",
                    self.checkpoints.len(),
                ),
            });
        }

        for index in 0..self.checkpoints.len() {
            self.buffer.push(FlatRow {
                time: row.time,
                temperature: row.temperature,
                repetitions: self.checkpoints[index],
                statistics: std::array::from_fn(|s| statistics[s][index]),
            });

            if self.buffer.len() == BATCH_SIZE {
                self.write_buffer()?;
            }
        }

        Ok(())
    }

    /// Also accepts an already-produced batch of AverageRows.
    pub fn write_batch(
        &mut self,
        rows: impl IntoIterator<Item = AverageRow>,
    ) -> Result<(), OutputError> {
        for row in rows {
            self.push(row)?;
        }
        Ok(())
    }

    /// Write buffered rows as an Arrow batch and clear them after a successful write.
    fn write_buffer(&mut self) -> Result<(), OutputError> {
        if self.buffer.is_empty() {
            return Ok(());
        }

        let batch = make_continuous_batch(&self.buffer, &self.path)?;

        self.writer.write(&batch).map_err(|source| {
            OutputError::ParquetWrite {
                path: self.path.clone(),
                source,
            }
        })?;

        self.buffer.clear();
        Ok(())
    }

    /// Flush remaining fill rows and close the Parquet writer, including its footer.
    pub fn finish(mut self) -> Result<(), OutputError> {
        self.write_buffer()?;

        self.writer.close().map_err(|source| {
            OutputError::ParquetWrite {
                path: self.path.clone(),
                source,
            }
        })?;

        Ok(())
    }
}


/// Convert a bounded set of map entries into typed columns.
fn make_event_batch(rows: &[(&EventKey, &u64)], path: &PathBuf) -> Result<RecordBatch, OutputError> {
    RecordBatch::try_from_iter(vec![
        ("run_id", Arc::new(UInt32Array::from_iter_values(
            rows.iter().map(|(k, _)| k.run_id),
        )) as ArrayRef),
        ("bin", Arc::new(UInt64Array::from_iter_values(
            rows.iter().map(|(k, _)| k.bin),
        )) as ArrayRef),
        ("event_type", Arc::new(StringArray::from_iter_values(
            rows.iter().map(|(k, _)| k.event_type.get_name()),
        )) as ArrayRef),
        ("ground_excited", Arc::new(UInt8Array::from_iter_values(
            rows.iter().map(|(k, _)| k.ground_excited),
        )) as ArrayRef),
        ("place_1", Arc::new(UInt64Array::from_iter_values(
            rows.iter().map(|(k, _)| k.place_1 as u64),
        )) as ArrayRef),
        ("place_2", Arc::new(UInt64Array::from_iter_values(
            rows.iter().map(|(k, _)| k.place_2 as u64),
        )) as ArrayRef),
        ("count", Arc::new(UInt64Array::from_iter_values(
            rows.iter().map(|(_, count)| **count),
        )) as ArrayRef),
    ]).map_err(|source| OutputError::ArrowWrite { path: path.clone(), source } )
}
/// Parquet writer for per-repetition event counts grouped by bin, type, state, and site family.
pub struct EventCountWriter {
    /// Destination retained for contextual write errors.
    path: PathBuf,
    /// Arrow-backed writer storing event counts and bin metadata.
    writer: ArrowWriter<File>,
}

impl EventCountWriter {
    /// Create or replace an event-count Parquet file with bin and repetition metadata.
    ///
    /// The bin width must be positive and finite, and repetitions must be nonzero.
    /// `first_bin` and `last_bin` describe the inclusive output interval; callers
    /// supply its ordering. Unit strings are stored without converting values.
    pub fn create(
        path: PathBuf,
        bin_width: f64,
        time_unit: &str,
        first_bin: u64, 
        last_bin: u64,
        repetitions: usize,
    ) -> Result<Self, OutputError> {
        if !bin_width.is_finite() || bin_width <= 0.0 || repetitions == 0 {
            return Err(OutputError::InvalidData { message: "invalid bin width or repetition count".into() });
        }
        
        // Empty typed columns establish the schema before any events exist.
        let mut template = make_event_batch(&[], &path)?;
        template.schema_metadata_mut()
            .insert("bin_width", bin_width.to_string());
        template.schema_metadata_mut()
            .insert("first_bin", first_bin.to_string());
        template.schema_metadata_mut()
            .insert("last_bin", last_bin.to_string());
        template.schema_metadata_mut()
            .insert("time_unit", time_unit.to_owned());
        template.schema_metadata_mut()
            .insert("repetitions", repetitions.to_string());

        let properties = WriterProperties::builder()
            .set_compression(Compression::ZSTD(Default::default()))
            .set_max_row_group_bytes(Some(64 * 1024 * 1024))
            .set_max_row_group_row_count(Some(1_000_000))
            .build();

        let file = File::create(&path).map_err(|source| OutputError::Open { path: path.clone(), source })?;
        let writer = ArrowWriter::try_new(
            file,
            template.schema(),
            Some(properties),
        ).map_err(|source| OutputError::ParquetWrite { path: path.clone(), source })?;

        Ok(Self {path: path.clone(), writer })
    }

    /// Write one repetition without sorting or copying the entire map.
    pub fn write_repetition(&mut self, counts: &EventCounts) -> Result<(), OutputError> {
        let mut entries = counts.iter();

        loop {
            let rows: Vec<_> = entries.by_ref().take(BATCH_SIZE).collect();
            if rows.is_empty() {
                break;
            }
            let batch = make_event_batch(&rows, &self.path)?;

            self.writer.write(&batch).map_err(|source|
                OutputError::ParquetWrite { path: self.path.clone(), source })?;
        }

        // Finish this repetition's row group and release buffered row data.
        self.writer.flush().map_err(|source|OutputError::ParquetWrite { path: self.path.clone(), source })
    }

    /// Close the event-count Parquet writer and write its required footer.
    pub fn finish(self) -> Result<(), OutputError> {
        self.writer.close().map_err(|source| OutputError::ParquetWrite { path: self.path.clone(), source })?;
        Ok(())
    }
}



