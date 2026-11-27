// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

use std::{
    fs::File, 
    io::{BufWriter, BufReader, Write}, 
    path::PathBuf,
};
use bincode::{Decode, Encode};
use zstd::stream::{read::Decoder, write::Encoder};
use crate::errors::OutputError;
use common::constants::{time::TimeUnit, temperature::TemperatureUnit};

/// Buffered bincode record writer inside a single Zstandard-compressed stream.
///
/// The stream contains time and temperature headers, record-vector batches,
/// and an empty-vector terminator. Call `finish` to complete the stream.
pub struct MeasurementWriter<T> {
    /// File path retained for contextual stream errors.
    path: PathBuf,
    /// Zstandard encoder around a buffered output file.
    encoder: Encoder<'static, BufWriter<File>>,
    /// Vector containing data to be written to file
    measurements: Vec<T>
}

impl<T: Encode> MeasurementWriter<T> {
    /// Create or replace a compressed stream and write its time and temperature headers.
    ///
    /// `batch` requests the initial record-buffer capacity. The parent directory
    /// must exist. Unit labels describe the records and do not convert values.
    pub fn create(
        path: PathBuf,
        batch: usize,
        time_units: &TimeUnit,
        temp_units: TemperatureUnit,
    ) -> Result<Self, OutputError> {
        

        let file = BufWriter::new(
            File::create(path.clone())
            .map_err(|source| 
                OutputError::Open {path: path.clone(), source })?);

        let mut encoder = zstd::stream::write::Encoder::new(
            file, 3)
            .map_err(|source| OutputError::Open { path: path.clone(), source })?;
        
        bincode::encode_into_std_write(
            time_units, 
            &mut encoder, 
            bincode::config::standard()
        )
        .map_err(|source| 
            OutputError::Write { path: path.clone(), source })?;
        
        bincode::encode_into_std_write(
            temp_units, 
            &mut encoder, 
            bincode::config::standard()
        )
        .map_err(|source| 
             OutputError::Write { path: path.clone(), source })?;

        let measurements: Vec<T> = Vec::with_capacity(batch);
        Ok(Self {path, encoder, measurements })
    }

    /// Encode a nonempty buffered batch and clear the buffer after a successful write.
    fn write_batch(&mut self,) -> Result<(), OutputError> {
        // Empty batches are reserved for the end marker.
        if !self.measurements.is_empty() {
            bincode::encode_into_std_write(
                &self.measurements,
                &mut self.encoder,
                bincode::config::standard(),
            ).map_err(|source| 
            OutputError::Write { path: self.path.clone(), source })?;
        }
        self.measurements.clear();
        Ok(())
    }
    /// Append a record, writing the existing batch first when the buffer is full.
    pub fn push(&mut self, measurement: T) -> Result<(), OutputError> {

        if self.measurements.len() == self.measurements.capacity(){
            self.write_batch()?;
        }
        self.measurements.push(measurement);
        Ok(())
    }

    /// Write remaining records and the empty end marker, finalize compression, and flush the file.
    pub fn finish(mut self) -> Result<(), OutputError> {
        self.write_batch()?;
        let end_marker: &[T] = &[];

        bincode::encode_into_std_write(
            end_marker,
            &mut self.encoder,
            bincode::config::standard(),
        ).map_err(|source| 
            OutputError::Write { path: self.path.clone(), source })?;

        let mut file = self.encoder.finish().map_err(|source| 
            OutputError::Finish { path: self.path.clone(), source })?;
        file.flush().map_err(|source| 
            OutputError::Finish { path: self.path.clone(), source })?;
        Ok(())
    }
}

/// Lazy reader for unit headers and bincode record batches in a Zstandard stream.
pub struct MeasurementReader<T> {
   
    /// File path retained for contextual stream errors.
    path: PathBuf,
    /// Zstandard decoder around a buffered input file.
    decoder: Decoder<'static, BufReader<File>>,
    /// Time units
    pub time_units: TimeUnit,
    /// temperature units
    pub temp_units: TemperatureUnit,
    /// Whether end-of-file or an unrecoverable error has been observed.
    pub finished: bool,
    /// Batch of currently read in data
    pub batch: Vec<T>,
}
impl<T: Decode<()>> MeasurementReader<T> {
    /// Open a compressed stream and decode its time and temperature headers.
    ///
    /// The record type must match the payload written to the file. Record batches
    /// are loaded lazily by [`Self::next_record`].
    pub fn create( path: PathBuf,) -> Result<Self, OutputError> {
        
       let file = File::open(&path).map_err(|source| OutputError::Read {
            path: path.clone(),
            source,
        })?;

        let mut decoder =
            Decoder::new(file).map_err(|source| OutputError::Read {
                path: path.clone(),
                source,
            })?;

       // Decode the headers in exactly the order they were written.
        let time_units: TimeUnit = bincode::decode_from_std_read(
            &mut decoder,
            bincode::config::standard(),
        )
        .map_err(|source| OutputError::Decode {
            path: path.clone(),
            source,
        })?;

        let temp_units: TemperatureUnit = bincode::decode_from_std_read(
            &mut decoder,
            bincode::config::standard(),
        )
        .map_err(|source| OutputError::Decode {
            path: path.clone(),
            source,
        })?;

        Ok(Self {
            path,
            decoder,
            time_units,
            temp_units,
            finished: false,
            batch: Vec::new(),
        })

    }
    /// Return the next record, loading batches as needed until the empty end marker.
    ///
    /// Returns `None` after completion. Malformed or truncated batches return a
    /// decode error and mark the reader finished; subsequent calls return `None`.
    pub fn next_record(&mut self) -> Result<Option<T>, OutputError> {
        loop {
            if !self.batch.is_empty() {
                return Ok(Some(self.batch.remove(0)));
            }

            if self.finished {
                return Ok(None);
            }

            let batch: Vec<T> = bincode::decode_from_std_read(
                &mut self.decoder,
                bincode::config::standard(),
            )
            .map_err(|source| {
                self.finished = true;
                OutputError::Decode {
                    path: self.path.clone(),
                    source,
                }
            })?;

            if batch.is_empty() {
                self.finished = true;
                return Ok(None);
            }

            self.batch = batch;
        }
    }
    /// Report whether the reader is finished and has no buffered records left.
    pub fn is_finished(&self) -> bool {
        self.finished && self.batch.is_empty()
    }

    /// Borrow the stored time unit without converting record coordinates.
    pub fn time_units(&self) -> &TimeUnit {
        &self.time_units
    }

    /// Return the stored temperature unit without converting record values.
    pub fn temp_units(&self) -> TemperatureUnit {
        self.temp_units
    }

}




