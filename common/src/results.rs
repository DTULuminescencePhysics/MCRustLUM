// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only


use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use crate::numeric::Numeric;
use crate::numeric::{TimeFloat,Float};
use crate::place_ids::PlaceId;

/// Holds either the ground or excited state 
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
pub enum ElectronicState {
    /// Lower-energy trap state.
    Ground,
    /// Thermally populated excited trap state.
    Excited,
}
impl ElectronicState {
    /// Encode ground as zero and excited as one in the requested numeric type.
    fn return_integer<T: Numeric>(&self) -> T {
        match self {
            ElectronicState::Ground => T::zero(), 
            ElectronicState::Excited => T::one(),
        }
    }
}

/// Discrete state change produced by one kinetic Monte Carlo event.
///
/// Site identifiers refer to the trap and hole collections belonging to the
/// same spatial realisation. Delocalised release is represented separately
/// until its recombination or retrapping destination has been sampled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
pub enum Event {
    /// An electron tunnels directly from a trap to a hole centre.
    LocalisedRecombination {
        /// Initially occupied electron trap.
        source: PlaceId,
        /// Hole centre consumed by recombination.
        hole: PlaceId,
        /// Trap state from which the electron tunnelled.
        state: ElectronicState,
    },
    /// An electron tunnels directly between two localised traps.
    LocalisedRetrapping {
        /// Initially occupied electron trap.
        source: PlaceId,
        /// Initially empty trap that receives the electron.
        destination: PlaceId,
        /// Trap state from which the electron tunnelled.
        state: ElectronicState,
    },
    /// An electron is thermally released from a trap into the conduction band.
    Delocalised {
        /// Trap that released the electron.
        source: PlaceId,
        /// Trap state from which the electron was released.
        state: ElectronicState,
    },
    /// A conduction-band electron recombines at a hole centre.
    DelocalisedRecombination {
        /// Trap from which the electron entered the conduction band.
        source: PlaceId,
        /// Hole centre consumed by recombination.
        hole: PlaceId,
        /// Original ground or excited state of the released electron.
        state: ElectronicState,
    },
    /// A conduction-band electron is captured by an empty trap.
    DelocalisedRetrapping {
        /// Trap from which the electron entered the conduction band.
        source: PlaceId,
        /// Empty trap that captures the electron.
        destination: PlaceId,
        /// Original ground or excited state of the released electron.
        state: ElectronicState,
    },
    /// Filling chosen but no outcomes picked yet
    FillingSelect,
    /// Normal filling process where new trap and hole are added to the system
    FillingStandard{
        /// Destination identifier stored by the current filling branch.
        ///
        /// This is a trap ID for ordinary filling. The filling-time
        /// recombination branch currently stores its consumed hole ID here.
        trap: PlaceId,
        /// Newly activated hole site selected by the filling model.
        hole: PlaceId,
    },
    /// Filling process where a hole and trap are lost from the system 
    FillingLoss{
        /// Id of the trap lost from the system
        trap: PlaceId,
        /// Newly deactivated hole site selected by the filling model.
        hole: PlaceId,
    },
    /// Filling process where a hole is lost and a hole is gained
    FillingHoleOnly{
        /// Newly deactivated hole site selected by the filling model.
        hole_lost: PlaceId,
        /// Newly activated hole site selected by the filling model.
        hole_gain: PlaceId
    },
    /// Filling process where a trap is lost and a trap is gained
    FillingTrapOnly{
        /// Newly deactivated trap site selected by the filling model.
        trap_lost: PlaceId,
        /// Newly activated trap site selected by the filling model.
        trap_gain: PlaceId
    },
    /// Profile boundary or initial sample with no charge-transfer event.
    None,
}
impl Event {
    /// Gets the PlaceIds of an event which 
    pub fn get_place_ids(&self) -> (Option< PlaceId>, Option<PlaceId>, Option<PlaceId>, Option<PlaceId> ) 
    {
        match self {
            Event::LocalisedRecombination { source, hole, ..}
            | Event::DelocalisedRecombination { source, hole, .. } => {
                (Some(*source), None, Some(*hole), None)
            },
            Event::LocalisedRetrapping { source , destination, .. } 
            | Event::DelocalisedRetrapping { source, destination, .. } => {
                (Some(*source), Some(*destination), None, None)

            },
            Event::FillingStandard { trap, hole }
            | Event::FillingLoss { trap, hole } => {
                (Some(*trap), None, Some(*hole), None)
                
            },

            Event::FillingTrapOnly { trap_lost, trap_gain } =>{
                (Some(*trap_lost), Some(*trap_gain), None, None)
            },
            Event::FillingHoleOnly { hole_lost, hole_gain } => {
                (None, None, Some(*hole_lost), Some(*hole_gain))
            },
            _ => {
                (None, None, None, None)
            }
        }

    }

}

/// Serializable snapshot emitted after a profile step or physical event.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
pub struct RecordedEvent {
    /// Profile time in the unit recorded by the containing stream or table.
    pub time: TimeFloat,
    /// Fraction of traps occupied by electrons after the event.
    pub fill: Float,
    /// Profile temperature in kelvin after the event.
    pub temperature: Float,
    /// Physical transition applied at this time, or [`Event::None`] at a boundary.
    pub event: Event,
    /// Number of the type of first trap (if any) in the event
    pub place_1: usize,
    /// Number of the type of second trap (if any) in the event
    pub place_2: usize,
   

}
/// Use the supplied site-family index, or zero when no index was supplied.
fn place_helper(place: Option<usize>) -> usize {
    match place {
        Some(place) => place,
        None => 0,
    }
}

impl RecordedEvent {

    /// Creates a new instance of an event to record
    pub fn new(time: TimeFloat, fill: Float, temperature: Float, event: Event, trap_1: Option<usize>, trap_2: Option<usize>, ) -> Self{
        let hole_1: Option<usize> = None;
        let hole_2: Option<usize> = None;
       
        let (place_1, place_2) = match event{
            Event::LocalisedRecombination { ..} => {
                ( place_helper(trap_1), place_helper(hole_1) )
            },
            Event::LocalisedRetrapping { .. }=> {
                ( place_helper(trap_1), place_helper(trap_2) )
            },
            Event::DelocalisedRecombination { .. }=> {
                ( place_helper(trap_1), place_helper(hole_1) )
            },
            Event::DelocalisedRetrapping { .. }=> {
                ( place_helper(trap_1), place_helper(trap_2) )
            },
            Event::FillingStandard { .. } => {
                ( place_helper(trap_1), place_helper(hole_1) )
            },
            Event::FillingLoss { .. }=> {
                ( place_helper(trap_1), place_helper(hole_1) )
            },
            Event::FillingHoleOnly { .. }=> {
                ( place_helper(hole_1), place_helper(hole_2) )
            },
            Event::FillingTrapOnly { .. }=> {
                ( place_helper(trap_1), place_helper(trap_2) )

            },
            Event::None => (0,0),
            _ => unreachable!()
        };
        
        Self { time, fill, temperature, event, place_1 , place_2,}
    }
}

/// Ensemble summary of fill fractions at one union time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
pub struct FillStatistics {
    /// Arithmetic mean across repetitions.
    pub mean: Vec<Float>,
    /// Population standard deviation across repetitions.
    pub pop_standard_deviation: Vec<Float>,
    /// Sample standard deviation across repetitions; NaN for a one-value prefix.
    pub sample_standard_deviation: Vec<Float>,
    /// Linearly interpolated 50th percentile.
    pub median: Vec<Float>,
    /// Linearly interpolated 10th percentile.
    pub quantile_0_1: Vec<Float>,
    /// Linearly interpolated 90th percentile.
    pub quantile_0_9: Vec<Float>,
    /// Linearly interpolated lower quartile.
    pub quantile_0_25: Vec<Float>,
    /// Linearly interpolated upper quartile.
    pub quantile_0_75: Vec<Float>,
}
impl FillStatistics {
    
    /// Summarize cumulative repetition prefixes at each `rolling` checkpoint and at the full length.
    ///
    /// Each output vector has the same checkpoint order. Quantiles use linear
    /// interpolation; the sample standard deviation is NaN for a single value.
    ///
    /// # Panics
    ///
    /// Panics if `rolling` is zero or `values` is empty.
    pub fn from_values(values: &[Float], rolling: usize) -> Self {
        assert!(rolling > 0, "A must be greater than zero");
        assert!(!values.is_empty(), "values must not be empty");

        let mut result = Self {
            mean: Vec::new(),
            pop_standard_deviation: Vec::new(),
            sample_standard_deviation: Vec::new(),
            median: Vec::new(),
            quantile_0_1: Vec::new(),
            quantile_0_9: Vec::new(),
            quantile_0_25: Vec::new(),
            quantile_0_75: Vec::new(),
        };

        // Includes values.len() exactly once, even if N is divisible by A.
        // Checkpoints summarize cumulative prefixes, rather than disjoint windows.
        let endpoints = (rolling..values.len())
            .step_by(rolling)
            .chain(std::iter::once(values.len()));

        for end in endpoints {
            let prefix = &values[..end];
            let n = end as Float;

            let mean = prefix.iter().sum::<Float>() / n;

            let squared_deviations = prefix
                .iter()
                .map(|value| (value - mean).powi(2))
                .sum::<Float>();

            result.mean.push(mean);
            result.pop_standard_deviation
                .push((squared_deviations / n).sqrt());

            result.sample_standard_deviation.push(if end > 1 {
                (squared_deviations / (n - 1.0)).sqrt()
            } else {
                Float::NAN
            });

            let mut sorted = prefix.to_vec();
            sorted.sort_by(|a, b| a.total_cmp(b));

            result.median.push(quantile(&sorted, 0.5));
            result.quantile_0_1.push(quantile(&sorted, 0.1));
            result.quantile_0_9.push(quantile(&sorted, 0.9));
            result.quantile_0_25.push(quantile(&sorted, 0.25));
            result.quantile_0_75.push(quantile(&sorted, 0.75));
        }

        result
    }

}


/// Calculate a linearly interpolated quantile from a non-empty sorted slice.
pub fn quantile(sorted_values: &[Float], probability: Float) -> Float {
    let position = probability * (sorted_values.len() - 1) as Float;
    let lower_index = position.floor() as usize;
    let upper_index = position.ceil() as usize;
    let fraction = position - lower_index as Float;
    sorted_values[lower_index]
        + fraction * (sorted_values[upper_index] - sorted_values[lower_index])
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
/// Time, temperature, and cumulative repetition statistics for one merged trajectory sample.
pub struct AverageRow{
   /// Absolute profile time in seconds.
    pub time: Float,
    /// Profile temperature in kelvin after the event.
    pub temperature: Float, 
    /// Stores the fill statistics 
    pub fill: FillStatistics,
}
impl AverageRow {

    /// Build a summary row without converting the supplied time or temperature.
    ///
    /// `rolling` selects the cumulative repetition checkpoints passed to
    /// [`FillStatistics::from_values`], including the full ensemble. Panics when
    /// `values` is empty or `rolling` is zero.
    pub fn new(time: Float, temperature: Float, values:  &[Float], rolling: usize) -> Self {

        let fill = FillStatistics::from_values(values, rolling);
        Self { time, temperature, fill }
    }

}

/// Discrete state change produced by one kinetic Monte Carlo event.
///
/// Site identifiers refer to the trap and hole collections belonging to the
/// same spatial realisation. Delocalised release is represented separately
/// until its recombination or retrapping destination has been sampled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, bincode::Encode, bincode::Decode, Hash)]
pub enum EventType {
    /// An electron tunnels directly from a trap to a hole centre.
    LocalisedRecombination,
    /// An electron tunnels directly between two localised traps.
    LocalisedRetrapping,
    /// An electron is thermally released from a trap into the conduction band.
    /// A conduction-band electron recombines at a hole centre.
    DelocalisedRecombination,
    /// A conduction-band electron is captured by an empty trap.
    DelocalisedRetrapping,
    /// Normal filling process where new trap and hole are added to the system
    FillingStandard,
    /// Filling process where a hole and trap are lost from the system 
    FillingLoss,
    /// Filling process where a hole is lost and a hole is gained
    FillingHoleOnly,
    /// Filling process where a trap is lost and a trap is gained
    FillingTrapOnly,
}
impl EventType {

    /// Return the stable snake-case event name used in Parquet columns and filters.
    pub fn get_name(&self) -> &'static str {
        match self {
            EventType::LocalisedRecombination => "localised_recombination",
            EventType::LocalisedRetrapping => "localised_retrapping",
            EventType::DelocalisedRecombination => "delocalised_recombination",
            EventType::DelocalisedRetrapping => "delocalised_retrapping",
            EventType::FillingStandard => "filling_standard",
            EventType::FillingLoss => "filling_loss",
            EventType::FillingHoleOnly => "filling_hole_only",
            EventType::FillingTrapOnly => "filling_trap_only",
        }

    }
}

#[derive(Debug, PartialEq, Eq, Hash)]
/// Identity of one event-count group within a repetition and time bin.
pub struct EventKey {
    /// Zero-based repetition identifier.
    pub run_id: u32,
    /// Time-bin index computed by flooring time divided by bin width.
    pub bin: u64,
    /// Completed physical transition category.
    pub event_type: EventType,
    /// Electronic state code: zero for ground, one for excited; filling uses zero.
    pub ground_excited: u8,
    /// First site-family index stored by the event recorder; zero when unspecified.
    pub place_1: usize,
    /// Second site-family index stored by the event recorder; zero when unspecified.
    pub place_2: usize,
}

/// Event counts grouped by repetition, time bin, transition, state, and site family.
pub type EventCounts = HashMap<EventKey, u64>;

/// Increment the count for a completed physical event in its time bin.
///
/// Bins use `floor(record.time / bin_width)` in the record time unit.
/// Callers must supply a positive finite width and a nonnegative finite time
/// whose bin fits in `u64`. Boundary markers and unresolved selections are ignored.
/// Ground and excited states are encoded as zero and one; filling uses zero.
pub fn record_event(counts: &mut EventCounts, run_id: u32, bin_width: TimeFloat, record: &RecordedEvent) {

    let bin = (record.time/bin_width).floor() as u64;
    
    let (ground_excited, event_type,) = match record.event {
        Event::LocalisedRecombination { state, ..} => {
            (
                state.return_integer::<u8>(),
                EventType::LocalisedRecombination,
    
            )
        },
        Event::LocalisedRetrapping { state, .. }=> {
            (
                state.return_integer(),
                EventType::LocalisedRetrapping,
            )
        },
        Event::DelocalisedRecombination { state, .. }=> {
            
            (
                state.return_integer(),
                EventType::DelocalisedRecombination,
            )
        },
        Event::DelocalisedRetrapping {state, .. }=> {
            (
                state.return_integer(),
                EventType::DelocalisedRetrapping,
            )
        },
        Event::FillingStandard { .. } => {
            (
                0_u8,
                EventType::FillingStandard,
            )
        },
        Event::FillingLoss { .. }=> {
            (
                0_u8,
                EventType::FillingLoss,
            )
        },
        Event::FillingHoleOnly { .. }=> {
            (
                0_u8,
                EventType::FillingHoleOnly,
            )
        },
        Event::FillingTrapOnly { .. }=> {
            (
                0_u8,
                EventType::FillingTrapOnly,
            )
        },
        Event::None | Event::FillingSelect | Event::Delocalised { .. } => return,
    };
    
    let key = EventKey {
        run_id: run_id,
        bin: bin,
        event_type: event_type,
        ground_excited: ground_excited,
        place_1: record.place_1,
        place_2: record.place_2,
    };

    *counts.entry(key).or_insert(0) += 1;
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, bincode::Encode, bincode::Decode)]
/// Paired time and temperature control points for a thermal history.
///
/// Coordinates retain their supplied units; unit metadata is stored separately.
/// Construction does not validate lengths, finiteness, or ordering.
pub struct TimeTempProfile {
    /// Time coordinates in the profile time unit, paired with temperature coordinates.
    pub times: Vec<TimeFloat>,
    /// Temperature coordinates paired with times; the record itself carries no unit metadata.
    pub temps: Vec<Float>,
}

impl TimeTempProfile {
    /// Return the number of segments (`times.len() - 1`); requires a non-empty profile.
    pub fn k(&self) -> usize {
        self.times.len()-1
    }
    /// Return the absolute time span between the first and last control points.
    ///
    /// The result uses the profile time unit. Requires a non-empty time vector.
    pub fn age(&self,) -> TimeFloat{
        let i = self.times.len()-1;
        (self.times[0]-self.times[i]).abs()
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
/// Statistical diagnostics stored alongside an accepted thermal history.
///
/// The variant identifies the acceptance method. Bayesian values are log
/// likelihoods; the frequentist value is the combined test p-value.
pub enum AcceptanceInfo {
    /// Independent rejection sampling using the trial log likelihood.
    BayesianRandom {
        /// Gaussian log likelihood of the accepted/trial profile, without normalization constants.
        log_likelihood: Float,
    },
    /// Combined test probability associated with the accepted profile.
    Frequentist {
        /// Combined frequentist p-value used for the 0.05 rejection threshold.
        p_test: Float,
    },
    /// Bayesian walk acceptance with move-specific prior/proposal corrections.
    BayesianWalk {
        /// Gaussian log likelihood of the accepted/trial profile, without normalization constants.
        log_likelihood: Float,
        /// Reserved for a future calculation; currently written as 0.0.
        log_posterior: Float,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize, bincode::Encode, bincode::Decode)]
/// A serialized profile paired with the diagnostic values used for its acceptance.
pub struct AcceptedProfile {
    /// Accepted thermal-history payload.
    pub profile: TimeTempProfile,
    /// Acceptance diagnostics stored with this profile.
    pub acceptance: AcceptanceInfo,
}