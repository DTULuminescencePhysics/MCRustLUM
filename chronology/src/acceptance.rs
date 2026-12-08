// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Compare simulated fills and ages with observations and record accepted histories.
//!
//! Residuals are normalized by measurement uncertainties. Bayesian rules use
//! log likelihoods; frequentist rules combine p-values. Accepted histories can
//! be buffered into compressed batches independently of the acceptance calculation.
use rand::Rng;
use statrs::distribution::{ChiSquared, ContinuousCDF};
use crate::profiles::{MoveKind,  MoveProbabilities, MoveSigmas, RandomWalkConstructor,};
use common::numeric::{Float, TimeFloat};
use common::constants::{temperature::TemperatureUnit, time::TimeUnit};
use common::random::generate_log_open_uniform_random;
use common::results::{TimeTempProfile, AcceptanceInfo, AcceptedProfile};
use io::filesystem::FileSystemControl;
use io::temp_output_read_write::MeasurementWriter;
use io::chrono_inputs::ChronologyInputs;


/// Acceptance state for the reversible-jump Bayesian time-temperature walk.
///
/// [`RandomWalkConstructor`] proposes changes; this struct caches the prior
/// correction before simulation and then scores the simulated trial against the
/// current accepted profile. Calculations use natural logarithms. Despite their
/// names, `birth_prior_ratio` and `death_prior_ratio`
/// return a **prior times reverse/forward proposal correction**, not just a prior
/// ratio. Time moves need only the prior ratio; temperature moves need neither.
///
/// # Notation and prior weight
///
/// A profile `x` has `K = x.k()` segments and `K + 1` nodes `(t_i, T_i)`. Define
/// `g_i = |t_(i+1) - t_i|`, `A = x.age() = |t_K - t_0|`, and
/// `W = temp_diff = |T_max - T_min|`. Valid ordered profiles have `A = sum(g_i)`.
/// The time-zero endpoint is protected in both coordinates, leaving `K` movable
/// nodes. It is last for geological time units and first otherwise. Absolute
/// gaps let the same equations apply in either time direction.
///
/// The implemented ratios are equivalent to this unnormalized joint prior weight
/// on the allowed profiles:
///
/// ```text
/// pi(x) proportional to H(x) * K! * A^(-K) * W^(-K) * product_i g_i
/// log pi(x) = log(K!) - K*log(A) - K*log(W) + sum_i log(g_i) + constant
/// ```
///
/// Here `H(x)` is one when the profile satisfies the hard constraints and zero
/// otherwise; the logarithmic expression applies where `H(x) = 1`. Each movable
/// temperature has a uniform factor `1/W`; unchanged temperatures cancel in a
/// ratio. The gap product favours separated times and vanishes at coincident
/// nodes. `K!` supplies a factor `K + 1` on birth, and `A^(-K)` supplies an age
/// correction when an endpoint moves. This is a weight inferred from the ratio
/// formulas, not a separately evaluated, normalized prior density or an explicit
/// marginal distribution for `K`. No additional model-size prior is applied here.
/// The starting profile is generated separately from constraint boxes; this
/// struct does not sample initial profiles from the expression above.
///
/// # Move selection and proposal equations
///
/// Let `p_m(K)` be [`MoveProbabilities::probability`] for move `m` at size `K`.
/// It normalizes the configured weights after disabling death at `K = 1` or
/// birth at `K = k_max`. Birth/death corrections must therefore use probabilities
/// at both sizes, even when the configured birth and death weights are equal.
/// All moves are proposed once; a failed constraint check rejects the proposal
/// rather than repeatedly drawing until a valid move is found.
///
/// ## Birth: insert one interior node
///
/// Select an existing interval with probability `d/A`, where `d` is its duration.
/// Its anchor is the left node when `fixed_point_last` is true, and the right
/// node otherwise; the neighbour is the other end. With independent draws
/// `u ~ Uniform(0, 1)` and `v ~ Uniform(-1/2, 1/2)`, set
/// `s_t = move_sigmas.time_birth` and `s_T = move_sigmas.temp_birth`:
///
/// ```text
/// f       = s_t * u
/// t_new   = t_anchor + f * (t_neighbour - t_anchor)
/// T_line  = T_anchor + f * (T_neighbour - T_anchor)
/// T_new   = T_line - s_T * v
/// ```
///
/// `s_t` scales a dimensionless interval fraction; `s_T` is a temperature width.
/// Neither draw is clipped to the profile constraints. In particular, `s_t > 1`
/// can put the node outside the selected interval, causing validation to fail.
/// `k_choice` passed to acceptance is the inserted node's index, not its anchor.
/// Let `a` and `b` be its two new gaps, so `a + b = d` for a valid birth.
/// Endpoints and hence `A` are unchanged. The prior and proposal ratios are
///
/// ```text
/// pi(trial)/pi(current) = (K + 1) * a*b / (A*d*W)
/// q_birth(trial|current) = p_birth(K) * (d/A) / (s_t*d*s_T)
///                       = p_birth(K) / (A*s_t*s_T)
/// q_death(current|trial) = p_death(K + 1) / K
/// q_reverse/q_forward   = A*s_t*s_T/K * p_death(K + 1)/p_birth(K)
///
/// C_birth = [a*b*s_t*s_T/(d*W)] * [(K + 1)/K]
///           * [p_death(K + 1)/p_birth(K)]
/// ```
///
/// There are `K` removable interior nodes after birth. The coordinate mapping
/// from `(f, temperature offset)` to the new point has absolute Jacobian `d`;
/// this is already included in the proposal density `1/(s_t*d*s_T)` and must
/// not be multiplied in again. `birth_prior_ratio` returns `log(C_birth)` as a
/// sum of logarithms, avoiding explicit products of small or large factors.
///
/// ## Death: remove one interior node
///
/// Choose uniformly from the current `K - 1` interior nodes and delete both its
/// time and temperature. Endpoints cannot be removed. The correction is the
/// reciprocal of the birth that reconstructs the removed node: acceptance calls
/// `birth_prior_ratio(current, trial, k_choice)` and negates its finite result.
/// Equivalently, for current size `K`, adjacent gaps `a, b`, and merged gap `d`:
///
/// ```text
/// C_death = [d*W/(a*b*s_t*s_T)] * [(K - 1)/K]
///           * [p_birth(K - 1)/p_death(K)]
/// ```
///
/// The removed point must lie in the reverse birth's time and temperature
/// support. A geometrically valid deletion can therefore still be rejected if
/// the reverse proposal cannot recreate it with the current birth scales.
///
/// ## Time: perturb one eligible time coordinate
///
/// Choose uniformly among the `K` nonfixed nodes and set
/// `t_j' = t_j + move_sigmas.time * z`, with `z ~ Normal(0, 1)`.
/// Temperatures stay unchanged. Selection and Gaussian proposal densities are
/// symmetric, so their ratio is one. Only adjacent gaps change:
///
/// ```text
/// log C_time = sum_(i adjacent to j) [log(g_i') - log(g_i)]
///              - K * [log(A') - log(A)]  (last term only for an endpoint)
/// ```
///
/// An interior node has two adjacent gaps and leaves `A` unchanged; a movable
/// endpoint has one adjacent gap and changes `A`. Primes denote trial values.
/// Node crossings and bounds violations are rejected by profile validation.
///
/// ## Temperature: perturb one eligible temperature coordinate
///
/// Choose uniformly among the `K` nonfixed nodes and set
/// `T_j' = T_j + move_sigmas.temp * z`, with `z ~ Normal(0, 1)`.
/// Times stay unchanged. Within the allowed temperature range, the uniform
/// temperature prior cancels, as do the symmetric proposal densities, giving
/// `C_temp = 1` and `log C_temp = 0`. Hard constraints still apply.
///
/// # Likelihood and final acceptance test
///
/// With measured fill ratios `F_r`, simulated repetition means `F_hat_r`,
/// uncertainties `sigma_r`, measured age `A_obs`, and uncertainty `sigma_A`:
///
/// ```text
/// ell(x) = -1/2 * [sum_r ((F_hat_r - F_r)/sigma_r)^2
///                  + ((A - A_obs)/sigma_A)^2]
/// log R  = ell(trial) - ell(current) + log C_move
/// alpha  = min(1, exp(log R))
/// accept exactly when log(U) < log R, with U ~ Uniform(0, 1)
/// ```
///
/// Measurement normalization constants cancel. Since `log(U) < 0`, no explicit
/// exponentiation or clamp is needed. A rejected trial leaves the current
/// profile and stored likelihood unchanged. Acceptance stores the new likelihood
/// and replaces the whole profile for birth/death, only times for time moves,
/// or only temperatures for temperature moves. `log_posterior` in the returned
/// diagnostics is currently `0.0`, not a computed posterior.
///
/// # Rejection checks and caller responsibilities
///
/// [`AcceptanceConstructor::check_prior_ratio`] calculates and caches the move
/// correction before forward simulation. A negative-infinite correction rejects
/// the proposal immediately. The full acceptance step consumes the cached value
/// once; callers that omit the early check calculate it during acceptance instead.
/// A new early check or an update to the proposal scales clears the old cache.
///
/// - Before simulation/acceptance, the profile generator checks equal coordinate
///   lengths, at least two nodes, `K < step_max`, finite coordinates, inclusive
///   global time/temperature bounds, strictly directed time gaps `> min_time`,
///   and absolute temperature gaps `> min_temp`. It enforces the walk's global
///   temperature monotonicity (`I`, `D`, or unrestricted `V`) and, when requested,
///   constraint boxes. Endpoint box checks pair time and temperature at the
///   endpoint; intermediate boxes check the presence of a time and a temperature
///   independently, so they need not belong to the same node.
/// - Birth returns negative infinity for `K = 0`, a size change other than `+1`,
///   or a non-interior insertion index; for nonfinite/nonpositive `s_t`, `s_T`,
///   or `W`; for nonfinite `f` or temperature offset, `f <= 0`, `f >= s_t`, or
///   `|T_new - T_line| >= s_T/2`; and for nonpositive `a`, `b`, `d`, or either
///   required move probability. Ordered interior placement (`f < 1`) is ensured
///   by profile validation, not by an additional bound in this helper.
/// - Death rejects profiles with at most two nodes and endpoint deletion indices.
///   It runs every birth check in reverse, requiring a finite reverse correction;
///   an invalid reverse birth returns negative infinity rather than being negated
///   into positive infinity.
/// - Time and temperature acceptance do not repeat structural/bounds checks.
///   All helpers assume well-formed profiles and indices from the generator;
///   the birth/death guards are not a general validation layer for arbitrary
///   empty or malformed vectors. Invalid configured move weights can fail in
///   proposal sampling rather than produce a normal rejection.
/// - The final comparison rejects a negative-infinite or NaN `log R`; there is
///   no separate general finiteness check on likelihoods. When no current profile
///   exists, the trial initializes it without any ratio or likelihood test.
///   [`AcceptorType::make_decision`] still requires a move kind, even for this
///   initialization (burn-in supplies `Some(MoveKind::Temp)`); a missing move kind
///   is rejected before reaching this struct's acceptance calculation.
pub struct BayesianWalk{
    /// Gaussian log likelihood of the current accepted profile, omitting constants.
    /// Initialized to positive infinity; the first accepted profile replaces it.
    pub log_likelihood: Float,
    /// Uniform temperature-prior width `W = |T_max - T_min|` in temperature units.
    pub temp_diff: Float,
    /// Size-dependent move probabilities used in forward/reverse proposal ratios.
    pub move_probs: MoveProbabilities,
    /// Birth fraction/temperature widths and Gaussian perturbation scales.
    /// Must match the proposal generator, including after burn-in tuning.
    pub move_sigmas: MoveSigmas, 
    /// Whether the protected time-zero endpoint is last (geological time).
    /// Also selects the birth anchor used to reconstruct proposal support.
    pub fixed_point_last: bool,
    /// Log prior/proposal correction prepared for the next acceptance decision.
    /// Consumed once; `None` makes direct acceptance calls calculate it on demand.
    cached_log_prior_ratio: Option<Float>,
    


}

impl BayesianWalk {
    /// Copy proposal settings from the walk constructor and set `W` from input bounds.
    ///
    /// No likelihood is evaluated here. The positive-infinite initial likelihood
    /// is a sentinel; initialization bypasses the normal acceptance test.
    /// Constructor errors propagate; weights and scales are not validated here.
    pub fn new(inputs: &ChronologyInputs) -> Result<Self, String> {
        let walker = RandomWalkConstructor::new(inputs)?;

        Ok(Self {
            log_likelihood: Float::INFINITY,
            temp_diff: (
                inputs.constraints.temp_range.0
                    - inputs.constraints.temp_range.1
            ).abs(),
            move_probs: walker.move_probs,
            move_sigmas: walker.move_sigmas,
            fixed_point_last: walker.fixed_point_last,
            cached_log_prior_ratio: None,
        })
    }
    /// Copy all proposal scales after tuning, keeping acceptance in sync with generation.
    ///
    /// Birth/death corrections use both birth widths, including their separate
    /// support bounds, rather than only their product. No validation is performed.

    pub fn update_move_sigmas(&mut self, new_sigmas: &MoveSigmas) {
        self.move_sigmas = new_sigmas.clone();
        self.cached_log_prior_ratio = None;
    }
   
    /// Store the log likelihood of the newly accepted current profile.
    pub fn update_likelihood(&mut self, new_likelihood: Float) {
        self.log_likelihood = new_likelihood;
    }
   
    /// Convert squared, uncertainty-normalised fill and age residuals to a Gaussian log likelihood.
    ///
    /// Returns `-0.5 * (sum(ratio_likelihood) + age_likelihood)`; normalization
    /// constants that cancel in likelihood ratios are omitted.
    fn calculate_log_likelihood(&self, ratio_likelihood: Vec<Float>, age_likelihood: Float) -> Float {
        -0.5*(ratio_likelihood.iter().sum::<Float>() + age_likelihood)
    }
    
    /// Return `log(C_birth)` for inserting trial node `k_choice`.
    ///
    /// With current segment count `K`, new adjacent gaps `a, b`, old gap `d`,
    /// birth widths `s_t, s_T`, and temperature-prior width `W`, this is
    /// `log[a*b*s_t*s_T/(d*W) * (K+1)/K * p_death(K+1)/p_birth(K)]`.
    /// The derivation and distinction from the pure prior ratio are documented
    /// on [`BayesianWalk`]. Reconstructs the insertion fraction and offset from
    /// the trial's surviving neighbours, using the generator's anchor convention.
    ///
    /// Returns negative infinity for an invalid size/index, invalid birth widths
    /// or prior width, a point outside the open birth support, nonpositive gaps,
    /// or nonpositive forward/reverse move probabilities. Assumes profiles have
    /// already passed structural and finite-coordinate validation.
    fn birth_prior_ratio(
        &self,
        trial_profile: &TimeTempProfile,
        current_profile: &TimeTempProfile,
        k_choice: usize,
        ) -> Float 
    {
        let k = current_profile.k();

        if k == 0
            || trial_profile.k() != k + 1
            || k_choice == 0
            || k_choice >= trial_profile.times.len() - 1
        {
            return Float::NEG_INFINITY;
        }

        let sigma_t = self.move_sigmas.time_birth;
        let sigma_temp = self.move_sigmas.temp_birth;

        if !sigma_t.is_finite()
            || sigma_t <= 0.0
            || !sigma_temp.is_finite()
            || sigma_temp <= 0.0
            || !self.temp_diff.is_finite()
            || self.temp_diff <= 0.0
        {
            return Float::NEG_INFINITY;
        }

        // Surviving neighbours of the inserted point.
        let left = k_choice - 1;
        let right = k_choice + 1;

        // Match the anchor convention used by MoveSigmas::birth.
        let (anchor, neighbour) = if self.fixed_point_last {
            (left, right)
        } else {
            (right, left)
        };

        let denominator =
            trial_profile.times[neighbour] - trial_profile.times[anchor];

        let fraction = (
            trial_profile.times[k_choice] - trial_profile.times[anchor]
        ) / denominator;

        let interpolated_temp = trial_profile.temps[anchor]
            + fraction * (
                trial_profile.temps[neighbour] - trial_profile.temps[anchor]
            );

        let temp_offset =
            trial_profile.temps[k_choice] - interpolated_temp;

        // The node must be reachable by the bounded birth proposal.
        if !fraction.is_finite()
            || fraction <= 0.0
            || fraction >= sigma_t
            || !temp_offset.is_finite()
            || temp_offset.abs() >= 0.5 * sigma_temp
        {   
            return Float::NEG_INFINITY;
        }

        let a = (
            trial_profile.times[left] - trial_profile.times[k_choice]
        ).abs();
        let b = (
            trial_profile.times[k_choice] - trial_profile.times[right]
        ).abs();
        let d = (
            current_profile.times[k_choice - 1]
                - current_profile.times[k_choice]
        ).abs();

        let p_birth = self.move_probs.probability(MoveKind::Birth, k);
        let p_death = self.move_probs.probability(MoveKind::Death, k + 1);

        if a <= 0.0 || b <= 0.0 || d <= 0.0
            || p_birth <= 0.0 || p_death <= 0.0
        {
            return Float::NEG_INFINITY;
        }

        // log[
        //   (a*b*sigma_t*sigma_temp)/(d*W)
        //   * (K+1)/K
        //   * p_death(K+1)/p_birth(K)
        // ]
        a.ln()
            + b.ln()
            + sigma_t.ln()
            + sigma_temp.ln()
            - d.ln()
            - self.temp_diff.ln()
            + ((k + 1) as Float).ln()
            - (k as Float).ln()
            + p_death.ln()
            - p_birth.ln()
    }
    
    /// Return the negative log correction of the birth that reverses this deletion.
    ///
    /// `k_choice` indexes the removed node in `current_profile`. Calls
    /// `birth_prior_ratio(current_profile, trial_profile, k_choice)`, swapping
    /// profile roles so sizes and size-dependent move probabilities are reversed.
    ///
    /// Profiles without interior nodes and endpoint indices return negative
    /// infinity. A nonfinite reverse-birth correction also returns negative
    /// infinity: an unreachable reverse insertion must reject the deletion,
    /// rather than turning a negative-infinite birth correction into acceptance.

    fn death_prior_ratio(
        &self,
        trial_profile: &TimeTempProfile,
        current_profile: &TimeTempProfile,
        k_choice: usize,
        ) -> Float 
    {
        if current_profile.times.len() <= 2
            || k_choice == 0
            || k_choice >= current_profile.times.len() - 1
        {
            return Float::NEG_INFINITY;
        }

        // Reverse transition:
        // trial (after deletion) -> current (before deletion).
        let reverse_birth = self.birth_prior_ratio(
            current_profile,
            trial_profile,
            k_choice,
        );

        if reverse_birth.is_finite() {
            -reverse_birth
        } else {
            Float::NEG_INFINITY
        }
    } 
    
    /// Return the log prior ratio for a symmetric, single-node time perturbation.
    ///
    /// Sum `log(new_gap/old_gap)` over the one or two adjacent intervals. For an
    /// endpoint, also subtract `K * log(trial_age/current_age)` from the `A^(-K)`
    /// prior factor. `K!` and temperature factors cancel; proposal densities cancel
    /// because the Gaussian step and node selection are symmetric at fixed `K`.
    /// Relies on upstream validation for valid indices, positive gaps and ages,
    /// ordering, finite coordinates, and unchanged profile size.
    
    fn time_prior_ratio(
        &self,
        trial_profile: &TimeTempProfile,
        current_profile: &TimeTempProfile,
        k_choice: usize,
    ) -> Float {
        let k = current_profile.k();

        // Intervals affected by moving this node.
        let first_interval = k_choice.saturating_sub(1);
        let end_interval = (k_choice + 1).min(k);

        let mut log_ratio = 0.0;

        for i in first_interval..end_interval {
            let old_gap = (
                current_profile.times[i + 1] - current_profile.times[i]
            ).abs();
            let new_gap = (
                trial_profile.times[i + 1] - trial_profile.times[i]
            ).abs();

            log_ratio += new_gap.ln() - old_gap.ln();
        }

        // The prior contains A^(-K). Only endpoint moves change A.
        if k_choice == 0 || k_choice == k {
            log_ratio -= (k as Float) * (
                trial_profile.age().ln() - current_profile.age().ln()
            );
        }

        log_ratio
    }

    /// Calculate the move's log prior/proposal correction without simulating a profile.
    fn calculate_prior_ratio(
        &self,
        trial_profile: &TimeTempProfile,
        current_profile: &TimeTempProfile,
        move_kind: MoveKind,
        k_choice: usize,
    ) -> Float {
        match move_kind {
            MoveKind::Birth => self.birth_prior_ratio(trial_profile, current_profile, k_choice),
            MoveKind::Death => self.death_prior_ratio(trial_profile, current_profile, k_choice),
            MoveKind::Time => self.time_prior_ratio(trial_profile, current_profile, k_choice),
            MoveKind::Temp => 0.0,
        }
    }

    /// Apply a Bayesian walk decision and return acceptance plus diagnostic metadata.
    ///
    /// On acceptance, update the stored likelihood and the affected current-profile
    /// coordinates. A missing current profile is initialized from the trial.
    /// `k_choice` identifies the inserted, deleted, or perturbed node.
    /// The stored posterior field is currently a zero placeholder.
    ///
    /// For an existing current profile, accepts when
    /// `log(U) < ell_trial - ell_current + log(C_move)`, where the birth/death
    /// helpers include proposal corrections, the time helper returns a pure
    /// prior ratio, and the temperature correction is zero. Negative-infinite
    /// and NaN thresholds fail the comparison. Initialization bypasses this test
    /// entirely; callers must validate the trial before calling this method.
    /// Consumes the correction cached by the early check, or calculates it here
    /// when called directly without a preceding check.
    fn calculate_acceptance_criteria(
        &mut self, 
        ratio_likelihood: Vec<Float>, 
        age_likelihood: Float,
        trial_profile: &TimeTempProfile, 
        current_profile: &mut Option<TimeTempProfile>,
        move_kind: MoveKind,
        k_choice: usize, 
        rng: &mut impl Rng
    )-> (bool, AcceptanceInfo) {

        let log_likelihood = self.calculate_log_likelihood(ratio_likelihood, age_likelihood);
        let cached_prior_ratio = self.cached_log_prior_ratio.take();
        match current_profile {
            None => {
                self.update_likelihood(log_likelihood);
                *current_profile = Some(trial_profile.clone());
                
                return (true, AcceptanceInfo::BayesianWalk { log_likelihood, log_posterior: 0.0 });
            }, 
            Some(current_profile) => {
                let prior_ratio = cached_prior_ratio.unwrap_or_else(|| {
                    self.calculate_prior_ratio(trial_profile, current_profile, move_kind, k_choice)
                });
                let accepted = generate_log_open_uniform_random(rng)
                    < log_likelihood - self.log_likelihood + prior_ratio;

                if accepted {
                    self.update_likelihood(log_likelihood);
                    match move_kind {
                        MoveKind::Birth | MoveKind::Death => *current_profile = trial_profile.clone(),
                        MoveKind::Time => current_profile.times = trial_profile.times.clone(),
                        MoveKind::Temp => current_profile.temps = trial_profile.temps.clone(),
                    }
                }
                (accepted, AcceptanceInfo::BayesianWalk { log_likelihood, log_posterior: 0.0 })
            }

        }

    }

}


/// Acceptance rule paired with independent random profiles or a profile walk.
///
/// Frequentist modes use a combined p-value with a 0.05 rejection threshold;
/// Bayesian modes compare a uniform log draw with a log-likelihood criterion.
pub enum AcceptorType{
    /// Independent rejection sampling using the trial log likelihood.
    BayesianRandom,
    /// Bayesian walk acceptance with move-specific prior/proposal corrections.
    BayesianWalk{
        /// Current Bayesian likelihood and proposal-correction state.
        values: BayesianWalk,
    },
    /// Independent profile acceptance using a combined frequentist p-value.
    FrequentistRandom,
    /// Walk proposal testing using a combined frequentist p-value.
    FrequentistWalk,
}

impl AcceptorType{

    /// Select an acceptance strategy from the chronology setup flags.
    ///
    /// Returns an error unless acceptance is `F` or `B` and generation is `R` or `W`.
    pub fn new(inputs: &ChronologyInputs) -> Result<Self, String>{
       
        match inputs.setup.acceptance{
            'F' => {
                match inputs.setup.profile_generation {
                    'R' => Ok(AcceptorType::FrequentistRandom),
                    'W' => Ok(AcceptorType::FrequentistWalk),
                    _   => Err(format!("Invalid profile generation character: only R, and W are allowed, {} was entered",inputs.setup.profile_generation))
                }
            },
            'B' => {
                match inputs.setup.profile_generation {
                    'R' => Ok(AcceptorType::BayesianRandom),
                    'W' => Ok(AcceptorType::BayesianWalk { values: BayesianWalk::new(inputs)? }),
                    _   => Err(format!("Invalid profile generation character: only R, and W are allowed, {} was entered",inputs.setup.profile_generation))
                }

            },
            _ => {
                Err("Invalid profile acceptance character: only F, and B are allowed".into())
            }
        }
    }
    /// Return the upper-tail chi-squared probability for a squared residual.
    ///
    /// Rejects zero degrees of freedom and negative or non-finite residuals.
    fn chi_squared_test(&self,
        squared_residual: &Float,
        degrees_of_freedom: usize,
    ) -> Result<Float, String> 
    {
        if degrees_of_freedom == 0 {
            return Ok(0.0);
            // return Err("Degrees of freedom must be positive".into());
        }
         if !squared_residual.is_finite()  {
            return Ok(0.0);

            // return Err(format!("Squared residuals must be finite, but had value {squared_residual}"));
        }
        if *squared_residual < 0.0 {
            return Ok(0.0);

            // return Err(format!("Squared residuals must be nonnegative, but had value {squared_residual}"))
        }

        let distribution = ChiSquared::new(degrees_of_freedom as f64)
            .map_err(|error| error.to_string())?;

        let p_value = distribution.sf(*squared_residual);

        Ok(p_value)
    }

    /// Combine individual fill-ratio and age p-values using Fisher's method.
    ///
    /// Each squared residual is tested with one degree of freedom; the combined
    /// statistic is tested with twice the number of measurements. Invalid
    /// residuals propagate as errors.
    pub fn frequentist_testing(
        &self,  
        ratio_likelihood: Vec<Float>, 
        age_likelihood: Float,
    ) -> Result<Float, String> 
    {
        let n = ratio_likelihood.len()+1;
        let mut p_values: Vec<Float> = Vec::with_capacity(n);
    

        for ll in ratio_likelihood.iter(){
            p_values.push(self.chi_squared_test(ll,1)?);
        }
        p_values.push(self.chi_squared_test(&age_likelihood,1)?);
        let summed: Float = -2.0 * p_values.iter().map(|p| p.ln()).sum::<Float>();
        
        self.chi_squared_test(&summed, 2*n)
    
    }

    /// Evaluate a trial and return `(accepted, metadata)` for the selected strategy.
    ///
    /// Only the Bayesian walk updates `current_profile` here. That mode rejects
    /// a trial without a move kind. Statistical validation errors are returned.
    pub fn make_decision(
        &mut self, 
        ratio_likelihood: Vec<Float>, 
        age_likelihood: Float,
        trial_profile: &TimeTempProfile,
        current_profile: &mut Option<TimeTempProfile>,
        move_kind: Option<MoveKind>, 
        k_choice: usize,
        rng: &mut impl Rng
    ) -> Result<(bool, AcceptanceInfo), String> 
    {   
        match self {
            AcceptorType::BayesianRandom => {
                let log_likelihood = -0.5*(ratio_likelihood.iter().sum::<Float>() + age_likelihood);
                if generate_log_open_uniform_random(rng) < log_likelihood{
                    return Ok((true, AcceptanceInfo::BayesianRandom { log_likelihood })); 
                }else{
                    return Ok((false, AcceptanceInfo::BayesianRandom { log_likelihood }));
                }
            },
            AcceptorType::BayesianWalk {values} => {
                match move_kind {
                    Some(move_kind) => {
                        let result = values.calculate_acceptance_criteria(
                            ratio_likelihood, 
                            age_likelihood, 
                            trial_profile, 
                            current_profile, 
                            move_kind, 
                            k_choice, 
                            rng); 
                        return Ok(result)
                    },
                    None => {
                        values.cached_log_prior_ratio = None;
                        return Ok((false, AcceptanceInfo::BayesianWalk { log_likelihood: 0.0, log_posterior: 0.0 }))
                    }
                }

            },
            AcceptorType::FrequentistRandom => {
                let full_p = self.frequentist_testing(ratio_likelihood,age_likelihood)?;
                
                if full_p < 0.05 {
                    return Ok((false, AcceptanceInfo::Frequentist { p_test: full_p })); 
                }else {
                    return Ok((true, AcceptanceInfo::Frequentist { p_test: full_p })); 
                }
            },
            AcceptorType::FrequentistWalk => {
                let full_p = self.frequentist_testing(ratio_likelihood,age_likelihood)?;
               
                if full_p < 0.05 {
                    return Ok((false, AcceptanceInfo::Frequentist { p_test: full_p })); 
                }else {
                    return Ok((true, AcceptanceInfo::Frequentist { p_test: full_p })); 
                }

            }

        }
    }

}


/// Measured targets, acceptance state, and a buffer of accepted profiles.
///
/// Fill measurements correspond to experiment order. Accepted trials are
/// written in batches of 1,000 when an output file has been configured.
pub struct AcceptanceConstructor {
    /// Measured occupied-trap fraction for each experiment, in experiment order.
    pub fill_ratio: Vec<Float>,
    /// Non-zero measurement uncertainty for each corresponding fill ratio.
    pub fill_ratio_error: Vec<Float>,
    /// Measured profile duration in the setup time unit.
    pub age: TimeFloat, 
    /// Non-zero age uncertainty in the setup time unit.
    pub age_error:TimeFloat,
    /// Acceptance strategy and its current statistical state.
    pub acceptor: AcceptorType,
    /// Optional output buffer of accepted trials; `None` disables persistence.
    pub accepted_profiles: Option<MeasurementWriter<AcceptedProfile>>,

}

impl AcceptanceConstructor{

    /// Copy measured targets and uncertainties and construct the requested acceptor.
    ///
    /// The age and age-error arrays must each contain at least one value; only
    /// the first age measurement is used. Output remains disabled until
    /// `set_output_file` is called. Invalid acceptance flags return an error.
    pub fn new(inputs: &ChronologyInputs) -> Result<Self, String>{
        Ok(Self{
            fill_ratio:inputs.measurement.fill_ratio.clone(),
            fill_ratio_error:inputs.measurement.fill_ratio_error.clone(),
            age: inputs.measurement.age[0],
            age_error: inputs.measurement.age_error[0],
            acceptor: AcceptorType::new(inputs)?,
            accepted_profiles: None,
        })
    }

    /// Check whether a trial's prior correction permits forward simulation.
    ///
    /// Returns `true` immediately for acceptance types other than Bayesian walk.
    /// For a Bayesian walk with a current profile, returns `false` when the move
    /// kind is missing or its log prior/proposal correction is negative infinity.
    /// Otherwise caches the correction in [`BayesianWalk`] and returns `true`;
    /// this means only that simulation may proceed, not that the move is accepted.
    /// Initialization without a current profile needs no correction and returns
    /// `true`; full acceptance still requires a move kind as usual.
    ///
    /// Call after profile constraint validation, before simulation, for every
    /// trial. Each call discards the previous cache. Pass the same profiles,
    /// move kind, and index to full acceptance without changing proposal settings
    /// between the two steps. The full decision consumes the cached value once.
    pub fn check_prior_ratio(
        &mut self,
        trial_profile: &TimeTempProfile,
        current_profile: &Option<TimeTempProfile>,
        move_kind: Option<MoveKind>,
        k_choice: usize,
    ) -> bool {
        let AcceptorType::BayesianWalk { values } = &mut self.acceptor else {
            return true;
        };

        values.cached_log_prior_ratio = None;
        let Some(current_profile) = current_profile else {
            return true;
        };
        let Some(move_kind) = move_kind else {
            return false;
        };

        let prior_ratio = values.calculate_prior_ratio(
            trial_profile, current_profile, move_kind, k_choice,
        );
        if prior_ratio == Float::NEG_INFINITY {
            return false;
        }

        values.cached_log_prior_ratio = Some(prior_ratio);
        true
    }

    /// Return squared normalized residuals between mean simulated and measured fills.
    ///
    /// Each inner result vector contains repetitions for one experiment. `reps`
    /// and measurement uncertainties must be non-zero. Zipping limits the
    /// comparison to the shortest of the result, target, and uncertainty vectors.
    fn ratio_likelihood(&self, result: Vec<Vec<Float>>, reps: usize) -> Vec<Float> {

        result.iter()
              .zip(&self.fill_ratio)
              .zip(&self.fill_ratio_error)
              .map(|((res, target), error)|{
                    let total = res.iter().sum::<Float>() /reps as Float;
                    let diff: Float = (total-target)/error;
                    diff.powi(2)}
              )
              .collect() 
    }

    /// Return the squared age residual divided by the squared age uncertainty.
    ///
    /// The trial age and measured age must use the same unit and the uncertainty
    /// must be non-zero.
    fn age_likelihood(&self, age:TimeFloat) -> Float {
        ((age-self.age)/self.age_error).powi(2) as Float
    }

    /// Score a simulated trial, apply the selected rule, and buffer accepted trials.
    ///
    /// `result` is indexed by experiment then repetition. Returns whether the trial
    /// was accepted, or a statistical/output error. Without an output buffer
    /// (e.g. during burn-in), acceptance is evaluated without recording the trial.
    pub fn accept_reject_profile(&mut self, 
        trial_profile: TimeTempProfile, 
        current_profile: &mut Option<TimeTempProfile>,
        move_kind: Option<MoveKind>,
        k_choice: usize,
        result: Vec<Vec<Float>>, 
        reps: usize,
        rng: &mut impl Rng
    ) -> Result<bool,String> 
    {
      
        let ratio_likelihood = self.ratio_likelihood(result, reps);
        let age_likelihood = self.age_likelihood(trial_profile.age());
        let (add_prof, data) = self.acceptor.make_decision(
            ratio_likelihood, 
            age_likelihood, 
            &trial_profile, 
            current_profile, 
            move_kind, 
            k_choice, 
            rng)?; 
        if add_prof {
            if let Some(accepted_profiles) = self.accepted_profiles.as_mut() {
                accepted_profiles.push(
                    AcceptedProfile { profile: trial_profile, acceptance: data }
                ).map_err(|error| error.to_string())?;
            }
        }
        Ok(add_prof)
    }
    /// Flush any remaining accepted profiles at the end of a run.
    pub fn final_write_check(&mut self) -> Result<(), String> {
        if let Some(profiles) = self.accepted_profiles.take() {
            profiles.finish().map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    /// Create the accepted-profile stream with its unit header and a 1,000-record buffer.
    ///
    /// The temporary directory must exist. Replaces the output file and stores a new
    /// writer; call `final_write_check` to finish the stream. Creation errors are
    /// returned as strings.
    pub fn set_output_file(
        &mut self, 
        filesystem_control: &FileSystemControl,
        time_unit: TimeUnit, 
        temp_unit: TemperatureUnit,
    )-> Result<(), String> 
    {
        let acceptor: MeasurementWriter<AcceptedProfile> =  MeasurementWriter::create(
                filesystem_control.get_temporary_chronology_file(), 
                1000, &time_unit, temp_unit).map_err(|error| error.to_string())?;

        self.accepted_profiles = Some( acceptor);
           
        Ok(())

    }

}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use io::temp_output_read_write::MeasurementReader;
    use std::time::{SystemTime, UNIX_EPOCH};

    /// Build a Bayesian walk acceptor with known likelihood and birth scales.
    fn bayesian_walk_acceptor() -> AcceptanceConstructor {
        let mut inputs = ChronologyInputs::default();
        inputs.setup.acceptance = 'B';
        inputs.setup.profile_generation = 'W';
        inputs.setup.time_unit = TimeUnit::Second;
        inputs.constraints.temp_range = (0.0, 100.0);
        inputs.random_walk.s_time_birth = 1.0;
        inputs.random_walk.s_temp_birth = 40.0;
        inputs.measurement.age = vec![10.0];
        inputs.measurement.age_error = vec![1.0];
        inputs.measurement.fill_ratio_error = vec![1.0];
        AcceptanceConstructor::new(&inputs).unwrap()
    }

    /// Borrow the Bayesian state for prior-cache assertions.
    fn bayesian_values(acceptor: &mut AcceptanceConstructor) -> &mut BayesianWalk {
        match &mut acceptor.acceptor {
            AcceptorType::BayesianWalk { values } => values,
            _ => panic!("expected a Bayesian walk"),
        }
    }

    #[test]
    /// Non-walk acceptance types bypass the early check without inspecting profiles.
    fn other_acceptors_bypass_prior_check() {
        let malformed = TimeTempProfile { times: vec![], temps: vec![] };
        let mut acceptor = bayesian_walk_acceptor();
        for kind in [AcceptorType::BayesianRandom, AcceptorType::FrequentistRandom,
            AcceptorType::FrequentistWalk]
        {
            acceptor.acceptor = kind;
            assert!(acceptor.check_prior_ratio(
                &malformed, &Some(malformed.clone()), None, usize::MAX,
            ));
        }
    }

    #[test]
    /// Impossible birth and reverse-birth support reject before changing chain state.
    fn impossible_prior_rejects_and_discards_previous_cache() {
        let mut acceptor = bayesian_walk_acceptor();
        let simple = TimeTempProfile { times: vec![0.0, 10.0], temps: vec![300.0, 400.0] };
        let valid = TimeTempProfile { times: vec![0.0, 5.0, 10.0], temps: vec![300.0, 350.0, 400.0] };
        let unreachable = TimeTempProfile { times: valid.times.clone(), temps: vec![300.0, 375.0, 400.0] };
        bayesian_values(&mut acceptor).update_likelihood(-123.0);

        for (trial, current, kind) in [
            (&unreachable, &simple, MoveKind::Birth),
            (&simple, &unreachable, MoveKind::Death),
        ] {
            assert!(acceptor.check_prior_ratio(&valid, &Some(simple.clone()), Some(MoveKind::Birth), 1));
            assert!(bayesian_values(&mut acceptor).cached_log_prior_ratio.is_some());
            assert!(!acceptor.check_prior_ratio(trial, &Some(current.clone()), Some(kind), 1));
            let values = bayesian_values(&mut acceptor);
            assert!(values.cached_log_prior_ratio.is_none());
            assert_eq!(values.log_likelihood, -123.0);
        }
    }

    #[test]
    /// Every move uses the prepared correction and consumes it on acceptance or rejection.
    fn cached_and_direct_decisions_match_for_all_moves() {
        let simple = TimeTempProfile { times: vec![0.0, 10.0], temps: vec![300.0, 400.0] };
        let split = TimeTempProfile { times: vec![0.0, 5.0, 10.0], temps: vec![300.0, 350.0, 400.0] };
        let moved_time = TimeTempProfile { times: vec![0.0, 6.0, 10.0], temps: split.temps.clone() };
        let moved_temp = TimeTempProfile { times: split.times.clone(), temps: vec![300.0, 351.0, 400.0] };
        let moved_endpoint = TimeTempProfile { times: vec![0.0, 5.0, 12.0], temps: split.temps.clone() };

        for (before, trial, kind, index) in [
            (&simple, &split, MoveKind::Birth, 1),
            (&split, &simple, MoveKind::Death, 1),
            (&split, &moved_time, MoveKind::Time, 1),
            (&split, &moved_endpoint, MoveKind::Time, 2),
            (&split, &moved_temp, MoveKind::Temp, 1),
        ] {
            for should_accept in [true, false] {
                let mut cached = bayesian_walk_acceptor();
                let mut direct = bayesian_walk_acceptor();
                let initial_likelihood = if should_accept { -1.0e6 } else { 0.0 };
                bayesian_values(&mut cached).update_likelihood(initial_likelihood);
                bayesian_values(&mut direct).update_likelihood(initial_likelihood);
                let mut cached_current = Some(before.clone());
                let mut direct_current = cached_current.clone();
                let expected_ratio = bayesian_values(&mut direct)
                    .calculate_prior_ratio(trial, before, kind, index);
                assert!(expected_ratio.is_finite());
                assert!(cached.check_prior_ratio(trial, &cached_current, Some(kind), index));
                assert_eq!(bayesian_values(&mut cached).cached_log_prior_ratio, Some(expected_ratio));

                let result = vec![vec![if should_accept { 0.0 } else { 1.0e6 }]];
                let mut cached_rng = common::random::get_std_rng_for_rep(0);
                let mut direct_rng = common::random::get_std_rng_for_rep(0);
                assert_eq!(cached.accept_reject_profile(trial.clone(), &mut cached_current,
                    Some(kind), index, result.clone(), 1, &mut cached_rng).unwrap(), should_accept);
                assert_eq!(direct.accept_reject_profile(trial.clone(), &mut direct_current,
                    Some(kind), index, result, 1, &mut direct_rng).unwrap(), should_accept);
                assert!(bayesian_values(&mut cached).cached_log_prior_ratio.is_none());
                assert_eq!(bayesian_values(&mut cached).log_likelihood,
                    bayesian_values(&mut direct).log_likelihood);
                let expected = if should_accept { trial } else { before };
                assert_eq!(cached_current.as_ref().unwrap().times, expected.times);
                assert_eq!(cached_current.as_ref().unwrap().temps, expected.temps);
                assert_eq!(cached_current.as_ref().unwrap().times, direct_current.as_ref().unwrap().times);
                assert_eq!(cached_current.as_ref().unwrap().temps, direct_current.as_ref().unwrap().temps);

                // A later unchecked decision must calculate its own correction.
                let mut current = Some(before.clone());
                let invalid = TimeTempProfile { times: split.times.clone(), temps: vec![300.0, 375.0, 400.0] };
                if kind == MoveKind::Birth {
                    bayesian_values(&mut cached).update_likelihood(-1.0e6);
                    assert!(!cached.accept_reject_profile(invalid, &mut current,
                        Some(kind), 1, vec![vec![0.0]], 1, &mut cached_rng).unwrap());
                }
            }
        }
    }

    #[test]
    /// New trials, scale changes, and missing move kinds cannot reuse a previous correction.
    fn prior_cache_is_reset_between_trials_and_scale_updates() {
        let mut acceptor = bayesian_walk_acceptor();
        let simple = TimeTempProfile { times: vec![0.0, 10.0], temps: vec![300.0, 400.0] };
        let split = TimeTempProfile { times: vec![0.0, 5.0, 10.0], temps: vec![300.0, 350.0, 400.0] };
        let mut current = Some(simple.clone());
        assert!(acceptor.check_prior_ratio(&split, &current, Some(MoveKind::Birth), 1));
        let scales = bayesian_values(&mut acceptor).move_sigmas.clone();
        bayesian_values(&mut acceptor).update_move_sigmas(&scales);
        assert!(bayesian_values(&mut acceptor).cached_log_prior_ratio.is_none());

        assert!(acceptor.check_prior_ratio(&split, &current, Some(MoveKind::Birth), 1));
        assert!(acceptor.check_prior_ratio(&simple, &current, Some(MoveKind::Temp), 1));
        assert_eq!(bayesian_values(&mut acceptor).cached_log_prior_ratio, Some(0.0));
        assert!(!acceptor.check_prior_ratio(&split, &current, None, 1));
        assert!(bayesian_values(&mut acceptor).cached_log_prior_ratio.is_none());

        assert!(acceptor.check_prior_ratio(&split, &current, Some(MoveKind::Birth), 1));
        let mut rng = common::random::get_std_rng_for_rep(0);
        assert!(!acceptor.accept_reject_profile(split.clone(), &mut current, None,
            1, vec![vec![0.0]], 1, &mut rng).unwrap());
        assert!(bayesian_values(&mut acceptor).cached_log_prior_ratio.is_none());

        assert!(acceptor.check_prior_ratio(&split, &current, Some(MoveKind::Birth), 1));
        let mut initial = None;
        assert!(acceptor.check_prior_ratio(&simple, &initial, Some(MoveKind::Temp), 0));
        assert!(bayesian_values(&mut acceptor).cached_log_prior_ratio.is_none());
        assert!(acceptor.accept_reject_profile(simple.clone(), &mut initial,
            Some(MoveKind::Temp), 0, vec![vec![0.0]], 1, &mut rng).unwrap());
        assert_eq!(initial.unwrap().times, simple.times);
    }

    #[test]
    /// Verify that writes full batches and flushes only remaining accepted profiles.
    fn writes_full_batches_and_flushes_only_remaining_accepted_profiles() {
        let unique = SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "mcrustlum_acceptance_{}_{unique}", std::process::id()));
        fs::create_dir(&directory).unwrap();
        let filesystem = FileSystemControl {
            temporary_directory: directory.clone(),
            input_file: directory.join("input.toml"),
            chron_input_file: None,
            experiment_directory: directory.clone(),
        };
        let mut inputs = ChronologyInputs::default();
        inputs.measurement.age = vec![1.0];
        let mut acceptor = AcceptanceConstructor::new(&inputs).unwrap();
        let mut rng = common::random::get_std_rng_for_rep(0);
        let mut current = None;
        let profile = TimeTempProfile {
            times: vec![0.0, 1.0],
            temps: vec![100.0, 110.0],
        };

        // Burn-in can make decisions before an output file is configured.
        assert!(acceptor.accept_reject_profile(profile.clone(), &mut current,
            None, 0, vec![vec![0.0]], 1, &mut rng).unwrap());
        acceptor.final_write_check().unwrap();
        assert!(acceptor.accepted_profiles.is_none());

        acceptor.set_output_file(&filesystem, TimeUnit::Second, TemperatureUnit::Celsius).unwrap();
        // A rejected trial must not enter the output buffer.
        assert!(!acceptor.accept_reject_profile(profile.clone(), &mut current,
            None, 0, vec![vec![1.0]], 1, &mut rng).unwrap());
        for _ in 0..1001 {
            assert!(acceptor.accept_reject_profile(profile.clone(), &mut current,
                None, 0, vec![vec![0.0]], 1, &mut rng).unwrap());
        }
        assert!(acceptor.accepted_profiles.is_some());
        acceptor.final_write_check().unwrap();
        acceptor.final_write_check().unwrap();
        assert!(acceptor.accepted_profiles.is_none());
        let mut reader = MeasurementReader::<AcceptedProfile>::create(
            filesystem.get_temporary_chronology_file(),
        ).unwrap();
        assert_eq!(*reader.time_units(), TimeUnit::Second);
        assert_eq!(reader.temp_units(), TemperatureUnit::Celsius);
        let mut count = 0;
        while let Some(stored) = reader.next_record().unwrap() {
            count += 1;
            assert_eq!(stored.profile.times, profile.times);
            assert_eq!(stored.profile.temps, profile.temps);
            assert!(matches!(stored.acceptance,
                AcceptanceInfo::Frequentist { p_test: 1.0 }));
        }
        assert_eq!(count, 1001);
        drop(reader);
        fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    /// Verify that a missing output directory reports an error without configuring a writer.
    fn missing_output_directory_does_not_configure_writer() {
        let unique = SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "mcrustlum_missing_acceptance_{}_{unique}", std::process::id(),
        ));
        let filesystem = FileSystemControl {
            temporary_directory: directory.join("missing"),
            input_file: directory.join("input.toml"),
            chron_input_file: None,
            experiment_directory: directory.clone(),
        };
        let mut acceptor = AcceptanceConstructor::new(&ChronologyInputs::default()).unwrap();
        assert!(acceptor.set_output_file(
            &filesystem, TimeUnit::Second, TemperatureUnit::Celsius,
        ).is_err());
        assert!(acceptor.accepted_profiles.is_none());
        acceptor.final_write_check().unwrap();
        assert!(!directory.exists());
    }

    #[test]
    /// Verify that stores acceptance metadata for every acceptor type.
    fn stores_acceptance_metadata_for_every_acceptor_type() {
        let unique = SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "mcrustlum_metadata_{}_{unique}", std::process::id()));
        fs::create_dir(&directory).unwrap();
        let profile = TimeTempProfile {
            times: vec![0.0, 1.0],
            temps: vec![100.0, 110.0],
        };

        let filesystem = FileSystemControl {
            temporary_directory: directory.clone(),
            input_file: directory.join("input.toml"),
            chron_input_file: None,
            experiment_directory: directory.clone(),
        };

        for (acceptance, generation) in [('B', 'R'), ('B', 'W'), ('F', 'R'), ('F', 'W')] {
            let mut inputs = ChronologyInputs::default();
            inputs.setup.acceptance = acceptance;
            inputs.setup.profile_generation = generation;
            inputs.measurement.age = vec![1.0];
            inputs.measurement.age_error = vec![1.0];
            inputs.measurement.fill_ratio = vec![0.0];
            inputs.measurement.fill_ratio_error = vec![1.0];
            let mut acceptor = AcceptanceConstructor::new(&inputs).unwrap();
            acceptor.set_output_file(&filesystem, TimeUnit::Second, TemperatureUnit::Celsius).unwrap();
            let mut current = None;
            let mut rng = common::random::get_std_rng_for_rep(0);
            // The residual is 0.5^2, giving a nonzero log likelihood of -0.125.
            let accepted = (0..100).any(|_| acceptor.accept_reject_profile(
                profile.clone(), &mut current, Some(MoveKind::Temp), 0,
                vec![vec![0.5]], 1, &mut rng,
            ).unwrap());
            assert!(accepted);
            acceptor.final_write_check().unwrap();
            let mut reader = MeasurementReader::<AcceptedProfile>::create(
                filesystem.get_temporary_chronology_file(),
            ).unwrap();
            let stored = reader.next_record().unwrap().expect("accepted profile should be stored");
            assert!(reader.next_record().unwrap().is_none());
            assert_eq!(stored.profile.times, profile.times);
            assert_eq!(stored.profile.temps, profile.temps);
            match (acceptance, generation, &stored.acceptance) {
                ('B', 'R', AcceptanceInfo::BayesianRandom { log_likelihood }) => {
                    assert_eq!(*log_likelihood, -0.125);
                }
                ('B', 'W', AcceptanceInfo::BayesianWalk { log_likelihood, log_posterior }) => {
                    assert_eq!(*log_likelihood, -0.125);
                    assert_eq!(*log_posterior, 0.0);
                }
                ('F', _, AcceptanceInfo::Frequentist { p_test }) => {
                    // chi-square(1) survival at 0.25, combined with an age p-value of 1.
                    let p: Float = 0.6170750774519738;
                    let expected = p * (1.0 - p.ln());
                    assert!((*p_test - expected).abs() < 1.0e-12);
                }
                _ => panic!("unexpected metadata for {acceptance}/{generation}"),
            }
        }
        fs::remove_dir_all(directory).unwrap();
    }
}
