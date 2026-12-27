// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Propagation of model-bound Gaussian mean states. Sinum DOP853 uses
//! local absolute tolerances and signed elapsed seconds. Supply smooth,
//! deterministic models valid throughout the arc and at trial stages.
//! Split the arc before any discontinuity or resonance selection change.
//! Backward integration requires reversible, history-independent inputs.
//! Sample each requested endpoint explicitly. Use [crate::conversion::reconstruct]
//! for osculating output there. No interpolation of short periods.
//! Quadrature and truncation belong to each model. Neither their error
//! nor accumulated propagation error is bounded by the local step tolerance.
use crate::{
    conversion::{bind, checked, pack, unpack, Averaged, Models, Tolerance},
    gaussian::*,
    perturbation::{prepare, Error},
};
use affn::centers::ReferenceCenter;
use qtty::Second;
use sinum::ode::{self, Adaptive, AdaptiveMethod, AdaptiveOptions, InitialStep, Point};
/// Numerical policy independent of model truncation.
#[derive(Clone, Copy)]
pub struct Integration {
    /// Per-component absolute local error scales.
    pub tolerance: Tolerance,
    /// Positive lower bound on step magnitude.
    pub minimum: Second,
    /// Positive upper bound on step magnitude.
    pub maximum: Second,
    /// Accepted step budget.
    pub steps: u32,
    /// Rejected trial budget.
    pub rejections: u32,
}
/// Domain and integration failures are distinct.
#[derive(Debug, thiserror::Error)]
pub enum Failure {
    /// Invalid model context or tolerance.
    #[error(transparent)]
    Model(#[from] Error),
    /// Integration failure including work diagnostics.
    #[error("DSST integration failed: {0}")]
    Integration(#[from] ode::Failure<Error>),
}
/// Propagate to an exact requested epoch. Every stage is rebuilt using
/// the original μ and the same ordered model list. Empty models give
/// Kepler motion. The initial state is never mutated.
pub fn propagate<'a, S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    models: Models<'a, S, C, F>,
    initial: &Averaged<'_, S, C, F>,
    end: Time<S>,
    control: Integration,
) -> Result<Averaged<'a, S, C, F>, Failure> {
    let start = initial.context().epoch;
    let x = checked(models, initial, start)?;
    let mu = x.elements.mu();
    let dt = (end - start).value();
    let options = AdaptiveOptions {
        initial_step: InitialStep::Estimate,
        min_step: control.minimum.value(),
        max_step: control.maximum.value(),
        max_steps: control.steps,
        max_rejections: control.rejections,
    };
    // Sinum's array kernel uses km, dimensionless pairs, radians and seconds.
    // Keep longitude unwrapped across all stages of a step.
    let rhs = |t: f64, y: &[f64; 6]| {
        let epoch = if t == dt { end } else { start + Second::new(t) };
        let orbit = Orbit {
            epoch,
            elements: unpack(*y, mu)?,
        };
        let r = prepare(models, &orbit)?.mean_rates()?;
        let [dk, dh] = r.eccentricity;
        let [dq, dp] = r.inclination;
        Ok::<_, Error>([
            r.axis.value(),
            dk.value(),
            dh.value(),
            dq.value(),
            dp.value(),
            orbit.motion()? + r.longitude.value(),
        ])
    };
    let solution = Adaptive::new(
        AdaptiveMethod::Dop853,
        rhs,
        control.tolerance.scales()?,
        Point {
            x: 0.,
            state: pack(&x.elements),
        },
        dt,
        options,
    )?
    .solve()?;
    Ok(bind(
        models,
        Orbit {
            epoch: end,
            elements: unpack(solution.end.state, mu)?,
        },
    )?)
}
