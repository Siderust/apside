// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Local inertial maneuver transport using Principia hybrid maps.
//! Columns represent one standard deviation of independent sources in
//! Cartesian (km, km/s, kg) order. Preserve a column across successive
//! maps to retain correlations. Linearize about a fresh nominal state at
//! every event. Never use a fixed inertial command derivative for steering
//! recomputed from a perturbed state.
//!
//! The position term for an independent scheduled delay is −Δv δt at
//! a common comparison epoch with unchanged external acceleration. For a
//! transverse radius event, Principia applies saltation with the local
//! radial normal. No extra timing variance is inferred from that crossing.
//! Excludes grazing, simultaneous or feedback resets and uncertain dry limits.
use crate::impulsive::{
    ContinuousScale, Error, Exhaust, Inertial, InertialFrame, Kg, MassiveState, Trigger, Velocity,
};
use affn::qtty::dimensionless::Ratio;
use affn::qtty::Quantity;
use affn::{
    cartesian::{Direction, Displacement, Vector},
    centers::ReferenceCenter,
};
use alloc::vec::Vec;
use principia::hybrid::Crossing;
pub use principia::hybrid::{Column, Covariance, Transition};
use principia::{finite_thrust::Output, mass::Derivative};
use qtty::{angular::Radians, KmPerSeconds, Second};
/// Independent execution standard deviations about a nonzero impulse.
pub struct Noise<F: InertialFrame> {
    /// Magnitude dispersion in km/s.
    pub magnitude: KmPerSeconds,
    /// Small rotation about a specified inertial axis, radians.
    pub rotation: (Direction<F>, Radians),
    /// Date dispersion in seconds. Zero required for a radius guard.
    pub delay: Second,
}
/// Derivatives at a transverse, fixed-radius event.
pub struct Limits<'a, F: InertialFrame> {
    /// Incoming vector field.
    pub before: &'a Derivative<F>,
    /// Outgoing vector field.
    pub after: &'a Derivative<F>,
    /// Minimum absolute radial speed in km/s.
    pub grazing: KmPerSeconds,
}
/// Incoming to outgoing map at the same nominal epoch.
pub struct Reset<'a, S: ContinuousScale, C: ReferenceCenter, F: InertialFrame> {
    map: Transition<'a, S, C, F>,
    delta: Velocity<F>,
    dated: bool,
}
impl<'a, S: ContinuousScale, C: ReferenceCenter, F: InertialFrame> Reset<'a, S, C, F> {
    /// Require matched one-sided fields only for directed radius events.
    pub fn new(
        source: &'a MassiveState<S, C, F>,
        trigger: &Trigger<S>,
        delta: Inertial<F>,
        engine: Option<Exhaust>,
        limits: Option<Limits<'_, F>>,
    ) -> Result<Self, Error> {
        if !trigger.matches(&source.motion)? {
            return Err(Error::Mismatch);
        }
        let norm = delta.0.magnitude();
        if !norm.is_finite() || norm.value() <= 0. {
            return Err(Error::Invalid);
        }
        let crossing = match (trigger, limits) {
            (Trigger::Date(_), None) => None,
            (Trigger::Radius(_), Some(l)) => Some(Crossing {
                normal: Direction::from_array(source.motion.position.as_array().map(|x| x.value()))
                    .map_err(|_| Error::Invalid)?,
                plane_speed: KmPerSeconds::zero(),
                grazing_limit: l.grazing,
                before: l.before,
                after: l.after,
            }),
            _ => return Err(Error::Unsupported),
        };
        Ok(Self {
            dated: crossing.is_none(),
            map: Transition::reset(source, delta.0, engine, crossing)?,
            delta: delta.0,
        })
    }
    /// State derivatives, including the mass row and execution injection.
    pub fn transition(&self) -> &Transition<'a, S, C, F> {
        &self.map
    }
    /// Combine incoming factors and mutually independent command errors.
    /// The timing column assumes identical acceleration and no flow on both
    /// coast sides. Rotations use the infinitesimal cross product in F.
    pub fn covariance(
        &self,
        incoming: &[Column<F>],
        noise: Noise<F>,
    ) -> Result<Covariance<'a, S, C, F>, Error> {
        let (axis, angle) = noise.rotation;
        if [angle.value(), noise.magnitude.value(), noise.delay.value()]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(Error::Invalid);
        }
        if !self.dated && noise.delay != Second::zero() {
            return Err(Error::Unsupported);
        }
        let radial = self
            .delta
            .scale((noise.magnitude / self.delta.magnitude()).value());
        let axis = Vector::<F, Ratio>::new(
            Quantity::<Ratio>::new(axis.x()),
            Quantity::<Ratio>::new(axis.y()),
            Quantity::<Ratio>::new(axis.z()),
        );
        let transverse = crate::geometry::cross(&axis, &self.delta).scale(angle.value());
        let mut state = Vec::from(incoming);
        if noise.delay > Second::zero() {
            state.push(Column {
                position: Displacement::from_array(
                    self.delta.as_array().map(|v| (-v * noise.delay).to()),
                ),
                velocity: Velocity::new(0., 0., 0.),
                mass: Kg::zero(),
            });
        }
        Ok(self.map.covariance(&state, &[radial, transverse])?)
    }
}
/// Free-space constant inertial thrust with scheduled duration. No
/// steering, gravity gradients, engine noise or state-dependent cutoff.
/// Use one smooth map per segment. Depletion endpoints are singular.
pub fn coast_burn<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame>(
    source: &MassiveState<S, C, F>,
    output: Output<F>,
    duration: Second,
) -> Result<Transition<'_, S, C, F>, Error> {
    Ok(Transition::burn(source, output, duration)?)
}
