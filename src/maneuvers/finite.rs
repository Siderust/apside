// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! One forward thrust interval between localized incoming events. Use
//! [crate::impulsive::Radius::residual] with the stepper's event finder.
//! Arm once, split at ignition, profile changes, the first directed cutoff,
//! dry mass and the maximum duration. Restart derivatives at each split.
//! The outgoing force is zero at cutoff. Never interpolate across a split.
//! Supply a new definition to rearm. Trial stages may be rejected and
//! repeated. Only a localized accepted boundary may commit [Active::finish].
//!
//! Use [Segment] for half-open constant or ramp profiles. Evaluate steering
//! and exhaust at every trial epoch, including attitude through
//! [crate::maneuver::EventState::body_direction]. Integrate the returned
//! scalar acceleration alongside the mechanical state. Check convergence
//! by refining steps and root tolerances separately.
use crate::{
    impulsive::{ContinuousScale, Error, InertialFrame, MassiveState, Time, Trigger},
    sequence::{Outcome, Receipt, Speed},
};
use affn::centers::ReferenceCenter;
pub use principia::finite_thrust::{Output, Segment, Thrust};
use principia::{
    mass::{Derivative, Mass},
    state::Acceleration,
};
use qtty::{KmPerSecondsSquared, Second};
/// Unspent localized start, stop and mandatory safety limit.
pub struct Burn<S: ContinuousScale> {
    /// Exact date or directed radius crossing.
    pub start: Trigger<S>,
    /// First later date or directed radius crossing.
    pub stop: Trigger<S>,
    /// Positive time from activation to the hard cutoff.
    pub maximum: Second,
}
/// Burn tied to the same origin, axes, clock and initial mass.
pub struct Active<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame> {
    start: Time<S>,
    limit: Time<S>,
    stop: Trigger<S>,
    mass: Mass,
    center: C::Params,
    frame: core::marker::PhantomData<F>,
    spent: bool,
}
impl<S: ContinuousScale> Burn<S> {
    /// Consume the definition at a validated incoming event.
    pub fn ignite<C: ReferenceCenter, F: InertialFrame>(
        self,
        s: &MassiveState<S, C, F>,
    ) -> Result<Active<S, C, F>, Error> {
        if !self.start.matches(&s.motion)? {
            return Err(Error::Mismatch);
        }
        let start = s.motion.epoch;
        let mut limit = start + self.maximum;
        if !self.maximum.is_finite()
            || self.maximum <= Second::zero()
            || !(limit - start).is_finite()
            || limit <= start
        {
            return Err(Error::Invalid);
        }
        match &self.stop {
            Trigger::Date(end) => {
                if !(*end - start).is_finite() || *end <= start {
                    return Err(Error::Invalid);
                }
                if *end < limit {
                    limit = *end
                }
            }
            Trigger::Radius(r) => {
                r.residual(&s.motion)?;
            }
        }
        Ok(Active {
            start,
            limit,
            stop: self.stop,
            mass: s.mass,
            center: s.motion.position.center_params().clone(),
            frame: core::marker::PhantomData,
            spent: false,
        })
    }
}
/// A cutoff reason at an accepted endpoint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Scheduled or orbital event.
    Event,
    /// Maximum duration reached.
    Limit,
    /// Dry mass reached, including a tie with an event.
    Dry,
}
impl<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame> Active<S, C, F> {
    /// Latest permitted stage epoch. Earlier state events take precedence.
    pub fn deadline(&self) -> Time<S> {
        self.limit
    }
    /// Re-evaluate the stop guard at a candidate boundary.
    pub fn boundary(&self, s: &MassiveState<S, C, F>) -> Result<Option<Stop>, Error> {
        if self.spent {
            return Err(Error::Spent);
        }
        let t = s.motion.epoch;
        if !(t - self.start).is_finite()
            || t < self.start
            || t > self.limit
            || !s.motion.is_finite()
            || s.motion.position.center_params() != &self.center
            || s.mass.dry() != self.mass.dry()
            || s.mass.total() > self.mass.total()
        {
            return Err(Error::Invalid);
        }
        Ok(if s.mass.dry() == Some(s.mass.total()) {
            Some(Stop::Dry)
        } else if t > self.start && self.stop.matches(&s.motion)? {
            Some(Stop::Event)
        } else if t == self.limit {
            Some(Stop::Limit)
        } else {
            None
        })
    }
    /// Coupled translation, mass rate and thrust-only scalar acceleration.
    /// The callback resolves the engine in inertial axes for this stage.
    /// At a localized cutoff no command is evaluated.
    pub fn stage(
        &self,
        s: &MassiveState<S, C, F>,
        base: Acceleration<F>,
        command: impl FnOnce(&MassiveState<S, C, F>) -> Result<Output<F>, Error>,
    ) -> Result<(Derivative<F>, KmPerSecondsSquared), Error> {
        let out = if self.boundary(s)?.is_some() {
            Output::off()
        } else {
            Output::off().combine(command(s)?)?
        };
        let thrust = s
            .mass
            .acceleration(out.force, Acceleration::new(0., 0., 0.))?
            .magnitude();
        if !thrust.is_finite() {
            return Err(Error::Invalid);
        }
        Ok((s.derivative(base, out.force, out.rate)?, thrust))
    }
    /// Commit once. For a state cutoff before the planned end, report
    /// Terminal so a sequence must explicitly reschedule its next action.
    pub fn finish(
        &mut self,
        s: &MassiveState<S, C, F>,
        integral: Speed,
    ) -> Result<Receipt<S>, Error> {
        let reason = self.boundary(s)?.ok_or(Error::Mismatch)?;
        let propellant = self.mass.total() - s.mass.total();
        if !integral.is_finite()
            || integral < Speed::zero()
            || (s.motion.epoch == self.start
                && (integral != Speed::zero() || propellant.value() != 0.))
        {
            return Err(Error::Invalid);
        }
        let outcome = match reason {
            Stop::Dry => Outcome::Exhausted,
            Stop::Event if s.motion.epoch == self.limit => Outcome::Complete,
            _ => Outcome::Terminal,
        };
        self.spent = true;
        Ok(Receipt {
            end: s.motion.epoch,
            propellant,
            scalar_delta_v: integral,
            outcome,
        })
    }
}
