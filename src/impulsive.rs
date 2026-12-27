// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Single-use forward resets at a localized incoming state. A propagator
//! must stop at the event and restart from the returned outgoing state.
//! Use its event finder to locate a zero of [`Radius::residual`] in the
//! specified direction. The tolerance only verifies the supplied root.
//! Never interpolate across a reset. Exact date events include the initial
//! epoch. Sampling past a date is an error. Rebuild the command to rearm.
//!
//! ```
//! use apside::{impulsive::*, affn::{frames::ICRS,cartesian::Position},qtty::Second};
//! let t=Time::<TT>::from_raw_j2000_seconds(Second::zero()).unwrap();
//! let before=MassiveState{motion:DynamicsState::<TT,(),ICRS>::new(t,
//! Position::new(7000.,0.,0.),Velocity::new(0.,7.,0.)),
//! mass:Mass::new(Kg::new(500.),None).unwrap()};
//! let mut burn=Impulse::new(Trigger::Date(t),Inertial(Velocity::new(0.,0.1,0.)),None);
//! let after=burn.fire(&before,Mode::ForwardReset).unwrap();
//! assert_eq!(after.motion.velocity.y().value(),7.1);
//! ```
use affn::{centers::ReferenceCenter, frames::ReferenceFrame};
pub use principia::{
    frames::{AttitudeProvider, InertialFrame, OrbitalFrame, RTN, TNW, VNC},
    mass::{Exhaust, Kg, Mass, MassiveState},
    state::Velocity,
    DynamicsState,
};
use qtty::length::Kilometers;
pub use tempoch_core::{ContinuousScale, Time, TT};
/// Caller propagation capability.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    /// Can stop and restart in forward time.
    ForwardReset,
    /// Backward propagation requires fuel history.
    Backward,
    /// Cannot commit a discontinuous Cartesian state.
    ContinuousOnly,
}
/// Event rejection leaves the input state and armed flag intact.
#[derive(thiserror::Error, Debug)]
pub enum Error {
    /// No forward reset support.
    #[error("unsupported propagation mode")]
    Unsupported,
    /// Already fired.
    #[error("impulse already consumed")]
    Spent,
    /// No matching incoming event.
    #[error("event mismatch")]
    Mismatch,
    /// Bad threshold, geometry, direction or attitude.
    #[error("invalid impulse context")]
    Invalid,
    /// Failed mechanical reset including fuel depletion.
    #[error(transparent)]
    Reset(#[from] principia::PrincipiaError),
}
/// Strict sign of radial motion. Tangencies never trigger.
pub enum Crossing {
    /// Increasing radius.
    Outbound,
    /// Decreasing radius.
    Inbound,
}
/// Radius crossing relative to the incoming state's center.
pub struct Radius {
    /// Distance from center.
    pub target: Kilometers,
    /// Maximum absolute root residual in km.
    pub tolerance: Kilometers,
    /// Required radial motion.
    pub crossing: Crossing,
}
impl Radius {
    /// Signed outward distance to the event surface.
    pub fn residual<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame>(
        &self,
        s: &DynamicsState<S, C, F>,
    ) -> Result<Kilometers, Error> {
        let r = Kilometers::new(s.position_norm());
        if !self.target.is_finite()
            || self.target <= Kilometers::zero()
            || !self.tolerance.is_finite()
            || self.tolerance < Kilometers::zero()
            || self.tolerance >= self.target
            || !r.is_finite()
            || r <= Kilometers::zero()
        {
            return Err(Error::Invalid);
        }
        Ok(r - self.target)
    }
}
/// Select one exact date or localized orbital crossing.
pub enum Trigger<S: ContinuousScale> {
    /// Exact split-second epoch.
    Date(Time<S>),
    /// Directed crossing of a sphere.
    Radius(Radius),
}
impl<S: ContinuousScale> Trigger<S> {
    /// Check a localized incoming state without spending the event.
    /// This is a guard for an external event finder, not a crossing detector.
    pub fn matches<C: ReferenceCenter, F: InertialFrame>(
        &self,
        s: &DynamicsState<S, C, F>,
    ) -> Result<bool, Error> {
        let (hi, lo) = s.epoch.raw_seconds_pair();
        if !hi.is_finite() || !lo.is_finite() || !s.is_finite() {
            return Err(Error::Invalid);
        }
        let matches = match self {
            Trigger::Date(t) => {
                let (a, b) = t.raw_seconds_pair();
                if !a.is_finite() || !b.is_finite() {
                    return Err(Error::Invalid);
                }
                s.epoch == *t
            }
            Trigger::Radius(r) => {
                let residual = r.residual(s)?;
                let dot = s.position.x() * s.velocity.x()
                    + s.position.y() * s.velocity.y()
                    + s.position.z() * s.velocity.z();
                if !dot.is_finite() {
                    return Err(Error::Invalid);
                }
                residual.abs() <= r.tolerance
                    && match r.crossing {
                        Crossing::Outbound => dot.value() > 0.,
                        Crossing::Inbound => dot.value() < 0.,
                    }
            }
        };
        Ok(matches)
    }
}
/// Free-vector increment in km/s, evaluated only on the incoming side.
pub trait Increment<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame> {
    /// Resolve without any moving-frame velocity transport term.
    fn resolve(&self, before: &DynamicsState<S, C, F>) -> Result<Velocity<F>, Error>;
}
/// Components in the propagation frame.
pub struct Inertial<F: InertialFrame>(pub Velocity<F>);
/// Components in the pre-event orbital basis.
pub struct Local<L: OrbitalFrame>(pub Velocity<L>);
/// Body components and an exact-epoch attitude provider.
pub struct Body<'a, B: ReferenceFrame, P>(pub Velocity<B>, pub &'a P);
impl<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame> Increment<S, C, F> for Inertial<F> {
    fn resolve(&self, _: &DynamicsState<S, C, F>) -> Result<Velocity<F>, Error> {
        Ok(self.0)
    }
}
impl<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame, L: OrbitalFrame> Increment<S, C, F>
    for Local<L>
{
    fn resolve(&self, s: &DynamicsState<S, C, F>) -> Result<Velocity<F>, Error> {
        L::to_parent(s)?
            .apply_vector(self.0)
            .map_err(|_| Error::Invalid)
    }
}
impl<
        S: ContinuousScale,
        C: ReferenceCenter,
        F: InertialFrame,
        B: ReferenceFrame,
        P: AttitudeProvider<B, F, S>,
    > Increment<S, C, F> for Body<'_, B, P>
{
    fn resolve(&self, s: &DynamicsState<S, C, F>) -> Result<Velocity<F>, Error> {
        principia::frames::orientation(s.epoch, self.1)?
            .apply_vector(self.0)
            .map_err(|_| Error::Invalid)
    }
}
/// Armed definition. Only a successful physical reset consumes it.
pub struct Impulse<S: ContinuousScale, D> {
    trigger: Trigger<S>,
    delta: D,
    engine: Option<Exhaust>,
    spent: bool,
}
impl<S: ContinuousScale, D> Impulse<S, D> {
    /// None selects a constant-mass kinematic increment. An exhaust speed
    /// selects the ideal rocket equation with the state's dry floor.
    pub fn new(trigger: Trigger<S>, delta: D, engine: Option<Exhaust>) -> Self {
        Self {
            trigger,
            delta,
            engine,
            spent: false,
        }
    }
    /// Apply once, preserving position, center, inertial frame and epoch.
    pub fn fire<C: ReferenceCenter, F: InertialFrame>(
        &mut self,
        before: &MassiveState<S, C, F>,
        mode: Mode,
    ) -> Result<MassiveState<S, C, F>, Error>
    where
        D: Increment<S, C, F>,
    {
        if self.spent {
            return Err(Error::Spent);
        }
        if mode != Mode::ForwardReset {
            return Err(Error::Unsupported);
        }
        let s = &before.motion;
        let matches = self.trigger.matches(s)?;
        if !matches {
            return Err(Error::Mismatch);
        }
        let delta = self.delta.resolve(s)?;
        if !delta.magnitude().is_finite() {
            return Err(Error::Invalid);
        }
        let after = principia::impulse::apply(before, delta, self.engine)?;
        self.spent = true;
        Ok(after)
    }
}
