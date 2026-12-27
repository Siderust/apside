// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Instantaneous free-vector impulses in a caller-supplied inertial frame.
//!
//! Right-handed axes follow Principia (Vallado §3.3). RTN uses radial,
//! transverse and orbit normal W = unit(r × v). VNC uses velocity T, W,
//! and T × W. TNW uses T, W × T and W. Thus transverse and velocity
//! differ for nonzero radial speed. Components are evaluated on the
//! explicitly selected side of the impulse at the supplied event epoch.
//! A post-event state must already be known. This is a free vector
//! rotation without transport terms or an implicit post-event solve.
//! The [Orekit LOF conventions](https://javadoc.io/static/org.orekit/orekit/12.2.1/org/orekit/frames/LOFType.html) give the same TNW axis ordering.
//!
//! ```compile_fail
//! use apside::{affn::frames::ECEF, maneuver::{EventState, TT}};
//! fn rotating(_: EventState<(), ECEF, TT>) {}
//! ```
//!
//! ```compile_fail
//! use apside::{affn::{frames::ICRS,centers::NoCenter},maneuver::{EventState,TT}};
//! fn wrong(s: EventState<(), ICRS, TT>) -> EventState<NoCenter, ICRS, TT> {s}
//! ```
//!
//! ```compile_fail
//! use apside::{affn::{frames::ICRS, cartesian::Direction},maneuver::{EventState,RTN,VNC,TT}};
//! fn wrong(s: EventState<(), ICRS, TT>, d: Direction<VNC>) { s.resolve::<RTN>(d).unwrap(); }
//! ```
//!
//! ```compile_fail
//! use apside::{affn::{frames::ICRS, cartesian::Direction},maneuver::{EventState,VNC,TNW,TT}};
//! fn wrong(s: EventState<(), ICRS, TT>, d: Direction<TNW>) { s.basis::<VNC>().unwrap().apply_direction(d); }
//! ```
//!
//! ```compile_fail
//! use apside::{affn::frames::ICRS,maneuver::{EventState,TT,TAI}};
//! fn wrong(s: EventState<(), ICRS, TT>) -> EventState<(), ICRS, TAI> { s }
//! ```
use crate::affn::{
    cartesian::{Direction, Velocity},
    centers::ReferenceCenter,
    frames::ReferenceFrame,
    transform::BasisChange,
};
use crate::{
    qtty::dynamics::{KmPerSecond, KmPerSeconds},
    state::CartesianState,
};
pub use principia::frames::{
    AttitudeProvider, InertialFrame, OrbitalFrame, OrientationSample, RTN, TNW, VNC,
};
use principia::DynamicsState;
pub use tempoch_core::{ContinuousScale, Time, TAI, TT};

/// Choose the known state immediately before or after an impulse at this epoch.
pub enum EventState<C: ReferenceCenter, F: InertialFrame, S: ContinuousScale> {
    /// Incoming state.
    Before(DynamicsState<S, C, F>),
    /// Outgoing state.
    After(DynamicsState<S, C, F>),
}

/// Direction resolution failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum ManeuverError {
    /// Invalid axis, magnitude or singular local basis.
    #[error("invalid maneuver geometry or magnitude")]
    Invalid,
    /// Missing attitude or an attitude evaluated at a different epoch.
    #[error("attitude unavailable at event epoch")]
    Unavailable,
}

impl<C: ReferenceCenter, F: InertialFrame, S: ContinuousScale> EventState<C, F, S> {
    /// Bind an incoming Cartesian state to the event epoch.
    pub fn before(state: CartesianState<C, F>, epoch: Time<S>) -> Self {
        Self::Before(DynamicsState::new(epoch, state.position, state.velocity))
    }

    /// Bind an outgoing Cartesian state to the event epoch.
    pub fn after(state: CartesianState<C, F>, epoch: Time<S>) -> Self {
        Self::After(DynamicsState::new(epoch, state.position, state.velocity))
    }

    fn state(&self) -> &DynamicsState<S, C, F> {
        match self {
            Self::Before(s) | Self::After(s) => s,
        }
    }

    /// Event time on the caller's continuous scale.
    pub fn epoch(&self) -> Time<S> {
        self.state().epoch
    }

    fn validate_epoch(&self) -> Result<(), ManeuverError> {
        let (hi, lo) = self.epoch().raw_seconds_pair();
        if hi.is_finite() && lo.is_finite() {
            Ok(())
        } else {
            Err(ManeuverError::Invalid)
        }
    }

    /// Obtain the local-to-inertial free-vector map. Principia requires radius
    /// above 1e-9 km, speed above 1e-9 km/s and a resolvable orbit normal.
    pub fn basis<L: OrbitalFrame>(&self) -> Result<BasisChange<L, F>, ManeuverError> {
        self.validate_epoch()?;
        L::to_parent(self.state()).map_err(|_| ManeuverError::Invalid)
    }

    /// Rotate a typed local direction using the selected state.
    pub fn resolve<L: OrbitalFrame>(
        &self,
        direction: Direction<L>,
    ) -> Result<Direction<F>, ManeuverError> {
        Ok(self.basis()?.apply_direction(direction))
    }

    /// Request orientation at the event epoch. Reject missing or stale samples.
    pub fn body_direction<B: ReferenceFrame>(
        &self,
        direction: Direction<B>,
        provider: &impl AttitudeProvider<B, F, S>,
    ) -> Result<Direction<F>, ManeuverError> {
        self.validate_epoch()?;
        let map = principia::frames::orientation(self.epoch(), provider)
            .map_err(|_| ManeuverError::Unavailable)?;
        Ok(map.apply_direction(direction))
    }
}

/// Apply a nonnegative finite speed in km/s along a resolved direction in F.
pub fn impulse<F: InertialFrame>(
    direction: Direction<F>,
    speed: KmPerSeconds,
) -> Result<Velocity<F, KmPerSecond>, ManeuverError> {
    if !speed.value().is_finite() || speed.value() < 0. {
        return Err(ManeuverError::Invalid);
    }
    let [x, y, z] = direction.as_array().map(|x| x * speed.value());
    Ok(Velocity::new(x, y, z))
}
