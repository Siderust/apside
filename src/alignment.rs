// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Instantaneous alignment of a primary body axis and projected roll reference.
//! The caller supplies inertial position and velocity relative to center C
//! at the exact requested epoch. No trajectory interpolation. Angular rate
//! and acceleration are unavailable without trajectory derivatives. Use
//! [`require_rate`] when rates are mandatory. Radial pointing targets C,
//! which differs from the surface normal on an oblate body.
//!
//! ```
//! use apside::{alignment::*, affn::{frames::ICRS,cartesian::*},qtty::Second};
//! let t = Time::<TT>::from_raw_j2000_seconds(Second::zero()).unwrap();
//! let s = DynamicsState::<TT,(),ICRS>::new(t,Position::new(7000.,0.,0.),Velocity::new(0.,7.,0.));
//! let axes = Pair::<RTN>(Direction::new(1.,0.,0.).unwrap(),Direction::new(0.,1.,0.).unwrap());
//! let attitude = point(&s,t,axes,Law::Center).unwrap();
//! assert!(require_rate(&attitude).is_err());
//! ```
use affn::{cartesian::Direction, centers::ReferenceCenter, frames::ReferenceFrame};
use principia::pointing::{align, Alignment};
pub use principia::{
    attitude::{Rate, State},
    frames::{InertialFrame, OrbitalFrame, LVLH, RTN, TNW, VNC},
    pointing::Pair,
    DynamicsState, PrincipiaError,
};
pub use tempoch_core::{ContinuousScale, Time, TT};

/// Target directions for the primary and projected roll axes.
#[derive(Clone, Copy, Debug)]
pub enum Law {
    /// Radial and transverse (Orekit QSW).
    Rtn,
    /// Velocity and in-plane normal (Orekit TNW).
    Tnw,
    /// Velocity and angular momentum (Orekit VNC).
    Vnc,
    /// Principia 0.8 LVLH, minus transverse and positive orbit normal.
    Lvlh,
    /// CCSDS LVLH, transverse and negative orbit normal. Z points to center.
    LvlhCcsds,
    /// Radial nadir, with positive transverse roll reference.
    Center,
    /// Velocity pointing with transverse-plane roll fixed by orbit normal.
    Velocity,
}
/// Resolve at the caller's epoch. Singular orbital planes and collinear
/// body axes are errors. The body secondary is projected off its primary.
pub fn point<S: ContinuousScale, C: ReferenceCenter, F: InertialFrame, B: ReferenceFrame>(
    s: &DynamicsState<S, C, F>,
    epoch: Time<S>,
    body: Pair<B>,
    law: Law,
) -> Result<State<B, F, S>, PrincipiaError> {
    if !s.is_finite() || s.epoch != epoch {
        return Err(PrincipiaError::InvalidParameter {
            reason: "missing trajectory at pointing epoch",
        });
    }
    let pair = match law {
        Law::Rtn => axes::<RTN, _, _, _>(s)?,
        Law::Tnw => axes::<TNW, _, _, _>(s)?,
        Law::Vnc | Law::Velocity => axes::<VNC, _, _, _>(s)?,
        Law::Lvlh => axes::<LVLH, _, _, _>(s)?,
        Law::Center => {
            let Pair(r, t) = axes::<RTN, _, _, _>(s)?;
            Pair(-r, t)
        }
        Law::LvlhCcsds => {
            let Pair(x, y) = axes::<LVLH, _, _, _>(s)?;
            Pair(-x, -y)
        }
    };
    align(epoch, body, pair, Alignment::Projected)
}
fn axes<L: OrbitalFrame, S: ContinuousScale, C: ReferenceCenter, F: InertialFrame>(
    s: &DynamicsState<S, C, F>,
) -> Result<Pair<F>, PrincipiaError> {
    let map = L::to_parent(s)?;
    let x = Direction::new(1., 0., 0.).expect("unit X");
    let y = Direction::new(0., 1., 0.).expect("unit Y");
    Ok(Pair(map.apply_direction(x), map.apply_direction(y)))
}
/// Require angular velocity expressed in body axes (rad/s).
pub fn require_rate<B: ReferenceFrame, F: InertialFrame, S: ContinuousScale>(
    s: &State<B, F, S>,
) -> Result<Rate<B>, PrincipiaError> {
    s.rate().ok_or(PrincipiaError::InvalidParameter {
        reason: "trajectory derivatives unavailable",
    })
}
