// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! A 10 m/s transverse impulse at the positive X axis.
use apside::{
    affn::{
        cartesian::{Direction, Position, Velocity},
        frames::ICRS,
    },
    maneuver::{impulse, EventState, Time, RTN, TT},
    qtty::{dynamics::KmPerSeconds, Second},
    state::CartesianState,
};
fn main() {
    let state =
        CartesianState::<(), ICRS>::new(Position::new(7000., 0., 0.), Velocity::new(1., 7., 0.));
    let epoch = Time::<TT>::from_raw_j2000_seconds(Second::new(0.)).unwrap();
    let direction = EventState::before(state, epoch)
        .resolve(Direction::<RTN>::new(0., 1., 0.).unwrap())
        .unwrap();
    let delta = impulse(direction, KmPerSeconds::new(0.01)).unwrap();
    assert_eq!(delta.y().value(), 0.01);
}
