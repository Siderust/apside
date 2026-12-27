// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Resolve a 10 m/s transverse impulse at the positive X axis.
//! The radial velocity makes the transverse direction distinct from the velocity direction.
//!
//! Run with `cargo run --features maneuvers --example 08_maneuver`.
#![allow(clippy::print_stdout)]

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
    println!(
        "Transverse impulse along +Y = {:.3} km/s",
        delta.y().value()
    );
}
