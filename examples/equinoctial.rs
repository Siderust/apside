// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Circular orbit at zero true longitude in an inertial frame.
use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector},
    qtty::{angular::Radians, dynamics::GravitationalParameter, length::Kilometers},
};
fn main() {
    let orbit = Equinoctial::<(), ICRS>::new(
        Kilometers::new(7000.),
        EccentricityVector([0.; 2]),
        InclinationVector([0.; 2]),
        Radians::new(0.),
        GravitationalParameter::new(398600.4418),
    )
    .unwrap();
    let state = orbit.to_cartesian().unwrap();
    assert_eq!(state.position.x().value(), 7000.);
    assert!((state.velocity.y().value() - 7.54605329).abs() < 1e-8);
}
