// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Convert a circular equatorial orbit to position and velocity at zero true longitude.
//!
//! Run with `cargo run --example 02_equinoctial`.
#![allow(clippy::print_stdout)]

use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector},
    qtty::{angular::Radians, dynamics::GM_EARTH, length::Kilometers},
};

fn main() -> Result<(), apside::equinoctial::ElementError> {
    let orbit = Equinoctial::<(), ICRS>::new(
        Kilometers::new(7000.),
        EccentricityVector([0.; 2]),
        InclinationVector([0.; 2]),
        Radians::new(0.),
        GM_EARTH,
    )?;
    let state = orbit.to_cartesian()?;
    assert_eq!(state.position.x().value(), 7000.);
    assert!((state.velocity.y().value() - 7.54605329).abs() < 1e-8);
    println!(
        "x = {:.1} km, vy = {:.6} km/s",
        state.position.x().value(),
        state.velocity.y().value()
    );
    Ok(())
}
