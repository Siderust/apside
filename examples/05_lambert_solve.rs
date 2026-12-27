// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Solve a prograde transfer between two fixed heliocentric endpoints.
//! The radii and 60° separation are illustrative, independent of planetary ephemerides.
//!
//! Run with `cargo run --example 05_lambert_solve`.
#![allow(clippy::print_stdout)]

use apside::{
    affn::{cartesian::Position, frames::ICRS},
    lambert::{lambert, LambertBranch, LambertError},
    qtty::{
        dynamics::GM_SUN,
        length::{AstronomicalUnits, Kilometer, Kilometers},
        time::{Days, Second},
    },
};

fn main() -> Result<(), LambertError> {
    let inner = AstronomicalUnits::new(1.0).to::<Kilometer>();
    let outer = AstronomicalUnits::new(1.524).to::<Kilometer>();
    let phase = 60.0_f64.to_radians();
    let zero = Kilometers::zero();
    let r1 = Position::<(), ICRS, Kilometer>::new(inner, zero, zero);
    let r2 = Position::<(), ICRS, Kilometer>::new(outer * phase.cos(), outer * phase.sin(), zero);
    let solution = lambert(
        r1,
        r2,
        Days::new(258.0).to::<Second>(),
        GM_SUN,
        LambertBranch::Prograde,
    )?;
    for (label, v) in [("Departure", solution.v1), ("Arrival", solution.v2)] {
        println!(
            "{label} velocity = ({:.4}, {:.4}, {:.4}) km/s",
            v.x().value(),
            v.y().value(),
            v.z().value()
        );
    }
    Ok(())
}
