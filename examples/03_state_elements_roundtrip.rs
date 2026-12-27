// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Recover classical elements from an inclined orbit and reconstruct the original state.
//!
//! Run with `cargo run --example 03_state_elements_roundtrip`.
#![allow(clippy::print_stdout)]

use apside::elements::KeplerianElements;
use apside::{
    affn::{
        cartesian::{Position, Velocity},
        centers::ReferenceCenter,
        frames::ICRS,
    },
    qtty::dynamics::GM_EARTH,
    state::CartesianState,
};

#[derive(Debug, Copy, Clone)]
struct Earth;
impl ReferenceCenter for Earth {
    type Params = ();
    fn center_name() -> &'static str {
        "Earth"
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let state = CartesianState::<Earth, ICRS>::new(
        Position::new(7000.0, 0.0, 0.0),
        Velocity::new(0.0, 7.2, 1.0),
    );
    let elements = KeplerianElements::from_cartesian(&state, GM_EARTH)?;
    let back = elements.try_to_cartesian(GM_EARTH)?;
    assert!((back.position - state.position).magnitude().value() < 1e-8);
    assert!((back.velocity - state.velocity).magnitude().value() < 1e-11);
    println!(
        "a = {:.3} km, e = {:.6}",
        elements.semi_major_axis.value(),
        elements.eccentricity.value()
    );
    Ok(())
}
