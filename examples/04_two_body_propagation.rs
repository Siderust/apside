// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Propagate a circular orbit through one period and check that it closes.
//!
//! Run with `cargo run --example 04_two_body_propagation`.
#![allow(clippy::print_stdout)]

use apside::{
    affn::{
        cartesian::{Position, Velocity},
        centers::ReferenceCenter,
        frames::ICRS,
    },
    qtty::dynamics::{KmPerSeconds, GM_EARTH},
    state::CartesianState,
};
use apside::{
    problem::KeplerProblem,
    qtty::length::Kilometers,
    transfer::{try_orbital_period, try_vis_viva_speed},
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
    let problem = KeplerProblem::<Earth, ICRS>::new(GM_EARTH);
    let radius = Kilometers::new(7000.0);
    // For a circle the semi-major axis equals the radius.
    let speed = try_vis_viva_speed(problem.mu(), radius, radius)?;
    let state = CartesianState::<Earth, ICRS>::new(
        Position::new(radius, Kilometers::zero(), Kilometers::zero()),
        Velocity::new(KmPerSeconds::zero(), speed, KmPerSeconds::zero()),
    );
    let period = try_orbital_period(&problem, radius)?;
    let out = problem.propagate(&state, period)?;
    let error = (out.position - state.position).magnitude();
    assert!(error.value() < 1e-6);
    println!(
        "Period = {:.2} s, position error = {:.3e} km",
        period.value(),
        error.value()
    );
    Ok(())
}
