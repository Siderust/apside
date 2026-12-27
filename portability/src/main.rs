// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Shared host and freestanding quarter-orbit smoke workload.
#![cfg_attr(target_os = "none", no_std, no_main)]

use apside::{
    affn::{
        cartesian::{Position, Velocity},
        frames::ICRS,
    },
    problem::KeplerProblem,
    qtty::{dynamics::GravitationalParameter, Second},
    state::CartesianState,
    transfer::try_escape_speed,
};

fn workload(radius: f64) {
    // Scaled circular orbit with μ = 1 km³/s² and radius 1 km.
    let mu = GravitationalParameter::new(1.);
    let state =
        CartesianState::<(), ICRS>::new(Position::new(radius, 0., 0.), Velocity::new(0., 1., 0.));
    let out = KeplerProblem::new(mu)
        .propagate(&state, Second::new(core::f64::consts::FRAC_PI_2))
        .unwrap();
    let speed = try_escape_speed(mu, state.position.x()).unwrap();
    core::hint::black_box((&out, speed));
    assert!(out.position.x().value().abs() < 1e-10);
    assert!((out.position.y().value() - 1.).abs() < 1e-10);
    assert!((out.velocity.x().value() + 1.).abs() < 1e-10);
    assert!((speed.value() - core::f64::consts::SQRT_2).abs() < 1e-12);
}

#[cfg(not(target_os = "none"))]
fn main() {
    workload(core::hint::black_box(1.));
}

// This standalone link probe owns the sole entry symbol. It assumes no
// board startup, memory map or peripheral initialization.
#[cfg(target_os = "none")]
#[no_mangle]
pub extern "C" fn _start() -> ! {
    workload(core::hint::black_box(1.));
    loop {
        core::hint::spin_loop()
    }
}
#[cfg(target_os = "none")]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! {
    loop {
        core::hint::spin_loop()
    }
}
