// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Search a grid of departure dates and flight times for two circular trajectories.
//! Each provider evaluates a two-body orbit at seconds from a common origin.
//!
//! Run with `cargo run --example 06_transfer_search`.
#![allow(clippy::print_stdout)]

use apside::{
    affn::{cartesian::Position, frames::ICRS},
    lambert::LambertBranch,
    problem::KeplerProblem,
    qtty::{
        dynamics::GM_EARTH,
        length::{Kilometer, Kilometers},
        time::{Days, Hours},
        Second,
    },
    search::{lambert_search, CellOutcome, SearchGrid, TrajectoryProvider},
    transfer::{try_orbital_period, TransferError},
};

struct Circle {
    radius: Kilometers,
    phase_rad: f64,
}

impl TrajectoryProvider<(), ICRS> for Circle {
    type Error = TransferError;

    fn position_at(&self, t: Second) -> Result<Position<(), ICRS, Kilometer>, Self::Error> {
        let problem = KeplerProblem::<(), ICRS>::new(GM_EARTH);
        let period = try_orbital_period(&problem, self.radius)?;
        let theta = self.phase_rad + std::f64::consts::TAU * (t / period).value();
        Ok(Position::new(
            self.radius * theta.cos(),
            self.radius * theta.sin(),
            Kilometers::zero(),
        ))
    }
}

fn main() {
    let grid = SearchGrid {
        departures: (0..5).map(|i| Days::new(f64::from(i)).to()).collect(),
        flight_times: (1..=5).map(|i| Hours::new(f64::from(i)).to()).collect(),
    };
    let out = lambert_search(
        &Circle {
            radius: Kilometers::new(7000.0),
            phase_rad: 0.0,
        },
        &Circle {
            radius: Kilometers::new(9000.0),
            phase_rad: 0.8,
        },
        grid,
        GM_EARTH,
        LambertBranch::Prograde,
    );
    let successes = out
        .cells
        .iter()
        .flatten()
        .filter(|c| matches!(c, CellOutcome::Success(_)))
        .count();
    assert!(successes > 0);
    println!(
        "{}x{} grid, {successes} successful cells",
        out.grid.departures.len(),
        out.grid.flight_times.len()
    );
}
