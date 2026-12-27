// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Solve M = E − e sin(E) for an ellipse and check the residual in radians.
//!
//! Run with `cargo run --example 01_anomaly_solve`.
#![allow(clippy::print_stdout)]

use apside::anomaly::{kepler_elliptic, AnomalyOptions, MeanAnomaly};
use apside::Eccentricity;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let ecc = Eccentricity::new_elliptic(0.2)?;
    for m in [0.0, 0.5, 1.0, 1.5] {
        let e = kepler_elliptic(MeanAnomaly::from_value(m), ecc, AnomalyOptions::default())?;
        let residual = e.value() - ecc.value() * e.value().sin() - m;
        assert!(residual.abs() < 1e-12);
        println!("M = {m:.3} rad -> E = {:.6} rad", e.value());
    }
    Ok(())
}
