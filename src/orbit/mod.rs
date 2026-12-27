// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Instantaneous orbital state, classical and equinoctial elements, and transfers.

pub mod elements;
pub mod equinoctial;
#[cfg(feature = "alloc")]
pub mod search;
pub mod state;
pub mod transfer;

use crate::geometry;
use crate::qtty::{
    dimensionless::Ratio,
    dynamics::{
        GravitationalParameter, GravitationalParameterUnit, KmPerSecond, KmSquaredPerSecond,
    },
    length::Kilometer,
};
use affn::{
    cartesian::{Displacement, Vector, Velocity},
    frames::ReferenceFrame,
};

/// Laplace–Runge–Lenz vector divided by μ, for nonzero radius and positive μ.
fn eccentricity_vector<F: ReferenceFrame>(
    r: &Displacement<F, Kilometer>,
    v: &Velocity<F, KmPerSecond>,
    h: &Vector<F, KmSquaredPerSecond>,
    mu: GravitationalParameter,
) -> Vector<F, Ratio> {
    geometry::cross(v, h).to_unit::<GravitationalParameterUnit>() / mu - geometry::unit_vector(r)
}
