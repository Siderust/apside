// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector},
    gaussian::*,
    qtty::{angular::Radians, length::Kilometers, GravitationalParameter, Second},
    semantics::TT,
};
pub(crate) type Sample = Orbit<TT, (), ICRS>;
pub(crate) const GRID: Grid = Grid {
    nodes: 128,
    harmonics: 24,
};
pub(crate) fn orbit(a: f64, e: f64, q: f64) -> Sample {
    Orbit {
        epoch: Time::from_raw_j2000_seconds(Second::zero()).unwrap(),
        elements: Equinoctial::from_mean_longitude(
            Kilometers::new(a),
            EccentricityVector([e, 0.]),
            InclinationVector([q, 0.]),
            Radians::new(0.3),
            GravitationalParameter::new(398600.),
        )
        .unwrap(),
    }
}
