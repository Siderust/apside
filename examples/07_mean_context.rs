// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Check supplied mean elements before passing them to a model.
//! The example checks the expansion order without computing an average.
//!
//! Run with `cargo run --features mean-state --example 07_mean_context`.
#![allow(clippy::print_stdout)]

use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector, MeanLongitude},
    qtty::{
        angular::Radians,
        dynamics::{GravitationalParameter, J2Coefficient, GM_EARTH},
        length::Kilometers,
        Second,
    },
    semantics::{Mean, MeanContext, MeanTheory, Time, TT},
};

// The marker needs no equality or copying traits.
struct ZonalTheory;

#[derive(PartialEq)]
struct ZonalConfig {
    mu: GravitationalParameter,
    j2: J2Coefficient,
    truncation: Expansion,
}

#[derive(PartialEq)]
struct Expansion {
    eccentricity_order: u8,
    inclination_order: u8,
}

impl MeanTheory for ZonalTheory {
    type Coordinates = Equinoctial<(), ICRS, MeanLongitude>;
    type Scale = TT;
    type Configuration = ZonalConfig;

    fn valid(elements: &Self::Coordinates, context: &MeanContext<Self>) -> bool {
        let config = &context.configuration;
        config.mu == elements.mu() && config.j2.value().is_finite()
    }

    fn compatible(stored: &ZonalConfig, requested: &ZonalConfig) -> bool {
        stored == requested
    }
}

fn main() {
    let mu = GM_EARTH;
    let elements = Equinoctial::from_mean_longitude(
        Kilometers::new(7000.),
        EccentricityVector([0.01, 0.]),
        InclinationVector([0.2, 0.]),
        Radians::new(1.),
        mu,
    )
    .unwrap();
    let context = |eccentricity_order| MeanContext::<ZonalTheory> {
        epoch: Time::from_raw_j2000_seconds(Second::new(0.)).unwrap(),
        configuration: ZonalConfig {
            mu,
            j2: J2Coefficient::new(1.08263e-3),
            truncation: Expansion {
                eccentricity_order,
                inclination_order: 2,
            },
        },
    };
    let state = Mean::new(elements, context(4)).unwrap();
    assert!(state.checked(&context(4), &()).is_ok());
    assert!(state.checked(&context(6), &()).is_err());
    println!("Accepted eccentricity order 4 and rejected order 6 at the same TT epoch.");
}
