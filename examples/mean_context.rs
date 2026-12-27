// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Check supplied mean elements before passing them to a model.
//! The example describes provenance only. It does not compute an average.
use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector, MeanLongitude},
    qtty::{
        angular::Radians,
        dynamics::{GravitationalParameter, J2Coefficient},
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
    let mu = GravitationalParameter::new(398_600.441_8);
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
}
