// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Use actual orbital representations to exercise compatibility checks.
#![cfg(feature = "mean-state")]
use apside::{
    affn::{
        cartesian::{Position, Velocity},
        centers::ReferenceCenter,
        frames::ICRS,
    },
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector, MeanLongitude},
    qtty::{
        angular::Radians,
        dynamics::{GravitationalParameter, J2Coefficient},
        length::Kilometers,
        Second,
    },
    semantics::{ContextError, Mean, MeanContext, MeanTheory, Time, TAI, TT},
    state::CartesianState,
};

#[derive(Debug, Clone, Copy)]
struct Site;
impl ReferenceCenter for Site {
    type Params = Option<Kilometers>;
    fn center_name() -> &'static str {
        "Site"
    }
}

struct CartesianTheory;
impl MeanTheory for CartesianTheory {
    type Coordinates = CartesianState<Site, ICRS>;
    type Scale = TAI;
    type Configuration = GravitationalParameter;
    fn valid(_: &Self::Coordinates, ctx: &MeanContext<Self>) -> bool {
        let mu = ctx.configuration.value();
        mu.is_finite() && mu > 0.
    }
    fn compatible(a: &Self::Configuration, b: &Self::Configuration) -> bool {
        a == b
    }
}

#[test]
fn cartesian_origin_and_epoch_are_checked() {
    let height = Some(Kilometers::new(1.));
    let coordinates = CartesianState::new(
        Position::new_with_params(height, 7000., 0., 0.),
        Velocity::new(0., 7.5, 0.),
    );
    // One nanosecond is smaller than the spacing of f64 at this epoch.
    let context = |offset| MeanContext::<CartesianTheory> {
        epoch: Time::try_from_raw_j2000_seconds_split(
            Second::new(800_000_000.),
            Second::new(offset),
        )
        .unwrap(),
        configuration: GravitationalParameter::new(398600.4418),
    };
    let state = Mean::new(coordinates, context(0.)).unwrap();
    assert_eq!(
        state
            .checked(&context(0.), &height)
            .unwrap()
            .position
            .x()
            .value(),
        7000.
    );
    assert_eq!(
        state
            .checked(&context(0.), &Some(Kilometers::new(2.)))
            .unwrap_err(),
        ContextError::Center
    );
    assert_eq!(
        state.checked(&context(1e-9), &height).unwrap_err(),
        ContextError::Epoch
    );
}

struct Harmonics;
#[derive(Clone, Copy, PartialEq)]
enum Field {
    Central,
    Oblate { j2: J2Coefficient },
}
#[derive(Clone, Copy, PartialEq)]
enum Realization {
    Icrf2,
    Icrf3,
}
#[derive(Clone, Copy, PartialEq)]
struct Settings {
    realization: Realization,
    field: Field,
    degree: u8,
    order: u8,
}
impl MeanTheory for Harmonics {
    type Coordinates = Equinoctial<(), ICRS, MeanLongitude>;
    type Scale = TT;
    type Configuration = Settings;
    fn valid(_: &Self::Coordinates, ctx: &MeanContext<Self>) -> bool {
        let settings = ctx.configuration;
        settings.order <= settings.degree
            && match settings.field {
                Field::Central => true,
                Field::Oblate { j2 } => j2.value().is_finite() && settings.degree >= 2,
            }
    }
    fn compatible(a: &Settings, b: &Settings) -> bool {
        a == b
    }
}

#[test]
fn equinoctial_configuration_is_theory_specific() {
    let elements = Equinoctial::from_mean_longitude(
        Kilometers::new(7000.),
        EccentricityVector([0.1, 0.2]),
        InclinationVector([0.2, 0.]),
        Radians::new(1.),
        GravitationalParameter::new(398600.4418),
    )
    .unwrap();
    let context = |configuration| MeanContext::<Harmonics> {
        epoch: Time::from_raw_j2000_seconds(Second::new(0.)).unwrap(),
        configuration,
    };
    let nominal = Settings {
        realization: Realization::Icrf3,
        field: Field::Oblate {
            j2: J2Coefficient::new(0.001),
        },
        degree: 4,
        order: 2,
    };
    let state = Mean::new(elements, context(nominal)).unwrap();
    assert_eq!(
        state
            .checked(&context(nominal), &())
            .unwrap()
            .longitude()
            .value(),
        1.
    );
    for changed in [
        Settings {
            realization: Realization::Icrf2,
            ..nominal
        },
        Settings {
            field: Field::Central,
            ..nominal
        },
        Settings {
            field: Field::Oblate {
                j2: J2Coefficient::new(0.002),
            },
            ..nominal
        },
        Settings {
            degree: 5,
            ..nominal
        },
        Settings {
            order: 1,
            ..nominal
        },
    ] {
        assert_eq!(
            state.checked(&context(changed), &()).unwrap_err(),
            ContextError::Configuration
        );
    }
    let non_finite = Settings {
        field: Field::Oblate {
            j2: J2Coefficient::new(f64::NAN),
        },
        ..nominal
    };
    assert!(matches!(
        Mean::new(elements, context(non_finite)),
        Err(ContextError::Invalid)
    ));
    let invalid = Settings {
        order: 5,
        ..nominal
    };
    assert!(matches!(
        Mean::new(elements, context(invalid)),
        Err(ContextError::Invalid)
    ));
    assert_eq!(
        state.checked(&context(invalid), &()).unwrap_err(),
        ContextError::Invalid
    );
}

#[test]
fn osculating_state_preserves_principia_epoch_and_origin() {
    use apside::semantics::Osculating;
    use principia::{state::Acceleration, DynamicsState, StateDerivative};

    let height = Some(Kilometers::new(1.));
    let initial: Osculating<CartesianState<Site, ICRS>, TAI> = Osculating {
        epoch: Time::try_from_raw_j2000_seconds_split(Second::new(800_000_000.), Second::new(1e-9))
            .unwrap(),
        coordinates: CartesianState::new(
            Position::new_with_params(height, 7000., 0., 0.),
            Velocity::new(0., 7.5, 0.),
        ),
    };
    let motion = DynamicsState::try_new(
        initial.epoch,
        initial.coordinates.position,
        initial.coordinates.velocity,
    )
    .unwrap();
    // Constant velocity makes this step exact and isolates the representation change.
    let dt = Second::new(2.);
    let derivative = StateDerivative::new(motion.velocity, Acceleration::new(0., 0., 0.));
    let next = motion.try_advance_with_epoch(&derivative, dt).unwrap();
    let result: Osculating<CartesianState<Site, ICRS>, TAI> = Osculating {
        epoch: next.epoch,
        coordinates: CartesianState::new(next.position, next.velocity),
    };
    assert_eq!(result.epoch, initial.epoch + dt);
    assert_ne!(
        result.epoch,
        Time::from_raw_j2000_seconds(Second::new(800_000_002.)).unwrap()
    );
    assert_eq!(result.coordinates.position.center_params(), &height);
    assert_eq!(result.coordinates.position.y(), Kilometers::new(15.));
}
