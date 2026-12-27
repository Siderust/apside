// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Analytical limits and Cartesian closure for equinoctial coordinates.
use apside::{
    affn::{
        cartesian::{Position, Velocity},
        frames::ICRS,
    },
    equinoctial::{EccentricityVector, ElementError, Equinoctial, InclinationVector},
    qtty::{angular::Radians, dynamics::GravitationalParameter, length::Kilometers},
    state::CartesianState,
};
use core::f64::consts::{PI, TAU};
type Orbit = Equinoctial<(), ICRS>;
const MU: GravitationalParameter = GravitationalParameter::new(398600.4418);
fn orbit(e: [f64; 2], i: [f64; 2], angle: f64) -> Result<Orbit, ElementError> {
    Orbit::new(
        Kilometers::new(7000.),
        EccentricityVector(e),
        InclinationVector(i),
        Radians::new(angle),
        MU,
    )
}
#[test]
fn circular_and_equatorial_limits() {
    let circular = orbit([0.; 2], [0.; 2], -TAU - PI / 2.).unwrap();
    assert_eq!(circular.longitude().value(), 1.5 * PI);
    let s = circular.to_cartesian().unwrap();
    assert!((s.position.y().value() + 7000.).abs() < 1e-9);
    assert!((s.velocity.x().value() - (MU.value() / 7000.).sqrt()).abs() < 1e-12);
    for e in [[0.; 2], [1e-14, 0.], [0.2, -0.4]] {
        for i in [[0.; 2], [1e-14, 0.], [0.5, -0.2], [1.2, 0.3]] {
            let initial = orbit(e, i, 1.3).unwrap().to_cartesian().unwrap();
            let recovered = Orbit::from_cartesian(&initial, MU).unwrap();
            assert!((recovered.semi_major_axis().value() - 7000.).abs() < 1e-8);
            for j in 0..2 {
                assert!((recovered.eccentricity().0[j] - e[j]).abs() < 1e-13);
                assert!((recovered.inclination().0[j] - i[j]).abs() < 1e-13);
            }
            let result = recovered.to_cartesian().unwrap();
            for j in 0..3 {
                assert!(
                    (initial.position.as_array()[j] - result.position.as_array()[j])
                        .value()
                        .abs()
                        < 1e-8
                );
                assert!(
                    (initial.velocity.as_array()[j] - result.velocity.as_array()[j])
                        .value()
                        .abs()
                        < 1e-11
                );
            }
        }
    }
}
#[test]
fn rejects_invalid_inputs() {
    assert!(orbit([1., 0.], [0.; 2], 0.).is_err());
    assert!(orbit([0.; 2], [2e6, 0.], 0.).is_err());
    assert!(orbit([0.; 2], [0.; 2], f64::NAN).is_err());
    for (x, y) in [
        (0., 1.),
        (7000., 0.),
        (7000., -7.),
        (7000., 15.),
        (7000., f64::NAN),
    ] {
        let state = CartesianState::new(Position::new(x, 0., 0.), Velocity::new(0., y, 0.));
        assert!(Orbit::from_cartesian(&state, MU).is_err());
    }
}

#[test]
fn inclined_ellipse_matches_classical_rotation() {
    use apside::{elements::KeplerianElements, Eccentricity};
    let (node, periapsis, anomaly, inclination) = (0.7_f64, -0.3_f64, 1.8_f64, 0.9_f64);
    let classical = KeplerianElements::<(), ICRS>::new(
        Kilometers::new(7000.),
        Eccentricity::new(0.35).unwrap(),
        Radians::new(inclination),
        Radians::new(node),
        Radians::new(periapsis),
        Radians::new(anomaly),
    )
    .unwrap();
    let reference = classical.try_to_cartesian(MU).unwrap();
    let varpi = node + periapsis;
    let tilt = (inclination / 2.).tan();
    let expected = orbit(
        [0.35 * varpi.cos(), 0.35 * varpi.sin()],
        [tilt * node.cos(), tilt * node.sin()],
        varpi + anomaly,
    )
    .unwrap()
    .to_cartesian()
    .unwrap();
    for j in 0..3 {
        assert!(
            (reference.position.as_array()[j] - expected.position.as_array()[j])
                .value()
                .abs()
                < 1e-8
        );
        assert!(
            (reference.velocity.as_array()[j] - expected.velocity.as_array()[j])
                .value()
                .abs()
                < 1e-11
        );
    }
}

#[test]
fn mean_longitude_matches_quadrature_and_wraps() {
    use apside::anomaly::AnomalyOptions;
    // At E = π/2 and e = 1/2, M = π/2 - 1/2 and cos ν = -1/2.
    for varpi in [0.0_f64, -1.5] {
        let elements = orbit(
            [0.5 * varpi.cos(), 0.5 * varpi.sin()],
            [0.2, 0.1],
            varpi + 2. * PI / 3.,
        )
        .unwrap();
        let mean = elements.to_mean_longitude();
        let expected = (varpi + PI / 2. - 0.5).rem_euclid(TAU);
        assert!((mean.longitude().value() - expected).abs() < 1e-14);
        let back = mean.to_true_longitude(AnomalyOptions::default()).unwrap();
        assert!((back.longitude().value() - elements.longitude().value()).abs() < 1e-11);
        assert_eq!(back.inclination(), elements.inclination());
        assert_eq!(back.eccentricity(), elements.eccentricity());
    }
    let circular = orbit([0.; 2], [0.; 2], -0.1).unwrap();
    assert!(
        (circular.to_mean_longitude().longitude() - circular.longitude())
            .value()
            .abs()
            < 1e-14
    );
}

#[test]
fn nearly_parabolic_periapsis_preserves_angle() {
    let a = orbit([0.99999999, 0.], [0.; 2], 1.).unwrap();
    let b = a.to_mean_longitude();
    let c = b.to_true_longitude(Default::default()).unwrap();
    assert!((c.longitude().value() - 1.).abs() < 1e-10);
}
