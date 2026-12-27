// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Central limit and analytical secular precession.
use apside::{
    affn::frames::ICRS,
    averaging::*,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector},
    qtty::{
        angular::Radians,
        dynamics::{GravitationalParameter, SpecificOrbitalEnergy as E},
        length::Kilometers,
    },
    variation::Rates,
};
fn aux(e: f64, q: f64) -> Result<Auxiliary, Error> {
    Auxiliary::new(
        &Equinoctial::<(), ICRS>::new(
            Kilometers::new(4.),
            EccentricityVector([e, 0.]),
            InclinationVector([q, 0.]),
            Radians::zero(),
            GravitationalParameter::new(16.),
        )
        .unwrap(),
    )
}
#[test]
fn central() {
    for e in [0., 0.6] {
        let a = aux(e, 0.5).unwrap();
        assert_eq!(
            a.factors(),
            (
                apside::qtty::dynamics::SpecificAngularMomentum::new(8.),
                (1. - e * e).sqrt(),
                1.25
            )
        );
        assert_eq!(a.kepler().value(), 0.5);
        assert_eq!(a.rates(Gradient::default()).unwrap(), Rates::default());
    }
    assert!(aux(1. - 1e-14, 0.).is_err());
}
#[test]
fn actions() {
    // R = A−G rotates periapsis at 1 rad/s with no longitude drift.
    // R = G−H rotates the node at 1 rad/s with fixed periapsis longitude.
    let a = aux(0.6, 0.5).unwrap();
    for (da, dk, dq, dh, dp) in [(0.8, 6., 0., 0.6, 0.), (1.28, -2.4, 8.192, 0., 0.5)] {
        let r = a
            .rates(Gradient {
                log_axis: E::new(da),
                eccentricity: [E::new(dk), E::zero()],
                inclination: [E::new(dq), E::zero()],
            })
            .unwrap();
        assert!((r.eccentricity[1].value() - dh).abs() < 1e-14);
        assert!((r.inclination[1].value() - dp).abs() < 1e-14);
        assert!(r.longitude.value().abs() < 1e-14);
    }
    assert!(a
        .rates(Gradient {
            log_axis: E::new(f64::NAN),
            ..Default::default()
        })
        .is_err());
}
#[test]
fn coefficients() {
    // Closed factorial expression for n=4, s=0,2,4.
    for (s, v) in [(0, 3. / 8.), (1, 0.), (2, -1. / 48.), (4, 1. / 384.)] {
        assert_eq!(vns(4, s), Ok(v))
    }
    assert_eq!(vns(65, 0), Err(Error::Index));
    assert_eq!(vns(1, 2), Err(Error::Index));
}
#[test]
fn independent_of_fast_coordinate() {
    let x = Equinoctial::<(), ICRS>::new(
        Kilometers::new(7000.),
        EccentricityVector([0.4, 0.2]),
        InclinationVector([0.2, 0.3]),
        Radians::new(1.),
        GravitationalParameter::new(398600.),
    )
    .unwrap();
    let a = Auxiliary::new(&x).unwrap();
    let b = Auxiliary::new(&x.to_mean_longitude()).unwrap();
    assert_eq!(a.factors(), b.factors());
    assert_eq!(a.kepler(), b.kepler());
}
