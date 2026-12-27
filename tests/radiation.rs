// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Uniform illumination in the equatorial plane.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    affn::{cartesian::Direction, frames::ICRS},
    perturbation::*,
    qtty::{
        angular::Radians, area::SquareMeters, length::Kilometers, pressure::Pascals, SrpCoefficient,
    },
    radiation::*,
    semantics::TT,
    variation::Rates,
    zonal::Zonal,
};
use principia::mass::Kg;
use support::*;
#[test]
fn illuminated() {
    let x = orbit(7000., 0., 0.);
    let build = |exposure, pressure| {
        Radiation::model(
            "fixed",
            move |epoch| {
                Ok(Sun::<TT, ICRS> {
                    epoch,
                    direction: Direction::new(1., 0., 0.).unwrap(),
                    distance: Kilometers::new(3e8),
                    exposure,
                })
            },
            Optics {
                pressure: Pascals::new(pressure),
                reference: Kilometers::new(1.5e8),
                area: SquareMeters::new(10.),
                mass: Kg::new(100.),
                cr: SrpCoefficient::new(1.2),
            },
            GRID,
        )
        .unwrap()
    };
    for m in [build(0., 4e-6), build(1., 0.)] {
        assert_eq!(m.mean_rates(&x).unwrap(), Rates::default());
        assert_eq!(
            m.short_period(&x, Radians::zero()).unwrap(),
            Correction::default()
        );
    }
    assert!(build(1.1, 4e-6).prepare(&x).is_err());
    let m = build(1., 4e-6);
    let z = Zonal::model(x.elements.mu(), Kilometers::new(6378.), &[0.], GRID).unwrap();
    let models: [&dyn Model<Sample>; 2] = [&z, &m];
    let p = prepare(&models, &x).unwrap();
    let n = (398600. / 7000_f64.powi(3)).sqrt();
    let acc = 4e-6 * 0.25 * 1.2 * 0.1 / 1000.;
    assert!(
        (p.mean_rates().unwrap().eccentricity[1].value() - 1.5 * acc / (n * 7000.)).abs() < 1e-21
    );
    assert!(
        (p.short_period(Radians::zero()).unwrap().axis.value() + 2. * acc / (n * n)).abs() < 1e-14
    );

    // Repeat with active J2. At zero longitude the circular equatorial
    // radial force contributes 3 n J2 (R/a)² to the mean longitude rate
    // and 3/2 J2 (R/a)² to the periodic eccentricity along X. Check both
    // sources independently with absolute tolerances for Fourier roundoff.
    let j = 0.001 * (6378_f64 / 7000.).powi(2);
    let active = Zonal::model(x.elements.mu(), Kilometers::new(6378.), &[0.001], GRID).unwrap();
    let models: [&dyn Model<Sample>; 2] = [&active, &m];
    let combined = prepare(&models, &x).unwrap();
    let rates = combined.mean_rates().unwrap();
    let delta = combined.short_period(Radians::zero()).unwrap();
    assert!((rates.longitude.value() - 3. * n * j).abs() < 1e-17);
    assert!((rates.eccentricity[1].value() - 1.5 * acc / (n * 7000.)).abs() < 1e-19);
    assert!((delta.axis.value() + 2. * acc / (n * n)).abs() < 1e-13);
    // Radiation along −X adds de_x/dt = acc sin(2λ)/(2na).
    let periodic_x = 1.5 * j - acc / (4. * n * n * 7000.);
    assert!((delta.eccentricity[0] - periodic_x).abs() < 1e-15);
}
