// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Constant-density circular LEO, no atmospheric rotation.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    affn::frames::ICRS,
    drag::*,
    gaussian::DynamicsState,
    perturbation::*,
    qtty::{
        angular::Radians, area::SquareMeters, density::KilogramsPerCubicMeter, DragCoefficient,
    },
    semantics::TT,
    variation::Rates,
    zonal::Zonal,
};
use principia::mass::Kg;
use support::*;
#[test]
fn decay() {
    let x = orbit(6800., 0., 0.);
    let build = |rho| {
        Drag::model(
            "static/v1",
            move |s: &DynamicsState<TT, (), ICRS>| {
                Ok(Air {
                    density: KilogramsPerCubicMeter::new(rho),
                    relative: s.velocity,
                })
            },
            DragCoefficient::new(2.),
            SquareMeters::new(5.),
            Kg::new(100.),
            GRID,
        )
        .unwrap()
    };
    assert_eq!(build(0.).mean_rates(&x).unwrap(), Rates::default());
    assert!(build(-1.).mean_rates(&x).is_err());
    let m = build(1e-12);
    let z = Zonal::model(
        x.elements.mu(),
        apside::qtty::length::Kilometers::new(6378.),
        &[0.],
        GRID,
    )
    .unwrap();
    let models: [&dyn Model<Sample>; 2] = [&z, &m];
    let p = prepare(&models, &x).unwrap();
    let rate = p.mean_rates().unwrap();
    // dE/dt=v·a and E=−μ/(2a), convert SI m/s to km/s.
    let da = -1e-12 * 0.1 * (398600e9_f64 * 6800e3).sqrt() / 1000.;
    assert!((rate.axis.value() - da).abs() < 1e-16);
    let c = p.short_period(Radians::zero()).unwrap();
    assert!(c.axis.value().abs() < 1e-13);
    let n = (398600. / 6800_f64.powi(3)).sqrt();
    assert!((c.eccentricity[1] + da / (6800. * n)).abs() < 1e-15);

    // Repeat with active J2. At zero longitude the circular equatorial
    // radial force contributes 3 n J2 (R/a)² to the mean longitude rate
    // and 3/2 J2 (R/a)² to the periodic eccentricity along X. Check both
    // sources independently with absolute tolerances for Fourier roundoff.
    let j = 0.001 * (6378_f64 / 6800.).powi(2);
    let active = Zonal::model(
        x.elements.mu(),
        apside::qtty::length::Kilometers::new(6378.),
        &[0.001],
        GRID,
    )
    .unwrap();
    let models: [&dyn Model<Sample>; 2] = [&active, &m];
    let combined = prepare(&models, &x).unwrap();
    let rates = combined.mean_rates().unwrap();
    let delta = combined.short_period(Radians::zero()).unwrap();
    assert!((rates.longitude.value() - 3. * n * j).abs() < 1e-17);
    assert!((rates.axis.value() - da).abs() < 1e-16);
    assert!((delta.eccentricity[1] + da / (6800. * n)).abs() < 1e-15);
    assert!((delta.eccentricity[0] - 1.5 * j).abs() < 1e-15);
}
