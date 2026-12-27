// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Secular J2 against the classical nodal and apsidal rates.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    perturbation::*,
    qtty::{angular::Radians, length::Kilometers},
    variation::Rates,
    zonal::Zonal,
};
use support::*;
#[test]
fn secular() {
    let x = orbit(8000., 0.1, 0.5);
    let mu = x.elements.mu();
    let r = Kilometers::new(6378.);
    let zero = Zonal::model(mu, r, &[0.], GRID).unwrap();
    assert_eq!(zero.mean_rates(&x).unwrap(), Rates::default());
    assert_eq!(
        zero.short_period(&x, Radians::zero()).unwrap(),
        Correction::default()
    );
    let m = Zonal::model(mu, r, &[0.001], GRID).unwrap();
    let v = m.mean_rates(&x).unwrap();
    // Orekit 13.1.9 DSSTZonal(2,1,5), see tests/reference/zonal.py.
    // Allow 1e-8 km and 2e-12 in the other coordinates for harmonic roundoff.
    let d = m.short_period(&x, x.elements.longitude()).unwrap();
    assert!((d.axis.value() - 4.949439215627).abs() < 1e-8);
    for (got, want) in d
        .eccentricity
        .into_iter()
        .chain(d.inclination)
        .chain([d.longitude.value()])
        .zip([
            0.00043248234277617,
            0.0003470902741553513,
            0.0001245257183662,
            7.72878070221879e-05,
            0.000424596864773,
        ])
    {
        assert!((got - want).abs() < 2e-12);
    }
    let n = (398600_f64 / 8000_f64.powi(3)).sqrt();
    let factor = 0.001 * n * (6378_f64 / (8000. * 0.99)).powi(2);
    let node = -1.5 * factor * 0.6;
    let peri = 0.75 * factor * (5. * 0.36 - 1.);
    let mean = 0.75 * factor * 0.99_f64.sqrt() * (3. * 0.36 - 1.);
    assert!((v.inclination[1].value() - 0.5 * node).abs() < 2e-15);
    assert!((v.eccentricity[1].value() - 0.1 * (node + peri)).abs() < 2e-15);
    assert!((v.longitude.value() - node - peri - mean).abs() < 2e-15);
    assert!(v.axis.value().abs() < 2e-15);
    let j3 = Zonal::model(mu, r, &[0., -2.5e-6], GRID).unwrap();
    assert!(j3.mean_rates(&x).unwrap().eccentricity[0].value().abs() > 1e-12);
    assert!(m.prepare(&orbit(7000., 0.2, 0.)).is_err());
    assert!(Zonal::model(mu, r, &[], GRID).is_err());
}
#[test]
fn grid_and_orbit_domain() {
    use apside::gaussian::Grid;
    let x = orbit(8000., 0., 0.);
    let build = |grid| Zonal::model(x.elements.mu(), Kilometers::new(1000.), &[0.001], grid);
    for grid in [
        Grid {
            nodes: 6,
            harmonics: 1,
        },
        Grid {
            nodes: 64,
            harmonics: 32,
        },
        Grid {
            nodes: 128,
            harmonics: 0,
        },
    ] {
        assert!(matches!(build(grid), Err(Error::Context)));
    }
    let m = build(GRID).unwrap();
    assert!(matches!(
        m.prepare(&orbit(20000., 0.81, 0.)),
        Err(Error::Unsupported)
    ));
    assert!(matches!(
        m.prepare(&orbit(8000., 0., 1.01)),
        Err(Error::Unsupported)
    ));
}
