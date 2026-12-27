// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Independent axial perturber and eccentric quadrature convergence.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    affn::{cartesian::Position, frames::ICRS},
    gaussian::Grid,
    perturbation::*,
    qtty::{angular::Radians, GravitationalParameter, Second},
    semantics::TT,
    third_body::*,
    variation::Rates,
};
use support::*;
#[test]
fn differential() {
    let d = 384400_f64;
    let build = |mu, offset, grid| {
        External::model(
            "remote",
            "frozen",
            GravitationalParameter::new(mu),
            move |t| {
                Ok(Source::<TT, (), ICRS> {
                    epoch: t + Second::new(offset),
                    position: Position::new(0., 0., d),
                })
            },
            grid,
        )
        .unwrap()
    };
    let m = build(4902., 0., GRID);
    for a in [26560., 42164.] {
        let x = orbit(a, 0., 0.);
        let n = (398600. / a.powi(3)).sqrt();
        let strength = 4902. / (a * a + d * d).powf(1.5);
        assert!((m.mean_rates(&x).unwrap().longitude.value() - 2. * strength / n).abs() < 1e-20);
        let c = m.short_period(&x, Radians::zero()).unwrap();
        assert!((c.eccentricity[0] - strength / (n * n)).abs() < 1e-16);
        assert_eq!(
            build(0., 0., GRID).mean_rates(&x).unwrap(),
            Rates::default()
        );
        assert!(build(1., 1., GRID).prepare(&x).is_err());
    }
    let x = orbit(26000., 0.7, 0.3);
    let fine = build(
        4902.,
        0.,
        Grid {
            nodes: 512,
            harmonics: 48,
        },
    );
    let r = m.mean_rates(&x).unwrap();
    let f = fine.mean_rates(&x).unwrap();
    assert!((r.longitude.value() - f.longitude.value()).abs() < 1e-17);
    assert!(m.prepare(&orbit(d, 0., 0.)).is_err());
    let zero = build(0., 0., GRID);
    let models: [&dyn Model<Sample>; 1] = [&zero];
    assert_eq!(
        prepare(&models, &x).unwrap().mean_rates().unwrap(),
        Rates::default()
    );
}

/// For an equatorial ellipse the axial body's differential in-plane
/// acceleration is radial. Its normal component changes inclination only.
/// From the eccentricity vector, de_y/dt = -h R cos(f)/μ. Integrate in
/// eccentric anomaly E with dM = (r/a)dE, independently of the model's
/// mean-longitude grid and equinoctial projection.
#[test]
fn eccentric_orbit_with_active_j2() {
    use apside::{qtty::length::Kilometers, zonal::Zonal};
    let (a, e, d, mu) = (26000_f64, 0.7_f64, 384400_f64, 398600_f64);
    let x = orbit(a, e, 0.);
    let body = External::model(
        "remote",
        "axial",
        GravitationalParameter::new(4902.),
        move |epoch| {
            Ok(Source::<TT, (), ICRS> {
                epoch,
                position: Position::new(0., 0., d),
            })
        },
        Grid {
            nodes: 512,
            harmonics: 48,
        },
    )
    .unwrap();
    let z = Zonal::model(
        x.elements.mu(),
        Kilometers::new(6378.),
        &[0.001],
        Grid {
            nodes: 512,
            harmonics: 48,
        },
    )
    .unwrap();
    let h = (mu * a * (1. - e * e)).sqrt();
    let reference = |nodes: u32| {
        let mut sum = 0.;
        for k in 0..nodes {
            let cos_e = (core::f64::consts::TAU * (f64::from(k) + 0.5) / f64::from(nodes)).cos();
            let weight = 1. - e * cos_e;
            let r = a * weight;
            sum += h / mu * 4902. * a * (cos_e - e) * weight / (r * r + d * d).powf(1.5);
        }
        sum / f64::from(nodes)
    };
    let expected = reference(512);
    // Absolute reciprocal seconds. Check reference refinement before
    // allowing 1e-17 for the separate mean-anomaly quadrature.
    assert!((expected - reference(256)).abs() < 1e-20);
    assert!((body.mean_rates(&x).unwrap().eccentricity[1].value() - expected).abs() < 1e-17);
    let models: [&dyn Model<Sample>; 2] = [&body, &z];
    let combined = prepare(&models, &x).unwrap();
    // Equatorial longitude of periapsis advances at 3 n J2 (R/p)² / 2.
    let p = a * (1. - e * e);
    let zonal = e * 1.5 * (mu / a.powi(3)).sqrt() * 0.001 * (6378. / p).powi(2);
    assert!(
        (combined.mean_rates().unwrap().eccentricity[1].value() - zonal - expected).abs() < 1e-17
    );
    let l = x.elements.longitude();
    let sum = body.short_period(&x, l).unwrap().eccentricity[0]
        + z.short_period(&x, l).unwrap().eccentricity[0];
    assert_eq!(combined.short_period(l).unwrap().eccentricity[0], sum);
}
