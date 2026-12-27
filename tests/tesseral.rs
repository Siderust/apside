// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Equatorial C22 torque at synchronous and detuned rotation.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    perturbation::*,
    qtty::{angular::Radians, length::Kilometers},
    tesseral::*,
    variation::{AngularRate, Rates},
    zonal::Zonal,
};
use support::*;
#[test]
fn synchronous() {
    let a = 42164_f64;
    let x = orbit(a, 0., 0.);
    let n = (398600. / a.powi(3)).sqrt();
    let model = |factor, c| {
        Rotating::new(
            Term {
                mu: x.elements.mu(),
                radius: Kilometers::new(6378.),
                degree: 2,
                order: 2,
                coefficients: [c, 0.],
            },
            Spin {
                epoch: x.epoch,
                phase: Radians::zero(),
                speed: AngularRate::new(n * factor),
                band: AngularRate::new(1e-8),
            },
            GRID,
        )
        .unwrap()
    };
    let sync = model(1., 1e-6);
    let z = Zonal::model(x.elements.mu(), Kilometers::new(6378.), &[0.], GRID).unwrap();
    let models: [&dyn Model<Sample>; 2] = [&z, &sync];
    let rate = prepare(&models, &x).unwrap().mean_rates().unwrap();
    // dU/dλ for P̄22(0)=√15/2. Circular da/dt=2T/n.
    let amp = -4. * n * a * (6378. / a).powi(2) * 15_f64.sqrt() / 2. * 1e-6;
    assert!((rate.axis.value() - amp * 0.6_f64.sin()).abs() < 1e-14);
    let fast = model(0.7, 1e-6);
    assert_eq!(fast.mean_rates(&x).unwrap(), Rates::default());
    let c = fast.short_period(&x, x.elements.longitude()).unwrap();
    assert!((c.axis.value() + amp * 0.6_f64.cos() / (0.6 * n)).abs() < 1e-9);
    assert_eq!(model(1., 0.).mean_rates(&x).unwrap(), Rates::default());
}

/// Independent equatorial potential in km²/s², evaluated in body axes.
/// Differentiate along the orbit for synchronous torque. For detuned
/// motion integrate dU/dλ directly, choosing the zero-mean primitive.
#[test]
fn rotating_potential_with_active_j2() {
    let a = 42164_f64;
    let x = orbit(a, 0., 0.);
    let n = (398600. / a.powi(3)).sqrt();
    let radius = Kilometers::new(6378.);
    let scale = (6378. / a).powi(2);
    let z = Zonal::model(x.elements.mu(), radius, &[0.001], GRID).unwrap();
    let coeff = [1.2e-6, -0.8e-6];
    let phase = 0.7;
    let theta = x.elements.longitude().value() - phase;
    let potential = |angle: f64| {
        let (y, x) = angle.sin_cos();
        398600. / a * scale * 15_f64.sqrt() / 2.
            * (coeff[0] * (x * x - y * y) + 2. * coeff[1] * x * y)
    };
    for factor in [1., 0.7] {
        let gravity = Rotating::new(
            Term {
                mu: x.elements.mu(),
                radius,
                degree: 2,
                order: 2,
                coefficients: coeff,
            },
            Spin {
                epoch: x.epoch,
                phase: Radians::new(phase),
                speed: AngularRate::new(n * factor),
                band: AngularRate::new(1e-8),
            },
            GRID,
        )
        .unwrap();
        let models: [&dyn Model<Sample>; 2] = [&z, &gravity];
        let combined = prepare(&models, &x).unwrap();
        let rates = combined.mean_rates().unwrap();
        if factor == 1. {
            // h² truncation and roundoff in the centered difference are
            // below 1e-9 relative at this phase (axis rate in km/s).
            let h = 1e-5;
            let torque = (potential(theta + h) - potential(theta - h)) / (2. * h);
            assert!((rates.axis.value() - 2. * torque / (n * a)).abs() < 1e-14);
        } else {
            // Only J2 remains in the mean. Its circular equatorial
            // axis correction vanishes. Allow 1e-9 km for Fourier noise.
            assert!((rates.longitude.value() - 3. * n * 0.001 * scale).abs() < 1e-17);
            let d = combined.short_period(x.elements.longitude()).unwrap();
            let expected = 2. * potential(theta) / (n * a * (n - n * factor));
            assert!((d.axis.value() - expected).abs() < 1e-9);
        }
    }
}
