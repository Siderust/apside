// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Closed two-body and secular node solutions at exact endpoints.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    conversion::*,
    dsst::*,
    perturbation::Model,
    qtty::{angular::Radians, length::Kilometers, Second},
    zonal::Zonal,
};
use support::*;
#[test]
fn propagate_mean() {
    let x = orbit(8000., 0.1, 0.5);
    let mu = x.elements.mu();
    let m = Zonal::model(mu, Kilometers::new(6378.), &[0.001], GRID).unwrap();
    let models: [&dyn Model<Sample>; 1] = [&m];
    let policy = Integration {
        tolerance: Tolerance {
            axis: Kilometers::new(1e-8),
            eccentricity: 1e-12,
            inclination: 1e-12,
            longitude: Radians::new(1e-12),
        },
        minimum: Second::new(1e-6),
        maximum: Second::new(600.),
        steps: 100,
        rejections: 10,
    };
    let n = (398600_f64 / 8000_f64.powi(3)).sqrt();
    for seconds in [9000., -9000., 0.] {
        let end = x.epoch + Second::new(seconds);
        let y = propagate(&[], &bind(&[], x).unwrap(), end, policy).unwrap();
        assert_eq!(y.context().epoch, end);
        let osc = reconstruct(&[], &y, end).unwrap();
        assert!(
            (osc.coordinates.longitude().value()
                - (0.3 + n * seconds).rem_euclid(core::f64::consts::TAU))
            .abs()
                < 1e-11
        );
    }
    let mean = bind(&models, x).unwrap();
    let end = x.epoch + Second::new(3600.);
    assert!(propagate(&[], &mean, end, policy).is_err());
    assert!(propagate(&models, &mean, end, Integration { steps: 1, ..policy }).is_err());
    let y = propagate(&models, &mean, end, policy).unwrap();
    let [q, p] = checked(&models, &y, end).unwrap().elements.inclination().0;
    let node = -1.5e-3 * n * (6378_f64 / (8000. * 0.99)).powi(2) * 0.6;
    assert!((p.atan2(q) - 3600. * node).abs() < 1e-10);
    assert!(reconstruct(&models, &y, end).is_ok());
}
