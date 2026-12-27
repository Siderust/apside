// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Compare analytic transport to a centered difference of Gaussian propagation.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    conversion::*,
    dsst::*,
    perturbation::Model,
    qtty::{angular::Radians, length::Kilometers, GravitationalParameter, J2Coefficient, Second},
    sensitivity::*,
    zonal::Zonal,
};
use support::*;
#[test]
fn tangent() {
    let x = orbit(8000., 0.1, 0.5);
    let end = x.epoch + Second::new(900.);
    let radius = Kilometers::new(6378.);
    let params = Parameters {
        mu: GravitationalParameter::zero(),
        j2: J2Coefficient::new(0.0001),
    };
    let d = Tangent {
        axis: Kilometers::new(2.),
        eccentricity: [0.02, 0.],
        inclination: [0.03, 0.],
        ..Default::default()
    };
    let map = Secular {
        source: &x,
        end,
        radius,
        j2: J2Coefficient::new(0.001),
    };
    let col = map.apply(d, params).unwrap();
    let solve = |u: f64| {
        let y = orbit(8000. + 2. * u, 0.1 + 0.02 * u, 0.5 + 0.03 * u);
        let j = [0.001 + 0.0001 * u];
        let field = Zonal::model(y.elements.mu(), radius, &j, GRID).unwrap();
        let models: [&dyn Model<Sample>; 1] = [&field];
        let input = bind(&models, y).unwrap();
        let result = propagate(
            &models,
            &input,
            end,
            Integration {
                tolerance: Tolerance {
                    axis: Kilometers::new(1e-10),
                    eccentricity: 1e-14,
                    inclination: 1e-14,
                    longitude: Radians::new(1e-13),
                },
                minimum: Second::new(1e-5),
                maximum: Second::new(500.),
                steps: 100,
                rejections: 10,
            },
        )
        .unwrap();
        let e = checked(&models, &result, end).unwrap().elements;
        [
            e.eccentricity().0[0],
            e.eccentricity().0[1],
            e.inclination().0[0],
            e.inclination().0[1],
            e.longitude().value(),
        ]
    };
    let plus = solve(1e-4);
    let minus = solve(-1e-4);
    for (i, v) in col
        .eccentricity
        .into_iter()
        .chain(col.inclination)
        .chain([col.longitude.value()])
        .enumerate()
    {
        assert!((v - (plus[i] - minus[i]) / 2e-4).abs() < 2e-10);
    }
    let central = Secular {
        j2: J2Coefficient::new(0.),
        ..map
    };
    let c = central
        .apply(
            d,
            Parameters {
                j2: J2Coefficient::new(0.),
                ..params
            },
        )
        .unwrap();
    assert!(
        (c.longitude.value() + 1.5 * (398600_f64 / 8000_f64.powi(3)).sqrt() * 900. * 2. / 8000.)
            .abs()
            < 1e-16
    );
    assert!(Secular {
        radius: Kilometers::new(8000.),
        ..map
    }
    .apply(d, params)
    .is_err());
}
