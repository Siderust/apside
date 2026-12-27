// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Analytical Cartesian error budgets and independent state differences.
#![cfg(feature = "maneuvers")]
use apside::{
    affn::{
        cartesian::{Direction, Displacement, Position},
        frames::ICRS,
    },
    finite::{Output, Thrust},
    impulsive::*,
    qtty::{
        acceleration::MetersPerSecondSquared, angular::Radians, length::Kilometers, KmPerSeconds,
        Second,
    },
    uncertainty::*,
};
use principia::{mass::MassRate, state::Acceleration};
fn state() -> MassiveState<TT, (), ICRS> {
    MassiveState {
        motion: DynamicsState::new(
            Time::from_raw_j2000_seconds(Second::zero()).unwrap(),
            Position::new(7000., 0., 0.),
            Velocity::new(2., 7., 0.),
        ),
        mass: Mass::new(Kg::new(100.), Some(Kg::new(50.))).unwrap(),
    }
}
fn engine() -> Exhaust {
    Exhaust::new(Second::new(100.), MetersPerSecondSquared::new(10.)).unwrap()
}
fn dv() -> Inertial<ICRS> {
    Inertial(Velocity::new(0.1, 0., 0.))
}
fn noise() -> Noise<ICRS> {
    Noise {
        magnitude: KmPerSeconds::new(0.01),
        rotation: (Direction::new(0., 0., 1.).unwrap(), Radians::new(0.02)),
        delay: Second::new(0.5),
    }
}
#[test]
fn budget() {
    let s = state();
    let t = Trigger::Date(s.motion.epoch);
    let reset = Reset::new(&s, &t, dv(), Some(engine()), None).unwrap();
    let cov = reset.covariance(&[], noise()).unwrap();
    let p = cov.orbital().to_row_major();
    for (i, sigma) in [(0, 0.05_f64), (3, 0.01), (4, 0.002)] {
        assert!((p[i][i] - sigma.powi(2)).abs() < 1e-16);
    }
    let fuel = |u| {
        principia::impulse::apply(&s, Velocity::new(u, 0., 0.), Some(engine()))
            .unwrap()
            .mass
            .total()
            .value()
    };
    let fd = (fuel(0.100001) - fuel(0.099999)) / 2e-6;
    assert!((cov.mass().variance.value() - (fd * 0.01).powi(2)).abs() < 1e-9);
    assert!(Reset::new(&s, &t, Inertial(Velocity::new(0., 0., 0.)), None, None).is_err());
}
#[test]
fn saltation() {
    let s = state();
    let post = principia::impulse::apply(&s, dv().0, None).unwrap();
    let flow = |x: &MassiveState<TT, (), ICRS>| {
        x.derivative(
            Acceleration::new(0., 0., 0.),
            Output::off().force,
            MassRate::zero(),
        )
        .unwrap()
    };
    let before = flow(&s);
    let after = flow(&post);
    let r = Trigger::Radius(Radius {
        target: Kilometers::new(7000.),
        tolerance: Kilometers::zero(),
        crossing: Crossing::Outbound,
    });
    let build = |g| {
        Reset::new(
            &s,
            &r,
            dv(),
            None,
            Some(Limits {
                before: &before,
                after: &after,
                grazing: KmPerSeconds::new(g),
            }),
        )
    };
    assert!(build(2.).is_err());
    let map = build(0.1).unwrap();
    let v = Column {
        position: Displacement::new(1., 0., 0.),
        velocity: Velocity::new(0., 0., 0.),
        mass: Kg::zero(),
    };
    assert!((map.transition().apply(&v).unwrap().position.x().value() - 1.05).abs() < 1e-15);
    assert!(map.covariance(&[], noise()).is_err());
}
#[test]
fn finite() {
    let s = state();
    let out = Output::engine(
        Thrust::new(100.),
        Direction::new(1., 0., 0.).unwrap(),
        engine(),
    )
    .unwrap();
    let flow = coast_burn(&s, out, Second::new(10.)).unwrap();
    let rocket = |m: f64| (m / (m - 1.)).ln();
    let fd = (rocket(100.001) - rocket(99.999)) / 0.002;
    assert!((flow.mass_partials().velocity.x().value() - fd).abs() < 1e-12);
    assert!(coast_burn(&s, out, Second::new(500.)).is_err());
}
