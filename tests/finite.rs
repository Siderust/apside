// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Midpoint convergence against an ideal rocket in free space.
#![cfg(feature = "maneuvers")]
use apside::{
    affn::{
        cartesian::{Direction, Position},
        frames::ICRS,
    },
    finite::*,
    impulsive::*,
    qtty::{acceleration::MetersPerSecondSquared, length::Kilometers, Second},
    sequence::{Outcome, Speed},
};
use principia::state::Acceleration;
fn t(x: f64) -> Time<TT> {
    Time::from_raw_j2000_seconds(Second::new(x)).unwrap()
}
fn sample(time: f64, mass: f64) -> MassiveState<TT, (), ICRS> {
    MassiveState {
        motion: DynamicsState::new(
            t(time),
            Position::new(7000. + time, 0., 0.),
            Velocity::new(1., 7., 0.),
        ),
        mass: Mass::new(Kg::new(mass), Some(Kg::new(90.))).unwrap(),
    }
}
fn integrate(duration: f64, force: f64, steps: u32, ramp: bool) -> f64 {
    let mut burn = Burn {
        start: Trigger::Date(t(0.)),
        stop: Trigger::Date(t(duration)),
        maximum: Second::new(duration * 2.),
    }
    .ignite(&sample(0., 100.))
    .unwrap();
    let segment = Segment::new(
        t(0.),
        t(duration),
        Thrust::new(if ramp { 0. } else { force }),
        Thrust::new(if ramp { 2. * force } else { force }),
    )
    .unwrap();
    let exhaust = Exhaust::new(Second::new(100.), MetersPerSecondSquared::new(10.)).unwrap();
    let dt = duration / f64::from(steps);
    let mut dv = Speed::zero();
    let mut mass = sample(0., 100.).mass;
    for i in 0..steps {
        let u = (f64::from(i) + 0.5) * dt;
        let lost = force * if ramp { u * u / duration } else { u } / 1000.;
        let s = sample(u, 100. - lost);
        let (d, a) = burn
            .stage(&s, Acceleration::new(0., 0., 0.), |sample| {
                Ok(segment.evaluate(sample.motion.epoch, |_| {
                    Ok((Direction::new(u.cos(), u.sin(), 0.).unwrap(), exhaust))
                })?)
            })
            .unwrap();
        mass = mass.advance(d.rate, Second::new(dt)).unwrap();
        dv += a * Second::new(dt);
    }
    let end = sample(duration, mass.total().value());
    let (_, off) = burn
        .stage(&end, Acceleration::new(0., 0., 0.), |_| panic!())
        .unwrap();
    assert_eq!(off.value(), 0.);
    let report = burn.finish(&end, dv).unwrap();
    assert_eq!(report.outcome, Outcome::Complete);
    assert!((report.propellant.value() - force * duration / 1000.).abs() < 1e-10);
    assert!(matches!(burn.finish(&end, dv), Err(Error::Spent)));
    dv.value()
}
#[test]
fn profiles() {
    let ideal = (100_f64 / 99.).ln();
    for ramp in [false, true] {
        let coarse = integrate(10., 100., 8, ramp);
        let fine = integrate(10., 100., 128, ramp);
        assert!((fine - ideal).abs() < (coarse - ideal).abs() / 100.);
        assert!((fine - ideal).abs() < 4e-9);
    }
    assert!((integrate(1e-3, 1e6, 128, false) - ideal).abs() < 1e-10);
    assert!((integrate(1e5, 0.01, 128, false) - ideal).abs() < 1e-10);
}
#[test]
fn boundaries() {
    let radius = |r| {
        Trigger::Radius(Radius {
            target: Kilometers::new(r),
            tolerance: Kilometers::zero(),
            crossing: Crossing::Outbound,
        })
    };
    let arm = || {
        Burn {
            start: radius(7000.),
            stop: radius(7005.),
            maximum: Second::new(10.),
        }
        .ignite(&sample(0., 100.))
        .unwrap()
    };
    let mut b = arm();
    assert_eq!(b.deadline(), t(10.));
    assert_eq!(b.boundary(&sample(5., 99.)).unwrap(), Some(Stop::Event));
    assert_eq!(b.boundary(&sample(10., 99.)).unwrap(), Some(Stop::Limit));
    assert!(b.boundary(&sample(11., 99.)).is_err());
    assert!(b.finish(&sample(1., 99.), Speed::zero()).is_err());
    assert_eq!(
        b.finish(&sample(5., 90.), Speed::new(0.1)).unwrap().outcome,
        Outcome::Exhausted
    );
}
