// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Analytical apsis speeds, plane rotations and propellant limits.
#![cfg(feature = "maneuvers")]
use apside::affn::{transform::BasisChange, Rotation3};
use apside::{
    affn::{cartesian::Position, frames::ICRS},
    impulsive::*,
    qtty::{acceleration::MetersPerSecondSquared, Second},
};
use principia::{attitude::Orientation, pointing::Fixed};
type State = MassiveState<TT, (), ICRS>;
fn epoch() -> Time<TT> {
    Time::from_raw_j2000_seconds(Second::new(8e8)).unwrap()
}
fn state(r: f64, v: f64) -> State {
    State {
        motion: DynamicsState::new(epoch(), Position::new(r, 0., 0.), Velocity::new(0., v, 0.)),
        mass: Mass::new(Kg::new(100.), Some(Kg::new(90.))).unwrap(),
    }
}
fn date() -> Trigger<TT> {
    Trigger::Date(epoch())
}
#[test]
fn transfer_apsides() {
    // μ=1, initial radius 1, final 4. Vis-viva at both ends of each arc.
    // Each sample uses axes with +X through that apsis.
    let circular = |r: f64| 1. / r.sqrt();
    let speed = |r: f64, other: f64| (2. / r - 2. / (r + other)).sqrt();
    for radii in [&[1., 4.][..], &[1., 9., 4.][..]] {
        for (j, &r) in radii.iter().enumerate() {
            let v = if j == 0 {
                circular(r)
            } else {
                speed(r, radii[j - 1])
            };
            let w = if j + 1 == radii.len() {
                circular(r)
            } else {
                speed(r, radii[j + 1])
            };
            let before = state(r, v);
            let after = Impulse::new(date(), Local(Velocity::<RTN>::new(0., w - v, 0.)), None)
                .fire(&before, Mode::ForwardReset)
                .unwrap();
            assert!((after.motion.velocity.y().value() - w).abs() < 1e-14);
            assert_eq!(after.mass.total(), before.mass.total());
            assert_eq!(after.motion.position.x().value(), r);
            assert_eq!(after.motion.epoch, epoch());
        }
    }
}
#[test]
fn planes() {
    for speed in [1., 1.2] {
        let before = state(1., 1.);
        let d = Velocity::<RTN>::new(0., -1., speed);
        let body = Fixed::<RTN, ICRS>(BasisChange::new(
            Rotation3::try_from_matrix([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]).unwrap(),
        ));
        let provider = Orientation(&body);
        let inertial = Inertial(Velocity::<ICRS>::new(0., -1., speed));
        for after in [
            Impulse::new(date(), inertial, None).fire(&before, Mode::ForwardReset),
            Impulse::new(date(), Local(d), None).fire(&before, Mode::ForwardReset),
            Impulse::new(date(), Body(d, &provider), None).fire(&before, Mode::ForwardReset),
        ] {
            let v = after.unwrap().motion.velocity;
            assert_eq!(v.y().value(), 0.);
            assert_eq!(v.z().value(), speed);
        }
    }
}
#[test]
fn atomic() {
    let engine = Exhaust::new(Second::new(100.), MetersPerSecondSquared::new(10.)).unwrap();
    let mut before = state(1., 1.);
    let delta = |x| Inertial(Velocity::<ICRS>::new(x, 0., 0.));
    let mut burn = Impulse::new(date(), delta(0.1), Some(engine));
    for mode in [Mode::Backward, Mode::ContinuousOnly] {
        assert!(matches!(burn.fire(&before, mode), Err(Error::Unsupported)))
    }
    for dt in [-1e-9, 1e-9] {
        before.motion.epoch = epoch() + Second::new(dt);
        assert!(matches!(
            burn.fire(&before, Mode::ForwardReset),
            Err(Error::Mismatch)
        ))
    }
    before.motion.epoch = epoch();
    let after = burn.fire(&before, Mode::ForwardReset).unwrap();
    assert!((after.mass.total().value() - 90.48374180359595).abs() < 1e-12);
    assert!(matches!(
        burn.fire(&after, Mode::ForwardReset),
        Err(Error::Spent)
    ));
    assert!(matches!(
        Impulse::new(date(), delta(1.), Some(engine)).fire(&before, Mode::ForwardReset),
        Err(Error::Reset(_))
    ));
    assert!(Impulse::new(date(), delta(f64::NAN), None)
        .fire(&before, Mode::ForwardReset)
        .is_err());
}
#[test]
fn sphere() {
    use apside::qtty::length::Kilometers as Km;
    let mut before = state(1., 1.);
    let radius = |crossing, target| {
        Trigger::Radius(Radius {
            target: Km::new(target),
            crossing,
            tolerance: Km::new(1e-9),
        })
    };
    let burn = |trigger| Impulse::new(trigger, Local(Velocity::<TNW>::new(0.1, 0., 0.)), None);
    let mut outbound = burn(radius(Crossing::Outbound, 1.));
    assert!(outbound.fire(&before, Mode::ForwardReset).is_err());
    before.motion.velocity = Velocity::new(1., 1., 0.);
    assert!(burn(radius(Crossing::Inbound, 1.))
        .fire(&before, Mode::ForwardReset)
        .is_err());
    assert!(burn(radius(Crossing::Outbound, 0.))
        .fire(&before, Mode::ForwardReset)
        .is_err());
    before.motion.epoch = epoch() + Second::new(f64::NAN);
    assert!(matches!(
        outbound.fire(&before, Mode::ForwardReset),
        Err(Error::Invalid)
    ));
    before.motion.epoch = epoch();
    outbound.fire(&before, Mode::ForwardReset).unwrap();
}
