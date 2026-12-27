// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Deterministic reevaluation, simultaneous jumps and bounded turns.
#![cfg(feature = "maneuvers")]
use apside::{
    affn::{cartesian::*, frames::ICRS, transform::BasisChange, Rotation3},
    alignment::*,
    impulsive::{Crossing, Radius, Trigger},
    qtty::{length::Kilometers, Second},
    sequence::Policy,
    switching::*,
};
fn t(s: f64) -> Time<TT> {
    Time::from_raw_j2000_seconds(Second::new(s)).unwrap()
}
fn x(s: f64) -> DynamicsState<TT, (), ICRS> {
    DynamicsState::new(
        t(s),
        Position::new(7000., 0., 0.),
        Velocity::new(1., 7., 0.),
    )
}
fn hold(angle: f64) -> Mode<RTN, ICRS> {
    let (s, c) = angle.sin_cos();
    Mode::Hold(BasisChange::new(
        Rotation3::try_from_matrix([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]]).unwrap(),
    ))
}
fn jump(at: f64, priority: u32, target: Mode<RTN, ICRS>) -> Switch<TT, (), ICRS, RTN> {
    Switch {
        incoming: x(at),
        trigger: Trigger::Date(t(at)),
        priority,
        target,
        turn: None,
    }
}
fn turn(end: f64) -> Switch<TT, (), ICRS, RTN> {
    Switch {
        turn: Some(Turn {
            end: t(end),
            speed: Speed::new(1.),
            acceleration: Limit::new(1.),
        }),
        ..jump(0., 0, hold(1.))
    }
}
#[test]
fn jumps() {
    let first = hold(0.);
    let axis = Direction::new(1., 0., 0.).unwrap();
    let mut events = [
        jump(
            1.,
            2,
            Mode::Track(Law::Center, Pair(axis, Direction::new(0., 1., 0.).unwrap())),
        ),
        jump(1., 1, hold(0.5)),
    ];
    events[0].trigger = Trigger::Radius(Radius {
        target: Kilometers::new(7000.),
        tolerance: Kilometers::zero(),
        crossing: Crossing::Outbound,
    });
    assert!(Program::new(&first, (), &events, Policy::Reject).is_err());
    let p = Program::new(&first, (), &events, Policy::Priority).unwrap();
    for _ in 0..2 {
        for (side, expected) in [(Side::After, -1.), (Side::Before, 1.)] {
            assert_eq!(
                p.sample(&x(1.), side)
                    .unwrap()
                    .basis()
                    .apply_direction(axis)
                    .x(),
                expected
            );
        }
    }
}
#[test]
fn continuous() {
    let first = hold(0.);
    assert!(Program::new(&first, (), &[turn(0.1)], Policy::Reject).is_err());
    assert!(Program::new(
        &first,
        (),
        &[turn(5.), jump(2., 0, hold(1.))],
        Policy::Reject
    )
    .is_err());
    let commands = [turn(5.)];
    let p = Program::new(&first, (), &commands, Policy::Reject).unwrap();
    assert_eq!(p.boundaries().collect::<Vec<_>>(), [t(0.), t(5.)]);
    let s = p.sample(&x(2.5), Side::After).unwrap();
    assert!((s.rate().unwrap().z().value() - 0.375).abs() < 1e-14);
    assert_eq!(
        p.sample(&x(5.), Side::After)
            .unwrap()
            .rate()
            .unwrap()
            .z()
            .value(),
        0.
    );
}
#[test]
fn same_incoming_state() {
    let first = hold(0.);
    let mut events = [jump(1., 1, hold(1.)), jump(1., 2, hold(0.))];
    events[1].incoming.velocity = Velocity::new(0., 2., 0.);
    assert!(Program::new(&first, (), &events, Policy::Priority).is_err());
}
