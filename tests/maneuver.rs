// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Right-handed local axes and epoch handling.
#![cfg(feature = "maneuvers")]
use apside::{
    affn::{
        cartesian::{Direction, Position, Velocity},
        frames::{ECEF, ICRS},
        transform::BasisChange,
        Rotation3,
    },
    maneuver::{
        impulse, AttitudeProvider, EventState, ManeuverError, OrbitalFrame, OrientationSample,
        Time, RTN, TNW, TT, VNC,
    },
    qtty::{dynamics::KmPerSeconds, Second},
    state::CartesianState,
};
type Event = EventState<(), ICRS, TT>;
fn epoch(offset: f64) -> Time<TT> {
    Time::try_from_raw_j2000_seconds_split(Second::new(800_000_000.), Second::new(offset)).unwrap()
}
fn state(r: f64, v: f64) -> CartesianState<(), ICRS> {
    CartesianState::new(Position::new(r, 0., 0.), Velocity::new(1., v, 0.))
}
fn check_axes<L: OrbitalFrame>(event: &Event, expected: [[f64; 3]; 3]) {
    for (j, row) in expected.iter().enumerate() {
        let mut input = [0.; 3];
        input[j] = 1.;
        let direction = event
            .resolve(Direction::<L>::from_array(input).unwrap())
            .unwrap();
        let speed = KmPerSeconds::new(0.1);
        let local = impulse(direction, speed).unwrap();
        let inertial = impulse(Direction::<ICRS>::from_array(*row).unwrap(), speed).unwrap();
        for (x, y) in local.as_array().iter().zip(inertial.as_array()) {
            assert!((*x - *y).value().abs() < 1e-15);
        }
    }
}
#[test]
fn basis_and_impulses() {
    let event = Event::before(state(7000., 1.), epoch(0.));
    let a = core::f64::consts::FRAC_1_SQRT_2;
    check_axes::<RTN>(&event, [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]);
    check_axes::<VNC>(&event, [[a, a, 0.], [0., 0., 1.], [a, -a, 0.]]);
    check_axes::<TNW>(&event, [[a, a, 0.], [-a, a, 0.], [0., 0., 1.]]);
}

fn check_geometry<L: OrbitalFrame>(event: &Event) {
    let basis = event.basis::<L>().unwrap();
    let [a, b, c] = *basis.rotation().as_matrix();
    let rows = [a, b, c];
    for (i, u) in rows.iter().enumerate() {
        for (j, v) in rows.iter().enumerate() {
            let dot: f64 = u.iter().zip(v).map(|(x, y)| x * y).sum();
            assert!((dot - f64::from(i == j)).abs() < 1e-14);
        }
    }
    let determinant = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    assert!((determinant - 1.).abs() < 1e-14);
    let d = Direction::<L>::new(-2., 3., 5.).unwrap();
    let back = basis.inverse().apply_direction(event.resolve(d).unwrap());
    assert!((back.dot(&d) - 1.).abs() < 1e-14);
}
#[test]
fn inclined_orbit() {
    let event = Event::before(
        CartesianState::new(
            Position::new(2000., -3000., 6000.),
            Velocity::new(5., 4., -2.),
        ),
        epoch(0.),
    );
    check_geometry::<RTN>(&event);
    check_geometry::<VNC>(&event);
    check_geometry::<TNW>(&event);
    let tnw = event
        .resolve(Direction::<TNW>::new(-2., 3., 5.).unwrap())
        .unwrap();
    let vnc = event
        .resolve(Direction::<VNC>::new(-2., 5., -3.).unwrap())
        .unwrap();
    assert!((tnw.dot(&vnc) - 1.).abs() < 1e-14);
}

#[test]
fn singular_and_nearly_radial() {
    for s in [
        state(0., 1.),
        state(1., 0.),
        state(1., 1e-20),
        state(f64::NAN, 1.),
        state(1., f64::INFINITY),
    ] {
        let event = Event::after(s, epoch(0.));
        assert!(event.basis::<RTN>().is_err());
        assert!(event.basis::<VNC>().is_err());
        assert!(event.basis::<TNW>().is_err());
    }
    check_geometry::<RTN>(&Event::before(state(7000., 1e-8), epoch(0.)));
}

struct Attitude(Option<Time<TT>>);
impl AttitudeProvider<ECEF, ICRS, TT> for Attitude {
    type Error = ();
    fn orientation(&self, requested: Time<TT>) -> Result<OrientationSample<ECEF, ICRS, TT>, ()> {
        assert_eq!(requested, epoch(0.));
        Ok(OrientationSample {
            epoch: self.0.ok_or(())?,
            body_to_inertial: BasisChange::new(
                Rotation3::try_from_matrix([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]]).unwrap(),
            ),
        })
    }
}
#[test]
fn exact_attitude_epoch_and_orientation() {
    let event = Event::before(state(7000., 1.), epoch(0.));
    let axis = Direction::<ECEF>::new(1., 0., 0.).unwrap();
    for sample in [None, Some(epoch(1e-9))] {
        assert!(matches!(
            event.body_direction(axis, &Attitude(sample)),
            Err(ManeuverError::Unavailable)
        ));
    }
    let output = event
        .body_direction(axis, &Attitude(Some(epoch(0.))))
        .unwrap();
    assert_eq!(output.as_array(), [0., 1., 0.]);
    for speed in [-1., f64::NAN, f64::INFINITY] {
        assert!(impulse(output, KmPerSeconds::new(speed)).is_err());
    }
}
#[test]
fn state_side_changes_the_velocity_axis() {
    let before = Event::before(state(7000., 1.), epoch(0.));
    let after = Event::after(state(7000., -1.), epoch(0.));
    let axis = Direction::<TNW>::new(1., 0., 0.).unwrap();
    assert!(before.resolve(axis).unwrap().y() > 0.);
    assert!(after.resolve(axis).unwrap().y() < 0.);
}

#[test]
fn invalid_epoch() {
    let t = epoch(0.) + Second::new(f64::NAN);
    for e in [
        Event::before(state(1., 1.), t),
        Event::after(state(1., 1.), t),
    ] {
        assert!(matches!(e.basis::<RTN>(), Err(ManeuverError::Invalid)));
    }
}
