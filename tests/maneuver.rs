//! Right-handed local axes and epoch handling.
#![cfg(feature = "maneuvers")]
use apside::{
    affn::{
        cartesian::{Direction, Position, Velocity},
        frames::{ECEF, ICRS},
    },
    maneuver::{body_direction, impulse, Axes, EventState},
    qtty::dynamics::KmPerSeconds,
    state::CartesianState,
};
fn state(r: f64, v: f64) -> CartesianState<(), ICRS> {
    CartesianState::new(Position::new(r, 0., 0.), Velocity::new(1., v, 0.))
}
#[test]
fn basis_and_impulses() {
    let s = state(7000., 1.);
    let event = EventState::Before(&s);
    let a = core::f64::consts::FRAC_1_SQRT_2;
    for (axes, expected) in [
        (Axes::Rtn, [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]),
        (Axes::Vnc, [[a, a, 0.], [0., 0., 1.], [a, -a, 0.]]),
        (Axes::Tnw, [[a, a, 0.], [-a, a, 0.], [0., 0., 1.]]),
    ] {
        for (j, row) in expected.iter().enumerate() {
            let mut input = [0.; 3];
            input[j] = 1.;
            let direction = event.resolve(axes, input).unwrap();
            let speed = KmPerSeconds::new(0.1);
            let local = impulse(direction, speed).unwrap();
            let inertial = impulse(Direction::<ICRS>::from_array(*row).unwrap(), speed).unwrap();
            for (x, y) in local.as_array().iter().zip(inertial.as_array()) {
                assert!((*x - *y).value().abs() < 1e-15);
            }
        }
    }
}
#[test]
fn invalid_local_or_body_context() {
    for s in [state(0., 1.), state(1., 0.), state(f64::NAN, 1.)] {
        assert!(EventState::After(&s)
            .resolve(Axes::Rtn, [1., 0., 0.])
            .is_err());
    }
    let axis = Direction::<ECEF>::new(1., 0., 0.).unwrap();
    let output = Direction::<ICRS>::new(0., 1., 0.).unwrap();
    assert!(body_direction(axis, &1, |_, _| Some((0, output))).is_err());
    assert!(body_direction(axis, &1, |_, _| Some((1, output))).is_ok());
    assert!(impulse(output, KmPerSeconds::new(-1.)).is_err());
}

#[test]
fn state_side_changes_the_velocity_axis() {
    let pre = state(7000., 1.);
    let post = state(7000., -1.);
    let before = EventState::Before(&pre);
    let after = EventState::After(&post);
    assert!(before.resolve(Axes::Tnw, [1., 0., 0.]).unwrap().y() > 0.);
    assert!(after.resolve(Axes::Tnw, [1., 0., 0.]).unwrap().y() < 0.);
    assert!(after.resolve(Axes::Vnc, [0.; 3]).is_err());
}
