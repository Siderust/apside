//! A 10 m/s transverse impulse at the positive X axis.
use apside::{
    affn::{
        cartesian::{Position, Velocity},
        frames::ICRS,
    },
    maneuver::{impulse, Axes, EventState},
    qtty::dynamics::KmPerSeconds,
    state::CartesianState,
};
fn main() {
    let state =
        CartesianState::<(), ICRS>::new(Position::new(7000., 0., 0.), Velocity::new(1., 7., 0.));
    let direction = EventState::Before(&state)
        .resolve(Axes::Rtn, [0., 1., 0.])
        .unwrap();
    let delta = impulse(direction, KmPerSeconds::new(0.01)).unwrap();
    assert_eq!(delta.y().value(), 0.01);
}
