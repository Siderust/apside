//! Check provenance before passing already averaged coordinates to a model.
use apside::{
    affn::frames::ICRS,
    semantics::{Mean, MeanContext},
    state::CartesianState,
};
#[derive(Clone, Copy, PartialEq, Eq)]
struct FirstOrder;
#[derive(Clone, Copy, PartialEq, Eq)]
struct TaiSecondsSinceJ2000(i64);
fn main() {
    let context = MeanContext::<_, FirstOrder>::new(
        TaiSecondsSinceJ2000(0),
        "example-v1",
        "earth-gravity-v1",
        1,
        1,
        "ICRS",
        "Earth",
    )
    .unwrap();
    let coordinates = CartesianState::<(), ICRS>::new(
        apside::affn::cartesian::Position::new(7000., 0., 0.),
        apside::affn::cartesian::Velocity::new(0., 7.5, 0.),
    );
    let mean = Mean::new(coordinates, context).unwrap();
    assert_eq!(mean.checked(&context).unwrap().position.x().value(), 7000.);
}
