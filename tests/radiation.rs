//! Uniform illumination in the equatorial plane.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    affn::{cartesian::Direction, frames::ICRS},
    perturbation::*,
    qtty::{
        angular::Radians, area::SquareMeters, length::Kilometers, pressure::Pascals, SrpCoefficient,
    },
    radiation::*,
    semantics::TT,
    variation::Rates,
    zonal::Zonal,
};
use principia::mass::Kg;
use support::*;
#[test]
fn illuminated() {
    let x = orbit(7000., 0., 0.);
    let build = |exposure, pressure| {
        Radiation::model(
            "fixed",
            move |epoch| {
                Ok(Sun::<TT, ICRS> {
                    epoch,
                    direction: Direction::new(1., 0., 0.).unwrap(),
                    distance: Kilometers::new(3e8),
                    exposure,
                })
            },
            Optics {
                pressure: Pascals::new(pressure),
                reference: Kilometers::new(1.5e8),
                area: SquareMeters::new(10.),
                mass: Kg::new(100.),
                cr: SrpCoefficient::new(1.2),
            },
            GRID,
        )
        .unwrap()
    };
    for m in [build(0., 4e-6), build(1., 0.)] {
        assert_eq!(m.mean_rates(&x).unwrap(), Rates::default());
        assert_eq!(
            m.short_period(&x, Radians::zero()).unwrap(),
            Correction::default()
        );
    }
    assert!(build(1.1, 4e-6).prepare(&x).is_err());
    let m = build(1., 4e-6);
    let z = Zonal::model(x.elements.mu(), Kilometers::new(6378.), &[0.], GRID).unwrap();
    let models: [&dyn Model<Sample>; 2] = [&z, &m];
    let p = prepare(&models, &x).unwrap();
    let n = (398600. / 7000_f64.powi(3)).sqrt();
    let acc = 4e-6 * 0.25 * 1.2 * 0.1 / 1000.;
    assert!(
        (p.mean_rates().unwrap().eccentricity[1].value() - 1.5 * acc / (n * 7000.)).abs() < 1e-21
    );
    assert!(
        (p.short_period(Radians::zero()).unwrap().axis.value() + 2. * acc / (n * n)).abs() < 1e-14
    );
}
