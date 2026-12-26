//! Independent axial perturber and eccentric quadrature convergence.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    affn::{cartesian::Position, frames::ICRS},
    gaussian::Grid,
    perturbation::*,
    qtty::{angular::Radians, GravitationalParameter, Second},
    semantics::TT,
    third_body::*,
    variation::Rates,
};
use support::*;
#[test]
fn differential() {
    let d = 384400_f64;
    let build = |mu, offset, grid| {
        External::model(
            "remote",
            "frozen",
            GravitationalParameter::new(mu),
            move |t| {
                Ok(Source::<TT, (), ICRS> {
                    epoch: t + Second::new(offset),
                    position: Position::new(0., 0., d),
                })
            },
            grid,
        )
        .unwrap()
    };
    let m = build(4902., 0., GRID);
    for a in [26560., 42164.] {
        let x = orbit(a, 0., 0.);
        let n = (398600. / a.powi(3)).sqrt();
        let strength = 4902. / (a * a + d * d).powf(1.5);
        assert!((m.mean_rates(&x).unwrap().longitude.value() - 2. * strength / n).abs() < 1e-20);
        let c = m.short_period(&x, Radians::zero()).unwrap();
        assert!((c.eccentricity[0] - strength / (n * n)).abs() < 1e-16);
        assert_eq!(
            build(0., 0., GRID).mean_rates(&x).unwrap(),
            Rates::default()
        );
        assert!(build(1., 1., GRID).prepare(&x).is_err());
    }
    let x = orbit(26000., 0.7, 0.3);
    let fine = build(
        4902.,
        0.,
        Grid {
            nodes: 512,
            harmonics: 48,
        },
    );
    let r = m.mean_rates(&x).unwrap();
    let f = fine.mean_rates(&x).unwrap();
    assert!((r.longitude.value() - f.longitude.value()).abs() < 1e-17);
    assert!(m.prepare(&orbit(d, 0., 0.)).is_err());
    let zero = build(0., 0., GRID);
    let models: [&dyn Model<Sample>; 1] = [&zero];
    assert_eq!(
        prepare(&models, &x).unwrap().mean_rates().unwrap(),
        Rates::default()
    );
}
