//! Equatorial C22 torque at synchronous and detuned rotation.
#![cfg(feature = "dsst")]
mod support;
use apside::{
    perturbation::*,
    qtty::{angular::Radians, length::Kilometers},
    tesseral::*,
    variation::{AngularRate, Rates},
    zonal::Zonal,
};
use support::*;
#[test]
fn synchronous() {
    let a = 42164_f64;
    let x = orbit(a, 0., 0.);
    let n = (398600. / a.powi(3)).sqrt();
    let model = |factor, c| {
        Rotating::new(
            Term {
                mu: x.elements.mu(),
                radius: Kilometers::new(6378.),
                degree: 2,
                order: 2,
                coefficients: [c, 0.],
            },
            Spin {
                epoch: x.epoch,
                phase: Radians::zero(),
                speed: AngularRate::new(n * factor),
                band: AngularRate::new(1e-8),
            },
            GRID,
        )
        .unwrap()
    };
    let sync = model(1., 1e-6);
    let z = Zonal::model(x.elements.mu(), Kilometers::new(6378.), &[0.], GRID).unwrap();
    let models: [&dyn Model<Sample>; 2] = [&z, &sync];
    let rate = prepare(&models, &x).unwrap().mean_rates().unwrap();
    // dU/dλ for P̄22(0)=√15/2. Circular da/dt=2T/n.
    let amp = -4. * n * a * (6378. / a).powi(2) * 15_f64.sqrt() / 2. * 1e-6;
    assert!((rate.axis.value() - amp * 0.6_f64.sin()).abs() < 1e-14);
    let fast = model(0.7, 1e-6);
    assert_eq!(fast.mean_rates(&x).unwrap(), Rates::default());
    let c = fast.short_period(&x, x.elements.longitude()).unwrap();
    assert!((c.axis.value() + amp * 0.6_f64.cos() / (0.6 * n)).abs() < 1e-9);
    assert_eq!(model(1., 0.).mean_rates(&x).unwrap(), Rates::default());
}
