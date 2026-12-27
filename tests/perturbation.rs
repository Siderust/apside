// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Synthetic superposition, lifecycle and failure contracts.
use apside::{
    perturbation::*,
    qtty::{angular::Radians, dynamics::KmPerSeconds, length::Kilometers, Second},
    variation::Rates,
};
struct Synthetic<'a>(&'a str, &'a str, f64);
impl Model<Second> for Synthetic<'_> {
    fn identity(&self) -> Identity<'_> {
        Identity {
            source: self.0,
            theory: self.1,
            configuration: match self.2 {
                1. => "linear/v1",
                2. => "linear/v2",
                _ => "invalid",
            },
        }
    }
    fn prepare(&self, t: &Second) -> Result<(), Error> {
        if t.value() >= 0. {
            Ok(())
        } else {
            Err(Error::Context)
        }
    }
    fn mean_rates(&self, t: &Second) -> Result<Rates, Error> {
        Ok(Rates {
            axis: KmPerSeconds::new(t.value() * self.2),
            ..Default::default()
        })
    }
    fn short_period(&self, _: &Second, l: Radians) -> Result<Correction, Error> {
        if self.0 == "secular" {
            return Err(Error::Unsupported);
        }
        Ok(Correction {
            axis: Kilometers::new(self.2 * l.value().cos()),
            ..Default::default()
        })
    }
}
#[test]
fn refresh() {
    let source = String::from("A");
    let a = Synthetic(&source, "prograde", 1.);
    let b = Synthetic("B", "prograde", 2.);
    let models: [&dyn Model<Second>; 2] = [&a, &b];
    let t = Second::new(1.);
    let p = prepare(&models, &t).unwrap();
    assert_eq!(
        p.identities().collect::<Vec<_>>(),
        [a.identity(), b.identity()]
    );
    assert_eq!(p.mean_rates().unwrap().axis.value(), 3.);
    assert!(p.update(&Second::new(-1.)).is_err());
    assert_eq!(
        p.update(&Second::new(2.))
            .unwrap()
            .mean_rates()
            .unwrap()
            .axis
            .value(),
        6.
    );
    assert_eq!(p.short_period(Radians::zero()).unwrap().axis.value(), 3.);
    assert_eq!(
        p.short_period(Radians::new(f64::NAN)),
        Err(Error::NonFinite)
    );
    assert!(prepare(&[&a, &a], &t).is_err());
    assert!(prepare(&[&a, &Synthetic("B", "retrograde", 2.)], &t).is_err());
    assert!(prepare(&[&Synthetic("", "x", 1.)], &t).is_err());
    assert_eq!(
        prepare(&[&Synthetic("secular", "x", 1.)], &t)
            .unwrap()
            .short_period(Radians::zero()),
        Err(Error::Unsupported)
    );
    let bad = Synthetic("A", "x", f64::NAN);
    let set: [&dyn Model<Second>; 1] = [&bad];
    let p = prepare(&set, &t).unwrap();
    assert_eq!(p.mean_rates(), Err(Error::NonFinite));
    assert_eq!(p.short_period(Radians::zero()), Err(Error::NonFinite));
}
