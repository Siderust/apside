// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! First-order nonresonant DSST, Danielson et al. (1995), *Semianalytic
//! Satellite Theory*, §2.1. Use prograde (a,k,h,q,p,λ) with k+ih=e exp(iϖ),
//! q+ip=tan(i/2) exp(iΩ), λ=M+ϖ. The slow elements are held fixed over
//! a mean-longitude average dλ/(2π). In eccentric longitude F the weight
//! is (1-k cos F-h sin F)dF/(2π). Only the zero fast harmonic is retained.
//! Exclude resonances (slow combinations of λ and forcing phases),
//! dissipative forces and retrograde charts from this potential kernel.
//!
//! The disturbing function R enters the Hamiltonian as −R. Transforming
//! canonical actions A, A(1−B), AB(1−cos i) conjugate to λ, −ϖ, −Ω
//! gives the nonsingular gradient equations below. The fast angle is absent
//! from R so a is constant. Supply partials at fixed remaining elements.
//! This instantaneous kernel consumes only the slow shape and scale of an
//! already averaged ellipse. It does not interpret the input longitude.
//!
//! ```
//! use apside::{averaging::*,equinoctial::{EccentricityVector, Equinoctial, InclinationVector},affn::frames::ICRS,
//! qtty::{angular::Radians,length::Kilometers,dynamics::GravitationalParameter}};
//! let orbit=Equinoctial::<(),ICRS>::new(Kilometers::new(7000.),EccentricityVector([0.;2]),InclinationVector([0.;2]),
//! Radians::zero(),GravitationalParameter::new(398600.)).unwrap();
//! let aux=Auxiliary::new(&orbit).unwrap();
//! let mean = orbit.to_mean_longitude();
//! assert_eq!(Auxiliary::new(&mean).unwrap().factors(), aux.factors());
//! assert_eq!(aux.rates(Gradient::default()).unwrap().longitude.value(),0.);
//! assert!(aux.kepler().value()>0.);
//! ```
use crate::{
    equinoctial::Equinoctial,
    variation::{AngularRate, Rates},
};
use affn::{centers::ReferenceCenter, frames::ReferenceFrame};
use qtty::dynamics::{InverseSeconds, SpecificAngularMomentum, SpecificOrbitalEnergy as Energy};
#[cfg(not(any(feature = "std", test)))]
use qtty::Real;
/// Invalid domain or unrepresentable result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum Error {
    /// Ill-conditioned eccentricity or scale, or non-finite arithmetic.
    #[error("unsupported DSST shape, scale or gradient")]
    Domain,
    /// Expansion beyond the bounded recurrence.
    #[error("require 0 <= s <= n <= 64")]
    Index,
}
/// Derivatives of the averaged disturbing function in km²/s².
#[derive(Clone, Copy, Debug)]
pub struct Gradient {
    /// a times ∂R/∂a.
    pub log_axis: Energy,
    /// ∂R/∂(k,h).
    pub eccentricity: [Energy; 2],
    /// ∂R/∂(q,p).
    pub inclination: [Energy; 2],
}
/// Cached scale and shape, independent of fast longitude.
pub struct Auxiliary {
    a: SpecificAngularMomentum,
    b: f64,
    c: f64,
    n: AngularRate,
    e: [f64; 2],
    i: [f64; 2],
}
impl Auxiliary {
    /// Require 1−e² > 1e−12 and the validated equinoctial inclination chart.
    /// Use B/(1+B) factors to avoid subtracting nearly equal circular terms.
    pub fn new<C: ReferenceCenter<Params = ()>, F: ReferenceFrame, L>(
        orbit: &Equinoctial<C, F, L>,
    ) -> Result<Self, Error> {
        let [k, h] = orbit.eccentricity().0;
        let [q, p] = orbit.inclination().0;
        let axis = orbit.semi_major_axis().value();
        let a = (orbit.mu().value() * axis).sqrt();
        let n = a / axis / axis;
        let b2 = 1. - (k * k + h * h);
        if b2 <= 1e-12 || !a.is_finite() || !n.is_finite() || n <= 0. {
            return Err(Error::Domain);
        }
        Ok(Self {
            a: SpecificAngularMomentum::new(a),
            b: b2.sqrt(),
            c: 1. + q * q + p * p,
            n: AngularRate::new(n),
            e: [k, h],
            i: [q, p],
        })
    }
    /// A = √(μa), B = √(1−e²), C = 1+q²+p².
    pub fn factors(&self) -> (SpecificAngularMomentum, f64, f64) {
        (self.a, self.b, self.c)
    }
    /// Central contribution to dλ/dt in rad/s.
    pub fn kepler(&self) -> AngularRate {
        self.n
    }
    /// Perturbing mean rates at fixed averaged elements, excluding Kepler motion.
    pub fn rates(&self, g: Gradient) -> Result<Rates, Error> {
        let [k, h] = self.e;
        let [q, p] = self.i;
        let [rk, rh] = g.eccentricity;
        let [rq, rp] = g.inclination;
        let d = rq * q + rp * p;
        let b = self.b;
        let c = self.c;
        let cross = (rh * k - rk * h) * (c / (2. * b));
        let node = d * (c / (2. * b));
        let scale = c * c / (4. * b);
        let rate = |x: Energy| InverseSeconds::new(x.value() / self.a.value());
        let drift = (rk * k + rh * h) * (b / (1. + b)) + node - g.log_axis * 2.;
        let rates = Rates {
            eccentricity: [rate(-rh * b - node * h), rate(rk * b + node * k)],
            inclination: [rate(-rp * scale - cross * q), rate(rq * scale - cross * p)],
            longitude: AngularRate::new(rate(drift).value()),
            ..Default::default()
        };
        if rates.is_finite() {
            Ok(rates)
        } else {
            Err(Error::Domain)
        }
    }
}
/// Danielson V(n,s) for nonnegative degree n and expansion index s.
/// Odd n−s vanishes. Recur from V(0,0)=1 to avoid factorial overflow.
pub fn vns(n: u32, s: u32) -> Result<f64, Error> {
    if n > 64 || s > n {
        return Err(Error::Index);
    }
    if (n - s) % 2 == 1 {
        return Ok(0.);
    }
    let mut v = 1.;
    for j in 1..=s {
        v /= f64::from(2 * j)
    }
    for j in (s..n).step_by(2) {
        v *= -f64::from(j - s + 1) / f64::from(j + s + 2)
    }
    Ok(v)
}
impl Default for Gradient {
    fn default() -> Self {
        Self {
            log_axis: Energy::zero(),
            eccentricity: [Energy::zero(); 2],
            inclination: [Energy::zero(); 2],
        }
    }
}
