// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! One fully normalized tesseral or sectorial Stokes pair per model.
//! Compose distinct (degree, order) pairs through [crate::perturbation].
//! Uniform rotation about inertial +Z. Positive phase carries body X
//! toward inertial Y. No pole motion. Only exterior orbits are supported.
//!
//! Retain signed Fourier orders −H…H in mean longitude. For each order j,
//! retain frequencies |j n − m ω| ≤ band in the slow equations. Integrate
//! the remaining harmonics for short periods including n'(a) feedback.
//! Choose the band explicitly, keep the same resonance set throughout
//! the arc and split before crossing a band edge. Small divisors just
//! outside the band can invalidate first-order perturbation theory.
//! See [crate::gaussian] for sampling and orbit restrictions.
use crate::{
    gaussian::*,
    perturbation::{Correction, Error, Identity, Model},
    variation::{AngularRate, Rates},
};
use affn::centers::ReferenceCenter;
use alloc::{format, string::String};
use core::f64::consts::TAU;
use principia::{GravityFieldProvider, PrincipiaError};
use qtty::{angular::Radians, length::Kilometers, GravitationalParameter};
#[cfg(not(any(feature = "std", test)))]
use qtty::{Real, Transcendental};
/// Fully normalized external field term. Other coefficients are zero.
#[derive(Debug)]
pub struct Term {
    /// Central parameter in km³/s².
    pub mu: GravitationalParameter,
    /// Reference radius in km.
    pub radius: Kilometers,
    /// Degree from 2 through 64.
    pub degree: u32,
    /// Positive order up to degree.
    pub order: u32,
    /// Cosine and sine Stokes coefficients.
    pub coefficients: [f64; 2],
}
/// Phase origin and explicit resonance cutoff, in rad and rad/s.
pub struct Spin<S: ContinuousScale> {
    /// Epoch for the initial phase.
    pub epoch: Time<S>,
    /// Initial phase.
    pub phase: Radians,
    /// Constant signed speed.
    pub speed: AngularRate,
    /// Inclusive positive resonance half-width.
    pub band: AngularRate,
}
/// Validated harmonic and rotation.
pub struct Rotating<S: ContinuousScale> {
    term: Term,
    spin: Spin<S>,
    grid: Grid,
    source: String,
    config: String,
}
impl GravityFieldProvider for Term {
    fn mu(&self) -> GravitationalParameter {
        self.mu
    }
    fn reference_radius(&self) -> Kilometers {
        self.radius
    }
    fn max_degree(&self) -> usize {
        self.degree as usize
    }
    fn max_order(&self) -> usize {
        self.order as usize
    }
    fn c_normalized(&self, n: usize, m: usize) -> Result<f64, PrincipiaError> {
        self.coefficient(n, m, 0)
    }
    fn s_normalized(&self, n: usize, m: usize) -> Result<f64, PrincipiaError> {
        self.coefficient(n, m, 1)
    }
}
impl Term {
    fn coefficient(&self, n: usize, m: usize, k: usize) -> Result<f64, PrincipiaError> {
        if n > self.max_degree() || m > self.max_order() || m > n {
            return Err(PrincipiaError::InvalidGravityRequest {
                reason: "outside harmonic truncation",
            });
        }
        Ok(if n == self.max_degree() && m == self.max_order() {
            self.coefficients[k]
        } else {
            0.
        })
    }
    fn field<F: InertialFrame>(
        &self,
        [x, y, z]: [f64; 3],
        theta: f64,
    ) -> Result<Acceleration<F>, Error> {
        let (s, c) = theta.sin_cos();
        let [u, v, w] = principia::spherical_harmonic_acceleration_raw_km(
            [c * x + s * y, c * y - s * x, z],
            self.degree,
            self.order,
            &self.constants(),
            self,
            self.radius.value(),
        )
        .map_err(|_| Error::Context)?;
        Ok(Acceleration::new(c * u - s * v, s * u + c * v, w))
    }
}
impl<S: ContinuousScale> Rotating<S> {
    /// Validate model settings independently of the supplied orbit.
    pub fn new(term: Term, spin: Spin<S>, grid: Grid) -> Result<Self, Error> {
        grid.check()?;
        let (hi, lo) = spin.epoch.raw_seconds_pair();
        if !(2..=64).contains(&term.degree)
            || !(1..=term.degree).contains(&term.order)
            || !term.coefficients.iter().all(|v| v.is_finite())
            || ![
                hi.value(),
                lo.value(),
                spin.phase.value(),
                spin.speed.value(),
            ]
            .iter()
            .all(|v| v.is_finite())
            || [term.radius.value(), term.mu.value(), spin.band.value()]
                .iter()
                .any(|v| !v.is_finite() || *v <= 0.)
        {
            return Err(Error::Context);
        }
        let source = format!("stokes/{}/{}", term.degree, term.order);
        let config = format!(
            "rotating/v1/{term:?}/{grid:?}/{:?}/{:?}/{}/{}/{}",
            hi.value(),
            lo.value(),
            spin.phase.value(),
            spin.speed.value(),
            spin.band.value()
        );
        Ok(Self {
            term,
            spin,
            grid,
            source,
            config,
        })
    }
    fn project<C: ReferenceCenter<Params = ()>, F: InertialFrame>(
        &self,
        x: &Orbit<S, C, F>,
        short: Option<Radians>,
    ) -> Result<[f64; 6], Error> {
        self.prepare(x)?;
        let n = x.motion()?;
        let m = f64::from(self.term.order);
        let theta =
            self.spin.phase.value() + self.spin.speed.value() * (x.epoch - self.spin.epoch).value();
        let l = short.unwrap_or(x.elements.longitude()).value();
        let count = f64::from(self.grid.nodes);
        let mut sum = [0.; 6];
        let h = i32::from(self.grid.harmonics);
        for i in 0..self.grid.nodes {
            let u = TAU * f64::from(i) / count;
            let state = x.at(u)?;
            let r = state.position.as_array().map(|t| t.value());
            // Quadrature phases isolate the two components of a single m harmonic.
            let a = x.instantaneous(&state, self.term.field(r, theta)?, n)?;
            let b = x.instantaneous(&state, self.term.field(r, theta + TAU / (4. * m))?, n)?;
            for j in -h..=h {
                let j = f64::from(j);
                let freq = j * n - m * self.spin.speed.value();
                let slow = freq.abs() <= self.spin.band.value();
                if slow == short.is_some() {
                    continue;
                }
                let (s, c) = (j * (l - u)).sin_cos();
                for k in 0..6 {
                    let real = a[k] * c - b[k] * s;
                    sum[k] += if slow {
                        real / count
                    } else {
                        (a[k] * s + b[k] * c) / (count * freq)
                    };
                }
                if !slow {
                    sum[5] += 1.5 * n * (a[0] * c - b[0] * s)
                        / (x.elements.semi_major_axis().value() * count * freq * freq);
                }
            }
        }
        Ok(sum)
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> Model<Orbit<S, C, F>>
    for Rotating<S>
{
    fn identity(&self) -> Identity<'_> {
        Identity {
            source: &self.source,
            configuration: &self.config,
            theory: THEORY,
        }
    }
    fn prepare(&self, x: &Orbit<S, C, F>) -> Result<(), Error> {
        let n = x.motion()?;
        let [k, h] = x.elements.eccentricity().0;
        if x.elements.mu() != self.term.mu
            || x.elements.semi_major_axis() * (1. - (k * k + h * h).sqrt()) <= self.term.radius
            || self.spin.band.value() >= n / 2.
            || !((x.epoch - self.spin.epoch).value() * self.spin.speed.value()).is_finite()
        {
            return Err(Error::Context);
        }
        Ok(())
    }
    fn mean_rates(&self, x: &Orbit<S, C, F>) -> Result<Rates, Error> {
        rates(self.project(x, None)?)
    }
    fn short_period(&self, x: &Orbit<S, C, F>, l: Radians) -> Result<Correction, Error> {
        if !l.is_finite() {
            return Err(Error::NonFinite);
        }
        correction(self.project(x, Some(l))?)
    }
}
