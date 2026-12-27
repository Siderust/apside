// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! First-order Gaussian DSST contributions (Danielson et al., 1995,
//! *Semianalytic Satellite Theory*). Freeze slow elements and the supplied
//! environment at one epoch. Uniform periodic trapezoidal quadrature in
//! mean longitude gives the zero harmonic and real Fourier coefficients.
//! Short periods have zero mean. Include n'(a) δa in the longitude equation.
//!
//! Use smooth nonresonant forcing, prograde elements with e ≤ 0.8 and i ≤ 90°.
//! Grid size and harmonic cutoff are independent. Double both until the
//! observable converges. Aliasing and omitted higher-order coupling are
//! not bounded by the Kepler tolerance. No interpolation or extrapolation.
use crate::{
    averaging::Auxiliary,
    equinoctial::{basis, Equinoctial, MeanLongitude},
    perturbation::{Correction, Error, Identity, Model},
    variation::{AngularRate, Rates},
};
use affn::centers::ReferenceCenter;
use alloc::{format, string::String};
use core::f64::consts::TAU;
pub use principia::{frames::InertialFrame, state::Acceleration, DynamicsState};
use qtty::{
    angular::Radians,
    dynamics::{InverseSeconds, KmPerSeconds},
    length::Kilometers,
};
#[cfg(not(any(feature = "std", test)))]
use qtty::{Real, Transcendental};
pub use tempoch_core::{ContinuousScale, Time};
/// A mean orbit in one specified reference system. The model list
/// supplied to prepare defines the theory and must accompany this value.
#[derive(Clone, Copy, Debug)]
pub struct Orbit<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> {
    /// Slow epoch. Every point in the averaging integral has this epoch.
    pub epoch: Time<S>,
    /// Semi-major axis, eccentricity pair, inclination pair and mean longitude.
    pub elements: Equinoctial<C, F, MeanLongitude>,
}
/// Explicit Fourier truncation and quadrature resolution.
#[derive(Clone, Copy, Debug)]
pub struct Grid {
    /// Uniform nodes per revolution, 8 through 4096.
    pub nodes: u16,
    /// Highest positive harmonic, strictly below Nyquist.
    pub harmonics: u16,
}
impl Grid {
    pub(crate) fn check(self) -> Result<(), Error> {
        if !(8..=4096).contains(&self.nodes)
            || self.harmonics == 0
            || self.harmonics >= (self.nodes.div_ceil(2))
        {
            Err(Error::Context)
        } else {
            Ok(())
        }
    }
}
/// A frozen, nonresonant acceleration. The Gaussian adapter supplies
/// averaging and reconstruction. Do not include central gravity.
pub trait Frozen<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> {
    /// Validate the full orbital domain, including data coverage.
    fn check(&self, x: &Orbit<S, C, F>) -> Result<(), Error>;
    /// Acceleration in km/s² on the unperturbed ellipse.
    fn sample(&self, s: &DynamicsState<S, C, F>) -> Result<Acceleration<F>, Error>;
}
/// One immutable first-order contribution.
pub struct Gaussian<A> {
    force: A,
    grid: Grid,
    source: String,
    config: String,
}
pub(crate) const THEORY: &str = "gaussian-v1/mean-longitude/zero-average";
impl<A> Gaussian<A> {
    pub(crate) fn new(force: A, grid: Grid, source: &str, config: String) -> Result<Self, Error> {
        grid.check()?;
        if source.trim().is_empty() || config.trim().is_empty() {
            return Err(Error::Context);
        }
        Ok(Self {
            force,
            grid,
            source: source.into(),
            config: format!("{config}/{grid:?}"),
        })
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> Orbit<S, C, F> {
    pub(crate) fn motion(&self) -> Result<f64, Error> {
        let (hi, lo) = self.epoch.raw_seconds_pair();
        let [k, h] = self.elements.eccentricity().0;
        let [q, p] = self.elements.inclination().0;
        if !hi.is_finite() || !lo.is_finite() {
            return Err(Error::Context);
        }
        if k * k + h * h > 0.8 * 0.8 || p * p + q * q > 1. {
            return Err(Error::Unsupported);
        }
        Ok(Auxiliary::new(&self.elements)
            .map_err(|_| Error::Unsupported)?
            .kepler()
            .value())
    }
    pub(crate) fn at(&self, l: f64) -> Result<DynamicsState<S, C, F>, Error> {
        let e = &self.elements;
        let sample = Equinoctial::from_mean_longitude(
            e.semi_major_axis(),
            e.eccentricity(),
            e.inclination(),
            Radians::new(l),
            e.mu(),
        )
        .map_err(|_| Error::Context)?
        .to_true_longitude(Default::default())
        .map_err(|_| Error::Unsupported)?
        .to_cartesian()
        .map_err(|_| Error::NonFinite)?;
        Ok(DynamicsState::new(
            self.epoch,
            sample.position,
            sample.velocity,
        ))
    }
    // Differentiate the energy, angular momentum pole and eccentricity
    // vector with position fixed. The equinoctial basis rotates about the
    // pole at (cos i−1) Ωdot. All kernel lengths are km and times seconds.
    pub(crate) fn instantaneous(
        &self,
        s: &DynamicsState<S, C, F>,
        acc: Acceleration<F>,
        n: f64,
    ) -> Result<[f64; 6], Error> {
        let e = &self.elements;
        let a = e.semi_major_axis().value();
        let mu = e.mu().value();
        let [k, h] = e.eccentricity().0;
        let [q, p] = e.inclination().0;
        let [x, y] = basis([q, p]).map_err(|_| Error::Unsupported)?;
        let r = s.position.as_array().map(|u| u.value());
        let v = s.velocity.as_array().map(|u| u.value());
        let f = acc.as_array().map(|u| u.value());
        let j = cross(r, v);
        let w = scale(j, 1. / norm(j));
        let dj = cross(r, f);
        let dw = scale(sub(dj, scale(w, dot(w, dj))), 1. / norm(j));
        let dq = (-dw[1] - q * dw[2]) / (1. + w[2]);
        let dp = (dw[0] - p * dw[2]) / (1. + w[2]);
        let spin = 2. * (q * dp - p * dq) / (1. + q * q + p * p);
        let de = scale(sub(cross(f, j), cross(dj, v)), 1. / mu);
        let dk = dot(de, x) - h * spin;
        let dh = dot(de, y) + k * spin;
        let b = (1. - k * k - h * h).sqrt();
        let dl = -2. * dot(r, f) / (n * a * a) + (k * dh - h * dk) / (1. + b) + b * spin;
        let out = [2. * a * a / mu * dot(v, f), dk, dh, dq, dp, dl];
        if out.iter().all(|u| u.is_finite()) {
            Ok(out)
        } else {
            Err(Error::NonFinite)
        }
    }
}
pub(crate) fn rates([a, k, h, q, p, l]: [f64; 6]) -> Result<Rates, Error> {
    let r = Rates {
        axis: KmPerSeconds::new(a),
        eccentricity: [k, h].map(InverseSeconds::new),
        inclination: [q, p].map(InverseSeconds::new),
        longitude: AngularRate::new(l),
    };
    if r.is_finite() {
        Ok(r)
    } else {
        Err(Error::NonFinite)
    }
}
pub(crate) fn correction([a, k, h, q, p, l]: [f64; 6]) -> Result<Correction, Error> {
    if ![a, k, h, q, p, l].iter().all(|u| u.is_finite()) {
        return Err(Error::NonFinite);
    }
    Ok(Correction {
        axis: Kilometers::new(a),
        eccentricity: [k, h],
        inclination: [q, p],
        longitude: Radians::new(l),
    })
}
impl<A> Gaussian<A> {
    fn project<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
        &self,
        x: &Orbit<S, C, F>,
        longitude: Option<Radians>,
    ) -> Result<[f64; 6], Error>
    where
        A: Frozen<S, C, F>,
    {
        self.prepare(x)?;
        let n = x.motion()?;
        let count = f64::from(self.grid.nodes);
        let mut sum = [0.; 6];
        for i in 0..self.grid.nodes {
            let l = TAU * f64::from(i) / count;
            let s = x.at(l)?;
            let r = x.instantaneous(&s, self.force.sample(&s)?, n)?;
            let weight = if let Some(angle) = longitude {
                let mut first = 0.;
                let mut second = 0.;
                for j in 1..=self.grid.harmonics {
                    let j = f64::from(j);
                    let (sin, cos) = (j * (angle.value() - l)).sin_cos();
                    first += 2. * sin / (j * n);
                    second -= 2. * cos / (j * n * j * n);
                }
                sum[5] -= 1.5 * n / x.elements.semi_major_axis().value() * second * r[0] / count;
                first
            } else {
                1.
            };
            for (total, rate) in sum.iter_mut().zip(r) {
                *total += rate * weight / count;
            }
        }
        Ok(sum)
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame, A: Frozen<S, C, F>>
    Model<Orbit<S, C, F>> for Gaussian<A>
{
    fn identity(&self) -> Identity<'_> {
        Identity {
            theory: THEORY,
            source: &self.source,
            configuration: &self.config,
        }
    }
    fn prepare(&self, x: &Orbit<S, C, F>) -> Result<(), Error> {
        x.motion()?;
        self.force.check(x)
    }
    fn mean_rates(&self, x: &Orbit<S, C, F>) -> Result<Rates, Error> {
        rates(self.project(x, None)?)
    }
    fn short_period(&self, x: &Orbit<S, C, F>, l: Radians) -> Result<Correction, Error> {
        correction(self.project(x, Some(l))?)
    }
}

/// Dot product in the Gaussian variational kernel after typed extraction.
#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product in the Gaussian variational kernel.
#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Euclidean norm in the Gaussian variational kernel.
#[inline]
fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Scalar multiplication in the Gaussian variational kernel.
#[inline]
fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// Difference of two arrays in the Gaussian variational kernel.
#[inline]
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
