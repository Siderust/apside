// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Axisymmetric gravity about inertial +Z. Unnormalized J₂,…,Jₙ
//! multiply −Pₙ(sin latitude). Principia consumes C̄ₙ₀ = −Jₙ/√(2n+1).
//! Only the perturbation is projected. The coefficient slice fixes degree,
//! independently of the Gaussian harmonic cutoff. See [crate::gaussian].
//!
//! ```
//! use apside::{zonal::Zonal,gaussian::Grid,qtty::{length::Kilometers,GravitationalParameter}};
//! let model=Zonal::model(GravitationalParameter::new(398600.),Kilometers::new(6378.),
//! &[1.08263e-3],Grid{nodes:64,harmonics:12}).unwrap();
//! ```
use crate::{gaussian::*, perturbation::Error};
use affn::centers::ReferenceCenter;
use alloc::format;
use principia::{GravityFieldProvider, PrincipiaError};
#[cfg(not(any(feature = "std", test)))]
use qtty::Real;
use qtty::{length::Kilometers, GravitationalParameter};
/// Truncated external gravity field, degrees 2 through 64.
pub struct Zonal<'a> {
    mu: GravitationalParameter,
    radius: Kilometers,
    j: &'a [f64],
}
impl<'a> Zonal<'a> {
    /// Build from finite dimensionless J coefficients starting at J₂.
    pub fn model(
        mu: GravitationalParameter,
        radius: Kilometers,
        j: &'a [f64],
        grid: Grid,
    ) -> Result<Gaussian<Self>, Error> {
        if j.is_empty()
            || j.len() > 63
            || !j.iter().all(|v| v.is_finite())
            || !radius.is_finite()
            || radius.value() <= 0.
            || !mu.is_finite()
            || mu.value() <= 0.
        {
            return Err(Error::Context);
        }
        Gaussian::new(
            Self { mu, radius, j },
            grid,
            "zonal",
            format!("J/v1/{}/{}/{j:?}", mu.value(), radius.value()),
        )
    }
}
impl GravityFieldProvider for Zonal<'_> {
    fn mu(&self) -> GravitationalParameter {
        self.mu
    }
    fn reference_radius(&self) -> Kilometers {
        self.radius
    }
    fn max_degree(&self) -> usize {
        self.j.len() + 1
    }
    fn max_order(&self) -> usize {
        0
    }
    fn c_normalized(&self, n: usize, m: usize) -> Result<f64, PrincipiaError> {
        if m != 0 || n > self.max_degree() {
            return Err(PrincipiaError::InvalidGravityRequest {
                reason: "outside zonal truncation",
            });
        }
        Ok(if n < 2 {
            0.
        } else {
            -self.j[n - 2] / ((2 * n + 1) as f64).sqrt()
        })
    }
    fn s_normalized(&self, n: usize, m: usize) -> Result<f64, PrincipiaError> {
        self.c_normalized(n, m).map(|_| 0.)
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> Frozen<S, C, F>
    for Zonal<'_>
{
    fn check(&self, x: &Orbit<S, C, F>) -> Result<(), Error> {
        let [k, h] = x.elements.eccentricity().0;
        if x.elements.mu() != self.mu
            || x.elements.semi_major_axis() * (1. - (k * k + h * h).sqrt()) <= self.radius
        {
            return Err(Error::Context);
        }
        Ok(())
    }
    fn sample(&self, s: &DynamicsState<S, C, F>) -> Result<Acceleration<F>, Error> {
        principia::spherical_harmonic_acceleration(
            &s.position,
            self.max_degree() as u32,
            0,
            &self.constants(),
            self,
            self.radius,
        )
        .map_err(|_| Error::Context)
    }
}
