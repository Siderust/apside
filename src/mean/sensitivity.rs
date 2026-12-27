// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Directional derivatives of the first-order secular J₂ solution at
//! fixed epochs. Central motion is the J₂ = 0 limit. The mean pairs rotate
//! by ϖdot Δt and Ωdot Δt. Differentiate their angles and the unwrapped
//! mean longitude analytically, avoiding divisions by e and sin i.
//! This is the continuous average, independent of Gaussian grid error.
//! The input column is a simultaneous perturbation per unit dimensionless
//! parameter. Applying the map to coordinate basis columns yields an STM.
//!
//! For reconstructed elements z = y + δ(y,p), the output tangent would
//! be (I + δ_y) dy + δ_p dp. An osculating input additionally requires
//! solving (I + δ_y) dy = dz − δ_p dp at the source. These terms vanish
//! only for the unperturbed model. This API returns **mean** tangents only.
//! Do not transport across chart boundaries, resonances, model changes,
//! event resets or singular inversions. No covariance independence is assumed.
use crate::{gaussian::*, perturbation::Error};
use affn::centers::ReferenceCenter;
use qtty::{angular::Radians, length::Kilometers, GravitationalParameter, J2Coefficient};
#[cfg(not(any(feature = "std", test)))]
use qtty::{Real, Transcendental};
/// One tangent in the source or target mean chart.
#[derive(Clone, Copy, Debug)]
pub struct Tangent {
    /// Semi-major axis variation in km.
    pub axis: Kilometers,
    /// Eccentricity vector variation.
    pub eccentricity: [f64; 2],
    /// Inclination chart variation.
    pub inclination: [f64; 2],
    /// Local unwrapped longitude variation.
    pub longitude: Radians,
}
/// Independent physical parameter variations at fixed reference radius.
#[derive(Clone, Copy, Debug)]
pub struct Parameters {
    /// Central parameter variation in km³/s².
    pub mu: GravitationalParameter,
    /// Dimensionless zonal variation.
    pub j2: J2Coefficient,
}
/// Linearization at a specified mean orbit with fixed inertial +Z pole.
pub struct Secular<'a, S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> {
    /// Nominal mean orbit including source epoch.
    pub source: &'a Orbit<S, C, F>,
    /// Fixed target epoch on the same scale.
    pub end: Time<S>,
    /// Equatorial radius.
    pub radius: Kilometers,
    /// Unnormalized zonal coefficient. All other terms are zero.
    pub j2: J2Coefficient,
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> Secular<'_, S, C, F> {
    /// Apply the mean-state Jacobian and parameter columns together.
    /// See Vallado, Fundamentals of Astrodynamics and Applications, secular J2 rates.
    pub fn apply(&self, d: Tangent, params: Parameters) -> Result<Tangent, Error> {
        let x = &self.source.elements;
        let n = self.source.motion()?;
        let t = (self.end - self.source.epoch).value();
        let [k, h] = x.eccentricity().0;
        let [q, p] = x.inclination().0;
        let [dk, dh] = d.eccentricity;
        let [dq, dp] = d.inclination;
        let e2 = k * k + h * h;
        let b = (1. - e2).sqrt();
        let c = 1. + q * q + p * p;
        let a = x.semi_major_axis().value();
        let r = self.radius.value();
        if !r.is_finite() || r <= 0. || a * (1. - e2.sqrt()) <= r || e2 >= 0.64 || c >= 2. {
            return Err(Error::Unsupported);
        }
        let da = d.axis.value() / a;
        let dn = n * (0.5 * params.mu.value() / x.mu().value() - 1.5 * da);
        let db = -(k * dk + h * dh) / b;
        let cos = 2. / c - 1.;
        let dc = -4. * (q * dq + p * dp) / (c * c);
        let scale = 0.75 * n * (r / (a * b * b)).powi(2);
        let g = self.j2.value() * scale;
        let dg = scale * params.j2.value() + g * (dn / n - 2. * da - 4. * db / b);
        let node = -2. * g * cos;
        let dnode = -2. * (dg * cos + g * dc);
        let peri = node + g * (5. * cos * cos - 1.);
        let dperi = dnode + dg * (5. * cos * cos - 1.) + 10. * g * cos * dc;
        let dm = dn + (dg * b + g * db) * (3. * cos * cos - 1.) + 6. * g * b * cos * dc;
        let rotate = |[u, v]: [f64; 2], [du, dv]: [f64; 2], rate: f64, dr: f64| {
            let (s, c) = (rate * t).sin_cos();
            let x = du - v * dr * t;
            let y = dv + u * dr * t;
            [c * x - s * y, s * x + c * y]
        };
        let out = Tangent {
            axis: d.axis,
            eccentricity: rotate([k, h], [dk, dh], peri, dperi),
            inclination: rotate([q, p], [dq, dp], node, dnode),
            longitude: d.longitude + Radians::new(t * (dm + dperi)),
        };
        if !out.axis.is_finite()
            || !out.longitude.is_finite()
            || !out
                .inclination
                .iter()
                .chain(&out.eccentricity)
                .all(|v| v.is_finite())
        {
            return Err(Error::NonFinite);
        }
        Ok(out)
    }
}
impl Default for Tangent {
    fn default() -> Self {
        Self {
            axis: Kilometers::zero(),
            eccentricity: [0.; 2],
            inclination: [0.; 2],
            longitude: Radians::zero(),
        }
    }
}
