// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Additive first-order variations of prograde mean equinoctial elements.
use qtty::{
    dynamics::{InverseSeconds, KmPerSeconds},
    unit::{Radian, Second},
    Per, Quantity,
};
/// Mean longitude rate in radians per second.
pub type AngularRate = Quantity<Per<Radian, Second>>;
/// Perturbing rates only. Add the central mean motion once per orbit model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rates {
    /// Semi-major axis in km/s.
    pub axis: KmPerSeconds,
    /// Rates of e cos(ϖ), e sin(ϖ) in reciprocal seconds.
    pub eccentricity: [InverseSeconds; 2],
    /// Rates of tan(i/2) times (cos Ω, sin Ω) in reciprocal seconds.
    pub inclination: [InverseSeconds; 2],
    /// Perturbation of mean longitude rate.
    pub longitude: AngularRate,
}
impl Rates {
    /// Check every component, including results of superposition.
    pub fn is_finite(&self) -> bool {
        self.axis.is_finite()
            && self.longitude.is_finite()
            && self
                .eccentricity
                .iter()
                .chain(&self.inclination)
                .all(|x| x.is_finite())
    }
}
impl Default for Rates {
    fn default() -> Self {
        Self {
            axis: KmPerSeconds::zero(),
            eccentricity: [InverseSeconds::zero(); 2],
            inclination: [InverseSeconds::zero(); 2],
            longitude: AngularRate::zero(),
        }
    }
}
