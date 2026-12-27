// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Frozen external point mass with differential gravity from Principia.
//! Supply the position relative to the orbital origin at the exact slow
//! epoch. The provider owns coverage and ephemeris revision. Re-evaluate
//! at each new epoch. No Legendre truncation. Require the perturber
//! outside the entire ellipse, slow over one revolution and nonresonant.
//! The caller must assess the frozen approximation and tiny tidal differences.
//! See [crate::gaussian] for the independent Fourier truncation.
use crate::{gaussian::*, perturbation::Error};
use affn::centers::ReferenceCenter;
use alloc::format;
pub use principia::environment::Source;
use principia::{AccelerationModel, PrincipiaError};
use qtty::GravitationalParameter;
#[cfg(not(any(feature = "std", test)))]
use qtty::Real;
/// Immutable mass and deterministic ephemeris callback.
pub struct External<P> {
    mu: GravitationalParameter,
    provider: P,
}
impl<P> External<P> {
    /// Use a unique body name and a stable ephemeris revision. Zero μ disables gravity.
    pub fn model(
        name: &str,
        revision: &str,
        mu: GravitationalParameter,
        provider: P,
        grid: Grid,
    ) -> Result<Gaussian<Self>, Error> {
        if name.trim().is_empty()
            || revision.trim().is_empty()
            || !mu.is_finite()
            || mu.value() < 0.
        {
            return Err(Error::Context);
        }
        Gaussian::new(
            Self { mu, provider },
            grid,
            &format!("third/{name}"),
            format!("point/v1/{revision}/{}", mu.value()),
        )
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame, P> Frozen<S, C, F>
    for External<P>
where
    P: Fn(Time<S>) -> Result<Source<S, C, F>, PrincipiaError>,
{
    fn check(&self, x: &Orbit<S, C, F>) -> Result<(), Error> {
        if self.mu.value() == 0. {
            return Ok(());
        }
        let b = (self.provider)(x.epoch).map_err(|_| Error::Context)?;
        let [k, h] = x.elements.eccentricity();
        let dist = crate::vec3::norm(b.position.as_array().map(|u| u.value()));
        if b.epoch != x.epoch
            || !dist.is_finite()
            || dist <= x.elements.semi_major_axis().value() * (1. + (k * k + h * h).sqrt())
        {
            return Err(Error::Context);
        }
        Ok(())
    }
    fn sample(&self, s: &DynamicsState<S, C, F>) -> Result<Acceleration<F>, Error> {
        if self.mu.value() == 0. {
            return Ok(Acceleration::new(0., 0., 0.));
        }
        principia::environment::ThirdBody(self.mu)
            .acceleration(s, &self.provider)
            .map_err(|_| Error::Context)
    }
}
