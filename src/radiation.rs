// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Cannonball solar pressure at a frozen epoch. Pressure scales as
//! (reference distance / actual distance)². Parallel rays and constant
//! unocculted fraction throughout the revolution. Only use when illumination
//! is uniform, including complete shadow. Orbits crossing eclipse boundaries
//! require separate shadow-aware quadrature. See [crate::gaussian].
use crate::{gaussian::*, perturbation::Error};
use affn::{cartesian::Direction, centers::ReferenceCenter};
use alloc::format;
use principia::{
    environment::Incident,
    mass::{Kg, Mass},
};
use qtty::{area::SquareMeters, length::Kilometers, pressure::Pascals, SrpCoefficient};
/// Source sample in the orbit axes at one slow epoch.
pub struct Sun<S: ContinuousScale, F: InertialFrame> {
    /// Sample epoch.
    pub epoch: Time<S>,
    /// Direction toward the light source.
    pub direction: Direction<F>,
    /// Actual distance to source.
    pub distance: Kilometers,
    /// Fraction in `[0,1]` held fixed throughout the revolution.
    pub exposure: f64,
}
/// Constant optical response and pressure normalization.
#[derive(Debug)]
pub struct Optics {
    /// Reference flux divided by light speed.
    pub pressure: Pascals,
    /// Distance where pressure applies.
    pub reference: Kilometers,
    /// Dimensionless radiation coefficient.
    pub cr: SrpCoefficient,
    /// Projected area in m².
    pub area: SquareMeters,
    /// Spacecraft mass in kg.
    pub mass: Kg,
}
/// Deterministic illumination provider and optical coefficients.
pub struct Radiation<P> {
    light: P,
    optics: Optics,
    mass: Mass,
}
impl<P> Radiation<P> {
    /// Revision identifies ephemeris, illumination and distance conventions.
    pub fn model(
        revision: &str,
        light: P,
        optics: Optics,
        grid: Grid,
    ) -> Result<Gaussian<Self>, Error> {
        let config = format!("srp/v1/{revision}/{optics:?}");
        if revision.trim().is_empty()
            || !optics.reference.is_finite()
            || optics.reference.value() <= 0.
            || [
                optics.area.value(),
                optics.pressure.value(),
                optics.cr.value(),
            ]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(Error::Context);
        }
        let mass = Mass::new(optics.mass, None).map_err(|_| Error::Context)?;
        Gaussian::new(
            Self {
                light,
                optics,
                mass,
            },
            grid,
            "solar-pressure",
            config,
        )
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame, P> Frozen<S, C, F>
    for Radiation<P>
where
    P: Fn(Time<S>) -> Result<Sun<S, F>, Error>,
{
    fn check(&self, x: &Orbit<S, C, F>) -> Result<(), Error> {
        let sample = (self.light)(x.epoch)?;
        if sample.epoch != x.epoch
            || !sample.distance.is_finite()
            || sample.distance.value() <= 0.
            || !(0. ..=1.).contains(&sample.exposure)
        {
            return Err(Error::Context);
        }
        Ok(())
    }
    fn sample(&self, s: &DynamicsState<S, C, F>) -> Result<Acceleration<F>, Error> {
        let sun = (self.light)(s.epoch)?;
        let o = &self.optics;
        let ratio = (o.reference / sun.distance).value();
        let load = Incident::radiation(
            sun.direction,
            o.pressure * ratio * ratio,
            o.cr,
            sun.exposure,
        )
        .map_err(|_| Error::Context)?;
        self.mass
            .acceleration(
                load.force(o.area).map_err(|_| Error::Context)?,
                Acceleration::new(0., 0., 0.),
            )
            .map_err(|_| Error::NonFinite)
    }
}
