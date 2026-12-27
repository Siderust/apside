// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Smooth atmospheric drag in [crate::gaussian]. Supply local density
//! and spacecraft minus air velocity at each quadrature state, including
//! any rotation and winds. No atmosphere is implicit. Use constant Cd A/m
//! over one orbit. Reject data gaps and discontinuities in the callback.
//! Resolve narrow perigee peaks by grid refinement before using the result.
use crate::{gaussian::*, perturbation::Error};
use affn::centers::ReferenceCenter;
use alloc::format;
use principia::{
    environment::Incident,
    mass::{Kg, Mass},
    state::Velocity,
};
use qtty::{area::SquareMeters, density::KilogramsPerCubicMeter, DragCoefficient};
/// Matched sample in SI density and inertial-axis relative velocity.
pub struct Air<F: InertialFrame> {
    /// Mass density in kg/m³.
    pub density: KilogramsPerCubicMeter,
    /// Spacecraft velocity relative to the bulk flow in km/s.
    pub relative: Velocity<F>,
}
/// Constant spacecraft response with a deterministic environment.
pub struct Drag<P> {
    air: P,
    cd: DragCoefficient,
    area: SquareMeters,
    mass: Mass,
}
impl<P> Drag<P> {
    /// Revision identifies the density, interpolation and rotation conventions.
    pub fn model(
        revision: &str,
        air: P,
        cd: DragCoefficient,
        area: SquareMeters,
        mass: Kg,
        grid: Grid,
    ) -> Result<Gaussian<Self>, Error> {
        if revision.trim().is_empty()
            || !area.is_finite()
            || area.value() < 0.
            || !cd.value().is_finite()
            || cd.value() < 0.
        {
            return Err(Error::Context);
        }
        Gaussian::new(
            Self {
                air,
                cd,
                area,
                mass: Mass::new(mass, None).map_err(|_| Error::Context)?,
            },
            grid,
            "drag",
            format!(
                "drag/v1/{revision}/{}/{}/{}",
                cd.value(),
                area.value(),
                mass.value()
            ),
        )
    }
}
impl<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame, P> Frozen<S, C, F>
    for Drag<P>
where
    P: Fn(&DynamicsState<S, C, F>) -> Result<Air<F>, Error>,
{
    fn check(&self, _: &Orbit<S, C, F>) -> Result<(), Error> {
        Ok(())
    }
    fn sample(&self, s: &DynamicsState<S, C, F>) -> Result<Acceleration<F>, Error> {
        let air = (self.air)(s)?;
        let zero = Acceleration::new(0., 0., 0.);
        let Some(load) =
            Incident::drag(air.relative, air.density, self.cd).map_err(|_| Error::Context)?
        else {
            return Ok(zero);
        };
        self.mass
            .acceleration(load.force(self.area).map_err(|_| Error::Context)?, zero)
            .map_err(|_| Error::NonFinite)
    }
}
