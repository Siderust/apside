// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! First-order mean ↔ osculating equinoctial coordinates. Keep the
//! longitude convention unchanged. The osculating state uses **mean
//! longitude** even though it represents an instantaneous ellipse.
//! Project periodic terms at the current mean guess, never at a stale
//! epoch. The inverse solves y = x − δ(y) on an unwrapped longitude
//! branch near x using Sinum Picard iteration. Only use for small
//! corrections where that mapping is contractive. No alternate theory,
//! epoch adjustment or fallback on nonconvergence.
use crate::{
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector, MeanLongitude},
    gaussian::*,
    perturbation::{prepare, Error, Identity, Model},
    semantics::{Mean, MeanContext, MeanTheory, Osculating},
};
use affn::centers::ReferenceCenter;
use alloc::vec::Vec;
use core::marker::PhantomData;
use qtty::{angular::Radians, length::Kilometers, GravitationalParameter};
use sinum::nonlinear::{self, ComponentTolerance, MaxComponentwise, Options};
/// Instantaneous equinoctial state at a continuous epoch.
pub type Instant<S, C, F> = Osculating<Equinoctial<C, F, MeanLongitude>, S>;
/// A model list whose order and effective configuration define the theory.
pub type Models<'a, S, C, F> = &'a [&'a dyn Model<Orbit<S, C, F>>];
/// Marker for first-order Gaussian states.
pub struct Theory<'a, S, C, F>(PhantomData<(&'a (), S, C, F)>);
/// Validated mean elements bound to a theory configuration.
pub type Averaged<'a, S, C, F> = Mean<Theory<'a, S, C, F>>;
/// Scientific identity retained with the mean elements.
#[derive(PartialEq)]
pub struct Settings<'a> {
    /// Central parameter in km³/s².
    pub mu: GravitationalParameter,
    /// Ordered identities, including numerical truncation choices.
    pub models: Vec<Identity<'a>>,
}
impl<'a, S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame> MeanTheory
    for Theory<'a, S, C, F>
{
    type Coordinates = Equinoctial<C, F, MeanLongitude>;
    type Scale = S;
    type Configuration = Settings<'a>;
    fn valid(e: &Self::Coordinates, ctx: &MeanContext<Self>) -> bool {
        e.mu() == ctx.configuration.mu
            && Orbit {
                epoch: ctx.epoch,
                elements: *e,
            }
            .motion()
            .is_ok()
            && ctx.configuration.models.iter().all(|i| i.theory == THEORY)
    }
    fn compatible(a: &Self::Configuration, b: &Self::Configuration) -> bool {
        a == b
    }
}
/// Absolute tolerances for every individual component.
#[derive(Clone, Copy)]
pub struct Tolerance {
    /// Semi-major axis residual.
    pub axis: Kilometers,
    /// Eccentricity components.
    pub eccentricity: f64,
    /// Inclination components.
    pub inclination: f64,
    /// Mean longitude residual in radians.
    pub longitude: Radians,
}
impl Tolerance {
    pub(crate) fn scales(self) -> Result<[ComponentTolerance<f64>; 6], Error> {
        let scale = |v| ComponentTolerance::new(v, 0.).map_err(|_| Error::Context);
        let e = scale(self.eccentricity)?;
        let i = scale(self.inclination)?;
        Ok([
            scale(self.axis.value())?,
            e,
            e,
            i,
            i,
            scale(self.longitude.value())?,
        ])
    }
}
/// Inversion failures retain the iteration count on exhaustion.
#[derive(Debug, thiserror::Error)]
pub enum Failure {
    /// Invalid configuration or unavailable model.
    #[error(transparent)]
    Model(#[from] Error),
    /// At least one normalized component residual still exceeds unity.
    #[error("mean conversion did not converge after {0} updates")]
    Limit(u32),
}
pub(crate) fn pack<C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    e: &Equinoctial<C, F, MeanLongitude>,
) -> [f64; 6] {
    let [k, h] = e.eccentricity().0;
    let [q, p] = e.inclination().0;
    [
        e.semi_major_axis().value(),
        k,
        h,
        q,
        p,
        e.longitude().value(),
    ]
}
pub(crate) fn unpack<C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    [a, k, h, q, p, l]: [f64; 6],
    mu: GravitationalParameter,
) -> Result<Equinoctial<C, F, MeanLongitude>, Error> {
    Equinoctial::from_mean_longitude(
        Kilometers::new(a),
        EccentricityVector([k, h]),
        InclinationVector([q, p]),
        Radians::new(l),
        mu,
    )
    .map_err(|_| Error::Unsupported)
}
/// Bind supplied mean coordinates to the effective models after validation.
pub fn bind<'a, S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    models: Models<'a, S, C, F>,
    x: Orbit<S, C, F>,
) -> Result<Averaged<'a, S, C, F>, Error> {
    prepare(models, &x)?;
    let configuration = Settings {
        mu: x.elements.mu(),
        models: models.iter().map(|m| m.identity()).collect(),
    };
    Mean::new(
        x.elements,
        MeanContext {
            epoch: x.epoch,
            configuration,
        },
    )
    .map_err(|_| Error::Context)
}
/// Reject a different model order, version, truncation or epoch.
pub fn checked<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    models: Models<'_, S, C, F>,
    x: &Averaged<'_, S, C, F>,
    epoch: Time<S>,
) -> Result<Orbit<S, C, F>, Error> {
    let ctx = x.context();
    if epoch != ctx.epoch
        || !models
            .iter()
            .map(|m| m.identity())
            .eq(ctx.configuration.models.iter().copied())
    {
        return Err(Error::Context);
    }
    let orbit = Orbit {
        epoch,
        elements: *x.checked(ctx, &()).map_err(|_| Error::Context)?,
    };
    prepare(models, &orbit)?;
    Ok(orbit)
}
fn periodic<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    models: Models<'_, S, C, F>,
    x: &Orbit<S, C, F>,
) -> Result<[f64; 6], Error> {
    x.motion()?;
    let d = prepare(models, x)?.short_period(x.elements.longitude())?;
    let [k, h] = d.eccentricity;
    let [q, p] = d.inclination;
    if d.longitude.value().abs() >= core::f64::consts::PI {
        return Err(Error::Unsupported);
    }
    Ok([d.axis.value(), k, h, q, p, d.longitude.value()])
}
/// Reconstruct at the specified epoch without performing propagation.
pub fn reconstruct<S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    models: Models<'_, S, C, F>,
    x: &Averaged<'_, S, C, F>,
    epoch: Time<S>,
) -> Result<Instant<S, C, F>, Error> {
    let orbit = checked(models, x, epoch)?;
    let y = pack(&orbit.elements);
    let d = periodic(models, &orbit)?;
    Ok(Osculating {
        epoch,
        coordinates: unpack(core::array::from_fn(|i| y[i] + d[i]), orbit.elements.mu())?,
    })
}
/// Infer mean elements for the selected models at the input epoch.
/// Zero updates permits only an already converged initial guess.
pub fn invert<'a, S: ContinuousScale, C: ReferenceCenter<Params = ()>, F: InertialFrame>(
    models: Models<'a, S, C, F>,
    x: &Instant<S, C, F>,
    tol: Tolerance,
    updates: u32,
) -> Result<Averaged<'a, S, C, F>, Failure> {
    let target = pack(&x.coordinates);
    let orbit = |y| {
        Ok::<_, Error>(Orbit {
            epoch: x.epoch,
            elements: unpack(y, x.coordinates.mu())?,
        })
    };
    let sol = nonlinear::fixed_point(
        |y| {
            let d = periodic(models, &orbit(*y)?)?;
            Ok::<_, Error>(core::array::from_fn(|i| target[i] - d[i]))
        },
        target,
        &Options::new(updates, MaxComponentwise(tol.scales()?)),
    )
    .map_err(|f| match f.error {
        nonlinear::Error::Evaluation(e) => Failure::Model(e),
        nonlinear::Error::IterationLimit => Failure::Limit(f.last.diagnostics.iterations),
        _ => Failure::Model(Error::NonFinite),
    })?;
    Ok(bind(models, orbit(sol.state)?)?)
}
