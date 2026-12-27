// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! First-order additive DSST model contract (Danielson et al., 1995).
//! Only explicitly averaged models implement [`Model`]. A Cartesian
//! acceleration alone supplies neither an average nor periodic terms.
//! Each model owns its physical inputs and truncation rules. Use the same
//! typed context X (including mean elements, frame, center, epoch, time
//! scale and environment) throughout. Rebuild on every change of X.
//!
//! ```
//! use apside::{perturbation::*,variation::Rates,qtty::angular::Radians};
//! let models: [&dyn Model<()>;0]=[];
//! let prepared=prepare(&models,&()).unwrap();
//! assert_eq!(prepared.mean_rates().unwrap(), Rates::default());
//! let periodic=prepared.short_period(Radians::zero()).unwrap();
//! assert_eq!(periodic.axis.value(),0.);
//! ```
use crate::variation::Rates;
use qtty::{angular::Radians, length::Kilometers};

/// Ordered provenance. Use stable versioned identifiers, including
/// constants, data revisions and model-specific expansion choices.
/// Borrow configuration text from the model so runtime choices can be
/// recorded without leaking allocations or requiring an allocator here.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Identity<'a> {
    /// Averaging convention, normalization and resonance policy.
    pub theory: &'a str,
    /// Unique physical contribution, e.g. zonal gravity of the central body.
    pub source: &'a str,
    /// Reproducible configuration including model version and truncation.
    pub configuration: &'a str,
}
/// Failure during preparation, refresh or evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum Error {
    /// Missing data or invalid configuration.
    #[error("invalid or missing DSST context")]
    Context,
    /// Incompatible conventions or duplicate physical sources.
    #[error("incompatible DSST contributions")]
    Composition,
    /// Outside model domain, including unsupported resonance or correction.
    #[error("unsupported DSST regime")]
    Unsupported,
    /// Nonfinite input or output.
    #[error("nonfinite DSST contribution")]
    NonFinite,
}
/// Add these short-period increments to the mean elements at the same
/// epoch. Longitude is unwrapped, and the two pairs follow [`Rates`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Correction {
    /// Change in semi-major axis.
    pub axis: Kilometers,
    /// Dimensionless eccentricity pair.
    pub eccentricity: [f64; 2],
    /// Dimensionless inclination pair.
    pub inclination: [f64; 2],
    /// Change in mean longitude.
    pub longitude: Radians,
}
impl Default for Correction {
    fn default() -> Self {
        Self {
            axis: Kilometers::zero(),
            eccentricity: [0.; 2],
            inclination: [0.; 2],
            longitude: Radians::zero(),
        }
    }
}
/// One immutable, independently configured contribution. X carries the
/// concrete scientific inputs. Validate coverage and expansion limits
/// before evaluation. Keep identity stable throughout a borrow.
pub trait Model<X> {
    /// Scientific identity, independent of numerical tolerances.
    fn identity(&self) -> Identity<'_>;
    /// Validate this snapshot and prepare model-specific terms if necessary.
    fn prepare(&self, context: &X) -> Result<(), Error>;
    /// Averaged perturbation only, excluding central motion.
    fn mean_rates(&self, context: &X) -> Result<Rates, Error>;
    /// Periodic terms at the specified mean longitude. Return Unsupported
    /// if the model supplies only secular rates.
    fn short_period(&self, context: &X, longitude: Radians) -> Result<Correction, Error>;
}
/// Validated snapshot. Models must be pure with respect to the supplied
/// context, including when a previous snapshot remains in use.
pub struct Prepared<'a, X> {
    models: &'a [&'a dyn Model<X>],
    context: &'a X,
}
/// Validate the full ordered set before exposing any of its contributions.
/// An empty slice is the unperturbed model. Order fixes summation order.
pub fn prepare<'a, X>(
    models: &'a [&'a dyn Model<X>],
    context: &'a X,
) -> Result<Prepared<'a, X>, Error> {
    for (i, m) in models.iter().enumerate() {
        let id = m.identity();
        if [id.source, id.theory, id.configuration]
            .iter()
            .any(|s| s.trim().is_empty())
        {
            return Err(Error::Context);
        }
        if models[..i].iter().any(|other| {
            let prev = other.identity();
            prev.source == id.source || prev.theory != id.theory
        }) {
            return Err(Error::Composition);
        }
        m.prepare(context)?;
    }
    Ok(Prepared { models, context })
}
impl<'a, X> Prepared<'a, X> {
    /// Revalidate on a new epoch or environment. Failure preserves the old snapshot.
    pub fn update<'b>(&self, context: &'b X) -> Result<Prepared<'b, X>, Error>
    where
        'a: 'b,
    {
        prepare(self.models, context)
    }
    /// Ordered scientific configuration for recording with the context.
    pub fn identities(&self) -> impl Iterator<Item = Identity<'_>> + '_ {
        self.models.iter().map(|m| m.identity())
    }
    /// First-order superposition. Reject overflow before returning any result.
    pub fn mean_rates(&self) -> Result<Rates, Error> {
        let mut sum = Rates::default();
        for m in self.models {
            let r = m.mean_rates(self.context)?;
            sum.axis += r.axis;
            sum.longitude += r.longitude;
            for j in 0..2 {
                sum.eccentricity[j] += r.eccentricity[j];
                sum.inclination[j] += r.inclination[j];
            }
        }
        if sum.is_finite() {
            Ok(sum)
        } else {
            Err(Error::NonFinite)
        }
    }
    /// Evaluate periodic corrections separately from the secular derivative.
    pub fn short_period(&self, longitude: Radians) -> Result<Correction, Error> {
        if !longitude.is_finite() {
            return Err(Error::NonFinite);
        }
        let mut sum = Correction::default();
        for m in self.models {
            let r = m.short_period(self.context, longitude)?;
            sum.axis += r.axis;
            sum.longitude += r.longitude;
            for j in 0..2 {
                sum.eccentricity[j] += r.eccentricity[j];
                sum.inclination[j] += r.inclination[j];
            }
        }
        if sum.axis.is_finite()
            && sum.longitude.is_finite()
            && sum
                .eccentricity
                .iter()
                .chain(&sum.inclination)
                .all(|x| x.is_finite())
        {
            Ok(sum)
        } else {
            Err(Error::NonFinite)
        }
    }
}
