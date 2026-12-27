// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Typed provenance for averaged and instantaneous orbital coordinates.
//!
//! A theory chooses its representation, continuous time scale and configuration.
//! Only the coordinates carry the Affn frame and center. Model adapters must
//! check the requested context before propagation or reconstruction. Creating
//! a state asserts provenance supplied by the caller. It performs no averaging.
//! See Brouwer (1959), *Solution of the problem of artificial satellite theory*.
//!
//! A mean Cartesian state cannot serve as an instantaneous initial condition.
//! ```compile_fail,E0308
//! use apside::{affn::frames::ICRS, state::CartesianState, semantics::*};
//! type State = CartesianState<(), ICRS>;
//! fn wrong<M: MeanTheory<Coordinates=State, Scale=TT>>(s: Mean<M>) -> Osculating<State, TT> { s }
//! ```
//! Even theories sharing coordinates and time scale are distinct.
//! ```compile_fail,E0308
//! use apside::{affn::frames::ICRS, equinoctial::{Equinoctial,MeanLongitude}, semantics::*};
//! type Elements = Equinoctial<(), ICRS, MeanLongitude>;
//! fn wrong<A: MeanTheory<Coordinates=Elements>, B: MeanTheory<Coordinates=Elements>>(
//!     state: Mean<A>, other: &MeanContext<B>,
//! ) { let _ = state.checked(other, &()); }
//! ```
//! A model expecting mean longitude cannot accept true longitude.
//! ```compile_fail,E0308
//! use apside::{affn::frames::ICRS, equinoctial::{Equinoctial,MeanLongitude}, semantics::*};
//! type Elements = Equinoctial<(), ICRS, MeanLongitude>;
//! fn wrong<M: MeanTheory<Coordinates=Elements>>(x: Equinoctial<(), ICRS>, ctx: MeanContext<M>) {
//!     let _ = Mean::<M>::new(x, ctx);
//! }
//! ```
//! A Cartesian theory requires its own reference center and frame.
//! ```compile_fail,E0308
//! use apside::{affn::frames::{ICRS,ECEF}, state::CartesianState, semantics::*};
//! fn wrong<M: MeanTheory<Coordinates=CartesianState<(),ICRS>>>(
//!     x: CartesianState<(),ECEF>, ctx: MeanContext<M>,
//! ) { let _ = Mean::<M>::new(x,ctx); }
//! ```
//! ```compile_fail,E0308
//! use apside::{affn::{centers::NoCenter,frames::ICRS}, state::CartesianState, semantics::*};
//! fn wrong<M: MeanTheory<Coordinates=CartesianState<(),ICRS>>>(
//!     x: CartesianState<NoCenter,ICRS>, ctx: MeanContext<M>,
//! ) { let _ = Mean::<M>::new(x,ctx); }
//! ```
use crate::{equinoctial::Equinoctial, state::CartesianState};
use affn::{centers::ReferenceCenter, frames::ReferenceFrame};
pub use tempoch_core::{ContinuousScale, Time, TAI, TT};

/// Orbital coordinates expose their existing reference tags and dynamic origin.
pub trait OrbitalCoordinates {
    /// Origin marker from the representation.
    type Center: ReferenceCenter;
    /// Coordinate axes from the representation.
    type Frame: ReferenceFrame;
    /// Actual center parameters, including site data when applicable.
    fn center_params(&self) -> &<Self::Center as ReferenceCenter>::Params;
}

impl<C: ReferenceCenter, F: ReferenceFrame> OrbitalCoordinates for CartesianState<C, F> {
    type Center = C;
    type Frame = F;
    fn center_params(&self) -> &C::Params {
        self.position.center_params()
    }
}

impl<C: ReferenceCenter<Params = ()>, F: ReferenceFrame, L> OrbitalCoordinates
    for Equinoctial<C, F, L>
{
    type Center = C;
    type Frame = F;
    fn center_params(&self) -> &() {
        &()
    }
}

/// Instantaneous coordinates tangent to the physical trajectory.
/// A continuous scale is mandatory, including for Cartesian states.
///
/// ```compile_fail,E0308
/// use apside::{affn::frames::ICRS, state::CartesianState, semantics::*};
/// type State = CartesianState<(), ICRS>;
/// fn wrong(s: Osculating<State, TAI>) -> Osculating<State, TT> { s }
/// ```
pub struct Osculating<S: OrbitalCoordinates, T: ContinuousScale> {
    /// Instantaneous coordinates.
    pub coordinates: S,
    /// Epoch on the specified scale.
    pub epoch: Time<T>,
}

/// One averaging convention. Use a distinct implementation per theory.
///
/// Include effective perturbations, truncation orders, gravity constants
/// and any dynamic frame realization in the configuration as appropriate.
/// Validate their physical domain and agreement with the coordinates.
/// Compatibility must account for every setting affecting the model.
pub trait MeanTheory {
    /// Required representation including its reference tags and longitude convention.
    type Coordinates: OrbitalCoordinates;
    /// Continuous scale used to interpret the averaging epoch.
    type Scale: ContinuousScale;
    /// Theory-specific scientific inputs.
    type Configuration;
    /// Whether these inputs apply to these coordinates at this epoch.
    fn valid(coordinates: &Self::Coordinates, context: &MeanContext<Self>) -> bool;
    /// Whether the requested configuration can consume the stored state.
    fn compatible(stored: &Self::Configuration, requested: &Self::Configuration) -> bool;
}

/// Epoch and effective scientific settings for one theory.
/// The configuration owns any runtime frame realization (for example
/// ICRF2 versus ICRF3). The static frame comes from the coordinates.
pub struct MeanContext<M: MeanTheory + ?Sized> {
    /// Exact split-second epoch on the theory's scale.
    pub epoch: Time<M::Scale>,
    /// Effective inputs used in the averaging process.
    pub configuration: M::Configuration,
}

/// Reason a requested model operation cannot consume a mean state.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum ContextError {
    /// The theory rejected the inputs for these coordinates.
    #[error("invalid averaging inputs")]
    Invalid,
    /// Requested and recorded epochs differ.
    #[error("epoch mismatch")]
    Epoch,
    /// The runtime parameters of the origin differ.
    #[error("center parameter mismatch")]
    Center,
    /// Model settings are incompatible.
    #[error("incompatible averaging configuration")]
    Configuration,
}

/// Already averaged coordinates, accessible only through a compatible request.
pub struct Mean<M: MeanTheory> {
    coordinates: M::Coordinates,
    context: MeanContext<M>,
}

impl<M: MeanTheory> Mean<M> {
    /// Validate the supplied scientific context before accepting coordinates.
    pub fn new(coordinates: M::Coordinates, context: MeanContext<M>) -> Result<Self, ContextError> {
        if !M::valid(&coordinates, &context) {
            return Err(ContextError::Invalid);
        }
        Ok(Self {
            coordinates,
            context,
        })
    }
    /// Inspect the stored epoch and configuration.
    pub fn context(&self) -> &MeanContext<M> {
        &self.context
    }
    /// Require the same epoch, dynamic center and compatible theory settings.
    /// Pass `&()` for a center fully determined by its type.
    pub fn checked(
        &self,
        expected: &MeanContext<M>,
        center: &<<M::Coordinates as OrbitalCoordinates>::Center as ReferenceCenter>::Params,
    ) -> Result<&M::Coordinates, ContextError> {
        if self.context.epoch != expected.epoch {
            return Err(ContextError::Epoch);
        }
        if self.coordinates.center_params() != center {
            return Err(ContextError::Center);
        }
        if !M::valid(&self.coordinates, expected) {
            return Err(ContextError::Invalid);
        }
        if !M::compatible(&self.context.configuration, &expected.configuration) {
            return Err(ContextError::Configuration);
        }
        Ok(&self.coordinates)
    }
}
