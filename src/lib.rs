// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Domain-agnostic Keplerian dynamics on typed quantities.
//!
//! ## Scientific scope
//! This crate provides reusable two-body astrodynamics primitives: anomaly
//! solving, Keplerian elements, Lambert transfers, and transfer invariants.
//!
//! ## Technical scope
//! Public APIs use [`affn`] geometry and [`qtty`] quantities for orbital
//! dynamics.
//!
//! ## References
//! - Battin, R. H. (1999). *An Introduction to the Mathematics and Methods of
//!   Astrodynamics*.
//! - Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*.

#![forbid(unsafe_code)]
#![deny(missing_docs)]
#![cfg_attr(not(feature = "std"), no_std)]
#![doc = include_str!("../README.md")]

#[cfg(feature = "alloc")]
extern crate alloc;

mod geometry;
mod kepler;
#[cfg(feature = "maneuvers")]
mod maneuvers;
mod mean;
mod orbit;

pub mod error;
pub mod lambert;
pub mod prelude;

pub use kepler::{anomaly, eccentricity, problem};
pub use mean::{averaging, perturbation, variation};
pub use orbit::{elements, equinoctial, state, transfer};

#[cfg(feature = "alloc")]
pub use orbit::search;

#[cfg(feature = "mean-state")]
pub use mean::semantics;

#[cfg(feature = "dsst")]
pub use mean::{
    conversion, drag, dsst, gaussian, radiation, sensitivity, tesseral, third_body, zonal,
};

#[cfg(feature = "maneuvers")]
pub use maneuvers::{alignment, finite, impulsive, maneuver, sequence, switching, uncertainty};

pub use eccentricity::Eccentricity;
pub use error::KeplerError;

/// Affine geometry, reference frames, and centers used by Apside.
///
/// Import these types through `apside::affn` when calling Apside APIs.
pub use affn;

/// The quantity and unit types shared by Apside and Affn.
///
/// Import these types through `apside::qtty` when calling Apside APIs.
pub use affn::qtty;
