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

#[cfg(feature = "maneuvers")]
pub mod alignment;
pub mod anomaly;
pub mod averaging;
#[cfg(feature = "dsst")]
pub mod conversion;
#[cfg(feature = "dsst")]
pub mod dsst;
pub mod eccentricity;
pub mod elements;
pub mod equinoctial;
pub mod error;
#[cfg(feature = "maneuvers")]
pub mod finite;
#[cfg(feature = "maneuvers")]
pub mod impulsive;
pub mod lambert;
#[cfg(feature = "maneuvers")]
pub mod maneuver;
pub mod prelude;
pub mod problem;
#[cfg(feature = "dsst")]
pub mod radiation;
#[cfg(feature = "mean-state")]
pub mod semantics;
#[cfg(feature = "dsst")]
pub mod sensitivity;
pub mod state;
#[cfg(feature = "dsst")]
pub mod third_body;
pub mod transfer;
#[cfg(feature = "maneuvers")]
pub mod uncertainty;

#[cfg(feature = "maneuvers")]
pub mod sequence;
#[cfg(feature = "maneuvers")]
pub mod switching;

#[cfg(feature = "alloc")]
pub mod search;

pub mod variation;

mod vec3;

pub mod perturbation;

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

#[cfg(feature = "dsst")]
pub mod gaussian;
#[cfg(feature = "dsst")]
pub mod tesseral;
#[cfg(feature = "dsst")]
pub mod zonal;

#[cfg(feature = "dsst")]
pub mod drag;
