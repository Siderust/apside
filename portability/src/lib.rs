// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Compile the alloc-backed search surface independently of the link probe.
#![no_std]
#[cfg(feature = "search")]
pub use apside::search::{lambert_search, SearchGrid};
