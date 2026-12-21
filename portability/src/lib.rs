//! Compile the alloc-backed search surface independently of the link probe.
#![no_std]
#[cfg(feature = "search")]
pub use apside::search::{lambert_search, SearchGrid};
