# Apside

[![CI](https://github.com/Siderust/apside/actions/workflows/ci.yml/badge.svg)](https://github.com/Siderust/apside/actions/workflows/ci.yml)
[![License: AGPL-3.0-only](https://img.shields.io/badge/license-AGPL--3.0--only-blue)](https://github.com/Siderust/apside/blob/main/LICENSE)

Domain-agnostic Keplerian dynamics in Rust: typed anomaly solvers,
classical elements, two-body propagation, Lambert transfers, and
transfer and search helpers.

## Scope

This crate owns reusable **central-force / two-body** dynamics that do
not require astronomy-specific semantics.

In scope:

- elliptic, parabolic, and hyperbolic anomaly conversions and Kepler solves,
- typed Keplerian elements and typed Cartesian states,
- analytic two-body propagation under a fixed gravitational parameter,
- Lambert boundary-value solvers,
- transfer invariants and caller-driven Lambert search grids.

Out of scope:

- epochs, time scales, and calendars,
- ephemerides, bodies, observatories, or frame pipelines,
- non-Keplerian perturbation models.

## Crate boundary

Apside uses [`affn`] for typed geometry, frames, and centers. Import units
and quantities through `apside::qtty` to use the same types as Apside and
Affn. For example, `apside::qtty::Second` represents an elapsed duration and
`apside::qtty::dynamics::GravitationalParameter` represents the central
body's gravitational parameter.

## Features

| Feature | Default | Effect |
|---|:---:|---|
| `std` | yes | Standard library (implies `alloc`). Enables `affn/std`. |
| `alloc` | no | Heap-backed APIs such as `Vec` search grids. Enables `affn/alloc`. |
| `serde` | no | Serde derives for public data types (implies `alloc`). Enables `affn/serde`. |

Pure `core`-only builds use `--no-default-features`. Combine with `--features alloc` and/or `--features serde` as needed.

## License

AGPL-3.0-only.

[`affn`]: https://crates.io/crates/affn
