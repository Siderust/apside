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

Import typed geometry, frames, and centers through `apside::affn` and
units and quantities through `apside::qtty`. Apside alone is enough to use
types such as `apside::affn::cartesian::Position` and
`apside::qtty::Second`.

Triggered impulses (enable `maneuvers` with Principia 0.8): [executable example](https://github.com/Siderust/apside/blob/main/src/impulsive.rs).

Affn's derive macros require a direct [`affn`] dependency. Implement
`apside::affn::frames::ReferenceFrame` and
`apside::affn::centers::ReferenceCenter` directly to define custom frames
and centers with Apside alone.

With `maneuvers`, see [the finite contract](src/finite.rs) and [executable examples](tests/finite.rs).

## Maneuver directions

Run [the transverse impulse example](https://github.com/Siderust/apside/blob/main/examples/maneuver.rs)
with `cargo run --features maneuvers --example maneuver`. Supply the state
immediately before or after the event with a continuous Tempoch epoch.
Use `Direction<RTN>`, `Direction<VNC>` or `Direction<TNW>` and
`event.resolve(direction)` to rotate a free vector into inertial axes.
`event.basis::<RTN>()` exposes the typed Affn map. Body pointing uses
Principia’s `AttitudeProvider` and requires an exact epoch match.
The built-in inertial frames are ICRS and ICRF. Implement `InertialFrame`
only for custom axes fixed over the interval of interest.

## Features

| Feature | Default | Effect |
|---|:---:|---|
| `std` | yes | Standard library (implies `alloc`). Enables `affn/std`. |
| `alloc` | no | Heap-backed APIs such as `Vec` search grids. Enables `affn/alloc`. |
| `serde` | no | Serde derives for public data types (implies `alloc`). Enables `affn/serde`. |
| `maneuvers` | no | Local impulse directions via Principia. Requires `alloc`. |

Pure `core`-only builds use `--no-default-features`. Combine with `--features alloc` and/or `--features serde` as needed.

Maneuver sequences (enable `maneuvers` with Principia 0.8): [executable example](https://github.com/Siderust/apside/blob/main/src/sequence.rs).

## Portability

See the [consumer and target matrix](https://github.com/Siderust/apside/tree/main/portability) for host and bare-metal checks.

## License

AGPL-3.0-only.

[`affn`]: https://crates.io/crates/affn

With `maneuvers`, see [the uncertainty contract](src/uncertainty.rs) and [executable examples](tests/uncertainty.rs).

## Equinoctial elements

Run [the circular orbit example](https://github.com/Siderust/apside/blob/main/examples/equinoctial.rs)
with `cargo run --example equinoctial`. The prograde chart uses true longitude
in radians and a semi-major axis in km. The round-trip regression at 7000 km
allows 1e-8 km and 1e-11 km/s for floating-point projection error across the
tested inclinations and eccentricities. The retrograde pole is excluded.
