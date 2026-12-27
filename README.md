# Apside

[![CI](https://github.com/Siderust/apside/actions/workflows/ci.yml/badge.svg)](https://github.com/Siderust/apside/actions/workflows/ci.yml)
[![License: AGPL-3.0-only](https://img.shields.io/badge/license-AGPL--3.0--only-blue)](https://github.com/Siderust/apside/blob/main/LICENSE)

Domain-agnostic Keplerian dynamics in Rust: typed anomaly solvers,
classical elements, two-body propagation, Lambert transfers, and
transfer and search helpers.

DSST averaged equations: [executable example](https://github.com/Siderust/apside/blob/main/src/averaging.rs).

With `dsst`, see [the sensitivity contract](src/sensitivity.rs) and [executable examples](tests/sensitivity.rs).

## Scope

Apside provides two-body dynamics and optional orbital models. Callers
supply the physical environment, gravity parameters and ephemerides.

In scope:

- elliptic, parabolic, and hyperbolic anomaly conversions and Kepler solves,
- typed Keplerian elements and typed Cartesian states,
- analytic two-body propagation under a fixed gravitational parameter,
- Lambert boundary-value solvers,
- transfer invariants and caller-driven Lambert search grids.

DSST perturbation lifecycle: [executable example](https://github.com/Siderust/apside/blob/main/src/perturbation.rs).

Out of scope:

- time-scale conversion and calendar calculations,
- ephemerides, bodies, observatories, or frame pipelines,
- built-in atmosphere, gravity or illumination datasets.

With `dsst`, see [the conversion contract](src/conversion.rs) and [executable examples](tests/conversion.rs).

## Mean and osculating states

With `dsst`, see [the third_body contract](src/third_body.rs) and [executable examples](tests/third_body.rs).

Run [the context example](https://github.com/Siderust/apside/blob/main/examples/mean_context.rs)
with `cargo run --features mean-state --example mean_context`. Use
`Osculating<S, T>` for instantaneous coordinates and `Mean<M>` for
coordinates already averaged under theory `M`. Each `MeanTheory` selects
a coordinate type, a continuous Tempoch scale and a configuration type
covering the effective perturbations, truncation orders and model constants.
Use `Mean::checked` with the requested context and center parameters before
propagation or reconstruction. Affn supplies the frame and center tags.

Equinoctial coordinates default to true longitude. Use
`Equinoctial<C, F, MeanLongitude>` for mean longitude and convert with
`to_mean_longitude` or `to_true_longitude`. Both parameterize the same
ellipse at the same epoch. Converting between mean and osculating states
requires a separate model-specific averaging or reconstruction step.

With `dsst`, see [the dsst contract](src/dsst.rs) and [executable examples](tests/dsst.rs).

## Crate boundary

With `dsst`, see [the drag contract](src/drag.rs) and [executable examples](tests/drag.rs).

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

With `dsst`, see [the radiation contract](src/radiation.rs) and [executable examples](tests/radiation.rs).

| Feature | Default | Effect |
|---|:---:|---|
| `std` | yes | Standard library (implies `alloc`). Enables `affn/std`. |
| `alloc` | no | Heap-backed APIs such as `Vec` search grids. Enables `affn/alloc`. |
| `dsst` | no | Gaussian perturbation models with typed epochs and Principia (implies `mean-state`). |
| `mean-state` | no | Typed averaging contracts and Tempoch epochs (implies `alloc`). |
| `serde` | no | Serde derives for public data types (implies `alloc`). Enables `affn/serde`. |
| `maneuvers` | no | Local impulse directions via Principia. Requires `alloc`. |

Pure `core`-only builds use `--no-default-features`. Combine with `--features alloc` and/or `--features serde` as needed.

Maneuver sequences (enable `maneuvers` with Principia 0.8): [executable example](https://github.com/Siderust/apside/blob/main/src/sequence.rs).

## Portability

See the [consumer and target matrix](https://github.com/Siderust/apside/tree/main/portability) for host and bare-metal checks.

Orbital attitude laws (enable `maneuvers` with Principia 0.8): [executable example](https://github.com/Siderust/apside/blob/main/src/alignment.rs).

With `maneuvers`, see [the switching contract](src/switching.rs) and [executable examples](tests/switching.rs).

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

### Gaussian DSST and zonal gravity
Enable `dsst`. See [the zonal example](src/zonal.rs) and [Gaussian integration limits](src/gaussian.rs).

With `dsst`, see [the tesseral contract](src/tesseral.rs) and [executable examples](tests/tesseral.rs).
