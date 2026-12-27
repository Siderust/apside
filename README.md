# Apside

**Orbital mechanics in Rust, from a single Kepler solve to a sequence of maneuvers.**

[![CI](https://github.com/Siderust/apside/actions/workflows/ci.yml/badge.svg)](https://github.com/Siderust/apside/actions/workflows/ci.yml)
[![docs.rs · local build](https://img.shields.io/badge/docs.rs-build_locally-36658c?logo=docs.rs)](#documentation)
[![crates.io · pending publication](https://img.shields.io/badge/crates.io-pending_publication-b45309?logo=rust)](#installation)
[![License · AGPL-3.0-only](https://img.shields.io/badge/license-AGPL--3.0--only-24765b)](https://github.com/Siderust/apside/blob/main/LICENSE)

Apside keeps units, reference frames and centers in Rust types. Solve elliptic,
parabolic and hyperbolic motion, propagate a two-body state, or find a Lambert
transfer. Enable optional models for perturbations, finite burns and attitude
changes. You supply the environment, ephemerides and physical constants.

## Installation

Until the first [crates.io release](https://crates.io/crates/apside), add the
Git dependency to your Rust project.

```sh
cargo add apside --git https://github.com/Siderust/apside.git
```

## From orbital elements to velocity

A circular orbit at zero true longitude starts on the positive X axis.
With a semi-major axis of 7,000 km and the gravitational parameter below,
its velocity points along positive Y at about 7.546 km/s.

```rust
use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, Equinoctial, InclinationVector},
    qtty::{angular::Radians, dynamics::GravitationalParameter, length::Kilometers},
};

let orbit = Equinoctial::<(), ICRS>::new(
    Kilometers::new(7000.0),
    EccentricityVector([0.0; 2]), // Circular orbit
    InclinationVector([0.0; 2]), // Equatorial plane
    Radians::new(0.0),
    GravitationalParameter::new(398600.4418), // km³/s²
).unwrap();

let state = orbit.to_cartesian().unwrap();
assert_eq!(state.position.x().value(), 7000.0);
assert!((state.velocity.y().value() - 7.54605329).abs() < 1e-8);
```

## Migrating orbital elements

Use `KeplerianElements<C, F>` instead of `KeplerianElements<F>`. The center
comes from the input state when calling `from_cartesian`. Reconstruct with
`elements.try_to_cartesian(mu)` and supply the same center’s gravitational
parameter. The type identifies the center but cannot check the value of μ.

For both longitude conventions, wrap the equinoctial pairs as shown above.
The accessors return the same wrappers. Use `.0` to extract components for
a numerical kernel. For transfer calculations prefer the `try_*` functions
and handle `TransferError::TimeUnderflow` when matching errors exhaustively.

## Documentation

Build the full API reference locally from a checkout. The hosted
[docs.rs reference](https://docs.rs/apside/) will follow publication.

```sh
cargo doc --locked --all-features --no-deps --open
```

### Run an example

| Task | Command |
| --- | --- |
| Solve Kepler’s equation | `cargo run --example anomaly_solve` |
| Convert orbital elements to a Cartesian state | `cargo run --example equinoctial` |
| Propagate a two-body orbit | `cargo run --example two_body_propagation` |
| Solve a Lambert transfer | `cargo run --example lambert_solve` |
| Search a grid of transfer windows | `cargo run --example transfer_search` |
| Check a mean-state context | `cargo run --features mean-state --example mean_context` |
| Resolve a transverse impulse | `cargo run --features maneuvers --example maneuver` |

### Choose a feature set

The default build enables `std`. Use `--no-default-features` for a core-only
build. See the [portability matrix](https://github.com/Siderust/apside/tree/main/portability)
for host and bare-metal checks.

| Feature | Enables | Includes |
| --- | --- | --- |
| `std` | Standard library support | `alloc` |
| `alloc` | Heap-backed APIs including transfer search grids | |
| `serde` | Serialization of supported data types | `alloc` |
| `mean-state` | Model-specific mean states and continuous Tempoch epochs | `alloc` |
| `dsst` | Semi-analytical propagation and short-period corrections | `mean-state` |
| `maneuvers` | Impulses, finite thrust, attitude and event sequences | `alloc` |

### State conventions

Import geometry through `apside::affn` and quantities through `apside::qtty`.
Implement `ReferenceFrame` and `ReferenceCenter` directly for custom axes
and centers. Affn derive macros require a direct [affn dependency](https://crates.io/crates/affn).

The prograde equinoctial chart excludes the retrograde pole. It defaults to
true longitude in radians. Use `Equinoctial<C, F, MeanLongitude>` for mean
longitude. Both longitudes describe the same ellipse at the same epoch.
The [round-trip tests](https://github.com/Siderust/apside/blob/main/tests/equinoctial.rs)
check position and velocity at 7,000 km within 1e-8 km and 1e-11 km/s.

Use `Osculating<S, T>` for instantaneous coordinates and `Mean<M>` for
coordinates averaged under theory `M`. Check the model, epoch, center,
constants and truncation with `Mean::checked` before propagation. Conversion
between these states requires model-specific averaging or reconstruction.

### Perturbations and propagation

The DSST models use caller-supplied gravity, body positions, atmosphere and
illumination. Review [Gaussian integration limits](https://github.com/Siderust/apside/blob/main/src/mean/gaussian.rs)
before choosing a quadrature grid. Run a case with
`cargo test --features dsst --test zonal`.

| Model or operation | Contract | Executable example |
| --- | --- | --- |
| Averaged equations | [`averaging`](https://github.com/Siderust/apside/blob/main/src/mean/averaging.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/averaging.rs) |
| Model composition | [`perturbation`](https://github.com/Siderust/apside/blob/main/src/mean/perturbation.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/perturbation.rs) |
| Zonal gravity | [`zonal`](https://github.com/Siderust/apside/blob/main/src/mean/zonal.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/zonal.rs) |
| Rotating gravity and resonances | [`tesseral`](https://github.com/Siderust/apside/blob/main/src/mean/tesseral.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/tesseral.rs) |
| Third-body gravity | [`third_body`](https://github.com/Siderust/apside/blob/main/src/mean/third_body.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/third_body.rs) |
| Atmospheric drag | [`drag`](https://github.com/Siderust/apside/blob/main/src/mean/drag.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/drag.rs) |
| Solar radiation pressure | [`radiation`](https://github.com/Siderust/apside/blob/main/src/mean/radiation.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/radiation.rs) |
| Mean and osculating conversion | [`conversion`](https://github.com/Siderust/apside/blob/main/src/mean/conversion.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/conversion.rs) |
| Mean-state propagation | [`dsst`](https://github.com/Siderust/apside/blob/main/src/mean/dsst.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/dsst.rs) |
| Secular J₂ sensitivities | [`sensitivity`](https://github.com/Siderust/apside/blob/main/src/mean/sensitivity.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/sensitivity.rs) |

### Maneuvers and attitude

Supply the state on the chosen side of the event at a continuous Tempoch
epoch. Use `event.resolve(direction)` for RTN, VNC or TNW directions and
`event.basis::<RTN>()` for the typed frame map. Body pointing requires a
Principia attitude at the same epoch. ICRS and ICRF are built in. Implement
`InertialFrame` only for axes fixed over the interval of interest.

| Model or operation | Contract | Executable example |
| --- | --- | --- |
| Local directions | [`maneuver`](https://github.com/Siderust/apside/blob/main/src/maneuvers/maneuver.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/maneuver.rs) |
| Triggered impulses | [`impulsive`](https://github.com/Siderust/apside/blob/main/src/maneuvers/impulsive.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/impulsive.rs) |
| Finite burns | [`finite`](https://github.com/Siderust/apside/blob/main/src/maneuvers/finite.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/finite.rs) |
| Maneuver sequences | [`sequence`](https://github.com/Siderust/apside/blob/main/src/maneuvers/sequence.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/sequence.rs) |
| Attitude laws | [`alignment`](https://github.com/Siderust/apside/blob/main/src/maneuvers/alignment.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/alignment.rs) |
| Switches and slews | [`switching`](https://github.com/Siderust/apside/blob/main/src/maneuvers/switching.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/switching.rs) |
| Execution uncertainty | [`uncertainty`](https://github.com/Siderust/apside/blob/main/src/maneuvers/uncertainty.rs) | [Run test](https://github.com/Siderust/apside/blob/main/tests/uncertainty.rs) |

### Source layout

Public module paths stay at the crate root (`apside::anomaly`, `apside::zonal`,
`apside::maneuver`, and the rest). The sources live in domain folders:

| Folder | Contents |
| --- | --- |
| [`src/kepler`](https://github.com/Siderust/apside/tree/main/src/kepler) | Anomalies, eccentricity and two-body propagation |
| [`src/orbit`](https://github.com/Siderust/apside/tree/main/src/orbit) | Cartesian state, classical and equinoctial elements, transfers |
| [`src/lambert`](https://github.com/Siderust/apside/tree/main/src/lambert) | Typed Lambert solver and Izzo kernel |
| [`src/mean`](https://github.com/Siderust/apside/tree/main/src/mean) | Averaging, DSST models and mean-state propagation |
| [`src/maneuvers`](https://github.com/Siderust/apside/tree/main/src/maneuvers) | Impulses, finite burns, sequences and attitude |

Keplerian conversions use Affn vectors and Qtty units. The Lambert and Gaussian
adapters keep a local scalar kernel after the typed boundary.

## Contributing

See the [contribution guide](https://github.com/Siderust/apside/blob/main/CONTRIBUTING.md).
Run `python3 scripts/check-license-notices.py` from the repository root to
check the SPDX and copyright lines in tracked sources.

## License

[GNU Affero General Public License v3.0 only](https://github.com/Siderust/apside/blob/main/LICENSE).
