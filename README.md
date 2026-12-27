# Apside

[![crates.io](https://img.shields.io/crates/v/apside.svg)](https://crates.io/crates/apside)
[![docs.rs](https://docs.rs/apside/badge.svg)](https://docs.rs/apside/latest/apside/)
[![CI](https://github.com/Siderust/apside/actions/workflows/ci.yml/badge.svg)](https://github.com/Siderust/apside/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-AGPL--3.0--only-24765b)](https://github.com/Siderust/apside/blob/main/LICENSE)

**Orbital mechanics for Rust, with units, reference frames and centers checked at compile time.**

Use Apside to solve Kepler’s equation, convert orbital elements to position
and velocity, propagate a two-body orbit or plan a transfer between two points.
Optional features add perturbations, finite burns and attitude changes.
You choose the central body and supply the physical constants and environment.

[API reference](https://docs.rs/apside/latest/apside/) · [Examples](https://github.com/Siderust/apside/tree/main/examples) · [Features](#features) · [Migration](#migrating-orbital-elements)

## Installation

```sh
cargo add apside
```

## Quick start

How fast does a spacecraft move in a circular orbit 7,000 km from Earth’s
center? Set the eccentricity and inclination pairs to zero. At zero true
longitude the position lies on +X and the velocity points along +Y.

```rust
use apside::{
    affn::frames::ICRS,
    equinoctial::{EccentricityVector, ElementError, Equinoctial, InclinationVector},
    qtty::{angular::Radians, dynamics::GM_EARTH, length::Kilometers},
};

fn main() -> Result<(), ElementError> {
    let orbit = Equinoctial::<(), ICRS>::new(
        Kilometers::new(7000.0),
        EccentricityVector([0.0; 2]),
        InclinationVector([0.0; 2]),
        Radians::zero(),
        GM_EARTH,
    )?;

    let state = orbit.to_cartesian()?;
    println!("Speed = {:.6} km/s", state.velocity.y().value());
    assert!((state.velocity.y().value() - 7.54605329).abs() < 1e-8);
    Ok(())
}
```

The result is **7.546053 km/s**. Here `ICRS` sets the axes and `()` is an
anonymous center. Use a named center such as the `Earth` type in
[example 03](https://github.com/Siderust/apside/blob/main/examples/03_state_elements_roundtrip.rs)
when combining states from different origins. The caller must match the
gravitational parameter to that center.

## Examples

Run these commands from a [repository checkout](https://github.com/Siderust/apside).
Each example is self-contained and uses local inputs.

| Source | Command |
| --- | --- |
| [01 · Solve Kepler’s equation](https://github.com/Siderust/apside/blob/main/examples/01_anomaly_solve.rs) | `cargo run --example 01_anomaly_solve` |
| [02 · Convert equinoctial elements](https://github.com/Siderust/apside/blob/main/examples/02_equinoctial.rs) | `cargo run --example 02_equinoctial` |
| [03 · Round-trip a Cartesian state](https://github.com/Siderust/apside/blob/main/examples/03_state_elements_roundtrip.rs) | `cargo run --example 03_state_elements_roundtrip` |
| [04 · Propagate one orbit](https://github.com/Siderust/apside/blob/main/examples/04_two_body_propagation.rs) | `cargo run --example 04_two_body_propagation` |
| [05 · Solve a Lambert transfer](https://github.com/Siderust/apside/blob/main/examples/05_lambert_solve.rs) | `cargo run --example 05_lambert_solve` |
| [06 · Search transfer windows](https://github.com/Siderust/apside/blob/main/examples/06_transfer_search.rs) | `cargo run --example 06_transfer_search` |
| [07 · Validate a mean state](https://github.com/Siderust/apside/blob/main/examples/07_mean_context.rs) | `cargo run --features mean-state --example 07_mean_context` |
| [08 · Resolve a transverse impulse](https://github.com/Siderust/apside/blob/main/examples/08_maneuver.rs) | `cargo run --features maneuvers --example 08_maneuver` |

See the [example guide](https://github.com/Siderust/apside/blob/main/examples/README.md)
for expected output, assumptions and checks.

## Features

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

To enable optional models in a project, select the features you need.

```sh
cargo add apside --features dsst,maneuvers
```

## State conventions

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

## Perturbations and propagation

The DSST models use caller-supplied gravity, body positions, atmosphere and
illumination. Review [Gaussian integration limits](https://github.com/Siderust/apside/blob/main/src/mean/gaussian.rs)
before choosing a quadrature grid. Run a case with
`cargo test --features dsst --test zonal`.

| Model or operation | API | Test source |
| --- | --- | --- |
| Averaged equations | [`averaging`](https://docs.rs/apside/latest/apside/averaging/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/averaging.rs) |
| Model composition | [`perturbation`](https://docs.rs/apside/latest/apside/perturbation/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/perturbation.rs) |
| Zonal gravity | [`zonal`](https://docs.rs/apside/latest/apside/zonal/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/zonal.rs) |
| Rotating gravity and resonances | [`tesseral`](https://docs.rs/apside/latest/apside/tesseral/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/tesseral.rs) |
| Third-body gravity | [`third_body`](https://docs.rs/apside/latest/apside/third_body/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/third_body.rs) |
| Atmospheric drag | [`drag`](https://docs.rs/apside/latest/apside/drag/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/drag.rs) |
| Solar radiation pressure | [`radiation`](https://docs.rs/apside/latest/apside/radiation/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/radiation.rs) |
| Mean and osculating conversion | [`conversion`](https://docs.rs/apside/latest/apside/conversion/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/conversion.rs) |
| Mean-state propagation | [`dsst`](https://docs.rs/apside/latest/apside/dsst/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/dsst.rs) |
| Secular J₂ sensitivities | [`sensitivity`](https://docs.rs/apside/latest/apside/sensitivity/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/sensitivity.rs) |

## Maneuvers and attitude

Supply the state on the chosen side of the event at a continuous Tempoch
epoch. Use `event.resolve(direction)` for RTN, VNC or TNW directions and
`event.basis::<RTN>()` for the typed frame map. Body pointing requires a
Principia attitude at the same epoch. ICRS and ICRF are built in. Implement
`InertialFrame` only for axes fixed over the interval of interest.

| Model or operation | API | Test source |
| --- | --- | --- |
| Local directions | [`maneuver`](https://docs.rs/apside/latest/apside/maneuver/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/maneuver.rs) |
| Triggered impulses | [`impulsive`](https://docs.rs/apside/latest/apside/impulsive/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/impulsive.rs) |
| Finite burns | [`finite`](https://docs.rs/apside/latest/apside/finite/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/finite.rs) |
| Maneuver sequences | [`sequence`](https://docs.rs/apside/latest/apside/sequence/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/sequence.rs) |
| Attitude laws | [`alignment`](https://docs.rs/apside/latest/apside/alignment/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/alignment.rs) |
| Switches and slews | [`switching`](https://docs.rs/apside/latest/apside/switching/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/switching.rs) |
| Execution uncertainty | [`uncertainty`](https://docs.rs/apside/latest/apside/uncertainty/) | [Tests](https://github.com/Siderust/apside/blob/main/tests/uncertainty.rs) |

## Migrating orbital elements

Use `KeplerianElements<C, F>` instead of `KeplerianElements<F>`. The center
comes from the input state when calling `from_cartesian`. Reconstruct with
`elements.try_to_cartesian(mu)` and supply the same center’s gravitational
parameter. The type identifies the center but cannot check the value of μ.

For both longitude conventions, wrap the equinoctial pairs as shown above.
The accessors return the same wrappers. Use `.0` to extract components for
a numerical kernel. For transfer calculations prefer the `try_*` functions
and handle `TransferError::TimeUnderflow` when matching errors exhaustively.

## Development

Build the [API reference](https://docs.rs/apside/latest/apside/) locally with all optional modules.

```sh
cargo doc --locked --all-features --no-deps --open
```

### Source layout

Public module paths stay at the crate root (`apside::anomaly`, `apside::zonal`,
`apside::maneuver`, and the rest). The source tree groups implementations by domain.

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
