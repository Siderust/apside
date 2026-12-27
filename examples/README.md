# Apside examples

Run the commands below from the repository root. Start with **02** to reproduce
the crate README, or follow the sequence from Kepler’s equation to a maneuver.
The examples use the public Rust API and require no ephemeris downloads.

## [01 · Solve Kepler’s equation](01_anomaly_solve.rs)

```sh
cargo run --example 01_anomaly_solve
```

For eccentricity 0.2 and mean anomaly 1 rad, the eccentric anomaly is about 1.185324 rad. The example substitutes each solution back into Kepler’s equation and checks the residual.

## [02 · Convert equinoctial elements](02_equinoctial.rs)

```sh
cargo run --example 02_equinoctial
```

A circular equatorial orbit at zero true longitude gives x = 7,000 km and vy = 7.546053 km/s. The two vector types distinguish the orbit’s shape from its inclination.

## [03 · Round-trip a Cartesian state](03_state_elements_roundtrip.rs)

```sh
cargo run --example 03_state_elements_roundtrip
```

An inclined Earth-centered state gives a semi-major axis of 6,529.527 km and eccentricity 0.072053. The reconstructed position and velocity retain the Earth center and ICRS axes.

## [04 · Propagate one orbit](04_two_body_propagation.rs)

```sh
cargo run --example 04_two_body_propagation
```

The checked vis-viva and period helpers set up a circular orbit. After 5,828.52 s the position error must be below 1e-6 km. This checks numerical closure in a two-body model.

## [05 · Solve a Lambert transfer](05_lambert_solve.rs)

```sh
cargo run --example 05_lambert_solve
```

Two heliocentric endpoints separated by 60° and a flight time of 258 days determine the prograde transfer. Both printed velocities are heliocentric. Computing burn costs also requires the spacecraft’s initial and target velocities.

## [06 · Search transfer windows](06_transfer_search.rs)

```sh
cargo run --example 06_transfer_search
```

Two circular trajectories supply endpoints for five departure times and five flight durations. The grid reports 25 successful solutions. This counts feasible Lambert solves without ranking their costs. The default build includes `alloc`.

## [07 · Validate a mean state](07_mean_context.rs)

```sh
cargo run --features mean-state --example 07_mean_context
```

With `mean-state`, the same TT epoch and order-4 expansion pass the context check. Requesting order 6 fails because the stored model used a different truncation.

## [08 · Resolve a transverse impulse](08_maneuver.rs)

```sh
cargo run --features maneuvers --example 08_maneuver
```

With `maneuvers`, the transverse axis of the radial–transverse–normal frame points along +Y here. The 10 m/s impulse produces a Y component of 0.010 km/s even though the initial velocity also has a radial component.
