# Apside portability matrix

Run the [quarter-orbit consumer](src/main.rs) from the repository root.
Use the lockfiles at the same revision as the source. CI tracks stable Rust.

```sh
rustup target add thumbv7em-none-eabihf riscv32imac-unknown-none-elf
bash portability/check.sh
cargo run --locked --no-default-features --features alloc --example 06_transfer_search
```

| Apside profile | Host execution | Cortex-M4F and RV32IMAC |
|---|---|---|
| Default std | Quarter orbit and escape speed | Unsupported |
| Core only | Same workload | Release ELF linked without a global allocator |
| alloc | Same workload and 5×5 transfer search | Search API compiled with serde, allocator required for execution |
| serde | Same workload with and without explicit alloc | Combined alloc and serde library check |

The consumer disables defaults in its own workspace to isolate target
features from dev dependencies. The host runner supplies std even for
core library tests. The two freestanding targets have no std. Host
proc macros run separately. Apside forwards std, alloc and serde through
Affn to qtty. Serialization implies alloc. Search stores one result per
grid cell plus row vectors, so size the heap for both grid dimensions.

Anomaly solvers, classical element conversions, Kepler propagation and
single-transfer kernels use fixed-size scalars and arrays. The probe
exercises Cartesian conversion, the elliptic solver, propagation and
escape speed. With radius 1 km and μ = 1 km³/s² the analytic quarter
orbit ends on +Y with velocity along −X. Each host profile checks the
same solution with 1e-10 km and km/s absolute bounds for iterative and
trigonometric rounding, and 1e-12 km/s for the direct square root.
This covers one well-conditioned case. The full Lambert grid runs on
the host with caller-supplied trajectories.

Rust 1.100.0 on x86_64 Linux produced 85,643 bytes of text for ARM and
86,027 for RISC-V with zero data and BSS under GNU size. These are
link probes with an explicit entry symbol. Board startup, flash images,
stack peaks, execution time, ESP32, emulator and hardware execution
remain unqualified. The checks require GNU size and the Rust targets.

## Model boundaries

Apside owns orbit-specific kernels. SGP4/SDP4 are unavailable here.
Any portable adapter needs explicit element conventions, gravity
constants, epoch and elapsed time, and must preserve near/deep-space
selection and validity errors. DSST must identify averaging theory,
truncation, perturbations and workspace bounds. Maneuvers need a
state side and supplied epoch-valid attitude for body axes. Reuse
Principia for mechanical frames and dynamics. These additional models
need their own target evidence before inclusion in this matrix.

The shared DevOps release rehearsal synchronizes and checks the consumer
lockfile. The target checks run locally in CI while
[Siderust/DevOps#23](https://github.com/Siderust/DevOps/issues/23)
tracks the shared bare-metal workflow.
