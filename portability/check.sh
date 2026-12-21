#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
cargo fmt --check
for features in "" host search serde search,serde; do
    cargo run --release --locked --features "$features"
done
for target in thumbv7em-none-eabihf riscv32imac-unknown-none-elf; do
    cargo rustc --bin apside-portability --release --locked --target "$target" -- -C link-arg=--entry=_start
    size "target/$target/release/apside-portability"
    cargo check --locked --target "$target" --features search,serde --lib
done
