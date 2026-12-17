---
title: Rust examples
---

# Rust examples

Run `cargo run --example band` from the crate directory to compare the [full spectrum and one polarization](api.md#rtaspectrumpolarized) for the two-film stack in the API reference.

Run these programs from the crate directory, or use one as `src/main.rs` in a project with [tmmcore installed](rust.md#install).

## A quarter-wave coating

```sh
cargo run --example quarter_wave
```

```rust
--8<-- "rust/examples/quarter_wave.rs"
```

The result is a fraction. At 550 nm the coated surface reflects about 1.26% of the incident light.

## A coated plate at 45°

A measurement of the whole plate includes light reflected by its back coating. Here the glass is 1 mm thick. The two coatings each preserve phase within their films, and the paths through the glass add in power.

```sh
cargo run --example coated_plate
```

```rust
--8<-- "rust/examples/coated_plate.rs"
```

The middle `true` in the mask marks the glass. The printed reflectance is the mean of s and p. Use `result.s.reflectance` and `result.p.reflectance` to see the two curves separately.
