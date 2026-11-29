# Third-Party Notices

CorgiCov (`0.1.0rc1`) is licensed under the MIT License (see `LICENSE`).

## Upstream Compatibility Reference

- **mosdepth** (`v0.3.15`, commit `aa285a8d103de4982cbb2ffcef249c2b97ed09ca`, `https://github.com/brentp/mosdepth`)
  - License: MIT License
  - Copyright: `Copyright (c) 2017 Brent Pedersen`
  - Role: CLI interface specification, coverage semantics, and output format reference for CorgiCov.

## External Cargo Crates (`12` crates, `0` copyleft crates)

All external Rust dependencies resolved by `cargo metadata` use permissive licenses (`MIT`, `Apache-2.0`, or `Unlicense`).

| Crate | Version | License | Role |
| :--- | :--- | :--- | :--- |
| `cc` | `1.12.0` | MIT OR Apache-2.0 | Build-time C compiler driver for `libdeflate-sys` |
| `crossbeam-deque` | `0.8.8` | MIT OR Apache-2.0 | Work-stealing deque used by `rayon-core` |
| `crossbeam-epoch` | `0.9.21` | MIT OR Apache-2.0 | Epoch memory reclamation used by `crossbeam-deque` |
| `crossbeam-utils` | `0.8.23` | MIT OR Apache-2.0 | Concurrency primitives used by `rayon` |
| `either` | `1.19.0` | MIT OR Apache-2.0 | Sum type used by `rayon` |
| `find-msvc-tools` | `0.1.16` | MIT OR Apache-2.0 | Build-time toolchain helper for `cc` |
| `libdeflate-sys` | `1.26.1` | Apache-2.0 (vendored `libdeflate`: MIT) | Vendored C `libdeflate` inflate/deflate/CRC32 library |
| `libdeflater` | `1.26.1` | Apache-2.0 | Safe Rust bindings for `libdeflate` |
| `memchr` | `2.8.3` | Unlicense OR MIT | SIMD byte scanning for BAM NUL-terminated fields |
| `rayon` | `1.12.0` | MIT OR Apache-2.0 | Parallel BGZF block decompression and compression |
| `rayon-core` | `1.13.0` | MIT OR Apache-2.0 | Thread-pool runtime for `rayon` |
| `shlex` | `2.0.1` | MIT OR Apache-2.0 | Build-time shell flag parsing for `cc` |
