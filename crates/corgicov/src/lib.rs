//! CorgiCov: pure-Rust, zero-libhts, bounded-memory BAM coverage engine compatible with `mosdepth v0.3.15`.

pub mod bam_io;
pub mod bed;
pub mod bgzf_writer;
pub mod budget;
pub mod cli;
pub mod coverage;
pub mod fmt_fast;
pub mod outputs;
