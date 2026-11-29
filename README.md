# CorgiCov 0.1.0rc1 computes mosdepth-compatible BAM coverage in pure Rust with bounded memory

CorgiCov (`kairyu-compute/corgicov`) is a standalone, pure-Rust BAM coverage engine compatible with upstream `brentp/mosdepth` `v0.3.15` (`aa285a8d103de4982cbb2ffcef249c2b97ed09ca`, MIT License). It requires zero `libhts` linkage and avoids allocating whole-chromosome `int32` coverage arrays (`4 * chrom_len` bytes).

## How CorgiCov stays fast and bounded in memory

- **Parallel `libdeflater` BGZF/BAM streaming**: Decompresses BGZF blocks in parallel across a bounded `rayon` pool and reads raw BAM records with zero-copy slice views. Coverage scanning inspects only `refID`, `pos`, `flag`, `mapq`, mate fields, and CIGAR operations (`M`, `=`, `X`, `D`, `N`), skipping sequence, quality scores, and auxiliary tags unless `--read-groups`, `--exclude-tag`, or a SAMv1 `CG:B,I` long CIGAR is needed.
- **Tiled sweep-line coverage engine**: Evaluates each chromosome in fixed-size tiles (default `2 Mi` bases = `8 MiB` `i32` array, scaled down under `--memory-budget` `Advisory` mode to as low as `64 Ki` bases = `256 KiB`). Difference events crossing into later tiles spill to an ordered `BTreeMap` and fold in as the sweep advances. Empty spans skip in constant time.
- **Parallel BGZF output and pure-Rust CSI indexing**: Writes `.per-base.bed.gz`, `.regions.bed.gz`, `.quantized.bed.gz`, and `.thresholds.bed.gz` with parallel `libdeflater` block compression and tabix-compatible UCSC-preset CSI v1 indexes (`.csi`), or omits indexes when `--no-csi` is passed.
- **Drop-in `mosdepth v0.3.15` semantics**: Matches default flag exclusion (`-F 1796`), `-i/--include-flag`, `-Q/--mapq`, CIGAR deletion/intron exclusion and proper-pair mate-overlap deduplication in default mode, `-x/--fast-mode`, `-a/--fragment-mode`, `-b/--by <window|BED>`, `-n/--no-per-base`, `-T/--thresholds`, `-q/--quantize` (`MOSDEPTH_Q*`), `-m/--use-median`, `-R/--read-groups`, `--exclude-tag`, `--precision` (`MOSDEPTH_PRECISION`), and empty-contig handling.

## Build and usage

```bash
cargo build --release
./target/release/corgicov --version
./target/release/corgicov -t 4 --by 10000 -T 1,5,10,20 -q 0:1:10:50: out sample.bam
./target/release/corgicov -t 4 --no-per-base --by regions.bed --memory-budget 64M out sample.bam
```

### CorgiCov extensions beyond `mosdepth v0.3.15`

- `--memory-budget <SIZE>`: `Advisory` memory target (for example `64M`, `512M`, `2G`) that sizes the coverage tile buffer and BGZF block batches without changing coverage results.
- `--precision <int>`: CLI override for decimal precision (default `2` or `MOSDEPTH_PRECISION`).
- `--no-csi`: Skip writing `.csi` index files for `.bed.gz` outputs.

## Known limits

- **BAM only**: CRAM input is not supported in this zero-`libhts` build. Convert CRAM to coordinate-sorted BAM with `samtools view -b` before running `corgicov`.
- **Advisory memory budget**: `--memory-budget` sizes tile buffers and I/O batches; it does not hard-cap OS page cache or allocator fragmentation.
- **D4 output**: `--d4` format is not included in `0.1.0rc1`.

## Verification

```bash
cargo test --release
python3 tests/verify_parity.py --corgicov ./target/release/corgicov
```

## License

MIT License. See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
