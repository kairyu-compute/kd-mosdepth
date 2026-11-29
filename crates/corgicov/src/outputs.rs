//! Streaming coverage statistics, distributions, per-base RLE, quantized RLE, and region/threshold accumulators.

use std::io::Write;

use crate::bam_io::BamIoError;
use crate::bed::BedInterval;
use crate::bgzf_writer::BgzfBedWriter;
use crate::fmt_fast::{push_fixed_f64, push_i32, push_u32, push_u64};

pub const MAX_COVERAGE: i32 = 400_000;
const COUNT_STAT_SIZE: usize = 65_536;

/// Summary statistics matching `depthstat.nim::depth_stat`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DepthStat {
    pub cum_length: u64,
    pub cum_depth: u64,
    pub min_depth: u32,
    pub max_depth: u32,
}

impl DepthStat {
    pub fn empty() -> Self {
        Self {
            cum_length: 0,
            cum_depth: 0,
            min_depth: u32::MAX,
            max_depth: 0,
        }
    }

    #[inline]
    pub fn add_run(&mut self, len: u64, depth: u32) {
        if len == 0 {
            return;
        }
        self.cum_length += len;
        self.cum_depth += len * (depth as u64);
        if depth < self.min_depth {
            self.min_depth = depth;
        }
        if depth > self.max_depth {
            self.max_depth = depth;
        }
    }

    #[inline]
    pub fn merge(&mut self, other: DepthStat) {
        self.cum_length += other.cum_length;
        self.cum_depth += other.cum_depth;
        if other.min_depth < self.min_depth {
            self.min_depth = other.min_depth;
        }
        if other.max_depth > self.max_depth {
            self.max_depth = other.max_depth;
        }
    }

    pub fn mean(&self) -> f64 {
        if self.cum_length > 0 {
            (self.cum_depth as f64) / (self.cum_length as f64)
        } else {
            0.0
        }
    }

    pub fn display_min(&self) -> u32 {
        if self.min_depth == u32::MAX {
            0
        } else {
            self.min_depth
        }
    }
}

/// Exact histogram-based median calculator matching `depthstat.nim::CountStat[uint32]`.
#[derive(Debug, Clone)]
pub struct CountStat {
    counts: Vec<u32>,
    n: usize,
}

impl CountStat {
    pub fn new() -> Self {
        Self {
            counts: vec![0u32; COUNT_STAT_SIZE],
            n: 0,
        }
    }

    #[inline]
    pub fn add(&mut self, value: u32) {
        self.n += 1;
        let idx = (value as usize).min(COUNT_STAT_SIZE - 1);
        self.counts[idx] += 1;
    }

    #[inline]
    pub fn add_run(&mut self, len: usize, value: u32) {
        if len == 0 {
            return;
        }
        self.n += len;
        let idx = (value as usize).min(COUNT_STAT_SIZE - 1);
        self.counts[idx] += len as u32;
    }

    pub fn median(&self) -> i32 {
        let stop_n = (0.5 + (self.n as f64) * 0.5) as usize;
        let mut cum = 0usize;
        for (i, &cnt) in self.counts.iter().enumerate() {
            cum += cnt as usize;
            if cum >= stop_n {
                return i as i32;
            }
        }
        -1
    }

    pub fn clear(&mut self) {
        if self.n == 0 {
            return;
        }
        self.n = 0;
        self.counts.fill(0);
    }
}

/// Depth histogram matching `mosdepth.nim` `global_distribution` / `region_distribution`.
#[derive(Debug, Clone)]
pub struct DepthDistribution {
    pub counts: Vec<i64>,
}

impl DepthDistribution {
    pub fn new() -> Self {
        Self {
            counts: vec![0i64; 512],
        }
    }

    pub fn clear(&mut self) {
        self.counts.fill(0);
    }

    /// Increment histogram bucket for a constant-depth run of length `run_len`.
    #[inline]
    pub fn add_run(&mut self, mut depth: i32, run_len: i64) {
        if depth < 0 || run_len <= 0 {
            return;
        }
        if depth > MAX_COVERAGE {
            depth = MAX_COVERAGE - 10;
        }
        let d = depth as usize;
        if d >= self.counts.len() - 1 {
            self.counts.resize(d + 10, 0);
        }
        self.counts[d] += run_len;
    }

    /// Increment fixed-window region distribution bucket matching `mosdepth.nim` line 769.
    #[inline]
    pub fn add_window_mean(&mut self, me: f64) {
        let rounded = me.round() as i64;
        let max_idx = (self.counts.len() - 1) as i64;
        let idx = rounded.clamp(0, max_idx) as usize;
        self.counts[idx] += 1;
    }

    pub fn sum_into(&self, dst: &mut DepthDistribution) {
        if self.counts.len() > dst.counts.len() {
            dst.counts.resize(self.counts.len(), 0);
        }
        for (i, &v) in self.counts.iter().enumerate() {
            dst.counts[i] += v;
        }
    }

    /// Write reverse-cumulative distribution matching `mosdepth.nim::write_distribution`.
    pub fn write<W: Write>(
        &self,
        chrom: &str,
        precision: usize,
        out: &mut W,
    ) -> Result<(), BamIoError> {
        let sum: i64 = self.counts.iter().sum();
        if sum < 1 {
            return Ok(());
        }
        let sum_f = sum as f64;
        let mut cum = 0.0f64;
        let mut line = Vec::with_capacity(64);
        for irev in (0..self.counts.len()).rev() {
            let v = self.counts[irev];
            if irev > 300 && v == 0 {
                continue;
            }
            cum += (v as f64) / sum_f;
            if cum < 8e-5 {
                continue;
            }
            line.clear();
            line.extend_from_slice(chrom.as_bytes());
            line.push(b'\t');
            push_u64(&mut line, irev as u64);
            line.push(b'\t');
            push_fixed_f64(&mut line, cum, precision);
            line.push(b'\n');
            out.write_all(&line)
                .map_err(|e| BamIoError::Io(format!("Failed writing distribution: {e}")))?;
        }
        Ok(())
    }
}

pub fn write_summary_header<W: Write>(out: &mut W) -> Result<(), BamIoError> {
    out.write_all(b"chrom\tlength\tbases\tmean\tmin\tmax\n")
        .map_err(|e| BamIoError::Io(format!("Failed writing summary header: {e}")))
}

pub fn write_summary_row<W: Write>(
    region: &str,
    stat: DepthStat,
    precision: usize,
    out: &mut W,
) -> Result<(), BamIoError> {
    let mut line = Vec::with_capacity(96);
    line.extend_from_slice(region.as_bytes());
    line.push(b'\t');
    push_u64(&mut line, stat.cum_length);
    line.push(b'\t');
    push_u64(&mut line, stat.cum_depth);
    line.push(b'\t');
    push_fixed_f64(&mut line, stat.mean(), precision);
    line.push(b'\t');
    push_u32(&mut line, stat.display_min());
    line.push(b'\t');
    push_u32(&mut line, stat.max_depth);
    line.push(b'\n');
    out.write_all(&line)
        .map_err(|e| BamIoError::Io(format!("Failed writing summary row: {e}")))
}

/// Build quantize lookup labels respecting `MOSDEPTH_Q{i}` env vars, matching `mosdepth.nim::make_lookup`.
pub fn make_quantize_lookup(quants: &[i64]) -> Vec<String> {
    if quants.len() < 2 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(quants.len() - 1);
    for i in 0..quants.len() - 1 {
        let env_key = format!("MOSDEPTH_Q{i}");
        let label = match std::env::var(&env_key) {
            Ok(val) if !val.is_empty() => val,
            _ => {
                if quants[i + 1] == i64::MAX {
                    format!("{}:inf", quants[i])
                } else {
                    format!("{}:{}", quants[i], quants[i + 1])
                }
            }
        };
        out.push(label);
    }
    out
}

/// Exact match to `mosdepth.nim::linear_search`.
#[inline]
pub fn quantize_bin(q: i32, quants: &[i64]) -> Option<usize> {
    let q64 = q as i64;
    if quants.len() < 2 || q64 < quants[0] || q64 > quants[quants.len() - 1] {
        return None;
    }
    let mut idx = quants.len() - 1;
    for (i, &val) in quants.iter().enumerate() {
        if val > q64 {
            idx = i - 1;
            break;
        }
        if val == q64 {
            idx = i;
            break;
        }
    }
    if idx < quants.len() - 1 {
        Some(idx)
    } else {
        None
    }
}

/// Streaming per-base RLE emitter that merges constant-depth runs seamlessly across tile boundaries.
pub struct PerBaseRleState {
    chrom: String,
    run_start: u32,
    run_depth: i32,
    started: bool,
    line_buf: Vec<u8>,
}

impl PerBaseRleState {
    pub fn new(chrom: &str) -> Self {
        Self {
            chrom: chrom.to_string(),
            run_start: 0,
            run_depth: -1,
            started: false,
            line_buf: Vec::with_capacity(64),
        }
    }

    #[inline]
    pub fn push_run(
        &mut self,
        start: u32,
        depth: i32,
        writer: &mut BgzfBedWriter,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        if !self.started {
            self.run_start = start;
            self.run_depth = depth;
            self.started = true;
            return Ok(());
        }
        if depth == self.run_depth {
            return Ok(());
        }
        self.emit_segment(self.run_start, start, self.run_depth, writer, pool)?;
        self.run_start = start;
        self.run_depth = depth;
        Ok(())
    }

    pub fn finish(
        &mut self,
        chrom_len: u32,
        writer: &mut BgzfBedWriter,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        if self.started && self.run_start < chrom_len {
            self.emit_segment(self.run_start, chrom_len, self.run_depth, writer, pool)?;
        }
        Ok(())
    }

    #[inline]
    fn emit_segment(
        &mut self,
        beg: u32,
        end: u32,
        depth: i32,
        writer: &mut BgzfBedWriter,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        self.line_buf.clear();
        self.line_buf.extend_from_slice(self.chrom.as_bytes());
        self.line_buf.push(b'\t');
        push_u32(&mut self.line_buf, beg);
        self.line_buf.push(b'\t');
        push_u32(&mut self.line_buf, end);
        self.line_buf.push(b'\t');
        push_i32(&mut self.line_buf, depth);
        self.line_buf.push(b'\n');
        writer.write_interval_line(&self.line_buf, &self.chrom, beg, end, pool)
    }
}

/// Streaming quantized RLE emitter merging adjacent runs in the same quantize bin across tiles.
pub struct QuantizedRleState {
    chrom: String,
    run_start: u32,
    run_bin: Option<usize>,
    started: bool,
    line_buf: Vec<u8>,
}

impl QuantizedRleState {
    pub fn new(chrom: &str) -> Self {
        Self {
            chrom: chrom.to_string(),
            run_start: 0,
            run_bin: None,
            started: false,
            line_buf: Vec::with_capacity(64),
        }
    }

    #[inline]
    pub fn push_run(
        &mut self,
        start: u32,
        bin: Option<usize>,
        lookup: &[String],
        writer: &mut BgzfBedWriter,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        if !self.started {
            self.run_start = start;
            self.run_bin = bin;
            self.started = true;
            return Ok(());
        }
        if bin == self.run_bin {
            return Ok(());
        }
        if let Some(b) = self.run_bin {
            self.emit_segment(self.run_start, start, &lookup[b], writer, pool)?;
        }
        self.run_start = start;
        self.run_bin = bin;
        Ok(())
    }

    pub fn finish(
        &mut self,
        chrom_len: u32,
        lookup: &[String],
        writer: &mut BgzfBedWriter,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        if self.started && self.run_start < chrom_len {
            if let Some(b) = self.run_bin {
                self.emit_segment(self.run_start, chrom_len, &lookup[b], writer, pool)?;
            }
        }
        Ok(())
    }

    #[inline]
    fn emit_segment(
        &mut self,
        beg: u32,
        end: u32,
        label: &str,
        writer: &mut BgzfBedWriter,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        self.line_buf.clear();
        self.line_buf.extend_from_slice(self.chrom.as_bytes());
        self.line_buf.push(b'\t');
        push_u32(&mut self.line_buf, beg);
        self.line_buf.push(b'\t');
        push_u32(&mut self.line_buf, end);
        self.line_buf.push(b'\t');
        self.line_buf.extend_from_slice(label.as_bytes());
        self.line_buf.push(b'\n');
        writer.write_interval_line(&self.line_buf, &self.chrom, beg, end, pool)
    }
}

/// Active accumulator for one BED/window interval that may span multiple coverage tiles.
struct ActiveRegion {
    idx: usize,
    start: u32,
    stop: u32,
    name: String,
    denom: f64,
    imean_acc: f64,
    stat: DepthStat,
    threshold_counts: Vec<u32>,
    median_stat: Option<CountStat>,
    computed_val: Option<f64>,
    finished: bool,
}

/// Streaming region & threshold evaluator handling overlapping and cross-tile intervals in sorted order.
pub struct RegionSweep {
    chrom: String,
    chrom_len: u32,
    is_window_mode: bool,
    use_median: bool,
    precision: usize,
    thresholds: Vec<i32>,
    intervals: Vec<BedInterval>,
    next_idx: usize,
    next_emit_idx: usize,
    active: Vec<ActiveRegion>,
    median_pool: Vec<CountStat>,
    pub chrom_region_stat: DepthStat,
    line_buf: Vec<u8>,
}

impl RegionSweep {
    pub fn new(
        chrom: &str,
        chrom_len: u32,
        is_window_mode: bool,
        use_median: bool,
        precision: usize,
        thresholds: &[i32],
        intervals: Vec<BedInterval>,
    ) -> Self {
        Self {
            chrom: chrom.to_string(),
            chrom_len,
            is_window_mode,
            use_median,
            precision,
            thresholds: thresholds.to_vec(),
            intervals,
            next_idx: 0,
            next_emit_idx: 0,
            active: Vec::new(),
            median_pool: Vec::new(),
            chrom_region_stat: DepthStat::empty(),
            line_buf: Vec::with_capacity(128),
        }
    }

    fn admit_up_to(&mut self, limit_pos: u32) {
        while self.next_idx < self.intervals.len()
            && self.intervals[self.next_idx].start < limit_pos
        {
            let iv = &self.intervals[self.next_idx];
            let median_stat = if self.use_median {
                let mut cs = self.median_pool.pop().unwrap_or_else(CountStat::new);
                cs.clear();
                Some(cs)
            } else {
                None
            };
            let denom = if iv.stop > iv.start {
                (iv.stop - iv.start) as f64
            } else {
                0.0
            };
            self.active.push(ActiveRegion {
                idx: self.next_idx,
                start: iv.start,
                stop: iv.stop,
                name: iv.name.clone(),
                denom,
                imean_acc: 0.0,
                stat: DepthStat::empty(),
                threshold_counts: vec![0u32; self.thresholds.len()],
                median_stat,
                computed_val: None,
                finished: false,
            });
            self.next_idx += 1;
        }
    }

    fn finalize_region(&mut self, pos_in_active: usize) {
        let reg = &mut self.active[pos_in_active];
        if reg.finished {
            return;
        }
        reg.finished = true;
        let val: f64 = if let Some(cs) = reg.median_stat.take() {
            let med = if reg.start > self.chrom_len {
                0.0
            } else {
                cs.median() as f64
            };
            self.median_pool.push(cs);
            med
        } else if reg.start > self.chrom_len || reg.stop <= reg.start {
            0.0
        } else {
            reg.imean_acc
        };
        reg.computed_val = Some(val);
    }

    /// Fast path for a constant-zero coverage span `[span_start, span_end)` (no tile scan needed).
    pub fn process_zero_span(
        &mut self,
        span_start: u32,
        span_end: u32,
        region_dist: &mut DepthDistribution,
        fregion: &mut BgzfBedWriter,
        mut fthresholds: Option<&mut BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        if span_start >= span_end {
            return Ok(());
        }
        self.admit_up_to(span_end);
        let mut to_finalize = Vec::new();
        for (i, reg) in self.active.iter_mut().enumerate() {
            if reg.finished {
                continue;
            }
            let ov_start = reg.start.max(span_start);
            let ov_end = reg.stop.min(span_end);
            if ov_start < ov_end {
                let run_len = (ov_end - ov_start) as usize;
                reg.stat.add_run(run_len as u64, 0);
                if !self.is_window_mode {
                    region_dist.add_run(0, run_len as i64);
                }
                if let Some(ref mut cs) = reg.median_stat {
                    cs.add_run(run_len, 0);
                }
                if !self.thresholds.is_empty() {
                    for (ti, &t) in self.thresholds.iter().enumerate() {
                        if 0 < t {
                            break;
                        }
                        reg.threshold_counts[ti] += run_len as u32;
                    }
                }
            }
            if reg.stop <= span_end || span_end >= self.chrom_len {
                to_finalize.push(i);
            }
        }
        for i in to_finalize {
            self.finalize_region(i);
        }
        self.drain_ready(region_dist, fregion, fthresholds.as_deref_mut(), pool)
    }

    /// Process a single finalized tile `[tile_start, tile_end)` whose coverage values are in `depths`.
    pub fn process_tile(
        &mut self,
        tile_start: u32,
        tile_end: u32,
        depths: &[i32],
        region_dist: &mut DepthDistribution,
        fregion: &mut BgzfBedWriter,
        mut fthresholds: Option<&mut BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        self.admit_up_to(tile_end);

        let mut to_finalize = Vec::new();
        for (idx_a, reg) in self.active.iter_mut().enumerate() {
            if reg.finished {
                continue;
            }
            let ov_start = reg.start.max(tile_start);
            let ov_end = reg.stop.min(tile_end);
            if ov_start < ov_end {
                let local_start = (ov_start - tile_start) as usize;
                let local_end = (ov_end - tile_start) as usize;
                let slice = &depths[local_start..local_end];

                let mut i = 0usize;
                let slen = slice.len();
                while i < slen {
                    let d = slice[i];
                    let run_s = i;
                    i += 1;
                    while i < slen && slice[i] == d {
                        i += 1;
                    }
                    let run_len = i - run_s;
                    let du32 = d.max(0) as u32;
                    reg.stat.add_run(run_len as u64, du32);

                    if !self.use_median && d != 0 && reg.denom > 0.0 {
                        // Match `mosdepth.nim::imean` per-base f64 accumulation bit-for-bit.
                        let step = (d as f64) / reg.denom;
                        let mut acc = reg.imean_acc;
                        for _ in 0..run_len {
                            acc += step;
                        }
                        reg.imean_acc = acc;
                    }

                    if !self.is_window_mode {
                        region_dist.add_run(d, run_len as i64);
                    }
                    if let Some(ref mut cs) = reg.median_stat {
                        cs.add_run(run_len, du32);
                    }
                    if !self.thresholds.is_empty() {
                        for (ti, &t) in self.thresholds.iter().enumerate() {
                            if d < t {
                                break;
                            }
                            reg.threshold_counts[ti] += run_len as u32;
                        }
                    }
                }
            }

            if reg.stop <= tile_end || tile_end >= self.chrom_len {
                to_finalize.push(idx_a);
            }
        }
        for idx_a in to_finalize {
            self.finalize_region(idx_a);
        }

        self.drain_ready(region_dist, fregion, fthresholds.as_deref_mut(), pool)
    }

    /// Emit any remaining intervals (including regions starting at or past `chrom_len`).
    pub fn finish(
        &mut self,
        region_dist: &mut DepthDistribution,
        fregion: &mut BgzfBedWriter,
        mut fthresholds: Option<&mut BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        while self.next_idx < self.intervals.len() {
            let iv = &self.intervals[self.next_idx];
            if iv.start >= self.chrom_len && !self.is_window_mode {
                eprintln!(
                    "[corgicov] warning requested interval outside of chromosome range:{}..{}",
                    iv.start, iv.stop
                );
            }
            self.active.push(ActiveRegion {
                idx: self.next_idx,
                start: iv.start,
                stop: iv.stop,
                name: iv.name.clone(),
                denom: 0.0,
                imean_acc: 0.0,
                stat: DepthStat::empty(),
                threshold_counts: vec![0u32; self.thresholds.len()],
                median_stat: None,
                computed_val: Some(0.0),
                finished: true,
            });
            self.next_idx += 1;
        }
        for i in 0..self.active.len() {
            if !self.active[i].finished {
                self.finalize_region(i);
            }
        }
        self.drain_ready(region_dist, fregion, fthresholds.as_deref_mut(), pool)
    }

    fn drain_ready(
        &mut self,
        region_dist: &mut DepthDistribution,
        fregion: &mut BgzfBedWriter,
        mut fthresholds: Option<&mut BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        loop {
            let Some(pos) = self
                .active
                .iter()
                .position(|r| r.idx == self.next_emit_idx && r.finished)
            else {
                break;
            };
            let reg = self.active.remove(pos);
            let val = reg.computed_val.unwrap_or(0.0);

            self.chrom_region_stat.merge(reg.stat);

            self.line_buf.clear();
            self.line_buf.extend_from_slice(self.chrom.as_bytes());
            self.line_buf.push(b'\t');
            push_u32(&mut self.line_buf, reg.start);
            self.line_buf.push(b'\t');
            push_u32(&mut self.line_buf, reg.stop);
            if !reg.name.is_empty() {
                self.line_buf.push(b'\t');
                self.line_buf.extend_from_slice(reg.name.as_bytes());
            }
            self.line_buf.push(b'\t');
            push_fixed_f64(&mut self.line_buf, val, self.precision);
            self.line_buf.push(b'\n');
            fregion.write_interval_line(&self.line_buf, &self.chrom, reg.start, reg.stop, pool)?;

            if self.is_window_mode {
                region_dist.add_window_mean(val);
            }

            if let Some(ref mut fthr) = fthresholds {
                self.line_buf.clear();
                self.line_buf.extend_from_slice(self.chrom.as_bytes());
                self.line_buf.push(b'\t');
                push_u32(&mut self.line_buf, reg.start);
                self.line_buf.push(b'\t');
                push_u32(&mut self.line_buf, reg.stop);
                self.line_buf.push(b'\t');
                if reg.name.is_empty() {
                    self.line_buf.extend_from_slice(b"unknown");
                } else {
                    self.line_buf.extend_from_slice(reg.name.as_bytes());
                }
                for &cnt in &reg.threshold_counts {
                    self.line_buf.push(b'\t');
                    push_u32(&mut self.line_buf, cnt);
                }
                self.line_buf.push(b'\n');
                fthr.write_interval_line(&self.line_buf, &self.chrom, reg.start, reg.stop, pool)?;
            }

            self.next_emit_idx += 1;
        }
        Ok(())
    }
}
