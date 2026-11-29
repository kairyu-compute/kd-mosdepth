//! Tiled, bounded-memory coverage engine matching `mosdepth v0.3.15` semantics.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};

use crate::bam_io::{
    build_rayon_pool, load_bam_index, read_bam_header_from_path, BamIoError, BamRecordView,
    BamTarget, BgzfStream, BAM_FPROPER_PAIR, BAM_FREAD2, BAM_FSUPPLEMENTARY, BAM_READER_BUF_BYTES,
};
use crate::bed::{generate_windows, load_bed_table, BedInterval};
use crate::bgzf_writer::{csi_depth_for_max_len, BgzfBedWriter};
use crate::budget::ExecutionPlan;
use crate::cli::{ByMode, Config};
use crate::fmt_fast::{push_fixed_f64, push_u32};
use crate::outputs::{
    make_quantize_lookup, quantize_bin, write_summary_header, write_summary_row, DepthDistribution,
    DepthStat, PerBaseRleState, QuantizedRleState, RegionSweep,
};

/// Emit coalesced reference-and-query-consuming `[start, stop)` blocks from raw BAM CIGAR bytes.
/// Matches `mosdepth.nim::gen_start_ends` (`M=0, ==7, X=8` contribute depth; `D=2, N=3` skip depth).
#[inline]
pub fn emit_cigar_blocks<F: FnMut(i32, i32)>(cigar_bytes: &[u8], ipos: i32, mut emit: F) {
    if cigar_bytes.len() == 4 {
        let w = u32::from_le_bytes([
            cigar_bytes[0],
            cigar_bytes[1],
            cigar_bytes[2],
            cigar_bytes[3],
        ]);
        let op = w & 0x0F;
        if op == 0 || op == 7 || op == 8 {
            let olen = (w >> 4) as i32;
            emit(ipos, ipos.saturating_add(olen));
            return;
        }
    }
    let mut pos = ipos;
    let mut block_start: i32 = -1;
    let mut block_stop: i32 = -1;
    for chunk in cigar_bytes.chunks_exact(4) {
        let w = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
        let op = w & 0x0F;
        let olen = (w >> 4) as i32;
        match op {
            0 | 7 | 8 => {
                if pos != block_stop {
                    if block_stop != -1 {
                        emit(block_start, block_stop);
                    }
                    block_start = pos;
                }
                block_stop = pos.saturating_add(olen);
                pos = block_stop;
            }
            2 | 3 => {
                pos = pos.saturating_add(olen);
            }
            _ => {}
        }
    }
    if block_stop != -1 {
        emit(block_start, block_stop);
    }
}

/// Compact mate record cached for overlapping proper-pair deduplication.
struct CachedMate {
    stop: i32,
    mate_pos: i32,
    n_cigar: usize,
    blocks: Vec<(i32, i32)>,
}

/// Streaming tiled difference-array coverage accumulator for a single contig.
struct ContigTiler<'a> {
    chrom: &'a str,
    chrom_len: u32,
    tile_len: u32,
    tile_start: u32,
    tile_end: u32,
    carry_depth: i32,
    diff: &'a mut Vec<i32>,
    spill: BTreeMap<u32, i32>,
    chrom_stat: DepthStat,
    chrom_global_dist: &'a mut DepthDistribution,
    chrom_region_dist: &'a mut DepthDistribution,
    per_base_rle: Option<PerBaseRleState>,
    quant_rle: Option<QuantizedRleState>,
    region_sweep: Option<RegionSweep>,
}

impl<'a> ContigTiler<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        chrom: &'a str,
        chrom_len: u32,
        tile_len: u32,
        diff: &'a mut Vec<i32>,
        chrom_global_dist: &'a mut DepthDistribution,
        chrom_region_dist: &'a mut DepthDistribution,
        enable_per_base: bool,
        enable_quantize: bool,
        region_sweep: Option<RegionSweep>,
    ) -> Self {
        let eff_tile = tile_len.min(chrom_len.max(1));
        let tile_end = eff_tile.min(chrom_len);
        if diff.len() < tile_end as usize {
            diff.resize(tile_end as usize, 0);
        }
        diff[..tile_end as usize].fill(0);
        Self {
            chrom,
            chrom_len,
            tile_len: eff_tile,
            tile_start: 0,
            tile_end,
            carry_depth: 0,
            diff,
            spill: BTreeMap::new(),
            chrom_stat: DepthStat::empty(),
            chrom_global_dist,
            chrom_region_dist,
            per_base_rle: if enable_per_base {
                Some(PerBaseRleState::new(chrom))
            } else {
                None
            },
            quant_rle: if enable_quantize {
                Some(QuantizedRleState::new(chrom))
            } else {
                None
            },
            region_sweep,
        }
    }

    #[inline]
    fn add_event(&mut self, pos: i32, delta: i32) {
        if delta == 0 || pos >= self.chrom_len as i32 {
            return;
        }
        let p = pos.max(0) as u32;
        if p < self.tile_start {
            self.carry_depth += delta;
        } else if p < self.tile_end {
            self.diff[(p - self.tile_start) as usize] += delta;
        } else {
            *self.spill.entry(p).or_insert(0) += delta;
        }
    }

    #[inline]
    fn add_interval(&mut self, start: i32, stop: i32, delta: i32) {
        if start < stop {
            self.add_event(start, delta);
            self.add_event(stop, -delta);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn advance_before(
        &mut self,
        target_pos: u32,
        config: &Config,
        quant_lookup: &[String],
        fbase: &mut Option<BgzfBedWriter>,
        fquantize: &mut Option<BgzfBedWriter>,
        fregion: &mut Option<BgzfBedWriter>,
        fthresholds: &mut Option<BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        let clamped_target = target_pos.min(self.chrom_len);
        while self.tile_start < self.chrom_len && self.tile_end <= clamped_target {
            self.finalize_current_tile_no_prepare(
                config,
                quant_lookup,
                fbase,
                fquantize,
                fregion,
                fthresholds,
                pool,
            )?;

            // Fast-skip large empty spans BEFORE popping spill events into diff[].
            if self.tile_start < self.chrom_len && self.carry_depth == 0 {
                let next_spill = self
                    .spill
                    .first_key_value()
                    .map(|(&p, _)| p)
                    .unwrap_or(self.chrom_len);
                let skip_until = clamped_target.min(next_spill).min(self.chrom_len);
                if skip_until > self.tile_start {
                    let span_len = (skip_until - self.tile_start) as u64;
                    self.chrom_stat.add_run(span_len, 0);
                    self.chrom_global_dist.add_run(0, span_len as i64);
                    if let (Some(rle), Some(wb)) = (self.per_base_rle.as_mut(), fbase.as_mut()) {
                        rle.push_run(self.tile_start, 0, wb, pool)?;
                    }
                    if let (Some(qrle), Some(wq)) =
                        (self.quant_rle.as_mut(), fquantize.as_mut())
                    {
                        let bin = quantize_bin(0, &config.quantize);
                        qrle.push_run(self.tile_start, bin, quant_lookup, wq, pool)?;
                    }
                    if let (Some(rs), Some(wr)) = (self.region_sweep.as_mut(), fregion.as_mut()) {
                        rs.process_zero_span(
                            self.tile_start,
                            skip_until,
                            self.chrom_region_dist,
                            wr,
                            fthresholds.as_mut(),
                            pool,
                        )?;
                    }
                    self.tile_start = skip_until;
                }
            }

            self.tile_end = self
                .tile_start
                .saturating_add(self.tile_len)
                .min(self.chrom_len);
            self.prepare_tile_buffer();
        }
        Ok(())
    }

    fn prepare_tile_buffer(&mut self) {
        if self.tile_start >= self.chrom_len {
            return;
        }
        let width = (self.tile_end - self.tile_start) as usize;
        if self.diff.len() < width {
            self.diff.resize(width, 0);
        }
        self.diff[..width].fill(0);
        while let Some((&p, _)) = self.spill.first_key_value() {
            if p >= self.tile_end {
                break;
            }
            let (_, delta) = self.spill.pop_first().unwrap();
            self.diff[(p - self.tile_start) as usize] += delta;
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn finalize_current_tile_no_prepare(
        &mut self,
        config: &Config,
        quant_lookup: &[String],
        fbase: &mut Option<BgzfBedWriter>,
        fquantize: &mut Option<BgzfBedWriter>,
        fregion: &mut Option<BgzfBedWriter>,
        fthresholds: &mut Option<BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        let width = (self.tile_end - self.tile_start) as usize;
        if width > 0 {
            let mut running = self.carry_depth;
            for v in &mut self.diff[..width] {
                running += *v;
                *v = running;
            }
            self.carry_depth = running;

            let depths = &self.diff[..width];
            let mut i = 0usize;
            while i < width {
                let d = depths[i];
                let run_s = i;
                i += 1;
                while i < width && depths[i] == d {
                    i += 1;
                }
                let run_len = (i - run_s) as u64;
                let abs_start = self.tile_start + (run_s as u32);
                let du32 = d.max(0) as u32;
                self.chrom_stat.add_run(run_len, du32);
                self.chrom_global_dist.add_run(d, run_len as i64);

                if let (Some(rle), Some(wb)) = (self.per_base_rle.as_mut(), fbase.as_mut()) {
                    rle.push_run(abs_start, d, wb, pool)?;
                }
                if let (Some(qrle), Some(wq)) = (self.quant_rle.as_mut(), fquantize.as_mut()) {
                    let bin = quantize_bin(d, &config.quantize);
                    qrle.push_run(abs_start, bin, quant_lookup, wq, pool)?;
                }
            }

            if let (Some(rs), Some(wr)) = (self.region_sweep.as_mut(), fregion.as_mut()) {
                rs.process_tile(
                    self.tile_start,
                    self.tile_end,
                    depths,
                    self.chrom_region_dist,
                    wr,
                    fthresholds.as_mut(),
                    pool,
                )?;
            }
        }

        self.tile_start = self.tile_end;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn finish(
        mut self,
        config: &Config,
        quant_lookup: &[String],
        fbase: &mut Option<BgzfBedWriter>,
        fquantize: &mut Option<BgzfBedWriter>,
        fregion: &mut Option<BgzfBedWriter>,
        fthresholds: &mut Option<BgzfBedWriter>,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(DepthStat, DepthStat), BamIoError> {
        self.advance_before(
            self.chrom_len,
            config,
            quant_lookup,
            fbase,
            fquantize,
            fregion,
            fthresholds,
            pool,
        )?;
        if self.tile_start < self.chrom_len {
            self.finalize_current_tile_no_prepare(
                config,
                quant_lookup,
                fbase,
                fquantize,
                fregion,
                fthresholds,
                pool,
            )?;
        }

        if let (Some(mut rle), Some(wb)) = (self.per_base_rle.take(), fbase.as_mut()) {
            rle.finish(self.chrom_len, wb, pool)?;
        }
        if let (Some(mut qrle), Some(wq)) = (self.quant_rle.take(), fquantize.as_mut()) {
            qrle.finish(self.chrom_len, quant_lookup, wq, pool)?;
        }
        let region_stat = if let (Some(mut rs), Some(wr)) =
            (self.region_sweep.take(), fregion.as_mut())
        {
            rs.finish(self.chrom_region_dist, wr, fthresholds.as_mut(), pool)?;
            rs.chrom_region_stat
        } else {
            DepthStat::empty()
        };

        let _ = self.chrom;
        Ok((self.chrom_stat, region_stat))
    }
}

/// Filter record against MAPQ, fragment length, exclude/include flags, read groups, and exclude tags.
#[inline]
fn record_passes_filters(rec: &BamRecordView<'_>, config: &Config) -> bool {
    if (rec.mapq as i32) < config.mapq {
        return false;
    }
    let abs_tlen = (rec.tlen as i64).abs();
    if abs_tlen < config.min_frag_len || abs_tlen > config.max_frag_len {
        return false;
    }
    if (rec.flag & config.exclude_flag) != 0 {
        return false;
    }
    if config.include_flag != 0 && (rec.flag & config.include_flag) == 0 {
        return false;
    }
    if !config.read_groups.is_empty() {
        match rec.string_aux_tag(*b"RG") {
            Some(rg) if config.read_groups.contains(rg) => {}
            _ => return false,
        }
    }
    if !config.exclude_tags.is_empty() {
        for ex in &config.exclude_tags {
            if let Some(val) = rec.string_aux_tag(ex.tag) {
                if val == ex.value.as_slice() {
                    return false;
                }
            }
        }
    }
    true
}

struct MateOverlapState {
    seen: HashMap<Box<[u8]>, CachedMate>,
    rec_blocks: Vec<(i32, i32)>,
    sweep_events: Vec<(i32, i32)>,
}

impl MateOverlapState {
    fn new() -> Self {
        Self {
            seen: HashMap::new(),
            rec_blocks: Vec::with_capacity(16),
            sweep_events: Vec::with_capacity(32),
        }
    }

    fn clear(&mut self) {
        self.seen.clear();
    }

    /// Prune entries whose mate coordinate is already behind the coordinate-sorted cursor.
    fn evict_behind(&mut self, cur_pos: i32) {
        if self.seen.len() >= 4096 {
            self.seen.retain(|_, m| m.mate_pos >= cur_pos);
        }
    }
}

/// Apply one surviving record into `tiler` (default CIGAR+overlap or `--fast-mode`).
#[inline]
fn apply_record_to_tiler(
    rec: &BamRecordView<'_>,
    config: &Config,
    tiler: &mut ContigTiler<'_>,
    ov_state: &mut MateOverlapState,
) {
    if config.fast_mode {
        let stop = rec.reference_end();
        tiler.add_interval(rec.pos, stop, 1);
        return;
    }

    let cigar_bytes = rec.effective_cigar_bytes();
    let n_cigar = cigar_bytes.len() / 4;

    if (rec.flag & BAM_FPROPER_PAIR) != 0 && (rec.flag & BAM_FSUPPLEMENTARY) == 0 {
        let stop = rec.reference_end();
        let qname = rec.qname_bytes();
        let should_store = rec.tid == rec.mtid
            && stop > rec.mpos
            && (rec.pos < rec.mpos || (rec.pos == rec.mpos && !ov_state.seen.contains_key(qname)));

        if should_store {
            ov_state.evict_behind(rec.pos);
            let mut blocks = Vec::new();
            if n_cigar > 1 {
                emit_cigar_blocks(cigar_bytes, rec.pos, |s, e| blocks.push((s, e)));
            } else {
                emit_cigar_blocks(cigar_bytes, rec.pos, |s, e| blocks.push((s, e)));
            }
            ov_state.seen.insert(
                qname.into(),
                CachedMate {
                    stop,
                    mate_pos: rec.mpos,
                    n_cigar,
                    blocks,
                },
            );
        } else if let Some(mate) = ov_state.seen.remove(qname) {
            if n_cigar == 1 && mate.n_cigar == 1 && !mate.blocks.is_empty() {
                let ov_end = stop.min(mate.stop);
                tiler.add_interval(rec.pos, ov_end, -1);
            } else {
                ov_state.rec_blocks.clear();
                emit_cigar_blocks(cigar_bytes, rec.pos, |s, e| {
                    ov_state.rec_blocks.push((s, e));
                });

                ov_state.sweep_events.clear();
                for &(s, e) in &ov_state.rec_blocks {
                    ov_state.sweep_events.push((s, 1));
                    ov_state.sweep_events.push((e, -1));
                }
                for &(s, e) in &mate.blocks {
                    ov_state.sweep_events.push((s, 1));
                    ov_state.sweep_events.push((e, -1));
                }
                ov_state
                    .sweep_events
                    .sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

                let mut pair_depth = 0i32;
                let mut last_pos = 0i32;
                for &(p, v) in &ov_state.sweep_events {
                    if v == -1 && pair_depth == 2 && last_pos < p {
                        tiler.add_interval(last_pos, p, -1);
                    }
                    pair_depth += v;
                    last_pos = p;
                }
            }
        }
    }

    emit_cigar_blocks(cigar_bytes, rec.pos, |s, e| {
        tiler.add_interval(s, e, 1);
    });
}

/// Emit outputs for a contig that had zero records in the BAM (`mosdepth` `tid == -2` semantics).
#[allow(clippy::too_many_arguments)]
fn emit_empty_contig(
    target: &BamTarget,
    config: &Config,
    quant_lookup: &[String],
    intervals: Option<Vec<BedInterval>>,
    fbase: &mut Option<BgzfBedWriter>,
    fquantize: &mut Option<BgzfBedWriter>,
    fregion: &mut Option<BgzfBedWriter>,
    fthresholds: &mut Option<BgzfBedWriter>,
    pool: Option<&rayon::ThreadPool>,
) -> Result<(), BamIoError> {
    let mut line = Vec::with_capacity(96);

    if let (Some(ivs), Some(wr)) = (intervals, fregion.as_mut()) {
        for r in &ivs {
            line.clear();
            line.extend_from_slice(target.name.as_bytes());
            line.push(b'\t');
            push_u32(&mut line, r.start);
            line.push(b'\t');
            push_u32(&mut line, r.stop);
            if !r.name.is_empty() {
                line.push(b'\t');
                line.extend_from_slice(r.name.as_bytes());
            }
            line.push(b'\t');
            push_fixed_f64(&mut line, 0.0, config.precision);
            line.push(b'\n');
            wr.write_interval_line(&line, &target.name, r.start, r.stop, pool)?;

            if let Some(ref mut wt) = fthresholds {
                line.clear();
                line.extend_from_slice(target.name.as_bytes());
                line.push(b'\t');
                push_u32(&mut line, r.start);
                line.push(b'\t');
                push_u32(&mut line, r.stop);
                line.push(b'\t');
                if r.name.is_empty() {
                    line.extend_from_slice(b"unknown");
                } else {
                    line.extend_from_slice(r.name.as_bytes());
                }
                for _ in &config.thresholds {
                    line.extend_from_slice(b"\t0");
                }
                line.push(b'\n');
                wt.write_interval_line(&line, &target.name, r.start, r.stop, pool)?;
            }
        }
    }

    if let Some(ref mut wb) = fbase {
        line.clear();
        line.extend_from_slice(target.name.as_bytes());
        line.extend_from_slice(b"\t0\t");
        push_u32(&mut line, target.length);
        line.extend_from_slice(b"\t0\n");
        wb.write_interval_line(&line, &target.name, 0, target.length, pool)?;
    }

    if let Some(ref mut wq) = fquantize {
        if !config.quantize.is_empty() && config.quantize[0] == 0 && !quant_lookup.is_empty() {
            line.clear();
            line.extend_from_slice(target.name.as_bytes());
            line.extend_from_slice(b"\t0\t");
            push_u32(&mut line, target.length);
            line.push(b'\t');
            line.extend_from_slice(quant_lookup[0].as_bytes());
            line.push(b'\n');
            wq.write_interval_line(&line, &target.name, 0, target.length, pool)?;
        }
    }

    Ok(())
}

/// Run CorgiCov end-to-end according to `config`.
pub fn run(config: &Config) -> Result<(), String> {
    let header = read_bam_header_from_path(&config.bam_path).map_err(|e| e.to_string())?;
    let plan = ExecutionPlan::build(config.threads, config.memory_budget);
    let pool = build_rayon_pool(plan.effective_threads).map_err(|e| e.to_string())?;

    let sub_targets: Vec<BamTarget> = if let Some(ref chrom_name) = config.chrom {
        let Some(tid) = header.tid_of(chrom_name) else {
            return Err(format!("[corgicov] chromosome {chrom_name} not found"));
        };
        vec![header.refs[tid].clone()]
    } else {
        header.refs.clone()
    };

    let mut bed_regions: Option<HashMap<String, Vec<BedInterval>>> = match &config.by {
        Some(ByMode::Bed(path)) => Some(load_bed_table(path)?),
        _ => None,
    };

    let csi_depth = csi_depth_for_max_len(header.max_target_len());
    let write_csi = !config.no_csi;
    let quant_lookup = make_quantize_lookup(&config.quantize);

    let mut fbase = if !config.no_per_base {
        Some(
            BgzfBedWriter::create(
                &format!("{}.per-base.bed.gz", config.prefix),
                1,
                plan.write_batch_blocks,
                write_csi,
                csi_depth,
            )
            .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };

    let mut fquantize = if !config.quantize.is_empty() {
        Some(
            BgzfBedWriter::create(
                &format!("{}.quantized.bed.gz", config.prefix),
                1,
                plan.write_batch_blocks,
                write_csi,
                csi_depth,
            )
            .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };

    let mut fthresholds = if !config.thresholds.is_empty() {
        let mut wt = BgzfBedWriter::create(
            &format!("{}.thresholds.bed.gz", config.prefix),
            1,
            plan.write_batch_blocks,
            write_csi,
            csi_depth,
        )
        .map_err(|e| e.to_string())?;
        let mut hdr = Vec::with_capacity(64);
        hdr.extend_from_slice(b"#chrom\tstart\tend\tregion");
        for &t in &config.thresholds {
            hdr.push(b'\t');
            hdr.extend_from_slice(t.to_string().as_bytes());
            hdr.push(b'X');
        }
        hdr.push(b'\n');
        wt.write_raw_header(&hdr, pool.as_ref())
            .map_err(|e| e.to_string())?;
        Some(wt)
    } else {
        None
    };

    let mut fregion = if config.by.is_some() {
        Some(
            BgzfBedWriter::create(
                &format!("{}.regions.bed.gz", config.prefix),
                4,
                plan.write_batch_blocks,
                write_csi,
                csi_depth,
            )
            .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };

    let mut fh_global_dist = BufWriter::new(
        File::create(format!("{}.mosdepth.global.dist.txt", config.prefix))
            .map_err(|e| format!("could not open global.dist.txt: {e}"))?,
    );
    let mut fh_summary = BufWriter::new(
        File::create(format!("{}.mosdepth.summary.txt", config.prefix))
            .map_err(|e| format!("could not open summary.txt: {e}"))?,
    );
    let mut fh_region_dist = if config.by.is_some() {
        Some(BufWriter::new(
            File::create(format!("{}.mosdepth.region.dist.txt", config.prefix))
                .map_err(|e| format!("could not open region.dist.txt: {e}"))?,
        ))
    } else {
        None
    };

    write_summary_header(&mut fh_summary).map_err(|e| e.to_string())?;

    let mut global_stat = DepthStat::empty();
    let mut global_region_stat = DepthStat::empty();
    let mut global_dist = DepthDistribution::new();
    let mut region_dist = DepthDistribution::new();
    let mut chrom_global_dist = DepthDistribution::new();
    let mut chrom_region_dist = DepthDistribution::new();
    let mut diff_buf: Vec<i32> = Vec::new();
    let mut ov_state = MateOverlapState::new();
    let mut frag_events: Vec<(i32, i32)> = Vec::new();

    // Decide whether to use indexed per-contig seeks or single-pass sequential BGZF streaming.
    let selective_contigs = config.chrom.is_some()
        || (config.no_per_base
            && config.thresholds.is_empty()
            && config.quantize.is_empty()
            && bed_regions.is_some());
    let bam_index = if selective_contigs {
        load_bam_index(&config.bam_path).ok()
    } else {
        None
    };

    let bam_file = File::open(&config.bam_path)
        .map_err(|e| format!("Failed to open BAM '{}': {e}", config.bam_path))?;
    let bam_reader = BufReader::with_capacity(BAM_READER_BUF_BYTES, bam_file);

    enum BamSource<'a> {
        Indexed {
            index: crate::bam_io::BamIndex,
            reader: BufReader<File>,
        },
        Sequential {
            stream: Option<BgzfStream<'a, BufReader<File>>>,
            pending_rec: Option<Vec<u8>>,
            exhausted: bool,
        },
    }

    let mut bam_source = match bam_index {
        Some(index) => BamSource::Indexed {
            index,
            reader: bam_reader,
        },
        None => {
            let stream = match header.first_record_vpos {
                Some(vpos) => Some(
                    BgzfStream::new_at_vpos(
                        bam_reader,
                        vpos,
                        None,
                        plan.read_batch_blocks,
                        pool.as_ref(),
                    )
                    .map_err(|e| e.to_string())?,
                ),
                None => None,
            };
            BamSource::Sequential {
                stream,
                pending_rec: None,
                exhausted: header.first_record_vpos.is_none(),
            }
        }
    };
    let mut scratch_rec: Vec<u8> = Vec::with_capacity(4096);

    for target in &sub_targets {
        chrom_global_dist.clear();
        if config.by.is_some() {
            chrom_region_dist.clear();
        }
        ov_state.clear();
        frag_events.clear();

        if config.no_per_base
            && config.thresholds.is_empty()
            && config.quantize.is_empty()
        {
            if let Some(ref bed_map) = bed_regions {
                if !bed_map.contains_key(&target.name) {
                    continue;
                }
            }
        }

        let target_intervals: Option<Vec<BedInterval>> = match &config.by {
            Some(ByMode::Window(w)) => Some(generate_windows(*w, target.length)),
            Some(ByMode::Bed(_)) => Some(
                bed_regions
                    .as_mut()
                    .and_then(|m| m.remove(&target.name))
                    .unwrap_or_default(),
            ),
            None => None,
        };
        let is_window_mode = matches!(config.by, Some(ByMode::Window(_)));

        let mut found = false;
        let mut tiler: Option<ContigTiler<'_>> = None;

        macro_rules! ensure_tiler {
            () => {
                if tiler.is_none() && !config.fragment_mode {
                    let rs = target_intervals.as_ref().map(|ivs| {
                        RegionSweep::new(
                            &target.name,
                            target.length,
                            is_window_mode,
                            config.use_median,
                            config.precision,
                            &config.thresholds,
                            ivs.clone(),
                        )
                    });
                    tiler = Some(ContigTiler::new(
                        &target.name,
                        target.length,
                        plan.tile_len,
                        &mut diff_buf,
                        &mut chrom_global_dist,
                        &mut chrom_region_dist,
                        !config.no_per_base,
                        !config.quantize.is_empty(),
                        rs,
                    ));
                }
            };
        }

        macro_rules! process_raw_rec {
            ($raw_slice:expr) => {{
                let view = BamRecordView::parse($raw_slice).map_err(|e| e.to_string())?;
                if view.tid != target.tid as i32 {
                    // Should not happen inside matched-tid branch.
                } else {
                    found = true;
                    ensure_tiler!();
                    if record_passes_filters(&view, config) {
                        if config.fragment_mode {
                            if (view.flag & BAM_FREAD2) == 0
                                && (view.flag & BAM_FPROPER_PAIR) != 0
                                && (view.flag & BAM_FSUPPLEMENTARY) == 0
                            {
                                let fstart = view.pos.min(view.mpos);
                                let flen = (view.tlen as i64).abs() as i32;
                                let fend = fstart.saturating_add(flen);
                                if fstart < fend {
                                    frag_events.push((fstart, 1));
                                    frag_events.push((fend, -1));
                                }
                            }
                        } else if let Some(ref mut tl) = tiler {
                            if view.pos >= tl.tile_end as i32 {
                                tl.advance_before(
                                    view.pos as u32,
                                    config,
                                    &quant_lookup,
                                    &mut fbase,
                                    &mut fquantize,
                                    &mut fregion,
                                    &mut fthresholds,
                                    pool.as_ref(),
                                )
                                .map_err(|e| e.to_string())?;
                            }
                            apply_record_to_tiler(&view, config, tl, &mut ov_state);
                        }
                    }
                }
            }};
        }

        match bam_source {
            BamSource::Indexed {
                ref index,
                ref mut reader,
            } => {
                let chunks = index.contig_chunks(target.tid);
                for (s_coff, s_uoff, e_vpos) in chunks {
                    let mut stream = BgzfStream::new(
                        &mut *reader,
                        s_coff,
                        s_uoff,
                        Some(e_vpos),
                        plan.read_batch_blocks,
                        pool.as_ref(),
                    )
                    .map_err(|e| e.to_string())?;
                    let mut past_tid = false;
                    while let Some(raw_rec) = stream
                        .next_record_slice(e_vpos, &mut scratch_rec)
                        .map_err(|e| e.to_string())?
                    {
                        if raw_rec.len() < 4 {
                            return Err("Truncated BAM record".to_string());
                        }
                        let tid =
                            i32::from_le_bytes([raw_rec[0], raw_rec[1], raw_rec[2], raw_rec[3]]);
                        if tid < 0 || tid > target.tid as i32 {
                            past_tid = true;
                            break;
                        }
                        if tid < target.tid as i32 {
                            continue;
                        }
                        process_raw_rec!(raw_rec);
                    }
                    if past_tid {
                        break;
                    }
                }
            }
            BamSource::Sequential {
                ref mut stream,
                ref mut pending_rec,
                ref mut exhausted,
            } => {
                let target_tid = target.tid as i32;

                let mut need_read = true;
                if let Some(ref pend) = pending_rec {
                    let ptid = i32::from_le_bytes([pend[0], pend[1], pend[2], pend[3]]);
                    if ptid < 0 {
                        *exhausted = true;
                        need_read = false;
                    } else if ptid > target_tid {
                        need_read = false;
                    } else if ptid == target_tid {
                        let owned = pending_rec.take().unwrap();
                        process_raw_rec!(&owned);
                    } else {
                        *pending_rec = None;
                    }
                }

                if need_read && !*exhausted {
                    if let Some(ref mut s) = stream {
                        loop {
                            let Some(raw_rec) = s
                                .next_record_slice(u64::MAX, &mut scratch_rec)
                                .map_err(|e| e.to_string())?
                            else {
                                *exhausted = true;
                                break;
                            };
                            if raw_rec.len() < 4 {
                                return Err("Truncated BAM record".to_string());
                            }
                            let tid = i32::from_le_bytes([
                                raw_rec[0], raw_rec[1], raw_rec[2], raw_rec[3],
                            ]);
                            if tid < 0 {
                                *exhausted = true;
                                break;
                            }
                            if tid < target_tid {
                                continue;
                            }
                            if tid > target_tid {
                                *pending_rec = Some(raw_rec.to_vec());
                                break;
                            }
                            process_raw_rec!(raw_rec);
                        }
                    }
                }
            }
        }

        if !found {
            emit_empty_contig(
                target,
                config,
                &quant_lookup,
                target_intervals,
                &mut fbase,
                &mut fquantize,
                &mut fregion,
                &mut fthresholds,
                pool.as_ref(),
            )
            .map_err(|e| e.to_string())?;
            continue;
        }

        // For fragment_mode, replay sorted fragment events through the exact same ContigTiler.
        if config.fragment_mode {
            frag_events.sort_unstable_by_key(|&(pos, _)| pos);
            let rs = target_intervals.map(|ivs| {
                RegionSweep::new(
                    &target.name,
                    target.length,
                    is_window_mode,
                    config.use_median,
                    config.precision,
                    &config.thresholds,
                    ivs,
                )
            });
            let mut ftiler = ContigTiler::new(
                &target.name,
                target.length,
                plan.tile_len,
                &mut diff_buf,
                &mut chrom_global_dist,
                &mut chrom_region_dist,
                !config.no_per_base,
                !config.quantize.is_empty(),
                rs,
            );
            for &(pos, delta) in &frag_events {
                if pos >= ftiler.tile_end as i32 {
                    ftiler
                        .advance_before(
                            pos as u32,
                            config,
                            &quant_lookup,
                            &mut fbase,
                            &mut fquantize,
                            &mut fregion,
                            &mut fthresholds,
                            pool.as_ref(),
                        )
                        .map_err(|e| e.to_string())?;
                }
                ftiler.add_event(pos, delta);
            }
            tiler = Some(ftiler);
        }

        let (chrom_stat, chrom_region_stat) = tiler
            .unwrap()
            .finish(
                config,
                &quant_lookup,
                &mut fbase,
                &mut fquantize,
                &mut fregion,
                &mut fthresholds,
                pool.as_ref(),
            )
            .map_err(|e| e.to_string())?;

        global_stat.merge(chrom_stat);
        write_summary_row(&target.name, chrom_stat, config.precision, &mut fh_summary)
            .map_err(|e| e.to_string())?;
        if config.by.is_some() {
            write_summary_row(
                &format!("{}_region", target.name),
                chrom_region_stat,
                config.precision,
                &mut fh_summary,
            )
            .map_err(|e| e.to_string())?;
            global_region_stat.merge(chrom_region_stat);
        }

        chrom_global_dist
            .write(&target.name, config.precision, &mut fh_global_dist)
            .map_err(|e| e.to_string())?;
        chrom_global_dist.sum_into(&mut global_dist);

        if let Some(ref mut fh_rd) = fh_region_dist {
            chrom_region_dist
                .write(&target.name, config.precision, fh_rd)
                .map_err(|e| e.to_string())?;
            chrom_region_dist.sum_into(&mut region_dist);
        }
    }

    write_summary_row("total", global_stat, config.precision, &mut fh_summary)
        .map_err(|e| e.to_string())?;
    if config.by.is_some() {
        write_summary_row(
            "total_region",
            global_region_stat,
            config.precision,
            &mut fh_summary,
        )
        .map_err(|e| e.to_string())?;
    }
    fh_summary
        .flush()
        .map_err(|e| format!("Failed flushing summary.txt: {e}"))?;

    global_dist
        .write("total", config.precision, &mut fh_global_dist)
        .map_err(|e| e.to_string())?;
    fh_global_dist
        .flush()
        .map_err(|e| format!("Failed flushing global.dist.txt: {e}"))?;

    if let Some(mut fh_rd) = fh_region_dist {
        region_dist
            .write("total", config.precision, &mut fh_rd)
            .map_err(|e| e.to_string())?;
        fh_rd
            .flush()
            .map_err(|e| format!("Failed flushing region.dist.txt: {e}"))?;
    }

    if let Some(ref remaining_bed) = bed_regions {
        if config.chrom.is_none() {
            for (chrom, ivs) in remaining_bed {
                eprintln!(
                    "[corgicov] warning chromosome:{chrom} from bed with {} regions not found",
                    ivs.len()
                );
            }
        }
    }

    if let Some(wr) = fregion {
        wr.finish(pool.as_ref()).map_err(|e| e.to_string())?;
    }
    if let Some(wq) = fquantize {
        wq.finish(pool.as_ref()).map_err(|e| e.to_string())?;
    }
    if let Some(wt) = fthresholds {
        wt.finish(pool.as_ref()).map_err(|e| e.to_string())?;
    }
    if let Some(wb) = fbase {
        wb.finish(pool.as_ref()).map_err(|e| e.to_string())?;
    }

    Ok(())
}
