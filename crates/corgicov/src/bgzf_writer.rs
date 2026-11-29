//! Parallel `libdeflater` BGZF block writer with optional pure-Rust CSI v1 (tabix BED) indexing.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};

use libdeflater::{CompressionLvl, Compressor, Crc};
use rayon::prelude::*;

use crate::bam_io::{BamIoError, BGZF_BLOCK_TARGET, BGZF_EOF_MARKER, MAX_BGZF_UNCOMPRESSED};

const CSI_MIN_SHIFT: u32 = 14;
const TBX_UCSC_PRESET: i32 = 0x10000;

/// Compute CSI depth matching `mosdepth.nim::get_min_levels`, clamped to at least 5.
pub fn csi_depth_for_max_len(max_len: u64) -> u32 {
    let mut levels = 0u32;
    let mut s = 1u64 << CSI_MIN_SHIFT;
    while max_len > s {
        levels += 1;
        s <<= 3;
    }
    levels.max(5)
}

#[inline]
fn reg2bin(beg: i64, mut end: i64, min_shift: u32, depth: u32) -> u32 {
    end -= 1;
    if end < beg {
        end = beg;
    }
    let mut l = depth as i32;
    let mut s = min_shift;
    let mut t = (((1u64 << (depth * 3)) - 1) / 7) as i64;
    while l > 0 {
        if (beg >> s) == (end >> s) {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << (l * 3);
    }
    0
}

#[inline]
fn bin_first_leaf(bin: u32, depth: u32) -> usize {
    let b = bin as u64;
    for l in (0..=depth).rev() {
        let t = ((1u64 << (3 * l)) - 1) / 7;
        if b >= t {
            return ((b - t) << (3 * (depth - l))) as usize;
        }
    }
    0
}

struct CsiRef {
    name: String,
    bins: BTreeMap<u32, (u64, Vec<(u64, u64)>)>,
    linear: Vec<u64>,
    min_voff: u64,
    max_voff: u64,
    n_records: u64,
    finalized: bool,
}

impl CsiRef {
    fn new(name: String) -> Self {
        Self {
            name,
            bins: BTreeMap::new(),
            linear: Vec::new(),
            min_voff: u64::MAX,
            max_voff: 0,
            n_records: 0,
            finalized: false,
        }
    }

    fn push_interval(&mut self, beg: u32, end: u32, vbeg: u64, vend: u64, depth: u32) {
        let bin = reg2bin(beg as i64, end as i64, CSI_MIN_SHIFT, depth);
        let entry = self.bins.entry(bin).or_insert_with(|| (0u64, Vec::new()));
        if let Some(last) = entry.1.last_mut() {
            if last.1 == vbeg || (last.1 >> 16) == (vbeg >> 16) {
                last.1 = vend;
            } else {
                entry.1.push((vbeg, vend));
            }
        } else {
            entry.1.push((vbeg, vend));
        }

        if vbeg < self.min_voff {
            self.min_voff = vbeg;
        }
        if vend > self.max_voff {
            self.max_voff = vend;
        }
        self.n_records += 1;

        let l_beg = (beg as usize) >> CSI_MIN_SHIFT;
        let l_end = if end > beg {
            ((end - 1) as usize) >> CSI_MIN_SHIFT
        } else {
            l_beg
        };
        if l_end >= self.linear.len() {
            self.linear.resize(l_end + 1, u64::MAX);
        }
        for slot in &mut self.linear[l_beg..=l_end] {
            if vbeg < *slot {
                *slot = vbeg;
            }
        }
    }

    fn finalize_loffsets(&mut self, depth: u32) {
        if self.finalized {
            return;
        }
        self.finalized = true;
        // Suffix minimum guarantees linear[i] <= vbeg of every record with end > (i << min_shift).
        // Uses u64::MAX as unset sentinel so valid vbeg == 0 (first byte of file) is preserved.
        let mut suffix_min = u64::MAX;
        for slot in self.linear.iter_mut().rev() {
            if *slot < suffix_min {
                suffix_min = *slot;
            } else {
                *slot = suffix_min;
            }
        }
        for (&bin_id, (loff, _)) in &mut self.bins {
            let leaf = bin_first_leaf(bin_id, depth);
            let v = self.linear.get(leaf).copied().unwrap_or(u64::MAX);
            *loff = if v == u64::MAX { 0 } else { v };
        }
        // Release linear index memory immediately once contig finishes.
        self.linear.clear();
        self.linear.shrink_to_fit();
    }
}

struct CsiBuilder {
    path: String,
    depth: u32,
    refs: Vec<CsiRef>,
}

impl CsiBuilder {
    fn new(path: String, depth: u32) -> Self {
        Self {
            path,
            depth,
            refs: Vec::new(),
        }
    }

    fn add(&mut self, chrom: &str, beg: u32, end: u32, vbeg: u64, vend: u64) {
        let need_new = match self.refs.last() {
            Some(last) => last.name != chrom,
            None => true,
        };
        if need_new {
            if let Some(prev) = self.refs.last_mut() {
                prev.finalize_loffsets(self.depth);
            }
            self.refs.push(CsiRef::new(chrom.to_string()));
        }
        let cur = self.refs.last_mut().unwrap();
        cur.push_interval(beg, end, vbeg, vend, self.depth);
    }

    fn write_file(mut self) -> Result<(), BamIoError> {
        for r in &mut self.refs {
            r.finalize_loffsets(self.depth);
        }

        let mut nm_bytes = Vec::new();
        for r in &self.refs {
            nm_bytes.extend_from_slice(r.name.as_bytes());
            nm_bytes.push(0);
        }
        let l_aux = 28usize + nm_bytes.len();
        let pseudo_bin = (((1u64 << (3 * (self.depth + 1))) - 1) / 7) as u32 + 1;

        let mut raw = Vec::with_capacity(64 + l_aux + self.refs.len() * 64);
        raw.extend_from_slice(b"CSI\x01");
        raw.extend_from_slice(&(CSI_MIN_SHIFT as i32).to_le_bytes());
        raw.extend_from_slice(&(self.depth as i32).to_le_bytes());
        raw.extend_from_slice(&(l_aux as i32).to_le_bytes());
        // Tabix aux header (BED / UCSC preset)
        raw.extend_from_slice(&TBX_UCSC_PRESET.to_le_bytes()); // format
        raw.extend_from_slice(&1i32.to_le_bytes()); // col_seq (1-based)
        raw.extend_from_slice(&2i32.to_le_bytes()); // col_beg (1-based)
        raw.extend_from_slice(&3i32.to_le_bytes()); // col_end (1-based)
        raw.extend_from_slice(&(b'#' as i32).to_le_bytes()); // meta char
        raw.extend_from_slice(&0i32.to_le_bytes()); // skip lines
        raw.extend_from_slice(&(nm_bytes.len() as i32).to_le_bytes()); // l_nm
        raw.extend_from_slice(&nm_bytes);

        raw.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
        for r in &self.refs {
            let n_bins = r.bins.len() + if r.n_records > 0 { 1 } else { 0 };
            raw.extend_from_slice(&(n_bins as i32).to_le_bytes());
            for (&bin_id, (loff, chunks)) in &r.bins {
                raw.extend_from_slice(&bin_id.to_le_bytes());
                raw.extend_from_slice(&loff.to_le_bytes());
                raw.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
                for &(cbeg, cend) in chunks {
                    raw.extend_from_slice(&cbeg.to_le_bytes());
                    raw.extend_from_slice(&cend.to_le_bytes());
                }
            }
            if r.n_records > 0 {
                raw.extend_from_slice(&pseudo_bin.to_le_bytes());
                raw.extend_from_slice(&0u64.to_le_bytes());
                raw.extend_from_slice(&2i32.to_le_bytes());
                raw.extend_from_slice(&r.min_voff.to_le_bytes());
                raw.extend_from_slice(&r.max_voff.to_le_bytes());
                raw.extend_from_slice(&r.n_records.to_le_bytes());
                raw.extend_from_slice(&0u64.to_le_bytes());
            }
        }
        raw.extend_from_slice(&0u64.to_le_bytes()); // n_no_coor

        // Compress CSI payload as BGZF + EOF marker
        let mut comp = Compressor::new(CompressionLvl::new(4).unwrap());
        let mut scratch = Vec::new();
        let mut bgzf_out = Vec::with_capacity(raw.len() / 2 + 64);
        for chunk in raw.chunks(BGZF_BLOCK_TARGET) {
            compress_single_bgzf_block(&mut comp, chunk, &mut scratch, &mut bgzf_out)?;
        }
        bgzf_out.extend_from_slice(&BGZF_EOF_MARKER);

        let mut f = File::create(&self.path).map_err(|e| {
            BamIoError::Io(format!("Failed to create CSI index '{}': {e}", self.path))
        })?;
        f.write_all(&bgzf_out).map_err(|e| {
            BamIoError::Io(format!("Failed to write CSI index '{}': {e}", self.path))
        })?;
        Ok(())
    }
}

struct PendingInterval {
    chrom_idx: usize,
    beg: u32,
    end: u32,
    start_blk: usize,
    start_uoff: u16,
    end_blk: usize,
    end_uoff: u16,
}

/// Compress a single BGZF block (`raw.len() <= BGZF_BLOCK_TARGET`) and append to `out`.
pub fn compress_single_bgzf_block(
    comp: &mut Compressor,
    raw: &[u8],
    deflate_scratch: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> Result<(), BamIoError> {
    if raw.len() > BGZF_BLOCK_TARGET {
        return Err(BamIoError::Format(format!(
            "BGZF input block too large: {} > {}",
            raw.len(),
            BGZF_BLOCK_TARGET
        )));
    }
    if raw.is_empty() {
        out.extend_from_slice(&BGZF_EOF_MARKER);
        return Ok(());
    }

    let max_bound = comp.deflate_compress_bound(raw.len()).max(64);
    if deflate_scratch.len() < max_bound {
        deflate_scratch.resize(max_bound, 0);
    }
    let cdata_len = comp
        .deflate_compress(raw, deflate_scratch.as_mut_slice())
        .map_err(|e| BamIoError::Io(format!("BGZF deflate error: {e:?}")))?;

    let bsize = 18usize + cdata_len + 8usize;
    if bsize > MAX_BGZF_UNCOMPRESSED {
        return Err(BamIoError::Format(format!(
            "BGZF compressed block exceeds 65536 bytes: {bsize}"
        )));
    }

    let mut crc = Crc::new();
    crc.update(raw);
    let crc32 = crc.sum();
    let isize_val = raw.len() as u32;
    let bsize_m1 = (bsize - 1) as u16;

    let hdr: [u8; 18] = [
        0x1f,
        0x8b,
        0x08,
        0x04,
        0x00,
        0x00,
        0x00,
        0x00,
        0x00,
        0xff,
        0x06,
        0x00,
        b'B',
        b'C',
        0x02,
        0x00,
        (bsize_m1 & 0xFF) as u8,
        (bsize_m1 >> 8) as u8,
    ];
    out.reserve(bsize);
    out.extend_from_slice(&hdr);
    out.extend_from_slice(&deflate_scratch[..cdata_len]);
    out.extend_from_slice(&crc32.to_le_bytes());
    out.extend_from_slice(&isize_val.to_le_bytes());
    Ok(())
}

/// Parallel `libdeflater` BGZF writer for BED outputs with exact virtual offset CSI tracking.
pub struct BgzfBedWriter {
    writer: BufWriter<File>,
    file_offset: u64,
    level: i32,
    batch_blocks: usize,
    cur_block: Vec<u8>,
    ready_blocks: Vec<Vec<u8>>,
    comp_blocks: Vec<Vec<u8>>,
    block_coffs: Vec<u64>,
    single_comp: Compressor,
    single_scratch: Vec<u8>,
    csi: Option<CsiBuilder>,
    pending_chroms: Vec<String>,
    pending_intervals: Vec<PendingInterval>,
}

impl BgzfBedWriter {
    pub fn create(
        path: &str,
        compression_level: i32,
        batch_blocks: usize,
        write_csi: bool,
        csi_depth: u32,
    ) -> Result<Self, BamIoError> {
        let f = File::create(path)
            .map_err(|e| BamIoError::Io(format!("Failed to create '{path}': {e}")))?;
        let lvl = CompressionLvl::new(compression_level).unwrap_or_else(|_| CompressionLvl::default());
        let csi = if write_csi {
            Some(CsiBuilder::new(format!("{path}.csi"), csi_depth))
        } else {
            None
        };
        Ok(Self {
            writer: BufWriter::with_capacity(256 * 1024, f),
            file_offset: 0,
            level: compression_level,
            batch_blocks: batch_blocks.max(1),
            cur_block: Vec::with_capacity(BGZF_BLOCK_TARGET),
            ready_blocks: Vec::with_capacity(batch_blocks.max(1)),
            comp_blocks: Vec::with_capacity(batch_blocks.max(1)),
            block_coffs: Vec::with_capacity(batch_blocks.max(1)),
            single_comp: Compressor::new(lvl),
            single_scratch: Vec::new(),
            csi,
            pending_chroms: Vec::new(),
            pending_intervals: Vec::new(),
        })
    }

    /// Write raw header bytes (not indexed as a genomic interval).
    pub fn write_raw_header(
        &mut self,
        bytes: &[u8],
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        for chunk in bytes.chunks(BGZF_BLOCK_TARGET) {
            if self.cur_block.len() + chunk.len() > BGZF_BLOCK_TARGET {
                self.push_current_block(pool)?;
            }
            self.cur_block.extend_from_slice(chunk);
        }
        Ok(())
    }

    /// Write one BED line (must include trailing `\n`) and register its genomic interval for CSI.
    #[inline]
    pub fn write_interval_line(
        &mut self,
        line: &[u8],
        chrom: &str,
        beg: u32,
        end: u32,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(), BamIoError> {
        if !self.cur_block.is_empty() && self.cur_block.len() + line.len() > BGZF_BLOCK_TARGET {
            self.push_current_block(pool)?;
        }

        let start_blk = self.ready_blocks.len();
        let start_uoff = self.cur_block.len() as u16;

        if line.len() <= BGZF_BLOCK_TARGET {
            self.cur_block.extend_from_slice(line);
        } else {
            // Very rare path: single BED line exceeding 65,280 bytes.
            for chunk in line.chunks(BGZF_BLOCK_TARGET) {
                if self.cur_block.len() + chunk.len() > BGZF_BLOCK_TARGET {
                    let full = std::mem::replace(
                        &mut self.cur_block,
                        Vec::with_capacity(BGZF_BLOCK_TARGET),
                    );
                    self.ready_blocks.push(full);
                }
                self.cur_block.extend_from_slice(chunk);
            }
        }

        let end_blk = self.ready_blocks.len();
        let end_uoff = self.cur_block.len() as u16;

        if self.csi.is_some() {
            let chrom_idx = match self.pending_chroms.last() {
                Some(last) if last == chrom => self.pending_chroms.len() - 1,
                _ => {
                    self.pending_chroms.push(chrom.to_string());
                    self.pending_chroms.len() - 1
                }
            };
            self.pending_intervals.push(PendingInterval {
                chrom_idx,
                beg,
                end,
                start_blk,
                start_uoff,
                end_blk,
                end_uoff,
            });
        }

        if self.ready_blocks.len() >= self.batch_blocks && self.cur_block.is_empty() {
            self.flush_ready_blocks(pool)?;
        }
        Ok(())
    }

    fn push_current_block(&mut self, pool: Option<&rayon::ThreadPool>) -> Result<(), BamIoError> {
        if self.cur_block.is_empty() {
            return Ok(());
        }
        let full = std::mem::replace(&mut self.cur_block, Vec::with_capacity(BGZF_BLOCK_TARGET));
        self.ready_blocks.push(full);
        if self.ready_blocks.len() >= self.batch_blocks {
            self.flush_ready_blocks(pool)?;
        }
        Ok(())
    }

    fn flush_ready_blocks(&mut self, pool: Option<&rayon::ThreadPool>) -> Result<(), BamIoError> {
        if self.ready_blocks.is_empty() {
            return Ok(());
        }
        let n = self.ready_blocks.len();
        while self.comp_blocks.len() < n {
            self.comp_blocks.push(Vec::new());
        }
        self.comp_blocks.truncate(n);

        if n == 1 || pool.is_none() {
            for i in 0..n {
                self.comp_blocks[i].clear();
                compress_single_bgzf_block(
                    &mut self.single_comp,
                    &self.ready_blocks[i],
                    &mut self.single_scratch,
                    &mut self.comp_blocks[i],
                )?;
            }
        } else {
            let pool = pool.unwrap();
            let level = self.level;
            let ready = &self.ready_blocks;
            let comp_blocks = &mut self.comp_blocks;
            let res: Result<(), BamIoError> = pool.install(|| {
                comp_blocks
                    .par_iter_mut()
                    .enumerate()
                    .try_for_each_init(
                        || {
                            let lvl = CompressionLvl::new(level)
                                .unwrap_or_else(|_| CompressionLvl::default());
                            (Compressor::new(lvl), Vec::new())
                        },
                        |(comp, scratch), (i, out)| {
                            out.clear();
                            compress_single_bgzf_block(comp, &ready[i], scratch, out)
                        },
                    )
            });
            res?;
        }

        self.block_coffs.clear();
        self.block_coffs.reserve(n);
        for cb in &self.comp_blocks {
            self.block_coffs.push(self.file_offset);
            self.writer
                .write_all(cb)
                .map_err(|e| BamIoError::Io(format!("BGZF write error: {e}")))?;
            self.file_offset += cb.len() as u64;
        }

        if let Some(ref mut csi) = self.csi {
            for iv in self.pending_intervals.drain(..) {
                let sb_coff = self.block_coffs[iv.start_blk];
                let eb_coff = self.block_coffs[iv.end_blk];
                let vbeg = (sb_coff << 16) | (iv.start_uoff as u64);
                let vend = (eb_coff << 16) | (iv.end_uoff as u64);
                csi.add(&self.pending_chroms[iv.chrom_idx], iv.beg, iv.end, vbeg, vend);
            }
            self.pending_chroms.clear();
        }

        self.ready_blocks.clear();
        Ok(())
    }

    pub fn finish(mut self, pool: Option<&rayon::ThreadPool>) -> Result<(), BamIoError> {
        if !self.cur_block.is_empty() {
            let full = std::mem::take(&mut self.cur_block);
            self.ready_blocks.push(full);
        }
        self.flush_ready_blocks(pool)?;
        self.writer
            .write_all(&BGZF_EOF_MARKER)
            .map_err(|e| BamIoError::Io(format!("BGZF EOF write error: {e}")))?;
        self.writer
            .flush()
            .map_err(|e| BamIoError::Io(format!("BGZF flush error: {e}")))?;
        if let Some(csi) = self.csi {
            csi.write_file()?;
        }
        Ok(())
    }
}
