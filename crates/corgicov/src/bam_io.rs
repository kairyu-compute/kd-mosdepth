//! Pure-Rust BGZF + BAI/CSI indexed BAM I/O and minimal zero-copy record decoding.
//!
//! Consumer #3 validating Kairyu Core `kairyu-bam-io` patterns (`libdeflater`, `rayon`, `memchr`)
//! with zero `libhts` linkage. Decodes only `refID`, `pos`, `flag`, `mapq`, `mtid`, `mpos`,
//! `tlen`, and CIGAR operations; skips sequence, base qualities, and auxiliary tags unless
//! explicitly requested (`--read-groups`, `--exclude-tag`, or SAMv1 long-CIGAR `CG:B,I`).

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::PathBuf;

use libdeflater::Decompressor;
use rayon::prelude::*;

pub const BAM_FPAIRED: u16 = 0x0001;
pub const BAM_FPROPER_PAIR: u16 = 0x0002;
pub const BAM_FUNMAP: u16 = 0x0004;
pub const BAM_FREAD2: u16 = 0x0080;
pub const BAM_FSECONDARY: u16 = 0x0100;
pub const BAM_FQCFAIL: u16 = 0x0200;
pub const BAM_FDUP: u16 = 0x0400;
pub const BAM_FSUPPLEMENTARY: u16 = 0x0800;

pub const MAX_BGZF_UNCOMPRESSED: usize = 65_536;
pub const BGZF_BLOCK_TARGET: usize = 65_280;
pub const BAM_READER_BUF_BYTES: usize = 4 * 1024 * 1024;
const CHUNK_COALESCE_GAP_BYTES: u64 = 262_144;

/// Standard 28-byte empty BGZF EOF marker.
pub const BGZF_EOF_MARKER: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

#[derive(Debug, Clone)]
pub enum BamIoError {
    Io(String),
    Format(String),
    NotIndexed(String),
}

impl fmt::Display for BamIoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BamIoError::Io(s) => write!(f, "{s}"),
            BamIoError::Format(s) => write!(f, "{s}"),
            BamIoError::NotIndexed(s) => write!(f, "{s}"),
        }
    }
}

impl std::error::Error for BamIoError {}

/// Build an optional scoped Rayon thread pool (`threads <= 1` stays single-threaded).
pub fn build_rayon_pool(threads: usize) -> Result<Option<rayon::ThreadPool>, BamIoError> {
    if threads <= 1 {
        return Ok(None);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| BamIoError::Io(format!("Failed to create thread pool ({threads}): {e}")))?;
    Ok(Some(pool))
}

#[derive(Debug, Clone)]
pub struct BamTarget {
    pub tid: usize,
    pub name: String,
    pub length: u32,
}

#[derive(Debug, Clone)]
pub struct BamHeader {
    pub refs: Vec<BamTarget>,
    pub first_record_vpos: Option<u64>,
}

impl BamHeader {
    pub fn tid_of(&self, chrom: &str) -> Option<usize> {
        self.refs.iter().position(|t| t.name == chrom)
    }

    pub fn max_target_len(&self) -> u64 {
        self.refs.iter().map(|t| t.length as u64).max().unwrap_or(0)
    }
}

#[derive(Debug, Clone)]
struct IndexRef {
    bins: HashMap<u32, (u64, Vec<(u64, u64)>)>,
}

/// Native BAI/CSI index reader for O(contig) seeking on `--chrom` or skipped contigs.
#[derive(Debug, Clone)]
pub struct BamIndex {
    depth: u32,
    refs: Vec<IndexRef>,
}

impl BamIndex {
    #[inline]
    fn pseudo_bin_id(depth: u32) -> u32 {
        (((1u64 << (3 * (depth + 1))) - 1) / 7) as u32 + 1
    }

    /// Return coalesced `(start_coff, start_uoff, end_vpos)` chunks covering an entire contig.
    pub fn contig_chunks(&self, tid: usize) -> Vec<(u64, u16, u64)> {
        let Some(ref_idx) = self.refs.get(tid) else {
            return Vec::new();
        };
        let pseudo = Self::pseudo_bin_id(self.depth);
        let mut raw = Vec::new();
        for (&bin_id, (_, chunks)) in &ref_idx.bins {
            if bin_id != pseudo {
                raw.extend_from_slice(chunks);
            }
        }
        coalesce_chunks(raw)
    }
}

fn read_u32_le(data: &[u8], p: &mut usize) -> Result<u32, BamIoError> {
    if *p + 4 > data.len() {
        return Err(BamIoError::Format("Truncated index file (u32)".to_string()));
    }
    let v = u32::from_le_bytes([data[*p], data[*p + 1], data[*p + 2], data[*p + 3]]);
    *p += 4;
    Ok(v)
}

fn read_u64_le(data: &[u8], p: &mut usize) -> Result<u64, BamIoError> {
    if *p + 8 > data.len() {
        return Err(BamIoError::Format("Truncated index file (u64)".to_string()));
    }
    let v = u64::from_le_bytes([
        data[*p],
        data[*p + 1],
        data[*p + 2],
        data[*p + 3],
        data[*p + 4],
        data[*p + 5],
        data[*p + 6],
        data[*p + 7],
    ]);
    *p += 8;
    Ok(v)
}

pub fn parse_bai_bytes(data: &[u8]) -> Result<BamIndex, BamIoError> {
    if data.len() < 8 || &data[0..4] != b"BAI\x01" {
        return Err(BamIoError::Format(
            "Invalid BAI magic (expected BAI\\x01)".to_string(),
        ));
    }
    let mut p = 4usize;
    let n_ref = read_u32_le(data, &mut p)? as usize;
    let mut refs = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let n_bin = read_u32_le(data, &mut p)? as usize;
        let mut bins = HashMap::with_capacity(n_bin);
        for _ in 0..n_bin {
            let bin_id = read_u32_le(data, &mut p)?;
            let n_chunk = read_u32_le(data, &mut p)? as usize;
            let mut chunks = Vec::with_capacity(n_chunk);
            for _ in 0..n_chunk {
                let beg = read_u64_le(data, &mut p)?;
                let end = read_u64_le(data, &mut p)?;
                chunks.push((beg, end));
            }
            bins.insert(bin_id, (0u64, chunks));
        }
        let n_intv = read_u32_le(data, &mut p)? as usize;
        let skip = n_intv.saturating_mul(8);
        if p + skip > data.len() {
            return Err(BamIoError::Format("Truncated BAI linear index".to_string()));
        }
        p += skip;
        refs.push(IndexRef { bins });
    }
    Ok(BamIndex { depth: 5, refs })
}

pub fn parse_csi_bytes(raw_file_bytes: &[u8]) -> Result<BamIndex, BamIoError> {
    let data = if raw_file_bytes.len() >= 4 && &raw_file_bytes[0..4] == b"CSI\x01" {
        raw_file_bytes.to_vec()
    } else {
        inflate_bgzf_all(raw_file_bytes)?
    };

    if data.len() < 20 || &data[0..4] != b"CSI\x01" {
        return Err(BamIoError::Format(
            "Invalid CSI magic (expected CSI\\x01)".to_string(),
        ));
    }
    let mut p = 4usize;
    let _min_shift = read_u32_le(&data, &mut p)?;
    let depth = read_u32_le(&data, &mut p)?;
    let l_aux = read_u32_le(&data, &mut p)? as usize;
    if p + l_aux > data.len() {
        return Err(BamIoError::Format("Truncated CSI aux header".to_string()));
    }
    p += l_aux;
    let n_ref = read_u32_le(&data, &mut p)? as usize;
    let mut refs = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let n_bin = read_u32_le(&data, &mut p)? as usize;
        let mut bins = HashMap::with_capacity(n_bin);
        for _ in 0..n_bin {
            let bin_id = read_u32_le(&data, &mut p)?;
            let loffset = read_u64_le(&data, &mut p)?;
            let n_chunk = read_u32_le(&data, &mut p)? as usize;
            let mut chunks = Vec::with_capacity(n_chunk);
            for _ in 0..n_chunk {
                let beg = read_u64_le(&data, &mut p)?;
                let end = read_u64_le(&data, &mut p)?;
                chunks.push((beg, end));
            }
            bins.insert(bin_id, (loffset, chunks));
        }
        refs.push(IndexRef { bins });
    }
    Ok(BamIndex { depth, refs })
}

/// Inflate an entire BGZF or gzip byte buffer using `libdeflater`.
pub fn inflate_bgzf_all(raw_file_bytes: &[u8]) -> Result<Vec<u8>, BamIoError> {
    let mut cursor = std::io::Cursor::new(raw_file_bytes);
    let mut stream = BgzfStream::new(&mut cursor, 0, 0, None, 1, None)?;
    let mut inflated = Vec::new();
    while stream.advance_to_data(true)? {
        let src = &stream.blocks[stream.blk_idx].data[stream.uoff..];
        inflated.extend_from_slice(src);
        stream.uoff += src.len();
    }
    Ok(inflated)
}

pub fn load_bam_index(bam_path: &str) -> Result<BamIndex, BamIoError> {
    let mut candidates: Vec<(PathBuf, bool)> = Vec::with_capacity(4);
    candidates.push((PathBuf::from(format!("{bam_path}.bai")), true));
    if let Some(stem) = bam_path.strip_suffix(".bam") {
        candidates.push((PathBuf::from(format!("{stem}.bai")), true));
    }
    candidates.push((PathBuf::from(format!("{bam_path}.csi")), false));
    if let Some(stem) = bam_path.strip_suffix(".bam") {
        candidates.push((PathBuf::from(format!("{stem}.csi")), false));
    }

    for (path, is_bai) in candidates {
        if path.exists() {
            let bytes = std::fs::read(&path)
                .map_err(|e| BamIoError::Io(format!("Failed to read index {:?}: {e}", path)))?;
            return if is_bai {
                parse_bai_bytes(&bytes)
            } else {
                parse_csi_bytes(&bytes)
            };
        }
    }

    Err(BamIoError::NotIndexed(format!(
        "No .bai or .csi index found for BAM '{bam_path}'"
    )))
}

fn coalesce_chunks(mut chunks: Vec<(u64, u64)>) -> Vec<(u64, u16, u64)> {
    if chunks.is_empty() {
        return Vec::new();
    }
    chunks.sort_unstable_by_key(|&(s, _)| s);
    let mut out: Vec<(u64, u16, u64)> = Vec::with_capacity(chunks.len());
    for (s_vpos, e_vpos) in chunks {
        if e_vpos <= s_vpos {
            continue;
        }
        let s_coff = s_vpos >> 16;
        let s_uoff = (s_vpos & 0xFFFF) as u16;
        if let Some(last) = out.last_mut() {
            let last_end_coff = last.2 >> 16;
            if s_vpos <= last.2 || s_coff <= last_end_coff.saturating_add(CHUNK_COALESCE_GAP_BYTES)
            {
                if e_vpos > last.2 {
                    last.2 = e_vpos;
                }
                continue;
            }
        }
        out.push((s_coff, s_uoff, e_vpos));
    }
    out
}

struct RawBgzfBlock {
    coff: u64,
    comp_start: usize,
    comp_end: usize,
    isize_hint: usize,
}

fn read_exact_or_eof<R: Read>(file: &mut R, buf: &mut [u8]) -> Result<usize, BamIoError> {
    let mut total = 0usize;
    while total < buf.len() {
        match file.read(&mut buf[total..]) {
            Ok(0) => return Ok(total),
            Ok(k) => total += k,
            Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(BamIoError::Io(format!("I/O read error: {e}"))),
        }
    }
    Ok(total)
}

fn read_raw_bgzf_block<R: Read>(
    file: &mut R,
    file_pos: &mut u64,
    comp_buf: &mut Vec<u8>,
) -> Result<Option<RawBgzfBlock>, BamIoError> {
    let coff = *file_pos;
    let mut hdr = [0u8; 18];
    let n = read_exact_or_eof(file, &mut hdr)?;
    if n == 0 {
        return Ok(None);
    }
    if n < 18 {
        return Err(BamIoError::Format(format!(
            "Truncated BGZF block header at offset {coff}"
        )));
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08 || (hdr[3] & 0x04) == 0 {
        return Err(BamIoError::Format(format!(
            "Invalid BGZF magic at offset {coff}: {:02x} {:02x} {:02x} {:02x}",
            hdr[0], hdr[1], hdr[2], hdr[3]
        )));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let comp_start = comp_buf.len();
    comp_buf.extend_from_slice(&hdr);

    let bsize: usize;
    let already_read: usize;
    if xlen == 6 && hdr[12] == b'B' && hdr[13] == b'C' && hdr[14] == 2 && hdr[15] == 0 {
        bsize = (u16::from_le_bytes([hdr[16], hdr[17]]) as usize) + 1;
        already_read = 18;
    } else {
        let extra_end = 12 + xlen;
        if extra_end > 18 {
            let need = extra_end - 18;
            let cur = comp_buf.len();
            comp_buf.resize(cur + need, 0);
            file.read_exact(&mut comp_buf[cur..cur + need])
                .map_err(|e| BamIoError::Io(format!("Failed to read BGZF extra header: {e}")))?;
            already_read = extra_end;
        } else {
            already_read = 18;
        }
        let mut found_bsize = None;
        let mut p = 12usize;
        let extra_slice = &comp_buf[comp_start..comp_start + extra_end];
        while p + 4 <= extra_end {
            let si1 = extra_slice[p];
            let si2 = extra_slice[p + 1];
            let slen = u16::from_le_bytes([extra_slice[p + 2], extra_slice[p + 3]]) as usize;
            if si1 == b'B' && si2 == b'C' && slen == 2 && p + 6 <= extra_end {
                found_bsize = Some(
                    (u16::from_le_bytes([extra_slice[p + 4], extra_slice[p + 5]]) as usize) + 1,
                );
                break;
            }
            p += 4 + slen;
        }
        bsize = found_bsize.ok_or_else(|| {
            BamIoError::Format(format!("Missing BGZF BC subfield at offset {coff}"))
        })?;
    }

    if bsize < already_read || bsize < 26 {
        return Err(BamIoError::Format(format!(
            "Invalid BGZF BSIZE {bsize} at offset {coff}"
        )));
    }
    let rem = bsize - already_read;
    let cur = comp_buf.len();
    comp_buf.resize(cur + rem, 0);
    file.read_exact(&mut comp_buf[cur..cur + rem]).map_err(|e| {
        BamIoError::Io(format!(
            "Failed to read BGZF block payload at offset {coff}: {e}"
        ))
    })?;

    let comp_end = comp_start + bsize;
    let isize_hint = u32::from_le_bytes([
        comp_buf[comp_end - 4],
        comp_buf[comp_end - 3],
        comp_buf[comp_end - 2],
        comp_buf[comp_end - 1],
    ]) as usize;

    *file_pos += bsize as u64;
    Ok(Some(RawBgzfBlock {
        coff,
        comp_start,
        comp_end,
        isize_hint,
    }))
}

fn decompress_one_block(
    decomp: &mut Decompressor,
    comp: &[u8],
    isize_hint: usize,
    out: &mut Vec<u8>,
) -> Result<(), BamIoError> {
    if isize_hint == 0 {
        let mut dummy = [0u8; 8];
        let actual = decomp
            .gzip_decompress(comp, &mut dummy)
            .map_err(|e| BamIoError::Format(format!("BGZF inflate error: {e:?}")))?;
        out.clear();
        if actual > 0 {
            out.extend_from_slice(&dummy[..actual]);
        }
        return Ok(());
    }
    let cap = isize_hint.max(MAX_BGZF_UNCOMPRESSED);
    out.resize(cap, 0);
    let actual = decomp
        .gzip_decompress(comp, out.as_mut_slice())
        .map_err(|e| BamIoError::Format(format!("BGZF inflate error: {e:?}")))?;
    out.truncate(actual);
    Ok(())
}

struct DecompBlock {
    coff: u64,
    data: Vec<u8>,
}

/// Parallel `libdeflater` + `rayon` BGZF stream over any seekable byte reader.
pub struct BgzfStream<'a, R: Read + Seek> {
    file: R,
    file_pos: u64,
    end_coff: u64,
    end_uoff: u16,
    bounded: bool,
    batch_size: usize,
    pool: Option<&'a rayon::ThreadPool>,
    single_decomp: Decompressor,
    comp_buf: Vec<u8>,
    raw_meta: Vec<RawBgzfBlock>,
    blocks: Vec<DecompBlock>,
    blk_idx: usize,
    uoff: usize,
    eof: bool,
}

impl<'a, R: Read + Seek> BgzfStream<'a, R> {
    pub fn new(
        mut file: R,
        start_coff: u64,
        start_uoff: u16,
        end_vpos: Option<u64>,
        batch_blocks: usize,
        pool: Option<&'a rayon::ThreadPool>,
    ) -> Result<Self, BamIoError> {
        file.seek(SeekFrom::Start(start_coff))
            .map_err(|e| BamIoError::Io(format!("BAM seek to {start_coff} failed: {e}")))?;
        let (bounded, end_coff, end_uoff) = match end_vpos {
            Some(ev) => (true, ev >> 16, (ev & 0xFFFF) as u16),
            None => (false, u64::MAX, 0),
        };
        let batch_size = if pool.is_some() {
            batch_blocks.max(1)
        } else {
            1
        };
        let mut s = Self {
            file,
            file_pos: start_coff,
            end_coff,
            end_uoff,
            bounded,
            batch_size,
            pool,
            single_decomp: Decompressor::new(),
            comp_buf: Vec::with_capacity(batch_size * 32 * 1024),
            raw_meta: Vec::with_capacity(batch_size),
            blocks: Vec::with_capacity(batch_size),
            blk_idx: 0,
            uoff: 0,
            eof: false,
        };
        if start_uoff > 0 {
            s.fetch_batch(true)?;
            if s.blocks.is_empty() || (start_uoff as usize) > s.blocks[0].data.len() {
                return Err(BamIoError::Format(format!(
                    "Invalid BAM virtual offset ({start_coff}, {start_uoff})"
                )));
            }
            s.uoff = start_uoff as usize;
        }
        Ok(s)
    }

    pub fn new_at_vpos(
        file: R,
        start_vpos: u64,
        end_vpos: Option<u64>,
        batch_blocks: usize,
        pool: Option<&'a rayon::ThreadPool>,
    ) -> Result<Self, BamIoError> {
        let start_coff = start_vpos >> 16;
        let start_uoff = (start_vpos & 0xFFFF) as u16;
        Self::new(file, start_coff, start_uoff, end_vpos, batch_blocks, pool)
    }

    fn fetch_batch(&mut self, allow_past_end: bool) -> Result<(), BamIoError> {
        self.comp_buf.clear();
        self.raw_meta.clear();
        self.blk_idx = 0;
        self.uoff = 0;

        let target_n = if allow_past_end && self.bounded && self.file_pos > self.end_coff {
            1usize
        } else {
            self.batch_size
        };

        while self.raw_meta.len() < target_n {
            if !allow_past_end && self.bounded {
                if self.file_pos > self.end_coff
                    || (self.file_pos == self.end_coff && self.end_uoff == 0)
                {
                    break;
                }
            }
            match read_raw_bgzf_block(&mut self.file, &mut self.file_pos, &mut self.comp_buf)? {
                Some(meta) => {
                    let is_empty_eof = meta.isize_hint == 0;
                    self.raw_meta.push(meta);
                    if is_empty_eof {
                        if self.raw_meta.len() == 1 {
                            continue;
                        }
                        break;
                    }
                }
                None => {
                    self.eof = true;
                    break;
                }
            }
        }

        let n_blocks = self.raw_meta.len();
        if n_blocks == 0 {
            self.blocks.clear();
            return Ok(());
        }

        while self.blocks.len() < n_blocks {
            self.blocks.push(DecompBlock {
                coff: 0,
                data: Vec::with_capacity(MAX_BGZF_UNCOMPRESSED),
            });
        }
        self.blocks.truncate(n_blocks);

        if n_blocks == 1 || self.pool.is_none() {
            for (i, meta) in self.raw_meta.iter().enumerate() {
                let comp = &self.comp_buf[meta.comp_start..meta.comp_end];
                self.blocks[i].coff = meta.coff;
                decompress_one_block(
                    &mut self.single_decomp,
                    comp,
                    meta.isize_hint,
                    &mut self.blocks[i].data,
                )?;
            }
        } else {
            let pool = self.pool.unwrap();
            let comp_buf = &self.comp_buf;
            let raw_meta = &self.raw_meta;
            let blocks = &mut self.blocks;
            let res: Result<(), BamIoError> = pool.install(|| {
                blocks
                    .par_iter_mut()
                    .enumerate()
                    .try_for_each_init(Decompressor::new, |decomp, (i, blk)| {
                        let meta = &raw_meta[i];
                        blk.coff = meta.coff;
                        decompress_one_block(
                            decomp,
                            &comp_buf[meta.comp_start..meta.comp_end],
                            meta.isize_hint,
                            &mut blk.data,
                        )
                    })
            });
            res?;
        }
        Ok(())
    }

    #[inline]
    fn advance_to_data(&mut self, allow_past_end: bool) -> Result<bool, BamIoError> {
        loop {
            while self.blk_idx < self.blocks.len()
                && self.uoff >= self.blocks[self.blk_idx].data.len()
            {
                self.blk_idx += 1;
                self.uoff = 0;
            }
            if self.blk_idx < self.blocks.len() {
                return Ok(true);
            }
            if self.eof {
                return Ok(false);
            }
            self.fetch_batch(allow_past_end)?;
            if self.blocks.is_empty() {
                return Ok(false);
            }
        }
    }

    #[inline]
    pub fn current_vpos(&mut self) -> Result<Option<u64>, BamIoError> {
        if !self.advance_to_data(false)? {
            return Ok(None);
        }
        let blk = &self.blocks[self.blk_idx];
        Ok(Some((blk.coff << 16) | (self.uoff as u64)))
    }

    #[inline]
    pub fn read_exact_bytes(
        &mut self,
        dst: &mut [u8],
        allow_past_end: bool,
    ) -> Result<bool, BamIoError> {
        let mut filled = 0usize;
        while filled < dst.len() {
            if !self.advance_to_data(allow_past_end)? {
                if filled == 0 {
                    return Ok(false);
                }
                return Err(BamIoError::Format(
                    "Unexpected EOF inside BAM record".to_string(),
                ));
            }
            let src = &self.blocks[self.blk_idx].data[self.uoff..];
            let take = src.len().min(dst.len() - filled);
            dst[filled..filled + take].copy_from_slice(&src[..take]);
            self.uoff += take;
            filled += take;
        }
        Ok(true)
    }

    /// Borrow the next raw BAM record body directly from the inflated block buffer when contiguous
    /// (zero-copy fast path), falling back to `scratch` only when a record spans two BGZF blocks.
    #[inline]
    pub fn next_record_slice<'s>(
        &'s mut self,
        end_vpos: u64,
        scratch: &'s mut Vec<u8>,
    ) -> Result<Option<&'s [u8]>, BamIoError> {
        let Some(vpos) = self.current_vpos()? else {
            return Ok(None);
        };
        if vpos >= end_vpos {
            return Ok(None);
        }

        let can_borrow = {
            let blk_data = &self.blocks[self.blk_idx].data;
            let rem = blk_data.len() - self.uoff;
            if rem >= 4 {
                let bsz = u32::from_le_bytes([
                    blk_data[self.uoff],
                    blk_data[self.uoff + 1],
                    blk_data[self.uoff + 2],
                    blk_data[self.uoff + 3],
                ]) as usize;
                if rem >= 4 + bsz {
                    Some(bsz)
                } else {
                    None
                }
            } else {
                None
            }
        };

        if let Some(bsz) = can_borrow {
            let start = self.uoff + 4;
            let end = start + bsz;
            self.uoff = end;
            return Ok(Some(&self.blocks[self.blk_idx].data[start..end]));
        }

        let mut sz_bytes = [0u8; 4];
        if !self.read_exact_bytes(&mut sz_bytes, true)? {
            return Ok(None);
        }
        let bsz = u32::from_le_bytes(sz_bytes) as usize;
        scratch.resize(bsz, 0);
        if !self.read_exact_bytes(scratch.as_mut_slice(), true)? {
            return Err(BamIoError::Format(
                "Truncated BAM record body".to_string(),
            ));
        }
        Ok(Some(scratch.as_slice()))
    }
}

/// Read and parse a BAM header starting at file offset 0.
pub fn read_bam_header<R: Read + Seek>(file: &mut R) -> Result<BamHeader, BamIoError> {
    let mut stream = BgzfStream::new(file, 0, 0, None, 1, None)?;
    let mut magic = [0u8; 4];
    if !stream.read_exact_bytes(&mut magic, true)? || &magic != b"BAM\x01" {
        return Err(BamIoError::Format(
            "Input file is not a valid BAM file (missing BAM\\x01 magic)".to_string(),
        ));
    }
    let mut u32_buf = [0u8; 4];
    if !stream.read_exact_bytes(&mut u32_buf, true)? {
        return Err(BamIoError::Format(
            "Truncated BAM header l_text".to_string(),
        ));
    }
    let l_text = u32::from_le_bytes(u32_buf) as usize;
    if l_text > 0 {
        let mut skip_buf = vec![0u8; l_text.min(65536)];
        let mut rem = l_text;
        while rem > 0 {
            let take = rem.min(skip_buf.len());
            if !stream.read_exact_bytes(&mut skip_buf[..take], true)? {
                return Err(BamIoError::Format("Truncated BAM header text".to_string()));
            }
            rem -= take;
        }
    }

    if !stream.read_exact_bytes(&mut u32_buf, true)? {
        return Err(BamIoError::Format("Truncated BAM header n_ref".to_string()));
    }
    let n_ref = u32::from_le_bytes(u32_buf) as usize;
    let mut refs = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::new();
    for tid in 0..n_ref {
        if !stream.read_exact_bytes(&mut u32_buf, true)? {
            return Err(BamIoError::Format(
                "Truncated BAM reference l_name".to_string(),
            ));
        }
        let l_name = u32::from_le_bytes(u32_buf) as usize;
        name_buf.resize(l_name, 0);
        if !stream.read_exact_bytes(&mut name_buf, true)? {
            return Err(BamIoError::Format(
                "Truncated BAM reference name".to_string(),
            ));
        }
        let clean = match memchr::memchr(0, &name_buf) {
            Some(pos) => &name_buf[..pos],
            None => &name_buf[..],
        };
        let name = String::from_utf8_lossy(clean).into_owned();
        if !stream.read_exact_bytes(&mut u32_buf, true)? {
            return Err(BamIoError::Format(
                "Truncated BAM reference l_ref".to_string(),
            ));
        }
        let length = u32::from_le_bytes(u32_buf);
        refs.push(BamTarget { tid, name, length });
    }

    let first_record_vpos = stream.current_vpos()?;
    Ok(BamHeader {
        refs,
        first_record_vpos,
    })
}

pub fn read_bam_header_from_path(path: &str) -> Result<BamHeader, BamIoError> {
    let f = File::open(path)
        .map_err(|e| BamIoError::Io(format!("Failed to open BAM '{path}': {e}")))?;
    let mut reader = BufReader::with_capacity(64 * 1024, f);
    read_bam_header(&mut reader)
}

/// Minimal zero-copy view over a raw BAM record body for coverage scanning.
/// Skips decoding sequence, base qualities, and auxiliary tags unless explicitly accessed.
#[derive(Clone, Copy, Debug)]
pub struct BamRecordView<'a> {
    pub raw: &'a [u8],
    pub tid: i32,
    pub pos: i32,
    pub mapq: u8,
    pub flag: u16,
    pub l_seq: usize,
    pub mtid: i32,
    pub mpos: i32,
    pub tlen: i32,
    qname_end: usize,
    cigar_start: usize,
    cigar_end: usize,
    qual_end: usize,
}

impl<'a> BamRecordView<'a> {
    #[inline]
    pub fn parse(raw: &'a [u8]) -> Result<Self, BamIoError> {
        if raw.len() < 32 {
            return Err(BamIoError::Format(format!(
                "Truncated BAM record: {} bytes (< 32)",
                raw.len()
            )));
        }
        let tid = i32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]);
        let pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
        let l_read_name = raw[8] as usize;
        let mapq = raw[9];
        let n_cigar_raw = u16::from_le_bytes([raw[12], raw[13]]) as usize;
        let flag = u16::from_le_bytes([raw[14], raw[15]]);
        let l_seq_i32 = i32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]);
        if l_seq_i32 < 0 {
            return Err(BamIoError::Format(format!("Negative BAM l_seq: {l_seq_i32}")));
        }
        let l_seq = l_seq_i32 as usize;
        let mtid = i32::from_le_bytes([raw[20], raw[21], raw[22], raw[23]]);
        let mpos = i32::from_le_bytes([raw[24], raw[25], raw[26], raw[27]]);
        let tlen = i32::from_le_bytes([raw[28], raw[29], raw[30], raw[31]]);

        let qname_end = 32usize.saturating_add(l_read_name);
        let cigar_start = qname_end;
        let cigar_end = cigar_start.saturating_add(n_cigar_raw.saturating_mul(4));
        let seq_bytes_len = l_seq.div_ceil(2);
        let qual_end = cigar_end
            .saturating_add(seq_bytes_len)
            .saturating_add(l_seq);
        if qual_end > raw.len() {
            return Err(BamIoError::Format(format!(
                "BAM record body shorter than fixed fields ({} < {qual_end})",
                raw.len()
            )));
        }

        Ok(Self {
            raw,
            tid,
            pos,
            mapq,
            flag,
            l_seq,
            mtid,
            mpos,
            tlen,
            qname_end,
            cigar_start,
            cigar_end,
            qual_end,
        })
    }

    #[inline]
    pub fn qname_bytes(&self) -> &'a [u8] {
        let raw_q = &self.raw[32..self.qname_end];
        match memchr::memchr(0, raw_q) {
            Some(z) => &raw_q[..z],
            None => raw_q,
        }
    }

    #[inline]
    pub fn n_cigar_raw(&self) -> usize {
        (self.cigar_end - self.cigar_start) / 4
    }

    #[inline]
    pub fn cigar_raw_bytes(&self) -> &'a [u8] {
        &self.raw[self.cigar_start..self.cigar_end]
    }

    #[inline]
    pub fn aux_bytes(&self) -> &'a [u8] {
        &self.raw[self.qual_end..]
    }

    /// Detect SAMv1 long-CIGAR placeholder (`<l_seq>S<rlen>N`) indicating real CIGAR is in `CG:B,I`.
    #[inline]
    pub fn needs_cg_cigar(&self) -> bool {
        if self.n_cigar_raw() != 2 || self.l_seq == 0 {
            return false;
        }
        let cb = self.cigar_raw_bytes();
        let c0 = u32::from_le_bytes([cb[0], cb[1], cb[2], cb[3]]);
        let c1 = u32::from_le_bytes([cb[4], cb[5], cb[6], cb[7]]);
        (c0 & 0x0F) == 4 && (c0 >> 4) == (self.l_seq as u32) && (c1 & 0x0F) == 3
    }

    /// Reference span consumed by raw CIGAR (`M=0, D=2, N=3, ==7, X=8`), matching `bam_endpos`.
    /// Note: For SAMv1 long-CIGAR placeholders (`<l_seq>S<rlen>N`), the `N` op already stores exact `rlen`.
    #[inline]
    pub fn reference_end(&self) -> i32 {
        if (self.flag & BAM_FUNMAP) != 0 {
            return self.pos.saturating_add(1);
        }
        let mut rlen = 0i32;
        for chunk in self.cigar_raw_bytes().chunks_exact(4) {
            let w = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            let op = w & 0x0F;
            if op == 0 || op == 2 || op == 3 || op == 7 || op == 8 {
                rlen = rlen.saturating_add((w >> 4) as i32);
            }
        }
        self.pos.saturating_add(rlen.max(1))
    }

    /// Return the active CIGAR byte slice (`CG:B,I` payload if long CIGAR, else raw CIGAR bytes).
    #[inline]
    pub fn effective_cigar_bytes(&self) -> &'a [u8] {
        if self.needs_cg_cigar() {
            for span in AuxTagIter::new(self.aux_bytes()) {
                if span.tag == *b"CG"
                    && span.val_type == b'B'
                    && span.val_bytes.len() >= 5
                    && span.val_bytes[0] == b'I'
                {
                    return &span.val_bytes[5..];
                }
            }
        }
        self.cigar_raw_bytes()
    }

    /// Look up a `Z` (string) auxiliary tag by its 2-byte name without allocating.
    #[inline]
    pub fn string_aux_tag(&self, target_tag: [u8; 2]) -> Option<&'a [u8]> {
        for span in AuxTagIter::new(self.aux_bytes()) {
            if span.tag == target_tag && span.val_type == b'Z' {
                let vb = span.val_bytes;
                return Some(if vb.ends_with(&[0]) {
                    &vb[..vb.len() - 1]
                } else {
                    vb
                });
            }
        }
        None
    }
}

#[derive(Clone, Copy, Debug)]
pub struct AuxTagSpan<'a> {
    pub tag: [u8; 2],
    pub val_type: u8,
    pub val_bytes: &'a [u8],
}

pub struct AuxTagIter<'a> {
    aux: &'a [u8],
    pos: usize,
}

impl<'a> AuxTagIter<'a> {
    #[inline]
    pub fn new(aux: &'a [u8]) -> Self {
        Self { aux, pos: 0 }
    }
}

impl<'a> Iterator for AuxTagIter<'a> {
    type Item = AuxTagSpan<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        let n = self.aux.len();
        let start = self.pos;
        if start + 3 > n {
            self.pos = n;
            return None;
        }
        let tag = [self.aux[start], self.aux[start + 1]];
        let val_type = self.aux[start + 2];
        let val_start = start + 3;
        let end = match val_type {
            b'A' | b'c' | b'C' => {
                if val_start + 1 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 1
            }
            b's' | b'S' => {
                if val_start + 2 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 2
            }
            b'i' | b'I' | b'f' => {
                if val_start + 4 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 4
            }
            b'd' => {
                if val_start + 8 > n {
                    self.pos = n;
                    return None;
                }
                val_start + 8
            }
            b'Z' | b'H' => match memchr::memchr(0, &self.aux[val_start..]) {
                Some(off) => val_start + off + 1,
                None => n,
            },
            b'B' => {
                if val_start + 5 > n {
                    self.pos = n;
                    return None;
                }
                let subtype = self.aux[val_start];
                let count = u32::from_le_bytes([
                    self.aux[val_start + 1],
                    self.aux[val_start + 2],
                    self.aux[val_start + 3],
                    self.aux[val_start + 4],
                ]) as usize;
                let elem_sz = match subtype {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => {
                        self.pos = n;
                        return None;
                    }
                };
                let total_end = val_start + 5 + count.saturating_mul(elem_sz);
                if total_end > n {
                    self.pos = n;
                    return None;
                }
                total_end
            }
            _ => {
                self.pos = n;
                return None;
            }
        };
        self.pos = end;
        Some(AuxTagSpan {
            tag,
            val_type,
            val_bytes: &self.aux[val_start..end],
        })
    }
}
