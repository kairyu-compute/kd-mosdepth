//! BED file parsing (plain text, BGZF, or gzip via `libdeflater`) and fixed-window generation.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read};

use libdeflater::Decompressor;

use crate::bam_io::inflate_bgzf_all;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedInterval {
    pub start: u32,
    pub stop: u32,
    pub name: String,
}

/// Decompress a gzip file (BGZF multi-block or single-member gzip) using `libdeflater`.
fn read_bed_bytes(path: &str) -> Result<Vec<u8>, String> {
    let mut f = File::open(path).map_err(|e| format!("Failed to open BED '{path}': {e}"))?;
    let mut raw = Vec::new();
    f.read_to_end(&mut raw)
        .map_err(|e| format!("Failed to read BED '{path}': {e}"))?;

    if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        // Try BGZF multi-block inflate first if FEXTRA (0x04) is set.
        if raw.len() >= 18 && (raw[3] & 0x04) != 0 {
            if let Ok(inflated) = inflate_bgzf_all(&raw) {
                return Ok(inflated);
            }
        }
        // Standard single-member gzip inflate via libdeflater (grow buffer if ISIZE wrapped).
        let isize_hint = if raw.len() >= 4 {
            u32::from_le_bytes([
                raw[raw.len() - 4],
                raw[raw.len() - 3],
                raw[raw.len() - 2],
                raw[raw.len() - 1],
            ]) as usize
        } else {
            65536
        };
        let mut cap = isize_hint.max(raw.len().saturating_mul(4)).max(65536);
        let mut decomp = Decompressor::new();
        loop {
            let mut out = vec![0u8; cap];
            match decomp.gzip_decompress(&raw, &mut out) {
                Ok(actual) => {
                    out.truncate(actual);
                    return Ok(out);
                }
                Err(libdeflater::DecompressionError::InsufficientSpace) => {
                    cap = cap.saturating_mul(2);
                    if cap > 2 * 1024 * 1024 * 1024 {
                        return Err(format!("Gzipped BED '{path}' exceeds 2 GiB uncompressed limit"));
                    }
                }
                Err(e) => {
                    return Err(format!("Failed to decompress gzipped BED '{path}': {e:?}"));
                }
            }
        }
    }

    Ok(raw)
}

/// Parse a BED file into per-chromosome sorted intervals, matching `mosdepth.nim::bed_to_table`.
pub fn load_bed_table(path: &str) -> Result<HashMap<String, Vec<BedInterval>>, String> {
    let bytes = read_bed_bytes(path)?;
    let reader = BufReader::new(Cursor::new(bytes));
    let mut table: HashMap<String, Vec<BedInterval>> = HashMap::new();

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("Failed reading BED '{path}': {e}"))?;
        if line.starts_with("track ") || line.starts_with('#') {
            continue;
        }
        let mut parts = line.splitn(6, '\t');
        let Some(chrom) = parts.next() else {
            continue;
        };
        let Some(s_str) = parts.next() else {
            eprintln!("[corgicov] skipping bad bed line:{}", line.trim());
            continue;
        };
        let Some(e_str) = parts.next() else {
            eprintln!("[corgicov] skipping bad bed line:{}", line.trim());
            continue;
        };
        let s: i64 = s_str
            .trim()
            .parse()
            .map_err(|_| format!("invalid integer: {}", s_str.trim()))?;
        let e: i64 = e_str
            .trim()
            .parse()
            .map_err(|_| format!("invalid integer: {}", e_str.trim()))?;
        if s < 0 || e < 0 || s > e {
            return Err(format!("ERROR: start > end in bed line: {line}"));
        }
        let name = parts
            .next()
            .map(|n| n.trim().to_string())
            .unwrap_or_default();
        table.entry(chrom.to_string()).or_default().push(BedInterval {
            start: s as u32,
            stop: e as u32,
            name,
        });
    }

    for ivs in table.values_mut() {
        ivs.sort_by_key(|iv| iv.start);
    }

    Ok(table)
}

/// Generate fixed-size half-open windows `[start, stop)` covering `[0, chrom_len)`.
pub fn generate_windows(window: u32, chrom_len: u32) -> Vec<BedInterval> {
    if window == 0 || chrom_len == 0 {
        return Vec::new();
    }
    let n = chrom_len.div_ceil(window) as usize;
    let mut out = Vec::with_capacity(n);
    let mut start = 0u32;
    while start < chrom_len {
        let stop = start.saturating_add(window).min(chrom_len);
        out.push(BedInterval {
            start,
            stop,
            name: String::new(),
        });
        if stop == chrom_len {
            break;
        }
        start = stop;
    }
    out
}
