//! Kairyu Core Memory-budget contract (`Advisory` mode) and working-set planner for CorgiCov.

use std::sync::atomic::{AtomicUsize, Ordering};

/// Enforcement level for memory budgets, aligned with Kairyu Core Architecture section 2.1.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BudgetMode {
    /// Planner sizes tile arrays, BGZF read batches, and BGZF write batches to stay near target.
    Advisory,
    /// Participating arenas acquire reservations from a shared pool before growing.
    Accounted,
    /// Execution runs inside an external OS or container memory ceiling.
    Enforced,
}

#[derive(Debug)]
pub struct MemoryReservation {
    bytes: usize,
}

impl MemoryReservation {
    pub fn bytes(&self) -> usize {
        self.bytes
    }
}

pub trait MemoryController: Send + Sync {
    fn mode(&self) -> BudgetMode;
    fn limit_bytes(&self) -> usize;
    fn current_reserved_bytes(&self) -> usize;
    fn try_reserve(&self, bytes: usize) -> Option<MemoryReservation>;
}

/// Advisory memory controller tracking tile and I/O buffer reservations.
#[derive(Debug)]
pub struct AdvisoryMemoryController {
    limit: usize,
    reserved: AtomicUsize,
}

impl AdvisoryMemoryController {
    pub fn new(limit_bytes: usize) -> Self {
        Self {
            limit: limit_bytes,
            reserved: AtomicUsize::new(0),
        }
    }

    pub fn release(&self, res: MemoryReservation) {
        self.reserved.fetch_sub(res.bytes, Ordering::Relaxed);
    }
}

impl MemoryController for AdvisoryMemoryController {
    fn mode(&self) -> BudgetMode {
        BudgetMode::Advisory
    }

    fn limit_bytes(&self) -> usize {
        self.limit
    }

    fn current_reserved_bytes(&self) -> usize {
        self.reserved.load(Ordering::Relaxed)
    }

    fn try_reserve(&self, bytes: usize) -> Option<MemoryReservation> {
        let prev = self.reserved.fetch_add(bytes, Ordering::Relaxed);
        if prev.saturating_add(bytes) <= self.limit {
            Some(MemoryReservation { bytes })
        } else {
            self.reserved.fetch_sub(bytes, Ordering::Relaxed);
            None
        }
    }
}

/// Default tile length in bases (`2 Mi` bases = `8 MiB` of `i32` diff array).
pub const DEFAULT_TILE_LEN: u32 = 2_097_152;
/// Minimum tile length in bases (`64 Ki` bases = `256 KiB` of `i32` diff array).
pub const MIN_TILE_LEN: u32 = 65_536;
/// Maximum tile length in bases (`4 Mi` bases = `16 MiB` of `i32` diff array).
pub const MAX_TILE_LEN: u32 = 4_194_304;

/// Sized execution parameters derived from thread count and optional `--memory-budget`.
#[derive(Debug, Clone, Copy)]
pub struct ExecutionPlan {
    pub budget_mode: BudgetMode,
    pub budget_bytes: Option<usize>,
    pub tile_len: u32,
    pub read_batch_blocks: usize,
    pub write_batch_blocks: usize,
    pub effective_threads: usize,
}

impl ExecutionPlan {
    pub fn build(requested_threads: usize, budget_bytes: Option<usize>) -> Self {
        let effective_threads = if requested_threads == 0 {
            1
        } else {
            requested_threads
        };

        let mut tile_len = DEFAULT_TILE_LEN;
        let mut read_batch_blocks = if effective_threads > 1 {
            (effective_threads * 16).clamp(16, 128)
        } else {
            4
        };
        let mut write_batch_blocks = if effective_threads > 1 {
            (effective_threads * 8).clamp(8, 64)
        } else {
            2
        };

        if let Some(budget) = budget_bytes {
            // Reserve ~40% of budget for the tiled coverage array (4 bytes per base),
            // leaving headroom for BGZF block batches, spill events, and runtime overhead.
            let tile_budget_bytes = (budget / 5).saturating_mul(2);
            let target_bases = (tile_budget_bytes / 4)
                .clamp(MIN_TILE_LEN as usize, MAX_TILE_LEN as usize) as u32;
            // Round down to a clean power-of-two multiple of 64 Ki bases.
            let mut pow2 = MIN_TILE_LEN;
            while pow2.saturating_mul(2) <= target_bases {
                pow2 *= 2;
            }
            tile_len = pow2;

            // Each BGZF block uses ~100 KiB across compressed + inflated buffers.
            let io_budget_bytes = budget / 3;
            let max_io_blocks = (io_budget_bytes / (100 * 1024)).max(2);
            let half_blocks = (max_io_blocks / 2).max(1);
            read_batch_blocks = read_batch_blocks.min(half_blocks).max(1);
            write_batch_blocks = write_batch_blocks.min(half_blocks).max(1);
        }

        Self {
            budget_mode: BudgetMode::Advisory,
            budget_bytes,
            tile_len,
            read_batch_blocks,
            write_batch_blocks,
            effective_threads,
        }
    }
}

/// Parse human-readable memory sizes (e.g. `512M`, `2G`, `64MiB`, `1048576`) into bytes.
pub fn parse_memory_budget(raw: &str) -> Result<usize, String> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(format!("Invalid --memory-budget value: '{raw}'"));
    }

    let split_idx = s
        .find(|c: char| !c.is_ascii_digit() && c != '.')
        .unwrap_or(s.len());
    let num_part = &s[..split_idx];
    let unit_part = s[split_idx..].trim().to_ascii_lowercase();

    let value: f64 = num_part.parse().map_err(|_| {
        format!(
            "Invalid --memory-budget value '{raw}'. Expected a positive number with optional suffix (B, K/KiB, M/MiB, G/GiB, T/TiB), e.g. 2G or 512M."
        )
    })?;

    if !value.is_finite() || value <= 0.0 {
        return Err(format!("--memory-budget must be positive (got '{raw}')"));
    }

    let mult: f64 = match unit_part.as_str() {
        "" | "b" => 1.0,
        "k" | "kb" | "kib" => 1024.0,
        "m" | "mb" | "mib" => 1024.0 * 1024.0,
        "g" | "gb" | "gib" => 1024.0 * 1024.0 * 1024.0,
        "t" | "tb" | "tib" => 1024.0 * 1024.0 * 1024.0 * 1024.0,
        _ => {
            return Err(format!(
                "Invalid --memory-budget unit '{unit_part}' in '{raw}'. Expected B, K/KiB, M/MiB, G/GiB, or T/TiB."
            ));
        }
    };

    let bytes_f64 = (value * mult).floor();
    if !bytes_f64.is_finite() || bytes_f64 < 1.0 || bytes_f64 > (usize::MAX as f64) {
        return Err(format!("--memory-budget out of range (got '{raw}')"));
    }

    Ok(bytes_f64 as usize)
}
