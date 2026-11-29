//! mosdepth v0.3.15 compatible command-line parser with CorgiCov extensions.

use std::collections::HashSet;

use crate::budget::parse_memory_budget;

pub const CORGICOV_VERSION: &str = "0.1.0rc1";
pub const UPSTREAM_COMPAT_VERSION: &str = "mosdepth 0.3.15";

#[derive(Debug, Clone)]
pub enum ByMode {
    Window(u32),
    Bed(String),
}

#[derive(Debug, Clone)]
pub struct ExcludeTag {
    pub tag: [u8; 2],
    pub value: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct Config {
    pub prefix: String,
    pub bam_path: String,
    pub threads: usize,
    pub chrom: Option<String>,
    pub by: Option<ByMode>,
    pub no_per_base: bool,
    pub fasta: Option<String>,
    pub exclude_flag: u16,
    pub include_flag: u16,
    pub fast_mode: bool,
    pub fragment_mode: bool,
    pub quantize: Vec<i64>,
    pub mapq: i32,
    pub min_frag_len: i64,
    pub max_frag_len: i64,
    pub thresholds: Vec<i32>,
    pub use_median: bool,
    pub read_groups: HashSet<Vec<u8>>,
    pub exclude_tags: Vec<ExcludeTag>,
    pub precision: usize,
    pub no_csi: bool,
    pub memory_budget: Option<usize>,
}

#[derive(Debug)]
pub enum CliAction {
    Run(Config),
    PrintHelp(String),
    PrintVersion(String),
}

#[derive(Debug)]
pub struct CliError {
    pub code: i32,
    pub message: String,
}

impl CliError {
    fn usage(msg: impl Into<String>) -> Self {
        Self {
            code: 1,
            message: msg.into(),
        }
    }

    fn invalid(msg: impl Into<String>) -> Self {
        Self {
            code: 2,
            message: msg.into(),
        }
    }
}

pub fn help_text() -> String {
    format!(
        "corgicov {CORGICOV_VERSION} (mosdepth v0.3.15 compatible, MIT Rust)

Usage: corgicov [options] <prefix> <BAM>

Arguments:

  <prefix>       outputs: `{{prefix}}.mosdepth.global.dist.txt`
                          `{{prefix}}.mosdepth.summary.txt`
                          `{{prefix}}.per-base.bed.gz` (unless -n/--no-per-base is specified)
                          `{{prefix}}.regions.bed.gz` (if --by is specified)
                          `{{prefix}}.quantized.bed.gz` (if --quantize is specified)
                          `{{prefix}}.thresholds.bed.gz` (if --thresholds is specified)

  <BAM>          the coordinate-sorted BAM file for which to calculate depth.

Common Options:

  -t --threads <threads>     number of BAM decompression/compression threads [default: 0]
  -c --chrom <chrom>         chromosome to restrict depth calculation.
  -b --by <bed|window>       optional BED file or (integer) window-sizes.
  -n --no-per-base           dont output per-base depth. skipping this output will speed execution
                             substantially.
  -f --fasta <fasta>         reference FASTA path (CRAM is not supported in zero-libhts build).

Other options:

  -F --flag <FLAG>                  exclude reads with any of the bits in FLAG set [default: 1796]
  -i --include-flag <FLAG>          only include reads with any of the bits in FLAG set [default: 0]
  -x --fast-mode                    dont look at internal cigar operations or correct mate overlaps.
  -a --fragment-mode                count the coverage of the full fragment including the full insert (proper pairs only).
  -q --quantize <segments>          write quantized output (colon-delimited cutoffs, e.g. 0:1:4:).
  -Q --mapq <mapq>                  mapping quality threshold [default: 0]
  -l --min-frag-len <min-frag-len>  minimum insert size [default: -1]
  -u --max-frag-len <max-frag-len>  maximum insert size [default: -1]
  -T --thresholds <thresholds>      comma-separated depth cutoffs for each interval in --by.
  -m --use-median                   output median of each region (in --by) instead of mean.
  -R --read-groups <string>         only calculate depth for these comma-separated read group IDs.
  --exclude-tag <TAG:VALUE>         exclude reads carrying this string tag with this exact value.
  --precision <int>                 decimal places for mean/distribution values (overrides MOSDEPTH_PRECISION) [default: 2]
  --no-csi                          skip writing .csi index files for .bed.gz outputs.
  --memory-budget <SIZE>            Advisory physical memory budget for sizing tiles and I/O batches (e.g. 512M, 2G).
  -v --version                      show version
  -h --help                         show help
"
    )
}

/// Parse `--quantize` segments matching `mosdepth.nim::get_quantize_args`.
pub fn parse_quantize_args(qa: &str) -> Result<Vec<i64>, CliError> {
    let mut a = qa.to_string();
    if !a.contains(':') {
        a = format!(":{a}:");
    }
    if a.starts_with(':') {
        a.insert(0, '0');
    }
    if a.ends_with(':') {
        a.push_str(&i64::MAX.to_string());
    }
    let mut qs = Vec::new();
    for part in a.split(':') {
        let v: i64 = part
            .parse()
            .map_err(|_| CliError::invalid(format!("[corgicov] invalid quantize string: '{a}'")))?;
        qs.push(v);
    }
    qs.sort_unstable();
    Ok(qs)
}

/// Parse `--thresholds` comma-separated cutoffs matching `mosdepth.nim::threshold_args`.
pub fn parse_threshold_args(ts: &str) -> Result<Vec<i32>, CliError> {
    let mut out = Vec::new();
    for part in ts.split(',') {
        let v: i32 = part.parse().map_err(|_| {
            CliError::invalid(format!("[corgicov] invalid threshold integer: '{part}'"))
        })?;
        out.push(v);
    }
    out.sort_unstable();
    Ok(out)
}

/// Parse `--chrom` region string matching `mosdepth.nim::region_line_to_region` (extracts chrom name).
pub fn extract_chrom_name(region: &str) -> String {
    if !region.contains(':') {
        return region.to_string();
    }
    // Same semantics as rsplit({':', '-'}, maxsplit = 2): strip trailing `:start-stop`
    if let Some((left, right)) = region.rsplit_once(':') {
        if right.contains('-') {
            return left.to_string();
        }
    }
    region.to_string()
}

pub fn parse_args<I, S>(iter: I) -> Result<CliAction, CliError>
where
    I: IntoIterator<Item = S>,
    S: Into<String>,
{
    let raw: Vec<String> = iter.into_iter().map(Into::into).collect();

    let mut threads: usize = 0;
    let mut chrom: Option<String> = None;
    let mut by_raw: Option<String> = None;
    let mut no_per_base = false;
    let mut fasta: Option<String> = std::env::var("REF_PATH").ok().filter(|s| !s.is_empty());
    let mut exclude_flag: u16 = 1796;
    let mut include_flag: u16 = 0;
    let mut fast_mode = false;
    let mut fragment_mode = false;
    let mut quantize_raw: Option<String> = None;
    let mut mapq: i32 = 0;
    let mut min_frag_len: i64 = -1;
    let mut max_frag_len_raw: i64 = -1;
    let mut thresholds_raw: Option<String> = None;
    let mut use_median = false;
    let mut read_groups_raw: Option<String> = None;
    let mut exclude_tag_raw: Option<String> = None;
    let mut precision_override: Option<usize> = None;
    let mut no_csi = false;
    let mut memory_budget: Option<usize> = None;
    let mut positionals: Vec<String> = Vec::new();

    let mut idx = 1usize; // skip argv[0]
    let mut end_of_opts = false;

    while idx < raw.len() {
        let arg = &raw[idx];
        if end_of_opts || !arg.starts_with('-') || arg == "-" {
            positionals.push(arg.clone());
            idx += 1;
            continue;
        }
        if arg == "--" {
            end_of_opts = true;
            idx += 1;
            continue;
        }
        if arg.starts_with("--") {
            let (flag, inline_val) = match arg.split_once('=') {
                Some((f, v)) => (f, Some(v.to_string())),
                None => (arg.as_str(), None),
            };
            let take_val = |flag_name: &str,
                            inline: Option<String>,
                            idx: &mut usize|
             -> Result<String, CliError> {
                if let Some(v) = inline {
                    Ok(v)
                } else {
                    *idx += 1;
                    raw.get(*idx).cloned().ok_or_else(|| {
                        CliError::usage(format!(
                            "error parsing arguments: missing value for {flag_name}"
                        ))
                    })
                }
            };

            match flag {
                "--help" => return Ok(CliAction::PrintHelp(help_text())),
                "--version" => {
                    return Ok(CliAction::PrintVersion(format!(
                        "corgicov {CORGICOV_VERSION}"
                    )));
                }
                "--no-per-base" => no_per_base = true,
                "--fast-mode" => fast_mode = true,
                "--fragment-mode" => fragment_mode = true,
                "--use-median" => use_median = true,
                "--no-csi" => no_csi = true,
                "--threads" => {
                    let v = take_val("--threads", inline_val, &mut idx)?;
                    threads = v.parse::<isize>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid --threads '{v}'"))
                    })?.max(0) as usize;
                }
                "--chrom" => {
                    let v = take_val("--chrom", inline_val, &mut idx)?;
                    chrom = Some(extract_chrom_name(&v));
                }
                "--by" => {
                    by_raw = Some(take_val("--by", inline_val, &mut idx)?);
                }
                "--fasta" => {
                    fasta = Some(take_val("--fasta", inline_val, &mut idx)?);
                }
                "--flag" => {
                    let v = take_val("--flag", inline_val, &mut idx)?;
                    exclude_flag = v.parse::<u16>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid --flag '{v}'"))
                    })?;
                }
                "--include-flag" => {
                    let v = take_val("--include-flag", inline_val, &mut idx)?;
                    include_flag = v.parse::<u16>().map_err(|_| {
                        CliError::usage(format!(
                            "error parsing arguments: invalid --include-flag '{v}'"
                        ))
                    })?;
                }
                "--quantize" => {
                    quantize_raw = Some(take_val("--quantize", inline_val, &mut idx)?);
                }
                "--mapq" => {
                    let v = take_val("--mapq", inline_val, &mut idx)?;
                    mapq = v.parse::<i32>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid --mapq '{v}'"))
                    })?;
                }
                "--min-frag-len" => {
                    let v = take_val("--min-frag-len", inline_val, &mut idx)?;
                    min_frag_len = v.parse::<i64>().map_err(|_| {
                        CliError::usage(format!(
                            "error parsing arguments: invalid --min-frag-len '{v}'"
                        ))
                    })?;
                }
                "--max-frag-len" => {
                    let v = take_val("--max-frag-len", inline_val, &mut idx)?;
                    max_frag_len_raw = v.parse::<i64>().map_err(|_| {
                        CliError::usage(format!(
                            "error parsing arguments: invalid --max-frag-len '{v}'"
                        ))
                    })?;
                }
                "--thresholds" => {
                    thresholds_raw = Some(take_val("--thresholds", inline_val, &mut idx)?);
                }
                "--read-groups" => {
                    read_groups_raw = Some(take_val("--read-groups", inline_val, &mut idx)?);
                }
                "--exclude-tag" => {
                    exclude_tag_raw = Some(take_val("--exclude-tag", inline_val, &mut idx)?);
                }
                "--precision" => {
                    let v = take_val("--precision", inline_val, &mut idx)?;
                    let p = v.parse::<usize>().map_err(|_| {
                        CliError::usage(format!(
                            "error parsing arguments: invalid --precision '{v}'"
                        ))
                    })?;
                    precision_override = Some(p);
                }
                "--memory-budget" => {
                    let v = take_val("--memory-budget", inline_val, &mut idx)?;
                    let bytes = parse_memory_budget(&v).map_err(CliError::invalid)?;
                    memory_budget = Some(bytes);
                }
                other => {
                    return Err(CliError::usage(format!(
                        "error parsing arguments: unknown option '{other}'"
                    )));
                }
            }
            idx += 1;
            continue;
        }

        // Short options (supports clustering like `-nx` and attached values like `-t4` or `-Q20`)
        let chars: Vec<char> = arg[1..].chars().collect();
        let mut ci = 0usize;
        while ci < chars.len() {
            let ch = chars[ci];
            let take_short_val = |opt: char, ci_ref: &mut usize, idx_ref: &mut usize| -> Result<String, CliError> {
                if *ci_ref + 1 < chars.len() {
                    let rest: String = chars[*ci_ref + 1..].iter().collect();
                    *ci_ref = chars.len();
                    Ok(rest)
                } else {
                    *idx_ref += 1;
                    *ci_ref = chars.len();
                    raw.get(*idx_ref).cloned().ok_or_else(|| {
                        CliError::usage(format!(
                            "error parsing arguments: missing value for -{opt}"
                        ))
                    })
                }
            };

            match ch {
                'h' => return Ok(CliAction::PrintHelp(help_text())),
                'v' => {
                    return Ok(CliAction::PrintVersion(format!(
                        "corgicov {CORGICOV_VERSION}"
                    )));
                }
                'n' => {
                    no_per_base = true;
                    ci += 1;
                }
                'x' => {
                    fast_mode = true;
                    ci += 1;
                }
                'a' => {
                    fragment_mode = true;
                    ci += 1;
                }
                'm' => {
                    use_median = true;
                    ci += 1;
                }
                't' => {
                    let v = take_short_val('t', &mut ci, &mut idx)?;
                    threads = v.parse::<isize>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid -t '{v}'"))
                    })?.max(0) as usize;
                }
                'c' => {
                    let v = take_short_val('c', &mut ci, &mut idx)?;
                    chrom = Some(extract_chrom_name(&v));
                }
                'b' => {
                    by_raw = Some(take_short_val('b', &mut ci, &mut idx)?);
                }
                'f' => {
                    fasta = Some(take_short_val('f', &mut ci, &mut idx)?);
                }
                'F' => {
                    let v = take_short_val('F', &mut ci, &mut idx)?;
                    exclude_flag = v.parse::<u16>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid -F '{v}'"))
                    })?;
                }
                'i' => {
                    let v = take_short_val('i', &mut ci, &mut idx)?;
                    include_flag = v.parse::<u16>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid -i '{v}'"))
                    })?;
                }
                'q' => {
                    quantize_raw = Some(take_short_val('q', &mut ci, &mut idx)?);
                }
                'Q' => {
                    let v = take_short_val('Q', &mut ci, &mut idx)?;
                    mapq = v.parse::<i32>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid -Q '{v}'"))
                    })?;
                }
                'l' => {
                    let v = take_short_val('l', &mut ci, &mut idx)?;
                    min_frag_len = v.parse::<i64>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid -l '{v}'"))
                    })?;
                }
                'u' => {
                    let v = take_short_val('u', &mut ci, &mut idx)?;
                    max_frag_len_raw = v.parse::<i64>().map_err(|_| {
                        CliError::usage(format!("error parsing arguments: invalid -u '{v}'"))
                    })?;
                }
                'T' => {
                    thresholds_raw = Some(take_short_val('T', &mut ci, &mut idx)?);
                }
                'R' => {
                    read_groups_raw = Some(take_short_val('R', &mut ci, &mut idx)?);
                }
                other => {
                    return Err(CliError::usage(format!(
                        "error parsing arguments: unknown option '-{other}'"
                    )));
                }
            }
        }
        idx += 1;
    }

    if positionals.len() != 2 {
        return Err(CliError::usage(format!(
            "error parsing arguments: expected <prefix> <BAM>, got {} positional argument(s)\n\n{}",
            positionals.len(),
            help_text()
        )));
    }

    let prefix = positionals[0].clone();
    let bam_path = positionals[1].clone();

    if bam_path.ends_with(".cram") {
        return Err(CliError::usage(
            "[corgicov] ERROR: CRAM input is not supported in this zero-libhts build; convert to BAM first (e.g. samtools view -b).",
        ));
    }

    let max_frag_len = if max_frag_len_raw < 0 {
        i64::MAX
    } else {
        max_frag_len_raw
    };
    if max_frag_len < min_frag_len {
        return Err(CliError::invalid(
            "[corgicov] error --max-frag-len was lower than --min-frag-len.",
        ));
    }

    if fragment_mode && fast_mode {
        return Err(CliError::invalid(
            "[corgicov] error only one of --fast-mode and --fragment-mode can be specified",
        ));
    }

    let thresholds = match thresholds_raw {
        Some(ref ts) => parse_threshold_args(ts)?,
        None => Vec::new(),
    };

    let by = match by_raw {
        Some(ref b) => {
            if !b.is_empty() && b.bytes().all(|c| c.is_ascii_digit()) {
                let win = b.parse::<u32>().map_err(|_| {
                    CliError::invalid(format!("[corgicov] invalid --by window size '{b}'"))
                })?;
                if win == 0 {
                    return Err(CliError::invalid(
                        "[corgicov] --by window size must be > 0",
                    ));
                }
                Some(ByMode::Window(win))
            } else {
                Some(ByMode::Bed(b.clone()))
            }
        }
        None => {
            if !thresholds.is_empty() {
                return Err(CliError::invalid(
                    "[corgicov] error --thresholds can only be used when --by is specified.",
                ));
            }
            None
        }
    };

    let quantize = match quantize_raw {
        Some(ref q) => parse_quantize_args(q)?,
        None => Vec::new(),
    };

    let mut read_groups = HashSet::new();
    if let Some(ref rgs) = read_groups_raw {
        for r in rgs.split(',') {
            read_groups.insert(r.as_bytes().to_vec());
        }
    }

    let mut exclude_tags = Vec::new();
    if let Some(ref ex_raw) = exclude_tag_raw {
        for spec in ex_raw.split(',') {
            let Some(c) = spec.find(':') else {
                return Err(CliError::invalid(format!(
                    "[corgicov] error --exclude-tag expects TAG:VALUE with a two-character TAG, got '{spec}'"
                )));
            };
            if c != 2 {
                return Err(CliError::invalid(format!(
                    "[corgicov] error --exclude-tag expects TAG:VALUE with a two-character TAG, got '{spec}'"
                )));
            }
            let tb = spec.as_bytes();
            exclude_tags.push(ExcludeTag {
                tag: [tb[0], tb[1]],
                value: spec[c + 1..].as_bytes().to_vec(),
            });
        }
    }

    let precision = if let Some(p) = precision_override {
        p
    } else {
        std::env::var("MOSDEPTH_PRECISION")
            .ok()
            .and_then(|v| v.parse::<usize>().ok())
            .unwrap_or(2)
    };

    Ok(CliAction::Run(Config {
        prefix,
        bam_path,
        threads,
        chrom,
        by,
        no_per_base,
        fasta,
        exclude_flag,
        include_flag,
        fast_mode,
        fragment_mode,
        quantize,
        mapq,
        min_frag_len,
        max_frag_len,
        thresholds,
        use_median,
        read_groups,
        exclude_tags,
        precision,
        no_csi,
        memory_budget,
    }))
}
