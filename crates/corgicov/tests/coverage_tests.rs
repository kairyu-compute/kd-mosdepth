use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use corgicov::bam_io::{
    inflate_bgzf_all, parse_csi_bytes, BAM_FDUP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL,
    BAM_FREAD2, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, BGZF_BLOCK_TARGET, BGZF_EOF_MARKER,
};
use corgicov::bgzf_writer::compress_single_bgzf_block;
use corgicov::budget::{
    parse_memory_budget, AdvisoryMemoryController, BudgetMode, ExecutionPlan, MemoryController,
    MIN_TILE_LEN,
};
use corgicov::cli::{parse_args, ByMode, CliAction, Config, ExcludeTag};
use corgicov::coverage::{emit_cigar_blocks, run};
use libdeflater::{CompressionLvl, Compressor};

static TEST_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(label: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "corgicov_test_{}_{}_{}",
        std::process::id(),
        label,
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn enc_cigar(op: u32, len: u32) -> u32 {
    (len << 4) | (op & 0x0F)
}

#[allow(clippy::too_many_arguments)]
fn make_bam_record(
    tid: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    mtid: i32,
    mpos: i32,
    tlen: i32,
    qname: &[u8],
    cigar: &[u32],
    l_seq: usize,
    aux: &[u8],
) -> Vec<u8> {
    let mut body = Vec::new();
    body.extend_from_slice(&tid.to_le_bytes());
    body.extend_from_slice(&pos.to_le_bytes());
    body.push((qname.len() + 1) as u8);
    body.push(mapq);
    body.extend_from_slice(&0u16.to_le_bytes()); // bin
    body.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    body.extend_from_slice(&flag.to_le_bytes());
    body.extend_from_slice(&(l_seq as i32).to_le_bytes());
    body.extend_from_slice(&mtid.to_le_bytes());
    body.extend_from_slice(&mpos.to_le_bytes());
    body.extend_from_slice(&tlen.to_le_bytes());
    body.extend_from_slice(qname);
    body.push(0);
    for &c in cigar {
        body.extend_from_slice(&c.to_le_bytes());
    }
    body.resize(body.len() + l_seq.div_ceil(2), 0x11); // packed seq (A's)
    body.resize(body.len() + l_seq, 30); // qual
    body.extend_from_slice(aux);
    body
}

fn write_synthetic_bam(path: &Path, refs: &[(&str, u32)], records: &[Vec<u8>]) {
    let mut raw = Vec::new();
    let mut hdr_text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (name, len) in refs {
        hdr_text.push_str(&format!("@SQ\tSN:{name}\tLN:{len}\n"));
    }
    raw.extend_from_slice(b"BAM\x01");
    raw.extend_from_slice(&(hdr_text.len() as u32).to_le_bytes());
    raw.extend_from_slice(hdr_text.as_bytes());
    raw.extend_from_slice(&(refs.len() as u32).to_le_bytes());
    for (name, len) in refs {
        raw.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.push(0);
        raw.extend_from_slice(&len.to_le_bytes());
    }
    for rec in records {
        raw.extend_from_slice(&(rec.len() as u32).to_le_bytes());
        raw.extend_from_slice(rec);
    }

    let mut comp = Compressor::new(CompressionLvl::new(4).unwrap());
    let mut scratch = Vec::new();
    let mut bgzf = Vec::new();
    for chunk in raw.chunks(BGZF_BLOCK_TARGET) {
        compress_single_bgzf_block(&mut comp, chunk, &mut scratch, &mut bgzf).unwrap();
    }
    bgzf.extend_from_slice(&BGZF_EOF_MARKER);
    fs::write(path, &bgzf).unwrap();
}

fn read_gz_text(path: &Path) -> String {
    let raw = fs::read(path).unwrap();
    let inflated = inflate_bgzf_all(&raw).unwrap();
    String::from_utf8(inflated).unwrap()
}

fn base_config(prefix: &Path, bam: &Path) -> Config {
    Config {
        prefix: prefix.to_string_lossy().into_owned(),
        bam_path: bam.to_string_lossy().into_owned(),
        threads: 1,
        chrom: None,
        by: None,
        no_per_base: false,
        fasta: None,
        exclude_flag: 1796,
        include_flag: 0,
        fast_mode: false,
        fragment_mode: false,
        quantize: Vec::new(),
        mapq: 0,
        min_frag_len: -1,
        max_frag_len: i64::MAX,
        thresholds: Vec::new(),
        use_median: false,
        read_groups: HashSet::new(),
        exclude_tags: Vec::new(),
        precision: 2,
        no_csi: false,
        memory_budget: None,
    }
}

#[test]
fn test_cigar_block_emission() {
    // 10M 2D 5= 3I 4X 5N 6M 2S starting at 100
    // Expected covered blocks: [100, 110), [112, 121), [126, 132)
    let ops = [
        enc_cigar(0, 10),
        enc_cigar(2, 2),
        enc_cigar(7, 5),
        enc_cigar(1, 3),
        enc_cigar(8, 4),
        enc_cigar(3, 5),
        enc_cigar(0, 6),
        enc_cigar(4, 2),
    ];
    let mut bytes = Vec::new();
    for w in ops {
        bytes.extend_from_slice(&w.to_le_bytes());
    }
    let mut blocks = Vec::new();
    emit_cigar_blocks(&bytes, 100, |s, e| blocks.push((s, e)));
    assert_eq!(blocks, vec![(100, 110), (112, 121), (126, 132)]);
}

#[test]
fn test_memory_budget_parsing_and_plan() {
    assert_eq!(parse_memory_budget("1024").unwrap(), 1024);
    assert_eq!(parse_memory_budget("512K").unwrap(), 512 * 1024);
    assert_eq!(parse_memory_budget("64MiB").unwrap(), 64 * 1024 * 1024);
    assert_eq!(parse_memory_budget("2G").unwrap(), 2 * 1024 * 1024 * 1024);
    assert!(parse_memory_budget("0").is_err());
    assert!(parse_memory_budget("-5M").is_err());
    assert!(parse_memory_budget("10X").is_err());

    let plan_small = ExecutionPlan::build(4, Some(1024 * 1024));
    assert_eq!(plan_small.budget_mode, BudgetMode::Advisory);
    assert_eq!(plan_small.tile_len, MIN_TILE_LEN);
    assert!(plan_small.read_batch_blocks >= 1);

    let ctrl = AdvisoryMemoryController::new(4096);
    assert_eq!(ctrl.mode(), BudgetMode::Advisory);
    assert_eq!(ctrl.limit_bytes(), 4096);
    let r1 = ctrl.try_reserve(2048).unwrap();
    assert_eq!(ctrl.current_reserved_bytes(), 2048);
    assert!(ctrl.try_reserve(3000).is_none());
    ctrl.release(r1);
    assert_eq!(ctrl.current_reserved_bytes(), 0);
}

#[test]
fn test_cli_parsing_and_errors() {
    let act = parse_args([
        "corgicov",
        "-nx",
        "-t4",
        "--by=10000",
        "-T",
        "10,1,5",
        "-q",
        "0:1:4:",
        "--precision",
        "4",
        "--no-csi",
        "--memory-budget",
        "64M",
        "outpref",
        "input.bam",
    ])
    .unwrap();
    match act {
        CliAction::Run(cfg) => {
            assert!(cfg.no_per_base);
            assert!(cfg.fast_mode);
            assert_eq!(cfg.threads, 4);
            assert!(matches!(cfg.by, Some(ByMode::Window(10000))));
            assert_eq!(cfg.thresholds, vec![1, 5, 10]);
            assert_eq!(cfg.quantize, vec![0, 1, 4, i64::MAX]);
            assert_eq!(cfg.precision, 4);
            assert!(cfg.no_csi);
            assert_eq!(cfg.memory_budget, Some(64 * 1024 * 1024));
            assert_eq!(cfg.prefix, "outpref");
            assert_eq!(cfg.bam_path, "input.bam");
        }
        _ => panic!("expected Run"),
    }

    // --thresholds without --by fails with code 2
    let err = parse_args(["corgicov", "-T", "1,5", "out", "in.bam"]).unwrap_err();
    assert_eq!(err.code, 2);

    // --fast-mode and --fragment-mode mutually exclusive
    let err = parse_args(["corgicov", "-x", "-a", "out", "in.bam"]).unwrap_err();
    assert_eq!(err.code, 2);

    // --max-frag-len < --min-frag-len
    let err = parse_args(["corgicov", "-l", "100", "-u", "50", "out", "in.bam"]).unwrap_err();
    assert_eq!(err.code, 2);

    // CRAM rejected cleanly
    let err = parse_args(["corgicov", "out", "in.cram"]).unwrap_err();
    assert_eq!(err.code, 1);
}

#[test]
fn test_overlap_fast_fragment_filters_and_empty_contig() {
    let dir = temp_dir("core_modes");
    let bam_path = dir.join("test.bam");

    // chr1 (len 200):
    //  - overlapping proper pair p1: mate1 [10, 50) (40M) with 2D inside (20M2D18M -> [10,30) + [32,50)),
    //    mate2 [25, 65) (40M). Overlap is [25,30) and [32,50).
    //  - duplicate read at [100, 120) with DT:Z:SQ (excluded by default 1796, kept with -F 772, excluded with --exclude-tag DT:SQ)
    //  - secondary read at [100, 120) (excluded by default)
    //  - qcfail read at [100, 120) (excluded by default)
    //  - unmapped read at [100, 101) (excluded by default)
    //  - low MAPQ read (mapq=5) at [150, 160) with RG:Z:rg2
    // chr2 (len 100): completely empty contig (tid == -2 semantics)
    let r1 = make_bam_record(
        0,
        10,
        60,
        BAM_FPAIRED | BAM_FPROPER_PAIR,
        0,
        25,
        55,
        b"pair1",
        &[enc_cigar(0, 20), enc_cigar(2, 2), enc_cigar(0, 18)],
        38,
        b"RGZrg1\0",
    );
    let r2 = make_bam_record(
        0,
        25,
        60,
        BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD2,
        0,
        10,
        -55,
        b"pair1",
        &[enc_cigar(0, 40)],
        40,
        b"RGZrg1\0",
    );
    let r_dup = make_bam_record(
        0,
        100,
        60,
        BAM_FDUP,
        -1,
        -1,
        0,
        b"dup1",
        &[enc_cigar(0, 20)],
        20,
        b"DTZSQ\0RGZrg1\0",
    );
    let r_sec = make_bam_record(
        0,
        100,
        60,
        BAM_FSECONDARY,
        -1,
        -1,
        0,
        b"sec1",
        &[enc_cigar(0, 20)],
        20,
        b"",
    );
    let r_qc = make_bam_record(
        0,
        100,
        60,
        BAM_FQCFAIL,
        -1,
        -1,
        0,
        b"qc1",
        &[enc_cigar(0, 20)],
        20,
        b"",
    );
    let r_unmap = make_bam_record(
        0,
        100,
        0,
        BAM_FUNMAP,
        -1,
        -1,
        0,
        b"unmap1",
        &[],
        10,
        b"",
    );
    let r_lowq = make_bam_record(
        0,
        150,
        5,
        0,
        -1,
        -1,
        0,
        b"lowq1",
        &[enc_cigar(0, 10)],
        10,
        b"RGZrg2\0",
    );
    let r_supp = make_bam_record(
        0,
        170,
        60,
        BAM_FSUPPLEMENTARY,
        -1,
        -1,
        0,
        b"supp1",
        &[enc_cigar(0, 10)],
        10,
        b"RGZrg1\0",
    );

    write_synthetic_bam(
        &bam_path,
        &[("chr1", 200), ("chr2", 100)],
        &[r1, r2, r_dup, r_sec, r_qc, r_unmap, r_lowq, r_supp],
    );

    // 1. Default mode: pair1 deduplicated ([10, 65) depth 1, including [30, 32) covered by r2),
    //    r_lowq [150, 160) depth 1, r_supp [170, 180) depth 1.
    //    chr2 empty -> 0..100 depth 0 in per-base, omitted from summary & global.dist!
    let p_def = dir.join("def");
    let cfg_def = base_config(&p_def, &bam_path);
    run(&cfg_def).unwrap();

    let per_base = read_gz_text(&dir.join("def.per-base.bed.gz"));
    assert_eq!(
        per_base,
        "chr1\t0\t10\t0\n\
         chr1\t10\t65\t1\n\
         chr1\t65\t150\t0\n\
         chr1\t150\t160\t1\n\
         chr1\t160\t170\t0\n\
         chr1\t170\t180\t1\n\
         chr1\t180\t200\t0\n\
         chr2\t0\t100\t0\n"
    );

    // CSI written and parseable by our native CSI parser
    let csi_bytes = fs::read(dir.join("def.per-base.bed.gz.csi")).unwrap();
    let parsed_csi = parse_csi_bytes(&csi_bytes).unwrap();
    assert!(!parsed_csi.contig_chunks(0).is_empty());

    let summary = fs::read_to_string(dir.join("def.mosdepth.summary.txt")).unwrap();
    assert_eq!(
        summary,
        "chrom\tlength\tbases\tmean\tmin\tmax\n\
         chr1\t200\t75\t0.38\t0\t1\n\
         total\t200\t75\t0.38\t0\t1\n"
    );

    // 2. Fast mode (-x): pair1 NOT deduplicated and 2D included -> [10,25):1, [25,50):2, [50,65):1
    let p_fast = dir.join("fast");
    let mut cfg_fast = base_config(&p_fast, &bam_path);
    cfg_fast.fast_mode = true;
    cfg_fast.no_csi = true;
    run(&cfg_fast).unwrap();
    assert!(!dir.join("fast.per-base.bed.gz.csi").exists());
    let fast_pb = read_gz_text(&dir.join("fast.per-base.bed.gz"));
    assert_eq!(
        fast_pb,
        "chr1\t0\t10\t0\n\
         chr1\t10\t25\t1\n\
         chr1\t25\t50\t2\n\
         chr1\t50\t65\t1\n\
         chr1\t65\t150\t0\n\
         chr1\t150\t160\t1\n\
         chr1\t160\t170\t0\n\
         chr1\t170\t180\t1\n\
         chr1\t180\t200\t0\n\
         chr2\t0\t100\t0\n"
    );

    // 3. Fragment mode (-a): only read1 proper pair [10, 65) counted
    let p_frag = dir.join("frag");
    let mut cfg_frag = base_config(&p_frag, &bam_path);
    cfg_frag.fragment_mode = true;
    run(&cfg_frag).unwrap();
    let frag_pb = read_gz_text(&dir.join("frag.per-base.bed.gz"));
    assert_eq!(
        frag_pb,
        "chr1\t0\t10\t0\n\
         chr1\t10\t65\t1\n\
         chr1\t65\t200\t0\n\
         chr2\t0\t100\t0\n"
    );

    // 4. MAPQ >= 20 + keep dup (-F 772) + exclude DT:SQ vs keep DT:SQ
    let p_dup_kept = dir.join("dup_kept");
    let mut cfg_dk = base_config(&p_dup_kept, &bam_path);
    cfg_dk.exclude_flag = 772;
    cfg_dk.mapq = 20;
    run(&cfg_dk).unwrap();
    let dk_pb = read_gz_text(&dir.join("dup_kept.per-base.bed.gz"));
    assert!(dk_pb.contains("chr1\t100\t120\t1\n"));
    assert!(!dk_pb.contains("chr1\t150\t160\t1\n")); // mapq 5 filtered

    let p_dup_ex = dir.join("dup_ex");
    let mut cfg_de = cfg_dk.clone();
    cfg_de.prefix = p_dup_ex.to_string_lossy().into_owned();
    cfg_de.exclude_tags = vec![ExcludeTag {
        tag: *b"DT",
        value: b"SQ".to_vec(),
    }];
    run(&cfg_de).unwrap();
    let de_pb = read_gz_text(&dir.join("dup_ex.per-base.bed.gz"));
    assert!(!de_pb.contains("chr1\t100\t120\t1\n"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_tile_boundary_invariance_regions_thresholds_quantize_median() {
    let dir = temp_dir("tile_boundary");
    let bam_path = dir.join("tiled.bam");

    // Contig length 200,000 bp (spans > 3 tiles when tile_len = 65,536 under --memory-budget 512K!)
    // Place reads straddling tile boundaries 65,536 and 131,072!
    let records = vec![
        make_bam_record(0, 100, 60, 0, -1, -1, 0, b"a1", &[enc_cigar(0, 500)], 500, b""),
        make_bam_record(0, 65_400, 60, 0, -1, -1, 0, b"b1", &[enc_cigar(0, 400)], 400, b""),
        make_bam_record(0, 65_500, 60, 0, -1, -1, 0, b"b2", &[enc_cigar(0, 200)], 200, b""),
        make_bam_record(0, 130_900, 60, 0, -1, -1, 0, b"c1", &[enc_cigar(0, 400)], 400, b""),
        make_bam_record(0, 131_000, 60, 0, -1, -1, 0, b"c2", &[enc_cigar(0, 300)], 300, b""),
        make_bam_record(0, 131_050, 60, 0, -1, -1, 0, b"c3", &[enc_cigar(0, 100)], 100, b""),
    ];
    write_synthetic_bam(&bam_path, &[("chr1", 200_000), ("chrEmpty", 50_000)], &records);

    // Unsorted BED with header, overlapping cross-tile intervals, and past-end interval
    let bed_path = dir.join("targets.bed");
    fs::write(
        &bed_path,
        "track name=test\n\
         # comment\n\
         chr1\t130800\t131500\tcross_tile_2\n\
         chr1\t65300\t65900\tcross_tile_1\n\
         chr1\t65450\t65650\toverlap_inner\n\
         chr1\t200010\t200020\tpast_end\n\
         chrEmpty\t0\t1000\tempty_reg\n",
    )
    .unwrap();

    // Run 1: unbudgeted single-threaded (1 tile covers whole 200kb contig)
    let p_full = dir.join("full");
    let mut cfg_full = base_config(&p_full, &bam_path);
    cfg_full.by = Some(ByMode::Bed(bed_path.to_string_lossy().into_owned()));
    cfg_full.thresholds = vec![0, 1, 2, 3];
    cfg_full.quantize = vec![0, 1, 2, i64::MAX];
    run(&cfg_full).unwrap();

    // Run 2: strict small memory budget (forces 65,536-base tiles -> 4 tiles!) + 4 threads
    let p_tiled = dir.join("tiled");
    let mut cfg_tiled = cfg_full.clone();
    cfg_tiled.prefix = p_tiled.to_string_lossy().into_owned();
    cfg_tiled.threads = 4;
    cfg_tiled.memory_budget = Some(512 * 1024);
    run(&cfg_tiled).unwrap();

    // Every single output must be byte-for-byte identical between 1-tile and 4-tile runs!
    for suffix in [
        "mosdepth.summary.txt",
        "mosdepth.global.dist.txt",
        "mosdepth.region.dist.txt",
    ] {
        assert_eq!(
            fs::read_to_string(dir.join(format!("full.{suffix}"))).unwrap(),
            fs::read_to_string(dir.join(format!("tiled.{suffix}"))).unwrap(),
            "mismatch in {suffix}"
        );
    }
    for suffix in [
        "per-base.bed.gz",
        "regions.bed.gz",
        "quantized.bed.gz",
        "thresholds.bed.gz",
    ] {
        assert_eq!(
            read_gz_text(&dir.join(format!("full.{suffix}"))),
            read_gz_text(&dir.join(format!("tiled.{suffix}"))),
            "mismatch in {suffix}"
        );
    }

    // Verify exact cross-tile threshold counts on cross_tile_1 [65300, 65900) (len 600):
    // b1 covers [65400, 65800) (400 bp), b2 covers [65500, 65700) (200 bp)
    // -> depth >= 0: 600, >= 1: 400, >= 2: 200, >= 3: 0
    // overlap_inner [65450, 65650) (len 200): [65450, 65500) depth 1 (50 bp), [65500, 65650) depth 2 (150 bp)
    // -> depth >= 0: 200, >= 1: 200, >= 2: 150, >= 3: 0
    let thr = read_gz_text(&dir.join("tiled.thresholds.bed.gz"));
    assert!(thr.contains("#chrom\tstart\tend\tregion\t0X\t1X\t2X\t3X\n"));
    assert!(thr.contains("chr1\t65300\t65900\tcross_tile_1\t600\t400\t200\t0\n"));
    assert!(thr.contains("chr1\t65450\t65650\toverlap_inner\t200\t200\t150\t0\n"));
    assert!(thr.contains("chrEmpty\t0\t1000\tempty_reg\t0\t0\t0\t0\n"));

    // Verify --use-median on overlap_inner ([65450, 65650): 50x depth 1, 150x depth 2 -> median = 2.00)
    let p_med = dir.join("med");
    let mut cfg_med = cfg_tiled.clone();
    cfg_med.prefix = p_med.to_string_lossy().into_owned();
    cfg_med.use_median = true;
    run(&cfg_med).unwrap();
    let med_regions = read_gz_text(&dir.join("med.regions.bed.gz"));
    assert!(med_regions.contains("chr1\t65450\t65650\toverlap_inner\t2.00\n"));
    assert!(med_regions.contains("chr1\t65300\t65900\tcross_tile_1\t1.00\n"));

    // Verify fixed windows (--by 50000) invariance between full and tiled
    let p_win_full = dir.join("win_full");
    let mut cfg_wf = base_config(&p_win_full, &bam_path);
    cfg_wf.by = Some(ByMode::Window(50_000));
    cfg_wf.no_per_base = true;
    run(&cfg_wf).unwrap();

    let p_win_tiled = dir.join("win_tiled");
    let mut cfg_wt = cfg_wf.clone();
    cfg_wt.prefix = p_win_tiled.to_string_lossy().into_owned();
    cfg_wt.memory_budget = Some(512 * 1024);
    run(&cfg_wt).unwrap();
    assert_eq!(
        read_gz_text(&dir.join("win_full.regions.bed.gz")),
        read_gz_text(&dir.join("win_tiled.regions.bed.gz"))
    );
    assert_eq!(
        fs::read_to_string(dir.join("win_full.mosdepth.region.dist.txt")).unwrap(),
        fs::read_to_string(dir.join("win_tiled.mosdepth.region.dist.txt")).unwrap()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_long_cigar_cg_tag_coverage() {
    let dir = temp_dir("long_cigar");
    let bam_path = dir.join("cg.bam");

    // SAMv1 long-CIGAR placeholder: 10S12N -> real CG:B,I = [4M, 2D, 6M]
    let placeholder = [enc_cigar(4, 10), enc_cigar(3, 12)];
    let real_cigar = [enc_cigar(0, 4), enc_cigar(2, 2), enc_cigar(0, 6)];
    let mut aux = Vec::new();
    aux.extend_from_slice(b"CGBI");
    aux.extend_from_slice(&(real_cigar.len() as u32).to_le_bytes());
    for &c in &real_cigar {
        aux.extend_from_slice(&c.to_le_bytes());
    }
    let rec = make_bam_record(0, 10, 60, 0, -1, -1, 0, b"long1", &placeholder, 10, &aux);
    write_synthetic_bam(&bam_path, &[("chr1", 50)], &[rec]);

    let p = dir.join("cg");
    run(&base_config(&p, &bam_path)).unwrap();
    let pb = read_gz_text(&dir.join("cg.per-base.bed.gz"));
    // Covered: [10, 14) and [16, 22) (2D deletion at [14, 16) excluded in default mode!)
    assert_eq!(
        pb,
        "chr1\t0\t10\t0\n\
         chr1\t10\t14\t1\n\
         chr1\t14\t16\t0\n\
         chr1\t16\t22\t1\n\
         chr1\t22\t50\t0\n"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzipped_bed_and_outputs_edge_cases() {
    use corgicov::bam_io::parse_bai_bytes;
    use corgicov::bed::load_bed_table;
    use corgicov::fmt_fast::{push_fixed_f64, push_i32, push_u32, push_u64};
    use corgicov::outputs::{CountStat, DepthDistribution, MAX_COVERAGE};

    // Fast formatting checks
    let mut b = Vec::new();
    push_u32(&mut b, 0);
    b.push(b',');
    push_u32(&mut b, 42);
    b.push(b',');
    push_u32(&mut b, u32::MAX);
    b.push(b',');
    push_i32(&mut b, -12345);
    b.push(b',');
    push_u64(&mut b, 123_456_789_012);
    b.push(b',');
    push_fixed_f64(&mut b, -0.0, 2);
    assert_eq!(
        String::from_utf8(b).unwrap(),
        "0,42,4294967295,-12345,123456789012,0.00"
    );

    // CountStat median matching depthstat.nim unit test
    let mut cs = CountStat::new();
    for i in 0..=10u32 {
        cs.add(i);
    }
    assert_eq!(cs.median(), 5);
    cs.add_run(4, 6);
    assert_eq!(cs.median(), 6);
    cs.clear();
    assert_eq!(cs.median(), 0);

    // DepthDistribution >300 non-zero + MAX_COVERAGE clamping
    let mut dist = DepthDistribution::new();
    dist.add_run(0, 900);
    dist.add_run(350, 50);
    dist.add_run(MAX_COVERAGE + 500, 50);
    let mut out = Vec::new();
    dist.write("chr1", 2, &mut out).unwrap();
    let txt = String::from_utf8(out).unwrap();
    assert!(txt.contains("chr1\t399990\t0.05\n"));
    assert!(txt.contains("chr1\t350\t0.10\n"));
    assert!(txt.contains("chr1\t300\t0.10\n"));
    assert!(txt.contains("chr1\t0\t1.00\n"));
    assert!(!txt.contains("chr1\t351\t"));

    // Gzipped BED loading via libdeflater
    let dir = temp_dir("gz_bed");
    let bed_gz = dir.join("regions.bed.gz");
    let bed_txt = b"track name=x\n#hdr\nchr1\t200\t300\tb\nchr1\t10\t50\ta\n";
    let mut comp = Compressor::new(CompressionLvl::new(4).unwrap());
    let mut scratch = Vec::new();
    let mut gz_bytes = Vec::new();
    compress_single_bgzf_block(&mut comp, bed_txt, &mut scratch, &mut gz_bytes).unwrap();
    gz_bytes.extend_from_slice(&BGZF_EOF_MARKER);
    fs::write(&bed_gz, &gz_bytes).unwrap();

    let tbl = load_bed_table(bed_gz.to_str().unwrap()).unwrap();
    assert_eq!(tbl["chr1"].len(), 2);
    assert_eq!(tbl["chr1"][0].start, 10);
    assert_eq!(tbl["chr1"][0].name, "a");
    assert_eq!(tbl["chr1"][1].start, 200);
    assert_eq!(tbl["chr1"][1].name, "b");

    // Synthetic BAI roundtrip
    let mut raw_bai = Vec::new();
    raw_bai.extend_from_slice(b"BAI\x01");
    raw_bai.extend_from_slice(&1u32.to_le_bytes()); // n_ref
    raw_bai.extend_from_slice(&1u32.to_le_bytes()); // n_bin
    raw_bai.extend_from_slice(&4681u32.to_le_bytes()); // bin_id
    raw_bai.extend_from_slice(&1u32.to_le_bytes()); // n_chunk
    raw_bai.extend_from_slice(&(64u64 << 16).to_le_bytes());
    raw_bai.extend_from_slice(&(256u64 << 16).to_le_bytes());
    raw_bai.extend_from_slice(&0u32.to_le_bytes()); // n_intv
    let bai = parse_bai_bytes(&raw_bai).unwrap();
    assert_eq!(bai.contig_chunks(0), vec![(64, 0, 256u64 << 16)]);

    let _ = fs::remove_dir_all(&dir);
}

