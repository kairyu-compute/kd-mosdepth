#!/usr/bin/env python3
"""Differential parity verification harness for CorgiCov against samtools, bedtools, tabix, and mosdepth v0.3.15."""

from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def run_cmd(cmd: list[str], env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    proc = subprocess.run(cmd, capture_output=True, text=True, env=merged_env)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def read_text_auto(path: Path) -> list[str]:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return fh.read().splitlines()
    return path.read_text(encoding="utf-8").splitlines()


def diff_files_strict(path_a: Path, path_b: Path, label: str) -> None:
    lines_a = read_text_auto(path_a)
    lines_b = read_text_auto(path_b)
    if lines_a == lines_b:
        print(f"  [PASS] {label}: 0 diffs ({len(lines_a)} lines)")
        return
    min_len = min(len(lines_a), len(lines_b))
    first_diff = None
    diffs = abs(len(lines_a) - len(lines_b))
    for idx in range(min_len):
        if lines_a[idx] != lines_b[idx]:
            diffs += 1
            if first_diff is None:
                first_diff = f"line {idx + 1}:\n    corgicov: {lines_a[idx]!r}\n    baseline: {lines_b[idx]!r}"
    if first_diff is None:
        first_diff = f"line count mismatch: corgicov={len(lines_a)} vs baseline={len(lines_b)}"
    raise AssertionError(f"[FAIL] {label}: {diffs} diff(s); first: {first_diff}")


def expand_per_base_bed(bed_gz: Path) -> list[tuple[str, int, int, int]]:
    rows: list[tuple[str, int, int, int]] = []
    with gzip.open(bed_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            chrom, s, e, d = line.rstrip("\n").split("\t")
            rows.append((chrom, int(s), int(e), int(d)))
    return rows


def verify_against_samtools_depth(
    corgicov_per_base_gz: Path,
    bam_path: Path,
    samtools: str,
    include_deletions: bool,
    dedup_overlaps: bool,
    label: str,
) -> None:
    cmd = [samtools, "depth", "-aa", "-G", "1796"]
    if include_deletions:
        cmd.append("-J")
    if dedup_overlaps:
        cmd.append("-s")
    cmd.append(str(bam_path))

    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert proc.stdout is not None

    bed_rows = expand_per_base_bed(corgicov_per_base_gz)
    row_idx = 0
    checked_bases = 0
    mismatches = 0
    first_mismatch = None

    for line in proc.stdout:
        chrom, pos1_s, depth_s = line.rstrip("\n").split("\t")
        pos0 = int(pos1_s) - 1
        st_depth = int(depth_s)

        while row_idx < len(bed_rows) and (
            bed_rows[row_idx][0] != chrom or pos0 >= bed_rows[row_idx][2]
        ):
            row_idx += 1
        if row_idx >= len(bed_rows):
            raise AssertionError(f"[FAIL] {label}: ran past CorgiCov BED at {chrom}:{pos0}")

        r_chrom, r_start, r_end, r_depth = bed_rows[row_idx]
        if r_chrom != chrom or not (r_start <= pos0 < r_end):
            raise AssertionError(
                f"[FAIL] {label}: missing coordinate {chrom}:{pos0} (got {r_chrom}:{r_start}-{r_end})"
            )
        if r_depth != st_depth:
            mismatches += 1
            if first_mismatch is None:
                first_mismatch = f"{chrom}:{pos0} corgicov={r_depth} samtools={st_depth}"
        checked_bases += 1

    stderr = proc.stderr.read() if proc.stderr else ""
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"samtools depth failed (rc={rc}): {stderr}")
    if mismatches != 0:
        raise AssertionError(
            f"[FAIL] {label}: {mismatches} base mismatches out of {checked_bases}; first: {first_mismatch}"
        )
    print(f"  [PASS] {label}: 0 mismatches across {checked_bases:,} bases")


def verify_against_bedtools_genomecov(
    corgicov_per_base_gz: Path,
    bam_path: Path,
    bedtools: str,
    split_mode: bool,
    label: str,
) -> None:
    cmd = [bedtools, "genomecov", "-bga", "-ibam", str(bam_path)]
    if split_mode:
        cmd.insert(3, "-split")
    proc = run_cmd(cmd)
    bt_lines = proc.stdout.splitlines()
    cc_lines = read_text_auto(corgicov_per_base_gz)
    if bt_lines == cc_lines:
        print(f"  [PASS] {label}: 0 diffs ({len(cc_lines):,} RLE intervals)")
        return
    min_len = min(len(bt_lines), len(cc_lines))
    for i in range(min_len):
        if bt_lines[i] != cc_lines[i]:
            raise AssertionError(
                f"[FAIL] {label}: diff at interval {i + 1}: corgicov={cc_lines[i]!r} bedtools={bt_lines[i]!r}"
            )
    raise AssertionError(
        f"[FAIL] {label}: interval count mismatch corgicov={len(cc_lines)} bedtools={len(bt_lines)}"
    )


def verify_tabix_csi(bed_gz: Path, tabix: str, queries: list[tuple[str, int, int]], label: str) -> None:
    csi = Path(f"{bed_gz}.csi")
    if not csi.exists():
        raise AssertionError(f"[FAIL] {label}: missing CSI file {csi}")
    all_rows = [ln for ln in read_text_auto(bed_gz) if not ln.startswith("#")]
    for chrom, qbeg1, qend1 in queries:
        qbeg0 = qbeg1 - 1
        expected = []
        for ln in all_rows:
            parts = ln.split("\t")
            if parts[0] == chrom and int(parts[1]) < qend1 and int(parts[2]) > qbeg0:
                expected.append(ln)
        proc = run_cmd([tabix, str(bed_gz), f"{chrom}:{qbeg1}-{qend1}"])
        got = proc.stdout.splitlines()
        if got != expected:
            raise AssertionError(
                f"[FAIL] {label} tabix {chrom}:{qbeg1}-{qend1}: got {len(got)} rows vs expected {len(expected)}\n"
                f"  got[:3]={got[:3]}\n  exp[:3]={expected[:3]}"
            )
    print(f"  [PASS] {label}: tabix CSI verified across {len(queries)} queries")


def build_synthetic_fixture(work_dir: Path, samtools: str) -> tuple[Path, Path]:
    """Generate a rich coordinate-sorted indexed BAM + BED covering CIGAR ops, pairs, tags, and empty contig."""
    sam_path = work_dir / "synth.sam"
    bam_path = work_dir / "synth.bam"
    bed_path = work_dir / "synth.bed"

    seq40 = "A" * 40
    qual40 = "I" * 40
    seq44 = "A" * 44
    qual44 = "I" * 44
    seq50 = "C" * 50
    qual50 = "I" * 50

    lines = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chr1\tLN:160000",
        "@SQ\tSN:chr2\tLN:40000",
        "@SQ\tSN:chrEmpty\tLN:25000",
        "@RG\tID:rgA\tSM:S1",
        "@RG\tID:rgB\tSM:S1",
        # Standard read with deletion (20M3D20M -> covers [100,120) and [123,143))
        f"r_del\t0\tchr1\t101\t60\t20M3D20M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA",
        # Read with insertion & soft-clip (5S15M4I20M -> query len 44, covers [110,145))
        f"r_ins\t16\tchr1\t111\t60\t5S15M4I20M\t*\t0\t0\t{seq44}\t{qual44}\tRG:Z:rgA",
        # Overlapping proper pair with deletion in mate1 (outside overlap so samtools -s and mosdepth agree)
        f"p_ovl\t99\tchr1\t501\t60\t10M2D30M\t=\t521\t60\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"p_ovl\t147\tchr1\t521\t60\t40M\t=\t501\t-60\t{seq40}\t{qual40}\tRG:Z:rgA",
        # Non-overlapping proper pair (tests fragment-mode insert spanning)
        f"p_frag\t99\tchr1\t2001\t60\t40M\t=\t2201\t240\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"p_frag\t147\tchr1\t2201\t60\t40M\t=\t2001\t-240\t{seq40}\t{qual40}\tRG:Z:rgA",
        # Reverse-ordered read1 proper pair (read2 at 3001, read1 at 3151)
        f"p_rev\t163\tchr1\t3001\t60\t40M\t=\t3151\t190\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"p_rev\t83\tchr1\t3151\t60\t40M\t=\t3001\t-190\t{seq40}\t{qual40}\tRG:Z:rgA",
        # Duplicate optical vs library tags
        f"r_optdup\t1024\tchr1\t4001\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA\tDT:Z:SQ",
        f"r_libdup\t1024\tchr1\t4001\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA\tDT:Z:LB",
        # Secondary + QC-fail + low MAPQ reads
        f"r_sec\t256\tchr1\t4501\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"r_qc\t512\tchr1\t4501\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"r_lowq\t0\tchr1\t5001\t5\t40M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgB",
        # Cross-tile boundary cluster around 65,536 and 131,072
        f"r_tile1a\t0\tchr1\t65501\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\tRG:Z:rgA",
        f"r_tile1b\t0\tchr1\t65521\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\tRG:Z:rgA",
        f"r_tile2a\t0\tchr1\t131051\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\tRG:Z:rgA",
        f"r_tile2b\t0\tchr1\t131061\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\tRG:Z:rgB",
        # chr2 reads (including spliced N op on chr2)
        f"r_c2a\t0\tchr2\t1001\t60\t20M100N20M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"r_c2b\t0\tchr2\t1051\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}\tRG:Z:rgA",
        f"r_c2c\t0\tchr2\t15001\t60\t50M\t*\t0\t0\t{seq50}\t{qual50}\tRG:Z:rgB",
    ]
    # Add 400 deterministic reads across chr1 (depths 0..20, mixed M/D/I) to stress distributions,
    # fixed windows, medians, thresholds, and quantized bins across tile boundaries.
    seq120 = "G" * 120
    qual120 = "I" * 120
    for k in range(400):
        pos1 = 8000 + (k // 8) * 2900 + (k % 8) * 15
        if k % 5 == 0:
            cigar = "50M2D70M"
        elif k % 7 == 0:
            cigar = "40M5I75M"
        else:
            cigar = "120M"
        rg = "rgA" if (k % 3 != 0) else "rgB"
        mq = 60 if (k % 9 != 0) else 10
        lines.append(f"r_dense_{k:04d}\t0\tchr1\t{pos1}\t{mq}\t{cigar}\t*\t0\t0\t{seq120}\t{qual120}\tRG:Z:{rg}")

    sam_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    run_cmd([samtools, "sort", "-o", str(bam_path), str(sam_path)])
    run_cmd([samtools, "index", str(bam_path)])

    bed_lines = [
        "track name=synth_targets",
        "# comment line",
        "chr1\t0\t1000\treg_start",
        "chr1\t480\t580\treg_ovl",
        "chr1\t65400\t65700\treg_tile1",
        "chr1\t130900\t131200\treg_tile2",
        "chr2\t950\t1200\treg_splice",
        "chrEmpty\t0\t5000\treg_empty",
    ]
    bed_path.write_text("\n".join(bed_lines) + "\n", encoding="utf-8")
    return bam_path, bed_path


def compare_against_mosdepth(
    corgicov: str,
    mosdepth: str,
    bam_path: Path,
    bed_path: Path | None,
    work_dir: Path,
    has_paired: bool,
    chrom_sample: str,
) -> None:
    work_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n=== Strict differential parity vs stock mosdepth ({bam_path.name}) ===")

    scenarios: list[tuple[str, list[str], list[str], dict[str, str] | None]] = [
        (
            "default_window_thr_quant",
            ["--by", "10000", "-T", "0,1,5,10,20", "-q", "0:1:5:20:"],
            [
                "mosdepth.summary.txt",
                "mosdepth.global.dist.txt",
                "mosdepth.region.dist.txt",
                "per-base.bed.gz",
                "regions.bed.gz",
                "quantized.bed.gz",
                "thresholds.bed.gz",
            ],
            None,
        ),
        (
            "fast_mode_window",
            ["-x", "--by", "10000"],
            [
                "mosdepth.summary.txt",
                "mosdepth.global.dist.txt",
                "mosdepth.region.dist.txt",
                "per-base.bed.gz",
                "regions.bed.gz",
            ],
            None,
        ),
        (
            "mapq20_no_per_base_chrom",
            ["-n", "-Q", "20", "-c", chrom_sample, "--by", "5000"],
            [
                "mosdepth.summary.txt",
                "mosdepth.global.dist.txt",
                "mosdepth.region.dist.txt",
                "regions.bed.gz",
            ],
            None,
        ),
        (
            "precision_and_named_quantize",
            ["-q", "0:1:10:"],
            [
                "mosdepth.summary.txt",
                "mosdepth.global.dist.txt",
                "per-base.bed.gz",
                "quantized.bed.gz",
            ],
            {"MOSDEPTH_PRECISION": "5", "MOSDEPTH_Q0": "ZERO", "MOSDEPTH_Q1": "LOW", "MOSDEPTH_Q2": "HIGH"},
        ),
    ]

    if bed_path is not None:
        scenarios.append(
            (
                "bed_regions_thr_mean",
                ["--by", str(bed_path), "-T", "0,1,2,5"],
                [
                    "mosdepth.summary.txt",
                    "mosdepth.global.dist.txt",
                    "mosdepth.region.dist.txt",
                    "per-base.bed.gz",
                    "regions.bed.gz",
                    "thresholds.bed.gz",
                ],
                None,
            )
        )
        scenarios.append(
            (
                "bed_regions_median",
                ["-n", "-m", "--by", str(bed_path)],
                [
                    "mosdepth.summary.txt",
                    "mosdepth.global.dist.txt",
                    "mosdepth.region.dist.txt",
                    "regions.bed.gz",
                ],
                None,
            )
        )

    if has_paired:
        scenarios.append(
            (
                "fragment_mode",
                ["-a"],
                [
                    "mosdepth.summary.txt",
                    "mosdepth.global.dist.txt",
                    "per-base.bed.gz",
                ],
                None,
            )
        )
        scenarios.append(
            (
                "exclude_tag_optical_dup",
                ["-F", "772", "--exclude-tag", "DT:SQ"],
                [
                    "mosdepth.summary.txt",
                    "mosdepth.global.dist.txt",
                    "per-base.bed.gz",
                ],
                None,
            )
        )

    for name, flags, outputs, env in scenarios:
        cc_pref = work_dir / f"cc_{name}"
        md_pref = work_dir / f"md_{name}"
        run_cmd([corgicov, "-t", "2", *flags, str(cc_pref), str(bam_path)], env=env)
        run_cmd([mosdepth, "-t", "2", *flags, str(md_pref), str(bam_path)], env=env)
        for out in outputs:
            diff_files_strict(
                Path(f"{cc_pref}.{out}"),
                Path(f"{md_pref}.{out}"),
                f"mosdepth parity [{name}] {out}",
            )

    # Also test tiled small-budget CorgiCov vs stock mosdepth!
    cc_tiled = work_dir / "cc_tiled_budget"
    md_tiled = work_dir / "md_tiled_budget"
    flags_t = ["--by", "10000", "-T", "0,1,5", "-q", "0:1:5:"]
    run_cmd([corgicov, "-t", "4", "--memory-budget", "512K", *flags_t, str(cc_tiled), str(bam_path)])
    run_cmd([mosdepth, "-t", "2", *flags_t, str(md_tiled), str(bam_path)])
    for out in [
        "mosdepth.summary.txt",
        "mosdepth.global.dist.txt",
        "mosdepth.region.dist.txt",
        "per-base.bed.gz",
        "regions.bed.gz",
        "quantized.bed.gz",
        "thresholds.bed.gz",
    ]:
        diff_files_strict(
            Path(f"{cc_tiled}.{out}"),
            Path(f"{md_tiled}.{out}"),
            f"mosdepth parity [memory-budget 512K] {out}",
        )


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify CorgiCov differential parity.")
    parser.add_argument("--corgicov", required=True, help="Path to corgicov binary")
    parser.add_argument("--bam", type=Path, default=None, help="Optional real BAM fixture to test")
    parser.add_argument("--bed", type=Path, default=None, help="Optional BED regions file for --bam")
    parser.add_argument("--mosdepth", default=None, help="Optional stock mosdepth v0.3.15 binary for strict parity")
    parser.add_argument("--samtools", default=shutil.which("samtools"), help="Path to samtools")
    parser.add_argument("--bedtools", default=shutil.which("bedtools"), help="Path to bedtools")
    parser.add_argument("--tabix", default=shutil.which("tabix"), help="Path to tabix")
    parser.add_argument("--unpaired-bam", action="store_true", help="Flag indicating --bam has no paired reads or N ops (enables bedtools/samtools -J checks)")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="corgicov_parity_") as td:
        work = Path(td)

        # 1. Synthetic comprehensive fixture (if samtools is available)
        if args.samtools:
            print("=== Synthetic fixture verification ===")
            syn_bam, syn_bed = build_synthetic_fixture(work, args.samtools)

            cc_def = work / "syn_def"
            run_cmd([args.corgicov, "-t", "1", "--by", str(syn_bed), "-T", "0,1,2", "-q", "0:1:2:", str(cc_def), str(syn_bam)])

            # Thread & memory-budget invariance on synthetic fixture
            cc_t4 = work / "syn_t4_budget"
            run_cmd([args.corgicov, "-t", "4", "--memory-budget", "512K", "--by", str(syn_bed), "-T", "0,1,2", "-q", "0:1:2:", str(cc_t4), str(syn_bam)])
            for out in [
                "mosdepth.summary.txt",
                "mosdepth.global.dist.txt",
                "mosdepth.region.dist.txt",
                "per-base.bed.gz",
                "regions.bed.gz",
                "quantized.bed.gz",
                "thresholds.bed.gz",
            ]:
                diff_files_strict(
                    Path(f"{cc_def}.{out}"),
                    Path(f"{cc_t4}.{out}"),
                    f"synthetic invariance (-t 1 vs -t 4 --memory-budget 512K) {out}",
                )

            # Check per-base depth against samtools depth -aa -G 1796 -s
            verify_against_samtools_depth(
                Path(f"{cc_def}.per-base.bed.gz"),
                syn_bam,
                args.samtools,
                include_deletions=False,
                dedup_overlaps=True,
                label="synthetic default vs samtools depth -aa -G 1796 -s",
            )

            if args.tabix:
                verify_tabix_csi(
                    Path(f"{cc_def}.per-base.bed.gz"),
                    args.tabix,
                    [("chr1", 1, 600), ("chr1", 65450, 65600), ("chr2", 950, 1200), ("chrEmpty", 1, 1000)],
                    "synthetic per-base.bed.gz",
                )
                verify_tabix_csi(
                    Path(f"{cc_def}.regions.bed.gz"),
                    args.tabix,
                    [("chr1", 1, 1000), ("chr1", 130800, 131300), ("chrEmpty", 1, 5000)],
                    "synthetic regions.bed.gz",
                )

            if args.mosdepth:
                compare_against_mosdepth(
                    args.corgicov,
                    args.mosdepth,
                    syn_bam,
                    syn_bed,
                    work / "syn_md",
                    has_paired=True,
                    chrom_sample="chr1",
                )

        # 2. External/real BAM fixture if provided
        if args.bam is not None:
            print(f"\n=== Fixture verification: {args.bam} ===")
            real_dir = work / "real"
            real_dir.mkdir(exist_ok=True)

            cc1 = real_dir / "cc_t1"
            cc4 = real_dir / "cc_t4_budget"
            cc_fast = real_dir / "cc_fast"

            extra_by = ["--by", str(args.bed)] if args.bed else ["--by", "10000"]
            run_cmd([args.corgicov, "-t", "1", *extra_by, "-T", "1,5,10", "-q", "0:1:5:20:", str(cc1), str(args.bam)])
            run_cmd([args.corgicov, "-t", "4", "--memory-budget", "4M", *extra_by, "-T", "1,5,10", "-q", "0:1:5:20:", str(cc4), str(args.bam)])
            run_cmd([args.corgicov, "-t", "4", "-x", "--no-csi", str(cc_fast), str(args.bam)])

            if Path(f"{cc_fast}.per-base.bed.gz.csi").exists():
                raise AssertionError("--no-csi still created .csi file")
            print("  [PASS] --no-csi omitted .csi index file")

            for out in [
                "mosdepth.summary.txt",
                "mosdepth.global.dist.txt",
                "mosdepth.region.dist.txt",
                "per-base.bed.gz",
                "regions.bed.gz",
                "quantized.bed.gz",
                "thresholds.bed.gz",
            ]:
                diff_files_strict(
                    Path(f"{cc1}.{out}"),
                    Path(f"{cc4}.{out}"),
                    f"fixture invariance (-t 1 vs -t 4 --memory-budget 4M) {out}",
                )

            if args.samtools:
                verify_against_samtools_depth(
                    Path(f"{cc1}.per-base.bed.gz"),
                    args.bam,
                    args.samtools,
                    include_deletions=False,
                    dedup_overlaps=True,
                    label="fixture default vs samtools depth -aa -G 1796 -s",
                )
                if args.unpaired_bam:
                    verify_against_samtools_depth(
                        Path(f"{cc_fast}.per-base.bed.gz"),
                        args.bam,
                        args.samtools,
                        include_deletions=True,
                        dedup_overlaps=False,
                        label="fixture -x/--fast-mode vs samtools depth -aa -G 1796 -J",
                    )

            if args.bedtools and args.unpaired_bam:
                verify_against_bedtools_genomecov(
                    Path(f"{cc1}.per-base.bed.gz"),
                    args.bam,
                    args.bedtools,
                    split_mode=True,
                    label="fixture default vs bedtools genomecov -bga -split",
                )
                verify_against_bedtools_genomecov(
                    Path(f"{cc1}.per-base.bed.gz"),
                    args.bam,
                    args.bedtools,
                    split_mode=False,
                    label="fixture default vs bedtools genomecov -bga",
                )

            if args.tabix:
                verify_tabix_csi(
                    Path(f"{cc1}.per-base.bed.gz"),
                    args.tabix,
                    [("chr1", 1, 20000), ("chr1", 100000, 120000)],
                    "fixture per-base.bed.gz",
                )
                verify_tabix_csi(
                    Path(f"{cc1}.regions.bed.gz"),
                    args.tabix,
                    [("chr1", 1, 30000)],
                    "fixture regions.bed.gz",
                )

            if args.mosdepth:
                compare_against_mosdepth(
                    args.corgicov,
                    args.mosdepth,
                    args.bam,
                    args.bed,
                    real_dir / "md",
                    has_paired=False,
                    chrom_sample="chr1",
                )

    print("\nALL PARITY CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
