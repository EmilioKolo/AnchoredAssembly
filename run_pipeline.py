#!/usr/bin/env python3

"""
run_pipeline.py - Master wrapper for the GFP insertion finder pipeline.

Runs steps 1-7 in order by invoking each step script as a subprocess.
Each step checks for its own checkpoint file and skips if already done.
Steps can also be run individually - see the individual step scripts.

Dependencies (must be on PATH)
------------------------------
    minimap2
    samtools

Python packages
---------------
    pysam
    biopython

Usage
-----
    python run_pipeline.py \\
        --fq1          replicate1.fastq \\
        --fq2          replicate2.fastq \\
        --gfp          gfp_reference.fasta \\
        --chromosome   chromosome.fasta \\
        --outdir       results/ \\
        [--genome          full_genome.fasta] \\
        [--sample-name     "My Sample"] \\
        [--gfp-len         720] \\
        [--min-gfp-cov     0.5] \\
        [--min-flank       50] \\
        [--min-identity    0.80] \\
        [--min-overlap     100] \\
        [--window          200] \\
        [--threads         4] \\
        [--keep-intermediates] \\
        [--start-from-step 1]

Checkpoint behaviour
--------------------
Each step writes a checkpoint file. If that file already exists, the step is
skipped automatically. To rerun a specific step, delete its checkpoint file
and either run the step script directly or rerun this wrapper.

Use --start-from-step N to skip directly to step N (steps 1..N-1 must already
have their checkpoint files present).
"""

import argparse
import os
import subprocess
import sys
import time

STEPS = [1, 2, 3, 4, 5, 6, 7]

STEP_SCRIPTS = {
    1: "step1_concat.py",
    2: "step2_align_to_gfp.py",
    3: "step3_extract_flanks.py",
    4: "step4_cluster_flanks.py",
    5: "step5_assemble_flanks.py",
    6: "step6_map_to_genome.py",
    7: "step7_report.py",
}

STEP_DESCRIPTIONS = {
    1: "Concatenate FASTQ replicates",
    2: "Align reads to GFP reference",
    3: "Extract flanking sequences",
    4: "Cluster flanks by similarity",
    5: "Assemble flank consensuses",
    6: "Map consensuses to genome",
    7: "Generate HTML report",
}


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_step(script: str, args_list: list, step_num: int) -> None:
    script_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), script)
    cmd = [sys.executable, script_path] + args_list
    log(f"▶ Step {step_num} - {STEP_DESCRIPTIONS[step_num]}")
    log(f"  Command: {' '.join(cmd)}")
    result = subprocess.run(cmd)
    if result.returncode != 0:
        sys.exit(f"\nERROR: Step {step_num} failed. See output above.")
    log(f"✓ Step {step_num} complete\n")


def parse_args():
    p = argparse.ArgumentParser(
        description="Run the full GFP insertion finder pipeline.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # ── Required inputs ──────────────────────────────────────────────────────
    req = p.add_argument_group("Required inputs")
    req.add_argument("--fq1",        required=True, help="First replicate FASTQ")
    req.add_argument("--fq2",        required=True, help="Second replicate FASTQ")
    req.add_argument("--gfp",        required=True, help="GFP reference FASTA")
    req.add_argument("--chromosome", required=True, help="Chromosome FASTA")
    req.add_argument("--outdir",     required=True, help="Output directory")

    # ── Optional inputs ──────────────────────────────────────────────────────
    opt = p.add_argument_group("Optional inputs")
    opt.add_argument("--genome",      default=None,
                     help="Full genome FASTA (used in step 6 if provided)")
    opt.add_argument("--sample-name", default="Sample",
                     help="Sample name shown in the HTML report")

    # ── Biological parameters ────────────────────────────────────────────────
    bio = p.add_argument_group("Biological parameters")
    bio.add_argument("--gfp-len",      type=int,   default=720,
                     help="GFP insert length in bp (used in step 6 BED output)")
    bio.add_argument("--min-gfp-cov",  type=float, default=0.5,
                     help="Min fraction of GFP that must be covered by an aligned read (step 2)")
    bio.add_argument("--min-flank",    type=int,   default=50,
                     help="Min soft-clipped bases to keep a flank (step 3)")
    bio.add_argument("--min-identity", type=float, default=0.80,
                     help="Min identity to cluster two flanks together (step 4)")
    bio.add_argument("--min-overlap",  type=int,   default=100,
                     help="Min overlap length (bp) for clustering (step 4)")
    bio.add_argument("--window",       type=int,   default=200,
                     help="Coordinate window (bp) to merge left/right hits into one site (step 6)")

    # ── Runtime parameters ───────────────────────────────────────────────────
    run = p.add_argument_group("Runtime parameters")
    run.add_argument("--threads",          type=int, default=4)
    run.add_argument("--keep-intermediates", action="store_true",
                     help="Keep all intermediate files (SAM, PAF, per-read stats)")
    run.add_argument("--start-from-step",  type=int, default=1, choices=STEPS,
                     help="Skip to this step number (earlier steps must be complete)")

    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cluster_dir   = os.path.join(args.outdir, "clusters")
    consensus_dir = os.path.join(args.outdir, "consensus")

    ki = ["--keep-intermediates"] if args.keep_intermediates else []

    # ── Step 1: Concatenate ──────────────────────────────────────────────────
    merged = os.path.join(args.outdir, "merged.fastq")
    if args.start_from_step <= 1:
        run_step(STEP_SCRIPTS[1], [
            "--fq1", args.fq1,
            "--fq2", args.fq2,
            "--out", merged,
        ], 1)

    # ── Step 2: Align to GFP ─────────────────────────────────────────────────
    if args.start_from_step <= 2:
        run_step(STEP_SCRIPTS[2], [
            "--merged",      merged,
            "--gfp",         args.gfp,
            "--outdir",      args.outdir,
            "--min-gfp-cov", str(args.min_gfp_cov),
            "--threads",     str(args.threads),
        ] + ki, 2)

    # ── Step 3: Extract flanks ────────────────────────────────────────────────
    bam = os.path.join(args.outdir, "gfp_aligned.sorted.bam")
    if args.start_from_step <= 3:
        run_step(STEP_SCRIPTS[3], [
            "--bam",       bam,
            "--outdir",    args.outdir,
            "--min-flank", str(args.min_flank),
        ] + ki, 3)

    # ── Step 4: Cluster flanks ────────────────────────────────────────────────
    left_flanks  = os.path.join(args.outdir, "left_flanks.fasta")
    right_flanks = os.path.join(args.outdir, "right_flanks.fasta")
    if args.start_from_step <= 4:
        run_step(STEP_SCRIPTS[4], [
            "--left-flanks",  left_flanks,
            "--right-flanks", right_flanks,
            "--outdir",       args.outdir,
            "--min-identity", str(args.min_identity),
            "--min-overlap",  str(args.min_overlap),
            "--threads",      str(args.threads),
        ] + ki, 4)

    # ── Step 5: Assemble consensuses ──────────────────────────────────────────
    if args.start_from_step <= 5:
        run_step(STEP_SCRIPTS[5], [
            "--cluster-dir", cluster_dir,
            "--outdir",      args.outdir,
            "--threads",     str(args.threads),
        ] + ki, 5)

    # ── Step 6: Map to genome ─────────────────────────────────────────────────
    all_flanks = os.path.join(consensus_dir, "all_flanks.fasta")
    step6_args = [
        "--all-flanks",  all_flanks,
        "--chromosome",  args.chromosome,
        "--outdir",      args.outdir,
        "--gfp-len",     str(args.gfp_len),
        "--window",      str(args.window),
        "--threads",     str(args.threads),
    ] + ki
    if args.genome:
        step6_args += ["--genome", args.genome]
    if args.start_from_step <= 6:
        run_step(STEP_SCRIPTS[6], step6_args, 6)

    # ── Step 7: Report ────────────────────────────────────────────────────────
    tsv = os.path.join(args.outdir, "insertion_sites.tsv")
    if args.start_from_step <= 7:
        run_step(STEP_SCRIPTS[7], [
            "--tsv",         tsv,
            "--consensus",   consensus_dir,
            "--outdir",      args.outdir,
            "--sample-name", args.sample_name,
        ], 7)

    log("=" * 60)
    log("Pipeline complete.")
    log(f"Results in: {args.outdir}")
    log(f"  Report:          {os.path.join(args.outdir, 'report.html')}")
    log(f"  Insertion sites: {tsv}")
    log(f"  BED file:        {os.path.join(args.outdir, 'insertion_sites.bed')}")
    log("=" * 60)
