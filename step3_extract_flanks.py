#!/usr/bin/env python3

"""
step3_extract_flanks.py - Extract genomic flanking sequences from GFP-aligned reads.

For each aligned read, soft-clipped bases represent sequence that did not align to GFP -
i.e. the flanking genomic sequence on either side of the insertion. This step extracts
those clipped portions as left flanks (5' of GFP) and right flanks (3' of GFP).

A read can contribute a left flank, a right flank, or both (if it spans all of GFP).
Reads with no soft-clipping beyond --min-flank on either side are discarded.

Dependencies
------------
    samtools   (must be on PATH)
    pysam      (Python package)

Usage
-----
    python step3_extract_flanks.py \\
        --bam     results/gfp_aligned.sorted.bam \\
        --outdir  results/ \\
        [--min-flank 50] \\
        [--keep-intermediates]

Outputs (in --outdir)
---------------------
    left_flanks.fasta    Sequences 5' of GFP alignment per read  (checkpoint)
    right_flanks.fasta   Sequences 3' of GFP alignment per read  (checkpoint)
    flank_stats.tsv      Per-read summary: read ID, left flank len, right flank len
                         Only kept when --keep-intermediates is set
"""

import argparse
import os
import sys
import time

import pysam


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def extract_flanks(bam_path: str, min_flank: int):
    """
    Iterate over aligned reads and yield (read_id, left_flank, right_flank).

    Soft-clip (CIGAR op 4) at the start of the CIGAR = left flank (5' of GFP).
    Soft-clip at the end of the CIGAR = right flank (3' of GFP).
    Hard-clips (op 5) are skipped - those bases are not stored in the BAM.
    """
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam:
            if read.is_unmapped or read.cigartuples is None:
                continue

            seq = read.query_sequence
            if seq is None:
                continue

            cigar = read.cigartuples  # list of (op, length) tuples

            # Parse left soft-clip: first cigar op, allowing a leading hard-clip
            left_clip = 0
            ci = 0
            if cigar[ci][0] == 5:   # hard clip - skip
                ci += 1
            if ci < len(cigar) and cigar[ci][0] == 4:  # soft clip
                left_clip = cigar[ci][1]

            # Parse right soft-clip: last cigar op, allowing a trailing hard-clip
            right_clip = 0
            ci = len(cigar) - 1
            if cigar[ci][0] == 5:   # hard clip - skip
                ci -= 1
            if ci >= 0 and cigar[ci][0] == 4:  # soft clip
                right_clip = cigar[ci][1]

            left_flank  = seq[:left_clip]                    if left_clip  >= min_flank else ""
            right_flank = seq[len(seq) - right_clip:]        if right_clip >= min_flank else ""

            if left_flank or right_flank:
                yield read.query_name, left_flank, right_flank


def parse_args():
    p = argparse.ArgumentParser(
        description="Extract left/right flanking sequences from GFP-aligned BAM.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--bam",    required=True, help="Sorted BAM from step 2")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--min-flank", type=int, default=50,
                   help="Minimum soft-clipped bases required to keep a flank")
    p.add_argument("--keep-intermediates", action="store_true",
                   help="Keep per-read flank_stats.tsv in addition to FASTA outputs")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    if not os.path.isfile(args.bam):
        sys.exit(f"ERROR: BAM not found: {args.bam}")

    os.makedirs(args.outdir, exist_ok=True)

    left_fasta  = os.path.join(args.outdir, "left_flanks.fasta")
    right_fasta = os.path.join(args.outdir, "right_flanks.fasta")
    stats_tsv   = os.path.join(args.outdir, "flank_stats.tsv")

    if os.path.isfile(left_fasta) and os.path.isfile(right_fasta):
        log("Checkpoint files already exist: left_flanks.fasta, right_flanks.fasta")
        log("Delete them to rerun this step.")
        sys.exit(0)

    n_left = 0
    n_right = 0
    n_both  = 0

    with open(left_fasta,  "w") as lf, \
         open(right_fasta, "w") as rf, \
         open(stats_tsv,   "w") as st:

        st.write("read_id\tleft_flank_len\tright_flank_len\n")

        for read_id, left, right in extract_flanks(args.bam, args.min_flank):
            if left:
                lf.write(f">{read_id}\n{left}\n")
                n_left += 1
            if right:
                rf.write(f">{read_id}\n{right}\n")
                n_right += 1
            if left and right:
                n_both += 1
            st.write(f"{read_id}\t{len(left)}\t{len(right)}\n")

    if not args.keep_intermediates:
        os.remove(stats_tsv)
        log("Removed flank_stats.tsv (use --keep-intermediates to retain it)")
    else:
        log(f"Kept per-read stats: {stats_tsv}")

    log(f"\nReads contributing a left  flank: {n_left:,}")
    log(f"Reads contributing a right flank: {n_right:,}")
    log(f"Reads contributing both flanks:   {n_both:,}")
    log(f"\nCheckpoints: {left_fasta}")
    log(f"             {right_fasta}")
