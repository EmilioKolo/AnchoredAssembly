#!/usr/bin/env python3

"""
step1_concat.py - Concatenate two FASTQ replicate files into a single merged FASTQ.

Usage
-----
    python step1_concat.py \\
        --fq1 replicate1.fastq \\
        --fq2 replicate2.fastq \\
        --out merged.fastq

Supports plain .fastq and gzip-compressed .fastq.gz files.
Output is always uncompressed FASTQ.
"""

import argparse
import gzip
import os
import sys
import time


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def open_fastq(path: str):
    """Open a FASTQ or FASTQ.gz file for reading in text mode."""
    if not os.path.isfile(path):
        sys.exit(f"ERROR: File not found: {path}")
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def count_reads(path: str) -> int:
    """Count reads in a FASTQ file (number of lines / 4)."""
    n = 0
    with open_fastq(path) as fh:
        for line in fh:
            if line.startswith("@"):
                n += 1
    return n


def concat_fastq(fq1: str, fq2: str, out: str) -> None:
    total = 0
    with open(out, "w") as out_fh:
        for path in (fq1, fq2):
            log(f"Reading {path} …")
            n = 0
            with open_fastq(path) as fh:
                for line in fh:
                    out_fh.write(line)
                    if line.startswith("@"):
                        n += 1
            log(f"  {n:,} reads written from {os.path.basename(path)}")
            total += n
    log(f"Done. {total:,} total reads → {out}")


def parse_args():
    p = argparse.ArgumentParser(
        description="Concatenate two Nanopore FASTQ replicates into one merged file.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--fq1", required=True, help="First replicate FASTQ (or FASTQ.gz)")
    p.add_argument("--fq2", required=True, help="Second replicate FASTQ (or FASTQ.gz)")
    p.add_argument("--out", required=True, help="Output merged FASTQ path")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    if os.path.isfile(args.out):
        log(f"Output already exists: {args.out}")
        log("Delete it or use a different --out path to rerun this step.")
        sys.exit(0)

    concat_fastq(args.fq1, args.fq2, args.out)
