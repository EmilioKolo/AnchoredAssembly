#!/usr/bin/env python3

"""
step2_align_to_insert.py - Align merged Nanopore reads to the insert reference using minimap2.

Keeps only reads whose alignment covers at least MIN_INSERT_COV_FRAC of the insert length.
This intentionally includes reads that extend beyond the insert - soft-clipped bases on
either side are the flanking genomic sequence extracted in step 3.

Accepted reference formats: FASTA (.fasta, .fa, .fna) and GenBank (.gbk, .gb, .genbank).
GenBank files are converted to a temporary FASTA before alignment.

Dependencies
------------
    minimap2   (must be on PATH)
    samtools   (must be on PATH)

Usage
-----
    python step2_align_to_gfp.py \
        --merged      merged.fastq \
        --insert-ref  insert_reference.fasta \
        --outdir      results/ \
        [--min-insert-cov 0.5] \
        [--threads 4] \
        [--keep-intermediates]

Outputs (in --outdir)
---------------------
    insert_aligned.sorted.bam       Always kept (checkpoint file)
    insert_aligned.sorted.bam.bai   BAM index
    insert_aligned.sam              Only kept when --keep-intermediates is set
"""

import argparse
import os
import subprocess
import sys
import time

import pysam


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def require_tool(name: str) -> None:
    if subprocess.run(["which", name], capture_output=True).returncode != 0:
        sys.exit(f"ERROR: '{name}' not found on PATH. Please install it before running this step.")


def run(cmd: list, desc: str) -> None:
    log(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"ERROR during {desc}:\n{result.stderr}")


def is_genbank(path: str) -> bool:
    """Return True if the file extension indicates GenBank format."""
    return os.path.splitext(path)[1].lower() in (".gbk", ".gb", ".genbank")


def gbk_to_fasta(gbk_path: str, fasta_path: str) -> None:
    """Convert a GenBank file to FASTA using Biopython."""
    try:
        from Bio import SeqIO
    except ImportError:
        sys.exit("ERROR: Biopython is required to read GenBank files. Install with: pip install biopython")
    records = list(SeqIO.parse(gbk_path, "genbank"))
    if not records:
        sys.exit(f"ERROR: No records found in GenBank file: {gbk_path}")
    with open(fasta_path, "w") as fh:
        SeqIO.write(records, fh, "fasta")
    log(f"  Converted {len(records)} GenBank record(s) to FASTA: {fasta_path}")


def insert_length(ref_fasta: str) -> int:
    """Return total sequence length in a FASTA file."""
    total = 0
    with open(ref_fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def filter_bam(in_bam: str, out_bam: str, min_cov_frac: float, ref_len: int) -> int:
    """
    Keep only reads whose reference coverage (based on CIGAR) covers at least
    min_cov_frac * ref_len bases of the insert reference.
    Returns the number of reads kept.
    """
    min_bases = int(min_cov_frac * ref_len)
    kept = 0
    with pysam.AlignmentFile(in_bam, "rb") as bam_in, \
         pysam.AlignmentFile(out_bam, "wb", header=bam_in.header) as bam_out:
        for read in bam_in:
            if read.is_unmapped:
                continue
            # reference_length = number of bases consumed on the reference by this alignment
            if read.reference_length is not None and read.reference_length >= min_bases:
                bam_out.write(read)
                kept += 1
    return kept


def parse_args():
    p = argparse.ArgumentParser(
        description="Align merged Nanopore reads to insert reference; keep junction-spanning reads.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--merged",     required=True, help="Merged FASTQ from step 1")
    p.add_argument("--insert-ref", required=True,
                   help="Insert reference sequence (FASTA or GenBank)")
    p.add_argument("--outdir",     required=True, help="Output directory")
    p.add_argument("--min-insert-cov", type=float, default=0.5,
                   help="Min fraction of insert length that must be covered by a read alignment")
    p.add_argument("--threads",    type=int, default=4, help="Threads for minimap2 and samtools")
    p.add_argument("--keep-intermediates", action="store_true",
                   help="Keep the raw SAM file in addition to the sorted BAM")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    # ── Preflight ────────────────────────────────────────────────────────────
    for tool in ("minimap2", "samtools"):
        require_tool(tool)
    for f in (args.merged, args.insert_ref):
        if not os.path.isfile(f):
            sys.exit(f"ERROR: File not found: {f}")

    os.makedirs(args.outdir, exist_ok=True)

    # ── Convert GenBank to FASTA if needed ───────────────────────────────────
    if is_genbank(args.insert_ref):
        log(f"GenBank format detected: {args.insert_ref}")
        ref_fasta = os.path.join(args.outdir, "insert_reference.fasta")
        gbk_to_fasta(args.insert_ref, ref_fasta)
    else:
        ref_fasta = args.insert_ref

    sam_path          = os.path.join(args.outdir, "insert_aligned.sam")
    bam_sorted_path   = os.path.join(args.outdir, "insert_aligned.sorted.bam")
    bam_filtered_path = os.path.join(args.outdir, "insert_aligned.filtered.bam")

    if os.path.isfile(bam_sorted_path):
        log(f"Checkpoint file already exists: {bam_sorted_path}")
        log("Delete it to rerun this step.")
        sys.exit(0)

    ref_len = insert_length(ref_fasta)
    log(f"Insert reference length: {ref_len} bp")
    log(f"Min alignment coverage: {args.min_insert_cov:.0%} x {ref_len} = {int(args.min_insert_cov * ref_len)} bp")

    # ── 1. Align with minimap2 (map-ont preset) ──────────────────────────────
    log("Step 2a - Aligning reads to insert reference with minimap2 ...")
    run([
        "minimap2",
        "-a",                       # SAM output
        "-x", "map-ont",            # Oxford Nanopore preset
        "--secondary=no",           # one alignment per read
        "-t", str(args.threads),
        ref_fasta,
        args.merged,
        "-o", sam_path,
    ], "minimap2")

    # ── 2. Convert SAM → sorted BAM ──────────────────────────────────────────
    log("Step 2b - Converting SAM to sorted BAM ...")
    run([
        "samtools", "sort",
        "-@", str(args.threads),
        "-o", bam_sorted_path,
        sam_path,
    ], "samtools sort")

    run(["samtools", "index", bam_sorted_path], "samtools index")

    # ── 3. Filter by insert coverage ─────────────────────────────────────────
    log(f"Step 2c - Filtering reads by insert coverage (>= {args.min_insert_cov:.0%}) ...")
    kept = filter_bam(bam_sorted_path, bam_filtered_path, args.min_insert_cov, ref_len)
    log(f"  {kept:,} reads passed coverage filter")

    # Replace sorted BAM with filtered BAM so checkpoint = filtered result
    os.replace(bam_filtered_path, bam_sorted_path)
    run(["samtools", "index", bam_sorted_path], "samtools index (filtered)")

    # ── 4. Cleanup intermediates ─────────────────────────────────────────────
    if args.keep_intermediates:
        log(f"Keeping intermediate SAM: {sam_path}")
    else:
        os.remove(sam_path)
        log("Removed intermediate SAM (use --keep-intermediates to retain it)")

    log(f"\nDone. Checkpoint: {bam_sorted_path}  ({kept:,} reads)")
