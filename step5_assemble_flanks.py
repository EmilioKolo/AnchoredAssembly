#!/usr/bin/env python3

"""
step5_assemble_flanks.py - Build consensus sequences for each flank cluster.

For each cluster FASTA from step 4, align all member sequences against the longest
member (used as backbone), then build a column-wise majority-vote consensus.
The consensus is anchored at the GFP junction end so it represents the sequence
extending away from GFP as far as the reads allow.

No external assembler is required. Alignment is done with minimap2 + pysam.

Dependencies
------------
    minimap2   (must be on PATH)
    samtools   (must be on PATH)
    pysam      (Python package)

Usage
-----
    python step5_assemble_flanks.py \\
        --cluster-dir  results/clusters/ \\
        --outdir       results/ \\
        [--threads 4] \\
        [--keep-intermediates]

Outputs (in --outdir)
---------------------
    consensus/left_cluster_N_consensus.fasta    Per-cluster consensus (checkpoint)
    consensus/right_cluster_N_consensus.fasta   Per-cluster consensus (checkpoint)
    consensus/all_flanks.fasta                  All consensuses combined (checkpoint)
    consensus/<cluster>_backbone.bam            BAM of reads aligned to backbone
                                                Only kept with --keep-intermediates
"""

import argparse
import os
import subprocess
import sys
import time
from collections import Counter
from glob import glob

import pysam


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def require_tool(name: str) -> None:
    if subprocess.run(["which", name], capture_output=True).returncode != 0:
        sys.exit(f"ERROR: '{name}' not found on PATH.")


def load_fasta_seqs(path: str) -> dict:
    seqs = {}
    current_id = None
    buf = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    seqs[current_id] = "".join(buf)
                current_id = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if current_id:
            seqs[current_id] = "".join(buf)
    return seqs


def pick_backbone(seqs: dict) -> tuple:
    """Return (id, seq) of the longest sequence in the cluster."""
    return max(seqs.items(), key=lambda kv: len(kv[1]))


def write_fasta(path: str, records: dict) -> None:
    with open(path, "w") as fh:
        for sid, seq in records.items():
            fh.write(f">{sid}\n{seq}\n")


def align_to_backbone(cluster_fasta: str, backbone_fasta: str,
                       bam_out: str, threads: int) -> None:
    """Align all sequences in cluster_fasta to backbone using minimap2, output sorted BAM."""
    sam_tmp = bam_out.replace(".bam", ".tmp.sam")
    cmd = [
        "minimap2",
        "-a",
        "-x", "map-ont",
        "--secondary=no",
        "-t", str(threads),
        backbone_fasta,
        cluster_fasta,
        "-o", sam_tmp,
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"ERROR in minimap2:\n{result.stderr}")

    sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", bam_out, sam_tmp]
    result2 = subprocess.run(sort_cmd, capture_output=True, text=True)
    if result2.returncode != 0:
        sys.exit(f"ERROR in samtools sort:\n{result2.stderr}")

    subprocess.run(["samtools", "index", bam_out], capture_output=True)
    os.remove(sam_tmp)


def pileup_consensus(bam_path: str, backbone_seq: str) -> str:
    """
    Build a majority-vote consensus from a BAM aligned to the backbone.
    Positions with no coverage keep the backbone base.
    """
    # Initialize with backbone bases
    consensus = list(backbone_seq)

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for pileup_col in bam.pileup(min_base_quality=0):
            pos = pileup_col.reference_pos
            if pos >= len(consensus):
                continue
            bases = []
            for pileup_read in pileup_col.pileups:
                if not pileup_read.is_del and not pileup_read.is_refskip:
                    b = pileup_read.alignment.query_sequence[pileup_read.query_position]
                    bases.append(b.upper())
            if bases:
                consensus[pos] = Counter(bases).most_common(1)[0][0]

    return "".join(consensus)


def build_consensus_for_cluster(cluster_fasta: str, cluster_id: str,
                                  consensus_dir: str, threads: int,
                                  keep_intermediates: bool) -> str|None:
    """
    Build and return consensus sequence for one cluster.
    Returns path to the written consensus FASTA.
    """
    seqs = load_fasta_seqs(cluster_fasta)
    n    = len(seqs)

    if n == 0:
        log(f"  {cluster_id}: empty cluster, skipping")
        return None

    if n == 1:
        # Single read - no alignment needed, use it directly
        rid, seq = next(iter(seqs.items()))
        log(f"  {cluster_id}: single read ({len(seq)} bp), using directly")
        out_path = os.path.join(consensus_dir, f"{cluster_id}_consensus.fasta")
        with open(out_path, "w") as fh:
            fh.write(f">{cluster_id}_consensus  n_reads={n}\n{seq}\n")
        return out_path

    # Pick backbone (longest read)
    bb_id, bb_seq = pick_backbone(seqs)
    log(f"  {cluster_id}: {n} reads, backbone={bb_id} ({len(bb_seq)} bp)")

    bb_fasta = os.path.join(consensus_dir, f"{cluster_id}_backbone.fasta")
    write_fasta(bb_fasta, {bb_id: bb_seq})

    bam_path = os.path.join(consensus_dir, f"{cluster_id}_backbone.bam")
    align_to_backbone(cluster_fasta, bb_fasta, bam_path, threads)

    consensus_seq = pileup_consensus(bam_path, bb_seq)

    out_path = os.path.join(consensus_dir, f"{cluster_id}_consensus.fasta")
    with open(out_path, "w") as fh:
        fh.write(f">{cluster_id}_consensus  n_reads={n}  backbone={bb_id}\n{consensus_seq}\n")

    log(f"    → consensus: {len(consensus_seq)} bp")

    # Cleanup
    os.remove(bb_fasta)
    if keep_intermediates:
        log(f"    Keeping BAM: {bam_path}")
    else:
        os.remove(bam_path)
        bai = bam_path + ".bai"
        if os.path.isfile(bai):
            os.remove(bai)

    return out_path


def parse_args():
    p = argparse.ArgumentParser(
        description="Build consensus sequences for each GFP flank cluster.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--cluster-dir", required=True,
                   help="Directory containing cluster FASTAs from step 4 (clusters/)")
    p.add_argument("--outdir",      required=True, help="Output directory")
    p.add_argument("--threads",     type=int, default=4)
    p.add_argument("--keep-intermediates", action="store_true",
                   help="Keep per-cluster backbone BAM files")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    for tool in ("minimap2", "samtools"):
        require_tool(tool)

    if not os.path.isdir(args.cluster_dir):
        sys.exit(f"ERROR: cluster directory not found: {args.cluster_dir}")

    consensus_dir = os.path.join(args.outdir, "consensus")
    os.makedirs(consensus_dir, exist_ok=True)

    all_flanks_path = os.path.join(consensus_dir, "all_flanks.fasta")
    if os.path.isfile(all_flanks_path):
        log(f"Checkpoint file already exists: {all_flanks_path}")
        log("Delete the consensus/ directory to rerun this step.")
        sys.exit(0)

    # Collect all cluster FASTAs from step 4
    cluster_fastas = sorted(
        glob(os.path.join(args.cluster_dir, "*_cluster_*.fasta"))
    )
    if not cluster_fastas:
        sys.exit(f"ERROR: No cluster FASTA files found in {args.cluster_dir}")

    log(f"Found {len(cluster_fastas)} cluster FASTA(s)")

    all_consensus = {}

    for fasta_path in cluster_fastas:
        cluster_id = os.path.basename(fasta_path).replace(".fasta", "")
        out_path   = build_consensus_for_cluster(
            fasta_path, cluster_id, consensus_dir,
            args.threads, args.keep_intermediates
        )
        if out_path:
            seqs = load_fasta_seqs(out_path)
            all_consensus.update(seqs)

    # Write combined FASTA
    with open(all_flanks_path, "w") as fh:
        for sid, seq in all_consensus.items():
            fh.write(f">{sid}\n{seq}\n")

    log(f"\n{len(all_consensus)} consensus sequence(s) written")
    log(f"Checkpoint: {all_flanks_path}")
    log("Done.")
