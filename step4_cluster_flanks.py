#!/usr/bin/env python3

"""
step4_cluster_flanks.py - Cluster left and right flank sequences by similarity.

Uses minimap2 in all-vs-all overlap mode to compute pairwise similarities between
flank sequences, then applies single-linkage clustering. Each resulting cluster
represents one candidate GFP insertion locus.

Left and right flanks are clustered independently.

Dependencies
------------
    minimap2   (must be on PATH)
    pysam      (Python package)

Usage
-----
    python step4_cluster_flanks.py \\
        --left-flanks   results/left_flanks.fasta \\
        --right-flanks  results/right_flanks.fasta \\
        --outdir        results/ \\
        [--min-identity 0.80] \\
        [--min-overlap  100] \\
        [--threads 4] \\
        [--keep-intermediates]

Outputs (in --outdir)
---------------------
    clusters/left_cluster_1.fasta    One FASTA per left-flank cluster  (checkpoint)
    clusters/right_cluster_1.fasta   One FASTA per right-flank cluster (checkpoint)
    clusters/cluster_membership.tsv  Read → cluster assignment          (checkpoint)
    clusters/left_overlaps.paf       Raw minimap2 overlaps for left flanks
    clusters/right_overlaps.paf      Raw minimap2 overlaps for right flanks
                                     PAF files only kept with --keep-intermediates
"""

import argparse
import os
import subprocess
import sys
import time
from collections import defaultdict


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def require_tool(name: str) -> None:
    if subprocess.run(["which", name], capture_output=True).returncode != 0:
        sys.exit(f"ERROR: '{name}' not found on PATH.")


def run_minimap2_overlap(fasta: str, paf_out: str, threads: int) -> None:
    """Run minimap2 in all-vs-all overlap mode, output PAF."""
    cmd = [
        "minimap2",
        "-x", "ava-ont",        # all-vs-all Nanopore overlap preset
        "--no-long-join",
        "-t", str(threads),
        fasta, fasta,
    ]
    log(f"Running minimap2 overlap: {' '.join(cmd)}")
    with open(paf_out, "w") as out_fh:
        result = subprocess.run(cmd, stdout=out_fh, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        sys.exit(f"ERROR in minimap2:\n{result.stderr}")


def parse_paf(paf_path: str, min_identity: float, min_overlap: int) -> dict:
    """
    Parse PAF file and return adjacency dict: {read_id: set of overlapping read_ids}
    filtering by identity and overlap length.
    """
    adj = defaultdict(set)
    with open(paf_path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 12:
                continue
            q_name    = parts[0]
            t_name    = parts[5]
            if q_name == t_name:
                continue
            n_matches = int(parts[9])
            aln_len   = int(parts[10])
            if aln_len == 0:
                continue
            identity  = n_matches / aln_len
            overlap   = min(int(parts[1]), aln_len)  # use alignment length as proxy
            if identity >= min_identity and aln_len >= min_overlap:
                adj[q_name].add(t_name)
                adj[t_name].add(q_name)
    return adj


def load_fasta_ids(fasta_path: str) -> list:
    """Return list of sequence IDs in a FASTA file."""
    ids = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0].strip())
    return ids


def load_fasta_seqs(fasta_path: str) -> dict:
    """Return {id: sequence} dict from a FASTA file."""
    seqs = {}
    current_id = None
    current_seq = []
    with open(fasta_path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    seqs[current_id] = "".join(current_seq)
                current_id  = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
        if current_id:
            seqs[current_id] = "".join(current_seq)
    return seqs


def single_linkage_cluster(all_ids: list, adj: dict) -> list:
    """
    Single-linkage clustering using union-find.
    Returns list of clusters, each a list of read IDs.
    """
    parent = {rid: rid for rid in all_ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        parent[find(x)] = find(y)

    for rid, neighbors in adj.items():
        for nb in neighbors:
            if nb in parent:
                union(rid, nb)

    clusters = defaultdict(list)
    for rid in all_ids:
        clusters[find(rid)].append(rid)

    return list(clusters.values())


def write_clusters(clusters: list, seqs: dict, outdir: str, side: str) -> list:
    """
    Write one FASTA per cluster. Returns list of (cluster_id, fasta_path, n_reads).
    Clusters are sorted descending by size.
    """
    clusters_sorted = sorted(clusters, key=len, reverse=True)
    written = []
    for i, members in enumerate(clusters_sorted, 1):
        cluster_id = f"{side}_cluster_{i}"
        fasta_path = os.path.join(outdir, f"{cluster_id}.fasta")
        with open(fasta_path, "w") as fh:
            for rid in members:
                seq = seqs.get(rid, "")
                if seq:
                    fh.write(f">{rid}\n{seq}\n")
        written.append((cluster_id, fasta_path, len(members)))
        log(f"  {cluster_id}: {len(members)} reads → {fasta_path}")
    return written


def cluster_side(fasta_path: str, paf_path: str, outdir: str, side: str,
                 min_identity: float, min_overlap: int, threads: int,
                 keep_intermediates: bool) -> list:
    """Full clustering workflow for one side. Returns cluster info list."""
    log(f"\n── Clustering {side} flanks ──")

    run_minimap2_overlap(fasta_path, paf_path, threads)

    all_ids = load_fasta_ids(fasta_path)
    seqs    = load_fasta_seqs(fasta_path)
    log(f"  {len(all_ids):,} sequences to cluster")

    adj = parse_paf(paf_path, min_identity, min_overlap)
    log(f"  Overlap graph: {len(adj):,} nodes with at least one edge")

    clusters = single_linkage_cluster(all_ids, adj)
    log(f"  {len(clusters)} cluster(s) found")

    cluster_info = write_clusters(clusters, seqs, outdir, side)

    if not keep_intermediates:
        os.remove(paf_path)
        log(f"  Removed {paf_path} (use --keep-intermediates to retain PAF files)")

    return cluster_info


def parse_args():
    p = argparse.ArgumentParser(
        description="Cluster GFP flank sequences by similarity (one cluster = one insertion locus).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--left-flanks",  required=True, help="left_flanks.fasta from step 3")
    p.add_argument("--right-flanks", required=True, help="right_flanks.fasta from step 3")
    p.add_argument("--outdir",       required=True, help="Output directory")
    p.add_argument("--min-identity", type=float, default=0.80,
                   help="Minimum alignment identity to link two sequences in the same cluster")
    p.add_argument("--min-overlap",  type=int, default=100,
                   help="Minimum alignment length (bp) to consider two sequences overlapping")
    p.add_argument("--threads",      type=int, default=4)
    p.add_argument("--keep-intermediates", action="store_true",
                   help="Keep raw PAF overlap files from minimap2")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    require_tool("minimap2")

    for f in (args.left_flanks, args.right_flanks):
        if not os.path.isfile(f):
            sys.exit(f"ERROR: File not found: {f}")

    cluster_dir = os.path.join(args.outdir, "clusters")
    os.makedirs(cluster_dir, exist_ok=True)

    membership_tsv = os.path.join(cluster_dir, "cluster_membership.tsv")
    if os.path.isfile(membership_tsv):
        log(f"Checkpoint file already exists: {membership_tsv}")
        log("Delete the clusters/ directory to rerun this step.")
        sys.exit(0)

    left_paf  = os.path.join(cluster_dir, "left_overlaps.paf")
    right_paf = os.path.join(cluster_dir, "right_overlaps.paf")

    left_info  = cluster_side(args.left_flanks,  left_paf,  cluster_dir, "left",
                               args.min_identity, args.min_overlap,
                               args.threads, args.keep_intermediates)

    right_info = cluster_side(args.right_flanks, right_paf, cluster_dir, "right",
                               args.min_identity, args.min_overlap,
                               args.threads, args.keep_intermediates)

    # ── Write membership TSV ─────────────────────────────────────────────────
    with open(membership_tsv, "w") as fh:
        fh.write("cluster_id\tside\tread_id\tnum_reads_in_cluster\n")
        for cluster_id, fasta_path, n in left_info + right_info:
            side = cluster_id.split("_")[0]
            seqs = load_fasta_seqs(fasta_path)
            for rid in seqs:
                fh.write(f"{cluster_id}\t{side}\t{rid}\t{n}\n")

    log(f"\nCluster membership: {membership_tsv}")
    log(f"Left  clusters: {len(left_info)}")
    log(f"Right clusters: {len(right_info)}")
    log("Done.")
