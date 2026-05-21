#!/usr/bin/env python3
"""
step6_map_to_genome.py - Map flank consensus sequences to the chromosome/genome.

Aligns the assembled flank consensuses from step 5 against the chromosome (and
optionally the full genome) using minimap2. The alignment position of each flank
gives the genomic coordinate of the GFP insertion boundary.

A left-flank consensus aligns just upstream of the GFP insertion site.
A right-flank consensus aligns just downstream.

Pairs of left/right clusters from the same locus will map to adjacent positions.
The script groups hits within a configurable coordinate window to call distinct sites.

Dependencies
------------
    minimap2   (must be on PATH)
    samtools   (must be on PATH)
    pysam      (Python package)

Usage
-----
    python step6_map_to_genome.py \\
        --all-flanks   results/consensus/all_flanks.fasta \\
        --chromosome   chromosome.fasta \\
        --outdir       results/ \\
        [--genome      full_genome.fasta] \\
        [--gfp-len     720] \\
        [--window      200] \\
        [--threads     4] \\
        [--keep-intermediates]

Outputs (in --outdir)
---------------------
    flanks_to_genome.sorted.bam    BAM of flanks aligned to chromosome (checkpoint)
    flanks_to_genome.sorted.bam.bai
    insertion_sites.tsv            Per-site summary table              (checkpoint)
    insertion_sites.bed            BED file for genome browsers        (checkpoint)
    flanks_to_genome.sam           Only kept with --keep-intermediates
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
        sys.exit(f"ERROR: '{name}' not found on PATH.")


def run_minimap2(reference: str, query: str, sam_out: str, threads: int) -> None:
    cmd = [
        "minimap2",
        "-a",
        "-x", "map-ont",
        "--secondary=no",
        "-t", str(threads),
        reference,
        query,
        "-o", sam_out,
    ]
    log(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"ERROR in minimap2:\n{result.stderr}")


def sort_and_index(sam_path: str, bam_path: str, threads: int) -> None:
    subprocess.run(
        ["samtools", "sort", "-@", str(threads), "-o", bam_path, sam_path],
        check=True, capture_output=True,
    )
    subprocess.run(["samtools", "index", bam_path], check=True, capture_output=True)


def parse_alignments(bam_path: str) -> list:
    """
    Return list of dicts with alignment info for each mapped flank consensus.
    Each dict: cluster_id, side, chrom, start, end, strand, mapq, n_reads
    """
    hits = []
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam:
            if read.is_unmapped:
                continue
            cid   = str(read.query_name)           # e.g. "left_cluster_1_consensus"
            parts = cid.split("_")
            side  = parts[0] if parts[0] in ("left", "right") else "unknown"

            # Extract n_reads from the query name tags if present
            n_reads = 1
            for tag in str(read.query_name).split():
                if tag.startswith("n_reads="):
                    try:
                        n_reads = int(tag.split("=")[1])
                    except ValueError:
                        pass

            hits.append({
                "cluster_id": cid,
                "side":       side,
                "chrom":      read.reference_name,
                "start":      read.reference_start,   # 0-based
                "end":        read.reference_end,
                "strand":     "-" if read.is_reverse else "+",
                "mapq":       read.mapping_quality,
                "n_reads":    n_reads,
            })
    return hits


def group_into_sites(hits: list, window: int) -> list:
    """
    Group alignment hits into insertion sites: hits on the same chromosome
    within `window` bp of each other are considered the same site.
    Returns list of sites, each a list of hit dicts.
    """
    # Sort by chromosome then position
    hits_sorted = sorted(hits, key=lambda h: (h["chrom"], h["start"]))
    sites = []
    for hit in hits_sorted:
        placed = False
        for site in sites:
            rep = site[0]
            if (rep["chrom"] == hit["chrom"] and
                    abs(hit["start"] - rep["start"]) <= window):
                site.append(hit)
                placed = True
                break
        if not placed:
            sites.append([hit])
    return sites


def parse_args():
    p = argparse.ArgumentParser(
        description="Map GFP flank consensuses to the chromosome to find insertion coordinates.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--all-flanks",  required=True,
                   help="all_flanks.fasta from step 5")
    p.add_argument("--chromosome",  required=True,
                   help="Chromosome FASTA (primary reference for mapping)")
    p.add_argument("--genome",      default=None,
                   help="Full genome FASTA (optional; used if chromosome mapping fails)")
    p.add_argument("--outdir",      required=True, help="Output directory")
    p.add_argument("--gfp-len",     type=int, default=720,
                   help="Length of GFP insert (bp); used to annotate insertion span in BED")
    p.add_argument("--window",      type=int, default=200,
                   help="Coordinate window (bp) to group left/right hits into one site")
    p.add_argument("--threads",     type=int, default=4)
    p.add_argument("--keep-intermediates", action="store_true",
                   help="Keep the raw SAM file")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    for tool in ("minimap2", "samtools"):
        require_tool(tool)

    for f in (args.all_flanks, args.chromosome):
        if not os.path.isfile(f):
            sys.exit(f"ERROR: File not found: {f}")

    os.makedirs(args.outdir, exist_ok=True)

    sam_path  = os.path.join(args.outdir, "flanks_to_genome.sam")
    bam_path  = os.path.join(args.outdir, "flanks_to_genome.sorted.bam")
    tsv_path  = os.path.join(args.outdir, "insertion_sites.tsv")
    bed_path  = os.path.join(args.outdir, "insertion_sites.bed")

    if os.path.isfile(bam_path) and os.path.isfile(tsv_path):
        log("Checkpoint files already exist: flanks_to_genome.sorted.bam, insertion_sites.tsv")
        log("Delete them to rerun this step.")
        sys.exit(0)

    # ── Align to chromosome ──────────────────────────────────────────────────
    log("Aligning flank consensuses to chromosome …")
    run_minimap2(args.chromosome, args.all_flanks, sam_path, args.threads)
    sort_and_index(sam_path, bam_path, args.threads)

    hits = parse_alignments(bam_path)
    log(f"  {len(hits)} flank consensus(es) mapped to chromosome")

    # ── Optionally also check full genome ────────────────────────────────────
    if args.genome and args.genome != args.chromosome:
        genome_sam = os.path.join(args.outdir, "flanks_to_fullgenome.sam")
        genome_bam = os.path.join(args.outdir, "flanks_to_fullgenome.sorted.bam")
        log("Aligning to full genome as well …")
        run_minimap2(args.genome, args.all_flanks, genome_sam, args.threads)
        sort_and_index(genome_sam, genome_bam, args.threads)
        genome_hits = parse_alignments(genome_bam)
        log(f"  {len(genome_hits)} flank consensus(es) mapped to full genome")
        if not args.keep_intermediates:
            os.remove(genome_sam)
        # Merge: add genome hits that mapped to a different chromosome
        chrom_ids = {h["cluster_id"] for h in hits}
        extra = [h for h in genome_hits if h["cluster_id"] not in chrom_ids]
        if extra:
            log(f"  {len(extra)} additional hit(s) found only in full genome")
            hits.extend(extra)

    # ── Group into insertion sites ────────────────────────────────────────────
    sites = group_into_sites(hits, args.window)
    log(f"\n{len(sites)} distinct insertion site(s) identified")

    # ── Write TSV ─────────────────────────────────────────────────────────────
    with open(tsv_path, "w") as tsv:
        tsv.write("site_id\tcluster_id\tside\tchrom\tstart_0based\tend\tstrand\tmapq\tn_reads\n")
        for i, site in enumerate(sites, 1):
            for hit in site:
                tsv.write(
                    f"site_{i}\t{hit['cluster_id']}\t{hit['side']}\t{hit['chrom']}\t"
                    f"{hit['start']}\t{hit['end']}\t{hit['strand']}\t"
                    f"{hit['mapq']}\t{hit['n_reads']}\n"
                )

    # ── Write BED ─────────────────────────────────────────────────────────────
    with open(bed_path, "w") as bed:
        for i, site in enumerate(sites, 1):
            # Use the leftmost hit position as the site anchor
            anchor = min(site, key=lambda h: h["start"])
            gfp_start = anchor["start"]
            gfp_end   = gfp_start + args.gfp_len
            bed.write(
                f"{anchor['chrom']}\t{gfp_start}\t{gfp_end}\t"
                f"GFP_site_{i}\t{anchor['mapq']}\t{anchor['strand']}\n"
            )

    if args.keep_intermediates:
        log(f"Kept intermediate SAM: {sam_path}")
    else:
        os.remove(sam_path)

    log(f"\nOutputs:")
    log(f"  {bam_path}")
    log(f"  {tsv_path}")
    log(f"  {bed_path}")

    log(f"\n{'='*60}")
    log(f"INSERTION SITES SUMMARY ({len(sites)} site(s))")
    log(f"{'='*60}")
    for i, site in enumerate(sites, 1):
        sides    = {h["side"] for h in site}
        reads    = sum(h["n_reads"] for h in site)
        chroms   = {h["chrom"] for h in site}
        pos_min  = min(h["start"] for h in site)
        pos_max  = max(h["end"]   for h in site)
        log(f"  Site {i}: {', '.join(chroms)}:{pos_min}-{pos_max}  "
            f"sides={','.join(sides)}  supporting_reads={reads}")
    log(f"{'='*60}")
