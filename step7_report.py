#!/usr/bin/env python3

"""
step7_report.py - Generate an HTML summary report of GFP insertion sites.

Reads the insertion_sites.tsv and all consensus FASTA files produced by previous
steps and produces a self-contained HTML report showing:
  - Pipeline parameter summary
  - Table of insertion sites with coordinates, strand, and supporting read counts
  - Per-site flank consensus sequences (expandable)
  - Left/right cluster pairing where both sides map to the same site

Usage
-----
    python step7_report.py \\
        --tsv        results/insertion_sites.tsv \\
        --consensus  results/consensus/ \\
        --outdir     results/ \\
        [--sample-name "My Sample"]
"""

import argparse
import os
import sys
import time
from collections import defaultdict


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def load_tsv(path: str) -> list:
    rows = []
    with open(path) as fh:
        headers = fh.readline().strip().split("\t")
        for line in fh:
            parts = line.strip().split("\t")
            rows.append(dict(zip(headers, parts)))
    return rows


def load_consensus_fastas(consensus_dir: str) -> dict:
    """Return {cluster_id: sequence} for all *_consensus.fasta files."""
    seqs = {}
    for fname in os.listdir(consensus_dir):
        if not fname.endswith("_consensus.fasta"):
            continue
        fpath = os.path.join(consensus_dir, fname)
        current_id = None
        buf = []
        with open(fpath) as fh:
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


def wrap_seq(seq: str, width: int = 80) -> str:
    return "<br>".join(seq[i:i+width] for i in range(0, len(seq), width))


def build_html(rows: list, consensus_seqs: dict, sample_name: str) -> str:
    # Group rows by site_id
    sites = defaultdict(list)
    for row in rows:
        sites[row["site_id"]].append(row)

    now = time.strftime("%Y-%m-%d %H:%M:%S")

    site_rows_html = ""
    for site_id in sorted(sites.keys()):
        hits = sites[site_id]
        chrom    = hits[0]["chrom"]
        pos_min  = min(int(h["start_0based"]) for h in hits)
        pos_max  = max(int(h["end"])          for h in hits)
        strand   = hits[0]["strand"]
        n_reads  = sum(int(h["n_reads"]) for h in hits)
        sides    = ", ".join(sorted({h["side"] for h in hits}))
        clusters = ", ".join(sorted({h["cluster_id"] for h in hits}))

        # Consensus sequences for this site
        seq_blocks = ""
        for h in hits:
            cid = h["cluster_id"]
            seq = consensus_seqs.get(cid, "")
            if seq:
                seq_blocks += f"""
                <div class="seq-block">
                  <div class="seq-label">{cid} ({h['side']} flank, {len(seq)} bp)</div>
                  <div class="seq-mono">{wrap_seq(seq)}</div>
                </div>"""

        detail_id = f"detail_{site_id}"
        site_rows_html += f"""
        <tr>
          <td><strong>{site_id}</strong></td>
          <td>{chrom}</td>
          <td>{pos_min:,}–{pos_max:,}</td>
          <td>{strand}</td>
          <td>{sides}</td>
          <td>{n_reads}</td>
          <td>
            <button class="toggle-btn" onclick="toggle('{detail_id}')">Show sequences ▾</button>
            <div id="{detail_id}" class="detail-block" style="display:none">
              {seq_blocks}
            </div>
          </td>
        </tr>"""

    n_sites = len(sites)

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <title>GFP Insertion Report - {sample_name}</title>
  <style>
    * {{ box-sizing: border-box; margin: 0; padding: 0; }}
    body {{
      font-family: 'Segoe UI', Arial, sans-serif;
      background: #f4f6f9;
      color: #222;
      padding: 2rem;
    }}
    h1 {{ font-size: 1.6rem; color: #1a3a5c; margin-bottom: 0.3rem; }}
    .subtitle {{ color: #555; font-size: 0.9rem; margin-bottom: 2rem; }}
    .card {{
      background: white;
      border-radius: 8px;
      box-shadow: 0 1px 4px rgba(0,0,0,0.1);
      padding: 1.5rem;
      margin-bottom: 1.5rem;
    }}
    .card h2 {{ font-size: 1.1rem; color: #1a3a5c; margin-bottom: 1rem; }}
    .stat-row {{ display: flex; gap: 2rem; flex-wrap: wrap; }}
    .stat {{
      background: #eef3fa;
      border-radius: 6px;
      padding: 0.8rem 1.2rem;
      text-align: center;
      min-width: 120px;
    }}
    .stat .val {{ font-size: 2rem; font-weight: bold; color: #1a3a5c; }}
    .stat .lbl {{ font-size: 0.8rem; color: #555; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 0.9rem; }}
    th {{
      background: #1a3a5c;
      color: white;
      padding: 0.6rem 0.8rem;
      text-align: left;
    }}
    td {{ padding: 0.6rem 0.8rem; border-bottom: 1px solid #e0e6ef; vertical-align: top; }}
    tr:hover td {{ background: #f0f5ff; }}
    .toggle-btn {{
      background: #1a3a5c;
      color: white;
      border: none;
      padding: 0.3rem 0.7rem;
      border-radius: 4px;
      cursor: pointer;
      font-size: 0.8rem;
    }}
    .toggle-btn:hover {{ background: #2a5a8c; }}
    .detail-block {{ margin-top: 0.8rem; }}
    .seq-block {{ margin-top: 0.6rem; }}
    .seq-label {{
      font-size: 0.8rem;
      font-weight: bold;
      color: #1a3a5c;
      margin-bottom: 0.2rem;
    }}
    .seq-mono {{
      font-family: 'Courier New', monospace;
      font-size: 0.75rem;
      background: #f4f6f9;
      border: 1px solid #d0d8e8;
      border-radius: 4px;
      padding: 0.5rem;
      word-break: break-all;
      line-height: 1.5;
      max-height: 200px;
      overflow-y: auto;
    }}
    footer {{ font-size: 0.8rem; color: #888; margin-top: 2rem; }}
  </style>
</head>
<body>
  <h1>GFP Insertion Site Report</h1>
  <div class="subtitle">Sample: {sample_name} &nbsp;·&nbsp; Generated: {now}</div>

  <div class="card">
    <h2>Summary</h2>
    <div class="stat-row">
      <div class="stat">
        <div class="val">{n_sites}</div>
        <div class="lbl">Insertion Sites</div>
      </div>
      <div class="stat">
        <div class="val">{len([r for r in rows if r['side']=='left'])}</div>
        <div class="lbl">Left-flank Clusters</div>
      </div>
      <div class="stat">
        <div class="val">{len([r for r in rows if r['side']=='right'])}</div>
        <div class="lbl">Right-flank Clusters</div>
      </div>
      <div class="stat">
        <div class="val">{sum(int(r['n_reads']) for r in rows):,}</div>
        <div class="lbl">Total Supporting Reads</div>
      </div>
    </div>
  </div>

  <div class="card">
    <h2>Insertion Sites</h2>
    <table>
      <thead>
        <tr>
          <th>Site</th>
          <th>Chromosome</th>
          <th>Coordinates (0-based)</th>
          <th>Strand</th>
          <th>Flank sides</th>
          <th>Supporting reads</th>
          <th>Sequences</th>
        </tr>
      </thead>
      <tbody>
        {site_rows_html}
      </tbody>
    </table>
  </div>

  <footer>GFP Insertion Finder Pipeline &nbsp;·&nbsp; {now}</footer>

  <script>
    function toggle(id) {{
      const el = document.getElementById(id);
      const btn = el.previousElementSibling;
      if (el.style.display === 'none') {{
        el.style.display = 'block';
        btn.textContent = 'Hide sequences ▴';
      }} else {{
        el.style.display = 'none';
        btn.textContent = 'Show sequences ▾';
      }}
    }}
  </script>
</body>
</html>"""
    return html


def parse_args():
    p = argparse.ArgumentParser(
        description="Generate HTML summary report of GFP insertion sites.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--tsv",         required=True,
                   help="insertion_sites.tsv from step 6")
    p.add_argument("--consensus",   required=True,
                   help="Directory containing *_consensus.fasta files from step 5")
    p.add_argument("--outdir",      required=True, help="Output directory")
    p.add_argument("--sample-name", default="Unknown Sample",
                   help="Sample name shown in the report header")
    return p.parse_args()


if __name__ == "__main__":
    args = parse_args()

    for f in (args.tsv,):
        if not os.path.isfile(f):
            sys.exit(f"ERROR: File not found: {f}")
    if not os.path.isdir(args.consensus):
        sys.exit(f"ERROR: Consensus directory not found: {args.consensus}")

    os.makedirs(args.outdir, exist_ok=True)
    out_html = os.path.join(args.outdir, "report.html")

    if os.path.isfile(out_html):
        log(f"Report already exists: {out_html}")
        log("Delete it to regenerate.")
        sys.exit(0)

    log("Loading insertion sites …")
    rows = load_tsv(args.tsv)
    log(f"  {len(rows)} rows loaded")

    log("Loading consensus sequences …")
    seqs = load_consensus_fastas(args.consensus)
    log(f"  {len(seqs)} consensus sequence(s) loaded")

    log("Building HTML report …")
    html = build_html(rows, seqs, args.sample_name)

    with open(out_html, "w") as fh:
        fh.write(html)

    log(f"Report written: {out_html}")
