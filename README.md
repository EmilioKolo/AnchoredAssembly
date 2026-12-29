# AnchoredAssembly
 Scripts to assemble a reference sequence from fastq reads and trying to extend the sequence.

## Dependencies (must be on PATH)
- minimap2
- samtools

## Python packages
- pysam
- biopython

## Usage
Example run
```bash
python run_pipeline.py \\
    --fastq            run1.fastq run2.fastq \\
    --insert-ref       insert_reference.fasta \\
    --chromosome       chromosome.fasta \\
    --outdir           results/ \\
    [--genome          full_genome.fasta] \\
    [--sample-name     "My Sample"] \\
    [--insert-len      720] \\
    [--min-insert-cov  0.5] \\
    [--min-flank       50] \\
    [--min-identity    0.80] \\
    [--min-overlap     100] \\
    [--window          200] \\
    [--threads         4] \\
    [--keep-intermediates] \\
    [--start-from-step 1]
```

## Checkpoint behaviour

Each step writes a checkpoint file. If that file already exists, the step is skipped automatically. To rerun a specific step, delete its checkpoint file and either run the step script directly or rerun this wrapper.

Use --start-from-step N to skip directly to step N (steps 1..N-1 must already have their checkpoint files present).
