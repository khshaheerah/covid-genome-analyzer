# COVID-19 Genome Variant Analyzer

A Python-based bioinformatics tool for analyzing SARS-CoV-2 genome sequences and identifying variants.

## Features

- Load and parse FASTA sequence files with metadata
- Calculate sequence statistics (GC content, length, etc.)
- Detect variants by comparing to reference genome
- Identify lineage-specific mutations
- Generate visualizations of genomic data
- Export results to CSV for further analysis

## Installation

1. Clone the repository:
```bash
git clone https://github.com/yourusername/covid-genome-analyzer.git
cd covid-genome-analyzer

## Command Usage

1. Basic commands
# Show help
dna-toolkit --help

# Show help for specific command
dna-toolkit stats --help
dna-toolkit gc --help
dna-toolkit translate --help

2. Command 1: Calculate Statistics (stats)
Analyze DNA sequences from FASTA files.

# Basic statistics (prints to console)
dna-toolkit stats --input sample.fasta

# Export to CSV format
dna-toolkit stats --input sample.fasta --format csv --output stats.csv

# Export to JSON format
dna-toolkit stats --input sample.fasta --format json --output stats.json

Example:
Input format: FASTA file with one or more sequences
>sequence_name
ATCGATCGATCG...
>another_sequence
GCTAGCTAGCTA...

Output:
==================================================
Sequence: BRCA1_human_sample
==================================================
Length              : 1024
GC Content          : 42.15%
AT Content          : 57.85%
GC Skew             : 0.0234
Molecular Weight    : 315423.56 g/mol
Melting Temp        : 85.32°C

Nucleotide Counts:
  A: 312
  T: 280
  G: 218
  C: 214
==================================================

..coming up soon.
