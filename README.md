# GERBIL: Genome Binning into Haplotypes based on BUSCO Genes

<p align="center">
<img src="https://github.com/user-attachments/assets/0ba667c7-bd7d-4bc2-9ec1-8198a2d23224" width="300">
</p>

## About

<div align="justify">
  
Gerbil is a lightweight tool written in Python that employs a greedy algorithm to bin an unphased/unpurged genome into haplotype bins based on BUSCO genes. In detail, it iterates through contigs/scaffolds/chromosomes from largest to smallest. For each contig/scaffold/chromosome, it compares it each haplotype bin (starting with "haplotype 1"), and assesses how much BUSCO duplication adding this to contig to said haplotype bin would result in. If the added duplication does not exceed a given threshold, then the contig/scaffold/chromosome is accepted to the bin in question. Not sure about which duplication threshold to use? Don't worry - most of the time it doesn't matter. This is because most genomes are "even", meaning that the gene content is the roughly the same across haplotypes. The parameter `--hungry` will test multiple thresholds, and plots the results for all of them. This way, you can choose the best binning outcome.

</div>

## Installation

<div align="justify">

Installation is simple and straightforward, you need an environment with Python 3 and the following dependencies only:

```
import argparse
import sys
import numpy as np
import matplotlib
import collections
```

As for running gerbil, all you need is the `gerbil.py` script in this repository.

</div>

## Quick - How do I use it?!

<div align="justify">
  
The simplest and most recommended approach is to use the parameter `--hungry` with your run.

```
python gerbil.py [-h] --index_file $SAMTOOLS_FAI_FILE --busco_file $BUSCO_FULL_TABLE_TSV

```

For the full range of options, see:

```
python gerbil.py [-h] --index_file INDEX_FILE --busco_file BUSCO_FILE
                 --haplotype_number HAPLOTYPE_NUMBER
                 [--duplication_threshold DUPLICATION_THRESHOLD] [--hungry]
                 [--output_file_prefix OUTPUT_FILE_PREFIX]
                 [--number_of_contigs_to_plot NUMBER_OF_CONTIGS_TO_PLOT]
                 [--synteny_plot_colours SYNTENY_PLOT_COLOURS]

options:
  -h, --help            show this help message and exit
  --index_file FILE
                        samtools .fai file of your fasta
  --busco_file FILE
                        BUSCO full table file of your fasta
  --haplotype_number INT
                        Number of haplotype bins to generate
  --duplication_threshold FLOAT
                        Duplication threshold (0-1) for binning
  --hungry              Test multiple duplication thresholds (0.1 to 1.0)
  --output_file_prefix STRING
                        Output file prefix (default: gerbil_pseudohaplotypes)
  --number_of_contigs_to_plot INT
                        (optional) number of haplotype 1 contigs/scaffolds/chromosomes to plot in synteny plots
  --synteny_plot_colours STRING
                        (optional) comma separated list of # colours to use in synteny plot; if you choose to plot more than 10 contigs, please provide your own list of the correct length
```

</div>

## Output


