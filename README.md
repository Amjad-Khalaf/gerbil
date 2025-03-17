# GERBIL: Genome Binning into Haplotypes based on BUSCO Genes

<p align="center">
<img src="https://github.com/user-attachments/assets/0ba667c7-bd7d-4bc2-9ec1-8198a2d23224" width="300">
</p>

## About

<div align="justify">
  
Gerbil is a lightweight tool written in Python that employs a greedy algorithm to bin an unphased/unpurged genome into haplotype bins based on BUSCO genes. In detail, it iterates through contigs/scaffolds/chromosomes from largest to smallest. For each contig/scaffold/chromosome, it compares it each haplotype bin (starting with "haplotype 1"), and assesses how much BUSCO duplication adding this to contig to said haplotype bin would result in. If the added duplication does not exceed a given threshold, then the contig/scaffold/chromosome is accepted to the bin in question. Not sure about which duplication threshold to use? Don't worry - most of the time it doesn't matter. This is because most genomes are "even", meaning that the gene content is the roughly the same across haplotypes. The parameter `--hungry` will test multiple thresholds, and plots the results for all of them. This way, you can choose the best binning outcome. In any case, this is a useful approach to understand how uneven a genome is (i.e. whether haplotypes possess a lot of uniqueness in terms of BUSCO gene content) and whether there are between-haplotype rearrangements.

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
                 [--copy_number_histogram_colours COPY_NUMBER_HISTOGRAM_COLOURS]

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
  --copy_number_histogram_colours STRING
                        (optional) comma separated list of # colours to use in copy number histogram; if you're working with more than 4 bins, please provide your own list of the correct length (length = haplotype_number + 1)
```

</div>


## Output

<div align="justify">

Gerbil generates a summary text file called `gerbil_pseudohaplotypes.txt` or `{output_file_prefix}.txt` which summarises for the duplication threshold chosen, which contigs/scaffolds/chromosomes live in each haplotype, and what the extent of completeness/duplication is for each of those haplotypes. If you've run `--hungry`, then all the tested duplication threshold results will be found in this file. Below is an example of such a file:

```
Threshold: 0.1
Hap 1: 92.17% single, 0.67% duplicated, 10 contigs
Contigs in Hap 1 assembly:
  SUPER_1_Hap1
  SUPER_2_Hap1
  SUPER_3_Hap1
  SUPER_4_Hap1
  SUPER_5_Hap1
  SUPER_6_Hap1
  SUPER_7_Hap1
  SUPER_8_Hap1
  SUPER_9_Hap1
  SUPER_10_Hap1

Hap 2: 92.33% single, 0.5% duplicated, 11 contigs
Contigs in Hap 2 assembly:
  SUPER_1_Hap2
  SUPER_2_Hap2
  SUPER_3_Hap2
  SUPER_4_Hap2
  SUPER_5_Hap2
  SUPER_6_Hap2
  SUPER_7_Hap2
  SUPER_8_Hap2
  SUPER_9_Hap2
  SUPER_10_Hap3
  SUPER_11_Hap1
```

<br/>

Another text file produced by Gerbil is `{output_file_prefix}_{duplication_threshold}_haplotype_gene_sharing_table.txt`. This will be produced for every duplication threshold tested if you run `--hungry`. This is a tabular version of a Venn diagram showing how many genes are shared by different haplotype combinations. Below is an example of such a file:

```
Shared Between Haplotypes      | Count
----------------------------------------
hap1, hap2, hap3, hap4         |   511
hap4                           |     4
hap1, hap2, hap4               |     4
hap1, hap3, hap4               |     3
hap2                           |     3
hap3                           |     3
hap2, hap4                     |     2
hap1, hap2, hap3               |     2
hap1                           |     2
hap1, hap4                     |     1
hap1, hap2                     |     1
hap1, hap3                     |     1
hap2, hap3, hap4               |     1
hap2, hap3                     |     1
```

<br/>

A summary figure (in .png and .svg) is generated if you run `--hungry`, summarising how different duplication thresholds compare to one another (with the title `{output_file_prefix}`. In most cases (if you have a relatively even and uncollapsed genome), your figure will look something like the figure below. Genome assembly collapse will reduce the completeness of some of the haplotypes. For instance you may recover 2 relatively complete haplotypes and the rest will be incomplete. As for unevennes and between-haplotype rearrangements, you're likely to not be able to get the binning to work well enough to retrieve haplotypes with both pre-binning completeness and low duplication.

<img src="https://github.com/user-attachments/assets/10732242-16b2-43d9-a226-73631ae3a36c" width="1000">  

‎  

Another kind of figure generated (in .png and .svg) for the duplication threshold tested is `{output_file_prefix}_{duplication_threshold}_synteny_plot`. This will plot the largest 10 contigs in haplotype 1 with their BUSCO genes, and colour these genes in the other haplotypes by their positions in haplotype 1. This is useful to identify whether between-haplotype rearrangements have occured or not, and where genes unique to some haplotypes are located. For example:

<img src="https://github.com/user-attachments/assets/475cbb08-c9b8-4e3b-b399-84ba3d50e9f7" width="1300">

‎

The last figure generated by Gerbil (in .png and .svg), for the duplication threshold tested is `{output_file_prefix}_{duplication_threshold}_busco_copy_number_histogram`. It displays the number of BUSCO genes found in X haplotypes, along with their total copy number. For example:
<p align="center">
<img src="https://github.com/user-attachments/assets/26234cd9-ae1c-4c9a-b0ed-8864711b5911" width="500">
</p>
