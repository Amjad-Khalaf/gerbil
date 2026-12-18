## Changelog

All notable changes to gerbil are documented in this file.

[2.0.0]
Version 2 introduces a substantial architectural redesign of gerbil, as highlighted in the Mermaid flowchart in the README.md. Gerbil now implements a modular structure, with automated testing and quality checks.

## Changed
- Software architecture.
- BUSCO duplication is now "global" BUSCO duplication. Previously, gerbil used to assess BUSCO duplication for a pseudohaplotype by looking at the pseudohaplotype itself only (e.g. if pseudohaplotype X has 10 genes, 5 of which are duplicated, duplication was counted as 50%). Now, duplication is assessed against the total number of BUSCOs in the assembly (e.g. if the assembly has 100 genes, pseudohaplotype 1 would have 5% duplication at that point in the process). The same is true for BUSCO-single copy scores.
- Figure and output file formats and names.
- Only a maximum of 10 contigs can now be plotted in the allsorts plots (the user can no longer control this).
- The --hungry parameter no longer generates allsorts and busco_sharing plots for every threshold tested.
- Parameter names have changed slightly.

## Removed
- The comparison plot from the --hungry parameter no longer displays the possible maximum BUSCO score.

## Breaking changes
Version 2 implements a global BUSCO duplication and completeness score. This means that results will be substantially different for the same genome and the same duplication threshold when comparing earlier versions.

[1.0.0]
Previous standalone implementation of gerbil.