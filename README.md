# Staphylococcus phylogeny based on MLST

Pipeline for typing *Staphylococcus* genomes using Multilocus Sequence Typing (MLST) and constructing a phylogenetic tree based on the identified allelic profiles using the neighbour-joining (NJ) method.

The project contains two independent implementations of the same analysis:

- Snakemake
- Nextflow

Project carried out as part of the course Computational Pipelines in Bioinformatics, 2026/27.

**Authors:** Agata Zając, Karina Dal, Hanna Milnikel

## Table of contents

- [Overview](#overview)
- [Repository structure](#repository-structure)
- [Testing the analysis](#testing-the-analysis)
- [Results and visualization](#results-and-visualization)
- [Comparison with the literature](#comparison-with-the-literature)

## Overview

The analysis uses MLST to type *Staphylococcus* genomes and construct an NJ phylogenetic tree based on their allelic profiles.

For each genome, the pipeline:

1. searches for fragments of the seven MLST loci using `blastn`,
2. retains full-length, gapless hits covering 100% of the query sequence,
3. identifies the allele of each locus,
4. assigns a sequence type (ST),
5. combines the results for all analysed genomes,
6. selects one concatenated MLST sequence for each ST,
7. constructs and visualizes an NJ phylogenetic tree.

The analysis includes seven MLST loci: `arcC`, `aroE`, `glpF`, `gmk`, `pta`, `tpi` and `yqiL`.

Both implementations perform the same analysis. The workflow-specific README files provide details about the requirements, input data, configuration and execution of each implementation.

## Repository structure

```text
.
├── Snakemake/       # Snakemake implementation
├── Nextflow/        # Nextflow implementation
├── .gitignore
└── README.md
```

Input data are not stored in the repository. Instructions for obtaining the required data are provided in the README of each implementation.

## Testing the analysis

The pipeline was tested on 349 *Staphylococcus aureus* genomes from Gordon et al. (2017).

The analysis included the identification of the seven MLST loci, allele assignment, sequence type determination and construction of an NJ phylogenetic tree.

## Results and visualization

The analysis identified eight sequence types:

- ST-8
- ST-22
- ST-30
- ST-88
- ST-228
- ST-772
- ST-2021
- ST-2434

Eight unique concatenated MLST sequences were obtained, one for each identified ST.

The resulting phylogenetic tree is available in Newick format as `tree.newick`. A graphical representation of the tree, accompanied by a horizontal histogram showing the number of genomes assigned to each ST, is available as `tree.png`.

## Comparison with the literature

The results were compared with the data reported by Gordon et al. (2017). Table 1 of that publication describes 20 *Staphylococcus aureus* outbreaks, including their clonal complexes and sequence types.

All sequence types identified in the analysed dataset were also reported by Gordon et al. (2017), which is consistent with the MLST typing results presented in the publication.

In the study by Gordon et al. (2017), ST-8 was the most abundant type, with 204 cases across outbreaks D and G. ST-22 (58 cases), ST-228 (50 cases) and ST-30 (35 cases) were also relatively common, while the remaining types were represented by fewer cases.

The generated phylogenetic tree illustrates relationships between the identified sequence types based on their concatenated MLST sequences. ST-22 and ST-30 form a sister pair, as do ST-2434 and ST-772. ST-8 and ST-2021 also form a sister pair, while ST-228 and ST-88 occupy separate positions in the remaining part of the tree.

Overall, the analysis identifies the sequence types present in the dataset and provides a phylogenetic representation of their relationships based on the seven MLST loci.
