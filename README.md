# zebrafish-transcriptomics-akr1a1a-glo1

R code for RNA-seq analysis of GLO1/AKR1A1A double-knockout zebrafish.

## Overview

This repository contains an R workflow for transcriptomic analysis of zebrafish RNA-seq data from WT, `akr1a1a_KO`, `glo1_KO`, and double-knockout (`DKO`) samples.

## Repository Contents

- `AKR1a1aGLO1_github.R`: main R analysis script

## Expected Input Files

The script expects the following inputs in the working directory:

- `rawcount.txt` or `raw_counts.txt`
- `MsigDB/v7.1/c2.cp.kegg.v7.1.symbols.gmt` (optional; the script can fall back to zebrafish KEGG gene sets through `msigdbr`)

## R Packages Used

The script uses the following R packages:

- `stringr`
- `org.Dr.eg.db`
- `edgeR`
- `ggplot2`
- `FactoMineR`
- `factoextra`
- `corrplot`
- `pheatmap`
- `clusterProfiler`
- `GSEABase`
- `GSVA`
- `MatrixGenerics`
- `msigdbr`
- `limma`
- `tidyverse`
- `ggthemes`
- `ggprism`
- `Hmisc`

## Outputs

Running the script creates a `results/` directory containing QC plots, GSVA summaries, differential expression tables, volcano plots, heatmaps, and session information.

## Usage

Run the analysis from the repository root:

```r
source("AKR1a1aGLO1_github.R")
```

## Notes

Input data files are not included in this repository.
