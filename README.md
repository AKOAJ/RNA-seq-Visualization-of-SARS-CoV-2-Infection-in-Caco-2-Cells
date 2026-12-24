# RNA-seq-Visualization-of-SARS-CoV-2-Infection-in-Caco-2-Cells
This repository contains R code and supporting materials for exploring and visualizing RNA-sequencing data from Caco-2 cells infected with SARS-CoV-2. It visualizes transcriptional changes at 3, 6, 12, and 24 hours post-infection relative to baseline controls.

## Overview
The workflow prepares RNA-seq count data, creates a DESeq2 dataset, and produces common visualizations used in transcriptomics:

- Principal component analysis (PCA)
- Heatmap of highly variable genes
- Bar plots of differentially expressed genes (DEGs)
- Pie chart of up- and down-regulated genes.

## Data

The analysis uses RNA-seq data from SARS-CoV-2 infected Caco-2 cells at the following time points:

- `0h` — baseline/control
- `3h` — 3 hours post-infection
- `6h` — 6 hours post-infection
- `12h` — 12 hours post-infection
- `24h` — 24 hours post-infection

## Input files:
- sarsCov2_rawCounts_smybols.txt
- sarsCov2_sampleTable_smybols.txt
- sarsCov2_DEG_smybols.txt


## Repository structure
. ├── data/                  # Input count matrix, sample metadata, and DEG results
 ├── scripts/               # R analysis and visualization scripts ├── figures/               # Generated plots ├── README.md 


## Requirements
- R (recommended: current stable version)
- RStudio (optional, but recommended)


#### Analysis workflow: Check analysis R script (analysis.R)

## 1. Data preparation

Raw counts are read into R, sample names are cleaned, and count values are converted to numeric values. Experimental metadata are used to define the time-point order.

A `DESeqDataSet` is then created with time point as the experimental design.

## 2. PCA and heatmap

The count data are transformed using DESeq2's regularized log transformation (`rlog`). PCA is used to assess global similarity among samples, and a heatmap displays the 50 genes with the highest average normalized expression.

## 3. Differential-expression visualizations

Genes are filtered to retain those with substantial expression changes.

The visualizations summarize DEG counts over time, distinguish up- and down-regulated genes, and show fold-change distributions.


  #### Generated plots: Heatmap
 <img width="820" height="701" alt="Top 50 highest Variant genes  (heatmap)" src="https://github.com/user-attachments/assets/2ef03bbd-48b7-4f67-b96c-63b4f16e013b" /> 
Barplot <img width="680" height="680" alt="Barplot" src="https://github.com/user-attachments/assets/afbc1c5e-c527-410f-a2ce-5735d8854ac1" />
Barplot Direction <img width="780" height="780" alt="Barplot_direction" src="https://github.com/user-attachments/assets/b51ddfed-299a-4d97-8cd2-8cdc604e09c3" />
Piechart 12h vs 0h <img width="780" height="880" alt="Piechart(12h vs 0h" src="https://github.com/user-attachments/assets/a51d842c-dff8-4174-aba2-4a3d1e2f6179" />
Piechart 24h vs 0h <img width="780" height="880" alt="Piechart(24h vs 0h" src="https://github.com/user-attachments/assets/7638ee5f-c323-4a54-ba42-904eabd88e6b" />

#### Notes on interpretation

- PCA helps identify sample clustering, global expression differences, and potential outliers.
- Heatmaps provide an overview of expression patterns across selected genes and samples.
- DEG bar plots compare the number of transcriptional changes across time points.
- Pie charts can be useful for simple proportions but make precise comparisons between segments difficult.
