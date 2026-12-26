# Analysis code for the MSC multiomics study

This repository contains the analysis scripts accompanying the following paper.

**Longitudinal multiomics links aging signatures to cell-state dynamics in cultured human dental pulp-derived mesenchymal stromal cells**

Daigo Okada, Tomoko Takeda-Kawaguchi, and Ken-ichi Tezuka

## Scripts

### DNA methylation

| Script | Description |
| --- | --- |
| [`methylation_pca.R`](methylation_pca.R) | Performs principal component analysis (PCA) of DNA methylation separately for each of seven cell lines. |
| [`methylation_pd_markers.R`](methylation_pd_markers.R) | Selects CpGs associated with cumulative population doublings (PD) and calculates methylation aging scores. |
| [`methylation_marker_correlations.R`](methylation_marker_correlations.R) | Calculates correlations among CpG markers and between methylation gain and loss scores. |
| [`methylation_score_regression.R`](methylation_score_regression.R) | Fits linear models relating methylation scores to cumulative PD in each cell line. |

### Proteomics and integration with DNA methylation

| Script | Description |
| --- | --- |
| [`proteome_pca_and_pd.R`](proteome_pca_and_pd.R) | Performs proteome PCA, tests protein associations with cumulative PD, and compares proteome and methylation PC scores. |
| [`proteome_heatmaps.R`](proteome_heatmaps.R) | Plots PC loading correlations and Hallmark enrichment scores as heatmaps. |
| [`proteome_dp1_splines.R`](proteome_dp1_splines.R) | Fits spline curves to protein abundance across passages in DP1. |
| [`promoter_methylation_vs_protein.R`](promoter_methylation_vs_protein.R) | Identifies genes with opposing changes in promoter methylation and protein abundance. |

### CITE-seq

| Script | Description |
| --- | --- |
| [`citeseq_preprocess.R`](citeseq_preprocess.R) | Filters cells, removes doublets, and clusters cells in five CITE-seq samples. |
| [`citeseq_protein_overlap.R`](citeseq_protein_overlap.R) | Compares the proteins that pass mean or variance thresholds in two batches. |
| [`citeseq_aging_markers.R`](citeseq_aging_markers.R) | Compares aged clusters with other cells and identifies shared surface protein markers across samples. |
| [`citeseq_hallmark_gsea.R`](citeseq_hallmark_gsea.R) | Runs Hallmark gene set enrichment analysis (GSEA) using RNA fold changes for each sample. |
| [`citeseq_ssea3.R`](citeseq_ssea3.R) | Compares gene expression between SSEA3-positive and SSEA3-negative cells and tests for pathway enrichment. |

### Single-cell RNA sequencing

| Script | Description |
| --- | --- |
| [`scrna_preprocess.R`](scrna_preprocess.R) | Filters and clusters pooled DP1 cells from passages 6 through 21. |
| [`scrna_passage_clusters.R`](scrna_passage_clusters.R) | Tracks cluster proportions and marker expression across passages and scores senescence and osteoblast gene sets. |
| [`scrna_aging_transitions.R`](scrna_aging_transitions.R) | Compares gene expression and Hallmark pathway enrichment across successive cell states. |
| [`scrna_create_loom.sh`](scrna_create_loom.sh) | Generates one loom file per passage from aligned reads using velocyto. |
| [`scrna_velocity.py`](scrna_velocity.py) | Estimates RNA velocity with scVelo and projects it onto the Seurat UMAP. |

### Nicotinamide mononucleotide (NMN) treatment

| Script | Description |
| --- | --- |
| [`nmn_methylation_pca.R`](nmn_methylation_pca.R) | Projects control and NMN-treated samples onto the reference methylation principal components. |
| [`nmn_methylation_scores.R`](nmn_methylation_scores.R) | Compares methylation scores between paired control and NMN-treated samples. |
| [`nmn_population_doublings_48h.R`](nmn_population_doublings_48h.R) | Compares population doublings over 48 hours between control and NMN-treated cells. |
| [`nmn_score_per_pd_48h.R`](nmn_score_per_pd_48h.R) | Estimates and compares 48-hour changes in methylation scores per population doubling. |
