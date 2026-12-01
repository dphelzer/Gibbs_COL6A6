[README.md](https://github.com/user-attachments/files/35709064/README.md)
# Skeletal muscle proteomics analysis during fetal development

Analysis code for Gibbs et al.

This repository contains the R script used to test how protein abundance changes across four developmental stages, using label-free proteomics intensities analyzed with [proDA](https://bioconductor.org/packages/proDA/).

## Contents

| File | Description |
|------------------------------------|------------------------------------|
| `stage_effect_proDA.R` | Full analysis: filtering, proDA models, result tables, and figures |
| `data/all_fractions_summed.xlsx` | Input protein intensities (sheet 4 = total) |
| `data/matrisome_annotations.xlsx` | Gene list used to label ECM proteins. |
| `results/proDA_res.xlsx` | Stage as a numeric covariate: per-protein slope, p-value, BH-adjusted p-value |
| `results/pairwise_contrasts.xlsx` | Stage as a factor: all six pairwise stage contrasts, one sheet per comparison |

## Samples

| Stage | Samples       | n   |
|-------|---------------|-----|
| 1     | s1_11 – s1_16 | 6   |
| 2     | s2_21 – s2_23 | 3   |
| 3     | s3_31 – s3_33 | 3   |
| 4     | s4_41 – s4_45 | 5   |

## Analysis overview

1.  **Preprocessing.** Zero intensities are treated as missing (not detected), and intensities are log2-transformed. No imputation is performed.
2.  **Filtering.** Proteins are kept if detected in at least 3 samples in at least one stage.
3.  **Sample distances.** Sample-to-sample distances are estimated with `proDA::dist_approx()`, which accounts for missing values, and visualized by MDS.
4.  **Stage as a numeric covariate (trend test).** `proDA` is fit with `~ stage` (stage coded 1–4). The `stage` coefficient is the estimated change in log2 intensity per stage, tested with `test_diff()`.
5.  **Stage as a factor (pairwise contrasts).** `proDA` is fit with `~ stage_factor` (stage 1 = reference), and all six pairwise contrasts are extracted from this single fit.
6.  **Multiple testing.** P-values are adjusted with the Benjamini–Hochberg method within each test.
7.  **Figures.** Volcano plot (trend test), MDS plot, and heatmaps of the top stage-specific proteins (all proteins and ECM-only).

## Result table columns

| Column | Meaning |
|------------------------------------|------------------------------------|
| `Gene`, `ID` | Gene symbol and UniProt accession |
| `diff` | Estimated effect: slope per stage (numeric model) or log2 difference between stages (pairwise contrasts) |
| `se` | Standard error of `diff` |
| `t_statistic`, `df` | Test statistic and degrees of freedom |
| `pval`, `adj_pval` | Raw and BH-adjusted p-values |
| `avg_abundance` | Average estimated log2 abundance |
| `n_approx`, `n_obs` | Approximate and observed number of values informing the estimate |

## Requirements

- R v4.5.2
- CRAN: `readxl`, `dplyr`, `stringr`, `tibble`, `ggplot2`, `tidyr`, `purrr`, `openxlsx`, `pheatmap`, `matrixStats`, `RColorBrewer`, `circlize`, `ggrastr`, `Cairo`
- Bioconductor: `proDA`, `ComplexHeatmap`, `EnhancedVolcano`

Install:

``` r
install.packages(c("readxl", "dplyr", "stringr", "tibble", "ggplot2", "tidyr",
                   "purrr", "openxlsx", "pheatmap", "matrixStats",
                   "RColorBrewer", "circlize", "ggrastr", "Cairo"))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("proDA", "ComplexHeatmap", "EnhancedVolcano"))
```

## License

This code is released under the MIT License — see [LICENSE](LICENSE).
