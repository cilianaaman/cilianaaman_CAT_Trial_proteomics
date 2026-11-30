# CAT Trial: Olink Proteomics and Neuropathic Pain

## Overview

This repository contains the R scripts used for quality control, data processing, and statistical analyses of Olink proteomics data from the CAT trial.

The analyses investigate the effects of eptinezumab on circulating protein abundance and explore associations between protein abundance, longitudinal protein changes, and neuropathic pain severity in participants with painful diabetic peripheral neuropathy (pDPN).

## Study Design and Data

The CAT trial is a randomized clinical trial comparing eptinezumab with placebo.

- **Study population:** 84 participants with paired proteomics measurements at baseline and Week 24 (45 eptinezumab; 39 placebo).
- **Proteomics:** Olink Explore Inflammation panel, with 274 proteins retained following quality control and detection filtering.
- **Pain assessment:** Numeric Rating Scale (NRS) measurements collected at scheduled time points during follow-up.
- **Protein measurements:** Normalized Protein Expression (NPX) on a log2 scale.

## Analysis Scripts

| Script | Description |
|---|---|
| `01_Data_processing.R` | Quality control, filtering, and preprocessing of Olink proteomics data. |
| `02_Clinical_descriptive_analysis.R` | Descriptive analysis of clinical characteristics and generation of summary tables. |
| `03_1_ANCOVA.R` | Treatment-associated changes in protein abundance using baseline-adjusted ANCOVA models. |
| `04A_NRS_diagnostics.R` | Distribution and descriptive analysis of NRS pain scores. |
| `04B_Protein_pain_associations.R` | Baseline and longitudinal associations between individual proteins and pain severity (Level 1). |
| `05_pain_trajectories.R` | Associations between longitudinal pain burden (NRS-AUC) and protein abundance (Level 2). |

## Statistical Analyses

**Analysis 1 – Treatment Effects**

Baseline-adjusted ANCOVA models were used to investigate differences in circulating protein abundance between eptinezumab and placebo at Week 24.

**Analysis 2 – Protein–Pain Associations**

- **Level 1:** Individual protein associations with baseline pain intensity and Week 24 pain severity.
- **Level 2:** Associations between overall pain burden during follow-up, quantified using time-weighted NRS-AUC, and baseline-adjusted protein abundance at Week 24.

Multiple-testing correction was performed using the Benjamini–Hochberg false discovery rate (BH-FDR) procedure.

## Software

All analyses were performed in R using packages including `OlinkAnalyze`, `dplyr`, `tidyr`, `readxl`, `ggplot2`, `writexl`, and `openxlsx`.

## Data Availability

Individual-level clinical and proteomics data are not publicly available due to data protection and ethical restrictions.

This repository provides the analysis scripts for methodological transparency.

