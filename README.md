# CAT Trial: Olink Proteomics and Neuropathic Pain

## Overview

This repository contains R scripts for quality control and exploratory statistical analyses of circulating protein abundance in the CAT trial. The analyses investigate whether eptinezumab treatment is associated with circulating protein abundance and whether protein abundance and longitudinal changes are associated with pain severity or pain burden in participants with painful diabetic peripheral neuropathy (pDPN).

The repository contains analysis code, **not the individual-level clinical or proteomics data**.

## Study design and data

- Randomized treatment comparison: eptinezumab versus placebo.
- Proteomics: Olink Explore Inflammation panel, with measurements at baseline (Week 0 / Visit 2) and Week 24 (Visit 4).
- Analysis cohort: 84 participants with paired proteomics measurements (45 eptinezumab; 39 placebo), drawn from 90 randomized participants.
- Proteins: 274 assays retained following quality-control and detection filtering, including a baseline detection criterion of at least 75% above the assay-specific limit of detection.
- Pain outcome: Numeric Rating Scale (NRS) measurements at scheduled time points.

Olink normalized protein expression (NPX) is reported on a log2 scale.

## Analysis scripts

Run the scripts in the following order after configuring the paths and obtaining authorized access to the underlying data.

| Script | Description |
| --- | --- |
| `01_Data_processing.R` | Olink sample/assay QC, detection filtering, exploratory PCA QC, and generation of the paired analysis dataset. |
| `02_Clinical_descriptive_analysis.R` | Descriptive summaries of clinical characteristics and related tables. |
| `03_1_ANCOVA.R` | Protein-wise treatment comparisons using baseline-adjusted ANCOVA; study-centre and baseline UACR sensitivity analyses. |
| `04A_NRS_diagnostics.R` | Descriptive analysis and visualizations of baseline NRS, Week 24 NRS and within-participant changes. |
| `04B_Protein_pain_associations.R` | Level 1: cross-sectional baseline protein–pain associations and associations between protein changes and Week 24 pain. |
| `05_pain_trajectories.R` | Level 2: association between time-weighted mean NRS during Weeks 1–24 and baseline-adjusted Week 24 protein abundance. Despite the current filename, this analysis measures pain burden, not pain trajectory classes. |

**Planned addition:** Level 3, PCA-based analyses of baseline protein profiles and changes in profiles in relation to pain intensity. Add the final script to this table once uploaded.

## Statistical approach

### Analysis 1: Treatment-associated protein abundance

For each retained protein, the primary model estimates the eptinezumab–placebo difference in Week 24 NPX adjusted for Week 0 NPX. Sensitivity models additionally consider study centre and baseline UACR. Benjamini–Hochberg false discovery rate (BH-FDR) adjustment is applied across proteins within each model; the specified threshold for Analysis 1 is FDR < 0.05.

### Analysis 2, Level 1: Individual protein–pain associations

Baseline NRS is modeled as a function of baseline NPX, with and without clinical covariates. Week 24 NRS is modeled as a function of NPX change, adjusting for baseline NRS, baseline NPX, treatment and clinical covariates. Baseline analgesic use is assessed in matched-sample sensitivity analyses. The exploratory significance threshold is BH-FDR < 0.10.

### Analysis 2, Level 2: Longitudinal pain burden

Time-weighted mean pain intensity is calculated by trapezoidal integration of scheduled weekly-mean NRS observations at Weeks 1, 4, 8, 12, 13, 16, 20 and 24, divided by the 23-week interval from Week 1 to Week 24. The analysis requires observed measurements at both boundary weeks; missing intermediate observations are bridged linearly. This metric summarizes pain burden rather than the direction of the individual pain trajectory.

For each protein, Week 24 NPX is modeled against the time-weighted mean NRS with adjustment for baseline NPX, baseline NRS, treatment and clinical covariates. Analgesic-use sensitivity analyses are conducted on the same medication-complete subset. The exploratory threshold is BH-FDR < 0.10.

## Software requirements

Analyses are written in **R**. Packages used across the included scripts include:

- `OlinkAnalyze`
- `dplyr`, `tidyr`, `stringr`, `tibble`
- `readxl`, `writexl`, `openxlsx`
- `ggplot2`

Package versions and the tested R version should be recorded here or in a generated `sessionInfo.txt` file before publication. Reproducibility has **not** been verified using the public repository alone because the source data are restricted.

## Running the analyses

1. Obtain authorized access to the clinical dataset, the raw Olink NPX dataset and the assay-specific fixed-LOD reference file.
2. Update the placeholder paths (`file/path`) in the R scripts to point to these inputs and the desired output directory.
3. Run `01_Data_processing.R` to generate `Analysis_1/CAT_Analysis1_75pctLOD_paired.xlsx`.
4. Run the remaining scripts in their numbered order. The subsequent scripts use the paired analysis workbook and, where applicable, the clinical master dataset.
5. Check the generated QC summaries, warnings, diagnostic plots and session information before interpreting results.

**Important:** The scripts are provided as the study's analysis workflow and have not been packaged as a fully executable public pipeline. They require restricted input files and local path configuration.

## Outputs

The scripts generate Excel result tables, QC summaries, descriptive clinical summaries, regression estimates, multiple-testing adjustments and diagnostic figures in local analysis directories. Outputs containing patient-level information should not be committed to a public repository.

## Data availability and privacy

Individual-level data are not included because they originate from a clinical trial and may be subject to ethics, institutional and data-protection restrictions. Availability of underlying datasets is governed by the CAT trial data-access arrangements. Do not upload raw clinical datasets, patient identifiers, or patient-level intermediate Excel workbooks to GitHub.

## Citation

If this repository accompanies a publication, add the full article citation and DOI here after publication, along with the repository's archived release DOI if available.

## License and contact

Add a software license only after confirming institutional rights to release the code. Add the appropriate contact or corresponding-author information if desired.
