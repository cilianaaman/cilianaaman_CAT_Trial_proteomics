# ================================================================
# CAT TRIAL | PROTEOMICS | TABLE 1 
# Placebo and Eptinezumab at baseline and Week 24.
# Population = participants with paired Olink samples (n=84).
# ================================================================

library(dplyr)
library(readxl)
library(tidyr)
library(stringr)
library(writexl)  

analysis_file <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript/Analysis_1/CAT_Analysis1_75pctLOD_paired.xlsx"
clinical_file <- "L:/Auditdata/CAT-Trial/TMF - Investigator Site File/18. Databehandling/05 Analysis data/cat_master_wide_ITT_v5_2026-10-19.xlsx"
output_dir <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript/Clinical_tables"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

participants <- read_excel(analysis_file, sheet = "Clinical_84") %>%
  mutate(PatientID = str_trim(as.character(PatientID)),
         TreatmentLabel = str_trim(as.character(TreatmentLabel))) %>%
  distinct(PatientID, .keep_all = TRUE)
clinical_master <- read_excel(clinical_file) %>%
  mutate(PatientID = str_trim(as.character(master_id)))

clinical <- participants %>%
  select(PatientID, TreatmentLabel) %>%
  left_join(clinical_master, by = "PatientID", relationship = "one-to-one")

# The variable pairs below are drawn from the CAT master column names.
# "" means baseline-only (no verified comparable follow-up variable).
variables <- tibble::tribble(
  ~Section, ~Label, ~Baseline, ~Week24, ~Type,
  "Demographics", "Study centre", "center_label", "", "categorical",
  "Demographics", "Age (years)", "age", "", "continuous",
  "Demographics", "Sex", "sex_label", "", "categorical",
  "Demographics", "Diabetes type", "diabtype_label", "", "categorical",
  "Demographics", "Diabetes duration (years)", "diabdur", "", "continuous",
  "Demographics", "Ethnicity", "ethnicity_label", "", "categorical",
  "Anthropometrics", "BMI (kg/m2)", "bmi_c", "", "continuous",
  "Anthropometrics", "Weight", "weight", "", "continuous",
  "Anthropometrics", "Waist circumference", "waist_avr_c", "", "continuous",
  "Lifestyle", "Smoking status", "tobac_label", "", "categorical",
  "Lifestyle", "Alcohol status", "alcohol_label", "", "categorical",
  "Lifestyle", "Physical activity", "exercise_label", "", "categorical",
  "Clinical lab (baseline only)", "HbA1c (mmol/mol)", "hba1c", "", "continuous",
  "Clinical lab (baseline only)", "eGFR (mL/min/1.73 m2)", "egfr", "", "continuous",
  "Clinical lab (baseline only)", "UACR (mg/g)", "uacr", "", "continuous",
  "Clinical lab (baseline only)", "CRP", "crp", "", "continuous",
  "Clinical lab (baseline only)", "Glucose", "glucose", "", "continuous",
  "Clinical lab (baseline only)", "Triglycerides", "triglycerides", "", "continuous",
  "Clinical lab (baseline only)", "LDL cholesterol (mmol/L)", "ldl", "", "continuous",
  "Clinical lab (baseline only)", "HDL cholesterol (mmol/L)", "hdl", "", "continuous",
  "Clinical lab (baseline only)", "Total cholesterol (mmol/L)", "chol", "", "continuous",
  "Clinical lab (baseline only)", "Creatinine", "p_creatinine", "", "continuous",
  "Clinical lab (baseline only)", "Urine albumin", "u_albumin", "", "continuous",
  "Cardiovascular | Visit 1", "Mean systolic BP (mmHg; screening)", "sysbp_mean_c", "", "continuous",
  "Cardiovascular | Visit 1", "Mean diastolic BP (mmHg; screening)", "diabp_mean_c", "", "continuous",
  "Cardiovascular | Visit 1", "Mean pulse (screening)", "puls_mean_c", "", "continuous",
  "Vitals | matched Visit 2 & 4", "Systolic BP infusion reading 1", "sysbpinf1_vis2", "sysbpinf1_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Diastolic BP infusion reading 1", "diabpinf1_vis2", "diabpinf1_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Pulse infusion reading 1", "pulsinf1_vis2", "pulsinf1_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Temperature reading 1", "bodytemp1_vis2", "bodytemp1_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Systolic BP reading 2", "sysbpinf2_vis2", "sysbpinf2_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Diastolic BP reading 2", "diabpinf2_vis2", "diabpinf2_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Pulse reading 2", "pulsinf2_vis2", "pulsinf2_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Temperature reading 2", "bodytemp2_vis2", "bodytemp2_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Systolic BP reading 3", "sysbpinf3_vis2", "sysbpinf3_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Diastolic BP reading 3", "diabpinf3_vis2", "diabpinf3_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Pulse reading 3", "pulsinf3_vis2", "pulsinf3_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Temperature reading 3", "bodytemp3_vis2", "bodytemp3_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Systolic BP reading 4", "sysbpinf4_vis2", "sysbpinf4_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Diastolic BP reading 4", "diabpinf4_vis2", "diabpinf4_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Pulse reading 4", "pulsinf4_vis2", "pulsinf4_vis4", "continuous",
  "Vitals | matched Visit 2 & 4", "Temperature reading 4", "bodytemp4_vis2", "bodytemp4_vis4", "continuous",
  "Medications (baseline only)", "Insulin", "insulin", "", "categorical",
  "Medications (baseline only)", "SGLT2 inhibitor", "sglt2", "", "categorical",
  "Medications (baseline only)", "GLP-1 receptor agonist", "glp1", "", "categorical",
  "Medications (baseline only)", "Analgesic medication", "analgesics", "", "categorical",
  "Medications (baseline only)", "Gabapentin", "gabapentin", "", "categorical",
  "Medications (baseline only)", "Pregabalin", "pregabalin", "", "categorical",
  "Medications (baseline only)", "Tricyclic antidepressant", "tricyclic", "", "categorical",
  "Medications (baseline only)", "SNRI", "snri", "", "categorical",
  "Pain", "Neuropathic pain duration", "pain_duration_label", "", "categorical",
  "Pain", "NRS pain intensity", "nrs_wk_0", "nrs_wk_24", "continuous",
  "Pain", "Neuropathic Pain Scale total", "nps_total_vis1", "nps_total_vis4", "continuous",
  "Pain", "Neuropathic pain (NPS pain item)", "nps_pain_vis1", "nps_pain_vis4", "continuous",
  "Pain", "NPS burning pain", "nps_burning_vis1", "nps_burning_vis4", "continuous",
  "Pain", "NPS sharp pain", "nps_sharp_vis1", "nps_sharp_vis4", "continuous",
  "Pain", "NPS allodynia", "nps_allodynia_vis1", "nps_allodynia_vis4", "continuous",
  "Pain", "NPS dull pain", "nps_dull_vis1", "nps_dull_vis4", "continuous",
  "Pain", "NPS cold pain", "nps_cold_vis1", "nps_cold_vis4", "continuous",
  "Pain", "NPS itching", "nps_itch_vis1", "nps_itch_vis4", "continuous",
  "Pain", "NPS depth", "nps_depth_vis1", "nps_depth_vis4", "continuous",
  "Pain", "NPS surface", "nps_surface_vis1", "nps_surface_vis4", "continuous",
  "Pain", "NPS unpleasantness", "nps_uncom_vis1", "nps_uncom_vis4", "continuous",
  "Pain", "Pain catastrophizing total (PCS)", "pcs_total_c_vis1", "pcs_total_c_vis4", "continuous",
  "Patient-reported function", "EQ-5D five-dimension RAW SUM (5-25; NOT utility index)", "eq5d_total_vis1", "eq5d_total_vis4", "continuous",
  "Patient-reported function", "EQ-5D VAS", "eq5_vas_vis1", "eq5_vas_vis4", "continuous",
  "Patient-reported function", "EQ-5D mobility", "eq5_bev_vis1", "eq5_bev_vis4", "categorical",
  "Patient-reported function", "EQ-5D self care", "eq5_persplej_vis1", "eq5_persplej_vis4", "categorical",
  "Patient-reported function", "EQ-5D usual activities", "eq5_akt_vis1", "eq5_akt_vis4", "categorical",
  "Patient-reported function", "EQ-5D anxiety/depression", "eq5_depr_vis1", "eq5_depr_vis4", "categorical",
  "Patient-reported function", "EQ-5D pain/discomfort (ordinal)", "eq5_smerter_vis1", "eq5_smerter_vis4", "categorical",
  "Neuropathy", "Toronto Clinical Neuropathy Score (TCNS)", "tcns_sum_vis1", "tcns_sum_vis4", "continuous",
  "Neuropathy", "Vibration threshold right", "bioavr_r_c_vis1", "bioavr_r_c_vis4", "continuous",
  "Neuropathy", "Vibration threshold left", "bioavr_l_c_vis1", "bioavr_l_c_vis4", "continuous",
  "Neuropathy", "Nerve conduction velocity (DPNCheck)", "dpncheck_ncv_vis1", "dpncheck_ncv_vis4", "continuous",
  "Neuropathy", "Nerve conduction amplitude (DPNCheck)", "dpncheck_nca_vis1", "dpncheck_nca_vis4", "continuous",
  "Skin biopsy", "IENFD ankle (fibres/mm; Visit 2 to Visit 4)", "ienfd_ankle_vis2", "ienfd_ankle_vis4", "continuous",
  "Skin biopsy", "PGP density ankle (fibres/mm3; Visit 2 to Visit 4)", "pgp_density_mm3_ankle_vis2", "pgp_density_mm3_ankle_vis4", "continuous",
  "Skin biopsy", "CGRP density ankle (fibres/mm3; Visit 2 to Visit 4)", "cgrp_density_mm3_ankle_vis2", "cgrp_density_mm3_ankle_vis4", "continuous",
  "Skin biopsy", "CGRP/PGP ratio ankle (Visit 2 to Visit 4)", "cgrp_pgp_ratio_ankle_vis2", "cgrp_pgp_ratio_ankle_vis4", "continuous",
  "Skin biopsy", "PGP density leg (fibres/mm3; Visit 2 to Visit 4)", "pgp_density_mm3_leg_vis2", "pgp_density_mm3_leg_vis4", "continuous",
  "Skin biopsy", "CGRP density leg (fibres/mm3; Visit 2 to Visit 4)", "cgrp_density_mm3_leg_vis2", "cgrp_density_mm3_leg_vis4", "continuous",
  "Skin biopsy", "CGRP/PGP ratio leg (Visit 2 to Visit 4)", "cgrp_pgp_ratio_leg_vis2", "cgrp_pgp_ratio_leg_vis4", "continuous",
  "Week 24 only", "Patient-reported change (PGIC)", "", "pgic_change_w24_vis4", "categorical",
  "Week 24 only", "Patient-reported pain relief", "", "pgic_relief_w24_vis4", "categorical",
  "Week 24 only", "Pain responder ≥30% (trial-derived)", "", "responder30_wk24", "categorical",
  "Week 24 only", "Pain responder ≥50% (trial-derived)", "", "responder50_wk24", "categorical",
  "Week 24 only", "Pain percentage change (trial-derived)", "", "pct_change_wk24", "continuous"
)


# --- Clinical input checks ------------------------------------

required <- unique(c(variables$Baseline, variables$Week24))
required <- required[nzchar(required)]
missing_cols <- setdiff(required, names(clinical))
if (length(missing_cols)) stop("Columns absent from the clinical master file: ",
                               paste(missing_cols, collapse=", "))


median_labels <- c(
  "Diabetes duration (years)", "eGFR (mL/min/1.73 m2)", "UACR (mg/g)",
  "IENFD ankle (fibres/mm; Visit 2 to Visit 4)",
  "PGP density ankle (fibres/mm3; Visit 2 to Visit 4)",
  "CGRP density ankle (fibres/mm3; Visit 2 to Visit 4)",
  "CGRP/PGP ratio ankle (Visit 2 to Visit 4)",
  "PGP density leg (fibres/mm3; Visit 2 to Visit 4)",
  "CGRP density leg (fibres/mm3; Visit 2 to Visit 4)",
  "CGRP/PGP ratio leg (Visit 2 to Visit 4)"
)
variables <- variables %>% mutate(
  Summary = if_else(Label %in% median_labels, "Median (Q1, Q3)",
                    if_else(Type == "continuous", "Mean (SD)", "n/N (%)"))
)

# --- Formatting and row construction --------------------------
valid <- function(x) !is.na(x) & trimws(as.character(x)) != ""
fmt_cont <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x <- x[is.finite(x)]
  if (!length(x)) return("—")
  if (length(x)==1L) return(sprintf("%.2f (SD —); n=1", x))
  sprintf("%.2f (%.2f); n=%d", mean(x), sd(x), length(x))
}
fmt_median <- function(x, label) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x <- x[is.finite(x)]
  if (!length(x)) return("—")
  q <- quantile(x, c(.25, .5, .75), na.rm=TRUE, names=FALSE, type=7)
  digits <- if (grepl("eGFR|density.*mm3", label, ignore.case=TRUE)) 0 else 1
  f <- paste0("%.", digits, "f")
  sprintf("%s (%s, %s); n=%d", sprintf(f, q[2]), sprintf(f,q[1]),
          sprintf(f, q[3]), length(x))
}
fmt_cat <- function(x, level) {
  x <- trimws(as.character(x)); x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return("—")
  n <- sum(x==level)
  sprintf("%d/%d (%.1f%%)", n, length(x), 100*n/length(x))
}
category_levels <- function(x, vtype) {
  x <- sort(unique(trimws(as.character(x))))
  x <- x[!is.na(x) & nzchar(x)]
  if (vtype=="categorical" && length(x) && all(x %in% c("0","1"))) return("1")
  x
}

groups <- c("Placebo", "Eptinezumab")
make_table <- function(definitions) {
  out <- list(); k <- 0L
  for (i in seq_len(nrow(definitions))) {
    d <- definitions[i,]
    base <- d$Baseline; wk24 <- d$Week24
    if (d$Type == "continuous") {
      levels <- NA_character_
    } else {
      possible <- c(if(nzchar(base)) clinical[[base]] else NULL,
                    if(nzchar(wk24)) clinical[[wk24]] else NULL)
      levels <- category_levels(possible, d$Type)
      if (!length(levels)) levels <- NA_character_
    }
    for (lev in levels) {
      v <- character(4)
      for (j in 1:2) {
        z <- clinical[clinical$TreatmentLabel == groups[j], , drop=FALSE]
        formatter <- function(col) {
          if (!nzchar(col)) return("—")
          if (d$Type == "continuous" && d$Summary == "Median (Q1, Q3)")
            fmt_median(z[[col]], d$Label)
          else if (d$Type == "continuous") fmt_cont(z[[col]])
          else if(is.na(lev)) "—" else fmt_cat(z[[col]], lev)
        }
        v[j] <- formatter(base)
        v[j+2] <- formatter(wk24)
      }
      label <- d$Label
      if (d$Type != "continuous" && !is.na(lev))
        label <- paste0("  ", label, ": ", ifelse(lev=="1" &&
                                                    all(na.omit(as.character(c(if(nzchar(base)) clinical[[base]] else NULL,
                                                                               if(nzchar(wk24)) clinical[[wk24]] else NULL))) %in% c("0","1")),
                                                  "Yes", lev))
      k <- k+1L
      out[[k]] <- tibble(Section=d$Section, Characteristic=label,
                         Baseline_Placebo=v[1], Baseline_Eptinezumab=v[2],
                         Week24_Placebo=v[3], Week24_Eptinezumab=v[4])
    }
  }
  bind_rows(out)
}

# Derive group sizes dynamically rather than hardcoding 39/45.
n_placebo <- sum(clinical$TreatmentLabel == "Placebo", na.rm = TRUE)
n_eptinezumab <- sum(clinical$TreatmentLabel == "Eptinezumab", na.rm = TRUE)
stopifnot(n_placebo + n_eptinezumab == nrow(clinical))
participant_row <- tibble(
  Section = "Population",
  Characteristic = "Participants with paired Olink measurements, n",
  Baseline_Placebo = as.character(n_placebo),
  Baseline_Eptinezumab = as.character(n_eptinezumab),
  Week24_Placebo = as.character(n_placebo),
  Week24_Eptinezumab = as.character(n_eptinezumab)
)

# Full clinical table
full_table <- bind_rows(participant_row, make_table(variables))

# Manuscript candidate table
article_labels <- c(
  "Study centre", "Age (years)", "Sex", "Diabetes type",
  "Diabetes duration (years)", "BMI (kg/m2)",
  "HbA1c (mmol/mol)", "eGFR (mL/min/1.73 m2)", "UACR (mg/g)", "CRP",
  "Mean systolic BP (mmHg; screening)", "Smoking status", "Analgesic medication",
  "NRS pain intensity", "Neuropathic Pain Scale total",
  "Pain catastrophizing total (PCS)",
  "Toronto Clinical Neuropathy Score (TCNS)",
  "Nerve conduction velocity (DPNCheck)",
  "Nerve conduction amplitude (DPNCheck)",
  "Vibration threshold right", "EQ-5D VAS",
  "IENFD ankle (fibres/mm; Visit 2 to Visit 4)",
  "PGP density ankle (fibres/mm3; Visit 2 to Visit 4)",
  "CGRP density ankle (fibres/mm3; Visit 2 to Visit 4)",
  "CGRP/PGP ratio ankle (Visit 2 to Visit 4)"
)
article_defs <- variables[variables$Label %in% article_labels, , drop=FALSE]
article_table <- bind_rows(participant_row, make_table(article_defs))

# --- Table 1 pain-course panel: all scheduled NRS weeks ------------------
# Keep this as a separate panel rather than putting week 1-20 measurements
# in misleading "Week24" columns of the main manuscript table.
nrs_weeks <- c(0, 1, 4, 8, 12, 13, 16, 20, 24)
nrs_columns <- paste0("nrs_wk_", nrs_weeks)
missing_nrs <- setdiff(nrs_columns, names(clinical))
if (length(missing_nrs)) {
  stop("Missing scheduled NRS columns: ", paste(missing_nrs, collapse = ", "))
}

pain_course_table <- bind_rows(lapply(nrs_weeks, function(w) {
  column <- paste0("nrs_wk_", w)
  placebo <- clinical[clinical$TreatmentLabel == "Placebo", , drop = FALSE]
  eptinezumab <- clinical[clinical$TreatmentLabel == "Eptinezumab", , drop = FALSE]
  tibble(
    Section = "Pain course (NRS, 0-10)",
    Characteristic = sprintf("NRS - Week %d", w),
    Placebo = fmt_cont(placebo[[column]]),
    Eptinezumab = fmt_cont(eptinezumab[[column]]),
    Placebo_available_n = sum(is.finite(suppressWarnings(as.numeric(as.character(placebo[[column]]))))),
    Eptinezumab_available_n = sum(is.finite(suppressWarnings(as.numeric(as.character(eptinezumab[[column]])))))
  )
}))

completeness <- list()
for(i in seq_len(nrow(variables))) {
  d <- variables[i,]
  for(tp in c("Baseline", "Week24")) {
    source <- if(tp=="Baseline") d$Baseline else d$Week24
    if(!nzchar(source)) next
    for(g in groups) {
      z <- clinical[clinical$TreatmentLabel==g, , drop=FALSE]
      nn <- sum(valid(z[[source]]))
      completeness[[length(completeness)+1L]] <- tibble(
        Section=d$Section, Characteristic=d$Label, Timepoint=tp, Group=g,
        Source_column=source, Available_n=nn, Missing_n=nrow(z)-nn,
        Cohort_n=nrow(z))
    }
  }
}
completeness <- bind_rows(completeness)


output_file <- file.path(output_dir, "CAT_Olink_Table1_Original_Manuscript_Formatting.xlsx")
write_xlsx(list(
  `01_Full_clinical_table` = full_table,
  `02_Manuscript_table` = article_table,
  `03_Missing_data` = completeness,
  `04_Table1_NRS_all_weeks` = pain_course_table
), path = output_file)

# Session information
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "CAT_ClinicalTables_sessionInfo.txt")
)


# GENERATE  TABLE 1 HTML PREVIEW
html_file <- file.path(
  output_dir,
  "CAT_Article_Table1_Original_Formatting_Preview.html"
)

# Safely format text for HTML
html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "—"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

# Main Table 1
make_main_html <- function(df) {
  rows <- character()
  previous_section <- ""
  
  for (i in seq_len(nrow(df))) {
    r <- df[i, ]
    
    if (r$Section != previous_section) {
      rows <- c(
        rows,
        sprintf(
          '<tr class="section"><td colspan="5">%s</td></tr>',
          html_escape(r$Section)
        )
      )
      previous_section <- r$Section
    }
    
    rows <- c(
      rows,
      sprintf(
        paste0(
          "<tr>",
          "<td>%s</td><td>%s</td><td>%s</td>",
          "<td>%s</td><td>%s</td>",
          "</tr>"
        ),
        html_escape(r$Characteristic),
        html_escape(r$Baseline_Placebo),
        html_escape(r$Baseline_Eptinezumab),
        html_escape(r$Week24_Placebo),
        html_escape(r$Week24_Eptinezumab)
      )
    )
  }
  
  paste(rows, collapse = "\n")
}

#  pain-course table
make_pain_html <- function(df) {
  rows <- character()
  
  for (i in seq_len(nrow(df))) {
    r <- df[i, ]
    
    rows <- c(
      rows,
      sprintf(
        "<tr><td>%s</td><td>%s</td><td>%s</td></tr>",
        html_escape(r$Characteristic),
        html_escape(r$Placebo),
        html_escape(r$Eptinezumab)
      )
    )
  }
  
  paste(rows, collapse = "\n")
}

main_html <- make_main_html(article_table)
pain_html <- make_pain_html(pain_course_table)

html_document <- paste0(
  '<!doctype html>
<html>
<head>
<meta charset="utf-8">
<style>
body {
  font-family: Arial, Helvetica, sans-serif;
  color: #1d2836;
  margin: 40px;
  max-width: 1220px;
}
h1 { font-size: 20px; margin-bottom: 6px; }
h2 { font-size: 17px; margin-top: 35px; }
.sub {
  color: #586677;
  font-size: 12px;
  line-height: 1.5;
}
table {
  border-collapse: collapse;
  width: 100%;
  font-size: 12px;
  margin-top: 22px;
}
th {
  background: #24374a;
  color: white;
  padding: 12px 8px;
  text-align: left;
}
td {
  padding: 8px 9px;
  border-bottom: 1px solid #e2e8ef;
  vertical-align: top;
}
.section td {
  background: #eaf0f6;
  font-weight: 700;
  padding-top: 11px;
}
tr:not(.section):nth-child(even) {
  background: #fafbfd;
}
@media print {
  body { margin: 12mm; }
  tr { break-inside: avoid; }
}
</style>
</head>
<body>

<h1>Table 1. Clinical characteristics of the paired-proteomics cohort</h1>
<div class="sub">
CAT trial · n = ', nrow(clinical),
' (Placebo ', n_placebo,
'; Eptinezumab ', n_eptinezumab, ').<br>
Values are mean (SD), median (Q1, Q3), or n/N (%).
Numbers of available measurements are shown where applicable.
</div>

<table>
<thead>
<tr>
<th>Characteristic</th>
<th>Baseline<br>Placebo</th>
<th>Baseline<br>Eptinezumab</th>
<th>Week 24<br>Placebo</th>
<th>Week 24<br>Eptinezumab</th>
</tr>
</thead>
<tbody>
', main_html, '
</tbody>
</table>

<h2>Pain course: NRS intensity during follow-up</h2>
<div class="sub">
Observed weekly NRS scores (0–10), presented as mean (SD);
n denotes available measurements.
These values describe the full paired-proteomics cohort.
</div>

<table>
<thead>
<tr>
<th>Study week</th>
<th>Placebo</th>
<th>Eptinezumab</th>
</tr>
</thead>
<tbody>
', pain_html, '
</tbody>
</table>

</body>
</html>'
)

writeLines(
  html_document,
  con = html_file,
  useBytes = TRUE
)


message("DONE DIEGO :)")
