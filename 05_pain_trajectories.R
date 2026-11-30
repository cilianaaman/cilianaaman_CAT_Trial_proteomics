# =============================================================================
# CAT TRIAL | ANALYSIS 2 | LEVEL 2: PAIN COURSE AND PROTEIN CHANGE
# =============================================================================
# Research question: Is the time-weighted mean NRS during weeks 1-24 associated
# with baseline-adjusted protein abundance at week 24?
#
# Primary:    NPX24 ~ MeanPain_AUC + NPX0 + Pain0 + TreatmentLabel
#                     + Age + Sex + BMI + DiabetesType + StudyCenter
# Secondary:  NPX24 ~ MeanPain_AUC + NPX0 + Pain0 + TreatmentLabel
# Matched:    Primary model, analgesics-complete participants only
# Analgesics: Primary model + Analgesics0, in the same matched sample
#
# Primary threshold: BH-FDR < 0.10 across all QC-eligible proteins.
# Secondary/sensitivity analyses are NOT independent replication.
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
library(ggplot2)
library(openxlsx)

# 1. PATHS AND SETTINGS --------------------------------------------------------
project_dir <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript"
protein_file <- file.path(project_dir, "Analysis_1", "CAT_Analysis1_75pctLOD_paired.xlsx")
clinical_file <- "L:/Auditdata/CAT-Trial/TMF - Investigator Site File/18. Databehandling/05 Analysis data/cat_master_wide_ITT_v5_2026-10-19.xlsx"
output_dir <- file.path(project_dir, "Analysis_2", "02_Longitudinal_Pain_Trajectories")
fig_main <- file.path(output_dir, "Figures", "Primary_AUC")
fig_minimal <- file.path(output_dir, "Figures", "Minimal_AUC")
fig_diagnostics <- file.path(output_dir, "Figures", "Selected_Protein_Diagnostics")
tables_dir <- file.path(output_dir, "Tables")
for (p in c(fig_main, fig_minimal, fig_diagnostics, tables_dir)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

fdr_cutoff <- 0.10
nominal_cutoff <- 0.05
weeks <- c(0, 1, 4, 8, 12, 13, 16, 20, 24)
followup_weeks <- weeks[weeks > 0]
week_columns <- paste0("nrs_wk_", weeks)

sig_levels <- c("Not significant", "Nominal only", "FDR significant")
sig_colors <- c("Not significant" = "#9CA3AF",
                "Nominal only" = "#E69F00",
                "FDR significant" = "#C62828")
ink <- "#243746"
teal <- "#237F87"
plot_theme <- theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", colour = ink),
        panel.grid.minor = element_blank(), legend.position = "bottom")

save_plot <- function(p, destination, filename, width = 10, height = 6) {
  ggsave(file.path(destination, filename), plot = p,
         width = width, height = height, dpi = 300, bg = "white")
}

# 2. INPUTS AND PAIN COURSE ----------------------------------------------------
protein_raw <- read_excel(protein_file, sheet = "Analysis1_ANCOVA")
clinical_raw <- read_excel(clinical_file)

missing_weeks <- setdiff(week_columns, names(clinical_raw))
if (length(missing_weeks)) {
  stop("Missing clinical NRS columns: ", paste(missing_weeks, collapse = ", "))
}

# One line per participant; explicitly detect any inconsistent participant data.
patients_raw <- protein_raw %>%
  transmute(
    PatientID = str_trim(as.character(PatientID)),
    Pain0_protein = suppressWarnings(as.numeric(BaselineNRS)),
    Age = suppressWarnings(as.numeric(Age)),
    BMI = suppressWarnings(as.numeric(BMI)),
    Sex = as.character(Sex),
    DiabetesType = as.character(DiabetesType),
    StudyCenter = as.character(StudyCenter),
    TreatmentLabel = as.character(TreatmentLabel)
  )

patient_conflicts <- patients_raw %>%
  group_by(PatientID) %>%
  summarise(across(everything(), ~n_distinct(.x, na.rm = FALSE)), .groups = "drop") %>%
  filter(if_any(-PatientID, ~.x > 1))
if (nrow(patient_conflicts)) stop("Inconsistent covariates within PatientID.")
patients <- patients_raw %>% distinct(PatientID, .keep_all = TRUE)

protein_pairs <- protein_raw %>%
  transmute(
    PatientID = str_trim(as.character(PatientID)),
    OlinkID = as.character(OlinkID),
    Assay = as.character(Assay),
    NPX0 = suppressWarnings(as.numeric(Week0_NPX)),
    NPX24 = suppressWarnings(as.numeric(Week24_NPX))
  )
if (anyDuplicated(protein_pairs[c("PatientID", "OlinkID")])) {
  stop("Duplicate PatientID/OlinkID combinations in proteomics input.")
}
protein_keys <- protein_pairs %>% distinct(OlinkID, Assay) %>% arrange(Assay, OlinkID)
if (anyDuplicated(protein_keys$OlinkID)) stop("Same OlinkID maps to multiple assays.")

clinical_selected <- clinical_raw %>%
  mutate(PatientID = str_trim(as.character(master_id))) %>%
  semi_join(patients %>% select(PatientID), by = "PatientID")
if (anyDuplicated(clinical_selected$PatientID)) stop("Duplicate clinical PatientIDs.")

pain_long <- clinical_selected %>%
  select(PatientID, all_of(week_columns)) %>%
  pivot_longer(cols = all_of(week_columns),
               names_to = "Week_variable", values_to = "Pain_raw") %>%
  transmute(PatientID,
            Week = as.integer(str_remove(Week_variable, "^nrs_wk_")),
            NRS = suppressWarnings(as.numeric(as.character(Pain_raw)))) %>%
  arrange(PatientID, Week)

# No extrapolation. Require pain measures at weeks 1 and 24; bridge missing
# intermediate weeks by trapezoids based on actual elapsed weeks.
trapezoid_summary <- function(week, pain) {
  valid <- is.finite(week) & is.finite(pain)
  w <- week[valid]
  y <- pain[valid]
  o <- order(w)
  w <- w[o]; y <- y[o]
  n <- length(w)
  has_boundaries <- 1 %in% w && 24 %in% w
  auc <- if (n >= 2 && has_boundaries && !anyDuplicated(w)) {
    sum(diff(w) * (head(y, -1) + tail(y, -1)) / 2)
  } else NA_real_
  tibble(
    N_Followup_weeks = n,
    Has_week1_and_24 = has_boundaries,
    AUC_1_24 = auc,
    MeanPain_AUC = auc / 23,
    Max_observed_gap_weeks = if (n >= 2) max(diff(w)) else NA_real_,
    Missing_intermediate_weeks = paste(setdiff(followup_weeks, w), collapse = ", ")
  )
}

pain_summary <- pain_long %>%
  filter(Week %in% followup_weeks) %>%
  group_by(PatientID) %>%
  group_modify(~trapezoid_summary(.x$Week, .x$NRS)) %>%
  ungroup()

clinical_nrs <- pain_long %>%
  filter(Week %in% c(0, 24)) %>%
  mutate(label = if_else(Week == 0, "Pain0", "Pain24")) %>%
  select(PatientID, label, NRS) %>%
  pivot_wider(names_from = label, values_from = NRS)

medications <- clinical_selected %>%
  transmute(PatientID,
            Analgesics0 = factor(na_if(str_trim(as.character(analgesics)), ""),
                                 levels = c("0", "1"), labels = c("No", "Yes")))

analysis_cohort <- patients %>%
  left_join(clinical_nrs, by = "PatientID", relationship = "one-to-one") %>%
  left_join(pain_summary, by = "PatientID", relationship = "one-to-one") %>%
  left_join(medications, by = "PatientID", relationship = "one-to-one") %>%
  mutate(
    Sex = factor(Sex), DiabetesType = factor(DiabetesType),
    StudyCenter = factor(StudyCenter),
    TreatmentLabel = factor(TreatmentLabel, levels = c("Placebo", "Eptinezumab")),
    Baseline_NRS_difference = Pain0 - Pain0_protein,
    DeltaPain = Pain24 - Pain0
  ) %>%
  filter(is.finite(Pain0), is.finite(MeanPain_AUC),
         is.finite(Age), is.finite(BMI),
         !is.na(Sex), !is.na(DiabetesType),
         !is.na(StudyCenter), !is.na(TreatmentLabel)) %>%
  droplevels()

med_cohort <- analysis_cohort %>% filter(!is.na(Analgesics0)) %>% droplevels()

cohort_summary <- tibble(
  Metric = c("Original paired patients", "Primary AUC eligible patients",
             "Analgesics-complete patients", "Assays tested",
             "Patients with all 8 follow-up weeks", "Patients with missing intermediate weeks",
             "Baseline NRS matching proteomics workbook"),
  Value = c(n_distinct(patients$PatientID), nrow(analysis_cohort), nrow(med_cohort),
            nrow(protein_keys), sum(analysis_cohort$N_Followup_weeks == 8),
            sum(analysis_cohort$N_Followup_weeks < 8),
            sum(abs(analysis_cohort$Baseline_NRS_difference) < 1e-6, na.rm = TRUE))
)
print(cohort_summary)

week_availability <- pain_long %>%
  filter(PatientID %in% analysis_cohort$PatientID) %>%
  group_by(Week) %>%
  summarise(N_observed = sum(is.finite(NRS)), Mean_NRS = mean(NRS, na.rm = TRUE),
            SD_NRS = sd(NRS, na.rm = TRUE), .groups = "drop")

# 3. MODEL DEFINITIONS ---------------------------------------------------------
# The MeanPain_AUC coefficient is also the coefficient of MeanPain_AUC in
# DeltaNPX ~ MeanPain_AUC + NPX0 + ... with the SAME data rows.
formulas <- list(
  AUC_Minimal = NPX24 ~ MeanPain_AUC + NPX0 + Pain0 + TreatmentLabel,
  AUC_Main = NPX24 ~ MeanPain_AUC + NPX0 + Pain0 + TreatmentLabel +
    Age + Sex + BMI + DiabetesType + StudyCenter,
  AUC_Matched = NPX24 ~ MeanPain_AUC + NPX0 + Pain0 + TreatmentLabel +
    Age + Sex + BMI + DiabetesType + StudyCenter,
  AUC_Analgesics = NPX24 ~ MeanPain_AUC + NPX0 + Pain0 + TreatmentLabel +
    Age + Sex + BMI + DiabetesType + StudyCenter + Analgesics0
)

# 4. FIT EACH PROTEIN, BH-FDR WITHIN MODEL ------------------------------------
fit_one <- function(d, formula, model_name) {
  needed <- all.vars(formula)
  d <- d[complete.cases(d[, needed, drop = FALSE]), , drop = FALSE]
  d <- droplevels(as.data.frame(d))
  errors <- character()
  fit <- tryCatch(
    withCallingHandlers(lm(formula, data = d), warning = function(w) {
      errors <<- c(errors, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {errors <<- c(errors, conditionMessage(e)); NULL}
  )
  blank <- tibble(Model = model_name, N = nrow(d), Beta = NA_real_, SE = NA_real_,
                  CI_low = NA_real_, CI_high = NA_real_, p_value = NA_real_,
                  Residual_DF = NA_real_, R_squared = NA_real_, Residual_SD = NA_real_,
                  Max_abs_std_residual = NA_real_, N_abs_std_residual_gt3 = NA_integer_,
                  Max_Cooks_D = NA_real_, N_Cooks_D_gt_4_over_n = NA_integer_,
                  Fit_warning = paste(unique(errors), collapse = " | "))
  if (is.null(fit) || df.residual(fit) <= 0) return(blank)
  cm <- coef(summary(fit))
  if (!"MeanPain_AUC" %in% rownames(cm)) {
    blank$Fit_warning <- "MeanPain_AUC coefficient not estimable"
    return(blank)
  }
  z <- cm["MeanPain_AUC", ]
  if (!all(is.finite(z[c("Estimate", "Std. Error", "Pr(>|t|)")]))) return(blank)
  tcrit <- qt(0.975, df.residual(fit))
  rs <- tryCatch(rstandard(fit), error = function(e) rep(NA_real_, nobs(fit)))
  cd <- tryCatch(cooks.distance(fit), error = function(e) rep(NA_real_, nobs(fit)))
  max_finite <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  tibble(
    Model = model_name, N = nobs(fit),
    Beta = unname(z["Estimate"]), SE = unname(z["Std. Error"]),
    CI_low = unname(z["Estimate"] - tcrit * z["Std. Error"]),
    CI_high = unname(z["Estimate"] + tcrit * z["Std. Error"]),
    p_value = unname(z["Pr(>|t|)"]), Residual_DF = df.residual(fit),
    R_squared = summary(fit)$r.squared, Residual_SD = sigma(fit),
    Max_abs_std_residual = max_finite(abs(rs)),
    N_abs_std_residual_gt3 = sum(abs(rs) > 3, na.rm = TRUE),
    Max_Cooks_D = max_finite(cd),
    N_Cooks_D_gt_4_over_n = sum(cd > 4 / nobs(fit), na.rm = TRUE),
    Fit_warning = paste(unique(errors), collapse = " | ")
  )
}

run_model <- function(model_name, patient_data) {
  res <- bind_rows(lapply(seq_len(nrow(protein_keys)), function(i) {
    key <- protein_keys[i, ]
    paired <- protein_pairs %>% filter(OlinkID == key$OlinkID) %>%
      select(PatientID, NPX0, NPX24)
    d <- patient_data %>%
      inner_join(paired, by = "PatientID", relationship = "one-to-one") %>%
      filter(is.finite(NPX0), is.finite(NPX24))
    bind_cols(key, fit_one(d, formulas[[model_name]], model_name))
  }))
  res %>%
    mutate(
      FDR_BH = p.adjust(p_value, method = "BH", n = nrow(protein_keys)),
      Significance = case_when(
        is.finite(FDR_BH) & FDR_BH < fdr_cutoff ~ "FDR significant",
        is.finite(p_value) & p_value < nominal_cutoff ~ "Nominal only",
        TRUE ~ "Not significant"
      ),
      Significance = factor(Significance, levels = sig_levels),
      Nominal_p05 = is.finite(p_value) & p_value < nominal_cutoff,
      FDR_10 = is.finite(FDR_BH) & FDR_BH < fdr_cutoff,
      FDR_05_reference = is.finite(FDR_BH) & FDR_BH < 0.05
    ) %>% arrange(p_value)
}

results <- list(
  AUC_Minimal = run_model("AUC_Minimal", analysis_cohort),
  AUC_Main = run_model("AUC_Main", analysis_cohort),
  AUC_Matched = run_model("AUC_Matched", med_cohort),
  AUC_Analgesics = run_model("AUC_Analgesics", med_cohort)
)

safe_min <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
model_overview <- bind_rows(lapply(names(results), function(nm) {
  x <- results[[nm]]
  tibble(Model = nm, N_assays = nrow(x), N_min = min(x$N), N_max = max(x$N),
         N_nominal_p05 = sum(x$Nominal_p05),
         N_nominal_only = sum(x$Significance == "Nominal only"),
         N_FDR_10 = sum(x$FDR_10),
         N_FDR_05_reference = sum(x$FDR_05_reference),
         N_failed_tests = sum(!is.finite(x$p_value)),
         Min_FDR = safe_min(x$FDR_BH))
}))
print(model_overview)

# 5. MODEL COMPARISONS ---------------------------------------------------------
comparison_fields <- function(x, prefix) {
  x %>% select(OlinkID, Assay, N, Beta, SE, CI_low, CI_high,
               p_value, FDR_BH, Significance) %>%
    rename_with(~paste0(prefix, .x), -c(OlinkID, Assay))
}
minimal_vs_main <- comparison_fields(results$AUC_Minimal, "Minimal_") %>%
  left_join(comparison_fields(results$AUC_Main, "Main_") %>% select(-Assay),
            by = "OlinkID", relationship = "one-to-one") %>%
  mutate(Beta_difference_main_minus_minimal = Main_Beta - Minimal_Beta) %>%
  arrange(Main_p_value)

matched_vs_analgesics <- comparison_fields(results$AUC_Matched, "Matched_") %>%
  left_join(comparison_fields(results$AUC_Analgesics, "Analgesics_") %>%
              select(-Assay), by = "OlinkID", relationship = "one-to-one") %>%
  mutate(Beta_difference_analgesics_minus_matched = Analgesics_Beta - Matched_Beta) %>%
  arrange(Matched_p_value)

# 6. FIGURES ------------------------------------------------------------------
plot_model <- function(x, destination, label) {
  x_plot <- x %>% filter(is.finite(Beta), is.finite(p_value), p_value > 0)
  volcano <- ggplot(x_plot, aes(Beta, -log10(p_value), colour = Significance)) +
    geom_hline(yintercept = -log10(nominal_cutoff), linetype = "dashed", colour = "grey45") +
    geom_vline(xintercept = 0, colour = "grey75") +
    geom_point(alpha = 0.85, size = 2.1) +
    scale_colour_manual(values = sig_colors, breaks = sig_levels, drop = FALSE) +
    labs(title = paste(label, "protein associations"),
         subtitle = "Y-axis is nominal p; colour shows BH-FDR category",
         x = "Coefficient (log2 NPX per 1 NRS point)",
         y = expression(-log[10](italic(p))), colour = NULL) + plot_theme
  save_plot(volcano, destination, "01_Volcano.png")
  
  fdr_hist <- ggplot(x, aes(FDR_BH)) +
    geom_histogram(bins = 30, fill = teal, colour = "white", na.rm = TRUE) +
    geom_vline(xintercept = fdr_cutoff, linetype = "dashed", colour = "#C62828") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
    labs(title = paste(label, "BH-FDR distribution"),
         x = "BH-adjusted p-value", y = "Number of proteins") + plot_theme
  save_plot(fdr_hist, destination, "02_FDR_Distribution.png")
  
  top <- x_plot %>% filter(is.finite(CI_low), is.finite(CI_high)) %>%
    slice_min(p_value, n = 15, with_ties = FALSE) %>%
    mutate(ProteinLabel = paste0(Assay, " (", OlinkID, ")"),
           ProteinLabel = factor(ProteinLabel, levels = rev(ProteinLabel)))
  forest <- ggplot(top, aes(Beta, ProteinLabel, colour = Significance)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_segment(aes(x = CI_low, xend = CI_high, yend = ProteinLabel),
                 colour = ink, linewidth = .65) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = sig_colors, breaks = sig_levels, drop = FALSE) +
    labs(title = paste(label, "15 smallest nominal p-values"),
         subtitle = "95% unadjusted confidence intervals",
         x = "Coefficient (log2 NPX per 1 NRS point)", y = NULL, colour = NULL) + plot_theme
  save_plot(forest, destination, "03_Top15_Forest.png", 11, 7.5)
  
  valid_p <- sort(x$p_value[is.finite(x$p_value) & x$p_value > 0 & x$p_value <= 1])
  qq <- tibble(Expected = -log10(ppoints(length(valid_p))),
               Observed = -log10(valid_p))
  pqq <- ggplot(qq, aes(Expected, Observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(colour = teal, alpha = .8, size = 1.7) +
    labs(title = paste(label, "protein-level p-value Q-Q"),
         x = "Expected -log10(p)", y = "Observed -log10(p)") + plot_theme
  save_plot(pqq, destination, "04_QQ_Protein_Pvalues.png", 7.5, 6.5)
}
plot_model(results$AUC_Main, fig_main, "Primary AUC")
plot_model(results$AUC_Minimal, fig_minimal, "Minimal AUC")

# Individual pain burden, observed at scheduled weeks (descriptive only).
p_week <- pain_long %>%
  filter(PatientID %in% analysis_cohort$PatientID, is.finite(NRS)) %>%
  left_join(analysis_cohort %>% select(PatientID, TreatmentLabel),
            by = "PatientID", relationship = "many-to-one") %>%
  group_by(Week, TreatmentLabel) %>%
  summarise(N = n(), Mean = mean(NRS), SE = sd(NRS)/sqrt(n()), .groups = "drop")
p_pain <- ggplot(p_week, aes(Week, Mean, colour = TreatmentLabel)) +
  geom_line(linewidth = .9) + geom_point(size = 2) +
  geom_errorbar(aes(ymin = Mean - 1.96*SE, ymax = Mean + 1.96*SE), width = .25) +
  scale_x_continuous(breaks = weeks) +
  labs(title = "Observed weekly NRS by treatment", x = "Week", y = "Mean NRS") +
  plot_theme
save_plot(p_pain, fig_main, "05_Observed_NRS_By_Treatment.png")

# 7. GENERAL MODEL VERIFICATION -----------------------------------------------
model_verification <- bind_rows(lapply(c("AUC_Main", "AUC_Minimal"), function(nm) {
  x <- results[[nm]]
  tibble(Model = nm, N_proteins = nrow(x),
         N_failed_fits = sum(!is.finite(x$p_value)),
         N_proteins_residual_gt3 = sum(x$N_abs_std_residual_gt3 > 0, na.rm = TRUE),
         N_proteins_Cooks_gt_4n = sum(x$N_Cooks_D_gt_4_over_n > 0, na.rm = TRUE),
         Max_Cooks_D = safe_min(-x$Max_Cooks_D) * -1,
         Median_residual_SD = median(x$Residual_SD, na.rm = TRUE))
}))
print(model_verification)

# Targeted descriptive diagnostics for pre-identified exploratory signals.
selected_assays <- c("DNER", "CCL11", "NME3")
selected_keys <- protein_keys %>% filter(toupper(Assay) %in% selected_assays)
if (nrow(selected_keys) != length(selected_assays)) {
  warning("Not all pre-specified protein names found; inspect assay annotations.")
}
selected_diagnostics <- list()
selected_loo <- list()
for (i in seq_len(nrow(selected_keys))) {
  key <- selected_keys[i, ]
  paired <- protein_pairs %>% filter(OlinkID == key$OlinkID) %>%
    select(PatientID, NPX0, NPX24)
  z <- analysis_cohort %>% inner_join(paired, by = "PatientID") %>%
    filter(is.finite(NPX0), is.finite(NPX24))
  for (nm in c("AUC_Minimal", "AUC_Main")) {
    form <- formulas[[nm]]
    d <- z[complete.cases(z[, all.vars(form), drop = FALSE]), , drop = FALSE]
    d <- droplevels(as.data.frame(d))
    fit <- lm(form, data = d)
    b0 <- unname(coef(fit)["MeanPain_AUC"])
    selected_diagnostics[[length(selected_diagnostics) + 1]] <- tibble(
      PatientID = d$PatientID, Assay = key$Assay, OlinkID = key$OlinkID,
      Model = nm, MeanPain_AUC = d$MeanPain_AUC, NPX0 = d$NPX0,
      NPX24 = d$NPX24, DeltaNPX = d$NPX24 - d$NPX0,
      Fitted = as.numeric(fitted(fit)), Residual = as.numeric(residuals(fit)),
      StdResidual = as.numeric(rstandard(fit)),
      CooksD = as.numeric(cooks.distance(fit)),
      Cook_threshold = 4/nobs(fit)
    )
    loo <- vapply(seq_len(nrow(d)), function(j) {
      unname(coef(lm(form, data = d[-j, , drop = FALSE]))["MeanPain_AUC"])
    }, numeric(1))
    selected_loo[[length(selected_loo) + 1]] <- tibble(
      PatientID = d$PatientID, Assay = key$Assay, OlinkID = key$OlinkID,
      Model = nm, Original_beta = b0, LOO_beta = loo
    )
  }
}
selected_diagnostics <- bind_rows(selected_diagnostics)
selected_loo <- bind_rows(selected_loo)

if (nrow(selected_diagnostics) > 0) {
  selected_diagnostics <- selected_diagnostics %>%
    mutate(Panel = paste(Assay, Model, sep = " | "))
  p_resid <- ggplot(selected_diagnostics, aes(Fitted, Residual)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(colour = teal, alpha = .75) +
    facet_wrap(~Panel, scales = "free", ncol = 2) +
    labs(title = "Selected proteins: residuals vs fitted",
         x = "Fitted week-24 NPX", y = "Residual") + plot_theme
  save_plot(p_resid, fig_diagnostics, "01_Selected_Residuals.png", 12, 11)
  
  p_qq <- ggplot(selected_diagnostics, aes(sample = StdResidual)) +
    stat_qq(colour = teal) + stat_qq_line(colour = "#C62828") +
    facet_wrap(~Panel, scales = "free", ncol = 2) +
    labs(title = "Selected proteins: residual Q-Q",
         x = "Theoretical quantiles", y = "Standardized residuals") + plot_theme
  save_plot(p_qq, fig_diagnostics, "02_Selected_Residual_QQ.png", 12, 11)
  
  cook_dat <- selected_diagnostics %>% group_by(Panel) %>%
    arrange(PatientID, .by_group = TRUE) %>% mutate(Patient_index = row_number()) %>%
    ungroup()
  p_cook <- ggplot(cook_dat, aes(Patient_index, CooksD)) +
    geom_hline(aes(yintercept = Cook_threshold), linetype = "dashed", colour = "#C62828") +
    geom_point(colour = teal) + facet_wrap(~Panel, scales = "free_y", ncol = 2) +
    labs(title = "Selected proteins: Cook's distance", x = "Patient index", y = "Cook's D") + plot_theme
  save_plot(p_cook, fig_diagnostics, "03_Selected_Cooks.png", 12, 11)
  
  loo_dat <- selected_loo %>%
    mutate(Panel = paste(Assay, Model, sep = " | ")) %>%
    group_by(Panel) %>% arrange(PatientID, .by_group = TRUE) %>%
    mutate(Patient_index = row_number()) %>% ungroup()
  p_loo <- ggplot(loo_dat, aes(Patient_index, LOO_beta)) +
    geom_hline(aes(yintercept = Original_beta), linetype = "dashed", colour = "#C62828") +
    geom_point(colour = teal) + facet_wrap(~Panel, scales = "free_y", ncol = 2) +
    labs(title = "Selected proteins: leave-one-out beta stability",
         x = "Excluded participant index", y = "Beta for MeanPain_AUC") + plot_theme
  save_plot(p_loo, fig_diagnostics, "04_Selected_Leave_One_Out.png", 12, 11)
}

selected_model_summary <- selected_loo %>%
  group_by(Assay, OlinkID, Model) %>%
  summarise(N = n(), Original_beta = first(Original_beta),
            LOO_beta_min = min(LOO_beta, na.rm = TRUE),
            LOO_beta_max = max(LOO_beta, na.rm = TRUE),
            LOO_all_positive = all(LOO_beta > 0), .groups = "drop")

# 8. EXPORT ALL RESULTS --------------------------------------------------------


sheets <- c(
  list(Cohort_summary = cohort_summary,
       NRS_week_availability = week_availability,
       Model_overview = model_overview,
       Minimal_vs_main = minimal_vs_main,
       Matched_vs_analgesics = matched_vs_analgesics),
  results,
  list(Primary_FDR10 = results$AUC_Main %>% filter(FDR_10),
       Primary_nominal = results$AUC_Main %>% filter(Nominal_p05),
       Model_verification = model_verification,
       Selected_diagnostics = selected_diagnostics %>% select(-any_of("Panel")),
       Selected_leave_one_out = selected_loo,
       Selected_model_summary = selected_model_summary,
       Pain_AUC_patient_data = analysis_cohort %>%
         select(PatientID, TreatmentLabel, StudyCenter, Pain0, Pain24,
                DeltaPain, MeanPain_AUC, AUC_1_24, N_Followup_weeks,
                Max_observed_gap_weeks, Missing_intermediate_weeks, Analgesics0)
       )
)

wb <- createWorkbook()
header_style <- createStyle(fgFill = ink, fontColour = "#FFFFFF", textDecoration = "bold")
numeric_style <- createStyle(numFmt = "0.0000")
p_style <- createStyle(numFmt = "0.0000E+00")
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  x <- as.data.frame(sheets[[nm]])
  writeData(wb, nm, x, headerStyle = header_style)
  freezePane(wb, nm, firstRow = TRUE)
  if (ncol(x) > 0) {
    setColWidths(wb, nm, cols = seq_len(ncol(x)), widths =
                   pmin(pmax(nchar(names(x)) + 3, 12), 42))
  }
  if (nrow(x) > 0 && ncol(x) > 0) {
    numeric_cols <- which(vapply(x, is.numeric, logical(1)))
    if (length(numeric_cols)) addStyle(wb, nm, numeric_style,
                                       rows = 2:(nrow(x)+1), cols = numeric_cols,
                                       gridExpand = TRUE, stack = TRUE)
    prob_cols <- which(grepl("(^p_value$|_p_value$|^FDR_BH$|_FDR|^Min_FDR$)", names(x)) &
                         vapply(x, is.numeric, logical(1)))
    if (length(prob_cols)) addStyle(wb, nm, p_style,
                                    rows = 2:(nrow(x)+1), cols = prob_cols,
                                    gridExpand = TRUE, stack = TRUE)
    addFilter(wb, nm, row = 1, cols = seq_len(ncol(x)))
  }
}

excel_path <- file.path(tables_dir, "CAT_Level2_ApproachA_Protein_Pain_Results.xlsx")
saveWorkbook(wb, excel_path, overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
cat("\nLEVEL 2 — APPROACH A MODEL OVERVIEW\n")
print(model_overview)
cat("\nPRIMARY FDR<0.10 HITS\n")
print(results$AUC_Main %>% filter(FDR_10) %>%
        select(OlinkID, Assay, N, Beta, p_value, FDR_BH))
message("Level 2 completed HIHI: ", excel_path)
