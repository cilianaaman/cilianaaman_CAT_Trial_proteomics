# =============================================================================
# CAT TRIAL | ANALYSIS 2 | LEVEL 1: INDIVIDUAL PROTEIN–PAIN ASSOCIATIONS
# Results: Rscript/Analysis_2/01_Individual_Protein_Pain_Associations/
#
# A: Baseline NRS ~ baseline protein NPX + clinical covariates
# B: Week 24 NRS ~ NPX change + baseline NRS + baseline NPX + treatment
#                  + clinical covariates
#
# One primary model per question; additional unadjusted BASELINE and
# minimally adjusted LONGITUDINAL comparisons, plus matched-sample and
# analgesics sensitivities.
# Main significance threshold: Benjamini–Hochberg FDR < 0.10.
# Nominal only: raw p < 0.05 AND FDR >= 0.10 (NOT an FDR-significant hit).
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
output_dir <- file.path(project_dir, "Analysis_2", "01_Individual_Protein_Pain_Associations")
fig_a <- file.path(output_dir, "Figures", "A_Baseline")
fig_b <- file.path(output_dir, "Figures", "B_Longitudinal")
tables_dir <- file.path(output_dir, "Tables")
for (p in c(fig_a, fig_b, tables_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.10
nominal_cutoff <- 0.05
n_diagnostic_proteins <- 8

sig_levels <- c(
  "Not significant",
  "Nominal only",
  "FDR significant"
)

sig_colors <- c(
  "Not significant" = "#9CA3AF",
  "Nominal only" = "#E69F00",
  "FDR significant" = "#C62828"
)
ink <- "#243746"
teal <- "#237F87"

plot_theme <- theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", colour = ink),
        plot.subtitle = element_text(size = 10),
        panel.grid.minor = element_blank(),
        legend.position = "bottom")

save_plot <- function(plot, destination, filename, width = 10, height = 6) {
  ggsave(file.path(destination, filename), plot = plot, width = width,
         height = height, dpi = 300, bg = "white")
}

# 2. INPUT DATA AND COHORT -----------------------------------------------------
protein_raw <- read_excel(protein_file, sheet = "Analysis1_ANCOVA")
clinical_raw <- read_excel(clinical_file)

clinical <- clinical_raw %>%
  transmute(PatientID = str_trim(as.character(master_id)),
            Pain24 = suppressWarnings(as.numeric(nrs_wk_24)),
            Analgesics0 = na_if(str_trim(as.character(analgesics)), "")) %>%
  distinct(PatientID, .keep_all = TRUE)


dat <- protein_raw %>%
  mutate(PatientID = str_trim(as.character(PatientID)),
         Assay = as.character(Assay),
         OlinkID = as.character(OlinkID),
         NPX0 = suppressWarnings(as.numeric(Week0_NPX)),
         NPX24 = suppressWarnings(as.numeric(Week24_NPX)),
         DeltaNPX = NPX24 - NPX0,
         Pain0 = suppressWarnings(as.numeric(BaselineNRS)),
         Age = suppressWarnings(as.numeric(Age)),
         BMI = suppressWarnings(as.numeric(BMI)),
         Sex = factor(as.character(Sex)),
         DiabetesType = factor(as.character(DiabetesType)),
         StudyCenter = factor(as.character(StudyCenter)),
         TreatmentLabel = factor(as.character(TreatmentLabel),
                                 levels = c("Placebo", "Eptinezumab"))) %>%
  left_join(clinical, by = "PatientID", relationship = "many-to-one") %>%
  mutate(DeltaPain = Pain24 - Pain0,
         Analgesics0 = factor(Analgesics0, levels = c("0", "1"),
                              labels = c("No", "Yes")))

main_ids <- dat %>%
  distinct(PatientID, Pain0, Pain24, Age, Sex, BMI,
           DiabetesType, StudyCenter, TreatmentLabel) %>%
  filter(is.finite(Pain0), is.finite(Pain24),
         is.finite(Age), is.finite(BMI),
         !is.na(Sex), !is.na(DiabetesType),
         !is.na(StudyCenter), !is.na(TreatmentLabel)) %>%
  pull(PatientID)
med_ids <- dat %>%
  distinct(PatientID, Analgesics0) %>%
  filter(!is.na(Analgesics0)) %>%
  pull(PatientID)

dat_main <- dat %>%
  filter(PatientID %in% main_ids, is.finite(NPX0), is.finite(NPX24))
dat_med <- dat_main %>% filter(PatientID %in% med_ids)

protein_keys <- dat_main %>% distinct(OlinkID, Assay) %>% arrange(Assay, OlinkID)

cohort_summary <- tibble(
  Metric = c("Unique patients in paired input", "Main-model patients",
             "Patients with baseline analgesics", "Assays tested",
             "Protein-patient rows in main", "Protein-patient rows with analgesics"),
  Value = c(n_distinct(dat$PatientID), n_distinct(dat_main$PatientID),
            n_distinct(dat_med$PatientID), nrow(protein_keys),
            nrow(dat_main), nrow(dat_med))
)
print(cohort_summary)

# 3. PRIMARY AND SENSITIVITY MODEL DEFINITIONS --------------------------------
formulas <- list(
  A_Unadjusted = Pain0 ~ NPX0,
  A_Main = Pain0 ~ NPX0 + Age + Sex + BMI + DiabetesType + StudyCenter,
  A_Matched = Pain0 ~ NPX0 + Age + Sex + BMI + DiabetesType + StudyCenter,
  A_Analgesics = Pain0 ~ NPX0 + Age + Sex + BMI + DiabetesType + StudyCenter + Analgesics0,
  B_Minimal = Pain24 ~ DeltaNPX + Pain0 + NPX0 + TreatmentLabel,
  B_Main = Pain24 ~ DeltaNPX + Pain0 + NPX0 + TreatmentLabel + Age + Sex + BMI + DiabetesType + StudyCenter,
  B_Matched = Pain24 ~ DeltaNPX + Pain0 + NPX0 + TreatmentLabel + Age + Sex + BMI + DiabetesType + StudyCenter,
  B_Analgesics = Pain24 ~ DeltaNPX + Pain0 + NPX0 + TreatmentLabel + Age + Sex + BMI + DiabetesType + StudyCenter + Analgesics0
)

# 4. FIT ONE PROTEIN AND SAVE BASIC DIAGNOSTICS -------------------------------
fit_one <- function(d, form, predictor, model_label) {
  needed <- all.vars(form)
  d <- d[complete.cases(d[, needed, drop = FALSE]), , drop = FALSE]
  d <- droplevels(as.data.frame(d))
  
  notes <- character()
  fit <- tryCatch(
    withCallingHandlers(
      lm(form, data = d),
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      notes <<- c(notes, paste("ERROR:", conditionMessage(e)))
      NULL
    }
  )
  
  blank <- tibble(Model = model_label, N = nrow(d),
                  Beta = NA_real_, SE = NA_real_,
                  CI_lower = NA_real_, CI_upper = NA_real_,
                  t_statistic = NA_real_, p_value = NA_real_,
                  Residual_DF = NA_real_, R_squared = NA_real_,
                  Residual_SD = NA_real_,
                  Max_abs_std_residual = NA_real_,
                  N_abs_std_residual_gt3 = NA_integer_,
                  Max_Cooks_D = NA_real_, N_Cooks_D_gt_4_over_n = NA_integer_,
                  Fit_warning = paste(unique(notes), collapse = " | "))
  
  if (is.null(fit)) return(blank)
  coeff <- coef(summary(fit))
  if (!predictor %in% rownames(coeff) || df.residual(fit) <= 0) {
    blank$Fit_warning <- paste(c(notes, "Predictor not estimable or residual DF <= 0"), collapse = " | ")
    return(blank)
  }
  
  co <- coeff[predictor, ]
  if (!all(is.finite(co[c("Estimate", "Std. Error", "Pr(>|t|)")]))) {
    blank$Fit_warning <- paste(c(notes, "Nonfinite estimate, SE or p-value"), collapse = " | ")
    return(blank)
  }
  
  tcrit <- qt(.975, df.residual(fit))
  rs <- tryCatch(rstandard(fit), error = function(e) rep(NA_real_, nobs(fit)))
  cd <- tryCatch(cooks.distance(fit), error = function(e) rep(NA_real_, nobs(fit)))
  max_or_na <- function(v) if (all(!is.finite(v))) NA_real_ else max(v[is.finite(v)])
  
  tibble(Model = model_label, N = nobs(fit),
         Beta = unname(co["Estimate"]), SE = unname(co["Std. Error"]),
         CI_lower = unname(co["Estimate"] - tcrit * co["Std. Error"]),
         CI_upper = unname(co["Estimate"] + tcrit * co["Std. Error"]),
         t_statistic = unname(co["t value"]),
         p_value = unname(co["Pr(>|t|)"]),
         Residual_DF = df.residual(fit),
         R_squared = summary(fit)$r.squared,
         Residual_SD = sigma(fit),
         Max_abs_std_residual = max_or_na(abs(rs)),
         N_abs_std_residual_gt3 = sum(abs(rs) > 3, na.rm = TRUE),
         Max_Cooks_D = max_or_na(cd),
         N_Cooks_D_gt_4_over_n = sum(cd > 4 / nobs(fit), na.rm = TRUE),
         Fit_warning = paste(unique(notes), collapse = " | "))
}

run_model <- function(model_name, data, formula, predictor) {
  res <- bind_rows(lapply(seq_len(nrow(protein_keys)), function(i) {
    key <- protein_keys[i, ]
    d <- data %>% filter(OlinkID == key$OlinkID)
    bind_cols(key, fit_one(d, formula, predictor, model_name))
  }))
  
  # One BH family per model, using the originally specified assay family size.
  res %>%
    mutate(FDR_BH = p.adjust(p_value, method = "BH", n = nrow(protein_keys)),
           Significance = case_when(
             is.finite(FDR_BH) & FDR_BH < fdr_cutoff ~ "FDR significant",
             is.finite(p_value) & p_value < nominal_cutoff ~ "Nominal only",
             TRUE ~ "Not significant"
           ),
           Significance = factor(Significance, levels = sig_levels),
           Nominal_p05 = is.finite(p_value) & p_value < nominal_cutoff,
           FDR_10 = is.finite(FDR_BH) & FDR_BH < fdr_cutoff,
           FDR_05_reference = is.finite(FDR_BH) & FDR_BH < .05) %>%
    arrange(p_value)
}

results <- list(
  A_Unadjusted = run_model("A_Unadjusted", dat_main, formulas$A_Unadjusted, "NPX0"),
  A_Main = run_model("A_Main", dat_main, formulas$A_Main, "NPX0"),
  A_Matched = run_model("A_Matched", dat_med, formulas$A_Matched, "NPX0"),
  A_Analgesics = run_model("A_Analgesics", dat_med, formulas$A_Analgesics, "NPX0"),
  B_Minimal = run_model("B_Minimal", dat_main, formulas$B_Minimal, "DeltaNPX"),
  B_Main = run_model("B_Main", dat_main, formulas$B_Main, "DeltaNPX"),
  B_Matched = run_model("B_Matched", dat_med, formulas$B_Matched, "DeltaNPX"),
  B_Analgesics = run_model("B_Analgesics", dat_med, formulas$B_Analgesics, "DeltaNPX")
)

model_overview <- bind_rows(lapply(names(results), function(nm) {
  x <- results[[nm]]
  tibble(Model = nm, N_assays = nrow(x),
         N_patients_min = min(x$N), N_patients_max = max(x$N),
         N_nominal_p05 = sum(x$Nominal_p05),
         N_nominal_only = sum(x$Significance == "Nominal only"),
         N_FDR_10 = sum(x$FDR_10),
         N_FDR_05_reference = sum(x$FDR_05_reference),
         N_failed_tests = sum(!is.finite(x$p_value)),
         Min_FDR = if (all(!is.finite(x$FDR_BH))) NA_real_
         else min(x$FDR_BH[is.finite(x$FDR_BH)]))
}))
print(model_overview)

# Secondary baseline comparison: identical participant/assay eligibility,
baseline_adjustment_comparison <- results$A_Unadjusted %>%
  select(OlinkID, Assay, N, Beta, SE, CI_lower, CI_upper, p_value, FDR_BH, Significance) %>%
  rename(N_unadjusted = N, Beta_unadjusted = Beta, SE_unadjusted = SE,
         CI_lower_unadjusted = CI_lower, CI_upper_unadjusted = CI_upper,
         p_unadjusted = p_value, FDR_unadjusted = FDR_BH,
         Class_unadjusted = Significance) %>%
  left_join(
    results$A_Main %>%
      select(OlinkID, N, Beta, SE, CI_lower, CI_upper, p_value, FDR_BH, Significance) %>%
      rename(N_adjusted = N, Beta_adjusted = Beta, SE_adjusted = SE,
             CI_lower_adjusted = CI_lower, CI_upper_adjusted = CI_upper,
             p_adjusted = p_value, FDR_adjusted = FDR_BH,
             Class_adjusted = Significance),
    by = "OlinkID", relationship = "one-to-one"
  ) %>%
  mutate(Beta_difference_adjusted_minus_unadjusted = Beta_adjusted - Beta_unadjusted,
         Absolute_beta_difference = abs(Beta_difference_adjusted_minus_unadjusted)) %>%
  arrange(p_adjusted)

# Secondary longitudinal comparison: SAME 84-patient cohort per protein.
longitudinal_adjustment_comparison <- results$B_Minimal %>%
  select(OlinkID, Assay, N, Beta, SE, CI_lower, CI_upper, p_value, FDR_BH, Significance) %>%
  rename(N_minimal = N, Beta_minimal = Beta, SE_minimal = SE,
         CI_lower_minimal = CI_lower, CI_upper_minimal = CI_upper,
         p_minimal = p_value, FDR_minimal = FDR_BH,
         Class_minimal = Significance) %>%
  left_join(
    results$B_Main %>%
      select(OlinkID, N, Beta, SE, CI_lower, CI_upper, p_value, FDR_BH, Significance) %>%
      rename(N_adjusted = N, Beta_adjusted = Beta, SE_adjusted = SE,
             CI_lower_adjusted = CI_lower, CI_upper_adjusted = CI_upper,
             p_adjusted = p_value, FDR_adjusted = FDR_BH,
             Class_adjusted = Significance),
    by = "OlinkID", relationship = "one-to-one"
  ) %>%
  mutate(Beta_difference_adjusted_minus_minimal = Beta_adjusted - Beta_minimal,
         Absolute_beta_difference = abs(Beta_difference_adjusted_minus_minimal)) %>%
  arrange(p_adjusted)

# Directly compare same-patient unadjusted-for-analgesics vs adjusted models.
sensitivity_comparison <- bind_rows(lapply(c("A", "B"), function(prefix) {
  x <- results[[paste0(prefix, "_Matched")]] %>%
    select(OlinkID, Assay, N, Beta, p_value, FDR_BH, Significance) %>%
    rename(N_matched = N, Beta_matched = Beta,
           p_matched = p_value, FDR_matched = FDR_BH,
           Class_matched = Significance)
  y <- results[[paste0(prefix, "_Analgesics")]] %>%
    select(OlinkID, N, Beta, p_value, FDR_BH, Significance) %>%
    rename(N_analgesics = N, Beta_analgesics = Beta,
           p_analgesics = p_value, FDR_analgesics = FDR_BH,
           Class_analgesics = Significance)
  left_join(x, y, by = "OlinkID") %>%
    mutate(Analysis = prefix,
           Beta_difference = Beta_analgesics - Beta_matched,
           Absolute_beta_difference = abs(Beta_difference))
}))

# 5. RESULTS FIGURES -----------------------------------------------------------
plot_primary <- function(x, destination, label) {
  x_plot <- x %>% filter(is.finite(Beta), is.finite(p_value), p_value > 0)
  
  # Volcano uses RAW p on the y axis; FDR is represented in the color class.
  p_volcano <- ggplot(x_plot,
                      aes(x = Beta, y = -log10(p_value), colour = Significance)) +
    geom_hline(yintercept = -log10(nominal_cutoff),
               linetype = "dashed", colour = "grey45") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(alpha = .85, size = 2.1) +
    scale_colour_manual(
      values = sig_colors,
      breaks = sig_levels,
      labels = c(
        "Not significant",
        "Nominal (p < 0.05, FDR >= 0.10)",
        "FDR significant (FDR < 0.10)"
      ),
      drop = FALSE
    ) +
    labs(title = paste0(label, ": protein–pain associations"),
         x = "Protein coefficient (NRS points / NPX unit)",
         y = expression(-log[10](italic(p))), colour = NULL) + plot_theme
  save_plot(p_volcano, destination, "01_Volcano_3_Classes.png", 10, 6.5)
  
  
  p_hist <- ggplot(x, aes(FDR_BH)) +
    geom_histogram(bins = 30, fill = teal, colour = "white", na.rm = TRUE) +
    geom_vline(xintercept = fdr_cutoff, linetype = "dashed", colour = "#D55E00") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
    labs(title = paste0(label, ": FDR distribution"),
         subtitle = "Primary exploratory significance threshold: BH-FDR < 0.10",
         x = "BH-adjusted p-value", y = "Number of proteins") + plot_theme
  save_plot(p_hist, destination, "03_FDR_Distribution.png")
  
  top <- x %>% filter(is.finite(Beta), is.finite(CI_lower),
                      is.finite(CI_upper), is.finite(p_value)) %>%
    slice_min(order_by = p_value, n = 15, with_ties = FALSE) %>%
    mutate(ProteinLabel = paste0(Assay, " (", OlinkID, ")"),
           ProteinLabel = factor(ProteinLabel, levels = rev(ProteinLabel)))
  p_forest <- ggplot(top, aes(x = Beta, y = ProteinLabel, colour = Significance)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_segment(aes(x = CI_lower, xend = CI_upper,
                     yend = ProteinLabel), colour = ink, linewidth = .65) +
    geom_point(size = 2.6) +
    scale_colour_manual(
      values = sig_colors,
      breaks = sig_levels,
      labels = c(
        "Not significant",
        "Nominal (p < 0.05, FDR >= 0.10)",
        "FDR significant (FDR < 0.10)"
      ),
      drop = FALSE
    ) +
    labs(title = paste0(label, ": 15 lowest nominal p-values"),
         subtitle = "Unadjusted 95% confidence intervals; points colored by significance category",
         x = "Protein coefficient (NRS points / NPX unit)",
         y = NULL, colour = NULL) + plot_theme
  save_plot(p_forest, destination, "04_Top15_Forest_3_Classes.png", 11, 7.3)
  
  # QQ across assay p-values is NOT the model residual normality Q-Q plot.
  valid_p <- sort(x$p_value[is.finite(x$p_value) & x$p_value > 0])
  qq <- tibble(Expected = -log10(ppoints(length(valid_p))),
               Observed = -log10(valid_p))
  p_qq <- ggplot(qq, aes(Expected, Observed)) +
    geom_abline(intercept = 0, slope = 1, colour = "grey50", linetype = "dashed") +
    geom_point(colour = teal, size = 1.8, alpha = .8) +
    labs(title = paste0(label, ": Q-Q of protein-level p-values"),
         x = expression("Expected " * -log[10](italic(p))),
         y = expression("Observed " * -log[10](italic(p)))) + plot_theme
  save_plot(p_qq, destination, "05_QQ_Protein_Pvalues.png", 7.5, 6.5)
}

plot_primary(results$A_Main, fig_a, "Baseline")
plot_primary(results$B_Main, fig_b, "Longitudinal")

# Baseline unadjusted
fig_a_unadjusted <- file.path(
  output_dir, "Figures", "A_Baseline_Unadjusted"
)
dir.create(fig_a_unadjusted, recursive = TRUE, showWarnings = FALSE)

plot_primary(
  results$A_Unadjusted,
  fig_a_unadjusted,
  "Baseline – Unadjusted"
)

# Longitudinal minimal / without clinical covariates
fig_b_minimal <- file.path(
  output_dir, "Figures", "B_Longitudinal_Minimal"
)
dir.create(fig_b_minimal, recursive = TRUE, showWarnings = FALSE)

plot_primary(
  results$B_Minimal,
  fig_b_minimal,
  "Longitudinal – Minimal"
)


# 6. SELECTED-PROTEIN MODEL DIAGNOSTICS ---------------------------------------
# Summarise diagnostics across all 274 proteins.

model_verification <- bind_rows(
  lapply(c("A_Main", "B_Main"), function(model_name) {
    
    x <- results[[model_name]]
    
    tibble(
      Model = model_name,
      N_proteins = nrow(x),
      N_failed_fits = sum(!is.finite(x$p_value)),
      N_std_residual_gt3 = sum(
        x$N_abs_std_residual_gt3 > 0,
        na.rm = TRUE
      ),
      N_Cooks_above_4n = sum(
        x$N_Cooks_D_gt_4_over_n > 0,
        na.rm = TRUE
      ),
      Maximum_Cooks_D = max(x$Max_Cooks_D, na.rm = TRUE),
      Median_residual_SD = median(
        x$Residual_SD,
        na.rm = TRUE
      )
    )
  })
)

print(model_verification)


# 6B. CCL11: MINIMAL VS FULLY ADJUSTED -----------------------
# Compare B_Minimal and B_Main using the same participants.

ccl11_dir <- file.path(
  output_dir, "Figures", "CCL11_Verification"
)

dir.create(
  ccl11_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ccl11_data <- dat_main %>%
  filter(OlinkID == "OID20668")

# Store patient-level diagnostics and leave-one-out results
ccl11_diagnostics_list <- list()
ccl11_loo_list <- list()
ccl11_model_summary_list <- list()

for (model_name in c("B_Minimal", "B_Main")) {
  
  form <- formulas[[model_name]]
  
  z <- ccl11_data %>%
    filter(complete.cases(
      across(all_of(all.vars(form)))
    )) %>%
    droplevels()
  
  fit <- lm(form, data = z)
  
  # Original coefficient
  original_beta <- unname(coef(fit)["DeltaNPX"])
  
  # Diagnostic measurements
  diag <- z %>%
    transmute(
      PatientID,
      Model = model_name,
      DeltaNPX,
      Pain0,
      Pain24,
      Fitted = as.numeric(fitted(fit)),
      Residual = as.numeric(residuals(fit)),
      StdResidual = as.numeric(rstandard(fit)),
      CooksD = as.numeric(cooks.distance(fit)),
      Leverage = as.numeric(hatvalues(fit)),
      Cook_threshold = 4 / nobs(fit)
    )
  
  ccl11_diagnostics_list[[model_name]] <- diag
  
  # Leave-one-out analysis:
  # Refit after excluding each participant in turn
  loo_beta <- sapply(seq_len(nrow(z)), function(i) {
    loo_fit <- lm(form, data = z[-i, , drop = FALSE])
    unname(coef(loo_fit)["DeltaNPX"])
  })
  
  ccl11_loo_list[[model_name]] <- tibble(
    Model = model_name,
    PatientID = z$PatientID,
    Patient_index = seq_len(nrow(z)),
    Original_beta = original_beta,
    Leave_one_out_beta = loo_beta
  )
  
  # Summary of diagnostics and beta stability
  ccl11_model_summary_list[[model_name]] <- tibble(
    Model = model_name,
    N = nobs(fit),
    Beta = original_beta,
    SE = unname(
      summary(fit)$coefficients["DeltaNPX", "Std. Error"]
    ),
    p_value = unname(
      summary(fit)$coefficients["DeltaNPX", "Pr(>|t|)"]
    ),
    FDR_BH = results[[model_name]] %>%
      filter(OlinkID == "OID20668") %>%
      pull(FDR_BH),
    Max_abs_std_residual = max(abs(rstandard(fit))),
    Max_Cooks_D = max(cooks.distance(fit)),
    N_Cooks_above_4n = sum(
      cooks.distance(fit) > 4 / nobs(fit)
    ),
    LOO_beta_min = min(loo_beta, na.rm = TRUE),
    LOO_beta_max = max(loo_beta, na.rm = TRUE),
    LOO_all_positive = all(loo_beta > 0)
  )
}

ccl11_diagnostics <- bind_rows(ccl11_diagnostics_list)
ccl11_loo <- bind_rows(ccl11_loo_list)
ccl11_model_summary <- bind_rows(ccl11_model_summary_list)

print(ccl11_model_summary)


# 6C. RESIDUALS VS FITTED -----------------------------------

p_residual <- ggplot(
  ccl11_diagnostics,
  aes(Fitted, Residual)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(colour = "#237F87", alpha = 0.75) +
  facet_wrap(~ Model, ncol = 2) +
  labs(
    title = "CCL11: residuals vs fitted",
    x = "Fitted Week 24 NRS",
    y = "Residual (NRS points)"
  ) +
  plot_theme

save_plot(
  p_residual, ccl11_dir,
  "01_CCL11_Residuals.png", 11, 5
)


# 6D. RESIDUAL Q-Q -------------------------------------------

p_qq <- ggplot(
  ccl11_diagnostics,
  aes(sample = StdResidual)
) +
  stat_qq(colour = "#237F87", alpha = 0.75) +
  stat_qq_line(colour = "#BA634A") +
  facet_wrap(~ Model, ncol = 2) +
  labs(
    title = "CCL11: residual Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +
  plot_theme

save_plot(
  p_qq, ccl11_dir,
  "02_CCL11_Residual_QQ.png", 11, 5
)


# 6E. COOK'S DISTANCE ----------------------------------------

ccl11_cooks <- ccl11_diagnostics %>%
  group_by(Model) %>%
  arrange(PatientID, .by_group = TRUE) %>%
  mutate(Patient_index = row_number()) %>%
  ungroup()

p_cooks <- ggplot(
  ccl11_cooks,
  aes(Patient_index, CooksD)
) +
  geom_hline(
    aes(yintercept = Cook_threshold),
    linetype = "dashed",
    colour = "#BA634A"
  ) +
  geom_point(colour = "#237F87") +
  facet_wrap(~ Model, ncol = 2) +
  labs(
    title = "CCL11: Cook's distance",
    subtitle = "Dashed line indicates 4/n screening threshold",
    x = "Patient index",
    y = "Cook's distance"
  ) +
  plot_theme

save_plot(
  p_cooks, ccl11_dir,
  "03_CCL11_Cooks_Distance.png", 11, 5
)


# 6F. LEAVE-ONE-OUT STABILITY --------------------------------

p_loo <- ggplot(
  ccl11_loo,
  aes(Patient_index, Leave_one_out_beta)
) +
  geom_hline(
    aes(yintercept = Original_beta),
    linetype = "dashed",
    colour = "#BA634A"
  ) +
  geom_point(colour = "#237F87", alpha = 0.8) +
  facet_wrap(~ Model, ncol = 2) +
  labs(
    title = "CCL11: leave-one-out beta stability",
    subtitle = "Dashed line is the original beta estimate",
    x = "Excluded patient index",
    y = "Beta for DeltaNPX"
  ) +
  plot_theme

save_plot(
  p_loo, ccl11_dir,
  "04_CCL11_Leave_One_Out.png", 11, 5
)


# 7. METHODS AND RESULTS EXPORTED TO ONE FORMATTED WORKBOOK --------------------


sheets <- c(
  list(Cohort_summary = cohort_summary,
       Model_overview = model_overview,
       Baseline_unadj_vs_adj = baseline_adjustment_comparison,
       Long_minimal_vs_main = longitudinal_adjustment_comparison,
       Sensitivity_comparison = sensitivity_comparison),
  results,
  list(A_Diagnostic_summary = results$A_Main %>%
         select(OlinkID, Assay, N, Max_abs_std_residual, N_abs_std_residual_gt3,
                Max_Cooks_D, N_Cooks_D_gt_4_over_n, Fit_warning),
       B_Diagnostic_summary = results$B_Main %>%
         select(OlinkID, Assay, N, Max_abs_std_residual, N_abs_std_residual_gt3,
                Max_Cooks_D, N_Cooks_D_gt_4_over_n, Fit_warning),
       Model_verification = model_verification,
       CCL11_model_summary = ccl11_model_summary,
       CCL11_diagnostics = ccl11_diagnostics,
       CCL11_leave_one_out = ccl11_loo)
)

wb <- createWorkbook()
header_style <- createStyle(fgFill = ink, fontColour = "#FFFFFF", textDecoration = "bold")
num_style <- createStyle(numFmt = "0.0000")
p_style <- createStyle(numFmt = "0.0000E+00")

for (sheet_name in names(sheets)) {
  addWorksheet(wb, sheet_name)
  x <- as.data.frame(sheets[[sheet_name]])
  writeData(wb, sheet_name, x, headerStyle = header_style)
  freezePane(wb, sheet_name, firstRow = TRUE)
  if (ncol(x) > 0) {
    setColWidths(wb, sheet_name, cols = seq_len(ncol(x)), widths = "auto")
    setColWidths(wb, sheet_name, cols = seq_len(ncol(x)),
                 widths = pmin(pmax(nchar(names(x)) + 3, 12), 42))
  }
  if (nrow(x) > 0) {
    numeric_cols <- which(vapply(x, is.numeric, logical(1)))
    if (length(numeric_cols))
      addStyle(wb, sheet_name, num_style, rows = 2:(nrow(x) + 1),
               cols = numeric_cols, gridExpand = TRUE, stack = TRUE)
    prob_cols <- which(grepl("(^p_|_p$|p_value|FDR|Min_FDR)", names(x)) &
                         vapply(x, is.numeric, logical(1)))
    if (length(prob_cols))
      addStyle(wb, sheet_name, p_style, rows = 2:(nrow(x) + 1),
               cols = prob_cols, gridExpand = TRUE, stack = TRUE)
  }
  if (ncol(x) > 0 && nrow(x) > 0) addFilter(wb, sheet_name, row = 1, cols = seq_len(ncol(x)))
}

output_xlsx <- file.path(tables_dir, "CAT_Level1_Protein_Pain_Results.xlsx")
saveWorkbook(wb, output_xlsx, overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

cat("\nBaseline unadjusted-versus-adjusted comparison: Baseline_unadj_vs_adj.\n")
cat("Longitudinal minimal-versus-main comparison: Long_minimal_vs_main.\n")
cat("\nTop 10 baseline assays (ranking only):\n")
print(results$A_Main %>% select(Assay, Beta, p_value, FDR_BH, Significance) %>% head(10))
cat("\nTop 10 longitudinal assays (ranking only):\n")
print(results$B_Main %>% select(Assay, Beta, p_value, FDR_BH, Significance) %>% head(10))
message("Level 1 completed. Excel: ", output_xlsx)
message("Figures: ", fig_a, " and ", fig_b)
message("Done :))")
