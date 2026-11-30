# =============================================================================
# CAT TRIAL | ANALYSIS 1 | THREE BASELINE-ADJUSTED ANCOVA MODELS
# 84 paired participants | 274 Olink Explore Inflammation proteins
# Model 1: Week24_NPX ~ TreatmentLabel + Week0_NPX
# Model 2: Week24_NPX ~ TreatmentLabel + Week0_NPX + StudyCenter
# Model 3: Week24_NPX ~ TreatmentLabel + Week0_NPX + StudyCenter + log10_UACR
# Each model: BH-FDR correction across its 274 protein-wise treatment tests.
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(writexl)
library(tibble)

# 1. Paths --------------------------------------------------------------------
project_dir <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript"
analysis_dir <- file.path(project_dir, "Analysis_1")
input_file <- file.path(analysis_dir, "CAT_Analysis1_75pctLOD_paired.xlsx")


model_specs <- list(
  adjusted_baseline = list(
    label = "Baseline-adjusted ANCOVA",
    formula = Week24_NPX ~ TreatmentLabel + Week0_NPX
  ),
  adjusted_baseline_studycenter = list(
    label = "Baseline- and study-centre-adjusted ANCOVA",
    formula = Week24_NPX ~ TreatmentLabel + Week0_NPX + StudyCenter
  ),
  adjusted_baseline_studycenter_UACR = list(
    label = "Baseline-, centre- and UACR-adjusted ANCOVA",
    formula = Week24_NPX ~ TreatmentLabel + Week0_NPX + StudyCenter + log10_UACR
  )
)
for (nm in names(model_specs)) {
  model_specs[[nm]]$output_dir <- file.path(analysis_dir, nm)
  model_specs[[nm]]$figure_dir <- file.path(analysis_dir, nm, "Figures")
  model_specs[[nm]]$table_dir <- file.path(analysis_dir, nm, "Tables")
  dir.create(model_specs[[nm]]$figure_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(model_specs[[nm]]$table_dir, recursive = TRUE, showWarnings = FALSE)
}

# 2. Read analysis population -----------------------------------
dat <- read_excel(input_file, sheet = "Analysis1_ANCOVA")

dat <- dat %>%
  mutate(
    PatientID = trimws(as.character(PatientID)),
    OlinkID = trimws(as.character(OlinkID)),
    Assay = trimws(as.character(Assay)),
    TreatmentLabel = factor(trimws(as.character(TreatmentLabel)),
                            levels = c("Placebo", "Eptinezumab")),
    StudyCenter = factor(trimws(as.character(StudyCenter))),
    Week0_NPX = suppressWarnings(as.numeric(Week0_NPX)),
    Week24_NPX = suppressWarnings(as.numeric(Week24_NPX)),
    UACR = suppressWarnings(as.numeric(UACR)),
    Delta_NPX = Week24_NPX - Week0_NPX
  )
participants <- dat %>% distinct(PatientID, TreatmentLabel, StudyCenter)
allocation <- participants %>% count(StudyCenter, TreatmentLabel, name = "N")
print(allocation)
protein_splits <- split(dat, dat$OlinkID)

uacr_info <- dat %>%
  distinct(PatientID, TreatmentLabel, StudyCenter, UACR) %>%
  mutate(valid_UACR = is.finite(UACR) & UACR > 0)
print(uacr_info %>% count(TreatmentLabel, valid_UACR))
uacr_ids <- uacr_info %>% filter(valid_UACR) %>% pull(PatientID)
dat_uacr <- dat %>%
  filter(PatientID %in% uacr_ids) %>%
  mutate(log10_UACR = log10(UACR))
protein_splits_uacr <- split(dat_uacr, dat_uacr$OlinkID)

# 3. Common figure settings --------------------------------------------------
CAT_INK <- "#243746"
CAT_TEAL <- "#237F87"
CAT_GREY <- "#A1ABB5"
CAT_ACCENT <- "#BA634A"
cat_theme <- function(base_size = 13) {
  theme_bw(base_size = base_size) + theme(
    plot.title = element_text(size = 19, face = "bold", colour = CAT_INK),
    plot.subtitle = element_text(size = 12.5, colour = "#536574"),
    plot.caption = element_text(size = 10.5, colour = "#596B7A", hjust = 0),
    axis.title = element_text(size = 14, face = "bold", colour = CAT_INK),
    axis.text = element_text(size = 12, colour = CAT_INK),
    legend.position = "bottom", legend.title = element_text(face = "bold"),
    panel.grid.major = element_line(colour = "#EDF0F2", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    plot.margin = margin(16, 20, 16, 16)
  )
}
save_plot <- function(p, fig_dir, filename, width = 10, height = 7) {
  print(p)
  ggsave(file.path(fig_dir, filename), plot = p, width = width,
         height = height, units = "in", dpi = 300, bg = "white")
}

# 4. Fit one model per protein -----------------------------------------------
fit_one <- function(df, formula, model_name) {
  fit <- lm(formula, data = df)
  coef_table <- summary(fit)$coefficients
  treatment_term <- "TreatmentLabelEptinezumab"
  beta <- unname(coef_table[treatment_term, "Estimate"])
  se <- unname(coef_table[treatment_term, "Std. Error"])
  p <- unname(coef_table[treatment_term, "Pr(>|t|)"])
  dfres <- df.residual(fit)
  ci <- qt(0.975, dfres) * se
  z <- rstandard(fit)
  cooks <- cooks.distance(fit)
  tibble(
    Model = model_name,
    OlinkID = unique(df$OlinkID), Assay = unique(df$Assay),
    N_total = nrow(df),
    N_placebo = sum(df$TreatmentLabel == "Placebo"),
    N_eptinezumab = sum(df$TreatmentLabel == "Eptinezumab"),
    Baseline_mean_placebo = mean(df$Week0_NPX[df$TreatmentLabel == "Placebo"]),
    Baseline_mean_eptinezumab = mean(df$Week0_NPX[df$TreatmentLabel == "Eptinezumab"]),
    Week24_mean_placebo = mean(df$Week24_NPX[df$TreatmentLabel == "Placebo"]),
    Week24_mean_eptinezumab = mean(df$Week24_NPX[df$TreatmentLabel == "Eptinezumab"]),
    Mean_change_placebo = mean(df$Delta_NPX[df$TreatmentLabel == "Placebo"]),
    Mean_change_eptinezumab = mean(df$Delta_NPX[df$TreatmentLabel == "Eptinezumab"]),
    SD_change_placebo = sd(df$Delta_NPX[df$TreatmentLabel == "Placebo"]),
    SD_change_eptinezumab = sd(df$Delta_NPX[df$TreatmentLabel == "Eptinezumab"]),
    Raw_difference_in_mean_changes =
      mean(df$Delta_NPX[df$TreatmentLabel == "Eptinezumab"]) -
      mean(df$Delta_NPX[df$TreatmentLabel == "Placebo"]),
    Beta = beta, SE = se, CI_lower = beta - ci, CI_upper = beta + ci,
    t_statistic = unname(coef_table[treatment_term, "t value"]),
    p_value = p, DF_residual = dfres, R_squared = summary(fit)$r.squared,
    Residual_SD = sigma(fit),
    Max_abs_standardized_residual = max(abs(z), na.rm = TRUE),
    N_abs_standardized_residual_gt3 = sum(abs(z) > 3, na.rm = TRUE),
    Max_Cooks_D = max(cooks, na.rm = TRUE),
    N_Cooks_D_gt_4_over_n = sum(cooks > 4/nrow(df), na.rm = TRUE)
  )
}

# 5. Per-model results, figures, tables --------------------------------------
model_results <- list()
model_sheets <- list()
for (nm in names(model_specs)) {
  spec <- model_specs[[nm]]
  cat("\nRunning: ", spec$label, "\n", sep = "")
  current_splits <- if (nm == "adjusted_baseline_studycenter_UACR") protein_splits_uacr else protein_splits
  results <- bind_rows(lapply(current_splits, fit_one,
                              formula = spec$formula, model_name = nm)) %>%
    mutate(
      FDR_BH = p.adjust(p_value, method = "BH"),
      Significant_FDR05 = !is.na(FDR_BH) & FDR_BH < 0.05,
      Nominal_p05 = !is.na(p_value) & p_value < 0.05,
      Adjusted_abundance_ratio = 2^Beta,
      Ratio_CI_lower = 2^CI_lower,
      Ratio_CI_upper = 2^CI_upper,
      Direction = case_when(
        Beta > 0 ~ "Higher adjusted Week 24 NPX with eptinezumab",
        Beta < 0 ~ "Lower adjusted Week 24 NPX with eptinezumab",
        TRUE ~ "No difference"
      )
    ) %>% arrange(p_value)
  model_results[[nm]] <- results
  
  summary_table <- tibble(
    Parameter = c("Analysis", "Formula", "Outcome", "Treatment contrast",
                  "Participants", "Placebo", "Eptinezumab", "Proteins",
                  "Nominal p < 0.05", "BH FDR < 0.05", "Minimum p", "Minimum BH FDR"),
    Value = c(spec$label, paste(deparse(spec$formula), collapse = " "),
              "Week24_NPX", "Eptinezumab - Placebo",
              as.character(results$N_total[1]), as.character(results$N_placebo[1]),
              as.character(results$N_eptinezumab[1]), "274", as.character(sum(results$Nominal_p05)),
              as.character(sum(results$Significant_FDR05)),
              as.character(signif(min(results$p_value), 5)),
              as.character(signif(min(results$FDR_BH), 5)))
  )

  
  # Accumulate all tables. Write ONE Excel workbook per model at the end.
  model_sheets[[nm]] <- list(
    Results = results,
    Nominal_p05 = filter(results, Nominal_p05),
    Significant_FDR05 = filter(results, Significant_FDR05),
    Diagnostics = results %>% select(OlinkID, Assay, N_total, Residual_SD,
                                     Max_abs_standardized_residual,
                                     N_abs_standardized_residual_gt3,
                                     Max_Cooks_D, N_Cooks_D_gt_4_over_n),
    Summary = summary_table,
    Treatment_by_centre = allocation
  )
  
  subtitle <- paste0(spec$label, " | n = ", results$N_total[1], " | 274 proteins")
  plot_df <- results %>% mutate(
    NegLog10P = -log10(pmax(p_value, .Machine$double.xmin)),
    Significance = case_when(
      Significant_FDR05 ~ "BH FDR < 0.05",
      Nominal_p05 ~ "Nominal p < 0.05 only",
      TRUE ~ "p >= 0.05"
    ),
    Significance = factor(Significance, levels = c(
      "p >= 0.05", "Nominal p < 0.05 only", "BH FDR < 0.05"))
  )
  p_volcano <- ggplot(plot_df, aes(Beta, NegLog10P)) +
    geom_hline(yintercept = -log10(.05), linetype = "dashed", colour = "#7C8B95") +
    geom_vline(xintercept = 0, colour = "#B2BCC4") +
    geom_point(aes(colour = Significance), alpha = .88, size = 2.5) +
    scale_colour_manual(values = c("p >= 0.05" = CAT_GREY,
                                   "Nominal p < 0.05 only" = CAT_TEAL,
                                   "BH FDR < 0.05" = CAT_ACCENT), drop = TRUE) +
    labs(title = "Treatment effect at Week 24",
         subtitle = subtitle,
         x = "Adjusted NPX difference (eptinezumab - placebo)",
         y = expression(-log[10](italic(p))),
         colour = NULL) + cat_theme()
  save_plot(p_volcano, spec$figure_dir, "01_volcano.png", 11, 7.5)
  
  p_fdr <- ggplot(results, aes(FDR_BH)) +
    geom_histogram(binwidth = .01, boundary = 0, fill = CAT_TEAL,
                   colour = "white") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2),
                       expand = expansion(mult = c(0, .015))) +
    labs(title = "BH-adjusted p-values", subtitle = subtitle,
         x = "BH-adjusted p-value", y = "Number of proteins") + cat_theme()
  save_plot(p_fdr, spec$figure_dir, "02_FDR_histogram.png")
  
  ordered_p <- sort(results$p_value)
  qq <- tibble(expected = -log10(ppoints(length(ordered_p))),
               observed = -log10(ordered_p))
  p_qq <- ggplot(qq, aes(expected, observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#7C8B95") +
    geom_point(colour = CAT_TEAL, alpha = .8, size = 2.4) +
    coord_equal() +
    labs(title = "Q-Q plot of treatment p-values", subtitle = subtitle,
         x = expression("Expected " * -log[10](italic(p))),
         y = expression("Observed " * -log[10](italic(p)))) + cat_theme()
  save_plot(p_qq, spec$figure_dir, "03_QQ.png", 9, 8)
  
  top <- results %>% arrange(p_value) %>% slice_head(n = 20) %>%
    mutate(AssayPlot = factor(make.unique(Assay), levels = rev(make.unique(Assay))),
           Nominal = if_else(p_value < .05, "Nominal p < 0.05", "p >= 0.05"))
  p_forest <- ggplot(top, aes(Beta, AssayPlot)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#7C8B95") +
    geom_segment(aes(x = CI_lower, xend = CI_upper, yend = AssayPlot),
                 colour = "#5E7382", linewidth = .85) +
    geom_point(aes(colour = Nominal), size = 3) +
    scale_colour_manual(values = c("Nominal p < 0.05" = CAT_TEAL,
                                   "p >= 0.05" = CAT_GREY)) +
    labs(title = "Top 20 proteins by p-value", subtitle = subtitle,
         x = "Adjusted NPX difference (eptinezumab - placebo)", y = NULL,
         colour = NULL) +
    cat_theme() + theme(axis.text.y = element_text(face = "bold"))
  save_plot(p_forest, spec$figure_dir, "04_Top20_forest.png", 11, 10)
  print(summary_table)
}

# 6. Model comparisons -------------------------------------------------------
comparison <- bind_rows(model_results[c("adjusted_baseline", "adjusted_baseline_studycenter")]) %>%
  select(OlinkID, Assay, Model, Beta, SE, CI_lower, CI_upper, p_value, FDR_BH) %>%
  pivot_wider(names_from = Model,
              values_from = c(Beta, SE, CI_lower, CI_upper, p_value, FDR_BH),
              names_glue = "{.value}_{Model}") %>%
  mutate(Beta_change_after_centre_adjustment =
           Beta_adjusted_baseline_studycenter - Beta_adjusted_baseline)

# Add the same comparison sheet to both relevant analysis workbooks.
model_sheets$adjusted_baseline$Centre_comparison <- comparison
model_sheets$adjusted_baseline_studycenter$Centre_comparison <- comparison

p_compare <- ggplot(comparison,
                    aes(Beta_adjusted_baseline, Beta_adjusted_baseline_studycenter)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#7C8B95") +
  geom_point(colour = CAT_TEAL, alpha = .75, size = 2.1) +
  labs(title = "Effect estimates: adding study centre",
       subtitle = "Each point represents one of 274 proteins",
       x = "Baseline-adjusted ANCOVA beta",
       y = "Baseline- and centre-adjusted ANCOVA beta") + cat_theme()
save_plot(p_compare, model_specs$adjusted_baseline_studycenter$figure_dir,
          "05_comparison_baseline_vs_centre.png", 9, 8)


# UACR sensitivity: compare both models in exactly the same participants.
matched_reference <- bind_rows(lapply(protein_splits_uacr, fit_one,
                                      formula = Week24_NPX ~ TreatmentLabel + Week0_NPX + StudyCenter,
                                      model_name = "matched_no_UACR")) %>%
  mutate(FDR_BH = p.adjust(p_value, method = "BH"))
uacr_results <- model_results$adjusted_baseline_studycenter_UACR
uacr_comparison <- matched_reference %>%
  select(OlinkID, Assay, N_total, Beta_no_UACR = Beta,
         SE_no_UACR = SE, p_no_UACR = p_value, FDR_no_UACR = FDR_BH) %>%
  left_join(uacr_results %>%
              select(OlinkID, Beta_with_UACR = Beta, SE_with_UACR = SE,
                     p_with_UACR = p_value, FDR_with_UACR = FDR_BH),
            by = "OlinkID", relationship = "one-to-one") %>%
  mutate(Beta_difference_after_UACR = Beta_with_UACR - Beta_no_UACR)
model_sheets$adjusted_baseline_studycenter_UACR$Matched_no_UACR <- matched_reference
model_sheets$adjusted_baseline_studycenter_UACR$UACR_comparison <- uacr_comparison

p_uacr_compare <- ggplot(uacr_comparison, aes(Beta_no_UACR, Beta_with_UACR)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#7C8B95") +
  geom_point(colour = CAT_TEAL, alpha = 0.75, size = 2.1) +
  labs(title = "Treatment estimates: matched UACR sensitivity",
       subtitle = paste0(length(uacr_ids), " participants | 274 proteins"),
       x = "Centre-adjusted beta without UACR",
       y = "Centre- and UACR-adjusted beta") + cat_theme()
save_plot(p_uacr_compare, model_specs$adjusted_baseline_studycenter_UACR$figure_dir,
          "05_comparison_matched_UACR.png", 9, 8)

uacr_summary <- tibble(
  Sample = c("All paired", "Valid baseline UACR", "UACR missing/nonpositive"),
  N = c(84L, length(uacr_ids), 84L - length(uacr_ids))
)
model_sheets$adjusted_baseline_studycenter_UACR$UACR_sample_summary <- uacr_summary

cat("\nTHREE CAT ANCOVA MODELS COMPLETE\n")
for (nm in names(model_results)) {
  x <- model_results[[nm]]
  cat(nm, ": ", sum(x$Nominal_p05), " nominal; ",
      sum(x$Significant_FDR05), " FDR-significant; minimum FDR = ",
      signif(min(x$FDR_BH), 4), "\n", sep = "")
}

# 7. Nominal-protein plots and influence diagnostics --------
primary <- model_results$adjusted_baseline %>% arrange(p_value)
out_dir <- file.path(analysis_dir, "Nominal_Protein_Diagnostics")
fig_dir <- file.path(out_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

nominal <- primary %>% filter(!is.na(p_value), p_value < .05)
selected <- nominal$OlinkID
if (!length(selected)) {
  selected <- primary %>% slice_head(n = 8) %>% pull(OlinkID)
  message("No nominal associations. Plotting eight proteins with the lowest p-values.")
}
selected_data <- dat %>% filter(OlinkID %in% selected) %>%
  mutate(Assay = factor(Assay, levels = primary$Assay[match(selected, primary$OlinkID)]))

save_fig <- function(plot, name, width = 12, height = 9) {
  ggsave(file.path(fig_dir, name), plot, width = width, height = height,
         dpi = 300, bg = "white")
}
colors <- c("Placebo" = "#526F84", "Eptinezumab" = "#BB674C")

long_data <- selected_data %>%
  select(PatientID, OlinkID, Assay, TreatmentLabel, Week0_NPX, Week24_NPX) %>%
  pivot_longer(c(Week0_NPX, Week24_NPX), names_to = "Visit", values_to = "NPX") %>%
  mutate(Visit = factor(Visit, levels = c("Week0_NPX", "Week24_NPX"),
                        labels = c("Week 0", "Week 24")))

p_trajectory <- ggplot(long_data, aes(Visit, NPX, group = PatientID,
                                      colour = TreatmentLabel)) +
  geom_line(alpha = .16, linewidth = .4) +
  geom_point(alpha = .20, size = .8) +
  stat_summary(aes(group = TreatmentLabel), fun = mean, geom = "line",
               linewidth = 1.2) +
  stat_summary(aes(group = TreatmentLabel), fun = mean, geom = "point",
               size = 2.3) +
  facet_wrap(~ Assay, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = colors) +
  labs(title = "Individual and mean NPX trajectories",
       subtitle = "Primary model nominal proteins; exploratory, not FDR-significant",
       x = NULL, y = "NPX (log2)", colour = "Treatment") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
save_fig(p_trajectory, "01_nominal_protein_trajectories.png", 13, 4 * ceiling(length(selected)/2) + 1)

p_change <- ggplot(selected_data, aes(TreatmentLabel, Delta_NPX,
                                      fill = TreatmentLabel)) +
  geom_boxplot(width = .55, outlier.shape = NA, alpha = .4) +
  geom_jitter(width = .14, alpha = .5, size = 1.2) +
  facet_wrap(~ Assay, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = colors) +
  labs(title = "Observed within-person NPX change",
       subtitle = "Descriptive changes; inferential results are from baseline-adjusted ANCOVA",
       x = NULL, y = "Week 24 - Week 0 NPX") +
  theme_bw(base_size = 12) + theme(legend.position = "none")
save_fig(p_change, "02_nominal_protein_change_distributions.png", 13,
         4 * ceiling(length(selected)/2) + 1)

fit_influence <- function(df) {
  fit <- lm(Week24_NPX ~ TreatmentLabel + Week0_NPX, data = df)
  nm <- "TreatmentLabelEptinezumab"
  beta <- unname(coef(fit)[nm])
  se <- unname(summary(fit)$coefficients[nm, "Std. Error"])
  cook <- cooks.distance(fit)
  loo <- vapply(seq_len(nrow(df)), function(i) {
    coef(lm(Week24_NPX ~ TreatmentLabel + Week0_NPX, data = df[-i, , drop = FALSE]))[nm]
  }, numeric(1))
  list(
    diagnostics = tibble(PatientID = df$PatientID, OlinkID = df$OlinkID,
                         Assay = df$Assay, TreatmentLabel = as.character(df$TreatmentLabel),
                         Fitted = fitted(fit), Residual = residuals(fit),
                         StandardizedResidual = rstandard(fit),
                         CooksD = as.numeric(cook),
                         LeaveOneOutBeta = unname(loo),
                         BetaChangeAfterExclusion = unname(loo) - beta),
    summary = tibble(OlinkID = df$OlinkID[1], Assay = as.character(df$Assay[1]),
                     N = nrow(df), Beta = beta, SE = se,
                     MaxCooksD = max(cook),
                     N_CooksD_over_4_over_N = sum(cook > 4/nrow(df)),
                     N_AbsStandardizedResidual_over_3 = sum(abs(rstandard(fit)) > 3),
                     MaxAbsLeaveOneOutBetaChange = max(abs(loo - beta)),
                     MedianAbsLeaveOneOutBetaChange = median(abs(loo - beta)),
                     AnyLeaveOneOutSignChange = any(sign(loo) != sign(beta)))
  )
}
fits <- lapply(split(selected_data, selected_data$OlinkID), fit_influence)
diagnostics <- bind_rows(lapply(fits, `[[`, "diagnostics")) %>%
  group_by(OlinkID) %>% mutate(ParticipantIndex = row_number()) %>% ungroup()
influence <- bind_rows(lapply(fits, `[[`, "summary")) %>%
  left_join(primary %>% select(OlinkID, p_value, FDR_BH), by = "OlinkID") %>%
  arrange(p_value)

p_resid <- ggplot(diagnostics, aes(Fitted, Residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = .6, size = 1.3, colour = "#237F87") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#BA634A") +
  facet_wrap(~ Assay, scales = "free", ncol = 2) +
  labs(title = "Primary ANCOVA: residuals versus fitted",
       x = "Fitted Week 24 NPX", y = "Residual") + theme_bw(base_size = 12)
save_fig(p_resid, "03_nominal_protein_residuals.png", 13,
         4 * ceiling(length(selected)/2) + 1)

p_cook <- ggplot(diagnostics, aes(ParticipantIndex, CooksD)) +
  geom_hline(yintercept = 4/84, linetype = "dashed", colour = "#BA634A") +
  geom_point(size = 1.2, colour = "#237F87") +
  facet_wrap(~ Assay, scales = "free_y", ncol = 2) +
  labs(title = "Primary ANCOVA: Cook's distance",
       subtitle = "Dashed line: 4/n screening threshold (not an exclusion rule)",
       x = "Participant index within protein", y = "Cook's distance") +
  theme_bw(base_size = 12)
save_fig(p_cook, "04_nominal_protein_cooks_distance.png", 13,
         4 * ceiling(length(selected)/2) + 1)

p_loo <- ggplot(diagnostics, aes(LeaveOneOutBeta, Assay)) +
  geom_point(alpha = .35, size = 1.2, colour = "#237F87",
             position = position_jitter(height = .13, width = 0)) +
  geom_point(data = influence, aes(x = Beta, y = Assay),
             inherit.aes = FALSE, shape = 18, colour = "#BA634A", size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  labs(title = "Leave-one-out treatment effect sensitivity",
       subtitle = "Each small point excludes one participant; diamonds = full-data estimates",
       x = "Treatment beta (eptinezumab - placebo), NPX", y = NULL) +
  theme_bw(base_size = 12)
save_fig(p_loo, "05_nominal_protein_leave_one_out.png", 12, 7)

main_summary <- primary %>%
  select(OlinkID, Assay, N_total, Beta, SE, CI_lower, CI_upper, p_value,
         FDR_BH, Significant_FDR05, Mean_change_placebo,
         Mean_change_eptinezumab) %>%
  arrange(p_value)

model_summary <- bind_rows(lapply(names(model_results), function(nm) {
  x <- model_results[[nm]]
  tibble(Model = nm, N = x$N_total[1], Proteins = nrow(x),
         Nominal_p05 = sum(x$p_value < .05, na.rm = TRUE),
         FDR05 = sum(x$FDR_BH < .05, na.rm = TRUE),
         Minimum_p = min(x$p_value, na.rm = TRUE),
         Minimum_FDR = min(x$FDR_BH, na.rm = TRUE))
}))

model_sheets$adjusted_baseline$Model_overview <- model_summary
model_sheets$adjusted_baseline$Influence_summary <- influence
model_sheets$adjusted_baseline$Individual_diagnostics <- diagnostics

write_model_workbook <- function(sheets, file) {
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    header <- openxlsx::createStyle(fgFill = "#243746", fontColour = "#FFFFFF",
                                    textDecoration = "bold", wrapText = TRUE)
    number_style <- openxlsx::createStyle(numFmt = "0.0000")
    p_style <- openxlsx::createStyle(numFmt = "0.0000E+00")
    for (sheet_name in names(sheets)) {
      df <- as.data.frame(sheets[[sheet_name]])
      openxlsx::addWorksheet(wb, sheet_name)
      openxlsx::writeData(wb, sheet_name, df, headerStyle = header,
                          withFilter = ncol(df) > 1)
      openxlsx::freezePane(wb, sheet_name, firstActiveRow = 2)
      if (ncol(df) > 0) {
        widths <- vapply(seq_along(df), function(j) {
          col <- as.character(df[[j]])
          col <- col[!is.na(col)]
          observed <- if (length(col)) max(nchar(utils::head(col, 100)), na.rm = TRUE) else 8
          max(14, min(52, max(nchar(names(df)[j]), observed) + 2))
        }, numeric(1))
        openxlsx::setColWidths(wb, sheet_name, cols = seq_along(df), widths = widths)
      }
      if (nrow(df) > 0) {
        numeric_cols <- which(vapply(df, is.numeric, logical(1)))
        for (j in numeric_cols) {
          nm <- names(df)[j]
          style <- if (grepl("(^p_value$|^FDR_BH$|^p_|^FDR_|_p$|_FDR$|Minimum_p|Minimum_FDR)", nm)) p_style else number_style
          openxlsx::addStyle(wb, sheet_name, style, rows = 2:(nrow(df) + 1),
                             cols = j, gridExpand = TRUE, stack = TRUE)
        }
      }
    }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  } else {
    writexl::write_xlsx(sheets, path = file)
  }
}

for (nm in names(model_sheets)) {
  path <- file.path(model_specs[[nm]]$table_dir, paste0("CAT_", nm, "_Results.xlsx"))
  write_model_workbook(model_sheets[[nm]], path)
  message("Saved: ", path)
}

writeLines(capture.output(sessionInfo()),
           file.path(analysis_dir, "CAT_Analysis1_sessionInfo.txt"))

print(model_summary)
