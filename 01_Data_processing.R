# ============================================================
# CAT TRIAL | OLINK EXPLORE 384 INFLAMMATION | QC WORKFLOW
# Visit 2 = Week 0; Visit 4 = Week 24
# Output: QC_results/Figures/*.png and QC_results/Tables/CAT_QC_All_Tables.xlsx
# Separate protein-filtered input: Analysis_1/CAT_Analysis1_75pctLOD_paired.xlsx
# ============================================================
# 1. Packages and file paths ---------------------------------
library(OlinkAnalyze)
library(dplyr)
library(tidyr)
library(stringr)
library(readxl)
library(ggplot2)
library(writexl)  

olink_path <- "L:/Auditdata/CAT-Trial/TMF - Investigator Site File/18. Databehandling/01 Raw data/Olink data/BF145-1360_NPX_2026-08-26_new.csv"
clinical_path <- "L:/Auditdata/CAT-Trial/TMF - Investigator Site File/18. Databehandling/05 Analysis data/cat_master_wide_ITT_v5_2026-10-19.xlsx"
fixed_lod_path <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript/Explore 3072_Fixed LOD_2024-12-19.csv"

# Figures and tables saved 
output_dir <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript/QC_results"
figure_dir <- file.path(output_dir, "Figures")
table_dir  <- file.path(output_dir, "Tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir,  recursive = TRUE, showWarnings = FALSE)
analysis_dir <- file.path(dirname(output_dir), "Analysis_1")

dir.create(
  analysis_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

excel_path <- file.path(
  analysis_dir,
  "CAT_Analysis1_75pctLOD_paired.xlsx"
)
# Consistent CAT trial QC plotting theme.
cat_theme <- function(base_size = 15) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(size = 23, face = "bold", margin = margin(b = 8)),
      plot.subtitle = element_text(size = 15, colour = "grey35", margin = margin(b = 12)),
      axis.title = element_text(size = 19, face = "bold"),
      axis.text = element_text(size = 16, colour = "grey20"),
      strip.text = element_text(size = 17, face = "bold"),
      legend.title = element_text(size = 18, face = "bold"),
      legend.text = element_text(size = 16),
      plot.caption = element_text(size = 11, colour = "grey40"),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.35),
      panel.grid.minor = element_blank(),
      panel.spacing = grid::unit(1.1, "lines"),
      plot.margin = margin(16, 20, 16, 16)
    )
}

save_fig <- function(plot, filename, width = 9, height = 6) {
  ggsave(file.path(figure_dir, filename), plot = plot,
         width = width, height = height, units = "in", dpi = 300,
         bg = "white")
  print(plot)
}
qc_tables <- list()
qc_keep <- c(
  "00_QC_summary", "01_plate_allocation", "02_patient_pairing",
  "03_sample_NPX_median_IQR", "04_normalization_plate_differences",
  "05_paired_normalization_summary", "06_detection_overall",
  "PCA_centre_treatment_allocation", "PCA_centre_PC1_PC2_quantitative_checks",
  "Protein_correlations_summary", "Protein_correlations_all_pairs"
)

save_tbl <- function(data, filename) {
  stem <- sub("\\.csv$", "", filename, ignore.case = TRUE)
  if (!stem %in% qc_keep) return(invisible(NULL))
  sheet <- substr(stem, 1, 31)
  qc_tables[[sheet]] <<- as.data.frame(data)
  invisible(NULL)
}

# 2. Read original data and select valid biological assays ----
olink_raw <- read_npx(olink_path)
clinical_data <- read_excel(clinical_path)

olink_qc <- olink_raw %>%
  filter(SampleType == "SAMPLE", AssayType == "assay",
         SampleQC == "PASS", AssayQC == "PASS") %>%
  mutate(
    PatientID = str_extract(SampleID, "^\\d+"),
    Visit = str_match(str_to_lower(SampleID), "visit\\s*(\\d+)")[, 2]
  )

clinical_qc <- clinical_data %>%
  transmute(
    PatientID = str_trim(as.character(master_id)),
    Treatment = treatment,
    TreatmentLabel = treatment_label,
    Age = age,
    Sex = sex_label,
    BMI = bmi_c,
    ITT = inclusion_final
  )

olink_metadata <- olink_qc %>%
  distinct(SampleID, PatientID, Visit, PlateID) %>%
  left_join(clinical_qc, by = "PatientID", relationship = "many-to-one")

olink_analysis_qc <- olink_qc %>%
  left_join(olink_metadata %>% select(SampleID, TreatmentLabel),
            by = "SampleID", relationship = "many-to-one")

# 3. Sample and plate allocation -----------------------------
plate_allocation <- olink_metadata %>%
  count(PlateID, TreatmentLabel, Visit, name = "n_samples")

patient_plates <- olink_metadata %>%
  group_by(PatientID) %>%
  summarise(n_visits = n_distinct(Visit),
            n_plates = n_distinct(PlateID), .groups = "drop")

save_tbl(plate_allocation, "01_plate_allocation.csv")
save_tbl(patient_plates %>% count(n_visits, n_plates), "02_patient_pairing.csv")

p_allocation <- ggplot(
  olink_metadata %>%
    mutate(
      Plate = case_when(
        grepl("Plate 1", PlateID) ~ "Plate 1",
        grepl("Plate 2", PlateID) ~ "Plate 2",
        TRUE ~ as.character(PlateID)
      ),
      Plate = factor(Plate, levels = c("Plate 1", "Plate 2"))
    ),
  aes(x = Plate, fill = TreatmentLabel)
) +
  geom_bar(position = "dodge") +
  facet_wrap(
    ~ Visit,
    labeller = labeller(Visit = c(`2` = "Week 0", `4` = "Week 24"))
  ) +
  labs(
    title = "Treatment allocation across Olink plates",
    x = "",
    y = "Number of samples",
    fill = "Treatment"
  ) +
  cat_theme()

save_fig(p_allocation, "01_plate_allocation.png", width = 11, height = 7)

# 4. NPX distributions, sample variability and PCA -----------
olink_qc_plot <- olink_qc %>%
  mutate(
    PlateSimple = case_when(
      grepl("Plate 1", PlateID) ~ "Plate 1",
      grepl("Plate 2", PlateID) ~ "Plate 2",
      TRUE ~ as.character(PlateID)
    ),
    PlateSimple = factor(PlateSimple, levels = c("Plate 1", "Plate 2"))
  )

p_dist <- olink_dist_plot(olink_qc_plot, color_g = "PlateSimple") +
  labs(
    title = "Sample-wise NPX distributions",
    x = "Samples",
    y = "NPX",
    colour = "Plate",
    fill = "Plate"
  ) +
  cat_theme() +
  theme(plot.title = element_text(size = 24, face = "bold", hjust = 0),
        axis.title.x = element_text(size = 20, face = "bold"),
        axis.title.y = element_text(size = 20, face = "bold"),
        axis.text.y = element_text(size = 17),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 16),
        legend.key.size = grid::unit(1.2, "cm"),
        strip.text = element_blank(),
        strip.background = element_blank()
  )

save_fig(p_dist, "02_NPX_distributions.png", width = 14, height = 8)

# Figure 3: Sample median versus IQR

sample_qc <- olink_qc %>%
  mutate(
    PlateSimple = case_when(
      grepl("Plate 1", PlateID) ~ "Plate 1",
      grepl("Plate 2", PlateID) ~ "Plate 2",
      TRUE ~ as.character(PlateID)
    ),
    PlateSimple = factor(PlateSimple, levels = c("Plate 1", "Plate 2"))
  ) %>%
  group_by(SampleID, PlateSimple) %>%
  summarise(
    SampleMedian = median(NPX, na.rm = TRUE),
    SampleIQR = IQR(NPX, na.rm = TRUE),
    .groups = "drop"
  )

median_limits <- boxplot.stats(sample_qc$SampleMedian)$stats[c(1, 5)]
iqr_limits <- boxplot.stats(sample_qc$SampleIQR)$stats[c(1, 5)]

p_qc <- ggplot(
  sample_qc,
  aes(x = SampleMedian, y = SampleIQR, colour = PlateSimple)
) +
  geom_point(size = 3.2, alpha = 0.9) +
  geom_vline(
    xintercept = median_limits,
    linetype = "dashed",
    colour = "grey60",
    linewidth = 0.7
  ) +
  geom_hline(
    yintercept = iqr_limits,
    linetype = "dashed",
    colour = "grey60",
    linewidth = 0.7
  ) +
  scale_colour_manual(
    values = c(
      "Plate 1" = "#00BFC4",
      "Plate 2" = "#F8766D"
    )
  ) +
  labs(
    title = "Sample median versus IQR",
    x = "Sample median NPX",
    y = "Sample IQR",
    colour = "Plate"
  ) +
  cat_theme(base_size = 17) +
  theme(
    plot.title = element_text(
      size = 28, face = "bold",
      margin = margin(b = 14)
    ),
    axis.title.x = element_text(
      size = 24, face = "bold",
      margin = margin(t = 12)
    ),
    axis.title.y = element_text(
      size = 24, face = "bold",
      margin = margin(r = 12)
    ),
    axis.text.x = element_text(size = 19),
    axis.text.y = element_text(size = 19),
    legend.title = element_text(size = 22, face = "bold"),
    legend.text = element_text(size = 19),
    legend.key.size = grid::unit(1.2, "cm"),
    legend.spacing.y = grid::unit(0.4, "cm"),
    plot.margin = margin(20, 25, 20, 20)
  )

save_fig(
  p_qc,
  "03_sample_median_IQR.png",
  width = 12,
  height = 8
)
sample_qc_summary <- olink_qc %>%
  group_by(SampleID, PatientID, Visit, PlateID) %>%
  summarise(Median_NPX = median(NPX), IQR_NPX = IQR(NPX), .groups = "drop") %>%
  arrange(desc(IQR_NPX))
save_tbl(sample_qc_summary, "03_sample_NPX_median_IQR.csv")

# 4. Pre-LOD PCA -------------------------------------------------
pre_wide <- olink_qc %>%
  select(SampleID, OlinkID, NPX) %>%
  pivot_wider(names_from = OlinkID, values_from = NPX)
pre_mat <- as.matrix(select(pre_wide, -SampleID))
rownames(pre_mat) <- pre_wide$SampleID
pre_sd <- apply(pre_mat, 2, sd, na.rm = TRUE)
pre_mat <- pre_mat[, is.finite(pre_sd) & pre_sd > 0 & colSums(!is.finite(pre_mat)) == 0, drop = FALSE]
pre_pca <- prcomp(pre_mat, center = TRUE, scale. = TRUE)
pre_var <- 100 * pre_pca$sdev^2 / sum(pre_pca$sdev^2)
pre_scores <- tibble(SampleID = rownames(pre_pca$x), PC1 = pre_pca$x[,1], PC2 = pre_pca$x[,2]) %>%
  left_join(olink_metadata %>% select(SampleID, PatientID, PlateID, Visit, TreatmentLabel, Sex, Age, BMI), by = "SampleID") %>%
  left_join(clinical_data %>% transmute(PatientID = str_trim(as.character(master_id)), StudyCenter = as.character(center_label)), by = "PatientID") %>%
  mutate(Plate = case_when(grepl("Plate 1", PlateID) ~ "Plate 1", grepl("Plate 2", PlateID) ~ "Plate 2", TRUE ~ as.character(PlateID)),
         VisitLabel = factor(recode(Visit, `2` = "Week 0", `4` = "Week 24"), levels = c("Week 0", "Week 24")))

pca_style <- cat_theme(17) + theme(
  plot.title = element_text(size = 25, face = "bold"),
  axis.title = element_text(size = 21, face = "bold"),
  axis.text = element_text(size = 17),
  legend.title = element_text(size = 19, face = "bold"),
  legend.text = element_text(size = 17),
  strip.text = element_text(size = 18, face = "bold"))
pca_palette <- c("#F8766D", "#00BFC4")

pre_base <- ggplot(pre_scores, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  labs(x = sprintf("PC1 (%.1f%%)", pre_var[1]), y = sprintf("PC2 (%.1f%%)", pre_var[2])) + pca_style

pre_specs <- list(
  list(v = "Plate", label = "Plate", title = "Pre-LOD PCA by plate", file = "04_PreLOD_PCA_plate.png"),
  list(v = "VisitLabel", label = "Visit", title = "Pre-LOD PCA by visit", file = "05_PreLOD_PCA_visit.png"),
  list(v = "TreatmentLabel", label = "Treatment", title = "Pre-LOD PCA by treatment", file = "06_PreLOD_PCA_treatment.png"),
  list(v = "StudyCenter", label = "Study centre", title = "Pre-LOD PCA by centre", file = "07_PreLOD_PCA_centre.png"),
  list(v = "Sex", label = "Sex", title = "Pre-LOD PCA by sex", file = "08_PreLOD_PCA_sex.png")
)
for (z in pre_specs) {
  p <- pre_base + geom_point(aes(colour = .data[[z$v]]), size = 3.1, alpha = .85) +
    scale_colour_discrete(name = z$label) + labs(title = z$title)
  save_fig(p, z$file, 12, 8)
}
for (z in list(list(v = "Age", t = "age", f = "09_PreLOD_PCA_age.png"),
               list(v = "BMI", t = "BMI", f = "10_PreLOD_PCA_BMI.png"))) {
  p <- pre_base + geom_point(aes(colour = .data[[z$v]]), size = 3.1, alpha = .85) +
    scale_colour_viridis_c(na.value = "grey75", name = z$v) +
    labs(title = paste("Pre-LOD PCA by", z$t))
  save_fig(p, z$f, 12, 8)
}

# 5. Normalization comparison -------------------------------
# Plate-level mean differences by assay (intensity-normalized assays only).
plate_protein_summary <- olink_qc %>%
  filter(Normalization == "Intensity",
         is.finite(NPX), is.finite(PCNormalizedNPX)) %>%
  mutate(Plate = case_when(
    grepl("^Plate 1", PlateID) ~ "Plate1",
    grepl("^Plate 2", PlateID) ~ "Plate2",
    TRUE ~ NA_character_
  )) %>%
  group_by(OlinkID, Assay, Plate) %>%
  summarise(Mean_PC = mean(PCNormalizedNPX),
            Mean_Intensity = mean(NPX), .groups = "drop")


plate_comparison <- plate_protein_summary %>%
  pivot_wider(id_cols = c(OlinkID, Assay), names_from = Plate,
              values_from = c(Mean_PC, Mean_Intensity)) %>%
  mutate(Difference_PC = Mean_PC_Plate2 - Mean_PC_Plate1,
         Difference_Intensity = Mean_Intensity_Plate2 - Mean_Intensity_Plate1)
save_tbl(plate_comparison, "04_normalization_plate_differences.csv")

p_normalization <- ggplot(
  plate_comparison,
  aes(x = Difference_PC, y = Difference_Intensity)
) +
  geom_point(alpha = 0.6, size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  labs(
    title = "Protein-specific plate differences",
    subtitle = "Plate-control versus intensity normalization",
    x = "Plate difference (PC-normalized NPX)",
    y = "Plate difference (intensity-normalized NPX)"
  ) +
  cat_theme() +
  theme(
    plot.title = element_text(
      size = 36, face = "bold",
      margin = margin(b = 14)
    ),
    plot.subtitle = element_text(
      size = 25,
      margin = margin(b = 16)
    ),
    axis.title.x = element_text(
      size = 28, face = "bold",
      margin = margin(t = 14)
    ),
    axis.title.y = element_text(
      size = 28, face = "bold",
      margin = margin(r = 14)
    ),
    axis.text.x = element_text(size = 23),
    axis.text.y = element_text(size = 23),
    plot.margin = margin(20, 25, 20, 20)
  )

save_fig(p_normalization, "11_normalization_plate_differences.png", width = 10, height = 7)

# 6. Fixed LOD and detection rates ---------------------------
# NCLOD is intentionally NOT attempted: too few negative controls. (bellow 10)
fixed_lod <- read.csv2(fixed_lod_path, dec = ".",
                       stringsAsFactors = FALSE)
reference_id <- unique(olink_qc$DataAnalysisRefID)

fixed_lod_matching <- fixed_lod %>%
  filter(DataAnalysisRefID == reference_id, is.finite(LODNPX)) %>%
  distinct(OlinkID)

olink_lod_data <- olink_lod(data = olink_raw,
                            lod_file_path = fixed_lod_path,
                            lod_method = "FixedLOD")

olink_detection <- olink_lod_data %>%
  filter(SampleType == "SAMPLE", AssayType == "assay",
         SampleQC == "PASS", AssayQC == "PASS") %>%
  mutate(AboveLOD = NPX >= LOD) %>%
  left_join(olink_metadata %>% select(SampleID, PatientID, Visit, TreatmentLabel),
            by = "SampleID", relationship = "many-to-one")


protein_detection <- olink_detection %>%
  group_by(OlinkID, Assay) %>%
  summarise(n_samples = n(), n_above_LOD = sum(AboveLOD),
            pct_above_LOD = 100 * mean(AboveLOD), .groups = "drop") %>%
  arrange(pct_above_LOD)
save_tbl(protein_detection, "06_detection_overall.csv")

p_detection <- ggplot(protein_detection, aes(x = pct_above_LOD)) +
  geom_histogram(
    binwidth = 5,
    boundary = 0,
    fill = "steelblue",
    colour = "white"
  ) +
  geom_text(
    stat = "bin",
    binwidth = 5,
    boundary = 0,
    aes(
      y = after_stat(count),
      label = after_stat(ifelse(count > 0, count, ""))
    ),
    vjust = -0.6,
    size = 8,
    fontface = "bold"
  ) +
  labs(
    title = "Protein detection rates",
    x = "Samples above LOD (%)",
    y = "Number of proteins"
  ) +
  scale_x_continuous(
    breaks = seq(0, 100, 20),
    limits = c(0, 100),
    expand = expansion(mult = c(0, 0.01))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  cat_theme() +
  theme(
    plot.title = element_text(
      size = 42, face = "bold",
      margin = margin(b = 20)
    ),
    axis.title.x = element_text(
      size = 32, face = "bold",
      margin = margin(t = 16)
    ),
    axis.title.y = element_text(
      size = 32, face = "bold",
      margin = margin(r = 16)
    ),
    axis.text.x = element_text(size = 27),
    axis.text.y = element_text(size = 27),
    plot.margin = margin(20, 25, 20, 20)
  )

save_fig(p_detection, "12_detection_rate_histogram.png", width = 10, height = 7)

baseline_detection <- olink_detection %>%
  filter(Visit == "2") %>%
  group_by(OlinkID, Assay) %>%
  summarise(n_samples = n(), pct_above_LOD = 100 * mean(AboveLOD),
            .groups = "drop") %>%
  arrange(pct_above_LOD)
save_tbl(baseline_detection, "07_detection_baseline.csv")

visit_detection <- olink_detection %>%
  group_by(OlinkID, Assay, Visit) %>%
  summarise(pct_above_LOD = 100 * mean(AboveLOD), .groups = "drop") %>%
  pivot_wider(names_from = Visit, values_from = pct_above_LOD,
              names_prefix = "Visit_") %>%
  mutate(Detection_change = Visit_4 - Visit_2) %>%
  arrange(desc(abs(Detection_change)))
save_tbl(visit_detection, "08_detection_by_visit.csv")

detection_by_group <- olink_detection %>%
  group_by(OlinkID, Assay, TreatmentLabel, Visit) %>%
  summarise(n_samples = n(), n_above_LOD = sum(AboveLOD),
            pct_above_LOD = 100 * mean(AboveLOD), .groups = "drop")
save_tbl(detection_by_group, "09_detection_by_treatment_visit.csv")

# 6B. Compare protein detection between treatment groups -----------------
# Each point represents one protein; panels show Week 0 and Week 24.
detection_comparison <- detection_by_group %>%
  select(OlinkID, Assay, Visit, TreatmentLabel, pct_above_LOD) %>%
  pivot_wider(names_from = TreatmentLabel, values_from = pct_above_LOD) %>%
  mutate(VisitLabel = factor(Visit, levels = c("2", "4"),
                             labels = c("Week 0", "Week 24")))


p_detection_comparison <- ggplot(detection_comparison,
                                 aes(x = Placebo, y = Eptinezumab)) +
  geom_point(alpha = 0.45, size = 1.6,
             position = position_jitter(width = 0.35, height = 0.35, seed = 1)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  facet_wrap(~ VisitLabel) +
  coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
  labs(title = "Protein detection rates by treatment group",
       x = "Placebo: samples above LOD (%)",
       y = "Eptinezumab: samples above LOD (%)") +
  cat_theme()

save_fig(p_detection_comparison, "13_detection_by_treatment.png",
         width = 11, height = 5)


baseline_by_treatment <- olink_detection %>%
  filter(Visit == "2") %>%
  group_by(OlinkID, Assay, TreatmentLabel) %>%
  summarise(pct_above_LOD = 100 * mean(AboveLOD), .groups = "drop") %>%
  pivot_wider(names_from = TreatmentLabel, values_from = pct_above_LOD) %>%
  mutate(Difference = Eptinezumab - Placebo) %>%
  arrange(desc(abs(Difference)))
save_tbl(baseline_by_treatment, "10_detection_baseline_by_treatment.csv")

# Summary for QC record (no automatic assay filtering).
qc_summary <- tibble(
  samples = n_distinct(olink_qc$SampleID),
  participants = n_distinct(olink_qc$PatientID),
  paired_participants = sum(patient_plates$n_visits == 2L),
  proteins = n_distinct(olink_qc$OlinkID),
  measurements = nrow(olink_qc),
  nonfinite_NPX = sum(!is.finite(olink_qc$NPX)),
  valid_LOD = sum(is.finite(olink_detection$LOD)),
  proteins_baseline_detection_ge_50 = sum(baseline_detection$pct_above_LOD >= 50),
  proteins_baseline_detection_ge_75 = sum(baseline_detection$pct_above_LOD >= 75),
  proteins_baseline_detection_ge_90 = sum(baseline_detection$pct_above_LOD >= 90)
)
save_tbl(qc_summary, "00_QC_summary.csv")
print(qc_summary)
message("QC complete. Figures: ", figure_dir, " | Tables: ", table_dir)


# 7A. Define proteins BEFORE treatment testing based on all Week 0 samples.
protein_flow <- baseline_detection %>%
  mutate(
    Meets_75pct_LOD = pct_above_LOD >= 75,
    Protein_status = if_else(Meets_75pct_LOD,
                             "Included - baseline detection >=75%",
                             "Excluded - baseline detection <75%")
  ) %>%
  arrange(desc(Meets_75pct_LOD), desc(pct_above_LOD), Assay)
selected_ids <- protein_flow %>% filter(Meets_75pct_LOD) %>% pull(OlinkID)


# 7B. Participant-level accounting based on all QC-passed Olink samples.
participant_flow <- olink_metadata %>%
  group_by(PatientID) %>%
  summarise(
    TreatmentLabel = first(TreatmentLabel),
    Has_Week0 = any(Visit == "2"),
    Has_Week24 = any(Visit == "4"),
    n_proteomics_samples = n_distinct(SampleID),
    PlateID = paste(unique(PlateID), collapse = "; "),
    .groups = "drop"
  ) %>%
  mutate(
    Analysis1_included = Has_Week0 & Has_Week24,
    Exclusion_reason = case_when(
      Analysis1_included ~ "Included - paired Week 0 and Week 24",
      !Has_Week0 & Has_Week24 ~ "Excluded - no Week 0 proteomics",
      Has_Week0 & !Has_Week24 ~ "Excluded - no Week 24 proteomics",
      TRUE ~ "Excluded - neither visit present"
    )
  ) %>%
  left_join(
    clinical_qc %>% select(PatientID, Treatment, Age, Sex, BMI, ITT),
    by = "PatientID", relationship = "one-to-one"
  ) %>%
  arrange(desc(Analysis1_included), TreatmentLabel, PatientID)

participant_counts <- participant_flow %>%
  group_by(TreatmentLabel) %>%
  summarise(
    n_with_proteomics = n(),
    n_week0 = sum(Has_Week0),
    n_week24 = sum(Has_Week24),
    n_paired_included = sum(Analysis1_included),
    n_excluded_incomplete_pair = sum(!Analysis1_included),
    .groups = "drop"
  )
participant_counts <- bind_rows(
  participant_counts,
  participant_counts %>% summarise(
    TreatmentLabel = "TOTAL",
    across(where(is.numeric), sum)
  )
)

# 7C. Identify the exact diabetes type field in the clinical file.
diabetes_type_col <- "diabtype_label"

clinical_analysis <- clinical_data %>%
  transmute(
    PatientID = str_trim(as.character(master_id)),
    TreatmentLabel_clinical = as.character(treatment_label),
    Age_clinical = age,
    Sex_clinical = as.character(sex_label),
    DiabetesType = as.character(.data[[diabetes_type_col]]),
    BMI_clinical = bmi_c,
    # Additional PRETREATMENT covariates for sensitivity/exploratory models.
    StudyCenter = as.character(center_label),
    BaselineNRS = nrs_wk_0,
    HbA1c = hba1c,
    eGFR = egfr,
    UACR = uacr,
    CRP = crp,
    SmokingStatus = as.character(tobac_label),
    DiabetesDuration = diabdur
  )

participant_flow <- participant_flow %>%
  left_join(clinical_analysis %>%
              select(PatientID, DiabetesType, StudyCenter, BaselineNRS,
                     HbA1c, eGFR, UACR, CRP, SmokingStatus, DiabetesDuration),
            by = "PatientID", relationship = "one-to-one")

# 7D. One row per patient x protein; paired NPX columns
analysis1_data <- olink_qc %>%
  filter(PatientID %in% participant_flow$PatientID[participant_flow$Analysis1_included],
         OlinkID %in% selected_ids) %>%
  select(PatientID, Visit, OlinkID, Assay, PlateID, NPX) %>%
  mutate(Visit = recode(Visit, `2` = "Week0", `4` = "Week24")) %>%
  pivot_wider(
    id_cols = c(PatientID, OlinkID, Assay, PlateID),
    names_from = Visit, values_from = NPX,
    names_glue = "{Visit}_NPX"
  ) %>%
  left_join(
    participant_flow %>%
      select(PatientID, TreatmentLabel, Treatment, Age, Sex, DiabetesType, BMI, ITT,
             StudyCenter, BaselineNRS, HbA1c, eGFR, UACR, CRP,
             SmokingStatus, DiabetesDuration),
    by = "PatientID", relationship = "many-to-one"
  ) %>%
  mutate(Change_NPX = Week24_NPX - Week0_NPX) %>%
  relocate(PatientID, TreatmentLabel, Treatment, DiabetesType, Sex,
           Age, BMI, ITT, StudyCenter, BaselineNRS, HbA1c, eGFR,
           UACR, CRP, SmokingStatus, DiabetesDuration,
           PlateID, OlinkID, Assay, Week0_NPX, Week24_NPX, Change_NPX) %>%
  arrange(OlinkID, PatientID)


# 7. Post-LOD PCA ------------------------------------------------
post_meta <- analysis1_data %>%
  distinct(PatientID, TreatmentLabel, StudyCenter, Sex, Age, BMI, UACR, PlateID) %>%
  arrange(PatientID) %>%
  mutate(PatientID = as.character(PatientID),
         Plate = case_when(grepl("Plate 1", PlateID) ~ "Plate 1", grepl("Plate 2", PlateID) ~ "Plate 2", TRUE ~ as.character(PlateID)),
         UACR = suppressWarnings(as.numeric(UACR)),
         log10_UACR = if_else(is.finite(UACR) & UACR > 0, log10(UACR), NA_real_))

post_base_wide <- analysis1_data %>%
  select(PatientID, OlinkID, Week0_NPX) %>%
  pivot_wider(names_from = OlinkID, values_from = Week0_NPX) %>%
  arrange(PatientID)
post_follow_wide <- analysis1_data %>%
  select(PatientID, OlinkID, Week24_NPX) %>%
  pivot_wider(names_from = OlinkID, values_from = Week24_NPX) %>%
  arrange(PatientID)
post_base <- as.matrix(select(post_base_wide, -PatientID))
post_follow <- as.matrix(select(post_follow_wide, -PatientID))
post_sd <- apply(post_base, 2, sd)
post_keep <- is.finite(post_sd) & post_sd > 0 & colSums(!is.finite(post_base)) == 0 & colSums(!is.finite(post_follow)) == 0
post_base <- post_base[, post_keep, drop = FALSE]
post_follow <- post_follow[, colnames(post_base), drop = FALSE]
post_pca <- prcomp(post_base, center = TRUE, scale. = TRUE)
post_projected <- predict(post_pca, newdata = post_follow)
post_var <- 100 * post_pca$sdev^2 / sum(post_pca$sdev^2)
post_scores <- bind_rows(
  post_meta %>% mutate(VisitLabel = "Week 0", PC1 = as.numeric(post_pca$x[,1]), PC2 = as.numeric(post_pca$x[,2])),
  post_meta %>% mutate(VisitLabel = "Week 24", PC1 = as.numeric(post_projected[,1]), PC2 = as.numeric(post_projected[,2]))
) %>% mutate(VisitLabel = factor(VisitLabel, levels = c("Week 0", "Week 24")))

post_base_plot <- ggplot(post_scores, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  labs(x = sprintf("Baseline PC1 (%.1f%%)", post_var[1]),
       y = sprintf("Baseline PC2 (%.1f%%)", post_var[2])) + pca_style

p_connected <- post_base_plot +
  geom_line(aes(group = PatientID), colour = "grey55", alpha = .28, linewidth = .45) +
  geom_point(aes(colour = VisitLabel), size = 2.8, alpha = .8) +
  scale_colour_manual(values = c("Week 0" = "#F8766D", "Week 24" = "#00BFC4")) +
  labs(title = "Post-LOD PCA: paired changes", colour = "Visit")
save_fig(p_connected, "14_PostLOD_PCA_paired.png", 12, 8)

post_discrete <- list(
  list(v = "TreatmentLabel", label = "Treatment", title = "treatment", f = "15_PostLOD_PCA_treatment.png"),
  list(v = "StudyCenter", label = "Study centre", title = "study centre", f = "16_PostLOD_PCA_centre.png"),
  list(v = "Plate", label = "Plate", title = "plate", f = "17_PostLOD_PCA_plate.png"),
  list(v = "Sex", label = "Sex", title = "sex", f = "18_PostLOD_PCA_sex.png")
)
for (z in post_discrete) {
  p <- post_base_plot +
    geom_point(aes(colour = .data[[z$v]]), size = 2.9, alpha = .85) +
    facet_wrap(~VisitLabel, nrow = 1) +
    labs(title = paste("Post-LOD PCA by", z$title), colour = z$label)
  save_fig(p, z$f, 14, 7)
}

# Post-LOD study-centre biplot: baseline-defined protein vectors and visit-specific ellipses.
protein_lookup <- analysis1_data %>% distinct(OlinkID, Assay)
centre_loadings <- tibble(
  OlinkID = rownames(post_pca$rotation),
  Loading_PC1 = unname(post_pca$rotation[, 1]),
  Loading_PC2 = unname(post_pca$rotation[, 2])
) %>%
  left_join(protein_lookup, by = "OlinkID") %>%
  mutate(Loading_strength = sqrt(Loading_PC1^2 + Loading_PC2^2)) %>%
  slice_max(Loading_strength, n = 10, with_ties = FALSE)

biplot_scale <- 0.27 * min(
  diff(range(post_scores$PC1)) / max(abs(centre_loadings$Loading_PC1)),
  diff(range(post_scores$PC2)) / max(abs(centre_loadings$Loading_PC2))
)
centre_loadings <- centre_loadings %>%
  mutate(Arrow_PC1 = Loading_PC1 * biplot_scale,
         Arrow_PC2 = Loading_PC2 * biplot_scale)

p_centre_biplot <- ggplot(post_scores, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  stat_ellipse(aes(colour = StudyCenter, group = StudyCenter),
               type = "norm", level = 0.95, linewidth = 1.1) +
  geom_point(aes(colour = StudyCenter), size = 2.7, alpha = 0.7) +
  geom_segment(data = centre_loadings,
               aes(x = 0, y = 0, xend = Arrow_PC1, yend = Arrow_PC2),
               inherit.aes = FALSE, colour = "grey15", linewidth = 0.7,
               arrow = grid::arrow(length = grid::unit(0.22, "cm"))) +
  geom_text(data = centre_loadings,
            aes(x = Arrow_PC1 * 1.09, y = Arrow_PC2 * 1.09, label = Assay),
            inherit.aes = FALSE, colour = "grey10", size = 4.7,
            fontface = "bold", check_overlap = TRUE) +
  facet_wrap(~VisitLabel, nrow = 1) +
  coord_equal(clip = "off") +
  labs(title = "Post-LOD PCA: study-centre biplot",
       subtitle = "95% data ellipses by centre | 10 strongest baseline protein vectors",
       x = sprintf("Baseline PC1 (%.1f%%)", post_var[1]),
       y = sprintf("Baseline PC2 (%.1f%%)", post_var[2]),
       colour = "Study centre") +
  pca_style +
  theme(plot.title = element_text(size = 30, face = "bold"),
        plot.subtitle = element_text(size = 19),
        axis.title = element_text(size = 23, face = "bold"),
        axis.text = element_text(size = 18),
        strip.text = element_text(size = 21, face = "bold"),
        legend.title = element_text(size = 20, face = "bold"),
        legend.text = element_text(size = 18),
        plot.margin = margin(22, 32, 22, 20))

save_fig(p_centre_biplot, "16b_PostLOD_PCA_Centre_biplot.png", 16, 8)

post_continuous <- list(
  list(v = "Age", label = "Age (years)", title = "age", f = "19_PostLOD_PCA_age.png"),
  list(v = "BMI", label = "BMI", title = "BMI", f = "20_PostLOD_PCA_BMI.png"),
  list(v = "log10_UACR", label = "log10 UACR", title = "baseline UACR", f = "21_PostLOD_PCA_UACR.png")
)
for (z in post_continuous) {
  p <- post_base_plot +
    geom_point(aes(colour = .data[[z$v]]), size = 2.9, alpha = .85) +
    scale_colour_viridis_c(option = "plasma", name = z$label, na.value = "grey75") +
    facet_wrap(~VisitLabel, nrow = 1) +
    labs(title = paste("Post-LOD PCA by", z$title))
  save_fig(p, z$f, 14, 7)
}

uacr_complete <- post_scores %>% filter(VisitLabel == "Week 0", is.finite(UACR))
uacr_pca_correlations <- tibble(
  Component = c("PC1", "PC2"),
  Variance_explained_pct = post_var[1:2],
  N_with_UACR = nrow(uacr_complete),
  Spearman_rho = c(cor(uacr_complete$UACR, uacr_complete$PC1, method = "spearman"),
                   cor(uacr_complete$UACR, uacr_complete$PC2, method = "spearman")),
  p_value = c(cor.test(uacr_complete$UACR, uacr_complete$PC1, method = "spearman", exact = FALSE)$p.value,
              cor.test(uacr_complete$UACR, uacr_complete$PC2, method = "spearman", exact = FALSE)$p.value))

centre_levels <- sort(unique(na.omit(post_scores$StudyCenter)))
centre_pc_checks <- bind_rows(lapply(c("Week 0", "Week 24"), function(v) {
  bind_rows(lapply(c("PC1", "PC2"), function(pc) {
    dd <- post_scores %>% filter(VisitLabel == v) %>% mutate(PC_score = .data[[pc]])
    group1 <- dd$PC_score[dd$StudyCenter == centre_levels[1]]
    group2 <- dd$PC_score[dd$StudyCenter == centre_levels[2]]
    pooled_sd <- sqrt(((length(group1) - 1) * var(group1) + (length(group2) - 1) * var(group2)) /
                        (length(group1) + length(group2) - 2))
    wt <- wilcox.test(PC_score ~ StudyCenter, data = dd, exact = FALSE)
    fit <- lm(PC_score ~ StudyCenter + TreatmentLabel, data = dd)
    coeff <- summary(fit)$coefficients
    term <- grep("^StudyCenter", rownames(coeff), value = TRUE)
    tibble(Visit = v, Component = pc, Centre_1 = centre_levels[1], Centre_2 = centre_levels[2],
           N_1 = length(group1), N_2 = length(group2), Mean_1 = mean(group1), Mean_2 = mean(group2),
           Median_1 = median(group1), Median_2 = median(group2),
           Standardized_mean_difference_2_minus_1 = if (is.finite(pooled_sd) && pooled_sd > 0)
             (mean(group2) - mean(group1)) / pooled_sd else NA_real_,
           Wilcoxon_p = wt$p.value,
           Centre_beta_adjusted_for_treatment = coeff[term, "Estimate"],
           Centre_p_adjusted_for_treatment = coeff[term, "Pr(>|t|)"])
  }))
})) %>%
  mutate(Wilcoxon_BH_four_tests = p.adjust(Wilcoxon_p, "BH"),
         Adjusted_BH_four_tests = p.adjust(Centre_p_adjusted_for_treatment, "BH"))
centre_allocation <- post_meta %>% count(StudyCenter, TreatmentLabel, name = "N_participants")
save_tbl(centre_allocation, "PCA_centre_treatment_allocation.csv")
save_tbl(centre_pc_checks, "PCA_centre_PC1_PC2_quantitative_checks.csv")

clinical_84 <- participant_flow %>% filter(Analysis1_included)
missing_covariates <- clinical_84 %>%
  summarise(n_paired = n(),
            missing_age = sum(is.na(Age)),
            missing_sex = sum(is.na(Sex)),
            missing_diabetes_type = sum(is.na(DiabetesType)),
            missing_bmi = sum(is.na(BMI)),
            missing_study_center = sum(is.na(StudyCenter)),
            missing_baseline_nrs = sum(is.na(BaselineNRS)),
            missing_hba1c = sum(is.na(HbA1c)),
            missing_egfr = sum(is.na(eGFR)),
            missing_uacr = sum(is.na(UACR)),
            missing_crp = sum(is.na(CRP)),
            missing_smoking_status = sum(is.na(SmokingStatus) | trimws(SmokingStatus) == ""),
            missing_diabetes_duration = sum(is.na(DiabetesDuration)))

# 7E. counts
flow_summary <- tibble(
  Stage = c("Randomized participants (as provided in trial summary)",
            "Participants represented in QC-passed Olink data",
            "Participants with Week 0 Olink proteomics",
            "Participants with Week 24 Olink proteomics",
            "Participants with both visits (Analysis 1)",
            "Participants excluded: missing one proteomics visit",
            "Proteins passing Olink QC",
            "Proteins retained: >=75% above Fixed LOD at baseline",
            "Proteins excluded: <75% above Fixed LOD at baseline",
            "Patient-protein rows in analysis-ready data"),
  N = c(90L, nrow(participant_flow),
        sum(participant_flow$Has_Week0), sum(participant_flow$Has_Week24),
        sum(participant_flow$Analysis1_included),
        sum(!participant_flow$Analysis1_included),
        nrow(protein_flow), sum(protein_flow$Meets_75pct_LOD),
        sum(!protein_flow$Meets_75pct_LOD), nrow(analysis1_data))
)



# Analysis-ready workbook.

excel_path <- file.path(analysis_dir, "CAT_Analysis1_75pctLOD_paired.xlsx")
write_xlsx(list(
  Flow_summary = flow_summary,
  Participant_counts = participant_counts,
  Participant_flow = participant_flow,
  Protein_filter = protein_flow,
  Missing_covariates = missing_covariates,
  Clinical_84 = clinical_84,
  Analysis1_ANCOVA = analysis1_data
), path = excel_path)


# 7F. Baseline protein correlations ---------------------------------------
cor_wide <- analysis1_data %>%
  select(PatientID, OlinkID, Week0_NPX) %>%
  pivot_wider(names_from = OlinkID, values_from = Week0_NPX) %>%
  arrange(PatientID)
cor_matrix <- as.matrix(select(cor_wide, -PatientID))


rho <- cor(cor_matrix, method = "spearman")
protein_names <- analysis1_data %>% distinct(OlinkID, Assay)
labels <- setNames(protein_names$Assay, protein_names$OlinkID)

cluster <- hclust(as.dist(1 - rho), method = "average")
ordered_ids <- colnames(rho)[cluster$order]
heatmap_df <- as.data.frame(as.table(rho), stringsAsFactors = FALSE) %>%
  rename(Protein_1 = Var1, Protein_2 = Var2, Spearman_rho = Freq) %>%
  mutate(
    Protein_1 = factor(Protein_1, levels = ordered_ids),
    Protein_2 = factor(Protein_2, levels = rev(ordered_ids))
  )

p_cor <- ggplot(
  heatmap_df,
  aes(Protein_1, Protein_2, fill = Spearman_rho)
) +
  geom_raster() +
  scale_fill_gradient2(
    low = "#28598A",
    mid = "white",
    high = "#B54D47",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman rho",
    breaks = c(-1, -0.5, 0, 0.5, 1),
    guide = guide_colorbar(
      barheight = grid::unit(10, "cm"),
      barwidth = grid::unit(1.2, "cm"),
      title.position = "top",
      title.hjust = 0
    )
  ) +
  coord_fixed() +
  labs(
    title = "Baseline protein correlations",
    subtitle = "274 proteins | 84 participants | Spearman rho | clustered",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(
      size = 36,
      face = "bold",
      margin = margin(b = 16)
    ),
    plot.subtitle = element_text(
      size = 24,
      margin = margin(b = 20)
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(
      size = 24,
      face = "bold"
    ),
    legend.text = element_text(size = 22),
    legend.position = "right",
    legend.box.margin = margin(l = 18),
    plot.margin = margin(25, 30, 25, 25)
  )

save_fig(
  p_cor,
  "22_Protein_correlations_heatmap.png",
  width = 12,
  height = 10
)

pair_idx <- which(upper.tri(rho), arr.ind = TRUE)
pairs <- tibble(
  OlinkID_1 = rownames(rho)[pair_idx[, 1]],
  OlinkID_2 = colnames(rho)[pair_idx[, 2]],
  Spearman_rho = rho[pair_idx]
) %>%
  mutate(Assay_1 = unname(labels[OlinkID_1]),
         Assay_2 = unname(labels[OlinkID_2]),
         Abs_rho = abs(Spearman_rho)) %>%
  arrange(desc(Abs_rho))

cor_summary <- tibble(
  N_participants = nrow(cor_matrix),
  N_proteins = ncol(cor_matrix),
  N_pairs = nrow(pairs),
  Median_rho = median(pairs$Spearman_rho),
  Median_abs_rho = median(pairs$Abs_rho),
  Percent_abs_rho_ge_0_5 = 100 * mean(pairs$Abs_rho >= .5),
  Percent_abs_rho_ge_0_7 = 100 * mean(pairs$Abs_rho >= .7),
  Percent_abs_rho_ge_0_9 = 100 * mean(pairs$Abs_rho >= .9)
)

p_dist <- ggplot(pairs, aes(x = Spearman_rho)) +
  geom_histogram(
    bins = 60,
    fill = "#237F87",
    colour = "white"
  ) +
  labs(
    title = "Distribution of baseline protein correlations",
    subtitle = "37,401 unique protein pairs",
    x = "Spearman rho",
    y = "Number of protein pairs"
  ) +
  cat_theme() +
  theme(
    plot.title = element_text(
      size = 36,
      face = "bold",
      margin = margin(b = 16)
    ),
    plot.subtitle = element_text(
      size = 25,
      margin = margin(b = 18)
    ),
    axis.title.x = element_text(
      size = 28,
      face = "bold",
      margin = margin(t = 14)
    ),
    axis.title.y = element_text(
      size = 28,
      face = "bold",
      margin = margin(r = 14)
    ),
    axis.text.x = element_text(size = 23),
    axis.text.y = element_text(size = 23),
    plot.margin = margin(20, 25, 20, 20)
  )

save_fig(
  p_dist,
  "23_Protein_correlations_distribution.png",
  width = 10,
  height = 7
)

save_tbl(cor_summary, "Protein_correlations_summary.csv")
save_tbl(pairs, "Protein_correlations_all_pairs.csv")


write_xlsx(qc_tables,
           file.path(table_dir, "CAT_QC_All_Tables.xlsx"))

print(flow_summary)
print(participant_counts)
print(missing_covariates)
# Session information
session_file <- file.path(output_dir, "CAT_QC_sessionInfo.txt")

writeLines(
  capture.output(sessionInfo()),
  con = session_file
)
message("Done HEE-HEE :)")
