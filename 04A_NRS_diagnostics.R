
# ============================================================
# CAT TRIAL – DISTRIBUTION OF NRS PAIN SCORES
# Baseline, Week 24 and change in NRS
# ============================================================

library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(tidyr)

# 1. PATHS ----------------------------------------------------

project_dir <- "C:/Users/CNAA0005/OneDrive - Region Hovedstaden/Projects/OLINK CAT/Rscript"

protein_file <- file.path(
  project_dir, "Analysis_1",
  "CAT_Analysis1_75pctLOD_paired.xlsx"
)

clinical_file <- "L:/Auditdata/CAT-Trial/TMF - Investigator Site File/18. Databehandling/05 Analysis data/cat_master_wide_ITT_v5_2026-10-19.xlsx"

output_dir <- file.path(
  project_dir, "Analysis_2",
  "00_NRS_Distribution"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# 2. LOAD DATA ------------------------------------------------

protein_raw <- read_excel(
  protein_file,
  sheet = "Analysis1_ANCOVA"
)

clinical_raw <- read_excel(clinical_file)

clinical <- clinical_raw %>%
  transmute(
    PatientID = str_trim(as.character(master_id)),
    Pain24 = suppressWarnings(as.numeric(nrs_wk_24))
  ) %>%
  distinct(PatientID, .keep_all = TRUE)


# 3. RECREATE LEVEL 1 COHORT ----------------------------------

dat <- protein_raw %>%
  mutate(
    PatientID = str_trim(as.character(PatientID)),
    NPX0 = suppressWarnings(as.numeric(Week0_NPX)),
    NPX24 = suppressWarnings(as.numeric(Week24_NPX)),
    Pain0 = suppressWarnings(as.numeric(BaselineNRS)),
    Age = suppressWarnings(as.numeric(Age)),
    BMI = suppressWarnings(as.numeric(BMI)),
    Sex = factor(as.character(Sex)),
    DiabetesType = factor(as.character(DiabetesType)),
    StudyCenter = factor(as.character(StudyCenter)),
    TreatmentLabel = factor(
      as.character(TreatmentLabel),
      levels = c("Placebo", "Eptinezumab")
    )
  ) %>%
  left_join(clinical, by = "PatientID", relationship = "many-to-one")

main_ids <- dat %>%
  distinct(
    PatientID, Pain0, Pain24, Age, Sex,
    BMI, DiabetesType, StudyCenter, TreatmentLabel
  ) %>%
  filter(
    is.finite(Pain0),
    is.finite(Pain24),
    is.finite(Age),
    is.finite(BMI),
    !is.na(Sex),
    !is.na(DiabetesType),
    !is.na(StudyCenter),
    !is.na(TreatmentLabel)
  ) %>%
  pull(PatientID)

# Retain patients with paired finite NPX measurements.
eligible_protein_patients <- dat %>%
  filter(
    PatientID %in% main_ids,
    is.finite(NPX0),
    is.finite(NPX24)
  ) %>%
  distinct(PatientID)

pain_data <- dat %>%
  semi_join(eligible_protein_patients, by = "PatientID") %>%
  distinct(PatientID, .keep_all = TRUE) %>%
  transmute(
    PatientID,
    Baseline_NRS = Pain0,
    Week24_NRS = Pain24,
    Change_NRS = Pain24 - Pain0
  )

cat("Number of patients:", nrow(pain_data), "\n")


# 4. SUMMARY STATISTICS ---------------------------------------

summary_table <- pain_data %>%
  pivot_longer(
    cols = c(Baseline_NRS, Week24_NRS, Change_NRS),
    names_to = "Measurement",
    values_to = "NRS"
  ) %>%
  group_by(Measurement) %>%
  summarise(
    N = n(),
    Mean = mean(NRS),
    SD = sd(NRS),
    Median = median(NRS),
    Q1 = quantile(NRS, 0.25),
    Q3 = quantile(NRS, 0.75),
    IQR = IQR(NRS),
    Min = min(NRS),
    Max = max(NRS),
    .groups = "drop"
  )

print(summary_table)


# 5. PREPARE DATA FOR PLOTTING --------------------------------

plot_data <- pain_data %>%
  pivot_longer(
    cols = c(Baseline_NRS, Week24_NRS, Change_NRS),
    names_to = "Measurement",
    values_to = "NRS"
  ) %>%
  mutate(
    Measurement = factor(
      Measurement,
      levels = c("Baseline_NRS", "Week24_NRS", "Change_NRS"),
      labels = c(
        "Baseline NRS",
        "Week 24 NRS",
        "Change in NRS (Week 24 - Baseline)"
      )
    )
  )


# 6. HISTOGRAMS -----------------------------------------------

p <- ggplot(plot_data, aes(x = NRS)) +
  geom_histogram(
    binwidth = 0.5,
    boundary = 0,
    fill = "#237F87",
    colour = "white",
    alpha = 0.85
  ) +
  geom_vline(
    data = plot_data %>%
      group_by(Measurement) %>%
      summarise(Median = median(NRS), .groups = "drop"),
    aes(xintercept = Median),
    colour = "#BA634A",
    linetype = "dashed",
    linewidth = 0.9
  ) +
  facet_wrap(~ Measurement, scales = "free_x", ncol = 3) +
  labs(
    title = "Distribution of NRS pain scores",
    subtitle = paste0(
      "(n = ",
      nrow(pain_data), ")"
    ),
    x = "NRS value",
    y = "Number of patients",
    caption = "Dashed line indicates the median"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p)

ggsave(
  file.path(output_dir, "NRS_Distribution_Histograms.png"),
  plot = p,
  width = 15,
  height = 5,
  dpi = 300,
  bg = "white"
)



# 7. SAVE SUMMARY ---------------------------------------------

library(openxlsx)

wb <- createWorkbook()

addWorksheet(wb, "NRS Summary")

writeData(
  wb,
  sheet = "NRS Summary",
  x = summary_table
)

# Header formatting
header_style <- createStyle(
  fgFill = "#243746",
  fontColour = "#FFFFFF",
  textDecoration = "bold"
)

addStyle(
  wb,
  sheet = "NRS Summary",
  style = header_style,
  rows = 1,
  cols = 1:ncol(summary_table),
  gridExpand = TRUE
)

# Display numeric values with two decimal places
number_style <- createStyle(
  numFmt = "0.00"
)

numeric_cols <- which(
  sapply(summary_table, is.numeric)
)

# Exclude N (patient count) from decimal formatting
numeric_cols <- setdiff(
  numeric_cols,
  which(names(summary_table) == "N")
)

addStyle(
  wb,
  sheet = "NRS Summary",
  style = number_style,
  rows = 2:(nrow(summary_table) + 1),
  cols = numeric_cols,
  gridExpand = TRUE
)

setColWidths(
  wb,
  sheet = "NRS Summary",
  cols = 1:ncol(summary_table),
  widths = "auto"
)

freezePane(wb, "NRS Summary", firstRow = TRUE)

saveWorkbook(
  wb,
  file.path(output_dir, "NRS_Distribution_Summary.xlsx"),
  overwrite = TRUE
)

message("NRS distribution analysis completed. HIHI:)")
