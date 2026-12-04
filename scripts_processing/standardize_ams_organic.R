#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

out_dir <- file.path(normalizePath(getwd()), "outputs/ams_organic_intake")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sample_number <- function(x) {
  text <- as.character(x)
  out <- sub("^P1-", "", text)
  suppressWarnings(as.integer(out))
}

num <- function(x) {
  suppressWarnings(as.numeric(x))
}

ams_raw <- read_csv(file.path(out_dir, "ams_raw_readxl.csv"), show_col_types = FALSE)
organic_raw <- read_csv(
  file.path(out_dir, "organic_isotope_sheet1_raw.csv"),
  col_names = FALSE,
  show_col_types = FALSE,
  na = c("", "NA")
)

sample_depth_path <- file.path(normalizePath(getwd()), "data/source_standardized/sample_depth_standardized.csv")
if (file.exists(sample_depth_path)) {
  sample_depth <- read_csv(sample_depth_path, show_col_types = FALSE) %>%
    select(sample_number, sample_depth_table_m = Depth_sample)
} else {
  sample_depth <- tibble(
    sample_number = integer(),
    sample_depth_table_m = numeric()
  )
}

ams_std <- ams_raw %>%
  mutate(
    original_sample_ID = Specimen,
    sample_ID = if_else(
      Specimen == "P1-108" & abs(`Sample Depth (m)` - 55.6) < 0.1,
      "P1-109",
      Specimen
    ),
    sample_id_correction = if_else(
      sample_ID != original_sample_ID,
      paste(original_sample_ID, "->", sample_ID),
      NA_character_
    )
  ) %>%
  transmute(
    sample_ID,
    original_sample_ID,
    sample_id_correction,
    sample_number = sample_number(sample_ID),
    Depth_sample = `Sample Depth (m)`,
    AMS_Kmean = Kmean,
    MS_disc_mass_x_E8_m3_kg = `x(E-8 m^3/kg)`,
    L = L,
    F = F,
    P = P,
    Pj = Pj,
    T = T,
    U = U,
    Q = Q,
    E = E,
    Kmax_Dec = Kmax_Dec,
    Kmax_Inc = Kmax_Inc,
    Kint_Dec = Kint_Dec,
    Kint_Inc = Kint_Inc,
    Kmin_Dec = Kmin_Dec,
    Kmin_Inc = Kmin_Inc,
    FTest_F = FTest_F,
    FTest_F12 = FTest_F12,
    FTest_F23 = FTest_F23,
    E12 = E12,
    E23 = E23,
    E13 = E13,
    source_file = "QMG-P1_AMS.xls"
  ) %>%
  arrange(Depth_sample)

# Sheet1 raw has a first blank CSV row followed by the header row.
organic_pre <- organic_raw %>%
  slice(-(1:2)) %>%
  transmute(
    sample_ID = X1,
    sample_number = sample_number(X1),
    d13C_org = num(X2),
    original_Depth_sample = num(X3),
    source_file = "QMG有机碳同位素.xlsx"
  ) %>%
  filter(!is.na(sample_ID), !is.na(original_Depth_sample), !is.na(d13C_org))

organic_std <- organic_pre %>%
  left_join(sample_depth, by = "sample_number") %>%
  mutate(
    Depth_sample = coalesce(sample_depth_table_m, original_Depth_sample),
    depth_correction_m = Depth_sample - original_Depth_sample,
    depth_source = if_else(
      !is.na(sample_depth_table_m),
      "sample_depth_table",
      "organic_table_original"
    )
  ) %>%
  select(
    sample_ID,
    sample_number,
    d13C_org,
    Depth_sample,
    original_Depth_sample,
    depth_correction_m,
    depth_source,
    source_file
  ) %>%
  arrange(Depth_sample)

write_csv(ams_std, file.path(out_dir, "ams_standardized.csv"))
write_csv(organic_std, file.path(out_dir, "organic_carbon_isotope_standardized.csv"))

ams_id_corrections <- ams_std %>%
  filter(!is.na(sample_id_correction)) %>%
  select(sample_ID, original_sample_ID, sample_id_correction, sample_number, Depth_sample)
organic_depth_corrections <- organic_std %>%
  filter(!is.na(depth_correction_m), abs(depth_correction_m) > 1e-9) %>%
  select(sample_ID, sample_number, original_Depth_sample, Depth_sample, depth_correction_m)
write_csv(ams_id_corrections, file.path(out_dir, "ams_sample_id_corrections.csv"))
write_csv(organic_depth_corrections, file.path(out_dir, "organic_depth_corrections.csv"))

if (nrow(sample_depth) > 0) {
  ams_depth_check <- ams_std %>%
    select(sample_ID, sample_number, AMS_Depth_sample = Depth_sample) %>%
    left_join(sample_depth, by = "sample_number") %>%
    mutate(depth_difference_m = AMS_Depth_sample - sample_depth_table_m)
  organic_depth_check <- organic_std %>%
    select(sample_ID, sample_number, organic_Depth_sample = Depth_sample) %>%
    left_join(sample_depth, by = "sample_number") %>%
    mutate(depth_difference_m = organic_Depth_sample - sample_depth_table_m)
  write_csv(ams_depth_check, file.path(out_dir, "ams_vs_sample_depth_check.csv"))
  write_csv(organic_depth_check, file.path(out_dir, "organic_vs_sample_depth_check.csv"))
} else {
  ams_depth_check <- tibble(depth_difference_m = NA_real_)
  organic_depth_check <- tibble(depth_difference_m = NA_real_)
}

range_count <- function(df, depth_col, lo, hi) {
  sum(df[[depth_col]] >= lo & df[[depth_col]] <= hi, na.rm = TRUE)
}

summary_rows <- tibble(
  dataset = c("AMS", "Organic carbon isotope"),
  n_rows = c(nrow(ams_std), nrow(organic_std)),
  depth_min = c(min(ams_std$Depth_sample, na.rm = TRUE), min(organic_std$Depth_sample, na.rm = TRUE)),
  depth_max = c(max(ams_std$Depth_sample, na.rm = TRUE), max(organic_std$Depth_sample, na.rm = TRUE)),
  n_analysis_6_45_125 = c(
    range_count(ams_std, "Depth_sample", 6.45, 125),
    range_count(organic_std, "Depth_sample", 6.45, 125)
  ),
  n_petm_65_78 = c(
    range_count(ams_std, "Depth_sample", 65, 78),
    range_count(organic_std, "Depth_sample", 65, 78)
  ),
  n_transition_71_73 = c(
    range_count(ams_std, "Depth_sample", 71, 73),
    range_count(organic_std, "Depth_sample", 71, 73)
  ),
  n_duplicate_depths = c(
    sum(duplicated(ams_std$Depth_sample)),
    sum(duplicated(organic_std$Depth_sample))
  )
)
write_csv(summary_rows, file.path(out_dir, "ams_organic_summary.csv"))

ams_ms <- ams_std %>%
  transmute(
    sample_ID,
    Depth_sample,
    MS_disc = MS_disc_mass_x_E8_m3_kg,
    AMS_Kmean,
    source_file
  )
write_csv(ams_ms, file.path(out_dir, "ams_discrete_ms_for_dtw.csv"))

max_ams_depth_diff <- suppressWarnings(max(abs(ams_depth_check$depth_difference_m), na.rm = TRUE))
max_org_depth_diff <- suppressWarnings(max(abs(organic_depth_check$depth_difference_m), na.rm = TRUE))
if (!is.finite(max_ams_depth_diff)) max_ams_depth_diff <- NA_real_
if (!is.finite(max_org_depth_diff)) max_org_depth_diff <- NA_real_

petm_ams <- ams_std %>% filter(Depth_sample >= 65, Depth_sample <= 78)
petm_org <- organic_std %>% filter(Depth_sample >= 65, Depth_sample <= 78)

report <- paste0(
  "# AMS and Organic Carbon Isotope Intake\n\n",
  "## Standardized Outputs\n\n",
  "- `ams_standardized.csv`\n",
  "- `ams_discrete_ms_for_dtw.csv`\n",
  "- `organic_carbon_isotope_standardized.csv`\n",
  "- `ams_sample_id_corrections.csv`\n",
  "- `organic_depth_corrections.csv`\n",
  "- `ams_vs_sample_depth_check.csv`\n",
  "- `organic_vs_sample_depth_check.csv`\n",
  "- `ams_organic_summary.csv`\n\n",
  "## Counts\n\n",
  "- AMS rows: ", nrow(ams_std), "\n",
  "- Organic carbon isotope rows: ", nrow(organic_std), "\n",
  "- AMS rows in 6.45-125 m: ", range_count(ams_std, "Depth_sample", 6.45, 125), "\n",
  "- Organic rows in 6.45-125 m: ", range_count(organic_std, "Depth_sample", 6.45, 125), "\n",
  "- AMS rows in PETM 65-78 m: ", nrow(petm_ams), "\n",
  "- Organic rows in PETM 65-78 m: ", nrow(petm_org), "\n\n",
  "## Applied Corrections\n\n",
  "- AMS sample-ID corrections: ", nrow(ams_id_corrections), "\n",
  "- Organic isotope depth corrections from sample-depth table: ", nrow(organic_depth_corrections), "\n",
  "- Max absolute organic depth correction: ",
  if_else(
    nrow(organic_depth_corrections) > 0,
    as.character(max(abs(organic_depth_corrections$depth_correction_m), na.rm = TRUE)),
    "0"
  ),
  " m\n\n",
  "## Checks\n\n",
  "- Max AMS depth difference vs sample-depth table: ", max_ams_depth_diff, " m\n",
  "- Max organic isotope depth difference vs sample-depth table: ", max_org_depth_diff, " m\n",
  "- AMS duplicate depths: ", sum(duplicated(ams_std$Depth_sample)), "\n",
  "- Organic isotope duplicate depths: ", sum(duplicated(organic_std$Depth_sample)), "\n",
  "- AMS MS_disc range: ", min(ams_std$MS_disc_mass_x_E8_m3_kg, na.rm = TRUE), " to ",
  max(ams_std$MS_disc_mass_x_E8_m3_kg, na.rm = TRUE), "\n",
  "- Organic d13C range: ", min(organic_std$d13C_org, na.rm = TRUE), " to ",
  max(organic_std$d13C_org, na.rm = TRUE), "\n"
)
writeLines(report, file.path(out_dir, "ams_organic_intake_report.md"))
cat(report)
