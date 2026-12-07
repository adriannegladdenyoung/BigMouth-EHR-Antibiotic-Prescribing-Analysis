################################################################################
# Standalone patient-level clustering analysis
# Higher-than-standard cumulative clindamycin dose (>8400 mg)
################################################################################

rm(list = ls())
gc()

library(tidyverse)
library(lubridate)
library(forcats)
library(broom)
library(sandwich)
library(lmtest)

options(stringsAsFactors = FALSE, scipen = 999)

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
encounter_path <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip.rds")

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "robustness_analyses", "patient_clustering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Helper: collapse race/ethnicity
# ------------------------------------------------------------
collapse_race_table <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x_low <- stringr::str_to_lower(x)
  
  dplyr::case_when(
    is.na(x) ~ "Unknown",
    x == "" ~ "Unknown",
    x_low %in% c(
      "missing", "unknown", "missing/unknown",
      "declined", "refused", "not reported", "na", "n/a"
    ) ~ "Unknown",
    stringr::str_detect(x_low, "^white$") ~ "White",
    stringr::str_detect(x_low, "black|african american") ~ "Black",
    stringr::str_detect(x_low, "hispanic|latino") ~ "Hispanic",
    stringr::str_detect(x_low, "^asian$") ~ "Asian",
    stringr::str_detect(x_low, "american indian|alaska native|native hawaiian|pacific islander|multiracial|other") ~ "Other",
    TRUE ~ "Other"
  )
}

# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------
encounter_master <- readRDS(encounter_path)

known_race_levels <- c("White", "Black", "Hispanic", "Asian", "Other")
all_race_levels <- c(known_race_levels, "Unknown")

dat <- encounter_master %>%
  as_tibble() %>%
  mutate(
    patient_num = as.character(patient_num),
    institution = as.character(institution),
    sex = as.character(sex),
    primary_proc_category = as.character(primary_proc_category),
    encounter_month = as.Date(encounter_month),
    encounter_year = lubridate::year(encounter_month),
    final_race = collapse_race_table(final_race),
    final_race = factor(final_race, levels = all_race_levels),
    sex = forcats::fct_na_value_to_level(factor(sex), level = "Unknown"),
    institution = factor(institution),
    primary_proc_category = forcats::fct_na_value_to_level(
      factor(primary_proc_category),
      level = "Unknown"
    )
  ) %>%
  filter(encounter_year >= 2021, encounter_year <= 2025)

# ------------------------------------------------------------
# Build clindamycin analytic subset
# ------------------------------------------------------------
clinda_dat <- dat %>%
  filter(any_oral_clindamycin == 1) %>%
  filter(!is.na(total_oral_clindamycin_dose_mg)) %>%
  filter(
    (is.na(any_self_reported) | any_self_reported == 0) &
      (is.na(any_self_reported_abx) | any_self_reported_abx == 0)
  ) %>%
  mutate(
    clindamycin_dose_gt_standard = if_else(
      total_oral_clindamycin_dose_mg > 8400,
      1L,
      0L
    )
  )

clinda_known <- clinda_dat %>%
  filter(final_race %in% known_race_levels) %>%
  mutate(
    final_race = factor(final_race, levels = known_race_levels),
    sex = fct_drop(sex),
    institution = fct_drop(institution),
    primary_proc_category = fct_drop(primary_proc_category)
  )

# ------------------------------------------------------------
# Encounter distribution among clindamycin analytic subset
# ------------------------------------------------------------
clinda_encounters_per_patient <- clinda_known %>%
  count(patient_num, name = "n_clindamycin_encounters")

clinda_encounter_summary <- clinda_encounters_per_patient %>%
  summarise(
    n_patients = n(),
    n_encounters = sum(n_clindamycin_encounters),
    mean_encounters_per_patient = mean(n_clindamycin_encounters),
    median_encounters_per_patient = median(n_clindamycin_encounters),
    max_encounters_per_patient = max(n_clindamycin_encounters),
    pct_1_encounter = 100 * mean(n_clindamycin_encounters == 1),
    pct_2_or_less = 100 * mean(n_clindamycin_encounters <= 2),
    pct_3_or_less = 100 * mean(n_clindamycin_encounters <= 3),
    pct_5_or_less = 100 * mean(n_clindamycin_encounters <= 5)
  )

clinda_encounter_distribution <- clinda_encounters_per_patient %>%
  count(n_clindamycin_encounters, name = "n_patients") %>%
  mutate(
    pct_patients = 100 * n_patients / sum(n_patients),
    cumulative_pct = cumsum(pct_patients)
  ) %>%
  arrange(n_clindamycin_encounters)

print(clinda_encounter_summary)
print(clinda_encounter_distribution, n = 50)

# ------------------------------------------------------------
# Pooled main model
# ------------------------------------------------------------
pooled_main_model <- glm(
  clindamycin_dose_gt_standard ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = clinda_known,
  family = binomial()
)

# ------------------------------------------------------------
# Standard Wald ORs
# ------------------------------------------------------------
standard_or <- broom::tidy(pooled_main_model) %>%
  filter(term %in% c(
    "final_raceBlack",
    "final_raceHispanic",
    "final_raceAsian",
    "final_raceOther"
  )) %>%
  mutate(
    model = "Standard SE",
    contrast = recode(
      term,
      final_raceBlack = "Black vs White",
      final_raceHispanic = "Hispanic vs White",
      final_raceAsian = "Asian vs White",
      final_raceOther = "Other vs White"
    ),
    OR = exp(estimate),
    conf.low = exp(estimate - 1.96 * std.error),
    conf.high = exp(estimate + 1.96 * std.error)
  ) %>%
  select(model, term, contrast, OR, conf.low, conf.high, p.value)

# ------------------------------------------------------------
# Patient-clustered standard errors
# ------------------------------------------------------------
cluster_vcov_patient <- sandwich::vcovCL(
  pooled_main_model,
  cluster = clinda_known$patient_num
)

clustered_test <- lmtest::coeftest(
  pooled_main_model,
  vcov. = cluster_vcov_patient
)

clustered_or <- broom::tidy(clustered_test) %>%
  filter(term %in% c(
    "final_raceBlack",
    "final_raceHispanic",
    "final_raceAsian",
    "final_raceOther"
  )) %>%
  mutate(
    model = "Patient-clustered SE",
    contrast = recode(
      term,
      final_raceBlack = "Black vs White",
      final_raceHispanic = "Hispanic vs White",
      final_raceAsian = "Asian vs White",
      final_raceOther = "Other vs White"
    ),
    OR = exp(estimate),
    conf.low = exp(estimate - 1.96 * std.error),
    conf.high = exp(estimate + 1.96 * std.error)
  ) %>%
  select(model, term, contrast, OR, conf.low, conf.high, p.value)

comparison_or <- bind_rows(standard_or, clustered_or) %>%
  arrange(term, model)

print(comparison_or)

# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------
write_csv(
  clinda_encounter_summary,
  file.path(out_dir, "clindamycin_encounters_per_patient_summary.csv")
)

write_csv(
  clinda_encounter_distribution,
  file.path(out_dir, "clindamycin_encounters_per_patient_distribution.csv")
)

write_csv(
  standard_or,
  file.path(out_dir, "pooled_main_model_standard_se_ors.csv")
)

write_csv(
  clustered_or,
  file.path(out_dir, "pooled_main_model_patient_clustered_se_ors.csv")
)

write_csv(
  comparison_or,
  file.path(out_dir, "pooled_main_model_standard_vs_patient_clustered_se_ors.csv")
)

cat("\nDone. Outputs saved to:\n")
cat(out_dir, "\n")


# Done. Outputs saved to:
#   > cat(out_dir, "\n")