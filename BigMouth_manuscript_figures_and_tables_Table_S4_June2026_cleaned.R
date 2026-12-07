############################################################
## BigMouth
## Self-reported antibiotic co-exposure among
## dentist-prescribed oral clindamycin encounters
## Final standalone script for Table S4
############################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(lubridate)
  library(stringr)
  library(readr)
  library(broom)
  library(gt)
})

## =========================================================
## 1. User inputs
## =========================================================

encounter_path <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip_year.rds")
rx_path        <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "rx_clean_prescription_level.rds")

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

updated_encounter_out <- file.path(
  out_dir,
  "encounter_master_month_with_zip_year_plus_self_reported_clinda_and_final_race_collapsed.rds"
)

restrict_known_race <- FALSE

## =========================================================
## 2. Helper functions
## =========================================================

yes01 <- function(x) {
  case_when(
    is.na(x) ~ NA_real_,
    x %in% c(1, "1", TRUE, "TRUE", "True", "YES", "Yes", "yes", "Y", "y") ~ 1,
    x %in% c(0, "0", FALSE, "FALSE", "False", "NO", "No", "no", "N", "n") ~ 0,
    TRUE ~ suppressWarnings(as.numeric(x))
  )
}

to_year_month <- function(x) {
  if (inherits(x, "Date")) return(floor_date(x, unit = "month"))
  if (inherits(x, c("POSIXct", "POSIXt"))) return(floor_date(as.Date(x), unit = "month"))
  
  x_chr <- as.character(x)
  
  parsed <- suppressWarnings(parse_date_time(
    x_chr,
    orders = c(
      "ymd", "Ymd", "mdy", "dmy",
      "Y-m-d", "m/d/Y", "d/m/Y",
      "Y/m/d", "m-Y", "Y-m", "m/Y",
      "b Y", "B Y"
    )
  ))
  
  floor_date(as.Date(parsed), unit = "month")
}

fmt_n_pct <- function(n, d, digits = 1) {
  pct <- ifelse(d > 0, 100 * n / d, NA_real_)
  sprintf("%s (%.1f%%)", format(n, big.mark = ","), round(pct, digits))
}

choose_first_existing <- function(candidates, nm) {
  hit <- candidates[candidates %in% nm][1]
  ifelse(length(hit) == 0 || is.na(hit), NA_character_, hit)
}

collapse_final_race <- function(x) {
  x_chr <- as.character(x)
  x_std <- str_squish(x_chr)
  
  case_when(
    is.na(x_std) ~ "Unknown",
    x_std == "" ~ "Unknown",
    x_std %in% c("Missing/Unknown", "Unknown", "Declined", "Refused", "Unavailable") ~ "Unknown",
    x_std %in% c("White") ~ "White",
    x_std %in% c("Black or African American", "Black", "African American") ~ "Black",
    x_std %in% c("Hispanic", "Hispanic or Latino", "Latino", "Latina", "Latinx") ~ "Hispanic",
    x_std %in% c("Asian") ~ "Asian",
    x_std %in% c(
      "Some Other Race",
      "Multiracial",
      "American Indian or Alaska Native",
      "Native Hawaiian or Other Pacific Islander",
      "Other"
    ) ~ "Other",
    TRUE ~ "Unknown"
  )
}

make_section_row <- function(section_label) {
  tibble(
    group_type = section_label,
    group = "",
    `Dentist-prescribed oral clindamycin encounters, n` = "",
    `Any self-reported antibiotic, n (%)` = "",
    `Self-reported clindamycin, n (%)` = "",
    row_type = "section"
  )
}

## =========================================================
## 3. Load data
## =========================================================

encounter <- readRDS(encounter_path) %>%
  clean_names()

rx <- readRDS(rx_path) %>%
  clean_names()

cat("\n============================\n")
cat("LOADED DATA\n")
cat("============================\n")
cat("Encounter rows:", format(nrow(encounter), big.mark = ","), "\n")
cat("RX rows:", format(nrow(rx), big.mark = ","), "\n")

## =========================================================
## 4. Identify key encounter variables
## =========================================================

required_encounter_vars <- c("patient_num", "encounter_month", "any_oral_clindamycin", "final_race", "institution")
missing_encounter_vars <- setdiff(required_encounter_vars, names(encounter))
if (length(missing_encounter_vars) > 0) {
  stop("Encounter file missing required variables: ", paste(missing_encounter_vars, collapse = ", "))
}

encounter <- encounter %>%
  mutate(
    encounter_month = as.Date(encounter_month),
    any_oral_clindamycin = yes01(any_oral_clindamycin)
  )

if ("any_self_reported_abx" %in% names(encounter)) {
  encounter <- encounter %>%
    mutate(any_self_reported_abx = yes01(any_self_reported_abx))
}

encounter <- encounter %>%
  mutate(
    final_race_original = final_race,
    final_race = collapse_final_race(final_race),
    final_race = factor(final_race, levels = c("White", "Black", "Hispanic", "Asian", "Other", "Unknown"))
  )

cat("\n============================\n")
cat("RACE COLLAPSE QC\n")
cat("============================\n")
print(table(encounter$final_race_original, encounter$final_race, useNA = "ifany"))

if (!"encounter_year" %in% names(encounter) && "encounter_month" %in% names(encounter)) {
  encounter <- encounter %>%
    mutate(encounter_year = year(encounter_month))
}

## =========================================================
## 5. Identify key rx fields
## =========================================================

rx_date_field <- choose_first_existing(
  c("rx_month", "prescription_date", "prescription_month", "rx_date", "date", "medication_date"),
  names(rx)
)

if (is.na(rx_date_field)) {
  stop("Could not identify RX date/month field.")
}

drug_field <- choose_first_existing(
  c("prescription_name", "rx_name", "medication_name", "drug_name", "med_name", "name"),
  names(rx)
)

if (is.na(drug_field)) {
  stop("Could not identify RX drug name field.")
}

self_report_field <- choose_first_existing(
  c("any_self_reported", "self_reported", "is_self_reported", "self_reported_abx", "self_reported_flag"),
  names(rx)
)

if (is.na(self_report_field) && "prescription_type" %in% names(rx)) {
  rx <- rx %>%
    mutate(
      derived_self_reported_flag = case_when(
        str_detect(str_to_lower(as.character(prescription_type)), "self") ~ 1,
        TRUE ~ 0
      )
    )
  self_report_field <- "derived_self_reported_flag"
}

if (is.na(self_report_field)) {
  stop("Could not identify RX self-reported flag field.")
}

if (!"patient_num" %in% names(rx)) {
  stop("RX file missing patient_num.")
}

cat("\n============================\n")
cat("RX FIELD MAPPING\n")
cat("============================\n")
cat("Date/month field: ", rx_date_field, "\n", sep = "")
cat("Drug field: ", drug_field, "\n", sep = "")
cat("Self-reported field: ", self_report_field, "\n", sep = "")

## =========================================================
## 6. Standardize RX fields and derive self-reported clindamycin
## =========================================================

rx2 <- rx %>%
  mutate(
    rx_month = to_year_month(.data[[rx_date_field]]),
    self_reported_flag = yes01(.data[[self_report_field]]),
    drug_name_std = str_to_lower(as.character(.data[[drug_field]])),
    is_clindamycin = case_when(
      str_detect(drug_name_std, "clind") ~ 1,
      TRUE ~ 0
    ),
    self_reported_clindamycin = case_when(
      self_reported_flag == 1 & is_clindamycin == 1 ~ 1,
      TRUE ~ 0
    )
  )

cat("\n============================\n")
cat("QC: RX-LEVEL SELF-REPORTED CLINDAMYCIN\n")
cat("============================\n")
rx2 %>%
  summarise(
    n_rx_rows = n(),
    n_self_reported_rows = sum(self_reported_flag == 1, na.rm = TRUE),
    n_self_reported_clindamycin_rows = sum(self_reported_clindamycin == 1, na.rm = TRUE)
  ) %>%
  print()

## =========================================================
## 7. Collapse RX data to patient-month
## =========================================================

self_report_month <- rx2 %>%
  filter(!is.na(patient_num), !is.na(rx_month)) %>%
  group_by(patient_num, rx_month) %>%
  summarise(
    any_self_reported_abx_from_rx = as.integer(any(self_reported_flag == 1, na.rm = TRUE)),
    any_self_reported_clindamycin = as.integer(any(self_reported_clindamycin == 1, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  rename(encounter_month = rx_month)

## =========================================================
## 8. Merge onto encounter table
## =========================================================

encounter_plus <- encounter %>%
  left_join(self_report_month, by = c("patient_num", "encounter_month"))

if ("any_self_reported_abx" %in% names(encounter_plus)) {
  encounter_plus <- encounter_plus %>%
    mutate(
      any_self_reported_abx = coalesce(any_self_reported_abx, any_self_reported_abx_from_rx),
      any_self_reported_abx = replace_na(any_self_reported_abx, 0),
      any_self_reported_clindamycin = replace_na(any_self_reported_clindamycin, 0)
    ) %>%
    select(-any_self_reported_abx_from_rx)
} else {
  encounter_plus <- encounter_plus %>%
    mutate(
      any_self_reported_abx = replace_na(any_self_reported_abx_from_rx, 0),
      any_self_reported_clindamycin = replace_na(any_self_reported_clindamycin, 0)
    ) %>%
    select(-any_self_reported_abx_from_rx)
}

encounter_plus <- encounter_plus %>%
  mutate(
    any_self_reported_abx = as.integer(any_self_reported_abx),
    any_self_reported_clindamycin = as.integer(any_self_reported_clindamycin)
  )

saveRDS(encounter_plus, updated_encounter_out)

## =========================================================
## 9. Analysis denominator
## =========================================================

analysis_df <- encounter_plus %>%
  mutate(
    encounter_year = lubridate::year(encounter_month)
  ) %>%
  filter(
    any_oral_clindamycin == 1,
    encounter_year %in% c(2021, 2022, 2023)
  )

if (restrict_known_race) {
  analysis_df <- analysis_df %>%
    filter(!is.na(final_race), final_race != "Unknown")
}

## =========================================================
## 10. Overall summary
## =========================================================

overall_summary <- analysis_df %>%
  summarise(
    group_type = "Overall",
    group = "Overall",
    n_encounters = n(),
    n_self_reported_abx = sum(any_self_reported_abx == 1, na.rm = TRUE),
    pct_self_reported_abx = 100 * mean(any_self_reported_abx == 1, na.rm = TRUE),
    n_self_reported_clindamycin = sum(any_self_reported_clindamycin == 1, na.rm = TRUE),
    pct_self_reported_clindamycin = 100 * mean(any_self_reported_clindamycin == 1, na.rm = TRUE)
  )

## =========================================================
## 11. Race/ethnicity summary
## =========================================================

race_summary <- analysis_df %>%
  group_by(final_race) %>%
  summarise(
    group_type = "Race/ethnicity",
    group = as.character(first(final_race)),
    n_encounters = n(),
    n_self_reported_abx = sum(any_self_reported_abx == 1, na.rm = TRUE),
    pct_self_reported_abx = 100 * mean(any_self_reported_abx == 1, na.rm = TRUE),
    n_self_reported_clindamycin = sum(any_self_reported_clindamycin == 1, na.rm = TRUE),
    pct_self_reported_clindamycin = 100 * mean(any_self_reported_clindamycin == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(factor(group, levels = c("White", "Black", "Hispanic", "Asian", "Other", "Unknown"))) %>%
  mutate(group = if_else(group == "NA", "Unknown", group))

## =========================================================
## 12. Institution summary
## =========================================================

site_summary <- analysis_df %>%
  group_by(institution) %>%
  summarise(
    group_type = "Institution",
    group = first(institution),
    n_encounters = n(),
    n_self_reported_abx = sum(any_self_reported_abx == 1, na.rm = TRUE),
    pct_self_reported_abx = 100 * mean(any_self_reported_abx == 1, na.rm = TRUE),
    n_self_reported_clindamycin = sum(any_self_reported_clindamycin == 1, na.rm = TRUE),
    pct_self_reported_clindamycin = 100 * mean(any_self_reported_clindamycin == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(group)

## =========================================================
## 13. Combined descriptive outputs
## =========================================================

summary_long <- bind_rows(
  overall_summary,
  race_summary,
  site_summary
)

write_csv(summary_long, file.path(out_dir, "TableS4_self_reported_clinda_coexposure_summary_long.csv"))

summary_table <- summary_long %>%
  mutate(
    group = if_else(group == "NA", "Unknown", group),
    `Dentist-prescribed oral clindamycin encounters, n` = format(n_encounters, big.mark = ","),
    `Any self-reported antibiotic, n (%)` = fmt_n_pct(n_self_reported_abx, n_encounters),
    `Self-reported clindamycin, n (%)` = fmt_n_pct(n_self_reported_clindamycin, n_encounters)
  ) %>%
  select(
    group_type,
    group,
    `Dentist-prescribed oral clindamycin encounters, n`,
    `Any self-reported antibiotic, n (%)`,
    `Self-reported clindamycin, n (%)`
  )

write_csv(summary_table, file.path(out_dir, "TableS4_self_reported_clinda_coexposure_table.csv"))
write_csv(overall_summary, file.path(out_dir, "TableS4_overall_summary.csv"))
write_csv(race_summary, file.path(out_dir, "TableS4_race_summary.csv"))
write_csv(site_summary, file.path(out_dir, "TableS4_institution_summary.csv"))

## =========================================================
## 14. Build manuscript-style table body
## =========================================================

overall_row <- summary_table %>%
  filter(group_type == "Overall") %>%
  transmute(
    Characteristic = "Overall",
    `Dentist-prescribed oral clindamycin encounters, n`,
    `Any self-reported antibiotic, n (%)`,
    `Self-reported clindamycin, n (%)`,
    row_type = "section"
  )

race_rows <- summary_table %>%
  filter(group_type == "Race/ethnicity") %>%
  transmute(
    Characteristic = group,
    `Dentist-prescribed oral clindamycin encounters, n`,
    `Any self-reported antibiotic, n (%)`,
    `Self-reported clindamycin, n (%)`,
    row_type = "data"
  )

institution_rows <- summary_table %>%
  filter(group_type == "Institution") %>%
  transmute(
    Characteristic = group,
    `Dentist-prescribed oral clindamycin encounters, n`,
    `Any self-reported antibiotic, n (%)`,
    `Self-reported clindamycin, n (%)`,
    row_type = "data"
  )

table_s3_body <- bind_rows(
  overall_row,
  tibble(
    Characteristic = "Race/ethnicity",
    `Dentist-prescribed oral clindamycin encounters, n` = "",
    `Any self-reported antibiotic, n (%)` = "",
    `Self-reported clindamycin, n (%)` = "",
    row_type = "section"
  ),
  race_rows,
  tibble(
    Characteristic = "Institution",
    `Dentist-prescribed oral clindamycin encounters, n` = "",
    `Any self-reported antibiotic, n (%)` = "",
    `Self-reported clindamycin, n (%)` = "",
    row_type = "section"
  ),
  institution_rows
)

write_csv(table_s3_body, file.path(out_dir, "TableS4_body.csv"))

## =========================================================
## 15. Manuscript-style gt table
## =========================================================

table_s3_gt <- table_s3_body %>%
  gt() %>%
  tab_header(
    title = md("**Table S4. Self-reported antibiotic co-exposure among dentist-prescribed oral clindamycin encounters**")
  ) %>%
  cols_label(
    Characteristic = " ",
    `Dentist-prescribed oral clindamycin encounters, n` = "Dentist-prescribed oral clindamycin encounters, n",
    `Any self-reported antibiotic, n (%)` = "Any self-reported antibiotic, n (%)",
    `Self-reported clindamycin, n (%)` = "Self-reported clindamycin, n (%)"
  ) %>%
  cols_align(
    align = "left",
    columns = Characteristic
  ) %>%
  cols_align(
    align = "center",
    columns = c(
      `Dentist-prescribed oral clindamycin encounters, n`,
      `Any self-reported antibiotic, n (%)`,
      `Self-reported clindamycin, n (%)`
    )
  ) %>%
  cols_width(
    Characteristic ~ px(220),
    `Dentist-prescribed oral clindamycin encounters, n` ~ px(330),
    `Any self-reported antibiotic, n (%)` ~ px(250),
    `Self-reported clindamycin, n (%)` ~ px(220)
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold")),
    locations = cells_body(
      rows = row_type == "section",
      columns = everything()
    )
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#EEEEEE")),
    locations = cells_body(
      rows = row_type == "section" & Characteristic %in% c("Race/ethnicity", "Institution"),
      columns = everything()
    )
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold", size = px(24))),
    locations = cells_title(groups = "title")
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold", size = px(18))),
    locations = cells_column_labels(everything())
  ) %>%
  tab_options(
    table.width = pct(100),
    table.font.size = px(19),
    data_row.padding = px(5),
    heading.padding = px(6),
    column_labels.padding = px(6),
    source_notes.font.size = px(14),
    table_body.hlines.width = px(1),
    column_labels.border.top.width = px(1.5),
    column_labels.border.bottom.width = px(1.5),
    table.border.top.width = px(1.5),
    table.border.bottom.width = px(1.5)
  ) %>%
  tab_source_note(
    source_note = md(
      paste0(
        "Values are shown as n (%) unless otherwise indicated. ",
        "Denominator for each row is the number of encounter-level observations with dentist-prescribed oral clindamycin. ",
        "Self-reported antibiotic variables reflect concurrent documentation of patient-reported antibiotic exposure within the same patient-month encounter. ",
        "Race/ethnicity categories were harmonized for analysis."
      )
    )
  ) %>%
  cols_hide(columns = row_type)

gtsave(table_s3_gt, file.path(out_dir, "TableS4_self_reported_clinda_coexposure.html"))
gtsave(table_s3_gt, file.path(out_dir, "TableS4_self_reported_clinda_coexposure.rtf"))
gtsave(table_s3_gt, file.path(out_dir, "TableS4_self_reported_clinda_coexposure.docx"))

if (requireNamespace("webshot2", quietly = TRUE)) {
  gtsave(table_s3_gt, file.path(out_dir, "TableS4_self_reported_clinda_coexposure.png"))
}

## =========================================================
## 16. Optional inferential analyses
## =========================================================

model_df <- encounter_plus %>%
  mutate(
    final_race = fct_explicit_na(final_race, na_level = "Unknown")
  ) %>%
  filter(
    !is.na(any_oral_clindamycin),
    !is.na(any_self_reported_clindamycin),
    !is.na(institution)
  )

rhs_terms <- c("any_self_reported_clindamycin", "final_race", "institution")
if ("age" %in% names(model_df)) rhs_terms <- c(rhs_terms, "age")
if ("sex" %in% names(model_df)) rhs_terms <- c(rhs_terms, "sex")
if ("encounter_year" %in% names(model_df)) rhs_terms <- c(rhs_terms, "encounter_year")

adj_formula <- as.formula(
  paste("any_oral_clindamycin ~", paste(rhs_terms, collapse = " + "))
)

fit_unadj <- glm(
  any_oral_clindamycin ~ any_self_reported_clindamycin,
  data = model_df,
  family = binomial()
)

fit_adj <- glm(
  adj_formula,
  data = model_df,
  family = binomial()
)

model_results_all <- bind_rows(
  tidy(fit_unadj, exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Unadjusted"),
  tidy(fit_adj, exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Adjusted")
)

write_csv(model_results_all, file.path(out_dir, "TableS4_association_models_all_terms.csv"))

model_main_exposure <- model_results_all %>%
  filter(term == "any_self_reported_clindamycin") %>%
  transmute(
    model,
    odds_ratio = estimate,
    conf_low = conf.low,
    conf_high = conf.high,
    p_value = p.value,
    `OR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", odds_ratio, conf_low, conf_high),
    `P value` = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  )

write_csv(model_main_exposure, file.path(out_dir, "TableS4_association_models_main_exposure.csv"))

## =========================================================
## 17. Optional manuscript-ready text stub
## =========================================================

overall_n <- overall_summary$n_encounters[1]
overall_sr_abx_n <- overall_summary$n_self_reported_abx[1]
overall_sr_abx_pct <- round(overall_summary$pct_self_reported_abx[1], 1)
overall_sr_clinda_n <- overall_summary$n_self_reported_clindamycin[1]
overall_sr_clinda_pct <- round(overall_summary$pct_self_reported_clindamycin[1], 1)

results_stub <- paste0(
  "Among ", format(overall_n, big.mark = ","), 
  " encounters with dentist-prescribed oral clindamycin, ",
  format(overall_sr_abx_n, big.mark = ","), " (", overall_sr_abx_pct,
  "%) also had documentation of any self-reported antibiotic exposure, and ",
  format(overall_sr_clinda_n, big.mark = ","), " (", overall_sr_clinda_pct,
  "%) had self-reported clindamycin specifically."
)

write_lines(results_stub, file.path(out_dir, "TableS4_results_stub.txt"))

cat("\nSuggested results sentence:\n")
cat(results_stub, "\n")


cat("\nStudy years included:\n")
print(
  analysis_df %>%
    count(encounter_year)
)
