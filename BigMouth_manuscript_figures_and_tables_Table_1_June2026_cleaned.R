# ============================================================
# BIGMOUTH TABLE 1 — PATIENT-LEVEL
# Restricted to patients with eligible encounters in 2021–2023
# ============================================================

library(tidyverse)
library(gt)
library(scales)

# ============================================================
# 1) LOAD DATA
# ============================================================

patient_master <- readRDS(
  file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "patient_vars_for_encounter_month.rds")
)

encounter_master_month <- readRDS(
  file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip.rds")
)

# ============================================================
# 2) RESTRICT STUDY PERIOD
# ============================================================

START_YEAR <- 2021
END_YEAR   <- 2023

extract_year <- function(x) {
  suppressWarnings(as.integer(substr(as.character(x), 1, 4)))
}

eligible_encounters <- encounter_master_month %>%
  mutate(encounter_year = extract_year(encounter_month)) %>%
  filter(
    !is.na(encounter_year),
    encounter_year >= START_YEAR,
    encounter_year <= END_YEAR
  )

eligible_patients <- eligible_encounters %>%
  distinct(patient_num)

# ============================================================
# 3) ADD PATIENT-LEVEL REGION USING 2021–2023 ENCOUNTERS ONLY
# ============================================================

patient_region <- eligible_encounters %>%
  select(patient_num, site_region) %>%
  distinct()

patient_master <- patient_master %>%
  semi_join(eligible_patients, by = "patient_num") %>%
  left_join(patient_region, by = "patient_num")

# ============================================================
# 4) HELPERS
# ============================================================

as_yes_no_na <- function(x) {
  x_chr <- str_trim(str_to_upper(as.character(x)))
  case_when(
    is.na(x_chr) ~ NA_character_,
    x_chr %in% c("YES", "Y", "TRUE", "1") ~ "Yes",
    x_chr %in% c("NO", "N", "FALSE", "0") ~ "No",
    x_chr %in% c("N/A", "NA", "UNANSWERED", "UNKNOWN", "", "NULL") ~ NA_character_,
    TRUE ~ NA_character_
  )
}

as_unknown <- function(x) {
  x_chr <- str_trim(as.character(x))
  case_when(
    is.na(x_chr) ~ "Unknown",
    x_chr == "" ~ "Unknown",
    str_to_lower(x_chr) %in% c("missing", "missing/unknown", "unknown", "unk", "na", "n/a", "null") ~ "Unknown",
    TRUE ~ x_chr
  )
}

collapse_race_main <- function(x) {
  x_chr <- as_unknown(x)
  case_when(
    x_chr == "White" ~ "White",
    x_chr %in% c("Black", "Black or African American") ~ "Black",
    x_chr == "Hispanic" ~ "Hispanic",
    x_chr == "Asian" ~ "Asian",
    x_chr %in% c(
      "American Indian or Alaska Native",
      "Native Hawaiian or Other Pacific Islander",
      "Multiracial",
      "Some Other Race",
      "Other"
    ) ~ "Other",
    x_chr == "Unknown" ~ "Unknown",
    TRUE ~ "Other"
  )
}

pct_fmt <- function(num, den, digits = 1) {
  if (is.na(den) || den == 0) return("—")
  sprintf(paste0("%.", digits, "f%%"), 100 * num / den)
}

median_iqr_fmt <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("—")
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  sprintf(
    paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"),
    q[2], q[1], q[3]
  )
}

single_value_or_first <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  if (length(x) == 0) return("Unknown")
  x[1]
}

make_section_row <- function(text) {
  tibble(
    Characteristic = text,
    Overall = "",
    `SITE 1` = "",
    `SITE 2` = "",
    `SITE 3` = "",
    `SITE 4` = "",
    `SITE 5` = "",
    row_type = "section"
  )
}

make_text_row <- function(label, values_named) {
  tibble(
    Characteristic = label,
    Overall = values_named[["Overall"]],
    `SITE 1` = values_named[["SITE 1"]],
    `SITE 2` = values_named[["SITE 2"]],
    `SITE 3` = values_named[["SITE 3"]],
    `SITE 4` = values_named[["SITE 4"]],
    `SITE 5` = values_named[["SITE 5"]],
    row_type = "data"
  )
}

make_distribution_rows <- function(data_list, var, var_label, levels_to_show, indent = FALSE) {
  header <- make_section_row(var_label)
  
  rows <- lapply(levels_to_show, function(lvl) {
    vals <- lapply(data_list, function(df) {
      x <- as.character(df[[var]])
      den <- sum(!is.na(x))
      num <- sum(x == lvl, na.rm = TRUE)
      pct_fmt(num, den)
    })
    make_text_row(
      label = if (indent) paste0("  ", lvl) else lvl,
      values_named = vals
    )
  }) %>% bind_rows()
  
  bind_rows(header, rows)
}

make_yes_only_rows <- function(data_list, vars, section_label, label_map) {
  rows <- lapply(vars, function(v) {
    vals <- lapply(data_list, function(df) {
      x <- as.character(df[[v]])
      den <- nrow(df)
      num <- sum(x == "Yes", na.rm = TRUE)
      pct_fmt(num, den)
    })
    make_text_row(label_map[[v]], vals)
  }) %>% bind_rows()
  
  bind_rows(make_section_row(section_label), rows)
}

# ============================================================
# 5) CLEAN / HARMONIZE
# ============================================================

race_levels_main <- c("White", "Black", "Hispanic", "Asian", "Other", "Unknown")
sex_levels <- c("Female", "Male", "Other", "Unknown")
region_levels <- c("Northeast", "Midwest", "South", "West", "Unknown")
site_levels <- c("SITE_1", "SITE_2", "SITE_3", "SITE_4", "SITE_5")

dat <- patient_master %>%
  mutate(
    institution = factor(as.character(institution), levels = site_levels),
    site_region = as_unknown(site_region),
    site_region = factor(site_region, levels = region_levels),
    final_race = collapse_race_main(final_race),
    final_race = factor(final_race, levels = race_levels_main),
    sex = case_when(
      as.character(sex) %in% c("Other", "Others") ~ "Other",
      TRUE ~ as.character(sex)
    ),
    sex = as_unknown(sex),
    sex = factor(sex, levels = sex_levels),
    penicilline_allergy_std = as_yes_no_na(penicilline_allergy),
    penicillin_or_other_antibiotics_allergy_std = as_yes_no_na(penicillin_or_other_antibiotics_allergy),
    other_antibiotics_std = as_yes_no_na(other_antibiotics),
    antibiotic_allergy_documented = case_when(
      penicilline_allergy_std == "Yes" ~ "Yes",
      penicillin_or_other_antibiotics_allergy_std == "Yes" ~ "Yes",
      other_antibiotics_std == "Yes" ~ "Yes",
      rowSums(!is.na(cbind(
        penicilline_allergy_std,
        penicillin_or_other_antibiotics_allergy_std,
        other_antibiotics_std
      ))) > 0 ~ "No",
      TRUE ~ NA_character_
    ),
    diabetes = as_yes_no_na(diabetes),
    copd = as_yes_no_na(copd),
    broken_or_missing_filling = as_yes_no_na(broken_or_missing_filling),
    sensitive_teeth = as_yes_no_na(sensitive_teeth),
    dental_discomfort = as_yes_no_na(dental_discomfort),
    difficulty_chewing = as_yes_no_na(difficulty_chewing)
  )

dat %>% count(institution)

# known race patients
known_race_patients <- dat %>%
  filter(final_race != "Unknown") %>%
  summarise(n = n()) %>%
  pull(n)

known_race_patients

# known race patients by site

known_race_patient_site_counts <- dat %>%
  filter(final_race != "Unknown") %>%
  count(institution)

known_race_patient_site_counts


# ============================================================
# 6) COLUMN SETUP
# ============================================================

site_df_list <- list(
  Overall = dat,
  `SITE 1` = dat %>% filter(institution == "SITE_1"),
  `SITE 2` = dat %>% filter(institution == "SITE_2"),
  `SITE 3` = dat %>% filter(institution == "SITE_3"),
  `SITE 4` = dat %>% filter(institution == "SITE_4"),
  `SITE 5` = dat %>% filter(institution == "SITE_5")
)

# ============================================================
# 7) LABELS
# ============================================================

label_map <- c(
  antibiotic_allergy_documented = "Antibiotic allergy",
  diabetes = "Diabetes",
  copd = "COPD",
  broken_or_missing_filling = "Broken or missing filling",
  sensitive_teeth = "Sensitive teeth",
  dental_discomfort = "Dental discomfort",
  difficulty_chewing = "Difficulty chewing"
)

# ============================================================
# 8) BUILD TABLE BODY
# ============================================================

region_vals <- list(
  Overall = "Multi-region",
  `SITE 1` = dat %>% filter(institution == "SITE_1") %>% pull(site_region) %>% single_value_or_first(),
  `SITE 2` = dat %>% filter(institution == "SITE_2") %>% pull(site_region) %>% single_value_or_first(),
  `SITE 3` = dat %>% filter(institution == "SITE_3") %>% pull(site_region) %>% single_value_or_first(),
  `SITE 4` = dat %>% filter(institution == "SITE_4") %>% pull(site_region) %>% single_value_or_first(),
  `SITE 5` = dat %>% filter(institution == "SITE_5") %>% pull(site_region) %>% single_value_or_first()
)

region_row <- make_text_row("Region", region_vals)

patient_n_vals <- lapply(
  site_df_list,
  function(df) scales::comma(nrow(df))
)

patient_n_row <- make_text_row("Patients, No.", patient_n_vals)

age_vals <- lapply(site_df_list, function(df) median_iqr_fmt(df$age, digits = 1))
age_row <- make_text_row("Age, median (IQR), y", age_vals)

sex_rows <- make_distribution_rows(
  data_list = site_df_list,
  var = "sex",
  var_label = "Sex",
  levels_to_show = sex_levels
)

race_rows <- make_distribution_rows(
  data_list = site_df_list,
  var = "final_race",
  var_label = "Race/ethnicity",
  levels_to_show = race_levels_main
)

allergy_rows <- make_yes_only_rows(
  data_list = site_df_list,
  vars = c("antibiotic_allergy_documented"),
  section_label = "Allergy",
  label_map = label_map
)

comorbidity_rows <- make_yes_only_rows(
  data_list = site_df_list,
  vars = c("diabetes", "copd"),
  section_label = "Comorbidity",
  label_map = label_map
)

chief_rows <- make_yes_only_rows(
  data_list = site_df_list,
  vars = c("broken_or_missing_filling", "sensitive_teeth", "dental_discomfort", "difficulty_chewing"),
  section_label = "Chief complaint / dental symptom",
  label_map = label_map
)

table_body <- bind_rows(
  region_row,
  patient_n_row,
  make_section_row("Demographic characteristics"),
  age_row,
  sex_rows,
  race_rows,
  allergy_rows,
  comorbidity_rows
  # chief_rows
)

# ============================================================
# 9) BUILD GT TABLE
# ============================================================

tbl1_gt <- table_body %>%
  gt() %>%
  cols_label(
    Characteristic = "Characteristic",
    Overall = "Overall",
    `SITE 1` = "SITE 1",
    `SITE 2` = "SITE 2",
    `SITE 3` = "SITE 3",
    `SITE 4` = "SITE 4",
    `SITE 5` = "SITE 5"
  ) %>%
  tab_header(
    title = md("**Table 1. Patient-level cohort characteristics by institution, 2021–2023**")
  ) %>%
  cols_align(
    align = "left",
    columns = Characteristic
  ) %>%
  cols_align(
    align = "center",
    columns = c(Overall, `SITE 1`, `SITE 2`, `SITE 3`, `SITE 4`, `SITE 5`)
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
      rows = row_type == "section",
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
  cols_width(
    Characteristic ~ px(360),
    Overall ~ px(170),
    `SITE 1` ~ px(150),
    `SITE 2` ~ px(150),
    `SITE 3` ~ px(150),
    `SITE 4` ~ px(150),
    `SITE 5` ~ px(150)
  ) %>%
  tab_options(
    table.width = pct(100),
    table.font.size = px(23),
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
        "Cohort was restricted to patients with at least one encounter from 2021–2023. ",
        "Age is presented as median (IQR); categorical variables are presented as column percentages. ",
        "Antibiotic allergy and comorbidity rows indicate the proportion of patients with a documented 'Yes.' ",
        "Race/ethnicity was harmonized from structured race and ethnicity fields and includes an explicit Unknown category. ",
        "Of ",
        scales::comma(nrow(dat)),
        " patients in the descriptive cohort, ",
        scales::comma(known_race_patients),
        " (",
        round(100 * known_race_patients / nrow(dat), 1),
        "%) had documented race/ethnicity and were eligible for adjusted regression analyses."
      )
    )
  ) %>%
  cols_hide(columns = row_type)

# ============================================================
# 10) SAVE TABLE
# ============================================================

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gtsave(tbl1_gt, file.path(out_dir, "Table1_Patient_ByInstitution_2021_2023_withN.html"))
gtsave(tbl1_gt, file.path(out_dir, "Table1_Patient_ByInstitution_2021_2023_withN.rtf"))
gtsave(tbl1_gt, file.path(out_dir, "Table1_Patient_ByInstitution_2021_2023_withN.docx"))


