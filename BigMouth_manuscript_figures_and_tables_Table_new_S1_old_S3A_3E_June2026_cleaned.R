# ============================================================
# Table S1A–S1E
# Patient-level characteristics by race/ethnicity within institution,
# including ZIP3-linked socioeconomic tertiles
# ============================================================

library(tidyverse)
library(readxl)
library(janitor)
library(gt)
library(scales)
library(tidycensus)
library(sf)
library(tigris)

options(tigris_use_cache = TRUE)

# ============================================================
# 0) SETTINGS
# ============================================================

ACS_YEAR   <- 2024   # 2020-2024 ACS 5-year estimates
SHAPE_YEAR <- 2020   # geometry year for tigris ZCTAs/states

path_patient_master <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "patient_vars_for_encounter_month.rds")
path_xlsx           <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "data_extract_03192026.xlsx")

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data")
tab_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
qc_dir  <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "qc")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

# If needed, run once:
# census_api_key("YOUR_CENSUS_API_KEY", install = TRUE)
# readRenviron("~/.Renviron")

# ============================================================
# 1) LOAD FILES
# ============================================================

patient_master <- readRDS(path_patient_master) %>%
  clean_names() %>%
  mutate(patient_num = as.character(patient_num))

patient_lvl_raw <- read_excel(path_xlsx, sheet = "Patient_lvl") %>%
  clean_names() %>%
  mutate(patient_num = as.character(patient_num))

# ============================================================
# 2) HELPER FUNCTIONS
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

pct_fmt <- function(num, den, digits = 1) {
  if (is.na(den) || den == 0) return("—")
  sprintf(paste0("%.", digits, "f%%"), 100 * num / den)
}

median_iqr_fmt <- function(x, digits = 1, prefix = "", suffix = "") {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return("—")
  
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  
  paste0(
    prefix,
    format(round(q[2], digits), nsmall = digits, big.mark = ","),
    " (",
    prefix, format(round(q[1], digits), nsmall = digits, big.mark = ","),
    ", ",
    prefix, format(round(q[3], digits), nsmall = digits, big.mark = ","),
    ")",
    suffix
  )
}

make_section_row <- function(label) {
  tibble(
    Characteristic = label,
    Unknown = "",
    White = "",
    Black = "",
    Hispanic = "",
    Asian = "",
    Other = "",
    row_type = "section"
  )
}

make_cont_row <- function(df_list, var, label, digits = 1, prefix = "", suffix = "") {
  tibble(
    Characteristic = label,
    Unknown = median_iqr_fmt(df_list[["Unknown"]][[var]], digits = digits, prefix = prefix, suffix = suffix),
    White = median_iqr_fmt(df_list[["White"]][[var]], digits = digits, prefix = prefix, suffix = suffix),
    Black = median_iqr_fmt(df_list[["Black"]][[var]], digits = digits, prefix = prefix, suffix = suffix),
    Hispanic = median_iqr_fmt(df_list[["Hispanic"]][[var]], digits = digits, prefix = prefix, suffix = suffix),
    Asian = median_iqr_fmt(df_list[["Asian"]][[var]], digits = digits, prefix = prefix, suffix = suffix),
    Other = median_iqr_fmt(df_list[["Other"]][[var]], digits = digits, prefix = prefix, suffix = suffix),
    row_type = "data"
  )
}

make_cat_rows_all_den <- function(df_list, var, var_label, levels_to_show, indent = TRUE) {
  header <- tibble(
    Characteristic = var_label,
    Unknown = "",
    White = "",
    Black = "",
    Hispanic = "",
    Asian = "",
    Other = "",
    row_type = "section"
  )
  
  rows <- lapply(levels_to_show, function(lvl) {
    tibble(
      Characteristic = if (indent) paste0("  ", lvl) else lvl,
      Unknown = {
        x <- as.character(df_list[["Unknown"]][[var]])
        pct_fmt(sum(x == lvl, na.rm = TRUE), nrow(df_list[["Unknown"]]))
      },
      White = {
        x <- as.character(df_list[["White"]][[var]])
        pct_fmt(sum(x == lvl, na.rm = TRUE), nrow(df_list[["White"]]))
      },
      Black = {
        x <- as.character(df_list[["Black"]][[var]])
        pct_fmt(sum(x == lvl, na.rm = TRUE), nrow(df_list[["Black"]]))
      },
      Hispanic = {
        x <- as.character(df_list[["Hispanic"]][[var]])
        pct_fmt(sum(x == lvl, na.rm = TRUE), nrow(df_list[["Hispanic"]]))
      },
      Asian = {
        x <- as.character(df_list[["Asian"]][[var]])
        pct_fmt(sum(x == lvl, na.rm = TRUE), nrow(df_list[["Asian"]]))
      },
      Other = {
        x <- as.character(df_list[["Other"]][[var]])
        pct_fmt(sum(x == lvl, na.rm = TRUE), nrow(df_list[["Other"]]))
      },
      row_type = "data"
    )
  }) %>% bind_rows()
  
  bind_rows(header, rows)
}

make_yes_row_all_den <- function(df_list, var, label) {
  tibble(
    Characteristic = label,
    Unknown = {
      x <- as.character(df_list[["Unknown"]][[var]])
      pct_fmt(sum(x == "Yes", na.rm = TRUE), nrow(df_list[["Unknown"]]))
    },
    White = {
      x <- as.character(df_list[["White"]][[var]])
      pct_fmt(sum(x == "Yes", na.rm = TRUE), nrow(df_list[["White"]]))
    },
    Black = {
      x <- as.character(df_list[["Black"]][[var]])
      pct_fmt(sum(x == "Yes", na.rm = TRUE), nrow(df_list[["Black"]]))
    },
    Hispanic = {
      x <- as.character(df_list[["Hispanic"]][[var]])
      pct_fmt(sum(x == "Yes", na.rm = TRUE), nrow(df_list[["Hispanic"]]))
    },
    Asian = {
      x <- as.character(df_list[["Asian"]][[var]])
      pct_fmt(sum(x == "Yes", na.rm = TRUE), nrow(df_list[["Asian"]]))
    },
    Other = {
      x <- as.character(df_list[["Other"]][[var]])
      pct_fmt(sum(x == "Yes", na.rm = TRUE), nrow(df_list[["Other"]]))
    },
    row_type = "data"
  )
}

site_suffix_map <- c(
  "SITE_1" = "A",
  "SITE_2" = "B",
  "SITE_3" = "C",
  "SITE_4" = "D",
  "SITE_5" = "E"
)

# ============================================================
# 3) GET PATIENT ZIP3 FROM Patient_lvl
# ============================================================

patient_zip3 <- patient_lvl_raw %>%
  transmute(
    patient_num = as.character(patient_num),
    zip3 = str_extract(
      str_pad(as.character(zip_code), width = 3, side = "left", pad = "0"),
      "^\\d{3}$"
    )
  ) %>%
  distinct(patient_num, .keep_all = TRUE)

write_csv(patient_zip3, file.path(qc_dir, "patient_zip3_from_patient_lvl.csv"))

# ============================================================
# 4) BUILD PATIENT-LEVEL FILE WITH ZIP3
# ============================================================

dat0 <- patient_master %>%
  left_join(patient_zip3, by = "patient_num")

saveRDS(dat0, file.path(out_dir, "patient_vars_for_encounter_month_with_zip3_only.rds"))

# ============================================================
# 5) MAJORITY ZIP3 QC BY SITE
# ============================================================

site_zip3_counts <- dat0 %>%
  count(institution, zip3, name = "n_patients") %>%
  filter(!is.na(zip3)) %>%
  arrange(institution, desc(n_patients), zip3)

site_majority_zip3 <- site_zip3_counts %>%
  group_by(institution) %>%
  slice_max(order_by = n_patients, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(
    majority_zip3 = zip3,
    majority_zip3_n_patients = n_patients
  )

write_csv(site_zip3_counts, file.path(qc_dir, "site_zip3_counts.csv"))
write_csv(site_majority_zip3, file.path(qc_dir, "site_majority_zip3.csv"))

# ============================================================
# 6) PRIVATE SITE -> STATE MAP
# ============================================================

# Supply the authorized mapping locally; never commit this file.
site_map_path <- Sys.getenv("BIGMOUTH_SITE_MAP", unset = file.path("private", "site_to_state.csv"))
if (!file.exists(site_map_path)) {
  stop("Set BIGMOUTH_SITE_MAP to an authorized private site-to-state CSV.")
}
site_to_state <- readr::read_csv(
  site_map_path,
  col_types = readr::cols(institution = readr::col_character(), state_abbr = readr::col_character()),
  show_col_types = FALSE
) %>% select(institution, state_abbr)
if (anyNA(site_to_state) || anyDuplicated(site_to_state$institution) ||
    !setequal(site_to_state$institution, unique(as.character(dat0$institution))) ||
    any(!grepl("^[A-Z]{2}$", site_to_state$state_abbr))) {
  stop("Private mapping must contain one valid state abbreviation per institution.")
}

site_to_state_qc <- site_to_state %>%
  left_join(site_majority_zip3, by = "institution")

write_csv(site_to_state_qc, file.path(qc_dir, "site_to_state_qc.csv"))

# ============================================================
# 7) ACS ZCTA SES DATA
# ============================================================

zcta_acs <- get_acs(
  geography = "zcta",
  year = ACS_YEAR,
  survey = "acs5",
  variables = c(
    median_household_income = "B19013_001",
    households = "B11001_001",
    poverty_n = "B17001_002",
    poverty_d = "B17001_001",
    unemployed_n = "B23025_005",
    labor_force_d = "B23025_003"
  ),
  output = "wide"
)

zcta_ses <- zcta_acs %>%
  transmute(
    zcta = GEOID,
    zip3 = str_sub(GEOID, 1, 3),
    median_household_income = suppressWarnings(as.numeric(median_household_incomeE)),
    households = suppressWarnings(as.numeric(householdsE)),
    poverty_n = suppressWarnings(as.numeric(poverty_nE)),
    poverty_d = suppressWarnings(as.numeric(poverty_dE)),
    unemployed_n = suppressWarnings(as.numeric(unemployed_nE)),
    labor_force_d = suppressWarnings(as.numeric(labor_force_dE))
  ) %>%
  filter(!is.na(zip3), str_detect(zip3, "^\\d{3}$"))

# ============================================================
# 8) ZCTA -> STATE LOOKUP
# ============================================================

zcta_sf <- tigris::zctas(
  cb = TRUE,
  year = SHAPE_YEAR,
  class = "sf"
) %>%
  st_make_valid() %>%
  st_transform(5070) %>%
  mutate(
    zcta = if ("ZCTA5CE20" %in% names(.)) ZCTA5CE20 else
      if ("ZCTA5CE10" %in% names(.)) ZCTA5CE10 else GEOID,
    zip3 = substr(zcta, 1, 3)
  ) %>%
  select(zcta, zip3, geometry)

states_sf <- tigris::states(
  cb = TRUE,
  year = SHAPE_YEAR,
  class = "sf"
) %>%
  st_make_valid() %>%
  st_transform(5070) %>%
  transmute(
    state_abbr = STUSPS,
    state_name = NAME,
    geometry
  )

zcta_centroids <- st_point_on_surface(zcta_sf)

zcta_state <- st_join(
  zcta_centroids,
  states_sf,
  join = st_within,
  left = TRUE
) %>%
  st_drop_geometry() %>%
  select(zcta, state_abbr, state_name) %>%
  distinct()

states_used <- site_to_state %>%
  distinct(state_abbr)

zcta_state_used <- zcta_state %>%
  semi_join(states_used, by = "state_abbr")

write_csv(zcta_state_used, file.path(qc_dir, "zcta_state_lookup_used.csv"))

# ============================================================
# 9) CREATE STATE-SPECIFIC ZIP3 SES
# ============================================================

zcta_ses_with_state <- zcta_ses %>%
  left_join(zcta_state_used, by = "zcta")

zip3_ses_by_state <- zcta_ses_with_state %>%
  filter(!is.na(state_abbr), !is.na(zip3)) %>%
  group_by(state_abbr, zip3) %>%
  summarise(
    ses_median_household_income = if_else(
      sum(!is.na(median_household_income) & !is.na(households) & households > 0) > 0,
      weighted.mean(median_household_income, w = households, na.rm = TRUE),
      NA_real_
    ),
    ses_poverty_rate = if_else(
      sum(poverty_d, na.rm = TRUE) > 0,
      100 * sum(poverty_n, na.rm = TRUE) / sum(poverty_d, na.rm = TRUE),
      NA_real_
    ),
    ses_unemployment_rate = if_else(
      sum(labor_force_d, na.rm = TRUE) > 0,
      100 * sum(unemployed_n, na.rm = TRUE) / sum(labor_force_d, na.rm = TRUE),
      NA_real_
    ),
    n_zctas = n(),
    .groups = "drop"
  )

write_csv(
  zip3_ses_by_state,
  file.path(out_dir, "zip3_ses_by_state_acs_2020_2024.csv")
)

# ============================================================
# 10) STATE-SPECIFIC ZIP3 TERTILES
# ============================================================

zip3_state_categories <- zip3_ses_by_state %>%
  group_by(state_abbr) %>%
  mutate(
    income_tertile_num = ntile(ses_median_household_income, 3),
    poverty_tertile_num = ntile(ses_poverty_rate, 3),
    unemployment_tertile_num = ntile(ses_unemployment_rate, 3)
  ) %>%
  ungroup() %>%
  mutate(
    income_tertile = recode(income_tertile_num, `1` = "Lower", `2` = "Middle", `3` = "Higher"),
    poverty_tertile = recode(poverty_tertile_num, `1` = "Lower", `2` = "Middle", `3` = "Higher"),
    unemployment_tertile = recode(unemployment_tertile_num, `1` = "Lower", `2` = "Middle", `3` = "Higher")
  ) %>%
  mutate(
    ses_complete = !is.na(ses_median_household_income) &
      !is.na(ses_poverty_rate) &
      !is.na(ses_unemployment_rate),
    income_tertile = if_else(ses_complete, income_tertile, NA_character_),
    poverty_tertile = if_else(ses_complete, poverty_tertile, NA_character_),
    unemployment_tertile = if_else(ses_complete, unemployment_tertile, NA_character_)
  ) %>%
  select(
    state_abbr,
    zip3,
    ses_median_household_income,
    ses_poverty_rate,
    ses_unemployment_rate,
    income_tertile,
    poverty_tertile,
    unemployment_tertile
  )

write_csv(zip3_state_categories, file.path(out_dir, "zip3_state_categories.csv"))

# ============================================================
# 11) MERGE ZIP3 SES CATEGORIES INTO PATIENT FILE
# ============================================================

dat <- dat0 %>%
  left_join(site_to_state, by = "institution") %>%
  left_join(zip3_state_categories, by = c("state_abbr", "zip3")) %>%
  mutate(
    income_tertile = forcats::fct_na_value_to_level(
      factor(income_tertile, levels = c("Lower", "Middle", "Higher")),
      level = "Missing"
    ),
    poverty_tertile = forcats::fct_na_value_to_level(
      factor(poverty_tertile, levels = c("Lower", "Middle", "Higher")),
      level = "Missing"
    ),
    unemployment_tertile = forcats::fct_na_value_to_level(
      factor(unemployment_tertile, levels = c("Lower", "Middle", "Higher")),
      level = "Missing"
    )
  )

write_csv(
  dat,
  file.path(out_dir, "patient_vars_for_encounter_month_with_zip3_state_ses_categories.csv")
)

saveRDS(
  dat,
  file.path(out_dir, "patient_vars_for_encounter_month_with_zip3_state_ses_categories.rds")
)

# ============================================================
# 12) QC
# ============================================================

qc_summary <- dat %>%
  summarise(
    n_rows = n(),
    n_patients = n_distinct(patient_num),
    n_unique_zip3 = n_distinct(zip3, na.rm = TRUE),
    pct_missing_zip3 = 100 * mean(is.na(zip3)),
    pct_missing_income_cat = 100 * mean(as.character(income_tertile) == "Missing"),
    pct_missing_poverty_cat = 100 * mean(as.character(poverty_tertile) == "Missing"),
    pct_missing_unemployment_cat = 100 * mean(as.character(unemployment_tertile) == "Missing")
  )

write_csv(qc_summary, file.path(qc_dir, "s3_state_anchored_ses_qc_summary.csv"))

# ============================================================
# 13) CLEAN VARIABLES FOR TABLE
# ============================================================


dat <- readRDS(
  file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "patient_vars_for_encounter_month_with_zip3_state_ses_categories.rds")
)

race_levels_s2 <- c(
  "Unknown",
  "White",
  "Black",
  "Hispanic",
  "Asian",
  "Other"
)

sex_source <- if ("sex" %in% names(dat)) "sex" else "gender"

dat <- dat %>%
  mutate(
    race_s2 = as_unknown(final_race),
    race_s2 = case_when(
      race_s2 == "White" ~ "White",
      race_s2 %in% c("Black", "Black or African American") ~ "Black",
      race_s2 == "Hispanic" ~ "Hispanic",
      race_s2 == "Asian" ~ "Asian",
      race_s2 %in% c(
        "American Indian or Alaska Native",
        "Native Hawaiian or Other Pacific Islander",
        "Multiracial",
        "Some Other Race",
        "Other"
      ) ~ "Other",
      race_s2 %in% c("Missing/Unknown", "Unknown") ~ "Unknown",
      TRUE ~ "Unknown"
    ),
    race_s2 = factor(race_s2, levels = race_levels_s2),
    
    age_clean = suppressWarnings(as.numeric(age)),
    
    sex_clean = case_when(
      as.character(.data[[sex_source]]) %in% c("Other", "Others") ~ "Other",
      TRUE ~ as.character(.data[[sex_source]])
    ),
    sex_clean = as_unknown(sex_clean),
    sex_clean = factor(sex_clean, levels = c("Female", "Male", "Other", "Unknown")),
    
    institution_clean = as.character(institution),
    institution_clean = if_else(is.na(institution_clean) | institution_clean == "", "Unknown", institution_clean),
    
    penicilline_allergy_std = as_yes_no_na(penicilline_allergy),
    penicillin_or_other_antibiotics_allergy_std = as_yes_no_na(penicillin_or_other_antibiotics_allergy),
    other_antibiotics_std = as_yes_no_na(other_antibiotics),
    diabetes_clean = as_yes_no_na(diabetes),
    copd_clean = as_yes_no_na(copd)
  ) %>%
  mutate(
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
    )
  )

site_levels <- dat %>%
  pull(institution_clean) %>%
  unique() %>%
  sort()


# ============================================================
# 14) BUILD + SAVE ONE COMBINED TABLE FOR ALL SITES
# ============================================================

all_sites_tables <- list()

for (site_i in site_levels) {
  
  dsite <- dat %>%
    filter(institution_clean == site_i)
  
  df_list <- list(
    Unknown  = dsite %>% filter(race_s2 == "Unknown"),
    White    = dsite %>% filter(race_s2 == "White"),
    Black    = dsite %>% filter(race_s2 == "Black"),
    Hispanic = dsite %>% filter(race_s2 == "Hispanic"),
    Asian    = dsite %>% filter(race_s2 == "Asian"),
    Other    = dsite %>% filter(race_s2 == "Other")
  )
  
  site_n <- sapply(df_list, nrow)
  
  table_body <- bind_rows(
    tibble(
      Characteristic = "n",
      Unknown = comma(site_n["Unknown"]),
      White = comma(site_n["White"]),
      Black = comma(site_n["Black"]),
      Hispanic = comma(site_n["Hispanic"]),
      Asian = comma(site_n["Asian"]),
      Other = comma(site_n["Other"]),
      row_type = "data"
    ),
    make_section_row("Demographic characteristics"),
    make_cont_row(df_list, "age_clean", "Age, y", digits = 1),
    make_cat_rows_all_den(df_list, "sex_clean", "Sex", c("Female", "Male", "Other", "Unknown")),
    make_section_row("Allergy"),
    make_yes_row_all_den(df_list, "antibiotic_allergy_documented", "Documented antibiotic allergy"),
    make_section_row("Comorbidity"),
    make_yes_row_all_den(df_list, "diabetes_clean", "Diabetes"),
    make_yes_row_all_den(df_list, "copd_clean", "COPD"),
    make_cat_rows_all_den(df_list, "income_tertile", "ZIP3-linked income tertile", c("Lower", "Middle", "Higher", "Missing")),
    make_cat_rows_all_den(df_list, "poverty_tertile", "ZIP3-linked poverty tertile", c("Lower", "Middle", "Higher", "Missing")),
    make_cat_rows_all_den(df_list, "unemployment_tertile", "ZIP3-linked unemployment tertile", c("Lower", "Middle", "Higher", "Missing"))
  ) %>%
    mutate(
      Institution = site_i,
      .before = Characteristic
    )
  
  all_sites_tables[[site_i]] <- table_body
}

# Combine all sites into one big table
table_s1_combined <- bind_rows(all_sites_tables)

# Save source values
write_csv(
  table_s1_combined %>% select(-row_type),
  file.path(tab_dir, "TableS1_combined_all_sites_values.csv")
)

# Build combined gt table
tbl_s1_combined <- table_s1_combined %>%
  gt(groupname_col = "Institution") %>%
  tab_header(
    title = md("**Table S1. Patient-level characteristics by race/ethnicity within institution**")
  ) %>%
  cols_label(
    Characteristic = "Characteristic",
    Unknown = md("**Unknown**"),
    White = md("White"),
    Black = md("Black"),
    Hispanic = md("Hispanic"),
    Asian = md("Asian"),
    Other = md("Other")
  ) %>%
  cols_align(align = "left", columns = Characteristic) %>%
  cols_align(
    align = "center",
    columns = c(Unknown, White, Black, Hispanic, Asian, Other)
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold"), cell_fill(color = "#F7F7F7")),
    locations = cells_body(rows = row_type == "section", columns = everything())
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold")),
    locations = cells_body(columns = Unknown)
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold", size = px(18))),
    locations = cells_title(groups = "title")
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold", size = px(14))),
    locations = cells_column_labels(everything())
  ) %>%
  cols_width(
    Characteristic ~ px(360),
    Unknown ~ px(125),
    White ~ px(125),
    Black ~ px(125),
    Hispanic ~ px(125),
    Asian ~ px(125),
    Other ~ px(125)
  ) %>%
  tab_options(
    table.width = pct(100),
    table.font.size = px(15),
    data_row.padding = px(5),
    heading.padding = px(6),
    column_labels.padding = px(6),
    source_notes.font.size = px(11),
    table_body.hlines.width = px(1),
    column_labels.border.top.width = px(1.5),
    column_labels.border.bottom.width = px(1.5),
    table.border.top.width = px(1.5),
    table.border.bottom.width = px(1.5),
    row_group.font.weight = "bold",
    row_group.background.color = "#EDEDED"
  ) %>%
  tab_source_note(
    source_note = md(
      paste(
        "Values are presented within institution.",
        "Age is shown as median (IQR).",
        "Categorical rows are presented as percentages using all patients in each race/ethnicity category within institution as the denominator.",
        "Other includes American Indian or Alaska Native, Native Hawaiian or Other Pacific Islander, Multiracial, and Some Other Race.",
        "ZIP3-linked socioeconomic measures were derived from ACS 2020–2024 5-year ZCTA estimates aggregated to the 3-digit ZIP prefix.",
        "Income, poverty, and unemployment tertiles were defined using state-specific ZIP3 distributions."
      )
    )
  ) %>%
  cols_hide(columns = row_type)

tbl_s1_combined

# Save one combined editable/display table
gtsave(
  tbl_s1_combined,
  file.path(tab_dir, "TableS1_combined_all_sites.html")
)

gtsave(
  tbl_s1_combined,
  file.path(tab_dir, "TableS1_combined_all_sites.rtf")
)


gtsave(
  tbl_s1_combined,
  file.path(tab_dir, "TableS1_combined_all_sites.docx")
)

# # ============================================================
# # 14) BUILD + SAVE ONE TABLE PER SITE
# # ============================================================
# 
# for (site_i in site_levels) {
#   
#   dsite <- dat %>%
#     filter(institution_clean == site_i)
#   
#   df_list <- list(
#     Unknown = dsite %>% filter(race_s2 == "Unknown"),
#     White   = dsite %>% filter(race_s2 == "White"),
#     Black   = dsite %>% filter(race_s2 == "Black"),
#     Hispanic = dsite %>% filter(race_s2 == "Hispanic"),
#     Asian   = dsite %>% filter(race_s2 == "Asian"),
#     Other   = dsite %>% filter(race_s2 == "Other")
#   )
#   
#   site_n <- sapply(df_list, nrow)
#   
#   table_body <- bind_rows(
#     tibble(
#       Characteristic = "n",
#       Unknown = comma(site_n["Unknown"]),
#       White = comma(site_n["White"]),
#       Black = comma(site_n["Black"]),
#       Hispanic = comma(site_n["Hispanic"]),
#       Asian = comma(site_n["Asian"]),
#       Other = comma(site_n["Other"]),
#       row_type = "data"
#     ),
#     make_section_row("Demographic characteristics"),
#     make_cont_row(df_list, "age_clean", "Age, y", digits = 1),
#     make_cat_rows_all_den(df_list, "sex_clean", "Sex", c("Female", "Male", "Other", "Unknown")),
#     make_section_row("Allergy"),
#     make_yes_row_all_den(df_list, "antibiotic_allergy_documented", "Documented antibiotic allergy"),
#     make_section_row("Comorbidity"),
#     make_yes_row_all_den(df_list, "diabetes_clean", "Diabetes"),
#     make_yes_row_all_den(df_list, "copd_clean", "COPD"),
#     make_cat_rows_all_den(df_list, "income_tertile", "ZIP3-linked income tertile", c("Lower", "Middle", "Higher", "Missing")),
#     make_cat_rows_all_den(df_list, "poverty_tertile", "ZIP3-linked poverty tertile", c("Lower", "Middle", "Higher", "Missing")),
#     make_cat_rows_all_den(df_list, "unemployment_tertile", "ZIP3-linked unemployment tertile", c("Lower", "Middle", "Higher", "Missing"))
#   )
#   
#   suffix_i <- unname(site_suffix_map[site_i])
#   
#   tbl <- table_body %>%
#     gt() %>%
#     tab_header(
#       title = md(paste0(
#         "**Table S1", suffix_i,
#         ". Patient-level characteristics by race/ethnicity within institution (", site_i, ")**"
#       ))
#     ) %>%
#     cols_label(
#       Characteristic = "Characteristic",
#       Unknown = md("**Unknown**"),
#       White = md("White"),
#       Black = md("Black"),
#       Hispanic = md("Hispanic"),
#       Asian = md("Asian"),
#       Other = md("Other")
#     ) %>%
#     cols_align(align = "left", columns = Characteristic) %>%
#     cols_align(align = "center", columns = c(Unknown, White, Black, Hispanic, Asian, Other)) %>%
#     tab_style(
#       style = list(cell_text(weight = "bold"), cell_fill(color = "#F7F7F7")),
#       locations = cells_body(rows = row_type == "section", columns = everything())
#     ) %>%
#     tab_style(
#       style = list(cell_text(weight = "bold")),
#       locations = cells_body(columns = Unknown)
#     ) %>%
#     tab_style(
#       style = list(cell_text(weight = "bold", size = px(18))),
#       locations = cells_title(groups = "title")
#     ) %>%
#     tab_style(
#       style = list(cell_text(weight = "bold", size = px(14))),
#       locations = cells_column_labels(everything())
#     ) %>%
#     cols_width(
#       Characteristic ~ px(360),
#       Unknown ~ px(125),
#       White ~ px(125),
#       Black ~ px(125),
#       Hispanic ~ px(125),
#       Asian ~ px(125),
#       Other ~ px(125)
#     ) %>%
#     tab_options(
#       table.width = pct(100),
#       table.font.size = px(16),
#       data_row.padding = px(6),
#       heading.padding = px(6),
#       column_labels.padding = px(6),
#       source_notes.font.size = px(11),
#       table_body.hlines.width = px(1),
#       column_labels.border.top.width = px(1.5),
#       column_labels.border.bottom.width = px(1.5),
#       table.border.top.width = px(1.5),
#       table.border.bottom.width = px(1.5)
#     ) %>%
#     tab_source_note(
#       source_note = md(
#         paste(
#           "Values are presented within institution.",
#           "Age is shown as median (IQR).",
#           "Categorical rows are presented as percentages using all patients in each race/ethnicity category within institution as the denominator.",
#           "Other includes American Indian or Alaska Native, Native Hawaiian or Other Pacific Islander, Multiracial, and Some Other Race.",
#           "ZIP3-linked socioeconomic measures were derived from ACS 2020–2024 5-year ZCTA estimates aggregated to the 3-digit ZIP prefix.",
#           "Income, poverty, and unemployment tertiles were defined using state-specific ZIP3 distributions."
#         )
#       )
#     ) %>%
#     cols_hide(columns = row_type)
#   
#   gtsave(tbl, file.path(tab_dir, paste0("TableS1", suffix_i, "_", site_i, ".html")))
#   gtsave(tbl, file.path(tab_dir, paste0("TableS1", suffix_i, "_", site_i, ".rtf")))
#   
#   write_csv(
#     table_body %>% select(-row_type),
#     file.path(tab_dir, paste0("TableS1", suffix_i, "_", site_i, "_values.csv"))
#   )
# }
# 
