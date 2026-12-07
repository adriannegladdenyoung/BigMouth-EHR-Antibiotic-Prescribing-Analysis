# ============================================================
# Table S2 — ENCOUNTER-LEVEL DESCRIPTIVE ANTIBIOTIC
# PRESCRIBING OUTCOMES BY RACE/ETHNICITY AND INSTITUTION
# Adds: Oral amoxicillin among antibiotic encounters
# ============================================================

library(dplyr)
library(stringr)
library(tidyr)
library(gt)
library(readr)

# ============================================================
# 1) LOAD ANALYTIC DATA
# ============================================================

encounter_master_month <- readRDS(
  file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip_year.rds")
)

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2) SETTINGS
# ============================================================

START_YEAR <- 2021
END_YEAR   <- 2023

site_labels <- c("SITE 1", "SITE 2", "SITE 3", "SITE 4", "SITE 5")
race_order_all <- c("White", "Black", "Hispanic", "Asian", "Other", "Unknown")

AMOX_GT_STANDARD_CUTOFF   <- 10500
CLINDA_GT_STANDARD_CUTOFF <- 8400

# ============================================================
# 3) HELPERS
# ============================================================

extract_year <- function(x) {
  suppressWarnings(as.integer(substr(as.character(x), 1, 4)))
}

clean_binary01 <- function(x) {
  case_when(
    is.na(x) ~ 0L,
    x %in% c(TRUE, 1, "1", "TRUE", "Yes", "YES", "yes") ~ 1L,
    TRUE ~ 0L
  )
}

collapse_race_table <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x_low <- str_to_lower(x)
  
  case_when(
    is.na(x) ~ "Unknown",
    x == "" ~ "Unknown",
    x_low %in% c(
      "missing", "unknown", "missing/unknown",
      "declined", "refused", "not reported", "na", "n/a"
    ) ~ "Unknown",
    str_detect(x_low, "^white$") ~ "White",
    str_detect(x_low, "black|african american") ~ "Black",
    str_detect(x_low, "hispanic|latino") ~ "Hispanic",
    str_detect(x_low, "^asian$") ~ "Asian",
    str_detect(
      x_low,
      "american indian|alaska native|native hawaiian|pacific islander|multiracial|other"
    ) ~ "Other",
    TRUE ~ "Other"
  )
}

fmt_n <- function(x) {
  ifelse(is.na(x), "0", formatC(x, format = "d", big.mark = ","))
}

fmt_n_pct <- function(n, denom, digits = 1) {
  ifelse(
    is.na(n) | is.na(denom) | denom == 0,
    "0",
    paste0(
      formatC(n, format = "d", big.mark = ","),
      " (",
      formatC(100 * n / denom, format = "f", digits = digits),
      "%)"
    )
  )
}

fmt_med_iqr <- function(x, digits = 0) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("NA")
  
  med <- median(x)
  q1  <- quantile(x, 0.25, names = FALSE)
  q3  <- quantile(x, 0.75, names = FALSE)
  
  paste0(
    formatC(round(med, digits), format = "f", digits = digits, big.mark = ","),
    " (",
    formatC(round(q1, digits), format = "f", digits = digits, big.mark = ","),
    "–",
    formatC(round(q3, digits), format = "f", digits = digits, big.mark = ","),
    ")"
  )
}

# ============================================================
# 4) PREP ANALYTIC DATASET
# ============================================================

table_df <- encounter_master_month %>%
  mutate(
    encounter_year = extract_year(encounter_month),
    institution = recode(
      as.character(institution),
      "SITE_1" = "SITE 1",
      "SITE_2" = "SITE 2",
      "SITE_3" = "SITE 3",
      "SITE_4" = "SITE 4",
      "SITE_5" = "SITE 5"
    ),
    final_race = collapse_race_table(final_race),
    final_race = factor(final_race, levels = race_order_all),
    
    any_oral_antibiotic  = clean_binary01(any_oral_antibiotic),
    any_oral_clindamycin = clean_binary01(any_oral_clindamycin),
    self_reported_abx    = clean_binary01(any_self_reported_abx),
    
    n_oral_amoxicillin_rx = suppressWarnings(as.integer(n_oral_amoxicillin_rx)),
    n_oral_clindamycin_rx = suppressWarnings(as.integer(n_oral_clindamycin_rx)),
    
    total_oral_amoxicillin_dose_mg = suppressWarnings(as.numeric(total_oral_amoxicillin_dose_mg)),
    total_oral_clindamycin_dose_mg = suppressWarnings(as.numeric(total_oral_clindamycin_dose_mg))
  ) %>%
  filter(!is.na(encounter_year)) %>%
  filter(encounter_year >= START_YEAR, encounter_year <= END_YEAR) %>%
  filter(institution %in% site_labels) %>%
  mutate(
    any_oral_antibiotic_main  = if_else(self_reported_abx == 1L, 0L, any_oral_antibiotic),
    any_oral_clindamycin_main = if_else(self_reported_abx == 1L, 0L, any_oral_clindamycin),
    
    any_amoxicillin_rx = coalesce(n_oral_amoxicillin_rx, 0L) > 0L,
    any_clindamycin_rx = coalesce(n_oral_clindamycin_rx, 0L) > 0L,
    
    any_oral_amoxicillin_main = as.integer(any_amoxicillin_rx & self_reported_abx == 0L),
    
    prescribed_amoxicillin_for_dose = any_amoxicillin_rx & self_reported_abx == 0L,
    prescribed_clindamycin_for_dose = any_clindamycin_rx & self_reported_abx == 0L,
    
    amoxicillin_dose_gt_standard = case_when(
      prescribed_amoxicillin_for_dose & !is.na(total_oral_amoxicillin_dose_mg) &
        total_oral_amoxicillin_dose_mg > AMOX_GT_STANDARD_CUTOFF ~ 1L,
      prescribed_amoxicillin_for_dose & !is.na(total_oral_amoxicillin_dose_mg) ~ 0L,
      TRUE ~ NA_integer_
    ),
    
    clindamycin_dose_gt_standard = case_when(
      prescribed_clindamycin_for_dose & !is.na(total_oral_clindamycin_dose_mg) &
        total_oral_clindamycin_dose_mg > CLINDA_GT_STANDARD_CUTOFF ~ 1L,
      prescribed_clindamycin_for_dose & !is.na(total_oral_clindamycin_dose_mg) ~ 0L,
      TRUE ~ NA_integer_
    )
  )


# ============================================================
# Known race/ethnicity counts for Table S2 footnote
# ============================================================

known_race_df <- table_df %>%
  filter(final_race != "Unknown")

known_race_any_abx_n <- known_race_df %>%
  summarise(n = sum(any_oral_antibiotic_main == 1L, na.rm = TRUE)) %>%
  pull(n)

known_race_amox_n <- known_race_df %>%
  filter(any_oral_antibiotic_main == 1L) %>%
  summarise(n = sum(any_oral_amoxicillin_main == 1L, na.rm = TRUE)) %>%
  pull(n)

known_race_clinda_n <- known_race_df %>%
  filter(any_oral_antibiotic_main == 1L) %>%
  summarise(n = sum(any_oral_clindamycin_main == 1L, na.rm = TRUE)) %>%
  pull(n)

known_race_amox_dose_den <- known_race_df %>%
  summarise(n = sum(!is.na(amoxicillin_dose_gt_standard))) %>%
  pull(n)

known_race_amox_high_n <- known_race_df %>%
  summarise(n = sum(amoxicillin_dose_gt_standard == 1L, na.rm = TRUE)) %>%
  pull(n)

known_race_clinda_dose_den <- known_race_df %>%
  summarise(n = sum(!is.na(clindamycin_dose_gt_standard))) %>%
  pull(n)

known_race_clinda_high_n <- known_race_df %>%
  summarise(n = sum(clindamycin_dose_gt_standard == 1L, na.rm = TRUE)) %>%
  pull(n)

known_race_amox_pct <- 100 * known_race_amox_n / known_race_any_abx_n
known_race_clinda_pct <- 100 * known_race_clinda_n / known_race_any_abx_n
known_race_amox_high_pct <- 100 * known_race_amox_high_n / known_race_amox_dose_den
known_race_clinda_high_pct <- 100 * known_race_clinda_high_n / known_race_clinda_dose_den



# ============================================================
# 5) BUILD COLUMN BLOCKS
# ============================================================

make_col_block <- function(df, site_value = NULL, race_levels = race_order_all) {
  dat <- if (is.null(site_value)) df else df %>% filter(institution == site_value)
  
  enc_n <- nrow(dat)
  
  abx_rows <- dat %>%
    group_by(final_race) %>%
    summarise(
      n_enc = n(),
      n_any_abx = sum(any_oral_antibiotic_main == 1L, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = fmt_n_pct(n_any_abx, n_enc)) %>%
    select(final_race, value)
  
  abx_dat <- dat %>% filter(any_oral_antibiotic_main == 1L)
  
  amox_rows <- abx_dat %>%
    group_by(final_race) %>%
    summarise(
      n_abx = n(),
      n_amox = sum(any_oral_amoxicillin_main == 1L, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = fmt_n_pct(n_amox, n_abx)) %>%
    select(final_race, value)
  
  clinda_rows <- abx_dat %>%
    group_by(final_race) %>%
    summarise(
      n_abx = n(),
      n_clinda = sum(any_oral_clindamycin_main == 1L, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = fmt_n_pct(n_clinda, n_abx)) %>%
    select(final_race, value)
  
  amox_dose_rows <- dat %>%
    filter(prescribed_amoxicillin_for_dose, !is.na(total_oral_amoxicillin_dose_mg)) %>%
    group_by(final_race) %>%
    summarise(value = fmt_med_iqr(total_oral_amoxicillin_dose_mg), .groups = "drop")
  
  clinda_dose_rows <- dat %>%
    filter(prescribed_clindamycin_for_dose, !is.na(total_oral_clindamycin_dose_mg)) %>%
    group_by(final_race) %>%
    summarise(value = fmt_med_iqr(total_oral_clindamycin_dose_mg), .groups = "drop")
  
  amox_high_rows <- dat %>%
    filter(prescribed_amoxicillin_for_dose, !is.na(total_oral_amoxicillin_dose_mg)) %>%
    group_by(final_race) %>%
    summarise(
      n_amox = n(),
      n_high = sum(amoxicillin_dose_gt_standard == 1L, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = fmt_n_pct(n_high, n_amox)) %>%
    select(final_race, value)
  
  clinda_high_rows <- dat %>%
    filter(prescribed_clindamycin_for_dose, !is.na(total_oral_clindamycin_dose_mg)) %>%
    group_by(final_race) %>%
    summarise(
      n_clinda = n(),
      n_high = sum(clindamycin_dose_gt_standard == 1L, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(value = fmt_n_pct(n_high, n_clinda)) %>%
    select(final_race, value)
  
  block <- bind_rows(
    tibble(
      Characteristic = "No. of patient-month encounters",
      value = fmt_n(enc_n)
    ),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = abx_rows$value[match(race_levels, abx_rows$final_race)]
    ) %>% mutate(section = "Any oral antibiotic"),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = amox_rows$value[match(race_levels, amox_rows$final_race)]
    ) %>% mutate(section = "Oral amoxicillin among antibiotic encounters"),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = clinda_rows$value[match(race_levels, clinda_rows$final_race)]
    ) %>% mutate(section = "Oral clindamycin among antibiotic encounters"),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = amox_dose_rows$value[match(race_levels, amox_dose_rows$final_race)]
    ) %>% mutate(section = "Total amoxicillin dose, median (IQR), mg"),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = clinda_dose_rows$value[match(race_levels, clinda_dose_rows$final_race)]
    ) %>% mutate(section = "Total clindamycin dose, median (IQR), mg"),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = amox_high_rows$value[match(race_levels, amox_high_rows$final_race)]
    ) %>% mutate(section = "Higher-than-standard amoxicillin dose"),
    tibble(
      Characteristic = paste0("  ", race_levels),
      value = clinda_high_rows$value[match(race_levels, clinda_high_rows$final_race)]
    ) %>% mutate(section = "Higher-than-standard clindamycin dose")
  )
  
  col_name <- ifelse(is.null(site_value), "Overall", site_value)
  
  block %>%
    mutate(section = coalesce(section, "All encounters")) %>%
    select(section, Characteristic, value) %>%
    rename(!!col_name := value)
}

# ============================================================
# 6) BUILD TABLE
# ============================================================

overall_col <- make_col_block(table_df, NULL, race_levels = race_order_all)

site_cols <- lapply(
  site_labels,
  function(s) make_col_block(table_df, s, race_levels = race_order_all)
)

table_merge <- Reduce(
  function(x, y) full_join(x, y, by = c("section", "Characteristic")),
  c(list(overall_col), site_cols)
)

section_order <- c(
  "All encounters",
  "Any oral antibiotic",
  "Oral amoxicillin among antibiotic encounters",
  "Oral clindamycin among antibiotic encounters",
  "Total amoxicillin dose, median (IQR), mg",
  "Total clindamycin dose, median (IQR), mg",
  "Higher-than-standard amoxicillin dose",
  "Higher-than-standard clindamycin dose"
)

section_overall_values <- tibble(
  section = section_order,
  Overall_section_value = c(
    "",
    
    fmt_n_pct(
      sum(table_df$any_oral_antibiotic_main == 1L, na.rm = TRUE),
      nrow(table_df)
    ),
    
    fmt_n_pct(
      sum(table_df$any_oral_amoxicillin_main == 1L & table_df$any_oral_antibiotic_main == 1L, na.rm = TRUE),
      sum(table_df$any_oral_antibiotic_main == 1L, na.rm = TRUE)
    ),
    
    fmt_n_pct(
      sum(table_df$any_oral_clindamycin_main == 1L & table_df$any_oral_antibiotic_main == 1L, na.rm = TRUE),
      sum(table_df$any_oral_antibiotic_main == 1L, na.rm = TRUE)
    ),
    
    "",
    
    "",
    
    fmt_n_pct(
      sum(table_df$amoxicillin_dose_gt_standard == 1L, na.rm = TRUE),
      sum(!is.na(table_df$amoxicillin_dose_gt_standard))
    ),
    
    fmt_n_pct(
      sum(table_df$clindamycin_dose_gt_standard == 1L, na.rm = TRUE),
      sum(!is.na(table_df$clindamycin_dose_gt_standard))
    )
  )
)

table_s1_body <- bind_rows(
  lapply(section_order, function(sec) {
    
    sec_overall <- section_overall_values %>%
      filter(section == sec) %>%
      pull(Overall_section_value)
    
    bind_rows(
      tibble(
        Characteristic = sec,
        Overall = sec_overall,
        `SITE 1` = "",
        `SITE 2` = "",
        `SITE 3` = "",
        `SITE 4` = "",
        `SITE 5` = "",
        row_type = "section"
      ),
      table_merge %>%
        filter(section == sec) %>%
        select(Characteristic, Overall, `SITE 1`, `SITE 2`, `SITE 3`, `SITE 4`, `SITE 5`) %>%
        mutate(row_type = "data")
    )
  })
)

write_csv(table_s1_body, file.path(out_dir, "TableS2_body.csv"))

table_s1_gt <- table_s1_body %>%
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
    title = md("**Table S2. Encounter-level descriptive antibiotic prescribing outcomes by race/ethnicity and institution**")
  ) %>%
  cols_align(align = "left", columns = Characteristic) %>%
  cols_align(
    align = "center",
    columns = c(Overall, `SITE 1`, `SITE 2`, `SITE 3`, `SITE 4`, `SITE 5`)
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold")),
    locations = cells_body(rows = row_type == "section", columns = everything())
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#EEEEEE")),
    locations = cells_body(rows = row_type == "section", columns = everything())
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold", size = px(24))),
    locations = cells_title(groups = "title")
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold", size = px(18))),
    locations = cells_column_labels(everything())
  ) %>%
  tab_style(
    style = cell_text(indent = px(16)),
    locations = cells_body(
      rows = row_type == "data" & Characteristic != "No. of patient-month encounters",
      columns = Characteristic
    )
  ) %>%
  cols_width(
    Characteristic ~ px(430),
    Overall ~ px(170),
    `SITE 1` ~ px(150),
    `SITE 2` ~ px(150),
    `SITE 3` ~ px(150),
    `SITE 4` ~ px(150),
    `SITE 5` ~ px(150)
  ) %>%
  tab_options(
    table.width = pct(100),
    table.font.size = px(19),
    data_row.padding = px(6),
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
      paste(
        "Encounter-level outcomes are shown as n (%) unless otherwise indicated.",
        "Any oral antibiotic is shown among all encounters; amoxicillin and clindamycin are shown among oral antibiotic-receiving encounters.",
        "Dose summaries are restricted to dentist-prescribed oral prescriptions.",
        paste0(
          "Among encounters with known race/ethnicity, oral amoxicillin occurred in ",
          format(known_race_amox_n, big.mark = ","),
          " of ",
          format(known_race_any_abx_n, big.mark = ","),
          " oral antibiotic encounters (",
          formatC(known_race_amox_pct, format = "f", digits = 1),
          "%), and oral clindamycin occurred in ",
          format(known_race_clinda_n, big.mark = ","),
          " of ",
          format(known_race_any_abx_n, big.mark = ","),
          " oral antibiotic encounters (",
          formatC(known_race_clinda_pct, format = "f", digits = 1),
          "%)."
        ),
        paste0(
          "Higher-than-standard amoxicillin dose was defined as > ",
          format(AMOX_GT_STANDARD_CUTOFF, big.mark = ","),
          " mg and occurred in ",
          format(known_race_amox_high_n, big.mark = ","),
          " of ",
          format(known_race_amox_dose_den, big.mark = ","),
          " encounters (",
          formatC(known_race_amox_high_pct, format = "f", digits = 1),
          "%) among encounters with known race/ethnicity."
        ),
        paste0(
          "Higher-than-standard clindamycin dose was defined as > ",
          format(CLINDA_GT_STANDARD_CUTOFF, big.mark = ","),
          " mg and occurred in ",
          format(known_race_clinda_high_n, big.mark = ","),
          " of ",
          format(known_race_clinda_dose_den, big.mark = ","),
          " encounters (",
          formatC(known_race_clinda_high_pct, format = "f", digits = 1),
          "%) among encounters with known race/ethnicity."
        ),
        "Unknown race/ethnicity was retained descriptively because missingness varied across institutions."
      )
    )
  ) %>%
  cols_hide(columns = row_type)

# ============================================================
# 7) SAVE TABLE
# ============================================================

gtsave(table_s1_gt, filename = file.path(out_dir, "TableS2_descriptive_outcomes_final.html"))
gtsave(table_s1_gt, filename = file.path(out_dir, "TableS2_descriptive_outcomes_final.rtf"))
gtsave(table_s1_gt, filename = file.path(out_dir, "TableS2_descriptive_outcomes_final.docx"))

