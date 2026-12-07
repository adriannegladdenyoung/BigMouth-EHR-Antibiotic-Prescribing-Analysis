# ============================================================
# TABLE 2 — ADJUSTED ASSOCIATIONS OF RACE/ETHNICITY WITH
# ENCOUNTER-LEVEL ANTIBIOTIC PRESCRIBING OUTCOMES

# ============================================================

library(dplyr)
library(stringr)
library(tidyr)
library(gt)
library(readr)
library(broom)
library(scales)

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
race_order_all   <- c("White", "Black", "Hispanic", "Asian", "Other", "Unknown")
race_order_known <- c("White", "Black", "Hispanic", "Asian", "Other")
race_order_table <- c("Black", "Hispanic", "Asian", "Other")

outcome_order <- c(
  "Any oral antibiotic",
  "Oral clindamycin among antibiotic encounters",
  "Higher-than-standard amoxicillin total dose",
  "Higher-than-standard clindamycin total dose"
)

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

format_p <- function(p) {
  case_when(
    is.na(p)  ~ "",
    p < 0.001 ~ "<0.001",
    TRUE      ~ sprintf("%.3f", p)
  )
}

extract_race_results <- function(fit, outcome_label, outcome_n) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^final_race")) %>%
    mutate(
      race = case_when(
        term == "final_raceBlack" ~ "Black",
        term == "final_raceHispanic" ~ "Hispanic",
        term == "final_raceAsian" ~ "Asian",
        term == "final_raceOther" ~ "Other",
        TRUE ~ term
      ),
      outcome = outcome_label,
      outcome_n = outcome_n,
      `Adjusted OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      `P value` = format_p(p.value)
    ) %>%
    select(
      outcome,
      outcome_n,
      race,
      `Adjusted OR (95% CI)`,
      `P value`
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
    
    prescribed_amoxicillin_for_dose = any_amoxicillin_rx & self_reported_abx == 0L,
    prescribed_clindamycin_for_dose = any_clindamycin_rx & self_reported_abx == 0L,
    
    amoxicillin_dose_gt_standard = case_when(
      prescribed_amoxicillin_for_dose &
        !is.na(total_oral_amoxicillin_dose_mg) &
        total_oral_amoxicillin_dose_mg > AMOX_GT_STANDARD_CUTOFF ~ 1L,
      prescribed_amoxicillin_for_dose &
        !is.na(total_oral_amoxicillin_dose_mg) ~ 0L,
      TRUE ~ NA_integer_
    ),
    
    clindamycin_dose_gt_standard = case_when(
      prescribed_clindamycin_for_dose &
        !is.na(total_oral_clindamycin_dose_mg) &
        total_oral_clindamycin_dose_mg > CLINDA_GT_STANDARD_CUTOFF ~ 1L,
      prescribed_clindamycin_for_dose &
        !is.na(total_oral_clindamycin_dose_mg) ~ 0L,
      TRUE ~ NA_integer_
    )
  )

# ============================================================
# 5) BUILD MODEL DATASETS
# ============================================================

model_any_abx_df <- table_df %>%
  filter(final_race %in% race_order_known) %>%
  filter(!is.na(age), !is.na(sex), !is.na(primary_proc_category)) %>%
  mutate(
    any_oral_antibiotic_main = as.integer(any_oral_antibiotic_main == 1L),
    final_race = relevel(factor(final_race), ref = "White"),
    institution = factor(institution),
    encounter_year = factor(encounter_year),
    sex = factor(sex),
    primary_proc_category = factor(primary_proc_category)
  )

model_clinda_df <- table_df %>%
  filter(final_race %in% race_order_known,
         any_oral_antibiotic_main == 1L) %>%
  filter(!is.na(age), !is.na(sex), !is.na(primary_proc_category)) %>%
  mutate(
    any_oral_clindamycin_main = as.integer(any_oral_clindamycin_main == 1L),
    final_race = relevel(factor(final_race), ref = "White"),
    institution = factor(institution),
    encounter_year = factor(encounter_year),
    sex = factor(sex),
    primary_proc_category = factor(primary_proc_category)
  )

model_amox_dose_df <- table_df %>%
  filter(final_race %in% race_order_known,
         prescribed_amoxicillin_for_dose,
         !is.na(total_oral_amoxicillin_dose_mg)) %>%
  filter(!is.na(age), !is.na(sex), !is.na(primary_proc_category)) %>%
  mutate(
    amoxicillin_dose_gt_standard = as.integer(amoxicillin_dose_gt_standard == 1L),
    final_race = relevel(factor(final_race), ref = "White"),
    institution = factor(institution),
    encounter_year = factor(encounter_year),
    sex = factor(sex),
    primary_proc_category = factor(primary_proc_category)
  )

model_clinda_dose_df <- table_df %>%
  filter(final_race %in% race_order_known,
         prescribed_clindamycin_for_dose,
         !is.na(total_oral_clindamycin_dose_mg)) %>%
  filter(!is.na(age), !is.na(sex), !is.na(primary_proc_category)) %>%
  mutate(
    clindamycin_dose_gt_standard = as.integer(clindamycin_dose_gt_standard == 1L),
    final_race = relevel(factor(final_race), ref = "White"),
    institution = factor(institution),
    encounter_year = factor(encounter_year),
    sex = factor(sex),
    primary_proc_category = factor(primary_proc_category)
  )

# ============================================================
# 6) FIT MODELS
# ============================================================

fit_any_abx <- glm(
  any_oral_antibiotic_main ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = model_any_abx_df,
  family = binomial()
)

fit_clinda <- glm(
  any_oral_clindamycin_main ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = model_clinda_df,
  family = binomial()
)

fit_amox_above_standard <- glm(
  amoxicillin_dose_gt_standard ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = model_amox_dose_df,
  family = binomial()
)

fit_clinda_above_standard <- glm(
  clindamycin_dose_gt_standard ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = model_clinda_dose_df,
  family = binomial()
)

# ============================================================
# 7) BUILD TABLE BODY
# ============================================================

tbl2_source <- bind_rows(
  extract_race_results(fit_any_abx, "Any oral antibiotic", nrow(model_any_abx_df)),
  extract_race_results(fit_clinda, "Oral clindamycin among antibiotic encounters", nrow(model_clinda_df)),
  extract_race_results(fit_amox_above_standard, "Higher-than-standard amoxicillin total dose", nrow(model_amox_dose_df)),
  extract_race_results(fit_clinda_above_standard, "Higher-than-standard clindamycin total dose", nrow(model_clinda_dose_df))
) %>%
  mutate(
    outcome = factor(outcome, levels = outcome_order),
    race = factor(race, levels = race_order_table)
  ) %>%
  arrange(outcome, race)

write_csv(tbl2_source, file.path(out_dir, "Table2_source_data.csv"))

tbl2_body <- bind_rows(
  lapply(outcome_order, function(outcome_name) {
    block_dat <- tbl2_source %>%
      filter(as.character(outcome) == outcome_name) %>%
      arrange(race)
    
    bind_rows(
      tibble(
        Outcome = outcome_name,
        `Model N` = comma(unique(block_dat$outcome_n)),
        `Race/ethnicity` = "",
        `Adjusted OR (95% CI)` = "",
        `P value` = "",
        row_type = "section"
      ),
      block_dat %>%
        transmute(
          Outcome = "",
          `Model N` = "",
          `Race/ethnicity` = as.character(race),
          `Adjusted OR (95% CI)`,
          `P value`,
          row_type = "data"
        )
    )
  })
)

write_csv(tbl2_body, file.path(out_dir, "Table2_body.csv"))

# ============================================================
# 8) BUILD GT TABLE
# ============================================================

tbl2_gt <- tbl2_body %>%
  gt() %>%
  tab_header(
    title = md("**Table 2. Adjusted associations of race/ethnicity with encounter-level antibiotic prescribing outcomes**")
  ) %>%
  cols_label(
    Outcome = "Outcome",
    `Model N` = "Model N",
    `Race/ethnicity` = "Race/ethnicity",
    `Adjusted OR (95% CI)` = "Adjusted OR (95% CI)",
    `P value` = "P value"
  ) %>%
  cols_align(
    align = "left",
    columns = c(Outcome, `Race/ethnicity`)
  ) %>%
  cols_align(
    align = "center",
    columns = c(`Model N`, `Adjusted OR (95% CI)`, `P value`)
  ) %>%
  cols_width(
    Outcome ~ px(330),
    `Model N` ~ px(120),
    `Race/ethnicity` ~ px(170),
    `Adjusted OR (95% CI)` ~ px(270),
    `P value` ~ px(120)
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold")),
    locations = cells_body(
      rows = row_type == "section",
      columns = everything()
    )
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#F5F5F5")),
    locations = cells_body(
      rows = row_type == "section",
      columns = everything()
    )
  ) %>%
  tab_style(
    style = cell_text(indent = px(16)),
    locations = cells_body(
      rows = row_type == "data",
      columns = `Race/ethnicity`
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
      paste(
        "White patient encounters were the reference group.",
        "Models were adjusted for age, sex, institution, calendar year, and primary procedure category.",
        "The oral clindamycin model was restricted to oral antibiotic-receiving encounters.",
        paste0("Higher-than-standard amoxicillin total dose was defined as total oral amoxicillin dose > ", format(AMOX_GT_STANDARD_CUTOFF, big.mark = ","), " mg."),
        paste0("Higher-than-standard clindamycin total dose was defined as total oral clindamycin dose > ", format(CLINDA_GT_STANDARD_CUTOFF, big.mark = ","), " mg."),
        "Dose-based models were restricted to dentist-prescribed encounters with nonmissing antibiotic-specific total dose.",
        "Self-reported antibiotic entries were excluded from dose-based analyses.",
        "Analyses were restricted to encounters with known race/ethnicity."
      )
    )
  ) %>%
  cols_hide(columns = row_type)
# ============================================================
# 9) SAVE TABLE
# ============================================================

gtsave(tbl2_gt, filename = file.path(out_dir, "Table2_adjusted_associations_final.html"))
# gtsave(tbl2_gt, filename = file.path(out_dir, "Table2_adjusted_associations_final.rtf"))





# ============================================================
# TABLE S3 — FULL MULTIVARIABLE MODEL RESULTS
# ============================================================

label_term <- function(term) {
  case_when(
    term == "final_raceBlack" ~ "Race/ethnicity: Black vs White",
    term == "final_raceHispanic" ~ "Race/ethnicity: Hispanic vs White",
    term == "final_raceAsian" ~ "Race/ethnicity: Asian vs White",
    term == "final_raceOther" ~ "Race/ethnicity: Other vs White",
    term == "age" ~ "Age, per year",
    str_detect(term, "^sex") ~ paste0("Sex: ", str_remove(term, "^sex")),
    str_detect(term, "^institution") ~ paste0("Institution: ", str_remove(term, "^institution"), " vs SITE 1"),
    str_detect(term, "^encounter_year") ~ paste0("Calendar year: ", str_remove(term, "^encounter_year"), " vs 2021"),
    str_detect(term, "^primary_proc_category") ~ paste0("Primary procedure category: ", str_remove(term, "^primary_proc_category")),
    TRUE ~ term
  )
}

extract_full_model <- function(fit, outcome_label, outcome_n) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      outcome = outcome_label,
      outcome_n = outcome_n,
      variable = label_term(term),
      `Adjusted OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      `P value` = format_p(p.value)
    ) %>%
    select(outcome, outcome_n, variable, `Adjusted OR (95% CI)`, `P value`)
}

tbls2_source <- bind_rows(
  extract_full_model(fit_any_abx, "Any oral antibiotic", nrow(model_any_abx_df)),
  extract_full_model(fit_clinda, "Oral clindamycin among antibiotic encounters", nrow(model_clinda_df)),
  extract_full_model(fit_amox_above_standard, "Higher-than-standard amoxicillin total dose", nrow(model_amox_dose_df)),
  extract_full_model(fit_clinda_above_standard, "Higher-than-standard clindamycin total dose", nrow(model_clinda_dose_df))
) %>%
  mutate(outcome = factor(outcome, levels = outcome_order)) %>%
  arrange(outcome, variable)

write_csv(tbls2_source, file.path(out_dir, "TableS3_full_multivariable_model_results_source.csv"))

tbls2_body <- bind_rows(
  lapply(outcome_order, function(outcome_name) {
    block_dat <- tbls2_source %>%
      filter(as.character(outcome) == outcome_name)
    
    bind_rows(
      tibble(
        Outcome = outcome_name,
        `Model N` = comma(unique(block_dat$outcome_n)),
        Variable = "",
        `Adjusted OR (95% CI)` = "",
        `P value` = "",
        row_type = "section"
      ),
      block_dat %>%
        transmute(
          Outcome = "",
          `Model N` = "",
          Variable = variable,
          `Adjusted OR (95% CI)`,
          `P value`,
          row_type = "data"
        )
    )
  })
)

write_csv(tbls2_body, file.path(out_dir, "TableS3_full_multivariable_model_results_body.csv"))

tbls2_gt <- tbls2_body %>%
  gt() %>%
  tab_header(
    title = md("**Table S3. Full multivariable model results for encounter-level antibiotic prescribing outcomes**")
  ) %>%
  cols_label(
    Outcome = "Outcome",
    `Model N` = "Model N",
    Variable = "Variable",
    `Adjusted OR (95% CI)` = "Adjusted OR (95% CI)",
    `P value` = "P value"
  ) %>%
  cols_align(
    align = "left",
    columns = c(Outcome, Variable)
  ) %>%
  cols_align(
    align = "center",
    columns = c(`Model N`, `Adjusted OR (95% CI)`, `P value`)
  ) %>%
  tab_style(
    style = list(cell_text(weight = "bold")),
    locations = cells_body(rows = row_type == "section", columns = everything())
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#F5F5F5")),
    locations = cells_body(rows = row_type == "section", columns = everything())
  ) %>%
  tab_style(
    style = cell_text(indent = px(16)),
    locations = cells_body(rows = row_type == "data", columns = Variable)
  ) %>%
  cols_width(
    Outcome ~ px(330),
    `Model N` ~ px(110),
    Variable ~ px(420),
    `Adjusted OR (95% CI)` ~ px(230),
    `P value` ~ px(100)
  ) %>%
  tab_options(
    table.width = pct(100),
    table.font.size = px(15),
    data_row.padding = px(4),
    source_notes.font.size = px(11)
  ) %>%
  tab_source_note(
    source_note = md(
      paste(
        "White patient encounters were the reference group for race/ethnicity.",
        "Reference groups were SITE 1 for institution and 2021 for calendar year.",
        "Models were adjusted for age, sex, institution, calendar year, and primary procedure category.",
        "The oral clindamycin model was restricted to oral antibiotic-receiving encounters.",
        paste0("Higher-than-standard amoxicillin total dose was defined as total oral amoxicillin dose > ", format(AMOX_GT_STANDARD_CUTOFF, big.mark = ","), " mg."),
        paste0("Higher-than-standard clindamycin total dose was defined as total oral clindamycin dose > ", format(CLINDA_GT_STANDARD_CUTOFF, big.mark = ","), " mg."),
        "Self-reported antibiotic entries were excluded from dose-based analyses.",
        "Analyses were restricted to encounters with known race/ethnicity."
      )
    )
  ) %>%
  cols_hide(columns = row_type)

gtsave(
  tbls2_gt,
  filename = file.path(out_dir, "TableS3_full_multivariable_model_results.html")
)

gtsave(tbls2_gt, file.path(out_dir, "TableS3_full_multivariable_model_results.rtf"))
gtsave(tbls2_gt, file.path(out_dir, "TableS3_full_multivariable_model_results.docx"))
