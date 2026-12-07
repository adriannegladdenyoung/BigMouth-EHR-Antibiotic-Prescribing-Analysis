library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(broom)
library(readr)
library(forcats)
library(scales)
library(gt)
library(grid)

# ------------------------------------------------------------
# LOAD ANALYTIC DATA
# ------------------------------------------------------------
encounter_master_month <- readRDS(
  file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip_year.rds")
)

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# SETTINGS
# ------------------------------------------------------------
START_YEAR <- 2021
END_YEAR   <- 2023

site_labels <- c("SITE 1", "SITE 2", "SITE 3", "SITE 4", "SITE 5")
race_order_all   <- c("White", "Black", "Hispanic", "Asian", "Other", "Unknown")
race_order_known <- c("White", "Black", "Hispanic", "Asian", "Other")
race_order_plot  <- c("Black", "Hispanic", "Asian", "Other")

outcome_order <- c(
  "Any oral antibiotic",
  "Oral clindamycin among antibiotic encounters",
  "Higher-than-standard amoxicillin total dose",
  "Higher-than-standard clindamycin total dose"
)

AMOX_GT_STANDARD_CUTOFF   <- 10500
CLINDA_GT_STANDARD_CUTOFF <- 8400

# ------------------------------------------------------------
# HELPERS
# ------------------------------------------------------------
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
    p < 0.001 ~ "<.001",
    TRUE      ~ sub("^0", "", sprintf("%.3f", p))
  )
}

extract_race_or_plot <- function(fit, outcome_label, panel_n) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^final_race")) %>%
    mutate(
      Race = case_when(
        term == "final_raceBlack" ~ "Black",
        term == "final_raceHispanic" ~ "Hispanic",
        term == "final_raceAsian" ~ "Asian",
        term == "final_raceOther" ~ "Other",
        TRUE ~ term
      ),
      Outcome = paste0(outcome_label, "\nModel N = ", scales::comma(panel_n))
    ) %>%
    select(Outcome, Race, estimate, conf.low, conf.high, p.value)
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
      or_95ci = sprintf("%.2f (%.2f\u2013%.2f)", estimate, conf.low, conf.high),
      p_value_fmt = format_p(p.value)
    ) %>%
    select(
      outcome,
      outcome_n,
      race,
      estimate,
      conf.low,
      conf.high,
      p.value,
      or_95ci,
      p_value_fmt
    )
}

# ------------------------------------------------------------
# PREP ANALYTIC DATASET
# ------------------------------------------------------------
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

# ------------------------------------------------------------
# MODEL DATASETS
# ------------------------------------------------------------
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
  filter(
    final_race %in% race_order_known,
    any_oral_antibiotic_main == 1L
  ) %>%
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
  filter(
    final_race %in% race_order_known,
    prescribed_amoxicillin_for_dose,
    !is.na(total_oral_amoxicillin_dose_mg)
  ) %>%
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
  filter(
    final_race %in% race_order_known,
    prescribed_clindamycin_for_dose,
    !is.na(total_oral_clindamycin_dose_mg)
  ) %>%
  filter(!is.na(age), !is.na(sex), !is.na(primary_proc_category)) %>%
  mutate(
    clindamycin_dose_gt_standard = as.integer(clindamycin_dose_gt_standard == 1L),
    final_race = relevel(factor(final_race), ref = "White"),
    institution = factor(institution),
    encounter_year = factor(encounter_year),
    sex = factor(sex),
    primary_proc_category = factor(primary_proc_category)
  )

# ------------------------------------------------------------
# FIT MODELS
# ------------------------------------------------------------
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

# ------------------------------------------------------------
# BUILD FIGURE DATA
# ------------------------------------------------------------
plot_df <- bind_rows(
  extract_race_or_plot(
    fit_any_abx,
    "Any oral antibiotic",
    nrow(model_any_abx_df)
  ),
  extract_race_or_plot(
    fit_clinda,
    "Oral clindamycin among antibiotic encounters",
    nrow(model_clinda_df)
  ),
  extract_race_or_plot(
    fit_amox_above_standard,
    "Higher-than-standard amoxicillin total dose",
    nrow(model_amox_dose_df)
  ),
  extract_race_or_plot(
    fit_clinda_above_standard,
    "Higher-than-standard clindamycin total dose",
    nrow(model_clinda_dose_df)
  )
) %>%
  mutate(
    Race = factor(Race, levels = rev(race_order_plot)),
    Outcome = factor(
      Outcome,
      levels = c(
        paste0("Any oral antibiotic\nModel N = ", scales::comma(nrow(model_any_abx_df))),
        paste0("Oral clindamycin among antibiotic encounters\nModel N = ", scales::comma(nrow(model_clinda_df))),
        paste0("Higher-than-standard amoxicillin total dose\nModel N = ", scales::comma(nrow(model_amox_dose_df))),
        paste0("Higher-than-standard clindamycin total dose\nModel N = ", scales::comma(nrow(model_clinda_dose_df)))
      )
    )
  )

write_csv(
  plot_df,
  file.path(out_dir, "Figure1_forestplot_source_data.csv")
)

# ------------------------------------------------------------
# MAIN FOREST PLOT
# ------------------------------------------------------------
p_forest <- ggplot(plot_df, aes(x = estimate, y = Race)) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.55,
    color = "gray45"
  ) +
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high),
    height = 0.18,
    linewidth = 0.75
  ) +
  geom_point(size = 3.1) +
  facet_wrap(~Outcome, ncol = 2, scales = "fixed") +
 scale_x_log10(
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
    labels = label_number(accuracy = 0.01)
  ) +
  coord_cartesian(xlim = c(0.2, 5), clip = "on") +
  labs(
    x = "Adjusted odds ratio (95% CI)",
    y = NULL,
    title = "Figure 1. Adjusted associations of race/ethnicity with encounter-level antibiotic prescribing outcomes",
    subtitle = "White patient encounters were the reference group."
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0),
    plot.subtitle = element_text(size = 11, hjust = 0),
    strip.text = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "gray92", color = "gray45"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "gray86", linewidth = 0.4),
    axis.text.y = element_text(face = "bold", size = 11),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 11),
    panel.spacing = unit(1.1, "lines"),
    plot.margin = margin(8, 12, 8, 14)
  )

ggsave(
  filename = file.path(out_dir, "Figure1_forestplot_adjusted_ORs.png"),
  plot = p_forest,
  width = 11,
  height = 7.5,
  dpi = 500,
  bg = "white"
)

ggsave(
  filename = file.path(out_dir, "Figure1_forestplot_adjusted_ORs.pdf"),
  plot = p_forest,
  width = 11,
  height = 7.5,
  bg = "white"
)

# ------------------------------------------------------------
# BUILD SOURCE RESULTS OBJECT
# ------------------------------------------------------------
fig1_source <- bind_rows(
  extract_race_results(
    fit_any_abx,
    "Any oral antibiotic",
    nrow(model_any_abx_df)
  ),
  extract_race_results(
    fit_clinda,
    "Oral clindamycin among antibiotic encounters",
    nrow(model_clinda_df)
  ),
  extract_race_results(
    fit_amox_above_standard,
    "Higher-than-standard amoxicillin total dose",
    nrow(model_amox_dose_df)
  ),
  extract_race_results(
    fit_clinda_above_standard,
    "Higher-than-standard clindamycin total dose",
    nrow(model_clinda_dose_df)
  )
) %>%
  mutate(
    outcome = factor(outcome, levels = outcome_order),
    race = factor(race, levels = race_order_plot)
  ) %>%
  arrange(outcome, race)

# optional raw/source-data exports
write_csv(fig1_source, file.path(out_dir, "Figure1_source_data_raw.csv"))

fig1_source %>%
  transmute(
    Outcome = as.character(outcome),
    `Model N` = comma(outcome_n),
    Race = as.character(race),
    OR = round(estimate, 3),
    `CI lower` = round(conf.low, 3),
    `CI upper` = round(conf.high, 3),
    `Adjusted OR (95% CI)` = or_95ci,
    `P value` = p_value_fmt
  ) %>%
  write_csv(file.path(out_dir, "Figure1_source_data_formatted.csv"))

# ------------------------------------------------------------
# BUILD TABLE 2 DATA
# ------------------------------------------------------------
tbl2_df <- fig1_source %>%
  mutate(
    outcome = factor(outcome, levels = outcome_order),
    race = factor(race, levels = race_order_plot),
    model_n_fmt = comma(outcome_n),
    `Adjusted OR (95% CI)` = or_95ci,
    `P value` = p_value_fmt
  ) %>%
  arrange(outcome, race) %>%
  group_by(outcome) %>%
  mutate(
    Outcome = if_else(row_number() == 1, as.character(outcome), ""),
    `Model N` = if_else(row_number() == 1, model_n_fmt, "")
  ) %>%
  ungroup() %>%
  transmute(
    Outcome,
    `Model N`,
    `Race/ethnicity` = as.character(race),
    `Adjusted OR (95% CI)`,
    `P value`
  )

write_csv(tbl2_df, file.path(out_dir, "Table2_adjusted_models_body.csv"))

# ------------------------------------------------------------
# GT TABLE
# ------------------------------------------------------------
tbl2_gt <- tbl2_df %>%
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
    Outcome ~ px(340),
    `Model N` ~ px(120),
    `Race/ethnicity` ~ px(190),
    `Adjusted OR (95% CI)` ~ px(250),
    `P value` ~ px(110)
  ) %>%
  tab_style(
    style = cell_borders(
      sides = "top",
      color = "gray70",
      weight = px(1.8)
    ),
    locations = cells_body(
      rows = Outcome != ""
    )
  ) %>%
  tab_style(
    style = cell_text(indent = px(16)),
    locations = cells_body(
      columns = `Race/ethnicity`,
      rows = TRUE
    )
  ) %>%
  tab_style(
    style = cell_borders(
      sides = "top",
      color = "gray75",
      weight = px(1.5)
    ),
    locations = cells_body(
      rows = Outcome != ""
    )
  ) %>%
  tab_source_note(
    source_note = md(
      "White patient encounters were the reference group. Models were adjusted for age, sex, institution, calendar year, and primary procedure category. The oral clindamycin model was restricted to oral antibiotic–receiving encounters. Higher-than-standard amoxicillin dose was defined as greater than 10,500 mg, and higher-than-standard clindamycin dose as greater than 8,400 mg. Self-reported antibiotic entries were excluded from dose-based analyses. Analyses were restricted to encounters with known race/ethnicity."
    )
  ) %>%
  tab_options(
    table.font.size = px(14),
    heading.title.font.size = px(18),
    data_row.padding = px(7),
    source_notes.font.size = px(11)
  )

tbl2_gt

# ------------------------------------------------------------
# SAVE TABLE
# ------------------------------------------------------------
gtsave(
  tbl2_gt,
  filename = file.path(out_dir, "Table2_adjusted_models.html")
)

# Try one of these depending on your cluster setup
gtsave(tbl2_gt, filename = file.path(out_dir, "Table2_adjusted_models.rtf"))
gtsave(tbl2_gt, filename = file.path(out_dir, "Table2_adjusted_models.docx"))

# ------------------------------------------------------------
# RACE × INSTITUTION INTERACTION TEST
# ------------------------------------------------------------
fit_clinda_above_standard <- glm(
  clindamycin_dose_gt_standard ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = model_clinda_dose_df,
  family = binomial()
)

fit_clinda_above_standard_interaction <- glm(
  clindamycin_dose_gt_standard ~ final_race * institution + age + sex +
    encounter_year + primary_proc_category,
  data = model_clinda_dose_df,
  family = binomial()
)

anova(
  fit_clinda_above_standard,
  fit_clinda_above_standard_interaction,
  test = "LRT"
)

# Analysis of Deviance Table
# Model 1: clindamycin_dose_gt_standard ~ final_race + age + sex + institution +
#   encounter_year + primary_proc_category
# Model 2: clindamycin_dose_gt_standard ~ final_race * institution + age +
#   sex + encounter_year + primary_proc_category
# Resid. Df Resid. Dev Df Deviance Pr(>Chi)
# 1       938     557.87
# 2       922     541.67 16   16.195   0.4394

# p = 0.44





# what this script does
# - prepares Figure 1/Table 2 analytic datasets
# - fits the primary adjusted logistic regression models
# - exports Figure 1 forest plot
# - exports Figure 1 source data
# - exports Table 2 body/source data
# - saves Table 2 HTML
# - runs the race × institution interaction test for clindamycin high-dose outcome