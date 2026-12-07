# ============================================================
# FINAL PUBLICATION-FOCUSED SUPPLEMENTAL FIGURE
# Figure S2
# Primary procedure mix among higher-than-standard antibiotic
# encounters by site and race/ethnicity
# White vs Black only
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(forcats)
  library(patchwork)
  library(scales)
  library(readr)
})

# ------------------------------------------------------------
# PATHS
# ------------------------------------------------------------
monthly_path <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip_year.rds")

base_out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results")
out_dir_main <- file.path(base_out_dir, "figures")
out_dir_fig <- file.path(
  out_dir_main,
  "figure_s2_high_dose_procedure_mix_final"
)
dir.create(out_dir_fig, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# SETTINGS
# ------------------------------------------------------------
study_year_min <- 2021
study_year_max <- 2023

clinda_threshold_mg <- 8400
amox_threshold_mg   <- 10500

# ------------------------------------------------------------
# HELPERS
# ------------------------------------------------------------
extract_year <- function(x) {
  suppressWarnings(as.integer(substr(as.character(x), 1, 4)))
}

to_year_month <- function(x) {
  if (inherits(x, "Date")) {
    return(format(x, "%Y-%m"))
  }
  
  x_chr <- as.character(x)
  
  out1 <- substr(x_chr, 1, 7)
  ok1 <- grepl("^\\d{4}-\\d{2}$", out1)
  
  suppressWarnings(num_x <- as.numeric(x_chr))
  out2 <- ifelse(
    !is.na(num_x),
    format(as.Date(num_x, origin = "1899-12-30"), "%Y-%m"),
    NA_character_
  )
  
  ifelse(ok1, out1, out2)
}

collapse_race <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x_low <- str_to_lower(x)
  
  case_when(
    is.na(x) ~ "Unknown",
    x == "" ~ "Unknown",
    x_low %in% c("missing", "unknown", "declined", "refused", "na", "n/a", "not reported") ~ "Unknown",
    str_detect(x_low, "^white$") ~ "White",
    str_detect(x_low, "black|african american") ~ "Black",
    str_detect(x_low, "hispanic|latino") ~ "Hispanic",
    str_detect(x_low, "^asian$") ~ "Asian",
    str_detect(x_low, "american indian|alaska native|native hawaiian|pacific islander|multiracial|other") ~ "Other",
    TRUE ~ "Other"
  )
}

yes01 <- function(x) {
  case_when(
    is.na(x) ~ 0L,
    x %in% c(TRUE, 1, "1", "TRUE", "true", "Yes", "YES", "yes") ~ 1L,
    TRUE ~ 0L
  )
}

collapse_proc_cat <- function(x) {
  x <- as.character(x)
  
  case_when(
    is.na(x) ~ "Other",
    x %in% c("Oral and Maxillofacial Surgery") ~ "Oral and Maxillofacial Surgery",
    x %in% c("Diagnostic") ~ "Diagnostic",
    x %in% c("Periodontal") ~ "Periodontal",
    x %in% c("Endodontic") ~ "Endodontic",
    x %in% c("Restorative") ~ "Restorative",
    x %in% c("Implant/Prosthodontic", "Prosthodontic") ~ "Implant/Prosthodontic",
    TRUE ~ "Other"
  )
}

# ------------------------------------------------------------
# LOAD MONTHLY ANALYTIC DATA
# ------------------------------------------------------------
enc <- readRDS(monthly_path)

# ------------------------------------------------------------
# PREP MONTHLY DATA
# ------------------------------------------------------------
enc_main <- enc %>%
  mutate(
    patient_num = as.character(patient_num),
    encounter_month_ym = to_year_month(encounter_month),
    
    encounter_year = if ("encounter_year" %in% names(.)) {
      suppressWarnings(as.integer(.data$encounter_year))
    } else {
      extract_year(encounter_month_ym)
    },
    
    final_race = collapse_race(final_race),
    final_race = factor(
      final_race,
      levels = c("White", "Black", "Hispanic", "Asian", "Other", "Unknown")
    ),
    
    institution = if ("institution" %in% names(.)) as.character(.data$institution) else NA_character_,
    primary_proc_category = if ("primary_proc_category" %in% names(.)) as.character(.data$primary_proc_category) else NA_character_,
    
    any_self_reported_abx = if ("any_self_reported_abx" %in% names(.)) {
      yes01(.data$any_self_reported_abx)
    } else 0L,
    
    n_oral_clindamycin_rx = if ("n_oral_clindamycin_rx" %in% names(.)) {
      suppressWarnings(as.integer(.data$n_oral_clindamycin_rx))
    } else 0L,
    
    n_oral_amoxicillin_rx = if ("n_oral_amoxicillin_rx" %in% names(.)) {
      suppressWarnings(as.integer(.data$n_oral_amoxicillin_rx))
    } else 0L,
    
    total_oral_clindamycin_dose_mg = if ("total_oral_clindamycin_dose_mg" %in% names(.)) {
      suppressWarnings(as.numeric(.data$total_oral_clindamycin_dose_mg))
    } else NA_real_,
    
    total_oral_amoxicillin_dose_mg = if ("total_oral_amoxicillin_dose_mg" %in% names(.)) {
      suppressWarnings(as.numeric(.data$total_oral_amoxicillin_dose_mg))
    } else NA_real_,
    
    any_oral_clindamycin = as.integer(coalesce(n_oral_clindamycin_rx, 0L) > 0L),
    any_oral_amoxicillin = as.integer(coalesce(n_oral_amoxicillin_rx, 0L) > 0L),
    
    prescribed_clinda_for_dose = as.integer(any_oral_clindamycin == 1 & any_self_reported_abx == 0),
    prescribed_amox_for_dose   = as.integer(any_oral_amoxicillin == 1 & any_self_reported_abx == 0),
    
    clinda_dose_nonmissing = as.integer(
      prescribed_clinda_for_dose == 1 & !is.na(total_oral_clindamycin_dose_mg)
    ),
    amox_dose_nonmissing = as.integer(
      prescribed_amox_for_dose == 1 & !is.na(total_oral_amoxicillin_dose_mg)
    ),
    
    clinda_gt_standard = case_when(
      clinda_dose_nonmissing == 1 & total_oral_clindamycin_dose_mg > clinda_threshold_mg ~ 1L,
      clinda_dose_nonmissing == 1 ~ 0L,
      TRUE ~ NA_integer_
    ),
    
    amox_gt_standard = case_when(
      amox_dose_nonmissing == 1 & total_oral_amoxicillin_dose_mg > amox_threshold_mg ~ 1L,
      amox_dose_nonmissing == 1 ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(encounter_year)) %>%
  filter(encounter_year >= study_year_min, encounter_year <= study_year_max)

# ------------------------------------------------------------
# MUTED PALETTE
# ------------------------------------------------------------
proc_palette <- c(
  "Oral and Maxillofacial Surgery" = "#4E79A7",
  "Diagnostic" = "#9C755F",
  "Periodontal" = "#59A14F",
  "Endodontic" = "#76B7B2",
  "Restorative" = "#B07AA1",
  "Implant/Prosthodontic" = "#BAB0AC",
  "Other" = "#D37295"
)

# ------------------------------------------------------------
# BASIC SETTINGS
# ------------------------------------------------------------
site_order <- sort(unique(enc_main$institution[!is.na(enc_main$institution) & enc_main$institution != ""]))
race_order <- c("White", "Black")
proc_order <- c(
  "Oral and Maxillofacial Surgery",
  "Diagnostic",
  "Periodontal",
  "Endodontic",
  "Restorative",
  "Implant/Prosthodontic",
  "Other"
)

# ------------------------------------------------------------
# BUILD DATASET: ONLY HIGHER-THAN-STANDARD ENCOUNTERS
# ------------------------------------------------------------
fig_df <- bind_rows(
  
  enc_main %>%
    filter(
      !is.na(institution), institution != "",
      !is.na(primary_proc_category), primary_proc_category != "",
      final_race %in% race_order,
      clinda_gt_standard == 1
    ) %>%
    transmute(
      institution = factor(institution, levels = site_order),
      final_race = factor(as.character(final_race), levels = race_order),
      primary_proc_category = collapse_proc_cat(primary_proc_category),
      antibiotic = "Clindamycin"
    ),
  
  enc_main %>%
    filter(
      !is.na(institution), institution != "",
      !is.na(primary_proc_category), primary_proc_category != "",
      final_race %in% race_order,
      amox_gt_standard == 1
    ) %>%
    transmute(
      institution = factor(institution, levels = site_order),
      final_race = factor(as.character(final_race), levels = race_order),
      primary_proc_category = collapse_proc_cat(primary_proc_category),
      antibiotic = "Amoxicillin"
    )
)

# ------------------------------------------------------------
# SUMMARIZE PROCEDURE MIX WITHIN SITE × RACE × ANTIBIOTIC
# ------------------------------------------------------------
fig_summary <- fig_df %>%
  group_by(antibiotic, institution, final_race, primary_proc_category) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(antibiotic, institution, final_race) %>%
  mutate(
    total_in_stratum = sum(n),
    pct_within_stratum = 100 * n / total_in_stratum
  ) %>%
  ungroup() %>%
  mutate(
    antibiotic = factor(antibiotic, levels = c("Clindamycin", "Amoxicillin")),
    primary_proc_category = factor(primary_proc_category, levels = proc_order)
  )

# ------------------------------------------------------------
# COMPLETE BAR LABELS SO n=0 APPEARS
# ------------------------------------------------------------
all_site_race <- expand_grid(
  institution = factor(site_order, levels = site_order),
  final_race = factor(race_order, levels = race_order)
)

bar_ns <- fig_summary %>%
  distinct(antibiotic, institution, final_race, total_in_stratum)

bar_ns_clinda <- all_site_race %>%
  left_join(
    bar_ns %>% filter(antibiotic == "Clindamycin"),
    by = c("institution", "final_race")
  ) %>%
  mutate(
    antibiotic = factor("Clindamycin", levels = c("Clindamycin", "Amoxicillin")),
    total_in_stratum = replace_na(total_in_stratum, 0L)
  )

bar_ns_amox <- all_site_race %>%
  left_join(
    bar_ns %>% filter(antibiotic == "Amoxicillin"),
    by = c("institution", "final_race")
  ) %>%
  mutate(
    antibiotic = factor("Amoxicillin", levels = c("Clindamycin", "Amoxicillin")),
    total_in_stratum = replace_na(total_in_stratum, 0L)
  )

# ------------------------------------------------------------
# ADD ZERO-HEIGHT PLACEHOLDERS SO EMPTY STRATA STILL DISPLAY
# ------------------------------------------------------------
zero_fill_df <- expand_grid(
  antibiotic = factor(c("Clindamycin", "Amoxicillin"), levels = c("Clindamycin", "Amoxicillin")),
  institution = factor(site_order, levels = site_order),
  final_race = factor(race_order, levels = race_order),
  primary_proc_category = factor(proc_order[1], levels = proc_order)
) %>%
  mutate(
    n = 0L,
    total_in_stratum = 0L,
    pct_within_stratum = 0
  )

fig_plot_df <- bind_rows(fig_summary, zero_fill_df) %>%
  distinct(antibiotic, institution, final_race, primary_proc_category, .keep_all = TRUE)

# ------------------------------------------------------------
# SAVE SOURCE DATA
# ------------------------------------------------------------
write_csv(
  fig_summary,
  file.path(out_dir_fig, "figure_s2_source_data.csv")
)

write_csv(
  bind_rows(bar_ns_clinda, bar_ns_amox),
  file.path(out_dir_fig, "figure_s2_denominators.csv")
)

# ------------------------------------------------------------
# COMMON THEME
# ------------------------------------------------------------
fig_theme <- theme_bw(base_size = 18) +
  theme(
    plot.title.position = "plot",
    strip.background = element_rect(fill = "grey92"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ------------------------------------------------------------
# PANEL A: CLINDAMYCIN
# Match Table 2 subsection heading
# ------------------------------------------------------------
p_clinda <- fig_plot_df %>%
  filter(antibiotic == "Clindamycin") %>%
  ggplot(aes(x = institution, y = pct_within_stratum, fill = primary_proc_category)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  facet_wrap(~ final_race, nrow = 1) +
  geom_text(
    data = bar_ns_clinda,
    aes(x = institution, y = 103, label = paste0("n=", total_in_stratum)),
    inherit.aes = FALSE,
    size = 3.2
  ) +
  scale_fill_manual(values = proc_palette, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 108),
    breaks = c(0, 25, 50, 75, 100),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "A. Higher-than-standard clindamycin total dose",
    subtitle = "Among encounters with total clindamycin dose >8,400 mg",
    x = NULL,
    y = "% of higher-than-standard clindamycin encounters",
    fill = "Primary procedure"
  ) +
  fig_theme

# ------------------------------------------------------------
# PANEL B: AMOXICILLIN
# Match Table 2 subsection heading
# ------------------------------------------------------------
p_amox <- fig_plot_df %>%
  filter(antibiotic == "Amoxicillin") %>%
  ggplot(aes(x = institution, y = pct_within_stratum, fill = primary_proc_category)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  facet_wrap(~ final_race, nrow = 1) +
  geom_text(
    data = bar_ns_amox,
    aes(x = institution, y = 103, label = paste0("n=", total_in_stratum)),
    inherit.aes = FALSE,
    size = 3.2
  ) +
  scale_fill_manual(values = proc_palette, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 108),
    breaks = c(0, 25, 50, 75, 100),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "B. Higher-than-standard amoxicillin total dose",
    subtitle = "Among encounters with total amoxicillin dose >10,500 mg",
    x = NULL,
    y = "% of higher-than-standard amoxicillin encounters",
    fill = "Primary procedure"
  ) +
  fig_theme +
  theme(legend.position = "none")

# ------------------------------------------------------------
# COMBINE
# ------------------------------------------------------------
final_plot <- p_clinda / p_amox +
  plot_layout(heights = c(1.35, 1))
  # plot_annotation(
  #   title = "Figure S2. Primary procedure mix among higher-than-standard antibiotic encounters by site and race/ethnicity",
  #   subtitle = "BigMouth patient-month encounter analyses, 2021-2023"
  # )

# ------------------------------------------------------------
# SAVE
# ------------------------------------------------------------
ggsave(
  filename = file.path(out_dir_fig, "Figure_S2_high_dose_procedure_mix_final.png"),
  plot = final_plot,
  width = 14,
  height = 16,
  dpi = 400,
  bg = "white"
)

ggsave(
  filename = file.path(out_dir_fig, "Figure_S2_high_dose_procedure_mix_final.pdf"),
  plot = final_plot,
  width = 14,
  height = 16,
  bg = "white"
)

saveRDS(
  final_plot,
  file.path(out_dir_fig, "Figure_S2_high_dose_procedure_mix_final.rds")
)

message("Saved Figure S2 to: ", out_dir_fig)
