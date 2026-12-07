library(dplyr)
library(tidyr)
library(stringr)
library(readr)
library(ggplot2)
library(scales)
library(patchwork)
library(forcats)
library(grid)

# ------------------------------------------------------------
# PATHS
# ------------------------------------------------------------
infile <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip_year.rds")

fig_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
qc_dir  <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "qc")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# SETTINGS
# ------------------------------------------------------------
START_YEAR <- 2021
END_YEAR   <- 2023

site_order <- c("SITE 1", "SITE 2", "SITE 3", "SITE 4", "SITE 5")
race_order <- c("Unknown", "White", "Black", "Hispanic", "Asian", "Other")
known_race_order <- c("White", "Black", "Hispanic", "Asian", "Other")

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

collapse_race_plot <- function(x) {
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

theme_s1 <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.spacing.x = unit(1.4, "lines"),
      panel.spacing.y = unit(1.2, "lines"),
      panel.border = element_rect(color = "gray75", fill = NA, linewidth = 0.5),
      strip.background = element_rect(fill = "gray95", color = "gray75", linewidth = 0.5),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 8),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 10),
      plot.title = element_text(face = "bold", size = 12,),
      plot.subtitle = element_text(size = 10),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9)
    )
}

# ------------------------------------------------------------
# LOAD DATA
# ------------------------------------------------------------
encounter_master_month <- readRDS(infile)

# ------------------------------------------------------------
# ANALYTIC DATA FOR FIGURE
# ------------------------------------------------------------
fig_df <- encounter_master_month %>%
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
    final_race = collapse_race_plot(final_race),
    final_race = factor(final_race, levels = race_order),
    
    any_oral_antibiotic  = clean_binary01(any_oral_antibiotic),
    any_oral_clindamycin = clean_binary01(any_oral_clindamycin),
    any_self_reported_abx = clean_binary01(any_self_reported_abx),
    
    n_oral_clindamycin_rx = suppressWarnings(as.integer(n_oral_clindamycin_rx)),
    total_oral_clindamycin_dose_mg = suppressWarnings(as.numeric(total_oral_clindamycin_dose_mg))
  ) %>%
  filter(!is.na(encounter_year)) %>%
  filter(encounter_year >= START_YEAR, encounter_year <= END_YEAR) %>%
  filter(institution %in% site_order) %>%
  mutate(
    institution = factor(institution, levels = site_order),
    any_oral_antibiotic_main  = if_else(any_self_reported_abx == 1L, 0L, any_oral_antibiotic),
    any_oral_clindamycin_main = if_else(any_self_reported_abx == 1L, 0L, any_oral_clindamycin),
    
    prescribed_clindamycin_for_dose =
      coalesce(n_oral_clindamycin_rx, 0L) > 0L & any_self_reported_abx == 0L,
    
    clindamycin_high_dose = case_when(
      prescribed_clindamycin_for_dose &
        !is.na(total_oral_clindamycin_dose_mg) &
        total_oral_clindamycin_dose_mg > CLINDA_GT_STANDARD_CUTOFF ~ 1L,
      prescribed_clindamycin_for_dose &
        !is.na(total_oral_clindamycin_dose_mg) ~ 0L,
      TRUE ~ NA_integer_
    ),
    
    proc_group5 = case_when(
      primary_proc_category == "Diagnostic" ~ "Diagnostic",
      primary_proc_category == "Preventive" ~ "Preventive",
      primary_proc_category == "Restorative" ~ "Restorative",
      primary_proc_category == "Oral and Maxillofacial Surgery" ~ "Surgery",
      TRUE ~ "Other"
    ),
    proc_group5 = factor(
      proc_group5,
      levels = c("Diagnostic", "Preventive", "Restorative", "Surgery", "Other")
    )
  )

# ------------------------------------------------------------
# PANEL A
# Procedure mix relative to Unknown
# ------------------------------------------------------------
proc_df <- fig_df %>%
  count(institution, final_race, proc_group5, name = "n") %>%
  group_by(institution, final_race) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

proc_unknown <- proc_df %>%
  filter(final_race == "Unknown") %>%
  select(institution, proc_group5, pct_unknown = pct)

panelA_df <- proc_df %>%
  filter(final_race %in% known_race_order) %>%
  left_join(proc_unknown, by = c("institution", "proc_group5")) %>%
  mutate(diff_vs_unknown = pct - pct_unknown)

write_csv(panelA_df, file.path(qc_dir, "Figure_S1_panelA_diff_vs_unknown.csv"))

pA <- ggplot(panelA_df, aes(x = final_race, y = proc_group5, fill = diff_vs_unknown)) +
  geom_tile(color = "white", linewidth = 0.4) +
  facet_wrap(~ institution, nrow = 1, scales = "fixed") +
  scale_fill_gradient2(
    low = "#3b82f6",
    mid = "white",
    high = "#ef4444",
    midpoint = 0,
    labels = function(x) sprintf("%.0f", x)
  ) +
  labs(
    title = "A. Procedure category, relative to the Unknown group",
    x = NULL,
    y = NULL,
    fill = "Percentage-point\ndifference"
  ) +
  theme_s1()

# ------------------------------------------------------------
# PANEL B
# Any oral antibiotic difference vs Unknown
# ------------------------------------------------------------
abx_df <- fig_df %>%
  group_by(institution, final_race) %>%
  summarise(
    n_enc = n(),
    pct_abx = 100 * mean(any_oral_antibiotic_main == 1L, na.rm = TRUE),
    .groups = "drop"
  )

abx_unknown <- abx_df %>%
  filter(final_race == "Unknown") %>%
  select(institution, pct_unknown = pct_abx)

panelB_df <- abx_df %>%
  filter(final_race %in% known_race_order) %>%
  left_join(abx_unknown, by = "institution") %>%
  mutate(diff_vs_unknown = pct_abx - pct_unknown)

write_csv(panelB_df, file.path(qc_dir, "Figure_S1_panelB_diff_vs_unknown.csv"))

pB <- ggplot(panelB_df, aes(x = final_race, y = diff_vs_unknown)) +
  geom_hline(yintercept = 0, linetype = 2, color = "gray50") +
  geom_col(width = 0.75, fill = "gray35") +
  facet_wrap(~ institution, nrow = 1, scales = "fixed") +
  scale_y_continuous(
    labels = function(x) sprintf("%.1f", x),
    expand = expansion(mult = c(0.05, 0.08))
  ) +
  labs(
    title = "B. Any oral antibiotic, relative to the Unknown group",
    x = NULL,
    y = "Difference in percentage points"
  ) +
  theme_s1() +
  theme(legend.position = "none")

# ------------------------------------------------------------
# PANEL C
# Oral clindamycin among antibiotic encounters difference vs Unknown
# ------------------------------------------------------------
panelC_qc <- fig_df %>%
  filter(any_oral_antibiotic_main == 1L) %>%
  group_by(institution, final_race) %>%
  summarise(
    n_abx = n(),
    n_clinda = sum(any_oral_clindamycin_main == 1L, na.rm = TRUE),
    pct_clinda = 100 * n_clinda / n_abx,
    .groups = "drop"
  )

write_csv(panelC_qc, file.path(qc_dir, "Figure_S1_panelC_qc_full.csv"))

clinda_unknown <- panelC_qc %>%
  filter(final_race == "Unknown") %>%
  select(institution, pct_unknown = pct_clinda, n_abx_unknown = n_abx)

panelC_df <- panelC_qc %>%
  filter(final_race %in% known_race_order) %>%
  left_join(clinda_unknown, by = "institution") %>%
  mutate(diff_vs_unknown = pct_clinda - pct_unknown)

write_csv(panelC_df, file.path(qc_dir, "Figure_S1_panelC_diff_vs_unknown.csv"))

pC <- ggplot(panelC_df, aes(x = final_race, y = diff_vs_unknown, size = n_abx)) +
  geom_hline(yintercept = 0, linetype = 2, color = "gray50") +
  geom_point(alpha = 0.85) +
  facet_wrap(~ institution, nrow = 1, scales = "fixed") +
  scale_size_area(max_size = 10) +
  scale_y_continuous(
    labels = function(x) sprintf("%.1f", x),
    expand = expansion(mult = c(0.08, 0.08))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = "C. Oral clindamycin among antibiotic encounters, relative to the Unknown group",
    x = NULL,
    y = "Difference in percentage points",
    size = "Antibiotic\nencounters"
  ) +
  theme_s1() +
  theme(
    plot.margin = margin(5.5, 5.5, 14, 5.5)
  )

# ------------------------------------------------------------
# PANEL D
# Higher-than-standard clindamycin dose difference vs Unknown
# ------------------------------------------------------------
panelD_qc <- fig_df %>%
  filter(
    prescribed_clindamycin_for_dose,
    !is.na(clindamycin_high_dose)
  ) %>%
  group_by(institution, final_race) %>%
  summarise(
    n_clinda = n(),
    n_high = sum(clindamycin_high_dose == 1L, na.rm = TRUE),
    pct_high = 100 * n_high / n_clinda,
    .groups = "drop"
  )

write_csv(panelD_qc, file.path(qc_dir, "Figure_S1_panelD_qc_full.csv"))

high_unknown <- panelD_qc %>%
  filter(final_race == "Unknown") %>%
  select(institution, pct_unknown = pct_high, n_unknown = n_clinda)

panelD_df <- panelD_qc %>%
  filter(final_race %in% known_race_order) %>%
  left_join(high_unknown, by = "institution") %>%
  mutate(diff_vs_unknown = pct_high - pct_unknown)

write_csv(panelD_df, file.path(qc_dir, "Figure_S1_panelD_diff_vs_unknown.csv"))

pD <- ggplot(panelD_df, aes(x = final_race, y = diff_vs_unknown, size = n_clinda)) +
  geom_hline(yintercept = 0, linetype = 2, color = "gray50") +
  geom_point(alpha = 0.85) +
  facet_wrap(~ institution, nrow = 1, scales = "fixed") +
  scale_size_area(max_size = 9) +
  scale_y_continuous(
    labels = function(x) sprintf("%.1f", x),
    expand = expansion(mult = c(0.12, 0.08))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = "D. Higher-than-standard clindamycin total dose, relative to the Unknown group",
    x = NULL,
    y = "Difference in percentage points",
    size = "Clindamycin\nencounters"
  ) +
  theme_s1() +
  theme(
    plot.margin = margin(5.5, 5.5, 18, 5.5)
  )

# ------------------------------------------------------------
# COMBINE FIGURE
# ------------------------------------------------------------
fig_s1 <- (pA / pB / pC / pD) +
  plot_annotation(
    title = "Figure S1. Encounter-level differences relative to Unknown race/ethnicity within institution",
    subtitle = "Unknown race/ethnicity was the reference group within each institution; positive values indicate higher values than the Unknown group.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 6)),
      plot.subtitle = element_text(size = 11, hjust = 0.5)
    )
  )

# ------------------------------------------------------------
# SAVE FIGURE
# ------------------------------------------------------------
ggsave(
  filename = file.path(fig_dir, "Figure_S1_diff_vs_unknown_final.png"),
  plot = fig_s1,
  width = 16,
  height = 14,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(fig_dir, "Figure_S1_diff_vs_unknown_final.pdf"),
  plot = fig_s1,
  width = 16,
  height = 14,
  bg = "white"
)

saveRDS(
  fig_s1,
  file.path(fig_dir, "Figure_S1_diff_vs_unknown_final.rds")
)

cat("\nDONE: Final Figure S1 created.\n")
cat(file.path(fig_dir, "Figure_S1_diff_vs_unknown_final.png"), "\n")
cat(file.path(fig_dir, "Figure_S1_diff_vs_unknown_final.pdf"), "\n")
