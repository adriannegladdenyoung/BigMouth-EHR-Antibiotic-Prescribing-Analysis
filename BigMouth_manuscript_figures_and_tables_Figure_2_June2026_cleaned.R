################################################################################
# BigMouth robustness analyses:
# Higher-than-standard cumulative clindamycin dose (> 8400 mg)
# Full updated script for Figure 2
################################################################################

#===============================================================================
# 0) Packages
#===============================================================================
library(tidyverse)
library(data.table)
library(lubridate)
library(forcats)
library(broom)
library(nnet)
library(ggplot2)
library(scales)
library(purrr)
library(stringr)
library(patchwork)

options(stringsAsFactors = FALSE)

#===============================================================================
# 1) File paths
#===============================================================================
encounter_path <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "derived_data", "encounter_master_month_with_zip.rds")

out_dir <- file.path(Sys.getenv("BIGMOUTH_DATA_DIR", unset = "data"), "Results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#===============================================================================
# 2) Helper functions
#===============================================================================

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
    str_detect(x_low, "american indian|alaska native|native hawaiian|pacific islander|multiracial|other") ~ "Other",
    TRUE ~ "Other"
  )
}

extract_or_wald <- function(model, term_name, label = NULL) {
  coefs <- summary(model)$coefficients
  
  if (!term_name %in% rownames(coefs)) {
    return(tibble(
      term = term_name,
      contrast = ifelse(is.null(label), term_name, label),
      estimate = NA_real_,
      conf.low = NA_real_,
      conf.high = NA_real_,
      p.value = NA_real_
    ))
  }
  
  beta <- coefs[term_name, "Estimate"]
  se   <- coefs[term_name, "Std. Error"]
  p    <- coefs[term_name, "Pr(>|z|)"]
  
  tibble(
    term = term_name,
    contrast = ifelse(is.null(label), term_name, label),
    estimate = exp(beta),
    conf.low = exp(beta - 1.96 * se),
    conf.high = exp(beta + 1.96 * se),
    p.value = p
  )
}

fit_site_model <- function(site_name, df) {
  d <- df %>%
    filter(institution == site_name) %>%
    droplevels()
  
  has_white <- any(d$final_race == "White")
  has_black <- any(d$final_race == "Black")
  
  if (!has_white || !has_black) {
    return(tibble(
      institution = as.character(site_name),
      term = "final_raceBlack",
      estimate = NA_real_,
      conf.low = NA_real_,
      conf.high = NA_real_,
      p.value = NA_real_,
      n = nrow(d),
      events = sum(d$clindamycin_dose_gt_standard, na.rm = TRUE),
      converged = NA,
      note = "White or Black absent in site-specific subset"
    ))
  }
  
  fit <- tryCatch(
    suppressWarnings(
      glm(
        clindamycin_dose_gt_standard ~ final_race + age + sex +
          encounter_year + primary_proc_category,
        data = d,
        family = binomial()
      )
    ),
    error = function(e) e
  )
  
  if (inherits(fit, "error")) {
    return(tibble(
      institution = as.character(site_name),
      term = "final_raceBlack",
      estimate = NA_real_,
      conf.low = NA_real_,
      conf.high = NA_real_,
      p.value = NA_real_,
      n = nrow(d),
      events = sum(d$clindamycin_dose_gt_standard, na.rm = TRUE),
      converged = NA,
      note = paste("Model failed:", fit$message)
    ))
  }
  
  coefs <- summary(fit)$coefficients
  
  if (!"final_raceBlack" %in% rownames(coefs)) {
    return(tibble(
      institution = as.character(site_name),
      term = "final_raceBlack",
      estimate = NA_real_,
      conf.low = NA_real_,
      conf.high = NA_real_,
      p.value = NA_real_,
      n = nrow(d),
      events = sum(d$clindamycin_dose_gt_standard, na.rm = TRUE),
      converged = fit$converged,
      note = "Black coefficient not estimable"
    ))
  }
  
  beta <- coefs["final_raceBlack", "Estimate"]
  se   <- coefs["final_raceBlack", "Std. Error"]
  p    <- coefs["final_raceBlack", "Pr(>|z|)"]
  
  tibble(
    institution = as.character(site_name),
    term = "final_raceBlack",
    estimate = exp(beta),
    conf.low = exp(beta - 1.96 * se),
    conf.high = exp(beta + 1.96 * se),
    p.value = p,
    n = nrow(d),
    events = sum(d$clindamycin_dose_gt_standard, na.rm = TRUE),
    converged = fit$converged,
    note = ifelse(isTRUE(fit$converged), NA_character_, "Model did not fully converge")
  )
}

adjust_probs_toward_black <- function(prob_mat, delta, race_levels) {
  out <- prob_mat
  black_col <- which(colnames(out) == "Black")
  if (length(black_col) != 1) stop("Black column not found in probability matrix.")
  out[, black_col] <- out[, black_col] * exp(delta)
  out <- out / rowSums(out)
  out
}

fit_race_model <- function(df, known_race_levels) {
  observed <- df %>% filter(!is.na(race_obs))
  
  nnet::multinom(
    race_obs ~ age + sex + institution + encounter_year + primary_proc_category,
    data = observed,
    trace = FALSE,
    maxit = 500
  )
}

impute_one_dataset <- function(df, delta = 0, seed = 1, known_race_levels) {
  set.seed(seed)
  
  race_model <- fit_race_model(df, known_race_levels = known_race_levels)
  
  miss_idx <- which(is.na(df$race_obs))
  out <- df
  
  if (length(miss_idx) == 0) {
    out$race_imp <- factor(as.character(out$race_obs), levels = known_race_levels)
    return(out)
  }
  
  pred_probs <- predict(race_model, newdata = df[miss_idx, ], type = "probs")
  
  if (is.null(dim(pred_probs))) {
    pred_probs <- matrix(pred_probs, nrow = 1)
    colnames(pred_probs) <- known_race_levels
  }
  
  pred_probs <- as.matrix(pred_probs)
  
  missing_cols <- setdiff(known_race_levels, colnames(pred_probs))
  if (length(missing_cols) > 0) {
    for (mc in missing_cols) {
      pred_probs <- cbind(pred_probs, rep(0, nrow(pred_probs)))
      colnames(pred_probs)[ncol(pred_probs)] <- mc
    }
  }
  
  pred_probs <- pred_probs[, known_race_levels, drop = FALSE]
  pred_probs[is.na(pred_probs)] <- 0
  pred_probs[pred_probs < 0] <- 0
  
  row_sums <- rowSums(pred_probs)
  zero_rows <- which(row_sums == 0)
  if (length(zero_rows) > 0) {
    pred_probs[zero_rows, ] <- 1 / length(known_race_levels)
  }
  
  pred_probs <- pred_probs / rowSums(pred_probs)
  
  adj_probs <- adjust_probs_toward_black(pred_probs, delta = delta, race_levels = known_race_levels)
  adj_probs[is.na(adj_probs)] <- 0
  adj_probs[adj_probs < 0] <- 0
  
  row_sums2 <- rowSums(adj_probs)
  zero_rows2 <- which(row_sums2 == 0)
  if (length(zero_rows2) > 0) {
    adj_probs[zero_rows2, ] <- 1 / length(known_race_levels)
  }
  
  adj_probs <- adj_probs / rowSums(adj_probs)
  
  draw_race <- apply(adj_probs, 1, function(p) {
    sample(known_race_levels, size = 1, prob = p)
  })
  
  out$race_imp <- as.character(out$race_obs)
  out$race_imp[miss_idx] <- draw_race
  out$race_imp <- factor(out$race_imp, levels = known_race_levels)
  
  out
}

fit_outcome_on_imputed <- function(df_imp) {
  fit <- glm(
    clindamycin_dose_gt_standard ~ race_imp + age + sex + institution +
      encounter_year + primary_proc_category,
    data = df_imp,
    family = binomial()
  )
  
  coefs <- summary(fit)$coefficients
  
  beta <- coefs["race_impBlack", "Estimate"]
  se   <- coefs["race_impBlack", "Std. Error"]
  p    <- coefs["race_impBlack", "Pr(>|z|)"]
  
  tibble(
    beta = beta,
    se = se,
    or = exp(beta),
    conf.low = exp(beta - 1.96 * se),
    conf.high = exp(beta + 1.96 * se),
    p.value = p
  )
}

pool_scalar_mi <- function(estimates, ses) {
  m <- length(estimates)
  
  qbar <- mean(estimates)
  ubar <- mean(ses^2)
  b    <- var(estimates)
  
  tvar <- ubar + (1 + 1 / m) * b
  se_total <- sqrt(tvar)
  
  if (b < 1e-12) {
    df <- Inf
  } else {
    df <- (m - 1) * (1 + ubar / ((1 + 1 / m) * b))^2
  }
  
  t_stat <- qbar / se_total
  pval <- if (is.infinite(df)) {
    2 * pnorm(abs(t_stat), lower.tail = FALSE)
  } else {
    2 * pt(abs(t_stat), df = df, lower.tail = FALSE)
  }
  
  ci_low  <- qbar - 1.96 * se_total
  ci_high <- qbar + 1.96 * se_total
  
  tibble(
    beta = qbar,
    se = se_total,
    or = exp(qbar),
    conf.low = exp(ci_low),
    conf.high = exp(ci_high),
    p.value = pval,
    df = df,
    m = m
  )
}

run_delta_mi <- function(df, delta, m = 20, seed = 12345, known_race_levels) {
  results <- vector("list", length = m)
  
  for (i in seq_len(m)) {
    df_imp <- impute_one_dataset(
      df = df,
      delta = delta,
      seed = seed + i,
      known_race_levels = known_race_levels
    )
    
    results[[i]] <- fit_outcome_on_imputed(df_imp) %>%
      mutate(imputation = i, delta = delta)
  }
  
  res_long <- bind_rows(results)
  
  pooled <- pool_scalar_mi(
    estimates = res_long$beta,
    ses = res_long$se
  ) %>%
    mutate(delta = delta)
  
  list(long = res_long, pooled = pooled)
}

#===============================================================================
# 3) Load data
#===============================================================================
encounter_master <- readRDS(encounter_path)

cat("\n================ RAW DATA DIMENSIONS ================\n")
print(dim(encounter_master))

cat("\n================ RAW VARIABLE NAMES ================\n")
print(names(encounter_master))

#===============================================================================
# 4) Main variable setup
#===============================================================================
known_race_levels <- c("White", "Black", "Hispanic", "Asian", "Other")
all_race_levels   <- c(known_race_levels, "Unknown")

dat <- encounter_master %>%
  as_tibble() %>%
  mutate(
    institution = as.character(institution),
    sex = as.character(sex),
    primary_proc_category = as.character(primary_proc_category),
    encounter_month = as.Date(encounter_month),
    encounter_year = lubridate::year(encounter_month),
    final_race = collapse_race_table(final_race),
    final_race = factor(final_race, levels = all_race_levels),
    sex = fct_na_value_to_level(factor(sex), level = "Unknown"),
    institution = factor(institution),
    primary_proc_category = fct_na_value_to_level(factor(primary_proc_category), level = "Unknown")
  ) %>%
  filter(encounter_year >= 2021, encounter_year <= 2023)

#===============================================================================
# 5) Top-level QC
#===============================================================================
cat("\n================ OVERALL QC ================\n")
print(
  dat %>%
    summarise(
      n_rows = n(),
      n_patients = n_distinct(patient_num),
      min_year = min(encounter_year, na.rm = TRUE),
      max_year = max(encounter_year, na.rm = TRUE),
      pct_missing_year = 100 * mean(is.na(encounter_year))
    )
)

cat("\n================ RACE QC ================\n")
print(dat %>% count(final_race))

cat("\n================ SITE x RACE QC ================\n")
print(dat %>% count(institution, final_race))

cat("\n================ SELF-REPORTED FLAGS QC ================\n")
print(
  dat %>%
    summarise(
      pct_any_self_reported = 100 * mean(any_self_reported == 1, na.rm = TRUE),
      pct_any_self_reported_abx = 100 * mean(any_self_reported_abx == 1, na.rm = TRUE)
    )
)

#===============================================================================
# 6) Build clindamycin analytic subset
#===============================================================================
clinda_dat <- dat %>%
  filter(any_oral_clindamycin == 1) %>%
  filter(!is.na(total_oral_clindamycin_dose_mg)) %>%
  filter(
    (is.na(any_self_reported) | any_self_reported == 0) &
      (is.na(any_self_reported_abx) | any_self_reported_abx == 0)
  ) %>%
  mutate(
    clindamycin_dose_gt_standard = if_else(total_oral_clindamycin_dose_mg > 8400, 1L, 0L)
  )

#===============================================================================
# 7) Clindamycin-subset QC
#===============================================================================
cat("\n================ CLINDA SUBSET QC ================\n")
print(
  clinda_dat %>%
    summarise(
      n = n(),
      n_patients = n_distinct(patient_num),
      pct_gt_standard = 100 * mean(clindamycin_dose_gt_standard, na.rm = TRUE),
      median_clinda_dose_mg = median(total_oral_clindamycin_dose_mg, na.rm = TRUE),
      q1_clinda_dose_mg = quantile(total_oral_clindamycin_dose_mg, 0.25, na.rm = TRUE),
      q3_clinda_dose_mg = quantile(total_oral_clindamycin_dose_mg, 0.75, na.rm = TRUE)
    )
)

cat("\n================ CLINDA SUBSET SITE x RACE ================\n")
print(clinda_dat %>% count(institution, final_race))

cat("\n================ CLINDA SUBSET SITE x RACE x OUTCOME ================\n")
clinda_site_race_outcome_qc <- clinda_dat %>%
  count(institution, final_race, clindamycin_dose_gt_standard) %>%
  arrange(institution, final_race, clindamycin_dose_gt_standard)

print(clinda_site_race_outcome_qc)

cat("\n================ CLINDA SUBSET EVENT RATES ================\n")
clinda_site_race_event_qc <- clinda_dat %>%
  group_by(institution, final_race) %>%
  summarise(
    n = n(),
    events = sum(clindamycin_dose_gt_standard, na.rm = TRUE),
    pct_events = 100 * mean(clindamycin_dose_gt_standard, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(institution, final_race)

print(clinda_site_race_event_qc)

#===============================================================================
# 8) Known-race inferential subset
#===============================================================================
clinda_known <- clinda_dat %>%
  filter(final_race %in% known_race_levels) %>%
  mutate(
    final_race = factor(final_race, levels = known_race_levels),
    sex = fct_drop(sex),
    institution = fct_drop(institution),
    primary_proc_category = fct_drop(primary_proc_category)
  )

cat("\n================ KNOWN-RACE SUBSET QC ================\n")
print(
  clinda_known %>%
    summarise(
      n = n(),
      n_patients = n_distinct(patient_num),
      pct_gt_standard = 100 * mean(clindamycin_dose_gt_standard, na.rm = TRUE)
    )
)

cat("\n================ KNOWN-RACE SITE x RACE x OUTCOME ================\n")
known_site_race_outcome_qc <- clinda_known %>%
  count(institution, final_race, clindamycin_dose_gt_standard) %>%
  arrange(institution, final_race, clindamycin_dose_gt_standard)

print(known_site_race_outcome_qc)

#===============================================================================
# 9) Pooled main model
#===============================================================================
pooled_main_model <- glm(
  clindamycin_dose_gt_standard ~ final_race + age + sex + institution +
    encounter_year + primary_proc_category,
  data = clinda_known,
  family = binomial()
)

cat("\n================ POOLED MAIN MODEL SUMMARY ================\n")
print(summary(pooled_main_model))

pooled_or <- bind_rows(
  extract_or_wald(pooled_main_model, "final_raceBlack", "Black vs White"),
  extract_or_wald(pooled_main_model, "final_raceHispanic", "Hispanic vs White"),
  extract_or_wald(pooled_main_model, "final_raceAsian", "Asian vs White"),
  extract_or_wald(pooled_main_model, "final_raceOther", "Other vs White")
)

cat("\n================ POOLED ORs (WALD CIs) ================\n")
print(pooled_or)

#===============================================================================
# 10) Interaction model
#===============================================================================
pooled_interaction_model <- glm(
  clindamycin_dose_gt_standard ~ final_race * institution + age + sex +
    encounter_year + primary_proc_category,
  data = clinda_known,
  family = binomial()
)

interaction_lrt <- anova(pooled_main_model, pooled_interaction_model, test = "Chisq")

cat("\n================ INTERACTION MODEL SUMMARY ================\n")
print(summary(pooled_interaction_model))

cat("\n================ INTERACTION LRT ================\n")
print(interaction_lrt)

#===============================================================================
# 11) Site-stratified models
#===============================================================================
site_results <- map_dfr(levels(clinda_known$institution), fit_site_model, df = clinda_known) %>%
  arrange(institution)

cat("\n================ SITE-SPECIFIC BLACK vs WHITE RESULTS ================\n")
print(site_results)

#===============================================================================
# 12) Unknown as descriptive comparator
#===============================================================================
unknown_desc_site <- clinda_dat %>%
  mutate(
    race_group_desc = fct_na_value_to_level(final_race, level = "Unknown")
  ) %>%
  group_by(institution, race_group_desc) %>%
  summarise(
    n = n(),
    n_gt_standard = sum(clindamycin_dose_gt_standard, na.rm = TRUE),
    pct_gt_standard = 100 * mean(clindamycin_dose_gt_standard, na.rm = TRUE),
    age_median = median(age, na.rm = TRUE),
    age_q1 = quantile(age, 0.25, na.rm = TRUE),
    age_q3 = quantile(age, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(institution, race_group_desc)

cat("\n================ UNKNOWN DESCRIPTIVE TABLE ================\n")
print(unknown_desc_site)

unknown_sex_site <- clinda_dat %>%
  mutate(
    race_group_desc = fct_na_value_to_level(final_race, level = "Unknown")
  ) %>%
  count(institution, race_group_desc, sex) %>%
  group_by(institution, race_group_desc) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

cat("\n================ UNKNOWN x SEX DISTRIBUTION ================\n")
print(unknown_sex_site)

unknown_proc_site <- clinda_dat %>%
  mutate(
    race_group_desc = fct_na_value_to_level(final_race, level = "Unknown")
  ) %>%
  count(institution, race_group_desc, primary_proc_category) %>%
  group_by(institution, race_group_desc) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

cat("\n================ UNKNOWN x PROCEDURE DISTRIBUTION ================\n")
print(unknown_proc_site)

unknown_vs_known_site <- clinda_dat %>%
  mutate(
    race_missing_status = if_else(final_race == "Unknown", "Unknown", "Known"),
    race_missing_status = factor(race_missing_status, levels = c("Known", "Unknown"))
  ) %>%
  group_by(institution, race_missing_status) %>%
  summarise(
    n = n(),
    n_gt_standard = sum(clindamycin_dose_gt_standard, na.rm = TRUE),
    pct_gt_standard = 100 * mean(clindamycin_dose_gt_standard, na.rm = TRUE),
    age_median = median(age, na.rm = TRUE),
    age_q1 = quantile(age, 0.25, na.rm = TRUE),
    age_q3 = quantile(age, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n================ UNKNOWN vs KNOWN WITHIN SITE ================\n")
print(unknown_vs_known_site)

unknown_crude_models <- clinda_dat %>%
  mutate(
    race_missing_status = factor(if_else(final_race == "Unknown", "Unknown", "Known"),
                                 levels = c("Known", "Unknown"))
  ) %>%
  group_split(institution) %>%
  map_dfr(function(d) {
    site_name <- as.character(unique(d$institution))
    
    fit <- tryCatch(
      glm(clindamycin_dose_gt_standard ~ race_missing_status,
          data = d, family = binomial()),
      error = function(e) e
    )
    
    if (inherits(fit, "error")) {
      return(tibble(
        institution = site_name,
        estimate = NA_real_,
        conf.low = NA_real_,
        conf.high = NA_real_,
        p.value = NA_real_,
        note = paste("Model failed:", fit$message)
      ))
    }
    
    coefs <- summary(fit)$coefficients
    
    if (!"race_missing_statusUnknown" %in% rownames(coefs)) {
      return(tibble(
        institution = site_name,
        estimate = NA_real_,
        conf.low = NA_real_,
        conf.high = NA_real_,
        p.value = NA_real_,
        note = "Unknown coefficient not estimable"
      ))
    }
    
    beta <- coefs["race_missing_statusUnknown", "Estimate"]
    se   <- coefs["race_missing_statusUnknown", "Std. Error"]
    p    <- coefs["race_missing_statusUnknown", "Pr(>|z|)"]
    
    tibble(
      institution = site_name,
      estimate = exp(beta),
      conf.low = exp(beta - 1.96 * se),
      conf.high = exp(beta + 1.96 * se),
      p.value = p,
      note = NA_character_
    )
  })

cat("\n================ UNKNOWN CRUDE MODELS ================\n")
print(unknown_crude_models)

#===============================================================================
# 13) Missing-race tipping-point analysis
#===============================================================================
mi_base <- clinda_dat %>%
  mutate(
    race_obs = if_else(final_race == "Unknown", NA_character_, as.character(final_race)),
    race_obs = factor(race_obs, levels = known_race_levels),
    sex = fct_na_value_to_level(sex, level = "Unknown"),
    institution = factor(institution),
    primary_proc_category = fct_na_value_to_level(primary_proc_category, level = "Unknown")
  )

cat("\n================ MI BASE QC ================\n")
print(table(is.na(mi_base$race_obs)))
print(table(mi_base$final_race, useNA = "ifany"))

delta_grid <- seq(0, 3, by = 0.25)

set.seed(20260331)

delta_results <- map(
  delta_grid,
  ~ run_delta_mi(
    df = mi_base,
    delta = .x,
    m = 20,
    seed = 20260331 + round(.x * 100),
    known_race_levels = known_race_levels
  )
)

delta_pooled <- bind_rows(map(delta_results, "pooled")) %>%
  arrange(delta)

cat("\n================ DELTA-POOLED RESULTS ================\n")
print(delta_pooled)

tipping_p_nonsig <- delta_pooled %>%
  filter(p.value >= 0.05) %>%
  slice_head(n = 1)

tipping_cross_null <- delta_pooled %>%
  filter(conf.low <= 1 & conf.high >= 1) %>%
  slice_head(n = 1)

tipping_or_le1 <- delta_pooled %>%
  filter(or <= 1) %>%
  slice_head(n = 1)

cat("\n================ FIRST DELTA WHERE P >= 0.05 ================\n")
print(tipping_p_nonsig)

cat("\n================ FIRST DELTA WHERE 95% CI INCLUDES 1 ================\n")
print(tipping_cross_null)

cat("\n================ FIRST DELTA WHERE OR <= 1 ================\n")
print(tipping_or_le1)

#===============================================================================
# 14) Standalone plots
#===============================================================================

# Forest plot
pooled_black <- extract_or_wald(
  pooled_main_model,
  term_name = "final_raceBlack",
  label = "Black vs White"
) %>%
  mutate(
    institution = "Pooled (site-adjusted)",
    n = NA_integer_,
    events = NA_integer_,
    converged = TRUE,
    note = NA_character_
  )

site_results_plot <- site_results %>%
  mutate(
    estimable_for_plot = case_when(
      institution %in% c("SITE_1", "SITE_2") ~ FALSE,
      TRUE ~ TRUE
    ),
    plot_note = case_when(
      institution %in% c("SITE_1", "SITE_2") ~ "Not estimable\n(0 Black events)",
      TRUE ~ NA_character_
    )
  )

forest_df_plot <- bind_rows(
  pooled_black %>% mutate(estimable_for_plot = TRUE, plot_note = NA_character_),
  site_results_plot
) %>%
  mutate(
    institution = factor(
      institution,
      levels = c("SITE_5", "SITE_4", "SITE_3", "SITE_2", "SITE_1", "Pooled (site-adjusted)")
    )
  )

forest_plot <- ggplot() +
  geom_vline(xintercept = 1, linetype = 2, color = "gray50") +
  geom_errorbarh(
    data = forest_df_plot %>% filter(estimable_for_plot),
    aes(xmin = conf.low, xmax = conf.high, y = institution),
    height = 0.15,
    linewidth = 0.7
  ) +
  geom_point(
    data = forest_df_plot %>% filter(estimable_for_plot),
    aes(x = estimate, y = institution),
    size = 2.8
  ) +
  geom_text(
    data = forest_df_plot %>% filter(!estimable_for_plot & !is.na(plot_note)),
    aes(x = 1.05, y = institution, label = plot_note),
    hjust = 0,
    size = 3.4,
    lineheight = 0.95
  ) +
  scale_x_log10(
    limits = c(0.8, 150),
    breaks = c(1, 2, 5, 10, 20, 50, 100)
  ) +
  scale_y_discrete(
    limits = rev(c(
      "SITE_5",
      "SITE_4",
      "SITE_3",
      "SITE_2",
      "SITE_1",
      "Pooled (site-adjusted)"
    ))
  ) +
  labs(
    x = "Adjusted odds ratio for Black vs White",
    y = NULL,
    title = "Higher-than-standard cumulative clindamycin dose",
    subtitle = "Pooled site-adjusted and site-specific Black vs White estimates"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(forest_plot)


ggsave(
  filename = file.path(out_dir, "Figure2_panelA_site_stratified_black_vs_white.png"),
  plot = forest_plot,
  width = 8,
  height = 5,
  dpi = 300
)

# Tipping point OR plot
tp_plot_or <- ggplot(delta_pooled, aes(x = delta, y = or)) +
  geom_hline(yintercept = 1, linetype = 2, color = "gray50") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = c(0, 1, 2, 3),
    labels = c("0", "1", "2", "3")
  ) +
  labs(
    x = "Black-leaning reassignment parameter",
    y = "Pooled adjusted OR for Black vs White",
    title = "Missing-race redistribution sensitivity analysis",
    subtitle = "Larger values indicate stronger up-weighting of Black assignment among Unknown encounters"
  ) +
  theme_bw(base_size = 12)

print(tp_plot_or)

ggsave(
  filename = file.path(out_dir, "Figure2_panelB_missing_race_sensitivity.png"),
  plot = tp_plot_or,
  width = 8,
  height = 5,
  dpi = 300
)

tp_plot_p <- ggplot(delta_pooled, aes(x = delta, y = p.value)) +
  geom_hline(yintercept = 0.05, linetype = 2, color = "gray50") +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_y_continuous(labels = label_number(accuracy = 0.01)) +
  scale_x_continuous(
    breaks = c(0, 1, 2, 3),
    labels = c("0", "1", "2", "3")
  ) +
  labs(
    x = "Increasing reassignment to Black category",
    y = "P value",
    title = "Effect of reassigning Unknown race encounters to Black category"
  ) +
  theme_bw(base_size = 12)

print(tp_plot_p)

ggsave(
  filename = file.path(out_dir, "Figure2_panelB_missing_race_sensitivity_pvalue.png"),
  plot = tp_plot_p,
  width = 8,
  height = 5,
  dpi = 300
)

#===============================================================================
# 15) Combined 4-panel Figure 2
#===============================================================================

# Panel A
panel_a <- ggplot() +
  geom_vline(xintercept = 1, linetype = 2, color = "gray50") +
  geom_errorbarh(
    data = forest_df_plot %>% filter(estimable_for_plot),
    aes(xmin = conf.low, xmax = conf.high, y = institution),
    height = 0.15,
    linewidth = 0.8
  ) +
  geom_point(
    data = forest_df_plot %>% filter(estimable_for_plot),
    aes(x = estimate, y = institution),
    size = 3
  ) +
  geom_text(
    data = forest_df_plot %>% filter(!estimable_for_plot & !is.na(plot_note)),
    aes(x = 1.05, y = institution, label = plot_note),
    hjust = 0,
    size = 3.4,
    lineheight = 0.95
  ) +
  scale_x_log10(
    limits = c(0.8, 150),
    breaks = c(1, 2, 5, 10, 20, 50, 100)
  ) +
  scale_y_discrete(
    limits = c(
      "Pooled (site-adjusted)",
      "SITE_1",
      "SITE_2",
      "SITE_3",
      "SITE_4",
      "SITE_5"
    )
  ) +
  labs(
    title = "A. Site-stratified Black vs White association",
    subtitle = paste0(
      "No evidence of heterogeneity by institution (interaction P = ",
      formatC(interaction_lrt$`Pr(>Chi)`[2], format = "f", digits = 2),
      ")"
    ),
    x = "Adjusted odds ratio",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# Panel B
panel_b <- ggplot(delta_pooled, aes(x = delta, y = or)) +
  geom_hline(yintercept = 1, linetype = 2, color = "gray50") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.2) +
  scale_x_continuous(
    breaks = c(0, 1, 2, 3),
    labels = c("0", "1", "2", "3")
  ) +
  labs(
    title = "B. Sensitivity to Unknown race reassignment",
    subtitle = "Higher values indicate stronger reassignment\n toward Black category",
    x = "Increasing reassignment to Black category",
    y = "Pooled adjusted OR for Black vs White"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# Panel C
unknown_rate_plot_df <- unknown_vs_known_site %>%
  mutate(
    race_missing_status = factor(race_missing_status, levels = c("Known", "Unknown")),
    institution = factor(institution, levels = c("SITE_1", "SITE_2", "SITE_3", "SITE_4", "SITE_5"))
  )

panel_c <- ggplot(
  unknown_rate_plot_df,
  aes(x = institution, y = pct_gt_standard, fill = race_missing_status)
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_text(
    aes(label = paste0("n=", n)),
    position = position_dodge(width = 0.75),
    vjust = -0.4,
    size = 3.2
  ) +
  scale_fill_manual(
    values = c(
      "Known" = "#4E79A7",
      "Unknown" = "#F28E2B"
    )
  ) +
  labs(
    title = "C. Observed event rates in known vs Unknown encounters",
    subtitle = "Descriptive comparison within site",
    x = NULL,
    y = "Higher-than-standard dose (%)",
    fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    axis.title.y = element_text(margin = margin(r = 6))
  )

# Panel D
unknown_or_plot_df <- unknown_crude_models %>%
  mutate(
    institution = factor(institution, levels = rev(c("SITE_1", "SITE_2", "SITE_3", "SITE_4", "SITE_5")))
  )

panel_d <- ggplot(unknown_or_plot_df, aes(x = estimate, y = institution)) +
  geom_vline(xintercept = 1, linetype = 2, color = "gray50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.15, linewidth = 0.8) +
  geom_point(size = 3) +
  scale_x_log10(
    limits = c(0.2, 20),
    breaks = c(0.25, 0.5, 1, 2, 5, 10, 20)
  ) +
  labs(
    title = "D. Unknown vs Known unadjusted association by site",
    subtitle = "Unadjusted odds ratio for higher-than-standard dose",
    x = "Odds ratio",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

figure2 <- (panel_a + panel_b) / (panel_c + panel_d) +
  plot_annotation(
    title = "Figure 2. Robustness analyses for higher-than-standard cumulative clindamycin dose",
    subtitle = "Site consistency, missing-race sensitivity, and characterization of encounters with Unknown race/ethnicity",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, lineheight = 1.1)
    )
  )

print(figure2)

ggsave(
  filename = file.path(out_dir, "Figure2_robustness_clindamycin.png"),
  plot = figure2,
  width = 14,
  height = 10,
  dpi = 300
)

ggsave(
  filename = file.path(out_dir, "Figure2_robustness_clindamycin.pdf"),
  plot = figure2,
  width = 14,
  height = 10
)

#===============================================================================
# 16) Save key outputs
#===============================================================================
write_csv(clinda_site_race_outcome_qc,
          file.path(out_dir, "qc_clinda_site_race_outcome_counts.csv"))

write_csv(clinda_site_race_event_qc,
          file.path(out_dir, "qc_clinda_site_race_event_rates.csv"))

write_csv(known_site_race_outcome_qc,
          file.path(out_dir, "qc_known_race_site_race_outcome_counts.csv"))

write_csv(pooled_or,
          file.path(out_dir, "pooled_main_model_race_ors.csv"))

write_csv(site_results,
          file.path(out_dir, "Figure2_panelA_site_specific_black_vs_white.csv"))

write_csv(forest_df_plot,
          file.path(out_dir, "Figure2_panelA_forest_plot_data.csv"))

write_csv(unknown_desc_site,
          file.path(out_dir, "Figure2_unknown_descriptive_comparison_within_site.csv"))

write_csv(unknown_vs_known_site,
          file.path(out_dir, "Figure2_unknown_vs_known_within_site.csv"))

write_csv(unknown_crude_models,
          file.path(out_dir, "Figure2_panelD_unknown_crude_models_by_site.csv"))

write_csv(unknown_rate_plot_df,
          file.path(out_dir, "Figure2_panelC_unknown_vs_known_event_rates.csv"))

write_csv(unknown_or_plot_df,
          file.path(out_dir, "Figure2_panelD_unknown_vs_known_crude_or.csv"))

write_csv(delta_pooled,
          file.path(out_dir, "Figure2_panelB_missing_race_sensitivity_results.csv"))

#===============================================================================
# 17) Final console summary
#===============================================================================
cat("\n============================================================\n")
cat("FINAL SUMMARY\n")
cat("============================================================\n")

cat("\nPooled main model: Black vs White\n")
print(extract_or_wald(pooled_main_model, "final_raceBlack", "Black vs White"))

cat("\nInteraction likelihood ratio test\n")
print(interaction_lrt)

cat("\nSite-specific Black vs White estimates\n")
print(site_results)

cat("\nFirst delta where Black vs White becomes non-significant\n")
print(tipping_p_nonsig)

cat("\nFirst delta where 95% CI includes 1\n")
print(tipping_cross_null)

cat("\nFirst delta where point estimate OR <= 1\n")
print(tipping_or_le1)

cat("\nWarnings from this session, if any:\n")
print(warnings())


# Pooled main model: Black vs White
# > print(extract_or_wald(pooled_main_model, "final_raceBlack", "Black vs White"))
# # A tibble: 1 × 6
# term            contrast       estimate conf.low conf.high p.value
# <chr>           <chr>             <dbl>    <dbl>     <dbl>   <dbl>
#   1 final_raceBlack Black vs White     2.13     1.22      3.69 0.00748
# > cat("\nInteraction likelihood ratio test\n")
# 
# Interaction likelihood ratio test
# > print(interaction_lrt)
# Analysis of Deviance Table
# 
# Model 1: clindamycin_dose_gt_standard ~ final_race + age + sex + institution + 
#   encounter_year + primary_proc_category
# Model 2: clindamycin_dose_gt_standard ~ final_race * institution + age + 
#   sex + encounter_year + primary_proc_category
# Resid. Df Resid. Dev Df Deviance Pr(>Chi)
# 1       939     560.79                     
# 2       923     545.31 16   15.473   0.4903
# > cat("\nSite-specific Black vs White estimates\n")
# 
# Site-specific Black vs White estimates
# > print(site_results)
# # A tibble: 5 × 10
# institution term            estimate conf.low conf.high p.value     n events converged note                   
# <chr>       <chr>              <dbl>    <dbl>     <dbl>   <dbl> <int>  <int> <lgl>     <chr>                  
#   1 SITE_1      final_raceBlack  4.66e-9    0        Inf    0.998     109      3 TRUE      NA                     
# 2 SITE_2      final_raceBlack  1.39e-9    0        Inf    1.000      90      5 FALSE     Model did not fully co…
# 3 SITE_3      final_raceBlack  4.06e+0    1.10      15.0  0.0358    146     50 TRUE      NA                     
# 4 SITE_4      final_raceBlack  1.50e+1    2.05     110.   0.00768   390      7 TRUE      NA                     
# 5 SITE_5      final_raceBlack  2.01e+0    0.899      4.49 0.0891    227     73 TRUE      NA                     
# > cat("\nFirst delta where Black vs White becomes non-significant\n")
# 
# First delta where Black vs White becomes non-significant
# > print(tipping_p_nonsig)
# # A tibble: 1 × 9
# beta    se    or conf.low conf.high p.value    df     m delta
# <dbl> <dbl> <dbl>    <dbl>     <dbl>   <dbl> <dbl> <int> <dbl>
#   1 0.485 0.273  1.62    0.951      2.77  0.0766  286.    20     0
# > cat("\nFirst delta where 95% CI includes 1\n")
# 
# First delta where 95% CI includes 1
# > print(tipping_cross_null)
# # A tibble: 1 × 9
# beta    se    or conf.low conf.high p.value    df     m delta
# <dbl> <dbl> <dbl>    <dbl>     <dbl>   <dbl> <dbl> <int> <dbl>
#   1 0.485 0.273  1.62    0.951      2.77  0.0766  286.    20     0
# > cat("\nFirst delta where point estimate OR <= 1\n")
# 
# First delta where point estimate OR <= 1
# > print(tipping_or_le1)
# # A tibble: 0 × 9
# # ℹ 9 variables: beta <dbl>, se <dbl>, or <dbl>, conf.low <dbl>, conf.high <dbl>, p.value <dbl>, df <dbl>,
# #   m <int>, delta <dbl>
# > cat("\nWarnings from this session, if any:\n")