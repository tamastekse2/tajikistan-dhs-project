# ==================================================================
# 02_descriptives_tajikistan_dhs.r
# Descriptive analysis of Tajikistan DHS IR data (2012, 2017, 2023)
# Structure: all computations first, all output printed at the end
# All means and shares use DHS survey weights (weighted.mean)
# Counts (n_distinct) are unweighted sample counts
# ==================================================================

# ==================================================================
# SECTION 1: PACKAGES
# ==================================================================
required_packages <- c("tidyverse", "dplyr", "stringr", "scales", "tidyr", "here", "readr")
invisible(lapply(required_packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}))
library(dplyr)
# ==================================================================
# SECTION 2: PATHS AND DATA LOADING
# ==================================================================
base_path <- here::here("Outputs")

read_wave_data <- function(year, base_path) {
  # Priority 1: year-specific file if present.
  year_file <- file.path(base_path, sprintf("tj_dhs_ir_%s.csv", year))
  if (file.exists(year_file)) {
    return(readr::read_csv(year_file, show_col_types = FALSE) %>% mutate(survey_wave = as.character(year)))
  }

  # Priority 2: common pooled file, then filter by survey_round/survey_year.
  full_file <- file.path(base_path, "tj_dhs_ir_all_waves_2012_2017_2023.csv")
  if (!file.exists(full_file)) {
    full_file <- file.path(base_path, "tj_dhs_ir_all_2012_2017_2023.csv")
  }
  if (!file.exists(full_file)) {
    stop(sprintf(
      "Could not find '%s', '%s', or '%s'.",
      year_file,
      file.path(base_path, "tj_dhs_ir_all_waves_2012_2017_2023.csv"),
      file.path(base_path, "tj_dhs_ir_all_2012_2017_2023.csv")
    ))
  }

  df_all <- readr::read_csv(full_file, show_col_types = FALSE)
  df_year <- df_all %>%
    filter(
      (!is.na(survey_round) & as.character(survey_round) == as.character(year)) |
        (!is.na(survey_year) & as.character(survey_year) == as.character(year))
    ) %>%
    mutate(survey_wave = as.character(year))

  if (nrow(df_year) == 0) {
    stop(sprintf("No rows found for year %s in %s", year, full_file))
  }

  df_year
}

dhs_2012 <- read_wave_data(2012, base_path)
dhs_2017 <- read_wave_data(2017, base_path)
dhs_2023 <- read_wave_data(2023, base_path)

dhs_all_waves <- bind_rows(dhs_2012, dhs_2017, dhs_2023)

# ==================================================================
# SECTION 3: HELPERS
# ==================================================================
wt_quantile <- function(x, w, prob = 0.5) {
  keep <- !is.na(x) & !is.na(w) & is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]
  w <- w[keep]

  if (length(x) == 0) return(NA_real_)

  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cumw <- cumsum(w) / sum(w)
  x[which.min(abs(cumw - prob))]
}

wt_sd <- function(x, w) {
  keep <- !is.na(x) & !is.na(w) & is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]
  w <- w[keep]

  if (length(x) < 2) return(NA_real_)

  xbar <- weighted.mean(x, w = w)
  sqrt(weighted.mean((x - xbar)^2, w = w))
}

get_cohort_order <- function(df) {
  df %>%
    filter(!is.na(birth_cohort_5y), birth_cohort_5y != "") %>%
    distinct(birth_cohort_5y) %>%
    mutate(cohort_start = as.integer(stringr::str_extract(birth_cohort_5y, "^\\d{4}"))) %>%
    arrange(cohort_start) %>%
    pull(birth_cohort_5y)
}

apply_cohort_order <- function(df, cohort_order) {
  df %>%
    mutate(birth_cohort_5y = factor(birth_cohort_5y, levels = cohort_order)) %>%
    arrange(birth_cohort_5y)
}

calc_age_summary <- function(df, age_var, age_cutoff = 35, group_vars = c("birth_cohort_5y")) {
  group_syms <- rlang::syms(group_vars)

  out <- df %>%
    filter(
      age > age_cutoff,
      !is.na(birth_cohort_5y), birth_cohort_5y != "",
      !is.na(.data[[age_var]]), is.finite(.data[[age_var]]), .data[[age_var]] > 0,
      !is.na(weight), weight > 0
    ) %>%
    group_by(!!!group_syms) %>%
    summarise(
      n_women = n_distinct(woman_id, na.rm = TRUE),
      w_avg = round(weighted.mean(.data[[age_var]], w = weight, na.rm = TRUE), 2),
      w_sd = round(wt_sd(.data[[age_var]], weight), 2),
      .groups = "drop"
    )

  if (age_var == "age_first_marriage") {
    out <- out %>% rename(w_avg_age_marriage = w_avg, w_sd_age_marriage = w_sd)
  }
  if (age_var == "age_first_birth") {
    out <- out %>% rename(w_avg_age_birth = w_avg, w_sd_age_birth = w_sd)
  }

  out
}

calc_threshold_share <- function(df, var, thresholds, age_cutoff = NULL, group_vars = c("birth_cohort_5y"), prefix) {
  group_syms <- rlang::syms(group_vars)

  out <- df
  if (!is.null(age_cutoff)) {
    out <- out %>% filter(age > age_cutoff)
  }

  out <- out %>%
    filter(
      !is.na(birth_cohort_5y), birth_cohort_5y != "",
      !is.na(weight), weight > 0
    )

  for (th in thresholds) {
    new_name <- paste0(prefix, "_le", th)
    out[[new_name]] <- as.integer(!is.na(out[[var]]) & is.finite(out[[var]]) & out[[var]] <= th)
  }

  agg_exprs <- list(n_women = rlang::expr(n_distinct(woman_id, na.rm = TRUE)))
  for (th in thresholds) {
    src <- paste0(prefix, "_le", th)
    dst <- paste0("w_pct_", prefix, "_le", th)
    agg_exprs[[dst]] <- rlang::expr(round(100 * weighted.mean(.data[[!!src]], w = weight, na.rm = TRUE), 1))
  }

  out %>% group_by(!!!group_syms) %>% summarise(!!!agg_exprs, .groups = "drop")
}

calc_gap_summary <- function(df, age_cutoff = NULL, group_vars = c("birth_cohort_5y"), early_marriage_only = FALSE) {
  group_syms <- rlang::syms(group_vars)

  out <- df
  if (!is.null(age_cutoff)) out <- out %>% filter(age > age_cutoff)

  out <- out %>%
    filter(
      !is.na(birth_cohort_5y), birth_cohort_5y != "",
      !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage > 0,
      !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
      !is.na(weight), weight > 0
    )

  if (early_marriage_only) out <- out %>% filter(age_first_marriage < 18)

  out %>%
    mutate(gap = age_first_birth - age_first_marriage) %>%
    group_by(!!!group_syms) %>%
    summarise(
      n_women = n_distinct(woman_id, na.rm = TRUE),
      w_avg_gap_yrs = round(weighted.mean(gap, w = weight, na.rm = TRUE), 2),
      w_median_gap_yrs = round(wt_quantile(gap, w = weight, prob = 0.5), 2),
      w_sd_gap_yrs = round(wt_sd(gap, weight), 2),
      w_pct_birth_within_1yr = round(100 * weighted.mean(gap <= 1, w = weight, na.rm = TRUE), 1),
      w_pct_birth_within_2yrs = round(100 * weighted.mean(gap <= 2, w = weight, na.rm = TRUE), 1),
      w_pct_birth_before_marriage = round(100 * weighted.mean(gap <= 0, w = weight, na.rm = TRUE), 1),
      .groups = "drop"
    )
}

# ==================================================================
# SECTION 4: WAVE-LEVEL COMPUTATIONS
# ==================================================================
compute_wave <- function(df, wave_label) {
  n_women <- df %>% pull(woman_id) %>% n_distinct()

  dist_cohort <- df %>%
    filter(!is.na(birth_cohort_5y), birth_cohort_5y != "") %>%
    group_by(birth_cohort_5y) %>%
    summarise(
      n = n_distinct(woman_id, na.rm = TRUE),
      pct = round(n_distinct(woman_id, na.rm = TRUE) / n_women * 100, 1),
      .groups = "drop"
    ) %>%
    arrange(birth_cohort_5y)

  n_missing_cohort <- df %>%
    filter(is.na(birth_cohort_5y) | birth_cohort_5y == "") %>%
    pull(woman_id) %>%
    n_distinct()
  pct_missing_cohort <- round(n_missing_cohort / n_women * 100, 1)

  avg_marriage <- df %>%
    filter(
      !is.na(birth_cohort_5y), birth_cohort_5y != "",
      !is.na(age_first_marriage), is.finite(age_first_marriage),
      age_first_marriage > 0,
      !is.na(weight), weight > 0
    ) %>%
    group_by(birth_cohort_5y) %>%
    summarise(
      n_ever_married = n_distinct(woman_id, na.rm = TRUE),
      w_avg_age_marriage = round(weighted.mean(age_first_marriage, w = weight, na.rm = TRUE), 2),
      w_sd_age_marriage = round(wt_sd(age_first_marriage, weight), 2),
      .groups = "drop"
    ) %>%
    arrange(birth_cohort_5y)

  list(
    wave = wave_label,
    n_women = n_women,
    dist_cohort = dist_cohort,
    n_missing_cohort = n_missing_cohort,
    pct_missing_cohort = pct_missing_cohort,
    avg_marriage = avg_marriage
  )
}

res_2012 <- compute_wave(dhs_2012, "2012")
res_2017 <- compute_wave(dhs_2017, "2017")
res_2023 <- compute_wave(dhs_2023, "2023")

# ==================================================================
# SECTION 5: POOLED COMPUTATIONS
# ==================================================================
cohort_order <- get_cohort_order(dhs_all_waves)

n_30plus_pooled <- dhs_all_waves %>%
  filter(age >= 35) %>%
  pull(woman_id) %>%
  n_distinct()

# Z1) Distribution of women by education across all waves
dist_education <- dhs_all_waves %>%
  filter(!is.na(education), education != "") %>%
  mutate(education = factor(education, levels = c("no education", "primary", "secondary", "higher"))) %>%
  group_by(survey_wave, education) %>%
  summarise(n = n_distinct(woman_id, na.rm = TRUE), .groups = "drop") %>%
  group_by(survey_wave) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup() %>%
  arrange(survey_wave, education)

# Z2) Distribution of women by region across all waves
dist_region <- dhs_all_waves %>%
  filter(!is.na(region), region != "") %>%
  group_by(survey_wave, region) %>%
  summarise(n = n_distinct(woman_id, na.rm = TRUE), .groups = "drop") %>%
  group_by(survey_wave) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup() %>%
  arrange(survey_wave, region)

# A) Early marriage before 18 — weighted share
early_marriage_18 <- dhs_all_waves %>%
  filter(age >= 35, !is.na(birth_cohort_5y), birth_cohort_5y != "", !is.na(weight), weight > 0) %>%
  mutate(married_before_18 = as.integer(!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage < 18)) %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_pct_married_before_18 = round(100 * weighted.mean(married_before_18, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  apply_cohort_order(cohort_order)

# B) Early marriage before 18 by birth cohort and wealth quintile (age > 35, pooled)
early_marriage_18_by_wealth <- dhs_all_waves %>%
  filter(age >= 35, !is.na(birth_cohort_5y), birth_cohort_5y != "", !is.na(weight), weight > 0, 
         !is.na(wealth_quintile), wealth_quintile != "") %>%
  mutate(married_before_18 = as.integer(!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage < 18)) %>%
  group_by(birth_cohort_5y, wealth_quintile) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_pct_married_before_18 = round(100 * weighted.mean(married_before_18, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  arrange(birth_cohort_5y, wealth_quintile)

# Z3) Distribution of women > 35 by birth cohort and wealth (3 categories: poor/middle/rich)
dist_cohort_wealth3 <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(wealth_quintile), wealth_quintile != ""
  ) %>%
  mutate(
    wealth_3cat = dplyr::case_when(
      wealth_quintile %in% c("poorest", "poorer") ~ "poor",
      wealth_quintile == "middle"                  ~ "middle",
      wealth_quintile %in% c("richer", "richest")  ~ "rich"
    ),
    wealth_3cat = factor(wealth_3cat, levels = c("poor", "middle", "rich"))
  ) %>%
  filter(!is.na(wealth_3cat)) %>%
  group_by(birth_cohort_5y, wealth_3cat) %>%
  summarise(n_women = n_distinct(woman_id, na.rm = TRUE), .groups = "drop") %>%
  group_by(birth_cohort_5y) %>%
  mutate(pct_within_cohort = round(100 * n_women / sum(n_women), 1)) %>%
  ungroup() %>%
  arrange(birth_cohort_5y, wealth_3cat)

# N) Children ever born — weighted avg and distribution by cohort (age > 35, pooled)
children_by_cohort <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(children_ever_born), is.finite(children_ever_born),
    !is.na(weight), weight > 0
  ) %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_children = round(weighted.mean(children_ever_born, w = weight, na.rm = TRUE), 2),
    w_median_children = round(wt_quantile(children_ever_born, w = weight, prob = 0.5), 1),
    w_sd_children = round(wt_sd(children_ever_born, weight), 2),
    w_pct_0_children = round(100 * weighted.mean(children_ever_born == 0, w = weight, na.rm = TRUE), 1),
    w_pct_1to2_children = round(100 * weighted.mean(children_ever_born %in% 1:2, w = weight, na.rm = TRUE), 1),
    w_pct_3to4_children = round(100 * weighted.mean(children_ever_born %in% 3:4, w = weight, na.rm = TRUE), 1),
    w_pct_5plus_children = round(100 * weighted.mean(children_ever_born >= 5, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  apply_cohort_order(cohort_order)

children_by_cohort_edu <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(education), education %in% c("secondary", "higher"),
    !is.na(children_ever_born), is.finite(children_ever_born),
    !is.na(weight), weight > 0
  ) %>%
  group_by(birth_cohort_5y, education) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_children = round(weighted.mean(children_ever_born, w = weight, na.rm = TRUE), 2),
    .groups = "drop"
  ) %>%
  arrange(birth_cohort_5y, education)

children_by_cohort_res <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(residence), residence %in% c("rural", "urban"),
    !is.na(children_ever_born), is.finite(children_ever_born),
    !is.na(weight), weight > 0
  ) %>%
  group_by(birth_cohort_5y, residence) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_children = round(weighted.mean(children_ever_born, w = weight, na.rm = TRUE), 2),
    .groups = "drop"
  ) %>%
  arrange(birth_cohort_5y, residence)

children_by_cohort_wealth <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(wealth_quintile), wealth_quintile != "",
    !is.na(children_ever_born), is.finite(children_ever_born),
    !is.na(weight), weight > 0
  ) %>%
  group_by(birth_cohort_5y, wealth_quintile) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_children = round(weighted.mean(children_ever_born, w = weight, na.rm = TRUE), 2),
    .groups = "drop"
  ) %>%
  arrange(birth_cohort_5y, wealth_quintile)

# C) Distribution of women > 35 by cohort (counts — unweighted)
dist_30plus_by_wave <- dhs_all_waves %>%
  filter(age >= 35, !is.na(birth_cohort_5y), birth_cohort_5y != "") %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_2012 = sum(survey_wave == "2012"),
    n_2017 = sum(survey_wave == "2017"),
    n_2023 = sum(survey_wave == "2023"),
    n_total = n(),
    .groups = "drop"
  ) %>%
  mutate(pct_total = round(100 * n_total / sum(n_total), 1)) %>%
  apply_cohort_order(cohort_order)

# D) Early childbearing before 20 — weighted share
early_childbearing_20 <- dhs_all_waves %>%
  filter(age >= 35, !is.na(birth_cohort_5y), birth_cohort_5y != "", !is.na(weight), weight > 0) %>%
  mutate(child_before_20 = as.integer(!is.na(age_first_birth) & is.finite(age_first_birth) & age_first_birth < 20)) %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_pct_child_before_20 = round(100 * weighted.mean(child_before_20, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  apply_cohort_order(cohort_order)

w_pct_child_before_20_overall <- dhs_all_waves %>%
  filter(age >= 35, !is.na(weight), weight > 0) %>%
  mutate(child_before_20 = as.integer(!is.na(age_first_birth) & is.finite(age_first_birth) & age_first_birth < 20)) %>%
  summarise(w_pct = round(100 * weighted.mean(child_before_20, w = weight, na.rm = TRUE), 1)) %>%
  pull(w_pct)

early_childbearing_by_wave <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth < 20
  ) %>%
  group_by(birth_cohort_5y, survey_wave) %>%
  summarise(n = n_distinct(woman_id, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = survey_wave, values_from = n, values_fill = 0) %>%
  apply_cohort_order(cohort_order)

# E) Women > 35 in youngest cohort (count — unweighted)
youngest_cohort_label <- tail(cohort_order, 1)
n_youngest_30plus <- dhs_all_waves %>%
  filter(age >= 35, birth_cohort_5y == youngest_cohort_label) %>%
  pull(woman_id) %>%
  n_distinct()

# F) Women married above 25 — weighted share
married_above_25 <- dhs_all_waves %>%
  filter(age >= 35, !is.na(birth_cohort_5y), birth_cohort_5y != "", !is.na(weight), weight > 0) %>%
  mutate(
    ever_married = as.integer(!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage > 0),
    married_above_25 = as.integer(!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage > 25)
  ) %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women_cohort = n_distinct(woman_id, na.rm = TRUE),
    n_married = sum(ever_married, na.rm = TRUE),
    w_pct_married_above_25 = round(100 * weighted.mean(married_above_25, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  mutate(pct_of_total_married = round(100 * n_married / sum(n_married), 1)) %>%
  apply_cohort_order(cohort_order)

# G) Marriage age distribution for cohort 1975-1979 (weighted share within cohort)
marriage_dist_1975 <- dhs_all_waves %>%
  filter(
    age >= 35,
    birth_cohort_5y == "1975-1979",
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(age_first_marriage = as.integer(round(age_first_marriage))) %>%
  group_by(age_first_marriage) %>%
  summarise(
    n = n(),
    sum_weight = sum(weight, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(w_pct = round(100 * sum_weight / sum(sum_weight), 1)) %>%
  select(age_first_marriage, n, w_pct) %>%
  arrange(age_first_marriage)

# H) Cohort with most married women (count — unweighted, ranked)
most_married_cohort <- dhs_all_waves %>%
  filter(
    !is.na(birth_cohort_5y), birth_cohort_5y != "",
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage > 0
  ) %>%
  group_by(birth_cohort_5y) %>%
  summarise(n_married = n_distinct(paste0(survey_wave, "_", woman_id)), .groups = "drop") %>%
  mutate(pct_of_all_married = round(100 * n_married / sum(n_married), 1)) %>%
  arrange(desc(n_married))

# I) Latest age of marriage per cohort + % of cohort at that age (unweighted count)
latest_marriage_by_cohort <- dhs_all_waves %>%
  filter(!is.na(birth_cohort_5y), birth_cohort_5y != "") %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_total_cohort = n_distinct(paste0(survey_wave, "_", woman_id)),
    latest_age_marriage = max(age_first_marriage[!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage > 0], na.rm = TRUE),
    n_at_latest_age = sum(age_first_marriage == max(age_first_marriage[!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage > 0], na.rm = TRUE), na.rm = TRUE),
    pct_of_cohort_at_latest_age = round(100 * n_at_latest_age / n_total_cohort, 1),
    .groups = "drop"
  ) %>%
  apply_cohort_order(cohort_order)

# J) Women > 35, married before 18: weighted gap between marriage and first birth
marriage_birth_gap <- calc_gap_summary(
  df = dhs_all_waves,
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y"),
  early_marriage_only = TRUE
) %>% apply_cohort_order(cohort_order)

marriage_birth_gap_overall <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage < 18,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(gap = age_first_birth - age_first_marriage) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_gap_yrs = round(weighted.mean(gap, w = weight, na.rm = TRUE), 2),
    w_median_gap_yrs = round(wt_quantile(gap, w = weight, prob = 0.5), 2),
    w_sd_gap_yrs = round(wt_sd(gap, weight), 2),
    w_pct_birth_within_1yr = round(100 * weighted.mean(gap <= 1, w = weight, na.rm = TRUE), 1),
    w_pct_birth_within_2yrs = round(100 * weighted.mean(gap <= 2, w = weight, na.rm = TRUE), 1),
    w_pct_birth_before_marriage = round(100 * weighted.mean(gap <= 0, w = weight, na.rm = TRUE), 1)
  )

marriage_birth_gap_edu_sh <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(education), education %in% c("secondary", "higher"),
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage < 18,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(gap = age_first_birth - age_first_marriage) %>%
  group_by(education) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_gap_yrs = round(weighted.mean(gap, w = weight, na.rm = TRUE), 2),
    w_median_gap_yrs = round(wt_quantile(gap, w = weight, prob = 0.5), 2),
    w_sd_gap_yrs = round(wt_sd(gap, weight), 2),
    w_pct_birth_within_1yr = round(100 * weighted.mean(gap <= 1, w = weight, na.rm = TRUE), 1),
    w_pct_birth_within_2yrs = round(100 * weighted.mean(gap <= 2, w = weight, na.rm = TRUE), 1),
    w_pct_birth_before_marriage = round(100 * weighted.mean(gap <= 0, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  )

marriage_birth_gap_residence <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(residence), residence %in% c("rural", "urban"),
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage < 18,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(gap = age_first_birth - age_first_marriage) %>%
  group_by(residence) %>%
  summarise(
    n_women = n_distinct(woman_id, na.rm = TRUE),
    w_avg_gap_yrs = round(weighted.mean(gap, w = weight, na.rm = TRUE), 2),
    w_median_gap_yrs = round(wt_quantile(gap, w = weight, prob = 0.5), 2),
    w_sd_gap_yrs = round(wt_sd(gap, weight), 2),
    w_pct_birth_within_1yr = round(100 * weighted.mean(gap <= 1, w = weight, na.rm = TRUE), 1),
    w_pct_birth_within_2yrs = round(100 * weighted.mean(gap <= 2, w = weight, na.rm = TRUE), 1),
    w_pct_birth_before_marriage = round(100 * weighted.mean(gap <= 0, w = weight, na.rm = TRUE), 1),
    .groups = "drop"
  )

# ==================================================================
# SECTION 6: 2017 WAVE ONLY COMPUTATIONS
# ==================================================================
cohort_order_2017 <- get_cohort_order(dhs_2017)
edu_order <- c("no education", "primary", "secondary", "higher")

# 2017-K1) Weighted avg age at first marriage by cohort — women > 35
avg_marriage_2017_35plus <- calc_age_summary(
  df = dhs_2017,
  age_var = "age_first_marriage",
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y")
) %>% apply_cohort_order(cohort_order_2017)

# 2017-K1 by education
avg_marriage_2017_35plus_edu <- calc_age_summary(
  df = dhs_2017 %>% mutate(education = factor(education, levels = edu_order)),
  age_var = "age_first_marriage",
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y", "education")
) %>% apply_cohort_order(cohort_order_2017)

# 2017-K1 by residence
avg_marriage_2017_35plus_res <- calc_age_summary(
  df = dhs_2017,
  age_var = "age_first_marriage",
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y", "residence")
) %>% apply_cohort_order(cohort_order_2017)

# 2017-K2) Weighted % married <= 18, <= 20, <= 22 by cohort — all respondent ages
pct_married_early_2017 <- calc_threshold_share(
  df = dhs_2017,
  var = "age_first_marriage",
  thresholds = c(18, 20, 22),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y"),
  prefix = "married"
) %>% apply_cohort_order(cohort_order_2017)

# 2017-K2 by education
pct_married_early_2017_edu <- calc_threshold_share(
  df = dhs_2017 %>% mutate(education = factor(education, levels = edu_order)),
  var = "age_first_marriage",
  thresholds = c(18, 20, 22),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y", "education"),
  prefix = "married"
) %>% apply_cohort_order(cohort_order_2017)

# 2017-K2 by residence
pct_married_early_2017_res <- calc_threshold_share(
  df = dhs_2017,
  var = "age_first_marriage",
  thresholds = c(18, 20, 22),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y", "residence"),
  prefix = "married"
) %>% apply_cohort_order(cohort_order_2017)

# 2017-L1) Weighted avg age at first birth by cohort — women > 35
avg_birth_2017_35plus <- calc_age_summary(
  df = dhs_2017,
  age_var = "age_first_birth",
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y")
) %>% apply_cohort_order(cohort_order_2017)

# 2017-L1 by education
avg_birth_2017_35plus_edu <- calc_age_summary(
  df = dhs_2017 %>% mutate(education = factor(education, levels = edu_order)),
  age_var = "age_first_birth",
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y", "education")
) %>% apply_cohort_order(cohort_order_2017)

# 2017-L1 by residence
avg_birth_2017_35plus_res <- calc_age_summary(
  df = dhs_2017,
  age_var = "age_first_birth",
  age_cutoff = 35,
  group_vars = c("birth_cohort_5y", "residence")
) %>% apply_cohort_order(cohort_order_2017)

# 2017-L2) Weighted % with first birth at <= 18, <= 20, <= 22 — all respondent ages
pct_birth_early_2017 <- calc_threshold_share(
  df = dhs_2017,
  var = "age_first_birth",
  thresholds = c(18, 20, 22),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y"),
  prefix = "birth"
) %>% apply_cohort_order(cohort_order_2017)

# 2017-L2 by education
pct_birth_early_2017_edu <- calc_threshold_share(
  df = dhs_2017 %>% mutate(education = factor(education, levels = edu_order)),
  var = "age_first_birth",
  thresholds = c(18, 20, 22),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y", "education"),
  prefix = "birth"
) %>% apply_cohort_order(cohort_order_2017)

# 2017-L2 by residence
pct_birth_early_2017_res <- calc_threshold_share(
  df = dhs_2017,
  var = "age_first_birth",
  thresholds = c(18, 20, 22),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y", "residence"),
  prefix = "birth"
) %>% apply_cohort_order(cohort_order_2017)

# 2017-M1) Weighted avg gap (years) from marriage to first birth — all women with both events
gap_marriage_birth_2017 <- calc_gap_summary(
  df = dhs_2017,
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y"),
  early_marriage_only = FALSE
) %>% apply_cohort_order(cohort_order_2017)

# 2017-M1 by education
gap_marriage_birth_2017_edu <- calc_gap_summary(
  df = dhs_2017 %>% mutate(education = factor(education, levels = edu_order)),
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y", "education"),
  early_marriage_only = FALSE
) %>% apply_cohort_order(cohort_order_2017)

# 2017-M1 by residence
gap_marriage_birth_2017_res <- calc_gap_summary(
  df = dhs_2017,
  age_cutoff = NULL,
  group_vars = c("birth_cohort_5y", "residence"),
  early_marriage_only = FALSE
) %>% apply_cohort_order(cohort_order_2017)

# ==================================================================
# SECTION 7: PRINT ALL RESULTS
# Keep naming/categorization convention unchanged.
# ==================================================================
sep <- "####################################################################\n"
sep2 <- "--------------------------------------------------------------------\n"

print_with_vars <- function(x) {
  df <- as.data.frame(x)
  cat("     Variables: ", paste(names(df), collapse = ", "), "\n", sep = "")
  print(df)
}

print_wave <- function(res) {
  cat("\n", sep, sep = "")
  cat(sprintf("  WAVE: %s\n", res$wave))
  cat(sep, "\n", sep = "")
  cat(sprintf("  1) Total unique women surveyed: %d\n\n", res$n_women))
  cat("  2) Distribution by birth cohort (unweighted counts):\n")
  print_with_vars(res$dist_cohort)
  cat(sprintf("\n  3) Missing cohort values: %d women (%.1f%%)\n\n", res$n_missing_cohort, res$pct_missing_cohort))
  cat("  4) Weighted average age at first marriage by cohort (ever-married only):\n")
  print_with_vars(res$avg_marriage)
  cat("\n")
}

print_wave(res_2012)
print_wave(res_2017)
print_wave(res_2023)

cat("\n", sep, sep = "")
cat("  POOLED ANALYSIS (ALL WAVES)\n")
cat("  Note: w_ prefix = weighted estimate; n_ = unweighted sample count\n")
cat(sep, "\n", sep = "")
cat(sprintf("  Total women > 35 (unweighted count, pooled): %d\n\n", n_30plus_pooled))

cat(sep2)
cat("  Z1) Distribution of women by education level — all waves (unweighted counts):\n")
cat(sep2)
print_with_vars(dist_education)

cat("\n", sep2, sep = "")
cat("  Z2) Distribution of women by region — all waves (unweighted counts):\n")
cat(sep2)
print_with_vars(dist_region)

cat("\n", sep2, sep = "")
cat("  Z3) Distribution of women > 35 by cohort and wealth group (poor/middle/rich):\n")
cat("      Columns: n_women (unweighted count), pct_within_cohort (% of that cohort in each group)\n")
cat(sep2)
print_with_vars(dist_cohort_wealth3)

cat("\n", sep2, sep = "")
cat("  A) Weighted share married before 18 — women > 35 by cohort:\n")
cat(sep2)
print_with_vars(early_marriage_18)

cat("\n", sep2, sep = "")
cat("  B) Weighted share married before 18 — women > 35 by cohort and wealth quintile:\n")
cat(sep2)
print_with_vars(early_marriage_18_by_wealth)

cat("\n", sep2, sep = "")
cat("  C) Distribution of women > 35 by cohort across all waves (unweighted counts):\n")
cat(sep2)
print_with_vars(dist_30plus_by_wave)

cat("\n", sep2, sep = "")
cat("  D) Weighted share with first birth before 20 — women > 35 by cohort:\n")
cat(sep2)
print_with_vars(early_childbearing_20)
cat(sprintf("     Overall (weighted): %.1f%%\n", w_pct_child_before_20_overall))

cat("     By wave breakdown (unweighted counts):\n")
print_with_vars(early_childbearing_by_wave)

cat("\n", sep2, sep = "")
cat(sprintf("  E) Women > 35 in youngest cohort (%s): %d women (unweighted)\n", youngest_cohort_label, n_youngest_30plus))

cat("\n", sep2, sep = "")
cat("  F) Weighted share married above 25 — women > 35 by cohort:\n")
cat(sep2)
print_with_vars(married_above_25)

cat("\n", sep2, sep = "")
cat("  H) Cohort with most married women (ranked by unweighted count):\n")
cat(sep2)
print_with_vars(most_married_cohort)

cat("\n", sep2, sep = "")
cat("  I) Latest age of marriage per cohort + % of cohort at that age (unweighted):\n")
cat(sep2)
print_with_vars(latest_marriage_by_cohort)

cat("\n", sep2, sep = "")
cat("  J) Women > 35, married before 18: weighted gap (years) marriage to first birth\n")
cat("     Positive = first birth after marriage | Zero/negative = premarital/same-age birth\n")
cat(sep2)
cat("     Overall (weighted):\n")
print_with_vars(marriage_birth_gap_overall)
cat("\n     By birth cohort (weighted):\n")
print_with_vars(marriage_birth_gap)
cat("\n     By education (secondary/higher, weighted):\n")
print_with_vars(marriage_birth_gap_edu_sh)
cat("\n     By residence (rural/urban, weighted):\n")
print_with_vars(marriage_birth_gap_residence)

cat("\n", sep2, sep = "")
cat("  N) Children ever born — women > 35 by cohort (weighted avg, pooled):\n")
cat(sep2)
print_with_vars(children_by_cohort)
cat("\n     By education (secondary/higher):\n")
print_with_vars(children_by_cohort_edu)
cat("\n     By residence (rural/urban):\n")
print_with_vars(children_by_cohort_res)
cat("\n     By wealth quintile:\n")
print_with_vars(children_by_cohort_wealth)

cat("\n", sep, "\n", sep = "")

cat("\n", sep, sep = "")
cat("  2017 WAVE ONLY\n")
cat(sep, "\n", sep = "")

cat(sep2)
cat("  K1) Weighted avg age at first marriage by cohort — women > 35 (2017):\n")
cat(sep2)
print_with_vars(avg_marriage_2017_35plus)
cat("\n     By education level:\n")
print_with_vars(avg_marriage_2017_35plus_edu)
cat("\n     By residence (rural/urban):\n")
print_with_vars(avg_marriage_2017_35plus_res)

cat("\n", sep2, sep = "")
cat("  K2) Weighted % married at age <= 18, <= 20 and <= 22 by cohort — all respondent ages (2017):\n")
cat(sep2)
print_with_vars(pct_married_early_2017)
cat("\n     By education level:\n")
print_with_vars(pct_married_early_2017_edu)
cat("\n     By residence (rural/urban):\n")
print_with_vars(pct_married_early_2017_res)

cat("\n", sep2, sep = "")
cat("  L1) Weighted avg age at first birth by cohort — women > 35 (2017):\n")
cat(sep2)
print_with_vars(avg_birth_2017_35plus)
cat("\n     By education level:\n")
print_with_vars(avg_birth_2017_35plus_edu)
cat("\n     By residence (rural/urban):\n")
print_with_vars(avg_birth_2017_35plus_res)

cat("\n", sep2, sep = "")
cat("  L2) Weighted % with first birth at age <= 18, <= 20 and <= 22 by cohort — all respondent ages (2017):\n")
cat(sep2)
print_with_vars(pct_birth_early_2017)
cat("\n     By education level:\n")
print_with_vars(pct_birth_early_2017_edu)
cat("\n     By residence (rural/urban):\n")
print_with_vars(pct_birth_early_2017_res)

cat("\n", sep2, sep = "")
cat("  M1) Weighted avg gap (years) from marriage to first birth by cohort — all respondent ages (2017):\n")
cat("      Positive = first birth after marriage | Zero/negative = premarital/same-age birth\n")
cat(sep2)
print_with_vars(gap_marriage_birth_2017)
cat("\n     By education level:\n")
print_with_vars(gap_marriage_birth_2017_edu)
cat("\n     By residence (rural/urban):\n")
print_with_vars(gap_marriage_birth_2017_res)

cat("\n", sep, "\n", sep = "")

# ==================================================================
# SECTION 8: FIGURES (SAVED TO OUTPUTS)
# ==================================================================
save_plot_png_16x9 <- function(filename, plot_obj, dpi = 300) {
  ggsave(
    filename = file.path(base_path, filename),
    plot = plot_obj,
    width = 16,
    height = 9,
    units = "in",
    dpi = dpi
  )
}

plot_theme <- theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom"
  )

cohort_window_all_waves <- c(
  "1960-1964",
  "1965-1969",
  "1970-1974",
  "1975-1979",
  "1980-1984",
  "1985-1989"
)

cohort_window_2017 <- c(
  "1965-1969",
  "1970-1974",
  "1975-1979",
  "1980-1984"
)

# Figure 1: Pooled cohort trends (women > 35)
fig1_data <- early_marriage_18 %>%
  select(birth_cohort_5y, w_pct_married_before_18) %>%
  inner_join(
    early_childbearing_20 %>% select(birth_cohort_5y, w_pct_child_before_20),
    by = "birth_cohort_5y"
  ) %>%
  mutate(birth_cohort_5y = as.character(birth_cohort_5y)) %>%
  pivot_longer(
    cols = c(w_pct_married_before_18, w_pct_child_before_20),
    names_to = "indicator",
    values_to = "pct"
  ) %>%
  mutate(
    birth_cohort_5y = factor(birth_cohort_5y, levels = cohort_window_all_waves),
    indicator = recode(
      indicator,
      w_pct_married_before_18 = "Married before 18",
      w_pct_child_before_20 = "First birth before 20"
    )
  )

p_fig1 <- ggplot(fig1_data, aes(x = birth_cohort_5y, y = pct, color = indicator, group = indicator)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(scale = 1, accuracy = 1)) +
  labs(
    title = "Figure 1. Early Marriage and Early First Birth by Birth Cohort",
    subtitle = "Pooled DHS waves, women older than 35",
    x = "Birth cohort (5-year groups)",
    y = "Weighted share",
    color = NULL
  ) +
  plot_theme

save_plot_png_16x9("fig1_family_formation_by_cohort.png", p_fig1)

# Figure 2: Early marriage <=18 by cohort and education (2017)
fig2_data <- dhs_2017 %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_2017,
    !is.na(education), education %in% c("secondary", "higher"),
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    married_le18 = as.integer(!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage <= 18)
  ) %>%
  group_by(birth_cohort_5y, education) %>%
  summarise(
    w_pct_married_le18 = 100 * weighted.mean(married_le18, w = weight, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_2017))

p_fig2 <- fig2_data %>%
  ggplot(aes(x = birth_cohort_5y, y = w_pct_married_le18, color = education, group = education)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(scale = 1, accuracy = 1)) +
  labs(
    title = "Figure 2. Early Marriage (<=18) by Cohort and Education (2017)",
    x = "Birth cohort (5-year groups)",
    y = "Weighted share",
    color = "Education"
  ) +
  plot_theme

save_plot_png_16x9("fig2_early_marriage_education_2017.png", p_fig2)

# Figure 3: Early first birth <=20 by cohort and education (2017)
fig3_data <- dhs_2017 %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_2017,
    !is.na(education), education %in% c("secondary", "higher"),
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    birth_le20 = as.integer(!is.na(age_first_birth) & is.finite(age_first_birth) & age_first_birth <= 20)
  ) %>%
  group_by(birth_cohort_5y, education) %>%
  summarise(
    w_pct_birth_le20 = 100 * weighted.mean(birth_le20, w = weight, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_2017))

p_fig3 <- fig3_data %>%
  ggplot(aes(x = birth_cohort_5y, y = w_pct_birth_le20, color = education, group = education)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(scale = 1, accuracy = 1)) +
  labs(
    title = "Figure 3. Early First Birth (<=20) by Cohort and Education (2017)",
    x = "Birth cohort (5-year groups)",
    y = "Weighted share",
    color = "Education"
  ) +
  plot_theme

save_plot_png_16x9("fig3_early_birth_education_2017.png", p_fig3)

# Figure 4: Marriage-to-first-birth interval by cohort (2017)
fig4_data <- dhs_2017 %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_2017,
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage > 0,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    gap_yrs = age_first_birth - age_first_marriage,
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_2017)
  ) %>%
  group_by(birth_cohort_5y) %>%
  summarise(w_avg_gap_yrs = weighted.mean(gap_yrs, w = weight, na.rm = TRUE), .groups = "drop")

p_fig4 <- fig4_data %>%
  ggplot(aes(x = birth_cohort_5y, y = w_avg_gap_yrs, group = 1)) +
  geom_line(linewidth = 1.1, color = "#2171b5") +
  geom_point(size = 2.5, color = "#cb181d") +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 4. Marriage-to-First-Birth Interval by Cohort (2017)",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average gap (years)"
  ) +
  plot_theme

save_plot_png_16x9("fig4_marriage_birth_gap_2017.png", p_fig4)

# Figure 4b: Marriage-to-first-birth interval by cohort (all waves)
if (!exists("cohort_window_all_waves")) {
  cohort_window_all_waves <- c(
    "1960-1964",
    "1965-1969",
    "1970-1974",
    "1975-1979",
    "1980-1984",
    "1985-1989"
  )
}

fig4b_data <- marriage_birth_gap %>%
  filter(as.character(birth_cohort_5y) %in% cohort_window_all_waves) %>%
  transmute(
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves),
    w_avg_gap_yrs = w_avg_gap_yrs
  )

p_fig4b <- fig4b_data %>%
  ggplot(aes(x = birth_cohort_5y, y = w_avg_gap_yrs, group = 1)) +
  geom_line(linewidth = 1.1, color = "#2171b5") +
  geom_point(size = 2.5, color = "#cb181d") +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 4b. Marriage-to-First-Birth Interval by Cohort (All Waves)",
    subtitle = "Pooled DHS waves, women older than 35 and married before 18",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average gap (years)"
  ) +
  plot_theme

save_plot_png_16x9("fig4b_marriage_birth_gap_all_waves.png", p_fig4b)

# Figure 5: Early marriage <=18 by cohort and residence (2017)
fig5_data <- dhs_2017 %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_2017,
    !is.na(residence), residence %in% c("rural", "urban"),
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    married_le18 = as.integer(!is.na(age_first_marriage) & is.finite(age_first_marriage) & age_first_marriage <= 18),
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_2017)
  ) %>%
  group_by(birth_cohort_5y, residence) %>%
  summarise(w_pct_married_le18 = 100 * weighted.mean(married_le18, w = weight, na.rm = TRUE), .groups = "drop")

p_fig5 <- ggplot(fig5_data, aes(x = birth_cohort_5y, y = w_pct_married_le18, color = residence, group = residence)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(scale = 1, accuracy = 1)) +
  labs(
    title = "Figure 5. Early Marriage (<=18) by Cohort and Residence (2017)",
    x = "Birth cohort (5-year groups)",
    y = "Weighted share",
    color = "Residence"
  ) +
  plot_theme

save_plot_png_16x9("fig5_early_marriage_residence_2017.png", p_fig5)

# Figure 6: Marriage-to-first-birth interval by cohort and education (2017)
fig6_data <- dhs_2017 %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_2017,
    !is.na(education), education %in% c("secondary", "higher"),
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage > 0,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    gap_yrs = age_first_birth - age_first_marriage,
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_2017)
  ) %>%
  group_by(birth_cohort_5y, education) %>%
  summarise(w_avg_gap_yrs = weighted.mean(gap_yrs, w = weight, na.rm = TRUE), .groups = "drop")

p_fig6 <- ggplot(fig6_data, aes(x = birth_cohort_5y, y = w_avg_gap_yrs, color = education, group = education)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 6. Marriage-to-First-Birth Interval by Cohort and Education (2017)",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average gap (years)",
    color = "Education"
  ) +
  plot_theme

save_plot_png_16x9("fig6_marriage_birth_gap_education_2017.png", p_fig6)

# Figure 7: Marriage-to-first-birth interval by cohort and residence (2017)
fig7_data <- dhs_2017 %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_2017,
    !is.na(residence), residence %in% c("rural", "urban"),
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage > 0,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    gap_yrs = age_first_birth - age_first_marriage,
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_2017)
  ) %>%
  group_by(birth_cohort_5y, residence) %>%
  summarise(w_avg_gap_yrs = weighted.mean(gap_yrs, w = weight, na.rm = TRUE), .groups = "drop")

p_fig7 <- ggplot(fig7_data, aes(x = birth_cohort_5y, y = w_avg_gap_yrs, color = residence, group = residence)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 7. Marriage-to-First-Birth Interval by Cohort and Residence (2017)",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average gap (years)",
    color = "Residence"
  ) +
  plot_theme

save_plot_png_16x9("fig7_marriage_birth_gap_residence_2017.png", p_fig7)

# Figure 8: Pooled marriage-to-first-birth gap by cohort and education (secondary/higher)
fig8_data <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_all_waves,
    !is.na(education), education %in% c("secondary", "higher"),
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage < 18,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    gap_yrs = age_first_birth - age_first_marriage,
    education = factor(education, levels = c("secondary", "higher")),
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves)
  ) %>%
  group_by(birth_cohort_5y, education) %>%
  summarise(w_avg_gap_yrs = weighted.mean(gap_yrs, w = weight, na.rm = TRUE), .groups = "drop")

p_fig8 <- ggplot(fig8_data, aes(x = birth_cohort_5y, y = w_avg_gap_yrs, color = education, group = education)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 8. Marriage-to-First-Birth Interval by Cohort and Education",
    subtitle = "All waves, women age >=35 and married before 18",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average gap (years)",
    color = "Education"
  ) +
  plot_theme

save_plot_png_16x9("fig8_marriage_birth_gap_education_all_waves.png", p_fig8)

# Figure 9: Pooled marriage-to-first-birth gap by cohort and residence (rural/urban)
fig9_data <- dhs_all_waves %>%
  filter(
    age >= 35,
    !is.na(birth_cohort_5y), birth_cohort_5y %in% cohort_window_all_waves,
    !is.na(residence), residence %in% c("rural", "urban"),
    !is.na(age_first_marriage), is.finite(age_first_marriage), age_first_marriage < 18,
    !is.na(age_first_birth), is.finite(age_first_birth), age_first_birth > 0,
    !is.na(weight), weight > 0
  ) %>%
  mutate(
    gap_yrs = age_first_birth - age_first_marriage,
    residence = factor(residence, levels = c("rural", "urban")),
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves)
  ) %>%
  group_by(birth_cohort_5y, residence) %>%
  summarise(w_avg_gap_yrs = weighted.mean(gap_yrs, w = weight, na.rm = TRUE), .groups = "drop")

p_fig9 <- ggplot(fig9_data, aes(x = birth_cohort_5y, y = w_avg_gap_yrs, color = residence, group = residence)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 9. Marriage-to-First-Birth Interval by Cohort and Residence",
    subtitle = "All waves, women age >=35 and married before 18",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average gap (years)",
    color = "Residence"
  ) +
  plot_theme

save_plot_png_16x9("fig9_marriage_birth_gap_residence_all_waves.png", p_fig9)

# Figure 10: Pooled early marriage <=18 by cohort and wealth quintile
fig10_data <- early_marriage_18_by_wealth %>%
  mutate(
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves),
    wealth_quintile = factor(
      wealth_quintile,
      levels = c("poorest", "poorer", "middle", "richer", "richest")
    )
  ) %>%
  filter(!is.na(birth_cohort_5y), !is.na(wealth_quintile))

p_fig10 <- ggplot(fig10_data, aes(x = birth_cohort_5y, y = w_pct_married_before_18, color = wealth_quintile, group = wealth_quintile)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(scale = 1, accuracy = 1)) +
  labs(
    title = "Figure 10. Early Marriage (<18) by Cohort and Wealth Quintile",
    subtitle = "All waves, women age >=35",
    x = "Birth cohort (5-year groups)",
    y = "Weighted share",
    color = "Wealth quintile"
  ) +
  plot_theme

save_plot_png_16x9("fig10_early_marriage_wealth_all_waves.png", p_fig10)

# Figure 11: Avg children ever born by cohort and education (pooled, age >=35)
fig11_data <- children_by_cohort_edu %>%
  mutate(
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves),
    education = factor(stringr::str_to_title(education), levels = c("Secondary", "Higher"))
  ) %>%
  filter(!is.na(birth_cohort_5y))

p_fig11 <- ggplot(fig11_data, aes(x = birth_cohort_5y, y = w_avg_children, color = education, group = education)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Figure 11. Average Children Ever Born by Cohort and Education",
    subtitle = "All waves, women age >=35",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average children ever born",
    color = "Education"
  ) +
  plot_theme

save_plot_png_16x9("fig11_children_by_cohort_education.png", p_fig11)

# Figure 12: Avg children ever born by cohort and residence + wealth quintile (pooled, age >=35)
fig12_res_data <- children_by_cohort_res %>%
  mutate(
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves),
    residence = factor(stringr::str_to_title(residence), levels = c("Rural", "Urban"))
  ) %>%
  filter(!is.na(birth_cohort_5y))

fig12_wealth_data <- children_by_cohort_wealth %>%
  mutate(
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves),
    wealth_quintile = factor(wealth_quintile, levels = c("poorest", "poorer", "middle", "richer", "richest"))
  ) %>%
  filter(!is.na(birth_cohort_5y), !is.na(wealth_quintile))

p_fig12a <- ggplot(fig12_res_data, aes(x = birth_cohort_5y, y = w_avg_children, color = residence, group = residence)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Average Children Ever Born by Cohort and Residence",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average",
    color = "Residence"
  ) +
  plot_theme

p_fig12b <- ggplot(fig12_wealth_data, aes(x = birth_cohort_5y, y = w_avg_children, color = wealth_quintile, group = wealth_quintile)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Average Children Ever Born by Cohort and Wealth Quintile",
    x = "Birth cohort (5-year groups)",
    y = "Weighted average",
    color = "Wealth quintile"
  ) +
  plot_theme

if (!requireNamespace("gridExtra", quietly = TRUE)) install.packages("gridExtra", repos = "https://cloud.r-project.org")
library(gridExtra)

p_fig12 <- gridExtra::grid.arrange(p_fig12a, p_fig12b, ncol = 2,
  top = grid::textGrob(
    "Figure 12. Average Children Ever Born by Cohort — Residence and Wealth Splits\nAll waves, women age >=35",
    gp = grid::gpar(fontsize = 14, fontface = "bold")
  )
)

save_plot_png_16x9("fig12_children_by_cohort_residence_wealth.png", p_fig12)

cat("Figures saved in Outputs (PNG, 16:9):\n")
cat(" - fig1_family_formation_by_cohort.png\n")
cat(" - fig2_early_marriage_education_2017.png\n")
cat(" - fig3_early_birth_education_2017.png\n")
cat(" - fig4_marriage_birth_gap_2017.png\n")
cat(" - fig4b_marriage_birth_gap_all_waves.png\n")
cat(" - fig5_early_marriage_residence_2017.png\n")
cat(" - fig6_marriage_birth_gap_education_2017.png\n")
cat(" - fig7_marriage_birth_gap_residence_2017.png\n")
cat(" - fig8_marriage_birth_gap_education_all_waves.png\n")
cat(" - fig9_marriage_birth_gap_residence_all_waves.png\n")
cat(" - fig10_early_marriage_wealth_all_waves.png\n")
cat(" - fig11_children_by_cohort_education.png\n")
cat(" - fig12_children_by_cohort_residence_wealth.png\n")

# Figure 13: Cohort distribution by wealth group (poor / middle / rich) — stacked bar
fig13_data <- dist_cohort_wealth3 %>%
  mutate(
    birth_cohort_5y = factor(as.character(birth_cohort_5y), levels = cohort_window_all_waves)
  ) %>%
  filter(!is.na(birth_cohort_5y))

p_fig13 <- ggplot(fig13_data, aes(x = birth_cohort_5y, y = pct_within_cohort, fill = wealth_3cat)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(
    values = c("poor" = "#d73027", "middle" = "#fee08b", "rich" = "#1a9850"),
    name = "Wealth group"
  ) +
  scale_y_continuous(labels = scales::label_percent(scale = 1, accuracy = 1)) +
  geom_text(
    aes(label = paste0(pct_within_cohort, "%")),
    position = position_stack(vjust = 0.5),
    size = 3.5, color = "white", fontface = "bold"
  ) +
  labs(
    title    = "Figure 13. Wealth Group Distribution by Birth Cohort",
    subtitle = "All waves, women age >=35 | poor = poorest + poorer; rich = richer + richest",
    x        = "Birth cohort (5-year groups)",
    y        = "Share within cohort"
  ) +
  plot_theme +
  theme(legend.position = "bottom")

save_plot_png_16x9("fig13_cohort_wealth3_distribution.png", p_fig13)
cat(" - fig13_cohort_wealth3_distribution.png\n")


