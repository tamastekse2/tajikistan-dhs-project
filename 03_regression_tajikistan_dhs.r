# ==================================================================
# 03_regression_tajikistan_dhs.r
# Survey-weighted LPM regressions — Tajikistan DHS (2012, 2017, 2023)
#
# Dependent variables:
#   (1) early_marriage   : married before age 18 (binary, LPM)
#   (2) early_birth      : first birth before age 20 (binary, LPM)
#   (3) children_ever_born: number of children (continuous, OLS)
#
# Regressors:
#   birth_cohort_5y (categorical, ref = "1960-1964")
#   education_3cat  (primary or less / secondary / higher, ref = primary or less)
#   residence       (rural / urban, ref = rural)
#   region          (categorical, ref = first alphabetical level)
#   wealth_3cat     (poor / middle / rich, ref = poor)
#   decision_making_index   (0-4 scale; note: contemporaneous measure)
#   wife_beating_acceptance_index (0-5 scale; note: contemporaneous measure)
#
# NOTE: decision_making_index and wife_beating_acceptance_index are
#   measured at interview time, not at time of marriage/birth. Including
#   them as regressors for early marriage/birth is descriptive only —
#   no causal interpretation should be drawn.
#
# All models use DHS survey weights + PSU + strata (svyglm, Gaussian).
# Main sample restriction: age >= 20 (cleaner for early first birth <20).
# Robustness checks can raise the cutoff to age >= 25 or age >= 35.
# ==================================================================

# ==================================================================
# SECTION 1: PACKAGES
# ==================================================================
required_packages <- c("tidyverse", "dplyr", "stringr", "here", "readr",
                       "survey", "broom", "ggplot2", "scales")
invisible(lapply(required_packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}))

# modelsummary for formatted regression tables (optional but recommended)
if (!requireNamespace("modelsummary", quietly = TRUE)) {
  install.packages("modelsummary", repos = "https://cloud.r-project.org")
}
library(modelsummary)

# ==================================================================
# SECTION 2: DATA LOADING
# ==================================================================
base_path <- here::here("Outputs")

read_wave_data <- function(year, base_path) {
  year_file <- file.path(base_path, sprintf("tj_dhs_ir_%s.csv", year))
  if (file.exists(year_file)) {
    return(readr::read_csv(year_file, show_col_types = FALSE) %>%
             mutate(survey_wave = as.character(year)))
  }
  full_file <- file.path(base_path, "tj_dhs_ir_all_waves_2012_2017_2023.csv")
  if (!file.exists(full_file)) {
    stop(sprintf("Could not find '%s' or '%s'.", year_file, full_file))
  }
  df_all <- readr::read_csv(full_file, show_col_types = FALSE)
  df_year <- df_all %>%
    filter(
      (!is.na(survey_round) & as.character(survey_round) == as.character(year)) |
        (!is.na(survey_year) & as.character(survey_year) == as.character(year))
    ) %>%
    mutate(survey_wave = as.character(year))
  if (nrow(df_year) == 0) stop(sprintf("No rows for year %s", year))
  df_year
}

dhs_2012 <- read_wave_data(2012, base_path)
dhs_2017 <- read_wave_data(2017, base_path)
dhs_2023 <- read_wave_data(2023, base_path)
dhs_all_waves <- bind_rows(dhs_2012, dhs_2017, dhs_2023)

# ==================================================================
# SECTION 3: VARIABLE RECODING
# ==================================================================

# Education: collapse to 3 ordered categories
recode_edu3 <- function(x) {
  dplyr::case_when(
    x %in% c("no education", "primary") ~ "primary or less",
    x == "secondary"                    ~ "secondary",
    x == "higher"                       ~ "higher",
    TRUE                                ~ NA_character_
  )
}

# Wealth: collapse to 3 ordered categories
recode_wealth3 <- function(x) {
  dplyr::case_when(
    x %in% c("poorest", "poorer") ~ "poor",
    x == "middle"                 ~ "middle",
    x %in% c("richer", "richest") ~ "rich",
    TRUE                          ~ NA_character_
  )
}

prepare_regression_data <- function(df, age_min = 20) {
  df %>%
    filter(age >= age_min, !is.na(weight), weight > 0,
           !is.na(psu), !is.na(strata)) %>%
    mutate(
      # Outcomes
      early_marriage  = as.integer(!is.na(age_first_marriage) &
                                     is.finite(age_first_marriage) &
                                     age_first_marriage < 18),
      early_birth     = as.integer(!is.na(age_first_birth) &
                                     is.finite(age_first_birth) &
                                     age_first_birth < 20),
      children_ever_born = suppressWarnings(as.numeric(children_ever_born)),

      # Recoded regressors
      education_3cat = factor(
        recode_edu3(as.character(education)),
        levels = c("primary or less", "secondary", "higher")
      ),
      wealth_3cat = factor(
        recode_wealth3(as.character(wealth_quintile)),
        levels = c("poor", "middle", "rich")
      ),
      residence = factor(as.character(residence),
                         levels = c("rural", "urban")),
      region    = factor(as.character(region)),
      survey_round = factor(as.character(survey_round),
                            levels = c("2012", "2017", "2023")),
      birth_cohort_5y = factor(
        as.character(birth_cohort_5y),
        levels = sort(unique(as.character(birth_cohort_5y[
          !is.na(birth_cohort_5y) & birth_cohort_5y != ""])))
      ),

      # In pooled repeated cross-sections, DHS PSU/strata IDs can repeat by round.
      psu_pooled = interaction(survey_round, psu, drop = TRUE),
      strata_pooled = interaction(survey_round, strata, drop = TRUE),

      # Indices as numeric
      decision_making_index        = suppressWarnings(as.numeric(decision_making_index)),
      wife_beating_acceptance_index = suppressWarnings(as.numeric(wife_beating_acceptance_index))
    ) %>%
    # Drop rows missing any regressor
    filter(
      !is.na(education_3cat),
      !is.na(wealth_3cat),
      !is.na(residence),
      !is.na(region),
      !is.na(survey_round),
      !is.na(birth_cohort_5y)
    )
}

sample_age_main <- 20

reg_pooled <- prepare_regression_data(dhs_all_waves, age_min = sample_age_main)
reg_2012   <- prepare_regression_data(dhs_2012, age_min = sample_age_main)
reg_2017   <- prepare_regression_data(dhs_2017, age_min = sample_age_main)
reg_2023   <- prepare_regression_data(dhs_2023, age_min = sample_age_main)

cat(sprintf("Regression sample sizes (age >= %d, complete cases):\n", sample_age_main))
cat(sprintf("  Pooled: %d\n  2012: %d\n  2017: %d\n  2023: %d\n\n",
            nrow(reg_pooled), nrow(reg_2012), nrow(reg_2017), nrow(reg_2023)))

# ==================================================================
# SECTION 4: SURVEY DESIGN OBJECTS
# ==================================================================
make_svy <- function(df, pooled_ids = FALSE) {
  if (pooled_ids) {
    survey::svydesign(
      ids    = ~psu_pooled,
      strata = ~strata_pooled,
      weights = ~weight,
      data   = df,
      nest   = TRUE
    )
  } else {
    survey::svydesign(
      ids    = ~psu,
      strata = ~strata,
      weights = ~weight,
      data   = df,
      nest   = TRUE
    )
  }
}

svy_pooled <- make_svy(reg_pooled, pooled_ids = TRUE)
svy_2012   <- make_svy(reg_2012)
svy_2017   <- make_svy(reg_2017)
svy_2023   <- make_svy(reg_2023)

# ==================================================================
# SECTION 5: REGRESSION MODELS
# ==================================================================
# Base model: cohort pattern + survey-round differences
# LPM coefficients for binary outcomes are probability changes (multiply by 100 for pp).
f_base <- ~ birth_cohort_5y + survey_round

# Preferred adjusted descriptive model for main reporting.
f_adjusted <- ~ birth_cohort_5y + survey_round + education_3cat + residence + region +
                 wealth_3cat

# Supplementary specification with contemporaneous indices (not causal controls).
f_full <- ~ birth_cohort_5y + survey_round + education_3cat + residence + region +
            wealth_3cat + decision_making_index + wife_beating_acceptance_index

# Wave-specific specification excludes survey_round because it is constant within wave.
f_full_wave <- ~ birth_cohort_5y + education_3cat + residence + region +
                 wealth_3cat + decision_making_index + wife_beating_acceptance_index

# Supplementary interaction specifications (pooled only).
f_int_cohort_edu <- ~ birth_cohort_5y * education_3cat + survey_round + residence + region + wealth_3cat
f_int_cohort_wealth <- ~ birth_cohort_5y * wealth_3cat + survey_round + education_3cat + residence + region
f_int_edu_res <- ~ education_3cat * residence + birth_cohort_5y + survey_round + region + wealth_3cat

run_lpm <- function(svy_obj, dv, formula) {
  fml <- as.formula(paste(dv, "~", paste(deparse(formula[[2]]), collapse = "")))
  survey::svyglm(fml, design = svy_obj, family = gaussian())
}

# ---- Pooled — base specification (no indices) ----
m_pool_marriage_base  <- run_lpm(svy_pooled, "early_marriage",      f_base)
m_pool_birth_base     <- run_lpm(svy_pooled, "early_birth",         f_base)
m_pool_children_base  <- run_lpm(svy_pooled, "children_ever_born",  f_base)

# ---- Pooled — preferred adjusted specification ----
m_pool_marriage_adj  <- run_lpm(svy_pooled, "early_marriage",      f_adjusted)
m_pool_birth_adj     <- run_lpm(svy_pooled, "early_birth",         f_adjusted)
m_pool_children_adj  <- run_lpm(svy_pooled, "children_ever_born",  f_adjusted)

# ---- Pooled — full specification (with indices) ----
m_pool_marriage_full  <- run_lpm(svy_pooled, "early_marriage",      f_full)
m_pool_birth_full     <- run_lpm(svy_pooled, "early_birth",         f_full)
m_pool_children_full  <- run_lpm(svy_pooled, "children_ever_born",  f_full)

# ---- Wave-specific — full specification ----
m_2012_marriage  <- run_lpm(svy_2012, "early_marriage",     f_full_wave)
m_2012_birth     <- run_lpm(svy_2012, "early_birth",        f_full_wave)
m_2012_children  <- run_lpm(svy_2012, "children_ever_born", f_full_wave)

m_2017_marriage  <- run_lpm(svy_2017, "early_marriage",     f_full_wave)
m_2017_birth     <- run_lpm(svy_2017, "early_birth",        f_full_wave)
m_2017_children  <- run_lpm(svy_2017, "children_ever_born", f_full_wave)

m_2023_marriage  <- run_lpm(svy_2023, "early_marriage",     f_full_wave)
m_2023_birth     <- run_lpm(svy_2023, "early_birth",        f_full_wave)
m_2023_children  <- run_lpm(svy_2023, "children_ever_born", f_full_wave)

# ---- Pooled interactions (defined before printing/tables/plots below) ----
m_int_edu_marriage    <- run_lpm(svy_pooled, "early_marriage",     f_int_cohort_edu)
m_int_edu_birth       <- run_lpm(svy_pooled, "early_birth",        f_int_cohort_edu)
m_int_edu_children    <- run_lpm(svy_pooled, "children_ever_born", f_int_cohort_edu)

m_int_wealth_marriage <- run_lpm(svy_pooled, "early_marriage",     f_int_cohort_wealth)
m_int_wealth_birth    <- run_lpm(svy_pooled, "early_birth",        f_int_cohort_wealth)
m_int_wealth_children <- run_lpm(svy_pooled, "children_ever_born", f_int_cohort_wealth)

m_int_edures_marriage <- run_lpm(svy_pooled, "early_marriage",     f_int_edu_res)
m_int_edures_birth    <- run_lpm(svy_pooled, "early_birth",        f_int_edu_res)
m_int_edures_children <- run_lpm(svy_pooled, "children_ever_born", f_int_edu_res)

# ==================================================================
# SECTION 6: PRINT RESULTS
# ==================================================================
sep  <- "####################################################################\n"
sep2 <- "--------------------------------------------------------------------\n"

print_model <- function(m, label) {
  cat("\n", sep2, sep = "")
  cat(sprintf("  %s\n", label))
  cat(sep2)
  td <- broom::tidy(m, conf.int = TRUE) %>%
    mutate(stars = dplyr::case_when(
      p.value < 0.01 ~ "***",
      p.value < 0.05 ~ "**",
      p.value < 0.10 ~ "*",
      TRUE           ~ ""
    )) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)))
  print(as.data.frame(td %>% select(term, estimate, std.error, conf.low, conf.high, p.value, stars)))
  invisible(m)
}

cat("\n", sep, sep = "")
cat("  POOLED — BASE SPEC (no indices)\n")
cat(sep, "\n", sep = "")
print_model(m_pool_marriage_base, "DV: Early Marriage (married before 18) — pooled, base")
print_model(m_pool_birth_base,    "DV: Early First Birth (first birth before 20) — pooled, base")
print_model(m_pool_children_base, "DV: Children Ever Born — pooled, base")

cat("\n", sep, sep = "")
cat("  POOLED — PREFERRED ADJUSTED SPEC (main model)\n")
cat("  Interpretation: adjusted descriptive differences, not causal effects.\n")
cat(sep, "\n", sep = "")
print_model(m_pool_marriage_adj, "DV: Early Marriage — pooled, adjusted")
print_model(m_pool_birth_adj,    "DV: Early First Birth — pooled, adjusted")
print_model(m_pool_children_adj, "DV: Children Ever Born — pooled, adjusted")

cat("\n", sep, sep = "")
cat("  POOLED — FULL SPEC (with decision-making and wife-beating indices)\n")
cat(sep, "\n", sep = "")
print_model(m_pool_marriage_full, "DV: Early Marriage — pooled, full")
print_model(m_pool_birth_full,    "DV: Early First Birth — pooled, full")
print_model(m_pool_children_full, "DV: Children Ever Born — pooled, full")

cat("\n", sep, sep = "")
cat("  WAVE 2012 — FULL SPEC\n")
cat(sep, "\n", sep = "")
print_model(m_2012_marriage,  "DV: Early Marriage — 2012")
print_model(m_2012_birth,     "DV: Early First Birth — 2012")
print_model(m_2012_children,  "DV: Children Ever Born — 2012")

cat("\n", sep, sep = "")
cat("  WAVE 2017 — FULL SPEC\n")
cat(sep, "\n", sep = "")
print_model(m_2017_marriage,  "DV: Early Marriage — 2017")
print_model(m_2017_birth,     "DV: Early First Birth — 2017")
print_model(m_2017_children,  "DV: Children Ever Born — 2017")

cat("\n", sep, sep = "")
cat("  WAVE 2023 — FULL SPEC\n")
cat(sep, "\n", sep = "")
print_model(m_2023_marriage,  "DV: Early Marriage — 2023")
print_model(m_2023_birth,     "DV: Early First Birth — 2023")
print_model(m_2023_children,  "DV: Children Ever Born — 2023")

# ==================================================================
# SECTION 7: FORMATTED REGRESSION TABLES (modelsummary)
# ==================================================================
save_plot_png_16x9 <- function(filename, plot_obj, dpi = 300) {
  ggplot2::ggsave(
    filename = file.path(base_path, filename),
    plot = plot_obj,
    width = 16, height = 9, units = "in", dpi = dpi
  )
}

coef_labels <- c(
  "birth_cohort_5y1965-1969"    = "Cohort 1965–1969",
  "birth_cohort_5y1970-1974"    = "Cohort 1970–1974",
  "birth_cohort_5y1975-1979"    = "Cohort 1975–1979",
  "birth_cohort_5y1980-1984"    = "Cohort 1980–1984",
  "birth_cohort_5y1985-1989"    = "Cohort 1985–1989",
  "survey_round2017"            = "Survey round: 2017",
  "survey_round2023"            = "Survey round: 2023",
  "education_3catsecondary"     = "Education: secondary",
  "education_3cathigher"        = "Education: higher",
  "residenceurban"              = "Residence: urban",
  "wealth_3catmiddle"           = "Wealth: middle",
  "wealth_3catrich"             = "Wealth: rich",
  "decision_making_index"       = "Decision-making index",
  "wife_beating_acceptance_index" = "Wife-beating acceptance index"
)

# --- Table 1: Pooled — preferred adjusted model (main table) ---
tbl1 <- modelsummary::modelsummary(
  list(
    "Early marriage"   = m_pool_marriage_adj,
    "Early first birth" = m_pool_birth_adj,
    "Children ever born" = m_pool_children_adj
  ),
  coef_map   = coef_labels,
  stars      = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map    = c("nobs", "r.squared"),
  title      = sprintf("Table 1. Preferred Pooled Models (Age >= %d)", sample_age_main),
  notes      = "Reference: cohort 1960-1964, survey 2012, primary or less, rural, poor. Coefficients are descriptive associations with survey weighting.",
  output     = file.path(base_path, "table1_pooled_preferred_regression.csv")
)
cat("\nTable 1 saved: table1_pooled_preferred_regression.csv\n")

# --- Table S1: Pooled — full model with contemporaneous indices (supplementary) ---
modelsummary::modelsummary(
  list(
    "Early marriage"   = m_pool_marriage_full,
    "Early first birth" = m_pool_birth_full,
    "Children ever born" = m_pool_children_full
  ),
  coef_map   = coef_labels,
  stars      = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map    = c("nobs", "r.squared"),
  title      = sprintf("Table S1. Supplementary Pooled Models with Indices (Age >= %d)", sample_age_main),
  notes      = "Decision-making and wife-beating indices are measured at interview time and should be interpreted as contemporaneous correlates only.",
  output     = file.path(base_path, "tableS1_pooled_with_indices.csv")
)
cat("Table S1 saved: tableS1_pooled_with_indices.csv\n")

# --- Table 2: Wave-specific — Early Marriage ---
tbl2 <- modelsummary::modelsummary(
  list(
    "2012" = m_2012_marriage,
    "2017" = m_2017_marriage,
    "2023" = m_2023_marriage
  ),
  coef_map   = coef_labels,
  stars      = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map    = c("nobs", "r.squared"),
    title      = sprintf("Table 2. Early Marriage — Wave-Specific LPM, Women Age >= %d", sample_age_main),
  notes      = "Reference: cohort 1960-1964, primary or less, rural, poor. Survey weights applied.",
  output     = file.path(base_path, "table2_wave_marriage_regression.csv")
)
cat("Table 2 saved: table2_wave_marriage_regression.csv\n")

# --- Table 3: Wave-specific — Early First Birth ---
tbl3 <- modelsummary::modelsummary(
  list(
    "2012" = m_2012_birth,
    "2017" = m_2017_birth,
    "2023" = m_2023_birth
  ),
  coef_map   = coef_labels,
  stars      = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map    = c("nobs", "r.squared"),
  title      = sprintf("Table 3. Early First Birth — Wave-Specific LPM, Women Age >= %d", sample_age_main),
  notes      = "Reference: cohort 1960-1964, primary or less, rural, poor. Survey weights applied.",
  output     = file.path(base_path, "table3_wave_birth_regression.csv")
)
cat("Table 3 saved: table3_wave_birth_regression.csv\n")

# --- Table 4: Wave-specific — Children Ever Born ---
tbl4 <- modelsummary::modelsummary(
  list(
    "2012" = m_2012_children,
    "2017" = m_2017_children,
    "2023" = m_2023_children
  ),
  coef_map   = coef_labels,
  stars      = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map    = c("nobs", "r.squared"),
  title      = sprintf("Table 4. Children Ever Born — Wave-Specific OLS, Women Age >= %d", sample_age_main),
  notes      = "Reference: cohort 1960-1964, primary or less, rural, poor. Survey weights applied.",
  output     = file.path(base_path, "table4_wave_children_regression.csv")
)
cat("Table 4 saved: table4_wave_children_regression.csv\n")

# ==================================================================
# SECTION 8: COEFFICIENT PLOTS
# ==================================================================
plot_theme <- theme_minimal(base_size = 13) +
  theme(
    axis.text.y   = element_text(size = 11),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom"
  )

# Helper: extract tidy coefficients, exclude intercept and region dummies
extract_coefs <- function(model, wave_label) {
  broom::tidy(model, conf.int = TRUE) %>%
    filter(term != "(Intercept)", !stringr::str_starts(term, "region")) %>%
    mutate(
      wave = wave_label,
      term_label = dplyr::recode(term, !!!coef_labels, .default = term),
      is_cohort  = stringr::str_starts(term, "birth_cohort")
    )
}

# ---- Figure R1: Cohort coefficients for early marriage — all waves + pooled ----
r1_data <- bind_rows(
  extract_coefs(m_pool_marriage_adj, "Pooled"),
  extract_coefs(m_2012_marriage,      "2012"),
  extract_coefs(m_2017_marriage,      "2017"),
  extract_coefs(m_2023_marriage,      "2023")
) %>%
  filter(is_cohort) %>%
  mutate(wave = factor(wave, levels = c("Pooled", "2012", "2017", "2023")))

p_r1 <- ggplot(r1_data, aes(x = estimate, y = term_label, color = wave, shape = wave)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.25, linewidth = 0.7, position = position_dodge(0.6)) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  scale_x_continuous(labels = scales::label_percent(scale = 100, accuracy = 1)) +
  labs(
    title    = "Figure R1. Cohort Coefficients — Early Marriage (LPM)",
    subtitle = "Reference cohort: 1960–1964. Coefficients in percentage points.",
    x        = "Coefficient (pp change in early marriage probability)",
    y        = NULL,
    color    = "Sample",
    shape    = "Sample"
  ) +
  plot_theme

save_plot_png_16x9("figR1_cohort_coefs_early_marriage.png", p_r1)

# ---- Figure R2: All non-region coefficients — pooled (3 DVs side by side) ----
r2_marriage  <- extract_coefs(m_pool_marriage_adj,  "Early marriage")
r2_birth     <- extract_coefs(m_pool_birth_adj,     "Early first birth")
r2_children  <- extract_coefs(m_pool_children_adj,  "Children ever born")

r2_data <- bind_rows(r2_marriage, r2_birth, r2_children) %>%
  mutate(
    wave = factor(wave, levels = c("Early marriage", "Early first birth", "Children ever born")),
    term_label = factor(term_label, levels = rev(unique(term_label)))
  )

p_r2 <- ggplot(r2_data, aes(x = estimate, y = term_label, color = wave, shape = wave)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.25, linewidth = 0.7, position = position_dodge(0.6)) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  labs(
    title    = "Figure R2. Pooled Regression Coefficients — All Three Outcomes",
    subtitle = sprintf("All waves, women age >= %d. Region dummies omitted for clarity.", sample_age_main),
    x        = "Coefficient estimate",
    y        = NULL,
    color    = "Outcome",
    shape    = "Outcome"
  ) +
  plot_theme

save_plot_png_16x9("figR2_pooled_coefs_all_outcomes.png", p_r2)

# ---- Figure R3: Cohort coefficients — children ever born, wave-specific ----
r3_data <- bind_rows(
  extract_coefs(m_pool_children_adj, "Pooled"),
  extract_coefs(m_2012_children,      "2012"),
  extract_coefs(m_2017_children,      "2017"),
  extract_coefs(m_2023_children,      "2023")
) %>%
  filter(is_cohort) %>%
  mutate(wave = factor(wave, levels = c("Pooled", "2012", "2017", "2023")))

p_r3 <- ggplot(r3_data, aes(x = estimate, y = term_label, color = wave, shape = wave)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.25, linewidth = 0.7, position = position_dodge(0.6)) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  labs(
    title    = "Figure R3. Cohort Coefficients — Children Ever Born (OLS)",
    subtitle = "Reference cohort: 1960–1964.",
    x        = "Coefficient (change in avg children ever born)",
    y        = NULL,
    color    = "Sample",
    shape    = "Sample"
  ) +
  plot_theme

save_plot_png_16x9("figR3_cohort_coefs_children.png", p_r3)

cat("\nFigures saved in Outputs (PNG, 16:9):\n")
cat(" - figR1_cohort_coefs_early_marriage.png\n")
cat(" - figR2_pooled_coefs_all_outcomes.png\n")
cat(" - figR3_cohort_coefs_children.png\n")

# ==================================================================
# SECTION 9: INTERACTION MODELS — PRINT, TABLES, FIGURES
# ==================================================================

# ---- Print interaction results ----
cat("\n", sep, sep = "")
cat("  INTERACTION: COHORT × EDUCATION (pooled)\n")
cat("  Interpretation: interaction terms = additional effect of education\n")
cat("  for each cohort RELATIVE TO cohort 1960-1964 × primary-or-less\n")
cat(sep, "\n", sep = "")
print_model(m_int_edu_marriage,  "DV: Early Marriage — cohort × education")
print_model(m_int_edu_birth,     "DV: Early First Birth — cohort × education")
print_model(m_int_edu_children,  "DV: Children Ever Born — cohort × education")

cat("\n", sep, sep = "")
cat("  INTERACTION: COHORT × WEALTH (pooled)\n")
cat("  Interpretation: interaction terms = additional effect of wealth\n")
cat("  for each cohort RELATIVE TO cohort 1960-1964 × poor\n")
cat(sep, "\n", sep = "")
print_model(m_int_wealth_marriage, "DV: Early Marriage — cohort × wealth")
print_model(m_int_wealth_birth,    "DV: Early First Birth — cohort × wealth")
print_model(m_int_wealth_children, "DV: Children Ever Born — cohort × wealth")

cat("\n", sep, sep = "")
cat("  INTERACTION: EDUCATION × RESIDENCE (pooled)\n")
cat("  Interpretation: interaction terms = additional effect of education\n")
cat("  for urban women RELATIVE TO rural × primary-or-less\n")
cat(sep, "\n", sep = "")
print_model(m_int_edures_marriage, "DV: Early Marriage — education × residence")
print_model(m_int_edures_birth,    "DV: Early First Birth — education × residence")
print_model(m_int_edures_children, "DV: Children Ever Born — education × residence")

# ---- Interaction term labels ----
int_coef_labels <- c(
  coef_labels,
  # Cohort × education interactions
  "birth_cohort_5y1965-1969:education_3catsecondary" = "Cohort 1965–69 × secondary",
  "birth_cohort_5y1970-1974:education_3catsecondary" = "Cohort 1970–74 × secondary",
  "birth_cohort_5y1975-1979:education_3catsecondary" = "Cohort 1975–79 × secondary",
  "birth_cohort_5y1980-1984:education_3catsecondary" = "Cohort 1980–84 × secondary",
  "birth_cohort_5y1985-1989:education_3catsecondary" = "Cohort 1985–89 × secondary",
  "birth_cohort_5y1965-1969:education_3cathigher"    = "Cohort 1965–69 × higher",
  "birth_cohort_5y1970-1974:education_3cathigher"    = "Cohort 1970–74 × higher",
  "birth_cohort_5y1975-1979:education_3cathigher"    = "Cohort 1975–79 × higher",
  "birth_cohort_5y1980-1984:education_3cathigher"    = "Cohort 1980–84 × higher",
  "birth_cohort_5y1985-1989:education_3cathigher"    = "Cohort 1985–89 × higher",
  # Cohort × wealth interactions
  "birth_cohort_5y1965-1969:wealth_3catmiddle" = "Cohort 1965–69 × middle",
  "birth_cohort_5y1970-1974:wealth_3catmiddle" = "Cohort 1970–74 × middle",
  "birth_cohort_5y1975-1979:wealth_3catmiddle" = "Cohort 1975–79 × middle",
  "birth_cohort_5y1980-1984:wealth_3catmiddle" = "Cohort 1980–84 × middle",
  "birth_cohort_5y1985-1989:wealth_3catmiddle" = "Cohort 1985–89 × middle",
  "birth_cohort_5y1965-1969:wealth_3catrich"   = "Cohort 1965–69 × rich",
  "birth_cohort_5y1970-1974:wealth_3catrich"   = "Cohort 1970–74 × rich",
  "birth_cohort_5y1975-1979:wealth_3catrich"   = "Cohort 1975–79 × rich",
  "birth_cohort_5y1980-1984:wealth_3catrich"   = "Cohort 1980–84 × rich",
  "birth_cohort_5y1985-1989:wealth_3catrich"   = "Cohort 1985–89 × rich",
  # Education × residence interactions
  "education_3catsecondary:residenceurban" = "Secondary × urban",
  "education_3cathigher:residenceurban"    = "Higher × urban"
)

# ---- Table 5: Interaction cohort × education — all 3 DVs ----
modelsummary::modelsummary(
  list(
    "Early marriage"    = m_int_edu_marriage,
    "Early first birth" = m_int_edu_birth,
    "Children ever born" = m_int_edu_children
  ),
  coef_map = int_coef_labels,
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map  = c("nobs", "r.squared"),
  title    = sprintf("Table 5. Interaction: Cohort × Education — Pooled LPM, Women Age >= %d", sample_age_main),
  notes    = "Reference: cohort 1960-1964 × primary or less. Survey weights applied.",
  output   = file.path(base_path, "table5_interaction_cohort_education.csv")
)
cat("Table 5 saved: table5_interaction_cohort_education.csv\n")

# ---- Table 6: Interaction cohort × wealth — all 3 DVs ----
modelsummary::modelsummary(
  list(
    "Early marriage"    = m_int_wealth_marriage,
    "Early first birth" = m_int_wealth_birth,
    "Children ever born" = m_int_wealth_children
  ),
  coef_map = int_coef_labels,
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map  = c("nobs", "r.squared"),
  title    = sprintf("Table 6. Interaction: Cohort × Wealth — Pooled LPM, Women Age >= %d", sample_age_main),
  notes    = "Reference: cohort 1960-1964 × poor. Survey weights applied.",
  output   = file.path(base_path, "table6_interaction_cohort_wealth.csv")
)
cat("Table 6 saved: table6_interaction_cohort_wealth.csv\n")

# ---- Table 7: Interaction education × residence — all 3 DVs ----
modelsummary::modelsummary(
  list(
    "Early marriage"    = m_int_edures_marriage,
    "Early first birth" = m_int_edures_birth,
    "Children ever born" = m_int_edures_children
  ),
  coef_map = int_coef_labels,
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  gof_map  = c("nobs", "r.squared"),
  title    = sprintf("Table 7. Interaction: Education × Residence — Pooled LPM, Women Age >= %d", sample_age_main),
  notes    = "Reference: primary or less × rural. Survey weights applied.",
  output   = file.path(base_path, "table7_interaction_education_residence.csv")
)
cat("Table 7 saved: table7_interaction_education_residence.csv\n")

# ---- Figure R4: Interaction terms — cohort × education, early marriage ----
# Extract only the interaction terms for a clean focused plot
extract_interactions <- function(model, pattern, dv_label) {
  broom::tidy(model, conf.int = TRUE) %>%
    filter(stringr::str_detect(term, pattern)) %>%
    mutate(
      dv = dv_label,
      term_label = dplyr::recode(term, !!!int_coef_labels, .default = term)
    )
}

r4_data <- bind_rows(
  extract_interactions(m_int_edu_marriage,  ":", "Early marriage"),
  extract_interactions(m_int_edu_birth,     ":", "Early first birth"),
  extract_interactions(m_int_edu_children,  ":", "Children ever born")
) %>%
  mutate(dv = factor(dv, levels = c("Early marriage", "Early first birth", "Children ever born")))

p_r4 <- ggplot(r4_data, aes(x = estimate, y = term_label, color = dv, shape = dv)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.25, linewidth = 0.7, position = position_dodge(0.6)) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  labs(
    title    = "Figure R4. Interaction Terms — Cohort × Education (LPM, Pooled)",
    subtitle = "Each coefficient = additional change relative to cohort 1960-64 × primary-or-less.\nNegative = education protective effect strengthened in that cohort.",
    x        = "Interaction coefficient estimate",
    y        = NULL,
    color    = "Outcome",
    shape    = "Outcome"
  ) +
  plot_theme

save_plot_png_16x9("figR4_interaction_cohort_education.png", p_r4)

# ---- Figure R5: Interaction terms — education × residence, all 3 DVs ----
r5_data <- bind_rows(
  extract_interactions(m_int_edures_marriage, "education_3cat.*:residenceurban|residenceurban:education_3cat", "Early marriage"),
  extract_interactions(m_int_edures_birth,    "education_3cat.*:residenceurban|residenceurban:education_3cat", "Early first birth"),
  extract_interactions(m_int_edures_children, "education_3cat.*:residenceurban|residenceurban:education_3cat", "Children ever born")
) %>%
  mutate(dv = factor(dv, levels = c("Early marriage", "Early first birth", "Children ever born")))

p_r5 <- ggplot(r5_data, aes(x = estimate, y = term_label, color = dv, shape = dv)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.25, linewidth = 0.7, position = position_dodge(0.6)) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  labs(
    title    = "Figure R5. Interaction Terms — Education × Residence (LPM, Pooled)",
    subtitle = "Each coefficient = additional change for urban women with that education level\nrelative to rural × primary-or-less.",
    x        = "Interaction coefficient estimate",
    y        = NULL,
    color    = "Outcome",
    shape    = "Outcome"
  ) +
  plot_theme

save_plot_png_16x9("figR5_interaction_education_residence.png", p_r5)

cat(" - figR4_interaction_cohort_education.png\n")
cat(" - figR5_interaction_education_residence.png\n")

