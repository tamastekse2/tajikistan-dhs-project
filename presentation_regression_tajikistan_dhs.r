# ==================================================================
# presentation_regression_tajikistan_dhs.R
# Survey-weighted OLS / linear probability models
# Tajikistan DHS family formation project
#
# This script follows directly from:
#   01_prepare_tajikistan_dhs_ir.R
#
# Input:
#   Outputs/tj_dhs_ir_all_waves_2012_2017_2023.csv
#
# Main outputs saved to Outputs:
#   Main adjusted models:
#     - reg_main_family_formation_models_presentation.tex
#     - reg_main_family_formation_models_presentation.html
#     - reg_main_family_formation_tidy.csv
#     - fig_reg_main_cohort_coefficients.png
#
#   Peak-cohort comparison:
#     - reg_peak_cohort_models_presentation.tex
#     - reg_peak_cohort_models_presentation.html
#     - reg_peak_cohort_tidy.csv
#     - fig_reg_peak_cohort_coefficients.png
#
#   Sequential composition models:
#     - reg_peak_sequential_early_marriage.tex / .html
#     - reg_peak_sequential_early_birth.tex / .html
#     - reg_peak_sequential_children.tex / .html
#     - reg_peak_sequential_tidy.csv
#     - reg_peak_sequential_compact_table.csv
#     - fig_reg_peak_sequential_coefficients.png
#
#   Peak x residence heterogeneity:
#     - reg_peak_residence_interaction_models_presentation.tex
#     - reg_peak_residence_interaction_models_presentation.html
#     - reg_peak_residence_interaction_tidy.csv
#     - reg_peak_effect_by_residence.csv
#     - fig_reg_peak_effect_by_residence.png
#
# Notes:
# - These are descriptive adjusted associations, not causal effects.
# - Binary outcomes are estimated using OLS / linear probability models.
# - Binary coefficients are in probability units unless explicitly plotted
#   in percentage points.
# - Pooled survey design uses survey-round-specific PSU and strata IDs.
# ==================================================================

# ------------------------------------------------------------------
# 1) Packages
# ------------------------------------------------------------------

required_packages <- c(
  "tidyverse",
  "here",
  "readr",
  "survey",
  "broom",
  "modelsummary",
  "ggplot2",
  "scales",
  "stringr",
  "forcats"
)

invisible(lapply(required_packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}))

here::i_am("Code/presentation_regression_tajikistan_dhs.R")

options(survey.lonely.psu = "adjust")

# ------------------------------------------------------------------
# 2) Paths and data loading
# ------------------------------------------------------------------

output_dir <- here::here("Outputs")

pooled_file <- file.path(output_dir, "tj_dhs_ir_all_waves_2012_2017_2023.csv")

if (!file.exists(pooled_file)) {
  stop(
    "Could not find the cleaned pooled DHS file:\n",
    pooled_file,
    "\nRun 01_prepare_tajikistan_dhs_ir.R first."
  )
}

dhs <- readr::read_csv(pooled_file, show_col_types = FALSE)

# ------------------------------------------------------------------
# 3) Required variables check
# ------------------------------------------------------------------

required_vars <- c(
  "survey_round",
  "age",
  "birth_cohort_5y",
  "early_marriage_before_18",
  "early_first_birth_before_20",
  "children_ever_born",
  "education",
  "residence",
  "wealth_quintile",
  "region",
  "psu_pooled",
  "strata_pooled",
  "weight_pooled"
)

missing_vars <- setdiff(required_vars, names(dhs))

if (length(missing_vars) > 0) {
  stop(
    "The cleaned CSV is missing required variables:\n",
    paste(missing_vars, collapse = ", "),
    "\nCheck that 01_prepare_tajikistan_dhs_ir.R created the expected outputs."
  )
}

# ------------------------------------------------------------------
# 4) Helper functions
# ------------------------------------------------------------------

extract_cohort_start <- function(x) {
  as.integer(stringr::str_extract(as.character(x), "^\\d{4}"))
}

make_coef_plot_data <- function(model, model_name, outcome_type) {
  broom::tidy(model, conf.int = TRUE) %>%
    mutate(
      model = model_name,
      outcome_type = outcome_type
    )
}

save_plot_png_16x9 <- function(filename, plot_obj, dpi = 300) {
  ggsave(
    filename = file.path(output_dir, filename),
    plot = plot_obj,
    width = 13.33,
    height = 7.5,
    units = "in",
    dpi = dpi
  )
}

plot_theme <- theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 12)
  )

make_seq_add_rows <- function(model_list) {
  model_names <- names(model_list)

  add_rows <- data.frame(
    term = c(
      "Survey-round fixed effects",
      "Residence controls",
      "Region fixed effects",
      "Education controls",
      "Wealth controls",
      "Survey design",
      "Sample"
    ),
    check.names = FALSE
  )

  values <- list(
    "1. Peak only" = c("No", "No", "No", "No", "No", "Pooled DHS weights, PSU, strata", "Women age 35+"),
    "2. + survey round" = c("Yes", "No", "No", "No", "No", "Pooled DHS weights, PSU, strata", "Women age 35+"),
    "3. + residence + region" = c("Yes", "Yes", "Yes", "No", "No", "Pooled DHS weights, PSU, strata", "Women age 35+"),
    "4. + education" = c("Yes", "Yes", "Yes", "Yes", "No", "Pooled DHS weights, PSU, strata", "Women age 35+"),
    "5. + wealth" = c("Yes", "Yes", "Yes", "Yes", "Yes", "Pooled DHS weights, PSU, strata", "Women age 35+")
  )

  for (m in model_names) {
    add_rows[[m]] <- values[[m]]
  }

  add_rows
}

# ------------------------------------------------------------------
# 5) Prepare regression data
# ------------------------------------------------------------------

main_age_cutoff <- 35

reg_data <- dhs %>%
  mutate(
    survey_round = factor(as.integer(survey_round)),

    age = as.numeric(age),
    birth_cohort_5y = as.character(birth_cohort_5y),

    early_marriage = as.numeric(early_marriage_before_18),
    early_birth = as.numeric(early_first_birth_before_20),
    children_ever_born = as.numeric(children_ever_born),

    weight_pooled = as.numeric(weight_pooled),

    education_clean = stringr::str_to_lower(stringr::str_squish(as.character(education))),
    education_3cat = case_when(
      education_clean %in% c("no education", "primary") ~ "Primary or less",
      education_clean %in% c("secondary") ~ "Secondary",
      education_clean %in% c("higher") ~ "Higher",
      TRUE ~ NA_character_
    ),
    education_3cat = factor(
      education_3cat,
      levels = c("Primary or less", "Secondary", "Higher")
    ),

    residence_clean = case_when(
      stringr::str_to_lower(stringr::str_squish(as.character(residence))) == "urban" ~ "Urban",
      stringr::str_to_lower(stringr::str_squish(as.character(residence))) == "rural" ~ "Rural",
      TRUE ~ NA_character_
    ),
    residence_clean = factor(residence_clean, levels = c("Urban", "Rural")),

    wealth_clean = stringr::str_to_lower(stringr::str_squish(as.character(wealth_quintile))),
    wealth_3cat = case_when(
      wealth_clean %in% c("poorest", "poorer") ~ "Poor",
      wealth_clean %in% c("middle") ~ "Middle",
      wealth_clean %in% c("richer", "richest") ~ "Rich",
      TRUE ~ NA_character_
    ),
    wealth_3cat = factor(wealth_3cat, levels = c("Poor", "Middle", "Rich")),

    region = factor(region)
  ) %>%
  filter(
    age >= main_age_cutoff,
    !is.na(birth_cohort_5y),
    birth_cohort_5y != "",
    !is.na(weight_pooled),
    weight_pooled > 0,
    !is.na(psu_pooled),
    !is.na(strata_pooled),
    !is.na(education_3cat),
    !is.na(residence_clean),
    !is.na(wealth_3cat),
    !is.na(region)
  )

cohort_levels <- reg_data %>%
  distinct(birth_cohort_5y) %>%
  mutate(cohort_start = extract_cohort_start(birth_cohort_5y)) %>%
  arrange(cohort_start) %>%
  pull(birth_cohort_5y)

reg_data <- reg_data %>%
  mutate(
    birth_cohort_5y = factor(birth_cohort_5y, levels = cohort_levels)
  )

cat("\nMain regression sample:\n")
cat("Rows:", nrow(reg_data), "\n")
cat("Birth cohorts:", paste(levels(reg_data$birth_cohort_5y), collapse = ", "), "\n")

# ------------------------------------------------------------------
# 6) Survey design for pooled repeated cross-sections
# ------------------------------------------------------------------

design_main <- survey::svydesign(
  ids = ~psu_pooled,
  strata = ~strata_pooled,
  weights = ~weight_pooled,
  data = reg_data,
  nest = TRUE
)

# ------------------------------------------------------------------
# 7) Main adjusted models: three family-formation outcomes
# ------------------------------------------------------------------

formula_main_early_marriage <- early_marriage ~
  birth_cohort_5y + survey_round +
  education_3cat + residence_clean + wealth_3cat + region

formula_main_early_birth <- early_birth ~
  birth_cohort_5y + survey_round +
  education_3cat + residence_clean + wealth_3cat + region

formula_main_children <- children_ever_born ~
  birth_cohort_5y + survey_round +
  education_3cat + residence_clean + wealth_3cat + region

m_main_early_marriage <- survey::svyglm(
  formula_main_early_marriage,
  design = design_main,
  family = gaussian()
)

m_main_early_birth <- survey::svyglm(
  formula_main_early_birth,
  design = design_main,
  family = gaussian()
)

m_main_children <- survey::svyglm(
  formula_main_children,
  design = design_main,
  family = gaussian()
)

main_models <- list(
  "Early marriage before 18" = m_main_early_marriage,
  "First birth before 20" = m_main_early_birth,
  "Children ever born" = m_main_children
)

# ------------------------------------------------------------------
# 8) Main regression tables: LaTeX + HTML
# ------------------------------------------------------------------

cohort_coef_map <- setNames(
  paste0("Birth cohort: ", stringr::str_replace_all(cohort_levels[-1], "-", "--")),
  paste0("birth_cohort_5y", cohort_levels[-1])
)

control_coef_map <- c(
  "education_3catSecondary" = "Education: secondary",
  "education_3catHigher" = "Education: higher",
  "residence_cleanRural" = "Residence: rural",
  "wealth_3catMiddle" = "Wealth: middle",
  "wealth_3catRich" = "Wealth: rich"
)

coef_map_main <- c(cohort_coef_map, control_coef_map)

add_rows_main <- data.frame(
  term = c(
    "Reference cohort",
    "Reference education",
    "Reference residence",
    "Reference wealth",
    "Survey-round fixed effects",
    "Region fixed effects",
    "Survey design",
    "Sample"
  ),
  check.names = FALSE
)

for (m in names(main_models)) {
  add_rows_main[[m]] <- c(
    cohort_levels[1],
    "Primary or less",
    "Urban",
    "Poor",
    "Yes",
    "Yes",
    "Pooled DHS weights, PSU, strata",
    paste0("Women age ", main_age_cutoff, "+")
  )
}

gof_map_simple <- tibble::tribble(
  ~raw, ~clean, ~fmt,
  "nobs", "Observations", 0
)

main_table_notes <- c(
  "Survey-weighted OLS/LPM models using pooled Tajikistan DHS 2012, 2017, and 2023.",
  "Binary outcomes are linear probability models; coefficients can be multiplied by 100 for percentage-point differences.",
  "Children-ever-born coefficients are differences in average number of children.",
  "All models are descriptive adjusted associations, not causal estimates."
)

modelsummary::modelsummary(
  main_models,
  title = "Adjusted family-formation models",
  coef_map = coef_map_main,
  add_rows = add_rows_main,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = main_table_notes,
  output = file.path(output_dir, "reg_main_family_formation_models_presentation.tex")
)

modelsummary::modelsummary(
  main_models,
  title = "Adjusted family-formation models",
  coef_map = coef_map_main,
  add_rows = add_rows_main,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = main_table_notes,
  output = file.path(output_dir, "reg_main_family_formation_models_presentation.html")
)

main_tidy <- bind_rows(
  make_coef_plot_data(m_main_early_marriage, "Early marriage before 18", "binary"),
  make_coef_plot_data(m_main_early_birth, "First birth before 20", "binary"),
  make_coef_plot_data(m_main_children, "Children ever born", "count")
)

readr::write_csv(
  main_tidy,
  file.path(output_dir, "reg_main_family_formation_tidy.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 9) Main model cohort coefficient plot
# ------------------------------------------------------------------

main_cohort_plot_data <- main_tidy %>%
  filter(stringr::str_detect(term, "^birth_cohort_5y")) %>%
  mutate(
    cohort = stringr::str_remove(term, "^birth_cohort_5y"),
    cohort = factor(cohort, levels = cohort_levels[-1]),
    estimate_plot = if_else(outcome_type == "binary", 100 * estimate, estimate),
    conf.low_plot = if_else(outcome_type == "binary", 100 * conf.low, conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high)
  )

p_main_cohort <- ggplot(
  main_cohort_plot_data,
  aes(
    x = cohort,
    y = estimate_plot,
    ymin = conf.low_plot,
    ymax = conf.high_plot
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange() +
  facet_wrap(~ model, scales = "free_y") +
  labs(
    title = "Adjusted birth-cohort differences in family formation outcomes",
    subtitle = paste0(
      "Reference cohort: ",
      cohort_levels[1],
      "; survey-weighted OLS/LPM; women age ",
      main_age_cutoff,
      "+"
    ),
    x = "Birth cohort",
    y = "Coefficient relative to reference cohort"
  ) +
  plot_theme

save_plot_png_16x9("fig_reg_main_cohort_coefficients.png", p_main_cohort)

# ------------------------------------------------------------------
# 10) Peak-cohort comparison: 1975-1979 vs adjacent cohorts
# ------------------------------------------------------------------

adjacent_cohorts <- c("1970-1974", "1975-1979", "1980-1984")

reg_peak <- reg_data %>%
  filter(birth_cohort_5y %in% adjacent_cohorts) %>%
  mutate(
    birth_cohort_5y = factor(
      as.character(birth_cohort_5y),
      levels = adjacent_cohorts
    ),
    peak_1975_1979 = if_else(
      birth_cohort_5y == "1975-1979",
      1,
      0
    )
  )

cat("\nPeak-cohort comparison sample:\n")
cat("Rows:", nrow(reg_peak), "\n")
print(reg_peak %>% count(birth_cohort_5y))

design_peak <- survey::svydesign(
  ids = ~psu_pooled,
  strata = ~strata_pooled,
  weights = ~weight_pooled,
  data = reg_peak,
  nest = TRUE
)

formula_peak_early_marriage <- early_marriage ~
  peak_1975_1979 + survey_round +
  education_3cat + residence_clean + wealth_3cat + region

formula_peak_early_birth <- early_birth ~
  peak_1975_1979 + survey_round +
  education_3cat + residence_clean + wealth_3cat + region

formula_peak_children <- children_ever_born ~
  peak_1975_1979 + survey_round +
  education_3cat + residence_clean + wealth_3cat + region

m_peak_early_marriage <- survey::svyglm(
  formula_peak_early_marriage,
  design = design_peak,
  family = gaussian()
)

m_peak_early_birth <- survey::svyglm(
  formula_peak_early_birth,
  design = design_peak,
  family = gaussian()
)

m_peak_children <- survey::svyglm(
  formula_peak_children,
  design = design_peak,
  family = gaussian()
)

peak_models <- list(
  "Early marriage before 18" = m_peak_early_marriage,
  "First birth before 20" = m_peak_early_birth,
  "Children ever born" = m_peak_children
)

# ------------------------------------------------------------------
# 11) Peak-cohort regression tables: LaTeX + HTML
# ------------------------------------------------------------------

coef_map_peak <- c(
  "peak_1975_1979" = "Peak cohort: 1975--1979",
  control_coef_map
)

add_rows_peak <- data.frame(
  term = c(
    "Comparison group",
    "Adjacent cohorts included",
    "Reference education",
    "Reference residence",
    "Reference wealth",
    "Survey-round fixed effects",
    "Region fixed effects",
    "Survey design",
    "Sample"
  ),
  check.names = FALSE
)

for (m in names(peak_models)) {
  add_rows_peak[[m]] <- c(
    "1970--1974 and 1980--1984",
    "1970--1974, 1975--1979, 1980--1984",
    "Primary or less",
    "Urban",
    "Poor",
    "Yes",
    "Yes",
    "Pooled DHS weights, PSU, strata",
    paste0("Women age ", main_age_cutoff, "+")
  )
}

peak_table_notes <- c(
  "Survey-weighted OLS/LPM models restricted to adjacent cohorts.",
  "The peak-cohort coefficient compares women born in 1975--1979 to women born in 1970--1974 and 1980--1984 combined.",
  "Binary outcomes are linear probability models; coefficients can be multiplied by 100 for percentage-point differences.",
  "This is an exploratory descriptive comparison, not a causal war-period estimate."
)

modelsummary::modelsummary(
  peak_models,
  title = "Peak-cohort comparison models",
  coef_map = coef_map_peak,
  add_rows = add_rows_peak,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = peak_table_notes,
  output = file.path(output_dir, "reg_peak_cohort_models_presentation.tex")
)

modelsummary::modelsummary(
  peak_models,
  title = "Peak-cohort comparison models",
  coef_map = coef_map_peak,
  add_rows = add_rows_peak,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = peak_table_notes,
  output = file.path(output_dir, "reg_peak_cohort_models_presentation.html")
)

peak_tidy <- bind_rows(
  make_coef_plot_data(m_peak_early_marriage, "Early marriage before 18", "binary"),
  make_coef_plot_data(m_peak_early_birth, "First birth before 20", "binary"),
  make_coef_plot_data(m_peak_children, "Children ever born", "count")
)

readr::write_csv(
  peak_tidy,
  file.path(output_dir, "reg_peak_cohort_tidy.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 12) Peak-cohort coefficient plot
# ------------------------------------------------------------------

peak_plot_data <- peak_tidy %>%
  filter(term == "peak_1975_1979") %>%
  mutate(
    estimate_plot = if_else(outcome_type == "binary", 100 * estimate, estimate),
    conf.low_plot = if_else(outcome_type == "binary", 100 * conf.low, conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high),
    outcome_label = model
  )

p_peak <- ggplot(
  peak_plot_data,
  aes(
    x = outcome_label,
    y = estimate_plot,
    ymin = conf.low_plot,
    ymax = conf.high_plot
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(size = 0.7) +
  coord_flip() +
  labs(
    title = "Adjusted difference for the 1975-1979 peak cohort",
    subtitle = paste0(
      "Compared with adjacent cohorts 1970-1974 and 1980-1984; women age ",
      main_age_cutoff,
      "+"
    ),
    x = NULL,
    y = "Coefficient: percentage points for binary outcomes; children for fertility"
  ) +
  plot_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

save_plot_png_16x9("fig_reg_peak_cohort_coefficients.png", p_peak)

# ------------------------------------------------------------------
# 13) Sequential peak-cohort models
# ------------------------------------------------------------------

fit_peak_sequence <- function(outcome_var) {
  list(
    "1. Peak only" = survey::svyglm(
      reformulate(c("peak_1975_1979"), response = outcome_var),
      design = design_peak,
      family = gaussian()
    ),
    "2. + survey round" = survey::svyglm(
      reformulate(c("peak_1975_1979", "survey_round"), response = outcome_var),
      design = design_peak,
      family = gaussian()
    ),
    "3. + residence + region" = survey::svyglm(
      reformulate(
        c("peak_1975_1979", "survey_round", "residence_clean", "region"),
        response = outcome_var
      ),
      design = design_peak,
      family = gaussian()
    ),
    "4. + education" = survey::svyglm(
      reformulate(
        c("peak_1975_1979", "survey_round", "residence_clean", "region", "education_3cat"),
        response = outcome_var
      ),
      design = design_peak,
      family = gaussian()
    ),
    "5. + wealth" = survey::svyglm(
      reformulate(
        c("peak_1975_1979", "survey_round", "residence_clean", "region", "education_3cat", "wealth_3cat"),
        response = outcome_var
      ),
      design = design_peak,
      family = gaussian()
    )
  )
}

extract_peak_sequence <- function(model_list, outcome_label, outcome_type) {
  purrr::imap_dfr(
    model_list,
    ~ broom::tidy(.x, conf.int = TRUE) %>%
      filter(term == "peak_1975_1979") %>%
      mutate(
        specification = .y,
        outcome_label = outcome_label,
        outcome_type = outcome_type
      )
  )
}

m_seq_early_marriage <- fit_peak_sequence("early_marriage")
m_seq_early_birth <- fit_peak_sequence("early_birth")
m_seq_children <- fit_peak_sequence("children_ever_born")

seq_peak_tidy <- bind_rows(
  extract_peak_sequence(m_seq_early_marriage, "Early marriage before 18", "binary"),
  extract_peak_sequence(m_seq_early_birth, "First birth before 20", "binary"),
  extract_peak_sequence(m_seq_children, "Children ever born", "count")
) %>%
  mutate(
    specification = factor(
      specification,
      levels = c(
        "1. Peak only",
        "2. + survey round",
        "3. + residence + region",
        "4. + education",
        "5. + wealth"
      )
    ),
    estimate_plot = if_else(outcome_type == "binary", 100 * estimate, estimate),
    conf.low_plot = if_else(outcome_type == "binary", 100 * conf.low, conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high),
    std.error_plot = if_else(outcome_type == "binary", 100 * std.error, std.error)
  )

readr::write_csv(
  seq_peak_tidy,
  file.path(output_dir, "reg_peak_sequential_tidy.csv"),
  na = ""
)

seq_peak_compact <- seq_peak_tidy %>%
  mutate(
    stars = case_when(
      p.value < 0.01 ~ "***",
      p.value < 0.05 ~ "**",
      p.value < 0.10 ~ "*",
      TRUE ~ ""
    ),
    estimate_with_se = case_when(
      outcome_type == "binary" ~ sprintf("%.1f%s (%.1f)", estimate_plot, stars, std.error_plot),
      outcome_type == "count" ~ sprintf("%.3f%s (%.3f)", estimate_plot, stars, std.error_plot)
    )
  ) %>%
  select(specification, outcome_label, estimate_with_se) %>%
  tidyr::pivot_wider(
    names_from = outcome_label,
    values_from = estimate_with_se
  )

readr::write_csv(
  seq_peak_compact,
  file.path(output_dir, "reg_peak_sequential_compact_table.csv"),
  na = ""
)

coef_map_seq <- c(
  "peak_1975_1979" = "Peak cohort: 1975--1979"
)

seq_notes_binary <- c(
  "Survey-weighted OLS/LPM models restricted to adjacent cohorts: 1970--1974, 1975--1979, and 1980--1984.",
  "Only the coefficient on the 1975--1979 peak-cohort indicator is shown.",
  "Coefficients are in probability units; multiply by 100 for percentage-point differences.",
  "The sequence shows how the peak-cohort coefficient changes as controls are added.",
  "All models are descriptive adjusted associations, not causal estimates."
)

seq_notes_children <- c(
  "Survey-weighted OLS models restricted to adjacent cohorts: 1970--1974, 1975--1979, and 1980--1984.",
  "Only the coefficient on the 1975--1979 peak-cohort indicator is shown.",
  "Coefficients are differences in average number of children ever born.",
  "The sequence shows how the peak-cohort coefficient changes as controls are added.",
  "All models are descriptive adjusted associations, not causal estimates."
)

seq_add_rows_marriage <- make_seq_add_rows(m_seq_early_marriage)
seq_add_rows_birth <- make_seq_add_rows(m_seq_early_birth)
seq_add_rows_children <- make_seq_add_rows(m_seq_children)

modelsummary::modelsummary(
  m_seq_early_marriage,
  title = "Sequential peak-cohort models: early marriage before 18",
  coef_map = coef_map_seq,
  add_rows = seq_add_rows_marriage,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = seq_notes_binary,
  output = file.path(output_dir, "reg_peak_sequential_early_marriage.tex")
)

modelsummary::modelsummary(
  m_seq_early_marriage,
  title = "Sequential peak-cohort models: early marriage before 18",
  coef_map = coef_map_seq,
  add_rows = seq_add_rows_marriage,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = seq_notes_binary,
  output = file.path(output_dir, "reg_peak_sequential_early_marriage.html")
)

modelsummary::modelsummary(
  m_seq_early_birth,
  title = "Sequential peak-cohort models: first birth before 20",
  coef_map = coef_map_seq,
  add_rows = seq_add_rows_birth,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = seq_notes_binary,
  output = file.path(output_dir, "reg_peak_sequential_early_birth.tex")
)

modelsummary::modelsummary(
  m_seq_early_birth,
  title = "Sequential peak-cohort models: first birth before 20",
  coef_map = coef_map_seq,
  add_rows = seq_add_rows_birth,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = seq_notes_binary,
  output = file.path(output_dir, "reg_peak_sequential_early_birth.html")
)

modelsummary::modelsummary(
  m_seq_children,
  title = "Sequential peak-cohort models: children ever born",
  coef_map = coef_map_seq,
  add_rows = seq_add_rows_children,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = seq_notes_children,
  output = file.path(output_dir, "reg_peak_sequential_children.tex")
)

modelsummary::modelsummary(
  m_seq_children,
  title = "Sequential peak-cohort models: children ever born",
  coef_map = coef_map_seq,
  add_rows = seq_add_rows_children,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = seq_notes_children,
  output = file.path(output_dir, "reg_peak_sequential_children.html")
)

p_seq_peak <- ggplot(
  seq_peak_tidy,
  aes(
    x = specification,
    y = estimate_plot,
    ymin = conf.low_plot,
    ymax = conf.high_plot,
    group = 1
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(size = 0.6) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ outcome_label, scales = "free_y") +
  labs(
    title = "Does the 1975-1979 spike change after adding controls?",
    subtitle = paste0(
      "Sequential survey-weighted OLS/LPM models; adjacent cohorts only; women age ",
      main_age_cutoff,
      "+"
    ),
    x = "Model specification",
    y = "Peak-cohort coefficient: percentage points for binary outcomes; children for fertility"
  ) +
  plot_theme

save_plot_png_16x9("fig_reg_peak_sequential_coefficients.png", p_seq_peak)

# ------------------------------------------------------------------
# 14) Peak cohort x rural/urban residence interaction
# ------------------------------------------------------------------

formula_peak_res_early_marriage <- early_marriage ~
  peak_1975_1979 * residence_clean +
  survey_round + education_3cat + wealth_3cat + region

formula_peak_res_early_birth <- early_birth ~
  peak_1975_1979 * residence_clean +
  survey_round + education_3cat + wealth_3cat + region

formula_peak_res_children <- children_ever_born ~
  peak_1975_1979 * residence_clean +
  survey_round + education_3cat + wealth_3cat + region

m_peak_res_early_marriage <- survey::svyglm(
  formula_peak_res_early_marriage,
  design = design_peak,
  family = gaussian()
)

m_peak_res_early_birth <- survey::svyglm(
  formula_peak_res_early_birth,
  design = design_peak,
  family = gaussian()
)

m_peak_res_children <- survey::svyglm(
  formula_peak_res_children,
  design = design_peak,
  family = gaussian()
)

peak_res_models <- list(
  "Early marriage before 18" = m_peak_res_early_marriage,
  "First birth before 20" = m_peak_res_early_birth,
  "Children ever born" = m_peak_res_children
)

coef_map_peak_res <- c(
  "peak_1975_1979" = "Peak cohort: 1975--1979",
  "residence_cleanRural" = "Residence: rural",
  "peak_1975_1979:residence_cleanRural" = "Peak cohort $\\times$ rural",
  "education_3catSecondary" = "Education: secondary",
  "education_3catHigher" = "Education: higher",
  "wealth_3catMiddle" = "Wealth: middle",
  "wealth_3catRich" = "Wealth: rich"
)

add_rows_peak_res <- data.frame(
  term = c(
    "Comparison group",
    "Adjacent cohorts included",
    "Reference residence",
    "Reference education",
    "Reference wealth",
    "Survey-round fixed effects",
    "Region fixed effects",
    "Survey design",
    "Sample"
  ),
  check.names = FALSE
)

for (m in names(peak_res_models)) {
  add_rows_peak_res[[m]] <- c(
    "1970--1974 and 1980--1984",
    "1970--1974, 1975--1979, 1980--1984",
    "Urban",
    "Primary or less",
    "Poor",
    "Yes",
    "Yes",
    "Pooled DHS weights, PSU, strata",
    paste0("Women age ", main_age_cutoff, "+")
  )
}

peak_res_notes <- c(
  "Survey-weighted OLS/LPM models restricted to adjacent cohorts.",
  "The interaction tests whether the 1975--1979 peak-cohort difference is larger among rural women than urban women.",
  "Binary outcomes are linear probability models; coefficients can be multiplied by 100 for percentage-point differences.",
  "This is descriptive heterogeneity analysis, not causal identification."
)

modelsummary::modelsummary(
  peak_res_models,
  title = "Peak-cohort by residence interaction models",
  coef_map = coef_map_peak_res,
  add_rows = add_rows_peak_res,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = peak_res_notes,
  output = file.path(output_dir, "reg_peak_residence_interaction_models_presentation.tex")
)

modelsummary::modelsummary(
  peak_res_models,
  title = "Peak-cohort by residence interaction models",
  coef_map = coef_map_peak_res,
  add_rows = add_rows_peak_res,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = peak_res_notes,
  output = file.path(output_dir, "reg_peak_residence_interaction_models_presentation.html")
)

peak_res_tidy <- bind_rows(
  make_coef_plot_data(m_peak_res_early_marriage, "Early marriage before 18", "binary"),
  make_coef_plot_data(m_peak_res_early_birth, "First birth before 20", "binary"),
  make_coef_plot_data(m_peak_res_children, "Children ever born", "count")
)

readr::write_csv(
  peak_res_tidy,
  file.path(output_dir, "reg_peak_residence_interaction_tidy.csv"),
  na = ""
)

# ------------------------------------------------------------------
# Visualization: adjusted predicted outcomes from peak x residence models
# ------------------------------------------------------------------
# This figure shows adjusted predicted outcomes for:
#   - adjacent cohorts: 1970-1974 and 1980-1984
#   - peak cohort: 1975-1979
# separately for urban and rural women.
#
# Predictions are marginal-standardized:
# for each residence/peak group, we keep the observed distribution of
# survey round, education, wealth, and region from reg_peak, and only
# set peak_1975_1979 and residence_clean to the desired values.
#
# This is easier to explain on slides than raw interaction coefficients.

adjusted_predictions_peak_residence <- function(model, model_label, outcome_type) {
  
  make_prediction <- function(peak_value, residence_value) {
    
    newdata <- reg_peak %>%
      mutate(
        peak_1975_1979 = peak_value,
        residence_clean = factor(
          residence_value,
          levels = levels(reg_peak$residence_clean)
        )
      )
    
    # Build the model matrix for the new data.
    # delete.response() removes the dependent variable from the formula terms.
    X <- model.matrix(
      delete.response(terms(model)),
      data = newdata
    )
    
    # Weighted average design row, standardizing over observed covariates.
    w <- newdata$weight_pooled
    keep <- !is.na(w) & is.finite(w) & w > 0
    
    X_bar <- colSums(X[keep, , drop = FALSE] * w[keep]) / sum(w[keep])
    
    b <- coef(model)
    V <- vcov(model)
    
    # Align columns in case model.matrix contains columns not estimated
    # or estimated coefficients are a subset.
    common_names <- intersect(names(b), names(X_bar))
    
    X_bar <- X_bar[common_names]
    b <- b[common_names]
    V <- V[common_names, common_names, drop = FALSE]
    
    estimate <- sum(X_bar * b)
    std_error <- sqrt(as.numeric(t(X_bar) %*% V %*% X_bar))
    
    tibble::tibble(
      model = model_label,
      outcome_type = outcome_type,
      peak_status = if_else(
        peak_value == 1,
        "1975-1979 peak cohort",
        "Adjacent cohorts"
      ),
      residence = residence_value,
      estimate = estimate,
      std.error = std_error,
      conf.low = estimate - 1.96 * std_error,
      conf.high = estimate + 1.96 * std_error
    )
  }
  
  bind_rows(
    make_prediction(0, "Urban"),
    make_prediction(1, "Urban"),
    make_prediction(0, "Rural"),
    make_prediction(1, "Rural")
  )
}

peak_res_pred <- bind_rows(
  adjusted_predictions_peak_residence(
    m_peak_res_early_marriage,
    "Early marriage before 18",
    "binary"
  ),
  adjusted_predictions_peak_residence(
    m_peak_res_early_birth,
    "First birth before 20",
    "binary"
  ),
  adjusted_predictions_peak_residence(
    m_peak_res_children,
    "Children ever born",
    "count"
  )
) %>%
  mutate(
    peak_status = factor(
      peak_status,
      levels = c("Adjacent cohorts", "1975-1979 peak cohort")
    ),
    residence = factor(residence, levels = c("Urban", "Rural")),
    estimate_plot = if_else(outcome_type == "binary", 100 * estimate, estimate),
    conf.low_plot = if_else(outcome_type == "binary", 100 * conf.low, conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high)
  )

readr::write_csv(
  peak_res_pred,
  file.path(output_dir, "reg_peak_residence_adjusted_predictions.csv"),
  na = ""
)

p_peak_res_predictions <- ggplot(
  peak_res_pred,
  aes(
    x = peak_status,
    y = estimate_plot,
    ymin = conf.low_plot,
    ymax = conf.high_plot,
    color = residence,
    group = residence
  )
) +
  geom_pointrange(
    position = position_dodge(width = 0.35),
    size = 0.7
  ) +
  geom_line(
    position = position_dodge(width = 0.35),
    linewidth = 0.8
  ) +
  facet_wrap(~ model, scales = "free_y") +
  labs(
    title = "Adjusted family-formation outcomes by peak cohort and residence",
    subtitle = paste0(
      "Marginal predictions from peak cohort × residence models; adjacent cohorts only; women age ",
      main_age_cutoff,
      "+"
    ),
    x = NULL,
    y = "Adjusted prediction: percent for binary outcomes; children for fertility",
    color = "Residence"
  ) +
  plot_theme +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

save_plot_png_16x9(
  "fig_reg_peak_residence_adjusted_predictions.png",
  p_peak_res_predictions
)

# ------------------------------------------------------------------
# 15) Implied peak-cohort effects by residence
# ------------------------------------------------------------------

lincom_peak_by_residence <- function(model, model_label, outcome_type) {
  b <- coef(model)
  V <- vcov(model)

  coef_names <- names(b)

  peak_term <- "peak_1975_1979"
  interaction_candidates <- c(
    "peak_1975_1979:residence_cleanRural",
    "residence_cleanRural:peak_1975_1979"
  )
  interaction_term <- interaction_candidates[
    interaction_candidates %in% coef_names
  ][1]

  if (!peak_term %in% coef_names) {
    stop("Could not find peak_1975_1979 coefficient in model.")
  }

  make_lc <- function(residence_group) {
    L <- rep(0, length(b))
    names(L) <- coef_names
    L[peak_term] <- 1

    if (residence_group == "Rural") {
      if (is.na(interaction_term)) {
        stop("Could not find peak x rural interaction term in model.")
      }
      L[interaction_term] <- 1
    }

    est <- sum(L * b)
    se <- sqrt(as.numeric(t(L) %*% V %*% L))
    ci_low <- est - 1.96 * se
    ci_high <- est + 1.96 * se
    p_val <- 2 * stats::pnorm(abs(est / se), lower.tail = FALSE)

    tibble::tibble(
      model = model_label,
      outcome_type = outcome_type,
      residence = residence_group,
      estimate = est,
      std.error = se,
      conf.low = ci_low,
      conf.high = ci_high,
      p.value = p_val
    )
  }

  bind_rows(
    make_lc("Urban"),
    make_lc("Rural")
  )
}

peak_by_residence_effects <- bind_rows(
  lincom_peak_by_residence(m_peak_res_early_marriage, "Early marriage before 18", "binary"),
  lincom_peak_by_residence(m_peak_res_early_birth, "First birth before 20", "binary"),
  lincom_peak_by_residence(m_peak_res_children, "Children ever born", "count")
) %>%
  mutate(
    estimate_plot = if_else(outcome_type == "binary", 100 * estimate, estimate),
    conf.low_plot = if_else(outcome_type == "binary", 100 * conf.low, conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high),
    std.error_plot = if_else(outcome_type == "binary", 100 * std.error, std.error)
  )

readr::write_csv(
  peak_by_residence_effects,
  file.path(output_dir, "reg_peak_effect_by_residence.csv"),
  na = ""
)

p_peak_res_effect <- ggplot(
  peak_by_residence_effects,
  aes(
    x = residence,
    y = estimate_plot,
    ymin = conf.low_plot,
    ymax = conf.high_plot
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(size = 0.7) +
  facet_wrap(~ model, scales = "free_y") +
  labs(
    title = "Is the 1975-1979 spike stronger in rural areas?",
    subtitle = paste0(
      "Implied peak-cohort coefficient by residence; adjacent cohorts only; women age ",
      main_age_cutoff,
      "+"
    ),
    x = NULL,
    y = "Peak-cohort coefficient: percentage points for binary outcomes; children for fertility"
  ) +
  plot_theme

save_plot_png_16x9("fig_reg_peak_effect_by_residence.png", p_peak_res_effect)
# ------------------------------------------------------------------
# 8b) Extended models with partner violence acceptance index
# ------------------------------------------------------------------
# These models add the partner violence acceptance index to the main
# family-formation specification.
#
# Important interpretation:
# - This is an extended/contextual model, not the preferred causal model.
# - The partner violence index is measured at interview time.
# - Therefore, it should not be interpreted as causing early marriage or fertility.
#
# Index:
# partner_violence_acceptance_index ranges from 0 to 5.
# It counts in how many of five DHS circumstances the respondent says
# partner violence / wife beating is justified.
#
# For binary outcomes:
# a coefficient of 0.01 means a 1 percentage-point difference associated
# with accepting partner violence in one additional circumstance.

reg_data_pv <- reg_data %>%
  filter(
    !is.na(partner_violence_acceptance_index),
    partner_violence_acceptance_index >= 0,
    partner_violence_acceptance_index <= 5
  )

cat("\nExtended partner-violence-index sample:\n")
cat("Rows:", nrow(reg_data_pv), "\n")

design_pv <- survey::svydesign(
  ids = ~psu_pooled,
  strata = ~strata_pooled,
  weights = ~weight_pooled,
  data = reg_data_pv,
  nest = TRUE
)

formula_pv_early_marriage <- early_marriage ~
  birth_cohort_5y + survey_round +
  education_3cat + residence_clean + wealth_3cat + region +
  partner_violence_acceptance_index

formula_pv_early_birth <- early_birth ~
  birth_cohort_5y + survey_round +
  education_3cat + residence_clean + wealth_3cat + region +
  partner_violence_acceptance_index

formula_pv_children <- children_ever_born ~
  birth_cohort_5y + survey_round +
  education_3cat + residence_clean + wealth_3cat + region +
  partner_violence_acceptance_index

m_pv_early_marriage <- survey::svyglm(
  formula_pv_early_marriage,
  design = design_pv,
  family = gaussian()
)

m_pv_early_birth <- survey::svyglm(
  formula_pv_early_birth,
  design = design_pv,
  family = gaussian()
)

m_pv_children <- survey::svyglm(
  formula_pv_children,
  design = design_pv,
  family = gaussian()
)

pv_models <- list(
  "Early marriage before 18" = m_pv_early_marriage,
  "First birth before 20" = m_pv_early_birth,
  "Children ever born" = m_pv_children
)

coef_map_pv <- c(
  coef_map_main,
  "partner_violence_acceptance_index" = "Partner violence acceptance index"
)

add_rows_pv <- data.frame(
  term = c(
    "Reference cohort",
    "Reference education",
    "Reference residence",
    "Reference wealth",
    "Survey-round fixed effects",
    "Region fixed effects",
    "Survey design",
    "Sample",
    "Interpretation of PV index"
  ),
  check.names = FALSE
)

for (m in names(pv_models)) {
  add_rows_pv[[m]] <- c(
    cohort_levels[1],
    "Primary or less",
    "Urban",
    "Poor",
    "Yes",
    "Yes",
    "Pooled DHS weights, PSU, strata",
    paste0("Women age ", main_age_cutoff, "+ with observed PV index"),
    "One additional accepted circumstance, 0--5 scale"
  )
}

pv_table_notes <- c(
  "Survey-weighted OLS/LPM models using pooled Tajikistan DHS 2012, 2017, and 2023.",
  "The partner violence acceptance index ranges from 0 to 5 and counts how many wife-beating justification items the respondent accepts.",
  "Binary outcomes are linear probability models; coefficients can be multiplied by 100 for percentage-point differences.",
  "The partner violence index is measured at interview time, so this model should be interpreted as contextual/descriptive, not causal."
)

modelsummary::modelsummary(
  pv_models,
  title = "Extended models with partner violence acceptance index",
  coef_map = coef_map_pv,
  add_rows = add_rows_pv,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = pv_table_notes,
  output = file.path(output_dir, "reg_partner_violence_extended_models_presentation.tex")
)

modelsummary::modelsummary(
  pv_models,
  title = "Extended models with partner violence acceptance index",
  coef_map = coef_map_pv,
  add_rows = add_rows_pv,
  gof_map = gof_map_simple,
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  fmt = 3,
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  notes = pv_table_notes,
  output = file.path(output_dir, "reg_partner_violence_extended_models_presentation.html")
)

pv_tidy <- bind_rows(
  make_coef_plot_data(m_pv_early_marriage, "Early marriage before 18", "binary"),
  make_coef_plot_data(m_pv_early_birth, "First birth before 20", "binary"),
  make_coef_plot_data(m_pv_children, "Children ever born", "count")
)

readr::write_csv(
  pv_tidy,
  file.path(output_dir, "reg_partner_violence_extended_tidy.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 8c) Plot partner-violence-index coefficient
# ------------------------------------------------------------------

pv_coef_plot_data <- pv_tidy %>%
  filter(term == "partner_violence_acceptance_index") %>%
  mutate(
    estimate_plot = if_else(outcome_type == "binary", 100 * estimate, estimate),
    conf.low_plot = if_else(outcome_type == "binary", 100 * conf.low, conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high),
    outcome_label = model
  )

p_pv_coef <- ggplot(
  pv_coef_plot_data,
  aes(
    x = outcome_label,
    y = estimate_plot,
    ymin = conf.low_plot,
    ymax = conf.high_plot
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(size = 0.7) +
  coord_flip() +
  labs(
    title = "Partner violence acceptance and family-formation outcomes",
    subtitle = paste0(
      "Coefficient on partner violence acceptance index, 0--5 scale; women age ",
      main_age_cutoff,
      "+"
    ),
    x = NULL,
    y = "Coefficient: percentage points for binary outcomes; children for fertility"
  ) +
  plot_theme +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

save_plot_png_16x9(
  "fig_reg_partner_violence_index_coefficients.png",
  p_pv_coef
)
# ------------------------------------------------------------------
# 16) Console summary
# ------------------------------------------------------------------

cat("\nRegression outputs saved to Outputs:\n")

cat("\nMain adjusted models:\n")
cat(" - reg_main_family_formation_models_presentation.tex\n")
cat(" - reg_main_family_formation_models_presentation.html\n")
cat(" - reg_main_family_formation_tidy.csv\n")
cat(" - fig_reg_main_cohort_coefficients.png\n")

cat("\nPeak-cohort comparison:\n")
cat(" - reg_peak_cohort_models_presentation.tex\n")
cat(" - reg_peak_cohort_models_presentation.html\n")
cat(" - reg_peak_cohort_tidy.csv\n")
cat(" - fig_reg_peak_cohort_coefficients.png\n")

cat("\nSequential composition models:\n")
cat(" - reg_peak_sequential_early_marriage.tex\n")
cat(" - reg_peak_sequential_early_marriage.html\n")
cat(" - reg_peak_sequential_early_birth.tex\n")
cat(" - reg_peak_sequential_early_birth.html\n")
cat(" - reg_peak_sequential_children.tex\n")
cat(" - reg_peak_sequential_children.html\n")
cat(" - reg_peak_sequential_tidy.csv\n")
cat(" - reg_peak_sequential_compact_table.csv\n")
cat(" - fig_reg_peak_sequential_coefficients.png\n")

cat("\nPeak x residence heterogeneity:\n")
cat(" - reg_peak_residence_interaction_models_presentation.tex\n")
cat(" - reg_peak_residence_interaction_models_presentation.html\n")
cat(" - reg_peak_residence_interaction_tidy.csv\n")
cat(" - reg_peak_effect_by_residence.csv\n")
cat(" - fig_reg_peak_effect_by_residence.png\n")

cat("\nMain model specification:\n")
cat("DV ~ birth_cohort_5y + survey_round + education_3cat + residence_clean + wealth_3cat + region\n")

cat("\nPeak-cohort model specification:\n")
cat("DV ~ peak_1975_1979 + survey_round + education_3cat + residence_clean + wealth_3cat + region\n")

cat("\nSequential model idea:\n")
cat("Same DV; controls are added step by step to see whether the peak-cohort coefficient changes.\n")

cat("\nPeak x residence model idea:\n")
cat("DV ~ peak_1975_1979 * residence_clean + survey_round + education_3cat + wealth_3cat + region\n")

cat("\nInterpretation notes:\n")
cat(" - Binary outcomes are estimated as linear probability models.\n")
cat(" - Multiply binary-outcome coefficients by 100 to read them as percentage-point differences.\n")
cat(" - Children-ever-born coefficients are changes in the average number of children.\n")
cat(" - All models are descriptive adjusted associations, not causal estimates.\n")
















