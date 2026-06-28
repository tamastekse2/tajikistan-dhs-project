# ==================================================================
# 02_descriptives_presentation_figures_tajikistan_dhs.R
# Presentation-ready descriptive figures for Tajikistan DHS project
#
# This script follows directly from:
#   01_prepare_tajikistan_dhs_ir.R
#
# Input:
#   Outputs/tj_dhs_ir_all_waves_2012_2017_2023.csv
#
# ==================================================================

# ------------------------------------------------------------------
# 1) Packages
# ------------------------------------------------------------------

required_packages <- c(
  "tidyverse",
  "readr",
  "ggplot2",
  "scales",
  "stringr"
)


find_project_root <- function() {
  looks_like_project <- function(dir) {
    code_dir <- file.path(dir, "Code")
    if (!dir.exists(code_dir)) return(FALSE)
    has_outputs <- dir.exists(file.path(dir, "Outputs")) ||
      dir.exists(file.path(dir, "Data_raw")) ||
      dir.exists(file.path(dir, "Data_Raw"))
    if (!has_outputs) return(FALSE)
    r_files <- list.files(code_dir, pattern = "\\.[Rr]$")
    length(r_files) > 0
  }
  list_dirs_bounded <- function(base, max_depth) {
    if (max_depth <= 0 || !dir.exists(base)) return(character(0))
    kids <- tryCatch(
      list.dirs(base, recursive = FALSE, full.names = TRUE),
      error = function(e) character(0)
    )
    out <- kids
    for (k in kids) out <- c(out, list_dirs_bounded(k, max_depth - 1))
    out
  }
  search_dirs <- c(
    path.expand("~/Downloads"),
    path.expand("~/Desktop"),
    path.expand("~/Documents")
  )
  for (base in search_dirs) {
    if (!dir.exists(base)) next
    if (looks_like_project(base)) return(base)
    candidates <- list_dirs_bounded(base, max_depth = 3)
    for (s in candidates) if (looks_like_project(s)) return(s)
  }
  NULL
}

PROJECT_ROOT <- find_project_root()

if (is.null(PROJECT_ROOT)) {
  PROJECT_ROOT <- "/Users/teksetamas/Downloads/tajikistan_dhs_project"
}

cat("Using project folder:", PROJECT_ROOT, "\n")

# ------------------------------------------------------------------
# 2) Paths and data loading
# ------------------------------------------------------------------

output_dir <- file.path(PROJECT_ROOT, "Outputs")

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
# 3) Basic checks
# ------------------------------------------------------------------

required_vars <- c(
  "survey_round",
  "age",
  "birth_cohort_5y",
  "education",
  "residence",
  "children_ever_born",
  "early_marriage_before_18",
  "early_first_birth_before_20",
  "partner_violence_acceptance_index",
  "partner_violence_acceptance_share"
)

missing_vars <- setdiff(required_vars, names(dhs))

if (length(missing_vars) > 0) {
  stop(
    "The cleaned CSV is missing required variables:\n",
    paste(missing_vars, collapse = ", "),
    "\nCheck that 01_prepare_tajikistan_dhs_ir.R created the expected outputs."
  )
}

# Prefer pooled ID and pooled weight if the preparation file created them.
id_var <- if ("woman_id_pooled" %in% names(dhs)) "woman_id_pooled" else "woman_id"
weight_var <- if ("weight_pooled" %in% names(dhs)) "weight_pooled" else "weight"

if (!id_var %in% names(dhs)) {
  stop("No usable woman ID found. Expected woman_id_pooled or woman_id.")
}

if (!weight_var %in% names(dhs)) {
  stop("No usable weight found. Expected weight_pooled or weight.")
}

# ------------------------------------------------------------------
# 4) Helper functions
# ------------------------------------------------------------------

weighted_mean_safe <- function(x, w) {
  keep <- !is.na(x) & !is.na(w) & is.finite(x) & is.finite(w) & w > 0
  
  if (sum(keep) == 0) {
    return(NA_real_)
  }
  
  weighted.mean(x[keep], w = w[keep], na.rm = TRUE)
}

get_cohort_levels <- function(df) {
  df %>%
    filter(!is.na(birth_cohort_5y), birth_cohort_5y != "") %>%
    distinct(birth_cohort_5y) %>%
    mutate(
      cohort_start = as.integer(stringr::str_extract(as.character(birth_cohort_5y), "^\\d{4}"))
    ) %>%
    arrange(cohort_start) %>%
    pull(birth_cohort_5y) %>%
    as.character()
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

# ------------------------------------------------------------------
# 5) Clean analysis variables
# ------------------------------------------------------------------
main_age_cutoff <- 35
dhs_clean <- dhs %>%
  mutate(
    survey_round = as.integer(survey_round),
    age = as.numeric(age),
    birth_cohort_5y = as.character(birth_cohort_5y),
    
    weight_for_analysis = as.numeric(.data[[weight_var]]),
    woman_id_for_count = as.character(.data[[id_var]]),
    
    early_marriage_before_18 = as.numeric(early_marriage_before_18),
    early_first_birth_before_20 = as.numeric(early_first_birth_before_20),
    children_ever_born = as.numeric(children_ever_born),
    partner_violence_acceptance_index = as.numeric(partner_violence_acceptance_index),
    partner_violence_acceptance_share = as.numeric(partner_violence_acceptance_share),
    
    education_clean = stringr::str_to_lower(as.character(education)),
    education_3cat = case_when(
      education_clean %in% c("no education", "primary") ~ "Primary or less",
      education_clean %in% c("secondary") ~ "Secondary",
      education_clean %in% c("higher") ~ "Higher",
      TRUE ~ NA_character_
    ),
    education_3cat = factor(
      education_3cat,
      levels = c("Primary or less", "Secondary", "Higher")
    )
  )

# Main descriptive sample:
# age 35+ reduces censoring concerns for marriage, first birth, and children ever born.
main_sample <- dhs_clean %>%
  filter(
    age >= main_age_cutoff,
    !is.na(birth_cohort_5y),
    birth_cohort_5y != "",
    !is.na(weight_for_analysis),
    weight_for_analysis > 0
  )

cohort_levels <- get_cohort_levels(main_sample)

main_sample <- main_sample %>%
  mutate(
    birth_cohort_5y = factor(birth_cohort_5y, levels = cohort_levels)
  )

# ------------------------------------------------------------------
# 6) Figure 1:
# Early marriage and early first birth by birth cohort
# ------------------------------------------------------------------

fig1_data <- main_sample %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women = n_distinct(woman_id_for_count),
    w_pct_married_before_18 = 100 * weighted_mean_safe(
      early_marriage_before_18,
      weight_for_analysis
    ),
    w_pct_first_birth_before_20 = 100 * weighted_mean_safe(
      early_first_birth_before_20,
      weight_for_analysis
    ),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(w_pct_married_before_18, w_pct_first_birth_before_20),
    names_to = "outcome",
    values_to = "weighted_share"
  ) %>%
  mutate(
    outcome = recode(
      outcome,
      w_pct_married_before_18 = "Married before 18",
      w_pct_first_birth_before_20 = "First birth before 20"
    )
  )

war_cohort_label <- "1975-1979"
war_cohort_index <- match(war_cohort_label, cohort_levels)

p_fig1 <- ggplot(
  fig1_data,
  aes(
    x = birth_cohort_5y,
    y = weighted_share,
    color = outcome,
    group = outcome
  )
) +
  annotate(
    "rect",
    xmin = war_cohort_index - 0.5, xmax = war_cohort_index + 0.5,
    ymin = -Inf, ymax = Inf,
    fill = "grey70", alpha = 0.25
  ) +
  annotate(
    "text",
    x = war_cohort_index, y = Inf,
    label = "Civil war cohort\n(aged 13-22, 1992-1997)",
    vjust = 1.4, size = 3.1, color = "grey30"
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.6) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1, accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title = "Early marriage and early first birth by birth cohort",
    subtitle = paste0("Tajikistan DHS 2012, 2017, 2023 pooled; women age ", main_age_cutoff, "+"),
    x = "Birth cohort",
    y = "Weighted share",
    color = NULL
  ) +
  plot_theme

save_plot_png_16x9("fig1_family_formation_by_cohort.png", p_fig1)

readr::write_csv(
  fig1_data,
  file.path(output_dir, "fig1_family_formation_by_cohort_data.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 7) Figure 2:
# Early marriage and early first birth by birth cohort and education
# ------------------------------------------------------------------

fig2_data <- main_sample %>%
  filter(!is.na(education_3cat)) %>%
  group_by(birth_cohort_5y, education_3cat) %>%
  summarise(
    n_women = n_distinct(woman_id_for_count),
    w_pct_married_before_18 = 100 * weighted_mean_safe(
      early_marriage_before_18,
      weight_for_analysis
    ),
    w_pct_first_birth_before_20 = 100 * weighted_mean_safe(
      early_first_birth_before_20,
      weight_for_analysis
    ),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(w_pct_married_before_18, w_pct_first_birth_before_20),
    names_to = "outcome",
    values_to = "weighted_share"
  ) %>%
  mutate(
    outcome = recode(
      outcome,
      w_pct_married_before_18 = "Married before 18",
      w_pct_first_birth_before_20 = "First birth before 20"
    ),
    outcome = factor(
      outcome,
      levels = c("Married before 18", "First birth before 20")
    )
  )

p_fig2 <- ggplot(
  fig2_data,
  aes(
    x = birth_cohort_5y,
    y = weighted_share,
    color = education_3cat,
    group = education_3cat
  )
) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.3) +
  facet_wrap(~ outcome, nrow = 1) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1, accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title = "Early family formation by education",
    subtitle = paste0("Tajikistan DHS 2012, 2017, 2023 pooled; women age ", main_age_cutoff, "+"),
    x = "Birth cohort",
    y = "Weighted share",
    color = "Education"
  ) +
  plot_theme

save_plot_png_16x9("fig2_family_formation_by_education.png", p_fig2)

readr::write_csv(
  fig2_data,
  file.path(output_dir, "fig2_family_formation_by_education_data.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 7b) Figure 2b:
# Early marriage and early first birth by birth cohort and residence
# ------------------------------------------------------------------

fig2b_data <- main_sample %>%
  filter(!is.na(residence), residence != "") %>%
  mutate(
    residence_clean = case_when(
      str_to_lower(as.character(residence)) %in% c("urban") ~ "Urban",
      str_to_lower(as.character(residence)) %in% c("rural") ~ "Rural",
      TRUE ~ as.character(residence)
    ),
    # NOTE: Rural listed first (not Urban) so it gets Dark2's first
    # color, matching education_3cat's "Primary or less" convention
    # (most-vulnerable group first = same color everywhere). This
    # relevel is local to this chart only -- it does not affect the
    # residence_clean used later in the regression models, which
    # still uses Urban as the reference category to match Table 1.
    residence_clean = factor(residence_clean, levels = c("Rural", "Urban"))
  ) %>%
  group_by(birth_cohort_5y, residence_clean) %>%
  summarise(
    n_women = n_distinct(woman_id_for_count),
    w_pct_married_before_18 = 100 * weighted_mean_safe(
      early_marriage_before_18,
      weight_for_analysis
    ),
    w_pct_first_birth_before_20 = 100 * weighted_mean_safe(
      early_first_birth_before_20,
      weight_for_analysis
    ),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(w_pct_married_before_18, w_pct_first_birth_before_20),
    names_to = "outcome",
    values_to = "weighted_share"
  ) %>%
  mutate(
    outcome = recode(
      outcome,
      w_pct_married_before_18 = "Married before 18",
      w_pct_first_birth_before_20 = "First birth before 20"
    ),
    outcome = factor(
      outcome,
      levels = c("Married before 18", "First birth before 20")
    )
  )

p_fig2b <- ggplot(
  fig2b_data,
  aes(
    x = birth_cohort_5y,
    y = weighted_share,
    color = residence_clean,
    group = residence_clean
  )
) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.3) +
  facet_wrap(~ outcome, nrow = 1) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1, accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title = "Early family formation by rural/urban residence",
    subtitle = paste0(
      "Tajikistan DHS 2012, 2017, 2023 pooled; women age ",
      main_age_cutoff,
      "+"
    ),
    x = "Birth cohort",
    y = "Weighted share",
    color = "Residence"
  ) +
  plot_theme

save_plot_png_16x9("fig2b_family_formation_by_residence.png", p_fig2b)

readr::write_csv(
  fig2b_data,
  file.path(output_dir, "fig2b_family_formation_by_residence_data.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 7c) Figure 2c:
# Early marriage and early first birth by birth cohort and wealth
# ------------------------------------------------------------------
# Built to match fig2/fig2b exactly: same Dark2 palette, same
# faceted-by-outcome layout. Wealth's "Poor" category is already
# listed first below, so it automatically gets Dark2's first color,
# consistent with education's "Primary or less first" convention --
# no extra relevel needed here (unlike fig2b's residence above).

fig2c_data <- main_sample %>%
  mutate(
    wealth_clean = stringr::str_to_lower(stringr::str_squish(as.character(wealth_quintile))),
    wealth_3cat = case_when(
      wealth_clean %in% c("poorest", "poorer") ~ "Poor",
      wealth_clean == "middle" ~ "Middle",
      wealth_clean %in% c("richer", "richest") ~ "Rich",
      TRUE ~ NA_character_
    ),
    wealth_3cat = factor(wealth_3cat, levels = c("Poor", "Middle", "Rich"))
  ) %>%
  filter(!is.na(wealth_3cat)) %>%
  group_by(birth_cohort_5y, wealth_3cat) %>%
  summarise(
    n_women = n_distinct(woman_id_for_count),
    w_pct_married_before_18 = 100 * weighted_mean_safe(
      early_marriage_before_18,
      weight_for_analysis
    ),
    w_pct_first_birth_before_20 = 100 * weighted_mean_safe(
      early_first_birth_before_20,
      weight_for_analysis
    ),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(w_pct_married_before_18, w_pct_first_birth_before_20),
    names_to = "outcome",
    values_to = "weighted_share"
  ) %>%
  mutate(
    outcome = recode(
      outcome,
      w_pct_married_before_18 = "Married before 18",
      w_pct_first_birth_before_20 = "First birth before 20"
    ),
    outcome = factor(
      outcome,
      levels = c("Married before 18", "First birth before 20")
    )
  )

p_fig2c <- ggplot(
  fig2c_data,
  aes(
    x = birth_cohort_5y,
    y = weighted_share,
    color = wealth_3cat,
    group = wealth_3cat
  )
) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.3) +
  facet_wrap(~ outcome, nrow = 1) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1, accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title = "Early family formation by wealth",
    subtitle = paste0(
      "Tajikistan DHS 2012, 2017, 2023 pooled; women age ",
      main_age_cutoff,
      "+"
    ),
    x = "Birth cohort",
    y = "Weighted share",
    color = "Wealth"
  ) +
  plot_theme

save_plot_png_16x9("fig2c_family_formation_by_wealth.png", p_fig2c)

readr::write_csv(
  fig2c_data,
  file.path(output_dir, "fig2c_family_formation_by_wealth_data.csv"),
  na = ""
)


# ------------------------------------------------------------------
# 8) Figure 3:
# Average children ever born by birth cohort
# ------------------------------------------------------------------

fig3_data <- main_sample %>%
  filter(
    !is.na(children_ever_born),
    is.finite(children_ever_born)
  ) %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women = n_distinct(woman_id_for_count),
    w_avg_children_ever_born = weighted_mean_safe(
      children_ever_born,
      weight_for_analysis
    ),
    .groups = "drop"
  )

p_fig3 <- ggplot(
  fig3_data,
  aes(
    x = birth_cohort_5y,
    y = w_avg_children_ever_born,
    group = 1
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.6) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(
    title = "Average children ever born by birth cohort",
    subtitle = paste0("Tajikistan DHS 2012, 2017, 2023 pooled; women age ", main_age_cutoff, "+"),
    x = "Birth cohort",
    y = "Weighted average number of children ever born"
  ) +
  plot_theme

save_plot_png_16x9("fig3_children_ever_born_by_cohort.png", p_fig3)

readr::write_csv(
  fig3_data,
  file.path(output_dir, "fig3_children_ever_born_by_cohort_data.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 8b) Figure 4:
# Partner violence acceptance share by birth cohort
# ------------------------------------------------------------------
# The partner violence acceptance share is the share of the five DHS
# wife-beating justification items accepted by the respondent.
#
# Range:
#   0 = accepts partner violence in no observed circumstance
#   1 = accepts partner violence in all observed circumstances
#
# Note:
# This variable is measured at interview time. Therefore, the figure describes
# current attitudes by respondent birth cohort, not historical gender norms
# at the time of marriage or first birth.

fig4_data <- main_sample %>%
  filter(
    !is.na(partner_violence_acceptance_share),
    is.finite(partner_violence_acceptance_share),
    partner_violence_acceptance_share >= 0,
    partner_violence_acceptance_share <= 1
  ) %>%
  group_by(birth_cohort_5y) %>%
  summarise(
    n_women = n_distinct(woman_id_for_count),
    w_partner_violence_acceptance_share = 100 * weighted_mean_safe(
      partner_violence_acceptance_share,
      weight_for_analysis
    ),
    .groups = "drop"
  )

p_fig4 <- ggplot(
  fig4_data,
  aes(
    x = birth_cohort_5y,
    y = w_partner_violence_acceptance_share,
    group = 1
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.6) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(scale = 1, accuracy = 1),
    limits = c(0, NA)
  ) +
  labs(
    title = "Partner violence acceptance by birth cohort",
    subtitle = paste0(
      "Tajikistan DHS 2012, 2017, 2023 pooled; women age ",
      main_age_cutoff,
      "+; measured at interview time"
    ),
    x = "Birth cohort",
    y = "Weighted average share of accepted circumstances"
  ) +
  plot_theme

save_plot_png_16x9("fig4_partner_violence_acceptance_share_by_cohort.png", p_fig4)

readr::write_csv(
  fig4_data,
  file.path(output_dir, "fig4_partner_violence_acceptance_share_by_cohort_data.csv"),
  na = ""
)

# ------------------------------------------------------------------
# 10) Basic descriptives table (LaTeX)
# ------------------------------------------------------------------
# Three-panel table:
#   A. Observations by survey wave (all ages + age 35+ sample)
#   B. Key outcomes (weighted means, women age 35+)
#   C. Unweighted observations by birth cohort (women age 35+)
# ------------------------------------------------------------------

invisible(lapply(c("knitr", "kableExtra"), function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}))

waves <- sort(unique(dhs_clean$survey_round))

# --- Panel A: observations by survey wave ---

n_all_by_wave    <- sapply(waves, function(w) sum(dhs_clean$survey_round == w, na.rm = TRUE))
n_35plus_by_wave <- sapply(waves, function(w) sum(main_sample$survey_round == w, na.rm = TRUE))

panel_a <- data.frame(
  Statistic = c(
    "All women (age 15--49)",
    paste0("Women age ", main_age_cutoff, "+")
  ),
  matrix(
    c(
      formatC(n_all_by_wave,    format = "d", big.mark = ","),
      formatC(n_35plus_by_wave, format = "d", big.mark = ",")
    ),
    nrow = 2, byrow = TRUE,
    dimnames = list(NULL, as.character(waves))
  ),
  Total = c(
    formatC(nrow(dhs_clean),   format = "d", big.mark = ","),
    formatC(nrow(main_sample), format = "d", big.mark = ",")
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# --- Panel B: key outcomes (weighted, age 35+) ---

w35    <- main_sample$weight_for_analysis
wm35   <- function(x) weighted_mean_safe(x, w35)

ever_married <- !is.na(main_sample$age_first_marriage)
has_birth    <- !is.na(main_sample$age_first_birth)

panel_b_values <- c(
  sprintf("%.1f", 100 * wm35(as.numeric(ever_married))),
  sprintf("%.1f", 100 * wm35(as.numeric(!is.na(main_sample$children_ever_born) & main_sample$children_ever_born > 0))),
  sprintf("%.2f", wm35(main_sample$children_ever_born)),
  sprintf("%.1f", weighted_mean_safe(
    main_sample$age_first_marriage[ever_married],
    w35[ever_married]
  )),
  sprintf("%.1f", weighted_mean_safe(
    main_sample$age_first_birth[has_birth],
    w35[has_birth]
  )),
  sprintf("%.1f", 100 * wm35(main_sample$early_marriage_before_18)),
  sprintf("%.1f", 100 * wm35(main_sample$early_first_birth_before_20))
)

empty_wave_cols_b <- setNames(
  as.data.frame(matrix("", nrow = 7L, ncol = length(waves))),
  as.character(waves)
)

panel_b <- data.frame(
  Statistic = c(
    "Share ever married (\\%)",
    "Share with at least one child (\\%)",
    "Mean children ever born",
    "Mean age at first marriage (years)",
    "Mean age at first birth (years)",
    "Share married before age 18 (\\%)",
    "Share first birth before age 20 (\\%)"
  ),
  empty_wave_cols_b,
  Total = panel_b_values,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# --- Panel C: observations by birth cohort (age 35+) ---

cohort_counts <- main_sample %>%
  count(birth_cohort_5y, name = "n") %>%
  arrange(birth_cohort_5y)

empty_wave_cols_c <- setNames(
  as.data.frame(matrix("", nrow = nrow(cohort_counts), ncol = length(waves))),
  as.character(waves)
)

panel_c <- data.frame(
  Statistic = as.character(cohort_counts$birth_cohort_5y),
  empty_wave_cols_c,
  Total = formatC(cohort_counts$n, format = "d", big.mark = ","),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# --- Combine and export ---

full_table <- bind_rows(panel_a, panel_b, panel_c)

n_a <- nrow(panel_a)
n_b <- nrow(panel_b)
n_c <- nrow(panel_c)

kbl_out <- knitr::kable(
  full_table,
  format    = "latex",
  booktabs  = TRUE,
  linesep   = "",
  col.names = c("", as.character(waves), "Total / Pooled"),
  align     = c("l", rep("r", length(waves) + 1L)),
  caption   = paste0(
    "Sample overview and descriptive statistics --- ",
    "Tajikistan DHS 2012, 2017, 2023"
  ),
  label  = "tab:descriptives",
  escape = FALSE
) %>%
  kableExtra::kable_styling(
    latex_options = c("hold_position", "scale_down")
  ) %>%
  kableExtra::pack_rows(
    "A. Observations by survey wave",
    1L, n_a
  ) %>%
  kableExtra::pack_rows(
    paste0("B. Key outcomes --- women age ", main_age_cutoff, "+ (weighted means/shares)"),
    n_a + 1L,
    n_a + n_b
  ) %>%
  kableExtra::pack_rows(
    paste0("C. Observations by birth cohort --- women age ", main_age_cutoff, "+"),
    n_a + n_b + 1L,
    n_a + n_b + n_c
  ) %>%
  kableExtra::footnote(
    general = paste0(
      "Observations are unweighted counts. Shares and means use pooled DHS survey weights. ",
      "Panel B is restricted to women age ", main_age_cutoff, "+ to minimise censoring. ",
      "Age at first marriage is the weighted mean among ever-married women only. ",
      "Age at first birth is the weighted mean among women with at least one birth. ",
      "Early-marriage and early-birth shares exclude observations where the event ",
      "status could not be determined."
    ),
    general_title = "\\\\textit{Notes:} ",
    escape = FALSE
  )

writeLines(
  as.character(kbl_out),
  file.path(output_dir, "tab_descriptives_basic.tex")
)

cat("Saved: tab_descriptives_basic.tex\n")

# ------------------------------------------------------------------
# 11) Console summary
# ------------------------------------------------------------------

cat("\nPresentation figures saved to Outputs:\n")
cat(" - fig1_family_formation_by_cohort.png (war cohort shaded)\n")
cat(" - fig2_family_formation_by_education.png\n")
cat(" - fig2b_family_formation_by_residence.png\n")
cat(" - fig2c_family_formation_by_wealth.png\n")
cat(" - fig3_children_ever_born_by_cohort.png\n")
cat(" - fig4_partner_violence_acceptance_share_by_cohort.png\n")

cat("\nData used for figures saved to Outputs:\n")
cat(" - fig1_family_formation_by_cohort_data.csv\n")
cat(" - fig2_family_formation_by_education_data.csv\n")
cat(" - fig2b_family_formation_by_residence_data.csv\n")
cat(" - fig2c_family_formation_by_wealth_data.csv\n")
cat(" - fig3_children_ever_born_by_cohort_data.csv\n")
cat(" - fig4_partner_violence_acceptance_share_by_cohort_data.csv\n")

cat("\nDescriptives table saved to Outputs:\n")
cat(" - tab_descriptives_basic.tex\n")

cat("\nAnalysis choices:\n")
cat(" - Main sample: women age 35+\n")
cat(sprintf(" - Weight variable used: %s\n", weight_var))
cat(sprintf(" - ID variable used for unweighted counts: %s\n", id_var))
cat(" - Counts are unweighted; shares and means are weighted.\n")

# ------------------------------------------------------------------
# 12) Sequential cohort models -- all cohorts
# ------------------------------------------------------------------
# Same five-step specification sequence as the peak-cohort sequential
# robustness chart, but using all cohort dummies instead of the
# peak indicator. Shows how each cohort coefficient changes as
# controls are added.
# ------------------------------------------------------------------

invisible(lapply(c("survey", "broom", "purrr"), function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}))

seq_all_data <- main_sample %>%
  mutate(
    survey_round = factor(as.integer(survey_round)),

    residence_clean = case_when(
      stringr::str_to_lower(stringr::str_squish(as.character(residence))) == "urban" ~ "Urban",
      stringr::str_to_lower(stringr::str_squish(as.character(residence))) == "rural" ~ "Rural",
      TRUE ~ NA_character_
    ),
    residence_clean = factor(residence_clean, levels = c("Urban", "Rural")),

    wealth_clean = stringr::str_to_lower(stringr::str_squish(as.character(wealth_quintile))),
    wealth_3cat = case_when(
      wealth_clean %in% c("poorest", "poorer") ~ "Poor",
      wealth_clean %in% c("middle")            ~ "Middle",
      wealth_clean %in% c("richer", "richest") ~ "Rich",
      TRUE ~ NA_character_
    ),
    wealth_3cat = factor(wealth_3cat, levels = c("Poor", "Middle", "Rich")),

    region = factor(region),

    early_marriage = as.numeric(early_marriage_before_18),
    early_birth    = as.numeric(early_first_birth_before_20)
  ) %>%
  filter(
    !is.na(birth_cohort_5y),
    !is.na(education_3cat),
    !is.na(residence_clean),
    !is.na(wealth_3cat),
    !is.na(region),
    !is.na(weight_for_analysis),
    weight_for_analysis > 0
  )

design_seq_all <- survey::svydesign(
  ids     = ~psu_pooled,
  strata  = ~strata_pooled,
  weights = ~weight_for_analysis,
  data    = seq_all_data,
  nest    = TRUE
)

seq_all_spec_labels <- c(
  "1. Cohort only",
  "2. + survey round",
  "3. + residence + region",
  "4. + education",
  "5. + wealth"
)

fit_all_cohort_sequence <- function(outcome_var) {
  list(
    "1. Cohort only" = survey::svyglm(
      reformulate("birth_cohort_5y", response = outcome_var),
      design = design_seq_all, family = gaussian()
    ),
    "2. + survey round" = survey::svyglm(
      reformulate(c("birth_cohort_5y", "survey_round"), response = outcome_var),
      design = design_seq_all, family = gaussian()
    ),
    "3. + residence + region" = survey::svyglm(
      reformulate(
        c("birth_cohort_5y", "survey_round", "residence_clean", "region"),
        response = outcome_var
      ),
      design = design_seq_all, family = gaussian()
    ),
    "4. + education" = survey::svyglm(
      reformulate(
        c("birth_cohort_5y", "survey_round", "residence_clean", "region", "education_3cat"),
        response = outcome_var
      ),
      design = design_seq_all, family = gaussian()
    ),
    "5. + wealth" = survey::svyglm(
      reformulate(
        c("birth_cohort_5y", "survey_round", "residence_clean", "region",
          "education_3cat", "wealth_3cat"),
        response = outcome_var
      ),
      design = design_seq_all, family = gaussian()
    )
  )
}

extract_cohort_seq_all <- function(model_list, outcome_label, outcome_type) {
  purrr::imap_dfr(model_list, function(m, spec_name) {
    broom::tidy(m, conf.int = TRUE) %>%
      filter(term == "birth_cohort_5y1975-1979") %>%
      mutate(
        specification = spec_name,
        outcome_label = outcome_label,
        outcome_type  = outcome_type
      )
  })
}

m_seq_all_marriage <- fit_all_cohort_sequence("early_marriage")
m_seq_all_birth    <- fit_all_cohort_sequence("early_birth")
m_seq_all_children <- fit_all_cohort_sequence("children_ever_born")

seq_all_tidy <- bind_rows(
  extract_cohort_seq_all(m_seq_all_marriage, "Early marriage before 18", "binary"),
  extract_cohort_seq_all(m_seq_all_birth,    "First birth before 20",    "binary"),
  extract_cohort_seq_all(m_seq_all_children, "Children ever born",       "count")
) %>%
  mutate(
    specification  = factor(specification, levels = seq_all_spec_labels),
    estimate_plot  = if_else(outcome_type == "binary", 100 * estimate,  estimate),
    conf.low_plot  = if_else(outcome_type == "binary", 100 * conf.low,  conf.low),
    conf.high_plot = if_else(outcome_type == "binary", 100 * conf.high, conf.high),
    std.error_plot = if_else(outcome_type == "binary", 100 * std.error, std.error)
  )

readr::write_csv(
  seq_all_tidy,
  file.path(output_dir, "reg_seq_all_cohorts_tidy.csv"),
  na = ""
)

p_seq_all <- ggplot(
  seq_all_tidy,
  aes(
    x     = specification,
    y     = estimate_plot,
    ymin  = conf.low_plot,
    ymax  = conf.high_plot,
    group = 1
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(size = 0.6) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ outcome_label, scales = "free_y") +
  labs(
    title    = "Does the 1975-1979 spike change after adding controls? (full sample)",
    subtitle = paste0(
      "Sequential survey-weighted OLS/LPM; all cohorts vs. reference ",
      cohort_levels[1], "; women age ", main_age_cutoff, "+"
    ),
    x = "Model specification",
    y = "1975-1979 cohort coefficient: percentage points for binary; children for fertility"
  ) +
  plot_theme

save_plot_png_16x9("fig_reg_seq_all_cohorts_coefficients.png", p_seq_all)

cat("\nSequential all-cohort figure saved to Outputs:\n")
cat(" - fig_reg_seq_all_cohorts_coefficients.png\n")
cat(" - reg_seq_all_cohorts_tidy.csv\n")






