# Tajikistan DHS IR preparation script (2012, 2017, 2023)
# Install required packages
required_packages <- c("tidyverse", "haven", "janitor", "here", "survey", "scales")
new_packages <- required_packages[!required_packages %in% installed.packages()[, "Package"]]

suppressPackageStartupMessages({
  library(tidyverse)
  library(haven)
  library(janitor)
  library(here)
  library(survey)
  library(scales)
})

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

if (!dir.exists(PROJECT_ROOT) || !dir.exists(file.path(PROJECT_ROOT, "Code"))) {
  stop(
  

cat("Using project folder:", PROJECT_ROOT, "\n")

setwd(PROJECT_ROOT)
if (!file.exists(".here")) file.create(".here")
here::i_am(".here")

options(survey.lonely.psu = "adjust")

# ------------------------------------------------------------------
# 1) Setup paths and metadata
# ------------------------------------------------------------------
output_dir <- here::here("Outputs")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

survey_meta <- tibble::tribble(
  ~survey_round, ~individual_folder,
  2012L, "survey 2012/03 Individual",
  2017L, "survey 2017/04 Individual",
  2023L, "survey 2023/04 Individual"
)

resolve_individual_dir <- function(relative_path, survey_round) {
  # Building a list of candidate paths covering common naming variations.
  make_variants <- function(path) {
    unique(c(
      here::here(path),
      here::here("Data_raw", path),
      here::here("Data_Raw", path),
      here::here("Data raw", path),
      here::here(stringr::str_replace_all(path, c("Survey" = "survey"))),
      here::here(stringr::str_replace_all(path, c("survey" = "Survey"))),
      here::here("Data_raw", stringr::str_replace_all(path, c("Survey" = "survey"))),
      here::here("Data_raw", stringr::str_replace_all(path, c("survey" = "Survey"))),
      here::here(stringr::str_replace(path, "^Data_raw/", "")),
      here::here(stringr::str_replace_all(path, c("Survey" = "survey", "Data_raw/" = ""))),
      here::here(stringr::str_replace_all(path, c("survey" = "Survey", "Data_raw/" = "")))
    ))
  }

  candidates <- make_variants(relative_path)

  # swapping 03/04 Individual for either direction.
  alt_path <- dplyr::case_when(
    stringr::str_detect(relative_path, "03 Individual") ~ stringr::str_replace(relative_path, "03 Individual", "04 Individual"),
    stringr::str_detect(relative_path, "04 Individual") ~ stringr::str_replace(relative_path, "04 Individual", "03 Individual"),
    TRUE ~ relative_path
  )
  if (alt_path != relative_path) candidates <- unique(c(candidates, make_variants(alt_path)))

  existing <- candidates[!is.na(candidates) & dir.exists(candidates)]

  if (length(existing) == 0) {
    stop(
      sprintf(
        "No valid folder found for survey_round=%s.\nTried:\n%s",
        survey_round,
        paste(candidates, collapse = "\n")
      )
    )
  }

  existing[[1]]
}

find_ir_dta_file <- function(individual_dir) {
  all_dta <- list.files(
    path = individual_dir,
    pattern = "(?i)\\.dta$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(all_dta) == 0) {
    stop(sprintf("No .dta file found under: %s", individual_dir))
  }

  has_ir <- grepl("ir", basename(all_dta), ignore.case = TRUE) |
    grepl("ir", dirname(all_dta), ignore.case = TRUE)

  ir_dta <- all_dta[has_ir]

  if (length(ir_dta) == 0) {
    stop(sprintf("No IR .dta file found under: %s", individual_dir))
  }

  if (length(ir_dta) > 1) {
    preferred <- ir_dta[grepl("^[A-Z]{2}IR.*\\.dta$", basename(ir_dta), ignore.case = TRUE)]
    if (length(preferred) >= 1) {
      warning(sprintf("Multiple IR .dta files found in %s. Using: %s", individual_dir, preferred[[1]]))
      return(preferred[[1]])
    }
    warning(sprintf("Multiple IR .dta files found in %s. Using first: %s", individual_dir, ir_dta[[1]]))
  }

  ir_dta[[1]]
}

required_vars <- c(
  "v000", "v001", "v002", "v003", "caseid",
  "v005", "v021", "v022", "v023",
  "v007", "v010", "v012",
  "v024", "v025",
  "v106", "v149",
  "v190",
  "v511", "v212", "v221",
  "v201",
  "v743a", "v743b", "v743d", "v743f",
  "v744a", "v744b", "v744c", "v744d", "v744e"
)

required_vars <- tolower(required_vars)

load_one_ir <- function(survey_round, relative_folder) {
  folder_resolved <- resolve_individual_dir(relative_folder, survey_round)
  file_path <- find_ir_dta_file(folder_resolved)

  raw <- haven::read_dta(file_path) %>%
    janitor::clean_names()

  present_vars <- intersect(required_vars, names(raw))
  missing_vars <- setdiff(required_vars, names(raw))

  if (length(missing_vars) > 0) {
    for (v in missing_vars) raw[[v]] <- NA
  }

  cleaned <- raw %>%
    select(all_of(required_vars)) %>%
    mutate(
      survey_round = survey_round,
      loaded_file = basename(file_path),
      available_vars = paste(present_vars, collapse = ", ")
    )

  list(data = cleaned, file = file_path, present_vars = present_vars, missing_vars = missing_vars)
}

# ------------------------------------------------------------------
# 2) Load and append
# ------------------------------------------------------------------
loaded_list <- purrr::pmap(
  list(survey_meta$survey_round, survey_meta$individual_folder),
  load_one_ir
)

# Expected across DHS rounds: labelled metadata may differ by year.
tj_ir_raw <- suppressWarnings(purrr::map_dfr(loaded_list, "data"))

loaded_files_tbl <- tibble(
  survey_round = survey_meta$survey_round,
  file_path = purrr::map_chr(loaded_list, "file"),
  n_present = purrr::map_int(loaded_list, ~ length(.x$present_vars)),
  n_missing = purrr::map_int(loaded_list, ~ length(.x$missing_vars)),
  missing_vars = purrr::map_chr(loaded_list, ~ paste(.x$missing_vars, collapse = ", "))
)

# ------------------------------------------------------------------
# 3) Harmonize variables
# ------------------------------------------------------------------
to_label_factor <- function(x) {
  if (inherits(x, "haven_labelled") || inherits(x, "labelled")) {
    return(haven::as_factor(x, levels = "default"))
  }
  as.factor(x)
}

labelled_to_code <- function(x) {
  suppressWarnings(as.numeric(x))
}

labelled_to_label <- function(x) {
  if (inherits(x, "haven_labelled") || inherits(x, "labelled")) {
    return(as.character(haven::as_factor(x, levels = "default")))
  }
  as.character(x)
}

# Decision-making variables are originally categorical:
# 1 respondent alone
# 2 respondent + husband/partner
# 3 respondent + other person
# 4 husband/partner alone
# 5 someone else
# 6 other
# 7 husband/partner has no earnings, for husband's earnings item
# 8/9 and related values are missing/special codes.

recode_decision_participation <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_real_,
    x_num %in% c(8, 9, 98, 99, 998, 999) ~ NA_real_,
    x_num %in% c(1, 2, 3) ~ 1,
    x_num %in% c(4, 5) ~ 0,
    x_num %in% c(6, 7) ~ NA_real_,
    TRUE ~ NA_real_
  )
}

recode_decision_autonomy <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_real_,
    x_num %in% c(8, 9, 98, 99, 998, 999) ~ NA_real_,
    x_num == 1 ~ 1,
    x_num %in% c(2, 3) ~ 0.5,
    x_num %in% c(4, 5) ~ 0,
    x_num %in% c(6, 7) ~ NA_real_,
    TRUE ~ NA_real_
  )
}

recode_decision_category <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_character_,
    x_num %in% c(8, 9, 98, 99, 998, 999) ~ NA_character_,
    x_num == 1 ~ "sole",
    x_num %in% c(2, 3) ~ "joint",
    x_num %in% c(4, 5) ~ "no_role",
    x_num == 6 ~ "other_or_unclear",
    x_num == 7 ~ NA_character_,
    TRUE ~ NA_character_
  )
}

recode_decision_sole <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_real_,
    x_num %in% c(8, 9, 98, 99, 998, 999, 6, 7) ~ NA_real_,
    x_num == 1 ~ 1,
    x_num %in% c(2, 3, 4, 5) ~ 0,
    TRUE ~ NA_real_
  )
}

recode_decision_joint <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_real_,
    x_num %in% c(8, 9, 98, 99, 998, 999, 6, 7) ~ NA_real_,
    x_num %in% c(2, 3) ~ 1,
    x_num %in% c(1, 4, 5) ~ 0,
    TRUE ~ NA_real_
  )
}

recode_decision_no_role <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_real_,
    x_num %in% c(8, 9, 98, 99, 998, 999, 6, 7) ~ NA_real_,
    x_num %in% c(4, 5) ~ 1,
    x_num %in% c(1, 2, 3) ~ 0,
    TRUE ~ NA_real_
  )
}

# Wife-beating attitude variables are originally yes/no-style:
# 1 yes
# 0 no
# 8 don't know
# 9/missing/special codes missing.

recode_beating_justified <- function(x) {
  x_num <- suppressWarnings(as.numeric(x))
  case_when(
    is.na(x_num) ~ NA_real_,
    x_num %in% c(8, 9, 98, 99, 998, 999) ~ NA_real_,
    x_num == 1 ~ 1,
    x_num == 0 ~ 0,
    TRUE ~ NA_real_
  )
}

# Computing cohort breaks from observed data to avoid missing cohorts.
birth_year_tmp <- suppressWarnings(as.numeric(tj_ir_raw$v010))
survey_year_tmp <- suppressWarnings(as.numeric(tj_ir_raw$v007))
age_tmp <- suppressWarnings(as.numeric(tj_ir_raw$v012))
birth_year_for_breaks <- dplyr::coalesce(birth_year_tmp, survey_year_tmp - age_tmp)
cohort_min <- floor(min(birth_year_for_breaks, na.rm = TRUE) / 5) * 5
cohort_max <- ceiling((max(birth_year_for_breaks, na.rm = TRUE) + 1) / 5) * 5
cohort_breaks <- seq(cohort_min, cohort_max, by = 5)
cohort_labels <- paste0(head(cohort_breaks, -1), "-", tail(cohort_breaks, -1) - 1)

tj_ir_all <- tj_ir_raw %>%
  mutate(
    survey_year = suppressWarnings(as.numeric(v007)),
    survey_round = as.integer(survey_round),
    dhs_phase = as.character(v000),

    cluster = suppressWarnings(as.numeric(v001)),
    household = suppressWarnings(as.numeric(v002)),
    respondent_line = suppressWarnings(as.numeric(v003)),
    woman_id = as.character(caseid),

    woman_id_pooled = paste(survey_round, woman_id, sep = "_"),
    cluster_pooled = interaction(survey_round, cluster, drop = TRUE),
    household_pooled = interaction(survey_round, cluster, household, drop = TRUE),

    weight = suppressWarnings(as.numeric(v005)) / 1000000,

    psu = suppressWarnings(as.numeric(v021)),
    strata_v022 = suppressWarnings(as.numeric(v022)),
    strata_v023 = suppressWarnings(as.numeric(v023)),
    strata = dplyr::coalesce(strata_v022, strata_v023),

    psu_pooled = interaction(survey_round, psu, drop = TRUE),
    strata_pooled = interaction(survey_round, strata, drop = TRUE),

    birth_year = dplyr::coalesce(
      suppressWarnings(as.numeric(v010)),
      suppressWarnings(as.numeric(v007)) - suppressWarnings(as.numeric(v012))
    ),
    age = suppressWarnings(as.numeric(v012)),

    region = to_label_factor(v024),
    residence = to_label_factor(v025),
    education = to_label_factor(v106),
    education_detailed = to_label_factor(v149),
    wealth_quintile = to_label_factor(v190),

    children_ever_born = suppressWarnings(as.numeric(v201)),
    age_first_marriage = suppressWarnings(as.numeric(v511)),
    age_first_birth = suppressWarnings(as.numeric(v212)),
    marriage_to_first_birth_months = suppressWarnings(as.numeric(v221)),

    marriage_to_first_birth_months = case_when(
      marriage_to_first_birth_months %in% c(996, 997, 998, 999) ~ NA_real_,
      TRUE ~ marriage_to_first_birth_months
    ),

    birth_cohort_5y = cut(
      birth_year,
      breaks = cohort_breaks,
      labels = cohort_labels,
      include.lowest = TRUE,
      right = FALSE,
      ordered_result = TRUE
    ),

    # Early-event outcomes:
    # Known early events are coded as 1 even if the respondent is still below the threshold age.
    # Respondents below the threshold without the event remain NA because the event may still occur.
    early_marriage_before_18 = case_when(
      !is.na(age_first_marriage) & age_first_marriage < 18 ~ 1,
      age >= 18 & (is.na(age_first_marriage) | age_first_marriage >= 18) ~ 0,
      age < 18 ~ NA_real_,
      TRUE ~ NA_real_
    ),

    early_first_birth_before_20 = case_when(
      !is.na(age_first_birth) & age_first_birth < 20 ~ 1,
      age >= 20 & (is.na(age_first_birth) | age_first_birth >= 20) ~ 0,
      age < 20 ~ NA_real_,
      TRUE ~ NA_real_
    ),

    first_birth_within_24_months_marriage = case_when(
      !is.na(marriage_to_first_birth_months) & dplyr::between(marriage_to_first_birth_months, 0, 24) ~ 1,
      !is.na(marriage_to_first_birth_months) & marriage_to_first_birth_months > 24 ~ 0,
      TRUE ~ NA_real_
    ),

    # ------------------------------------------------------------------
    # Decision-making variables:
    # preserve original values and labels, then constructing components only.
    # No final decision-making index.
    # ------------------------------------------------------------------

    decision_healthcare_code = labelled_to_code(v743a),
    decision_healthcare_label = labelled_to_label(v743a),
    decision_healthcare_category = recode_decision_category(v743a),
    decision_healthcare_participates = recode_decision_participation(v743a),
    decision_healthcare_autonomy = recode_decision_autonomy(v743a),
    decision_healthcare_sole = recode_decision_sole(v743a),
    decision_healthcare_joint = recode_decision_joint(v743a),
    decision_healthcare_no_role = recode_decision_no_role(v743a),

    decision_large_purchases_code = labelled_to_code(v743b),
    decision_large_purchases_label = labelled_to_label(v743b),
    decision_large_purchases_category = recode_decision_category(v743b),
    decision_large_purchases_participates = recode_decision_participation(v743b),
    decision_large_purchases_autonomy = recode_decision_autonomy(v743b),
    decision_large_purchases_sole = recode_decision_sole(v743b),
    decision_large_purchases_joint = recode_decision_joint(v743b),
    decision_large_purchases_no_role = recode_decision_no_role(v743b),

    decision_family_visits_code = labelled_to_code(v743d),
    decision_family_visits_label = labelled_to_label(v743d),
    decision_family_visits_category = recode_decision_category(v743d),
    decision_family_visits_participates = recode_decision_participation(v743d),
    decision_family_visits_autonomy = recode_decision_autonomy(v743d),
    decision_family_visits_sole = recode_decision_sole(v743d),
    decision_family_visits_joint = recode_decision_joint(v743d),
    decision_family_visits_no_role = recode_decision_no_role(v743d),

    decision_husband_earnings_code = labelled_to_code(v743f),
    decision_husband_earnings_label = labelled_to_label(v743f),
    decision_husband_earnings_category = recode_decision_category(v743f),
    decision_husband_earnings_participates = recode_decision_participation(v743f),
    decision_husband_earnings_autonomy = recode_decision_autonomy(v743f),
    decision_husband_earnings_sole = recode_decision_sole(v743f),
    decision_husband_earnings_joint = recode_decision_joint(v743f),
    decision_husband_earnings_no_role = recode_decision_no_role(v743f),

    # ------------------------------------------------------------------
    # Wife-beating variables:
    # preserve original values and labels, then construct yes/no COMPONENTS only.
    # No final wife-beating index is calculated here.
    # ------------------------------------------------------------------

    beating_justified_goes_out_code = labelled_to_code(v744a),
    beating_justified_goes_out_label = labelled_to_label(v744a),
    beating_justified_goes_out_yes = recode_beating_justified(v744a),

    beating_justified_neglects_children_code = labelled_to_code(v744b),
    beating_justified_neglects_children_label = labelled_to_label(v744b),
    beating_justified_neglects_children_yes = recode_beating_justified(v744b),

    beating_justified_argues_code = labelled_to_code(v744c),
    beating_justified_argues_label = labelled_to_label(v744c),
    beating_justified_argues_yes = recode_beating_justified(v744c),

    beating_justified_refuses_sex_code = labelled_to_code(v744d),
    beating_justified_refuses_sex_label = labelled_to_label(v744d),
    beating_justified_refuses_sex_yes = recode_beating_justified(v744d),

        beating_justified_burns_food_code = labelled_to_code(v744e),
    beating_justified_burns_food_label = labelled_to_label(v744e),
    beating_justified_burns_food_yes = recode_beating_justified(v744e),

    # ------------------------------------------------------------------
    # Partner violence acceptance index
    # ------------------------------------------------------------------
    # This index is based on the five DHS wife-beating attitude items.
    #
    # Component variables are coded:
    #   1  = respondent says wife beating is justified
    #   0  = respondent says wife beating is not justified
    #   NA = missing / don't know / invalid
    #
    # partner_violence_acceptance_index:
    #   count of circumstances in which wife beating is accepted, range 0–5
    #
    # partner_violence_acceptance_share:
    #   share of non-missing circumstances in which wife beating is accepted, range 0–1
    #
    # If all five components are missing, both variables are set to NA.

    partner_violence_acceptance_nonmiss = rowSums(!is.na(across(c(
      beating_justified_goes_out_yes,
      beating_justified_neglects_children_yes,
      beating_justified_argues_yes,
      beating_justified_refuses_sex_yes,
      beating_justified_burns_food_yes
    )))),

    partner_violence_acceptance_index = if_else(
      partner_violence_acceptance_nonmiss > 0,
      rowSums(across(c(
        beating_justified_goes_out_yes,
        beating_justified_neglects_children_yes,
        beating_justified_argues_yes,
        beating_justified_refuses_sex_yes,
        beating_justified_burns_food_yes
      )), na.rm = TRUE),
      NA_real_
    ),

    partner_violence_acceptance_share = if_else(
      partner_violence_acceptance_nonmiss > 0,
      partner_violence_acceptance_index / partner_violence_acceptance_nonmiss,
      NA_real_
    )

  ) %>%
  group_by(survey_round) %>%
  mutate(
    weight_pooled = weight / mean(weight, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  filter(!is.na(age), dplyr::between(age, 15, 49)) %>%
  select(
    survey_year, survey_round, dhs_phase,
    cluster, household, respondent_line, woman_id,
    woman_id_pooled, cluster_pooled, household_pooled,
    weight, weight_pooled, psu, strata, psu_pooled, strata_pooled,
    birth_year, age, birth_cohort_5y,
    region, residence, education, education_detailed, wealth_quintile,
    children_ever_born,
    age_first_marriage, age_first_birth, marriage_to_first_birth_months,
    early_marriage_before_18, early_first_birth_before_20,
    first_birth_within_24_months_marriage,

    # Decision-making original values and labels.
    decision_healthcare_code, decision_healthcare_label, decision_healthcare_category,
    decision_large_purchases_code, decision_large_purchases_label, decision_large_purchases_category,
    decision_family_visits_code, decision_family_visits_label, decision_family_visits_category,
    decision_husband_earnings_code, decision_husband_earnings_label, decision_husband_earnings_category,

    # Decision-making component variables for later index construction.
    # Participation components: respondent alone or joint = 1; no role = 0.
    decision_healthcare_participates, decision_large_purchases_participates,
    decision_family_visits_participates, decision_husband_earnings_participates,

    # Autonomy components: respondent alone = 1; joint = 0.5; no role = 0.
    decision_healthcare_autonomy, decision_large_purchases_autonomy,
    decision_family_visits_autonomy, decision_husband_earnings_autonomy,

    # Category indicators for transparent later construction of sole/joint/no-role shares.
    decision_healthcare_sole, decision_large_purchases_sole,
    decision_family_visits_sole, decision_husband_earnings_sole,
    decision_healthcare_joint, decision_large_purchases_joint,
    decision_family_visits_joint, decision_husband_earnings_joint,
    decision_healthcare_no_role, decision_large_purchases_no_role,
    decision_family_visits_no_role, decision_husband_earnings_no_role,

    # Wife-beating original values and labels.
    beating_justified_goes_out_code, beating_justified_goes_out_label,
    beating_justified_neglects_children_code, beating_justified_neglects_children_label,
    beating_justified_argues_code, beating_justified_argues_label,
    beating_justified_refuses_sex_code, beating_justified_refuses_sex_label,
    beating_justified_burns_food_code, beating_justified_burns_food_label,

    # Wife-beating component variables.
    beating_justified_goes_out_yes, beating_justified_neglects_children_yes,
    beating_justified_argues_yes, beating_justified_refuses_sex_yes,
    beating_justified_burns_food_yes,

    # Partner violence acceptance index variables.
    partner_violence_acceptance_nonmiss,
    partner_violence_acceptance_index,
    partner_violence_acceptance_share,

    loaded_file
  )

# ------------------------------------------------------------------
# 4) Save cleaned datasets
# ------------------------------------------------------------------

# All waves combined, all women age 15-49.
readr::write_csv(
  tj_ir_all,
  file.path(output_dir, "tj_dhs_ir_all_waves_2012_2017_2023.csv"),
  na = ""
)

# Separate by survey round.
tj_2012 <- tj_ir_all %>% filter(survey_round == 2012)
tj_2017 <- tj_ir_all %>% filter(survey_round == 2017)
tj_2023 <- tj_ir_all %>% filter(survey_round == 2023)

readr::write_csv(tj_2012, file.path(output_dir, "tj_dhs_ir_2012.csv"), na = "")
readr::write_csv(tj_2017, file.path(output_dir, "tj_dhs_ir_2017.csv"), na = "")
readr::write_csv(tj_2023, file.path(output_dir, "tj_dhs_ir_2023.csv"), na = "")

# Loading log for reproducibility.
readr::write_csv(
  loaded_files_tbl,
  file.path(output_dir, "tj_dhs_ir_loaded_files_log.csv"),
  na = ""
)
