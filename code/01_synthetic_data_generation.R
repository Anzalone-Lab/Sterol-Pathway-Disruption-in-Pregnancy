###############################################################################
# 01_synthetic_data_generation.R
###############################################################################

#==============================================================================
# 1) Configuration
#==============================================================================

set.seed(20260426)

required_packages <- c(
  "dplyr",
  "tibble",
  "purrr",
  "readr",
  "stringr",
  "lubridate"
)

installed <- rownames(installed.packages())
to_install <- setdiff(required_packages, installed)
if (length(to_install) > 0) install.packages(to_install)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(purrr)
  library(readr)
  library(stringr)
  library(lubridate)
})

config <- list(
  n_total = 1000000L,
  cohort_start_year = 2014L,
  cohort_end_year = 2023L,
  followup_end = as.Date("2026-01-14"),
  output_dir = file.path("data", "synthetic"),
  output_file = "synthetic_asd_sterol_analytic_dataset.csv",
  validation_file = "synthetic_asd_sterol_validation_summary.csv",
  manifest_file = "synthetic_asd_sterol_variable_manifest.csv"
)

dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)

#==============================================================================
# 2) Helper functions
#==============================================================================

sample_categorical <- function(n, probs) {
  sample(names(probs), size = n, replace = TRUE, prob = as.numeric(probs))
}

sample_by_group <- function(group, prob_list) {
  vapply(group, function(g) {
    probs <- prob_list[[as.character(g)]]
    sample(names(probs), size = 1, prob = as.numeric(probs))
  }, character(1))
}

sample_binary_by_group <- function(group, prob_list) {
  probs <- unname(vapply(group, function(g) prob_list[[as.character(g)]], numeric(1)))
  rbinom(length(group), size = 1, prob = probs)
}

sample_from_median_iqr <- function(n, median, q1, q3, lower = -Inf, upper = Inf) {
  sd_est <- (q3 - q1) / 1.349
  x <- rnorm(n, mean = median, sd = sd_est)
  pmin(pmax(x, lower), upper)
}

to_yes_no_factor <- function(x, yes_label, no_label) {
  factor(
    if_else(as.integer(x) == 1L, yes_label, no_label),
    levels = c(no_label, yes_label)
  )
}

sample_birth_date <- function(year_vec) {
  as.Date(paste0(year_vec, "-01-01")) + sample(0:364, length(year_vec), replace = TRUE)
}

make_med_label <- function(x, yes_label, no_label = NULL) {
  if (is.null(no_label)) no_label <- paste("No", yes_label)
  if_else(as.integer(x) == 1L, yes_label, no_label)
}

make_combo_factor <- function(a, b, label, all_med_count) {
  case_when(
    a == 1L & b == 1L ~ label,
    all_med_count > 0L ~ "Other Sterol",
    TRUE ~ "No Sterol"
  )
}

make_threshold_factor <- function(count, threshold) {
  case_when(
    threshold == 1L & count >= 1L ~ "1+ Sterol",
    threshold == 1L & count == 0L ~ "No Sterol",
    
    threshold == 2L & count >= 2L ~ "2+ Sterols",
    threshold == 2L & count == 1L ~ "1 Sterol",
    threshold == 2L & count == 0L ~ "No Sterol",
    
    threshold == 3L & count >= 3L ~ "3+ Sterols",
    threshold == 3L & count >= 1L & count <= 2L ~ "1-2 Sterols",
    threshold == 3L & count == 0L ~ "No Sterol",
    
    threshold == 4L & count >= 4L ~ "4+ Sterols",
    threshold == 4L & count >= 1L & count <= 3L ~ "1-3 Sterols",
    threshold == 4L & count == 0L ~ "No Sterol"
  )
}

as_indicator_for_risk <- function(x) {
  if (is.null(x)) stop("Indicator input is NULL.")
  
  if (is.numeric(x) || is.integer(x)) {
    return(as.integer(x == 1L))
  }
  
  x_chr <- stringr::str_to_lower(stringr::str_trim(as.character(x)))
  
  dplyr::case_when(
    is.na(x_chr) ~ 0L,
    x_chr %in% c("1", "yes", "true", "t") ~ 1L,
    x_chr %in% c("0", "no", "false", "f") ~ 0L,
    stringr::str_detect(x_chr, "^no\\b") ~ 0L,
    stringr::str_detect(x_chr, "^not\\b") ~ 0L,
    stringr::str_detect(x_chr, "missing|unknown") ~ 0L,
    stringr::str_detect(x_chr, "female") ~ 0L,
    stringr::str_detect(x_chr, "male") ~ 1L,
    TRUE ~ 1L
  )
}

get_indicator_for_risk <- function(data, preferred_col, fallback_col = NULL, default = 0L) {
  if (preferred_col %in% names(data)) {
    return(as_indicator_for_risk(data[[preferred_col]]))
  }
  
  if (!is.null(fallback_col) && fallback_col %in% names(data)) {
    return(as_indicator_for_risk(data[[fallback_col]]))
  }
  
  rep(as.integer(default), nrow(data))
}

plogis_safe <- function(x) {
  pmin(pmax(plogis(x), 0.0001), 0.9999)
}

logit <- function(p) {
  qlogis(pmin(pmax(p, 0.0001), 0.9999))
}

#==============================================================================
# 3) Calibration targets
#==============================================================================

target_any_sbim <- 699692 / 6135213
target_n_any <- round(config$n_total * target_any_sbim)
target_n_no <- config$n_total - target_n_any

asd_rate_no_sbim <- 199819 / 5435521
asd_rate_any_sbim <- 35152 / 699692

sbim_count_probs <- c(
  "1" = 0.775,
  "2" = 0.160,
  "3" = 0.050,
  "4" = 0.015
)

target_4plus_asd_rate <- 0.095

#==============================================================================
# 4) Initialize dyad-level cohort
#==============================================================================

df <- tibble(
  row_id = seq_len(config$n_total),
  BabyPatientDurableKey = sprintf("SYN_BABY_%07d", seq_len(config$n_total)),
  any_sbim_numeric = c(rep(0L, target_n_no), rep(1L, target_n_any))
) %>%
  slice_sample(prop = 1) %>%
  mutate(
    sbim_group = if_else(any_sbim_numeric == 1L, "Any SBIM", "No SBIM"),
    sbim_count = 0L
  )

exposed_idx <- which(df$any_sbim_numeric == 1L)

df$sbim_count[exposed_idx] <- as.integer(
  sample_categorical(length(exposed_idx), sbim_count_probs)
)

#==============================================================================
# 5) Demographics, pregnancy characteristics, and clinical covariates
#==============================================================================

race_probs <- list(
  "No SBIM" = c(
    "White" = 2830279 / 5435521,
    "Black or African American" = 839948 / 5435521,
    "Asian" = 196504 / 5435521,
    "Other" = 1264278 / 5435521,
    "Unknown" = 304512 / 5435521
  ),
  "Any SBIM" = c(
    "White" = 461144 / 699692,
    "Black or African American" = 73206 / 699692,
    "Asian" = 6162 / 699692,
    "Other" = 124492 / 699692,
    "Unknown" = 34688 / 699692
  )
)

ethnicity_probs <- list(
  "No SBIM" = c(
    "Not Hispanic or Latino" = 4022447 / 5435521,
    "Hispanic or Latino" = 1053972 / 5435521,
    "Unknown" = 359102 / 5435521
  ),
  "Any SBIM" = c(
    "Not Hispanic or Latino" = 588596 / 699692,
    "Hispanic or Latino" = 67554 / 699692,
    "Unknown" = 43542 / 699692
  )
)

svi_probs <- list(
  "No SBIM" = c(
    "Q1: Lowest SVI" = 996537 / 5435521,
    "Q2: Lower-middle SVI" = 1121759 / 5435521,
    "Q3: Upper-middle SVI" = 1262652 / 5435521,
    "Q4: Highest SVI" = 2024875 / 5435521,
    "Unknown" = 29698 / 5435521
  ),
  "Any SBIM" = c(
    "Q1: Lowest SVI" = 144798 / 699692,
    "Q2: Lower-middle SVI" = 160424 / 699692,
    "Q3: Upper-middle SVI" = 180731 / 699692,
    "Q4: Highest SVI" = 211178 / 699692,
    "Unknown" = 2561 / 699692
  )
)

ruca_probs <- list(
  "No SBIM" = c(
    "Urban" = 4749973 / 5435521,
    "Rural" = 660070 / 5435521,
    "Unknown" = 25478 / 5435521
  ),
  "Any SBIM" = c(
    "Urban" = 577946 / 699692,
    "Rural" = 119769 / 699692,
    "Unknown" = 1977 / 699692
  )
)

year_probs_no <- c(
  "2014" = 0.055,
  "2015" = 0.075,
  "2016" = 0.095,
  "2017" = 0.120,
  "2018" = 0.125,
  "2019" = 0.130,
  "2020" = 0.120,
  "2021" = 0.115,
  "2022" = 0.095,
  "2023" = 0.070
)

year_probs_any <- c(
  "2014" = 0.030,
  "2015" = 0.040,
  "2016" = 0.055,
  "2017" = 0.070,
  "2018" = 0.090,
  "2019" = 0.105,
  "2020" = 0.125,
  "2021" = 0.155,
  "2022" = 0.165,
  "2023" = 0.165
)

year_probs <- list(
  "No SBIM" = year_probs_no,
  "Any SBIM" = year_probs_any
)

bmi_cat_probs <- list(
  "No SBIM" = c(
    "Normal weight" = 1241128 / 5435521,
    "Underweight" = 81491 / 5435521,
    "Overweight" = 904075 / 5435521,
    "Obese" = 1125802 / 5435521,
    "Unknown" = 2083025 / 5435521
  ),
  "Any SBIM" = c(
    "Normal weight" = 162666 / 699692,
    "Underweight" = 10379 / 699692,
    "Overweight" = 143233 / 699692,
    "Obese" = 248099 / 699692,
    "Unknown" = 135315 / 699692
  )
)

binary_probs <- list(
  diabetes = list("No SBIM" = 804985 / 5435521, "Any SBIM" = 135573 / 699692),
  preeclampsia = list("No SBIM" = 554209 / 5435521, "Any SBIM" = 100111 / 699692),
  tobacco = list("No SBIM" = 20138 / 5435521, "Any SBIM" = 5759 / 699692),
  alcohol = list("No SBIM" = 29433 / 5435521, "Any SBIM" = 6418 / 699692),
  bipolar = list("No SBIM" = 106877 / 5435521, "Any SBIM" = 68964 / 699692),
  schizophrenia = list("No SBIM" = 8751 / 5435521, "Any SBIM" = 6574 / 699692),
  schizoaffective = list("No SBIM" = 5269 / 5435521, "Any SBIM" = 5134 / 699692),
  anxiety = list("No SBIM" = 975248 / 5435521, "Any SBIM" = 477593 / 699692),
  depression = list("No SBIM" = 534255 / 5435521, "Any SBIM" = 350213 / 699692)
)

df <- df %>%
  mutate(
    year_of_birth = as.integer(sample_by_group(sbim_group, year_probs)),
    birth_date = sample_birth_date(year_of_birth),
    race_clean = factor(sample_by_group(sbim_group, race_probs)),
    ethnicity_clean = factor(sample_by_group(sbim_group, ethnicity_probs)),
    SVI_Quartile = factor(sample_by_group(sbim_group, svi_probs)),
    RUCA_Category = factor(sample_by_group(sbim_group, ruca_probs)),
    
    MaternalAgeYears = if_else(
      any_sbim_numeric == 1L,
      sample_from_median_iqr(n(), median = 30, q1 = 26, q3 = 34, lower = 12, upper = 55),
      sample_from_median_iqr(n(), median = 30, q1 = 25, q3 = 34, lower = 12, upper = 55)
    ),
    MaternalAgeYears = round(MaternalAgeYears, 1),
    
    gestational_age_weeks = if_else(
      any_sbim_numeric == 1L,
      sample_from_median_iqr(n(), median = 39.0, q1 = 37.4, q3 = 39.4, lower = 20, upper = 42),
      sample_from_median_iqr(n(), median = 39.1, q1 = 38.1, q3 = 39.9, lower = 20, upper = 42)
    ),
    
    Preterm = if_else(
      any_sbim_numeric == 1L,
      rbinom(n(), 1, 104848 / 699692),
      rbinom(n(), 1, 576804 / 5435521)
    ),
    
    gestational_age_weeks = if_else(
      Preterm == 1L,
      pmin(gestational_age_weeks, runif(n(), 30, 36.9)),
      gestational_age_weeks
    ),
    gestational_age_weeks = round(gestational_age_weeks, 1),
    
    child_sex = factor(
      if_else(rbinom(n(), 1, 3184486 / 6135213) == 1L, "Male", "Female")
    ),
    
    MultipleBirthFlag = if_else(
      any_sbim_numeric == 1L,
      rbinom(n(), 1, 27635 / 699692),
      rbinom(n(), 1, 184616 / 5435521)
    ),
    
    bmi_category_raw = sample_by_group(sbim_group, bmi_cat_probs),
    
    BMI = case_when(
      bmi_category_raw == "Underweight" ~ runif(n(), 15.0, 18.4),
      bmi_category_raw == "Normal weight" ~ runif(n(), 18.5, 24.9),
      bmi_category_raw == "Overweight" ~ runif(n(), 25.0, 29.9),
      bmi_category_raw == "Obese" ~ pmin(rlnorm(n(), meanlog = log(34), sdlog = 0.23), 65),
      TRUE ~ NA_real_
    ),
    BMI = round(BMI, 1)
  )

df$diabetes_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$diabetes)
df$preeclampsia_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$preeclampsia)
df$tobacco_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$tobacco)
df$alcohol_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$alcohol)
df$bipolar_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$bipolar)
df$schizophrenia_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$schizophrenia)
df$schizoaffective_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$schizoaffective)
df$anxiety_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$anxiety)
df$depression_numeric <- sample_binary_by_group(df$sbim_group, binary_probs$depression)

df <- df %>%
  mutate(
    diabetes_combined = to_yes_no_factor(diabetes_numeric, "Diabetes", "No Diabetes"),
    
    pre_eclampsia_eclampsia_during_pregnancy = to_yes_no_factor(
      preeclampsia_numeric,
      "Pre-eclampsia/eclampsia during pregnancy",
      "No pre-eclampsia/eclampsia during pregnancy"
    ),
    
    smoked_during_pregnancy = to_yes_no_factor(
      tobacco_numeric,
      "Smoked during pregnancy",
      "No smoking during pregnancy"
    ),
    
    alcohol_use_during_pregnancy = to_yes_no_factor(
      alcohol_numeric,
      "Alcohol use during pregnancy",
      "No alcohol use during pregnancy"
    ),
    
    bipolar_combined = to_yes_no_factor(
      bipolar_numeric,
      "Bipolar disorder",
      "No bipolar disorder"
    ),
    
    schizophrenia_combined = to_yes_no_factor(
      schizophrenia_numeric,
      "Schizophrenia",
      "No schizophrenia"
    ),
    
    schizoaffective_combined = to_yes_no_factor(
      schizoaffective_numeric,
      "Schizoaffective disorder",
      "No schizoaffective disorder"
    ),
    
    anxiety_combined = to_yes_no_factor(anxiety_numeric, "Anxiety", "No anxiety"),
    depression_combined = to_yes_no_factor(depression_numeric, "Depression", "No depression")
  )

#==============================================================================
# 6) SBIM medication variables
#==============================================================================

sbim_medications <- tibble::tribble(
  ~column,                  ~label,                  ~weight,
  "cariprazine_HCl",         "Cariprazine HCl",         0.010,
  "aripiprazole",           "Aripiprazole",            0.070,
  "trazodone_HCl",          "Trazodone HCl",           0.120,
  "fluoxetine",             "Fluoxetine",              0.130,
  "bupropion",              "Bupropion",               0.150,
  "sertraline_HCl",         "Sertraline HCl",          0.225,
  "buspirone_HCl",          "Buspirone HCl",           0.070,
  "metoprolol",             "Metoprolol",              0.080,
  "nebivolol_HCl",          "Nebivolol HCl",           0.012,
  "propranolol_HCl",        "Propranolol HCl",         0.045,
  "atorvastatin_calcium",   "Atorvastatin Calcium",    0.050,
  "simvastatin",            "Simvastatin",             0.018,
  "rosuvastatin_calcium",   "Rosuvastatin Calcium",    0.020,
  "pravastatin_sodium",     "Pravastatin Sodium",      0.012,
  "haloperidol",            "Haloperidol",             0.012
)

sbim_weights <- sbim_medications$weight / sum(sbim_medications$weight)

sbim_numeric <- matrix(0L, nrow = nrow(df), ncol = nrow(sbim_medications))
colnames(sbim_numeric) <- sbim_medications$column

for (i in seq_len(nrow(df))) {
  k <- df$sbim_count[i]
  
  if (k > 0L) {
    meds <- sample(
      sbim_medications$column,
      size = k,
      replace = FALSE,
      prob = sbim_weights
    )
    sbim_numeric[i, meds] <- 1L
  }
}

df <- bind_cols(df, as_tibble(sbim_numeric))

for (i in seq_len(nrow(sbim_medications))) {
  col <- sbim_medications$column[i]
  lab <- sbim_medications$label[i]
  df[[col]] <- make_med_label(df[[col]], lab)
}

for (i in seq_len(nrow(sbim_medications))) {
  col <- sbim_medications$column[i]
  lab <- sbim_medications$label[i]
  df[[paste0(col, "_num")]] <- as.integer(df[[col]] == lab)
}

num_cols <- paste0(sbim_medications$column, "_num")

df$sbim_count_check <- rowSums(df[, num_cols, drop = FALSE])

df$any_sterol <- factor(
  if_else(df$sbim_count_check > 0L, "Any Sterol", "No Sterol"),
  levels = c("No Sterol", "Any Sterol")
)

individual_labels <- list(
  cariprazine_HCl_sterol = c(num = "cariprazine_HCl_num", label = "Cariprazine Hcl"),
  haloperidol_sterol = c(num = "haloperidol_num", label = "Haloperidol"),
  aripiprazole_sterol = c(num = "aripiprazole_num", label = "Aripiprazole"),
  trazodone_HCl_sterol = c(num = "trazodone_HCl_num", label = "Trazodone Hcl"),
  fluoxetine_sterol = c(num = "fluoxetine_num", label = "Fluoxetine"),
  bupropion_sterol = c(num = "bupropion_num", label = "Bupropion"),
  sertraline_HCl_sterol = c(num = "sertraline_HCl_num", label = "Sertraline Hcl"),
  buspirone_HCl_sterol = c(num = "buspirone_HCl_num", label = "Buspirone Hcl"),
  metoprolol_sterol = c(num = "metoprolol_num", label = "Metoprolol"),
  nebivolol_HCl_sterol = c(num = "nebivolol_HCl_num", label = "Nebivolol Hcl"),
  propranolol_HCl_sterol = c(num = "propranolol_HCl_num", label = "Propranolol Hcl"),
  atorvastatin_calcium_sterol = c(num = "atorvastatin_calcium_num", label = "Atorvastatin Calcium"),
  simvastatin_sterol = c(num = "simvastatin_num", label = "Simvastatin"),
  rosuvastatin_calcium_sterol = c(num = "rosuvastatin_calcium_num", label = "Rosuvastatin Calcium"),
  pravastatin_sodium_sterol = c(num = "pravastatin_sodium_num", label = "Pravastatin Sodium")
)

for (nm in names(individual_labels)) {
  num_var <- individual_labels[[nm]][["num"]]
  target_label <- individual_labels[[nm]][["label"]]
  
  df[[nm]] <- factor(
    case_when(
      df[[num_var]] == 1L ~ target_label,
      df$sbim_count_check > 0L ~ "Other Sterol",
      TRUE ~ "No Sterol"
    ),
    levels = c("No Sterol", "Other Sterol", target_label)
  )
}

df <- df %>%
  mutate(
    trazodone_aripiprazole = factor(
      make_combo_factor(
        trazodone_HCl_num,
        aripiprazole_num,
        "Trazodone and Aripiprazole",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Trazodone and Aripiprazole")
    ),
    
    trazodone_atorvastatin = factor(
      make_combo_factor(
        trazodone_HCl_num,
        atorvastatin_calcium_num,
        "Trazodone and Atorvastatin",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Trazodone and Atorvastatin")
    ),
    
    trazodone_sertraline = factor(
      make_combo_factor(
        trazodone_HCl_num,
        sertraline_HCl_num,
        "Trazodone and Sertraline",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Trazodone and Sertraline")
    ),
    
    trazodone_propranolol = factor(
      make_combo_factor(
        trazodone_HCl_num,
        propranolol_HCl_num,
        "Trazodone and Propranolol",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Trazodone and Propranolol")
    ),
    
    aripiprazole_atorvastatin = factor(
      make_combo_factor(
        aripiprazole_num,
        atorvastatin_calcium_num,
        "Aripiprazole and Atorvastatin",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Aripiprazole and Atorvastatin")
    ),
    
    aripiprazole_sertraline = factor(
      make_combo_factor(
        aripiprazole_num,
        sertraline_HCl_num,
        "Aripiprazole and Sertraline",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Aripiprazole and Sertraline")
    ),
    
    aripiprazole_propranolol = factor(
      make_combo_factor(
        aripiprazole_num,
        propranolol_HCl_num,
        "Aripiprazole and Propranolol",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Aripiprazole and Propranolol")
    ),
    
    atorvastatin_sertraline = factor(
      make_combo_factor(
        atorvastatin_calcium_num,
        sertraline_HCl_num,
        "Atorvastatin and Sertraline",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Atorvastatin and Sertraline")
    ),
    
    atorvastatin_propranolol = factor(
      make_combo_factor(
        atorvastatin_calcium_num,
        propranolol_HCl_num,
        "Atorvastatin and Propranolol",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Atorvastatin and Propranolol")
    ),
    
    sertraline_propranolol = factor(
      make_combo_factor(
        sertraline_HCl_num,
        propranolol_HCl_num,
        "Sertraline and Propranolol",
        sbim_count_check
      ),
      levels = c("No Sterol", "Other Sterol", "Sertraline and Propranolol")
    ),
    
    Sterol_1plus = factor(
      make_threshold_factor(sbim_count_check, 1L),
      levels = c("No Sterol", "1+ Sterol")
    ),
    
    Sterol_2plus = factor(
      make_threshold_factor(sbim_count_check, 2L),
      levels = c("No Sterol", "1 Sterol", "2+ Sterols")
    ),
    
    Sterol_3plus = factor(
      make_threshold_factor(sbim_count_check, 3L),
      levels = c("No Sterol", "1-2 Sterols", "3+ Sterols")
    ),
    
    Sterol_4plus = factor(
      make_threshold_factor(sbim_count_check, 4L),
      levels = c("No Sterol", "1-3 Sterols", "4+ Sterols")
    )
  )

#==============================================================================
# 7) Comparator medication variables
#==============================================================================

draw_comparator <- function(base_prob, sbim_shift = 0, mh_shift = 0, bmi_shift = 0) {
  lp <- logit(base_prob) +
    sbim_shift * df$any_sbim_numeric +
    mh_shift * (df$anxiety_numeric + df$depression_numeric + df$bipolar_numeric > 0) +
    bmi_shift * as.integer(df$bmi_category_raw %in% c("Overweight", "Obese"))
  
  rbinom(nrow(df), 1, plogis_safe(lp))
}

df <- df %>%
  mutate(
    acetaminophen = draw_comparator(
      base_prob = 0.36,
      sbim_shift = 0.18,
      mh_shift = 0.08,
      bmi_shift = 0.04
    ),
    
    diphenhydramine_HCl = draw_comparator(
      base_prob = 0.14,
      sbim_shift = 0.16,
      mh_shift = 0.10,
      bmi_shift = 0.02
    ),
    
    docusate_sodium = draw_comparator(
      base_prob = 0.12,
      sbim_shift = 0.12,
      mh_shift = 0.02,
      bmi_shift = 0.04
    ),
    
    famotidine = draw_comparator(
      base_prob = 0.10,
      sbim_shift = 0.18,
      mh_shift = 0.06,
      bmi_shift = 0.09
    ),
    
    ferrous_sulfate = draw_comparator(
      base_prob = 0.21,
      sbim_shift = 0.10,
      mh_shift = 0.01,
      bmi_shift = 0.02
    ),
    
    ondansetron = draw_comparator(
      base_prob = 0.23,
      sbim_shift = 0.20,
      mh_shift = 0.06,
      bmi_shift = 0.03
    ),
    
    polyethylene_glycol_3350 = draw_comparator(
      base_prob = 0.07,
      sbim_shift = 0.14,
      mh_shift = 0.03,
      bmi_shift = 0.02
    )
  )

#==============================================================================
# 8) ASD diagnosis and time-to-event variables
#==============================================================================

sbim_target_hr <- c(
  cariprazine_HCl_num       = 1.55,
  aripiprazole_num         = 2.20,
  trazodone_HCl_num        = 1.85,
  fluoxetine_num           = 1.65,
  bupropion_num            = 1.58,
  sertraline_HCl_num       = 1.42,
  buspirone_HCl_num        = 1.22,
  haloperidol_num          = 1.47,
  metoprolol_num           = 1.34,
  nebivolol_HCl_num        = 1.12,
  propranolol_HCl_num      = 1.25,
  atorvastatin_calcium_num = 1.18,
  simvastatin_num          = 1.12,
  rosuvastatin_calcium_num = 1.12,
  pravastatin_sodium_num   = 1.10
)

num_cols <- names(sbim_target_hr)

missing_num_cols <- setdiff(num_cols, names(df))
if (length(missing_num_cols) > 0) {
  stop(
    "Missing expected numeric SBIM columns before ASD simulation: ",
    paste(missing_num_cols, collapse = ", ")
  )
}

med_matrix <- as.matrix(df[, num_cols, drop = FALSE])
med_matrix[is.na(med_matrix)] <- 0

df$med_log_risk <- as.numeric(med_matrix %*% log(sbim_target_hr))

df$med_log_risk_mean <- ifelse(
  df$sbim_count_check > 0,
  df$med_log_risk / pmax(df$sbim_count_check, 1),
  0
)

df$poly_log_risk <- dplyr::case_when(
  df$sbim_count_check == 0L ~ 0,
  df$sbim_count_check == 1L ~ log(1.00),
  df$sbim_count_check == 2L ~ log(1.22),
  df$sbim_count_check == 3L ~ log(1.45),
  df$sbim_count_check >= 4L ~ log(2.10)
)

comparator_target_hr <- c(
  diphenhydramine_HCl       = 1.06,
  docusate_sodium          = 1.02,
  famotidine               = 1.17,
  ferrous_sulfate          = 1.05,
  ondansetron              = 1.10,
  polyethylene_glycol_3350 = 1.04
)

comparator_matrix <- as.matrix(df[, names(comparator_target_hr), drop = FALSE])
comparator_matrix[is.na(comparator_matrix)] <- 0

df$comparator_log_risk <- as.numeric(
  comparator_matrix %*% log(comparator_target_hr)
)

sex_for_risk <- if ("child_sex" %in% names(df)) {
  as_indicator_for_risk(df$child_sex)
} else {
  rep(0L, nrow(df))
}

preterm_for_risk <- get_indicator_for_risk(df, "Preterm", default = 0L)
diabetes_for_risk <- get_indicator_for_risk(df, "diabetes_numeric", "diabetes_combined", default = 0L)
anxiety_for_risk <- get_indicator_for_risk(df, "anxiety_numeric", "anxiety_combined", default = 0L)
depression_for_risk <- get_indicator_for_risk(df, "depression_numeric", "depression_combined", default = 0L)

stopifnot(
  length(sex_for_risk) == nrow(df),
  length(preterm_for_risk) == nrow(df),
  length(diabetes_for_risk) == nrow(df),
  length(anxiety_for_risk) == nrow(df),
  length(depression_for_risk) == nrow(df)
)

df$covariate_log_risk <-
  ifelse(sex_for_risk == 1L, log(1.35), log(0.75)) +
  ifelse(preterm_for_risk == 1L, log(1.08), 0) +
  ifelse(diabetes_for_risk == 1L, log(1.04), 0) +
  ifelse(anxiety_for_risk == 1L, log(1.03), 0) +
  ifelse(depression_for_risk == 1L, log(1.03), 0)

df$asd_risk_weight <- exp(
  1.08 * df$med_log_risk_mean +
    df$poly_log_risk +
    df$comparator_log_risk +
    df$covariate_log_risk
)

target_asd_no <- round(sum(df$any_sbim_numeric == 0L) * asd_rate_no_sbim)
target_asd_any <- round(sum(df$any_sbim_numeric == 1L) * asd_rate_any_sbim)

assign_targeted_events <- function(data, group_value, target_n) {
  idx <- which(data$any_sbim_numeric == group_value)
  weights <- data$asd_risk_weight[idx]
  
  if (any(is.na(weights)) || sum(weights, na.rm = TRUE) <= 0) {
    weights <- rep(1, length(idx))
  }
  
  event_idx <- sample(idx, size = target_n, replace = FALSE, prob = weights)
  data$ASD_Grouper_diagnosed[event_idx] <- 1L
  data
}

rebalance_4plus_events <- function(data, target_rate = 0.095) {
  idx_4plus <- which(
    data$any_sbim_numeric == 1L &
      data$sbim_count_check >= 4L
  )
  
  if (length(idx_4plus) == 0L) return(data)
  
  target_events_4plus <- round(length(idx_4plus) * target_rate)
  target_events_4plus <- min(target_events_4plus, length(idx_4plus))
  
  current_events_4plus <- sum(data$ASD_Grouper_diagnosed[idx_4plus] == 1L)
  
  if (current_events_4plus == target_events_4plus) return(data)
  
  if (current_events_4plus < target_events_4plus) {
    n_shift <- target_events_4plus - current_events_4plus
    
    add_pool <- idx_4plus[data$ASD_Grouper_diagnosed[idx_4plus] == 0L]
    
    remove_pool <- which(
      data$any_sbim_numeric == 1L &
        data$sbim_count_check < 4L &
        data$ASD_Grouper_diagnosed == 1L
    )
    
    n_shift <- min(n_shift, length(add_pool), length(remove_pool))
    if (n_shift <= 0L) return(data)
    
    add_weights <- data$asd_risk_weight[add_pool]
    add_weights[is.na(add_weights) | add_weights <= 0] <- 1
    
    remove_weights <- 1 / pmax(data$asd_risk_weight[remove_pool], 1e-6)
    remove_weights[is.na(remove_weights) | remove_weights <= 0] <- 1
    
    add_idx <- sample(add_pool, size = n_shift, replace = FALSE, prob = add_weights)
    remove_idx <- sample(remove_pool, size = n_shift, replace = FALSE, prob = remove_weights)
    
    data$ASD_Grouper_diagnosed[add_idx] <- 1L
    data$ASD_Grouper_diagnosed[remove_idx] <- 0L
  }
  
  if (current_events_4plus > target_events_4plus) {
    n_shift <- current_events_4plus - target_events_4plus
    
    remove_pool <- idx_4plus[data$ASD_Grouper_diagnosed[idx_4plus] == 1L]
    
    add_pool <- which(
      data$any_sbim_numeric == 1L &
        data$sbim_count_check < 4L &
        data$ASD_Grouper_diagnosed == 0L
    )
    
    n_shift <- min(n_shift, length(add_pool), length(remove_pool))
    if (n_shift <= 0L) return(data)
    
    remove_weights <- 1 / pmax(data$asd_risk_weight[remove_pool], 1e-6)
    remove_weights[is.na(remove_weights) | remove_weights <= 0] <- 1
    
    add_weights <- data$asd_risk_weight[add_pool]
    add_weights[is.na(add_weights) | add_weights <= 0] <- 1
    
    remove_idx <- sample(remove_pool, size = n_shift, replace = FALSE, prob = remove_weights)
    add_idx <- sample(add_pool, size = n_shift, replace = FALSE, prob = add_weights)
    
    data$ASD_Grouper_diagnosed[remove_idx] <- 0L
    data$ASD_Grouper_diagnosed[add_idx] <- 1L
  }
  
  data
}

df$ASD_Grouper_diagnosed <- 0L
df <- assign_targeted_events(df, 0L, target_asd_no)
df <- assign_targeted_events(df, 1L, target_asd_any)

df <- rebalance_4plus_events(
  data = df,
  target_rate = target_4plus_asd_rate
)

stopifnot(
  sum(df$ASD_Grouper_diagnosed[df$any_sbim_numeric == 0L]) == target_asd_no,
  sum(df$ASD_Grouper_diagnosed[df$any_sbim_numeric == 1L]) == target_asd_any
)

df <- df %>%
  mutate(
    min_required_followup = birth_date %m+% months(18),
    max_followup_days = as.integer(config$followup_end - birth_date),
    min_followup_days = as.integer(min_required_followup - birth_date),
    
    baby_days_to_last_visit_any = pmax(
      min_followup_days,
      round(max_followup_days * rbeta(n(), shape1 = 6, shape2 = 1.4))
    ),
    
    baby_days_to_last_visit_any = pmin(
      baby_days_to_last_visit_any,
      max_followup_days
    ),
    
    baby_last_visit_any = birth_date + baby_days_to_last_visit_any,
    
    event_shape2 = 4.8 +
      0.42 * sbim_count_check +
      0.55 * as.integer(sbim_count_check >= 4L) +
      0.18 * any_sbim_numeric,
    
    event_fraction = rbeta(
      n(),
      shape1 = 2.0,
      shape2 = event_shape2
    ),
    
    ASD_Grouper_time_to_diagnosis = if_else(
      ASD_Grouper_diagnosed == 1L,
      as.integer(
        pmax(
          min_followup_days,
          round(
            min_followup_days +
              event_fraction *
              (baby_days_to_last_visit_any - min_followup_days)
          )
        )
      ),
      as.integer(baby_days_to_last_visit_any)
    ),
    
    ASD_Grouper_time_to_diagnosis = pmax(1L, ASD_Grouper_time_to_diagnosis)
  )

df$ASD_Grouper <- df$ASD_Grouper_diagnosed

#==============================================================================
# 9) Finalize analysis-ready output
#==============================================================================

df <- df %>%
  mutate(
    PreConception_BMI = BMI,
    GestationalAgeDays = round(gestational_age_weeks * 7),
    b_sex = as.character(child_sex),
    bmi_category = factor(
      case_when(
        is.na(BMI) ~ "Missing/Unknown",
        BMI < 18.5 ~ "Underweight (<18.5)",
        BMI < 25 ~ "Normal weight (18.5-24.9)",
        BMI < 30 ~ "Overweight (25.0-29.9)",
        BMI >= 30 ~ "Obese (>=30.0)"
      ),
      levels = c(
        "Normal weight (18.5-24.9)",
        "Underweight (<18.5)",
        "Overweight (25.0-29.9)",
        "Obese (>=30.0)",
        "Missing/Unknown"
      )
    )
  )

analysis_vars <- c(
  "BabyPatientDurableKey",
  "birth_date",
  "year_of_birth",
  
  "ASD_Grouper",
  "ASD_Grouper_diagnosed",
  "ASD_Grouper_time_to_diagnosis",
  
  "any_sterol",
  "Sterol_1plus",
  "Sterol_2plus",
  "Sterol_3plus",
  "Sterol_4plus",
  
  "race_clean",
  "ethnicity_clean",
  "diabetes_combined",
  "pre_eclampsia_eclampsia_during_pregnancy",
  "smoked_during_pregnancy",
  "alcohol_use_during_pregnancy",
  "MaternalAgeYears",
  "SVI_Quartile",
  "RUCA_Category",
  "bipolar_combined",
  "schizophrenia_combined",
  "schizoaffective_combined",
  "anxiety_combined",
  "depression_combined",
  
  "gestational_age_weeks",
  "GestationalAgeDays",
  "Preterm",
  "child_sex",
  "b_sex",
  "MultipleBirthFlag",
  "BMI",
  "PreConception_BMI",
  "bmi_category",
  "bmi_category_raw",
  
  "cariprazine_HCl",
  "aripiprazole",
  "trazodone_HCl",
  "fluoxetine",
  "bupropion",
  "sertraline_HCl",
  "buspirone_HCl",
  "metoprolol",
  "nebivolol_HCl",
  "propranolol_HCl",
  "atorvastatin_calcium",
  "simvastatin",
  "rosuvastatin_calcium",
  "pravastatin_sodium",
  "haloperidol",
  
  "haloperidol_sterol",
  "cariprazine_HCl_sterol",
  "aripiprazole_sterol",
  "trazodone_HCl_sterol",
  "fluoxetine_sterol",
  "bupropion_sterol",
  "sertraline_HCl_sterol",
  "buspirone_HCl_sterol",
  "metoprolol_sterol",
  "nebivolol_HCl_sterol",
  "propranolol_HCl_sterol",
  "atorvastatin_calcium_sterol",
  "simvastatin_sterol",
  "rosuvastatin_calcium_sterol",
  "pravastatin_sodium_sterol",
  
  "trazodone_aripiprazole",
  "trazodone_atorvastatin",
  "trazodone_sertraline",
  "trazodone_propranolol",
  "aripiprazole_atorvastatin",
  "aripiprazole_sertraline",
  "aripiprazole_propranolol",
  "atorvastatin_sertraline",
  "atorvastatin_propranolol",
  "sertraline_propranolol",
  
  "acetaminophen",
  "diphenhydramine_HCl",
  "docusate_sodium",
  "famotidine",
  "ferrous_sulfate",
  "ondansetron",
  "polyethylene_glycol_3350",
  
  "any_sbim_numeric",
  "sbim_count_check",
  "baby_last_visit_any",
  "baby_days_to_last_visit_any",
  
  "diabetes_numeric",
  "preeclampsia_numeric",
  "tobacco_numeric",
  "alcohol_numeric",
  "bipolar_numeric",
  "schizophrenia_numeric",
  "schizoaffective_numeric",
  "anxiety_numeric",
  "depression_numeric"
)

df_out <- df %>%
  select(all_of(analysis_vars)) %>%
  mutate(
    ASD_Grouper_diagnosed = as.integer(ASD_Grouper_diagnosed),
    ASD_Grouper = as.integer(ASD_Grouper),
    Preterm = as.integer(Preterm),
    MultipleBirthFlag = as.integer(MultipleBirthFlag),
    year_of_birth = as.integer(year_of_birth)
  )

synthetic_data <- df_out
synthetic_df <- df_out
analytic_df <- df_out

#==============================================================================
# 10) Write outputs and validation summaries
#==============================================================================

readr::write_csv(
  df_out,
  file.path(config$output_dir, config$output_file),
  na = ""
)

validation_summary <- bind_rows(
  df_out %>%
    mutate(sbim_group = if_else(any_sbim_numeric == 1L, "Any SBIM", "No SBIM")) %>%
    group_by(sbim_group) %>%
    summarise(
      n = n(),
      pct = n / nrow(df_out),
      asd_n = sum(ASD_Grouper_diagnosed),
      asd_pct = mean(ASD_Grouper_diagnosed),
      preterm_pct = mean(Preterm),
      median_maternal_age = median(MaternalAgeYears, na.rm = TRUE),
      diabetes_pct = mean(diabetes_numeric),
      anxiety_pct = mean(anxiety_numeric),
      depression_pct = mean(depression_numeric),
      diphenhydramine_pct = mean(diphenhydramine_HCl),
      docusate_pct = mean(docusate_sodium),
      famotidine_pct = mean(famotidine),
      ferrous_sulfate_pct = mean(ferrous_sulfate),
      ondansetron_pct = mean(ondansetron),
      polyethylene_glycol_pct = mean(polyethylene_glycol_3350),
      .groups = "drop"
    ),
  
  df_out %>%
    mutate(sbim_group = paste0(sbim_count_check, " SBIM(s)")) %>%
    group_by(sbim_group) %>%
    summarise(
      n = n(),
      pct = n / nrow(df_out),
      asd_n = sum(ASD_Grouper_diagnosed),
      asd_pct = mean(ASD_Grouper_diagnosed),
      preterm_pct = mean(Preterm),
      median_maternal_age = median(MaternalAgeYears, na.rm = TRUE),
      diabetes_pct = mean(diabetes_numeric),
      anxiety_pct = mean(anxiety_numeric),
      depression_pct = mean(depression_numeric),
      diphenhydramine_pct = mean(diphenhydramine_HCl),
      docusate_pct = mean(docusate_sodium),
      famotidine_pct = mean(famotidine),
      ferrous_sulfate_pct = mean(ferrous_sulfate),
      ondansetron_pct = mean(ondansetron),
      polyethylene_glycol_pct = mean(polyethylene_glycol_3350),
      .groups = "drop"
    )
)

readr::write_csv(
  validation_summary,
  file.path(config$output_dir, config$validation_file),
  na = ""
)

variable_manifest <- tibble(
  variable = names(df_out),
  class = vapply(df_out, function(x) paste(class(x), collapse = ";"), character(1)),
  non_missing = vapply(df_out, function(x) sum(!is.na(x)), integer(1)),
  unique_values = vapply(df_out, function(x) dplyr::n_distinct(x, na.rm = TRUE), integer(1))
)

readr::write_csv(
  variable_manifest,
  file.path(config$output_dir, config$manifest_file),
  na = ""
)

message(
  "Synthetic analysis-ready dataset written to: ",
  file.path(config$output_dir, config$output_file)
)

message("Rows generated: ", nrow(df_out))