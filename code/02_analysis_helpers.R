###############################################################################
# 02_analysis_helpers.R
###############################################################################

required_packages <- c(
  "dplyr", "readr", "stringr", "tidyr", "forcats", "survival", "broom",
  "ggplot2", "ggsurvfit", "ggrepel", "scales", "tibble", "purrr", "usmap",
  "forestploter", "grid"
)
installed <- rownames(installed.packages())
to_install <- setdiff(required_packages, installed)
if (length(to_install) > 0) install.packages(to_install)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(forcats)
  library(survival)
  library(broom)
  library(ggplot2)
  library(ggsurvfit)
  library(ggrepel)
  library(scales)
  library(tibble)
  library(purrr)
  library(usmap)
  library(forestploter)
  library(grid)
})

output_dir <- "outputs"
table_dir <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

sbim_map <- c(
  cariprazine_HCl = "Cariprazine HCl",
  aripiprazole = "Aripiprazole",
  trazodone_HCl = "Trazodone HCl",
  fluoxetine = "Fluoxetine",
  bupropion = "Bupropion",
  sertraline_HCl = "Sertraline HCl",
  buspirone_HCl = "Buspirone HCl",
  haloperidol = "Haloperidol",
  metoprolol = "Metoprolol",
  nebivolol_HCl = "Nebivolol HCl",
  propranolol_HCl = "Propranolol HCl",
  atorvastatin_calcium = "Atorvastatin Calcium",
  simvastatin = "Simvastatin",
  rosuvastatin_calcium = "Rosuvastatin Calcium",
  pravastatin_sodium = "Pravastatin Sodium"
)

combo_map <- tibble::tribble(
  ~exposure, ~var1, ~var2, ~label,
  "trazodone_aripiprazole", "trazodone_HCl", "aripiprazole", "Trazodone and Aripiprazole",
  "trazodone_atorvastatin", "trazodone_HCl", "atorvastatin_calcium", "Trazodone and Atorvastatin",
  "trazodone_sertraline", "trazodone_HCl", "sertraline_HCl", "Trazodone and Sertraline",
  "trazodone_propranolol", "trazodone_HCl", "propranolol_HCl", "Trazodone and Propranolol",
  "aripiprazole_atorvastatin", "aripiprazole", "atorvastatin_calcium", "Aripiprazole and Atorvastatin",
  "aripiprazole_sertraline", "aripiprazole", "sertraline_HCl", "Aripiprazole and Sertraline",
  "aripiprazole_propranolol", "aripiprazole", "propranolol_HCl", "Aripiprazole and Propranolol",
  "atorvastatin_sertraline", "atorvastatin_calcium", "sertraline_HCl", "Atorvastatin and Sertraline",
  "atorvastatin_propranolol", "atorvastatin_calcium", "propranolol_HCl", "Atorvastatin and Propranolol",
  "sertraline_propranolol", "sertraline_HCl", "propranolol_HCl", "Sertraline and Propranolol"
)

comparator_map <- c(
  diphenhydramine_HCl = "Diphenhydramine",
  docusate_sodium = "Docusate Sodium",
  famotidine = "Famotidine",
  ferrous_sulfate = "Ferrous Sulfate",
  ondansetron = "Ondansetron",
  polyethylene_glycol_3350 = "Polyethylene Glycol 3350"
)

base_covars <- c(
  "race_clean", "ethnicity_clean", "diabetes_combined",
  "pre_eclampsia_eclampsia_during_pregnancy", "smoked_during_pregnancy",
  "alcohol_use_during_pregnancy", "MaternalAgeYears", "year_of_birth",
  "SVI_Quartile", "RUCA_Category"
)

mh_covars <- c(
  "bipolar_combined", "schizophrenia_combined", "schizoaffective_combined",
  "anxiety_combined", "depression_combined"
)

bmi_covars <- c(base_covars, "bmi_category")

figure1_palette <- c(
  "No Sterol Biosynthesis-Inhibiting Medication" = "#06A3D2",
  "Sterol Biosynthesis-Inhibiting Medication" = "#AE4744"
)

figure2_palette <- c(
  "No SBIM" = "#626C6E",
  "1 SBIM" = "#DD925A",
  "2 SBIMs" = "#2FB0D3",
  "3 SBIMs" = "#B26C66",
  "4+ SBIMs" = "#7FAF9B"
)

as_binary01 <- function(x) {
  if (is.numeric(x) || is.integer(x)) return(as.integer(x == 1))
  x_chr <- stringr::str_to_lower(stringr::str_trim(as.character(x)))
  dplyr::case_when(
    is.na(x_chr) ~ NA_integer_,
    x_chr %in% c("1", "yes", "true", "t") ~ 1L,
    x_chr %in% c("0", "no", "false", "f") ~ 0L,
    stringr::str_detect(x_chr, "^no\\b") ~ 0L,
    stringr::str_detect(x_chr, "^not\\b") ~ 0L,
    stringr::str_detect(x_chr, "missing|unknown") ~ 0L,
    stringr::str_detect(x_chr, "singleton") ~ 0L,
    TRUE ~ 1L
  )
}

factor01 <- function(x, no_label, yes_label) {
  factor(as_binary01(x), levels = c(0, 1), labels = c(no_label, yes_label))
}

fmt_n <- function(x) scales::comma(x, accuracy = 1)
fmt_pct <- function(x) scales::percent(x, accuracy = 0.1)
fmt_n_pct <- function(n, denom) paste0(fmt_n(n), " (", fmt_pct(n / denom), ")")

format_hr_ci <- function(estimate, conf.low, conf.high) {
  ifelse(is.na(estimate), NA_character_, sprintf("%.2f (%.2f-%.2f)", estimate, conf.low, conf.high))
}

clean_p_value <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x < 0.001 ~ "<0.001",
    x > 0.9 ~ ">0.9",
    TRUE ~ sprintf("%.3f", x)
  )
}

write_csv_safely <- function(x, path) {
  readr::write_csv(x, path, na = "")
  invisible(path)
}

make_surv_formula <- function(rhs_terms) {
  stats::as.formula(paste(
    "Surv(ASD_Grouper_time_to_diagnosis, ASD_Grouper_diagnosed) ~",
    paste(rhs_terms, collapse = " + ")
  ))
}

load_synthetic_df <- function() {
  required_cols <- c(
    "ASD_Grouper_time_to_diagnosis", "ASD_Grouper_diagnosed",
    "race_clean", "ethnicity_clean", "MaternalAgeYears",
    "year_of_birth", "SVI_Quartile", "RUCA_Category"
  )
  for (nm in c("df_out", "synthetic_data", "synthetic_df", "analytic_df", "df")) {
    if (exists(nm, envir = .GlobalEnv, inherits = FALSE)) {
      obj <- get(nm, envir = .GlobalEnv)
      if (is.data.frame(obj) && all(required_cols %in% names(obj))) {
        message("Using in-memory synthetic dataset object: ", nm)
        return(tibble::as_tibble(obj))
      }
    }
  }
  path <- file.path("data", "synthetic", "synthetic_asd_sterol_analytic_dataset.csv")
  if (file.exists(path)) return(readr::read_csv(path, show_col_types = FALSE))
  stop("Could not find the synthetic analytic dataset. Run source('code/01_synthetic_data_generation.R') first.")
}

make_combo <- function(data, var1, var2, label) {
  factor(
    dplyr::case_when(
      data[[paste0(var1, "_num")]] == 1L & data[[paste0(var2, "_num")]] == 1L ~ label,
      data$sbim_count > 0 ~ "Other SBIM",
      TRUE ~ "No SBIM"
    ),
    levels = c("No SBIM", "Other SBIM", label)
  )
}

prepare_asd_sterol_dataset <- function(df) {
  if (!"PreConception_BMI" %in% names(df)) {
    df <- df %>% mutate(PreConception_BMI = if ("BMI" %in% names(df)) BMI else NA_real_)
  }
  if (!"GestationalAgeDays" %in% names(df)) {
    df <- df %>% mutate(GestationalAgeDays = if ("gestational_age_weeks" %in% names(df)) round(as.numeric(gestational_age_weeks) * 7) else NA_real_)
  }
  if (!"b_sex" %in% names(df)) {
    df <- df %>% mutate(b_sex = if ("child_sex" %in% names(df)) as.character(child_sex) else NA_character_)
  }

  sbim_vars <- names(sbim_map)
  missing_sbim <- setdiff(sbim_vars, names(df))
  if (length(missing_sbim) > 0) stop("Missing required SBIM columns: ", paste(missing_sbim, collapse = ", "))

  df <- df %>%
    mutate(
      across(all_of(sbim_vars), as_binary01),
      ASD_Grouper_diagnosed = as_binary01(ASD_Grouper_diagnosed),
      ASD_Grouper_time_to_diagnosis = as.numeric(ASD_Grouper_time_to_diagnosis),
      PreConception_BMI = suppressWarnings(as.numeric(PreConception_BMI)),
      PreConception_BMI = if_else(!is.na(PreConception_BMI) & PreConception_BMI >= 12 & PreConception_BMI <= 70, PreConception_BMI, NA_real_),
      bmi_category = case_when(
        is.na(PreConception_BMI) ~ "Missing/Unknown",
        PreConception_BMI < 18.5 ~ "Underweight (<18.5)",
        PreConception_BMI < 25 ~ "Normal weight (18.5-24.9)",
        PreConception_BMI < 30 ~ "Overweight (25.0-29.9)",
        TRUE ~ "Obese (>=30.0)"
      ),
      bmi_category = factor(
        bmi_category,
        levels = c("Normal weight (18.5-24.9)", "Underweight (<18.5)", "Overweight (25.0-29.9)", "Obese (>=30.0)", "Missing/Unknown")
      ),
      sbim_count = rowSums(across(all_of(sbim_vars)), na.rm = TRUE),
      any_sterol = factor(if_else(sbim_count > 0, "Any SBIM", "No SBIM"), levels = c("No SBIM", "Any SBIM")),
      SBIM_factor = factor(case_when(
        sbim_count == 0 ~ "No SBIM",
        sbim_count == 1 ~ "1 SBIM",
        sbim_count == 2 ~ "2 SBIMs",
        sbim_count == 3 ~ "3 SBIMs",
        sbim_count >= 4 ~ "4+ SBIMs"
      ), levels = c("No SBIM", "1 SBIM", "2 SBIMs", "3 SBIMs", "4+ SBIMs")),
      Sterol_1plus = factor(if_else(sbim_count >= 1, "1+ SBIM", "No SBIM"), levels = c("No SBIM", "1+ SBIM")),
      Sterol_2plus = factor(case_when(sbim_count == 0 ~ "No SBIM", sbim_count == 1 ~ "1 SBIM", sbim_count >= 2 ~ "2+ SBIMs"), levels = c("No SBIM", "1 SBIM", "2+ SBIMs")),
      Sterol_3plus = factor(case_when(sbim_count == 0 ~ "No SBIM", sbim_count %in% 1:2 ~ "1-2 SBIMs", sbim_count >= 3 ~ "3+ SBIMs"), levels = c("No SBIM", "1-2 SBIMs", "3+ SBIMs")),
      Sterol_4plus = factor(case_when(sbim_count == 0 ~ "No SBIM", sbim_count %in% 1:3 ~ "1-3 SBIMs", sbim_count >= 4 ~ "4+ SBIMs"), levels = c("No SBIM", "1-3 SBIMs", "4+ SBIMs")),
      race_clean = if_else(as.character(race_clean) == "Unknown", "Missing/Unknown", as.character(race_clean)),
      ethnicity_clean = if_else(as.character(ethnicity_clean) == "Unknown", "Missing/Unknown", as.character(ethnicity_clean)),
      race_clean = factor(race_clean, levels = c("White", "Black or African American", "Asian", "Other", "Missing/Unknown")),
      ethnicity_clean = factor(ethnicity_clean, levels = c("Not Hispanic or Latino", "Hispanic or Latino", "Missing/Unknown")),
      SVI_Quartile = factor(SVI_Quartile, levels = c("Q4: Highest SVI", "Q1: Lowest SVI", "Q2: Lower-middle SVI", "Q3: Upper-middle SVI", "Unknown")),
      RUCA_Category = factor(RUCA_Category, levels = c("Urban", "Rural", "Unknown")),
      diabetes_combined = factor01(diabetes_combined, "No Diabetes", "Diabetes"),
      pre_eclampsia_eclampsia_during_pregnancy = factor01(pre_eclampsia_eclampsia_during_pregnancy, "No Pre-eclampsia/Eclampsia", "Pre-eclampsia/Eclampsia"),
      smoked_during_pregnancy = factor01(smoked_during_pregnancy, "No Tobacco Use", "Tobacco Use"),
      alcohol_use_during_pregnancy = factor01(alcohol_use_during_pregnancy, "No Alcohol Use", "Alcohol Use"),
      bipolar_combined = factor01(bipolar_combined, "No Bipolar Disorder", "Bipolar Disorder"),
      schizophrenia_combined = factor01(schizophrenia_combined, "No Schizophrenia", "Schizophrenia"),
      schizoaffective_combined = factor01(schizoaffective_combined, "No Schizoaffective Disorder", "Schizoaffective Disorder"),
      anxiety_combined = factor01(anxiety_combined, "No Anxiety", "Anxiety"),
      depression_combined = factor01(depression_combined, "No Depression", "Depression"),
      Preterm = factor01(Preterm, "Not Preterm", "Preterm"),
      MultipleBirthFlag = factor01(MultipleBirthFlag, "Singleton", "Multiple Birth")
    )

  for (v in sbim_vars) df[[paste0(v, "_num")]] <- as_binary01(df[[v]])
  df <- df %>% mutate(sbim_count = rowSums(across(all_of(paste0(sbim_vars, "_num"))), na.rm = TRUE))

  for (v in sbim_vars) {
    df[[paste0(v, "_sterol")]] <- factor(
      dplyr::case_when(
        df[[paste0(v, "_num")]] == 1L ~ sbim_map[[v]],
        df$sbim_count > 0 ~ "Other SBIM",
        TRUE ~ "No SBIM"
      ),
      levels = c("No SBIM", "Other SBIM", sbim_map[[v]])
    )
  }

  for (i in seq_len(nrow(combo_map))) {
    df[[combo_map$exposure[i]]] <- make_combo(df, combo_map$var1[i], combo_map$var2[i], combo_map$label[i])
  }

  for (v in names(comparator_map)) {
    if (v %in% names(df)) {
      df[[v]] <- factor(as_binary01(df[[v]]), levels = c(0, 1), labels = c(paste("No", comparator_map[[v]]), comparator_map[[v]]))
    }
  }

  df
}

cont_row <- function(data, var, label, by_var = "any_sterol") {
  summarise_group <- function(d) {
    sprintf(
      "%.1f (%.1f, %.1f)",
      median(d[[var]], na.rm = TRUE),
      quantile(d[[var]], 0.25, na.rm = TRUE),
      quantile(d[[var]], 0.75, na.rm = TRUE)
    )
  }
  tibble(
    Characteristic = label,
    Overall = summarise_group(data),
    `No SBIM` = summarise_group(filter(data, .data[[by_var]] == "No SBIM")),
    `Any SBIM` = summarise_group(filter(data, .data[[by_var]] == "Any SBIM"))
  )
}

cat_rows <- function(data, var, label, by_var = "any_sterol") {
  values <- data %>% filter(!is.na(.data[[var]])) %>% pull(.data[[var]]) %>% as.character()
  levels_all <- if (is.factor(data[[var]])) levels(data[[var]]) else sort(unique(values))
  levels_all <- levels_all[levels_all %in% unique(values)]
  denom_all <- nrow(data)
  denom_no <- sum(data[[by_var]] == "No SBIM")
  denom_any <- sum(data[[by_var]] == "Any SBIM")
  bind_rows(
    tibble(Characteristic = label, Overall = "", `No SBIM` = "", `Any SBIM` = ""),
    map_dfr(levels_all, function(lvl) {
      tibble(
        Characteristic = paste0("  ", lvl),
        Overall = fmt_n_pct(sum(as.character(data[[var]]) == lvl, na.rm = TRUE), denom_all),
        `No SBIM` = fmt_n_pct(sum(data[[by_var]] == "No SBIM" & as.character(data[[var]]) == lvl, na.rm = TRUE), denom_no),
        `Any SBIM` = fmt_n_pct(sum(data[[by_var]] == "Any SBIM" & as.character(data[[var]]) == lvl, na.rm = TRUE), denom_any)
      )
    })
  )
}

event_rate_by_level <- function(data, exposure, target_level = NULL) {
  out <- data %>%
    mutate(.exposure_level = as.character(.data[[exposure]])) %>%
    group_by(.exposure_level) %>%
    summarise(
      n = n(),
      events = sum(ASD_Grouper_diagnosed == 1, na.rm = TRUE),
      event_rate = events / n,
      event_rate_label = paste0(fmt_n(events), " / ", fmt_n(n), " (", fmt_pct(event_rate), ")"),
      .groups = "drop"
    )
  if (!is.null(target_level)) out <- out %>% filter(.exposure_level == target_level)
  out
}

extract_exposure_row <- function(tidy_fit, exposure, target_level = NULL) {
  rows <- tidy_fit %>%
    filter(term == exposure | str_starts(term, exposure)) %>%
    filter(!str_detect(term, ":"))
  if (!is.null(target_level)) {
    rows_target <- rows %>% filter(str_detect(term, fixed(target_level)))
    if (nrow(rows_target) > 0) rows <- rows_target
  }
  if (nrow(rows) == 0) {
    rows <- tidy_fit %>% filter(str_detect(term, fixed(exposure))) %>% filter(!str_detect(term, ":")) %>% slice(1)
  }
  rows %>%
    slice(1) %>%
    transmute(
      hr = estimate,
      conf_low = conf.low,
      conf_high = conf.high,
      hr_ci = format_hr_ci(estimate, conf.low, conf.high),
      p_value = p.value,
      p_value_label = clean_p_value(p.value)
    )
}

make_compact_model <- function(data, exposure, target_level = NULL, covars, output_label, filter_expr = NULL, interactions = NULL) {
  d <- data
  if (!is.null(filter_expr)) d <- d %>% filter(!!rlang::parse_expr(filter_expr))
  d <- d %>% filter(!is.na(ASD_Grouper_time_to_diagnosis), !is.na(ASD_Grouper_diagnosed), !is.na(.data[[exposure]]))
  if (is.factor(d[[exposure]])) d[[exposure]] <- droplevels(d[[exposure]])

  if (length(unique(na.omit(d[[exposure]]))) < 2) {
    return(tibble(
      Exposure = output_label, n = nrow(d), Events = sum(d$ASD_Grouper_diagnosed == 1, na.rm = TRUE),
      Event_Rate = NA_character_, Unadjusted_HR = NA_real_, Unadjusted_LCL = NA_real_,
      Unadjusted_UCL = NA_real_, Unadjusted_HR_CI = NA_character_, Unadjusted_P = NA_character_,
      Adjusted_HR = NA_real_, Adjusted_LCL = NA_real_, Adjusted_UCL = NA_real_,
      Adjusted_HR_CI = NA_character_, Adjusted_P = NA_character_, Note = "Skipped because exposure had fewer than two observed levels."
    ))
  }

  event_row <- event_rate_by_level(d, exposure, target_level)
  fit_uv <- coxph(make_surv_formula(exposure), data = d)
  rhs <- c(covars, exposure)
  if (!is.null(interactions)) rhs <- c(rhs, paste0(exposure, ":", interactions))
  fit_mv <- coxph(make_surv_formula(rhs), data = d)
  uv_row <- fit_uv %>% tidy(exponentiate = TRUE, conf.int = TRUE) %>% extract_exposure_row(exposure, target_level)
  mv_row <- fit_mv %>% tidy(exponentiate = TRUE, conf.int = TRUE) %>% extract_exposure_row(exposure, target_level)

  tibble(
    Exposure = output_label,
    n = ifelse(nrow(event_row) == 1, event_row$n, nrow(d)),
    Events = ifelse(nrow(event_row) == 1, event_row$events, sum(d$ASD_Grouper_diagnosed == 1, na.rm = TRUE)),
    Event_Rate = ifelse(nrow(event_row) == 1, event_row$event_rate_label, NA_character_),
    Unadjusted_HR = uv_row$hr,
    Unadjusted_LCL = uv_row$conf_low,
    Unadjusted_UCL = uv_row$conf_high,
    Unadjusted_HR_CI = uv_row$hr_ci,
    Unadjusted_P = uv_row$p_value_label,
    Adjusted_HR = mv_row$hr,
    Adjusted_LCL = mv_row$conf_low,
    Adjusted_UCL = mv_row$conf_high,
    Adjusted_HR_CI = mv_row$hr_ci,
    Adjusted_P = mv_row$p_value_label,
    Note = NA_character_
  )
}

make_full_model <- function(data, exposure, target_level = NULL, covars, output_label, filter_expr = NULL, interactions = NULL, adjusted_only = FALSE) {
  d <- data
  if (!is.null(filter_expr)) d <- d %>% filter(!!rlang::parse_expr(filter_expr))
  d <- d %>% filter(!is.na(ASD_Grouper_time_to_diagnosis), !is.na(ASD_Grouper_diagnosed), !is.na(.data[[exposure]]))
  if (is.factor(d[[exposure]])) d[[exposure]] <- droplevels(d[[exposure]])
  if (length(unique(na.omit(d[[exposure]]))) < 2) {
    return(tibble(Output = output_label, Model = "Not fit", term = NA_character_, HR = NA_real_, conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_, `HR (95% CI)` = NA_character_, `p value` = NA_character_))
  }

  rhs <- c(covars, exposure)
  if (!is.null(interactions)) rhs <- c(rhs, paste0(exposure, ":", interactions))
  fits <- list(Adjusted = coxph(make_surv_formula(rhs), data = d))
  if (!adjusted_only) fits <- c(list(Unadjusted = coxph(make_surv_formula(exposure), data = d)), fits)

  purrr::imap_dfr(fits, function(fit, nm) {
    tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
      transmute(
        Output = output_label,
        Model = nm,
        term = term,
        HR = estimate,
        conf.low = conf.low,
        conf.high = conf.high,
        p.value = p.value,
        `HR (95% CI)` = format_hr_ci(estimate, conf.low, conf.high),
        `p value` = clean_p_value(p.value)
      )
  })
}

write_model_table <- function(x, path) {
  x %>%
    transmute(
      Exposure,
      N = fmt_n(n),
      `ASD Events` = fmt_n(Events),
      `Event Rate` = Event_Rate,
      `Unadjusted HR (95% CI)` = Unadjusted_HR_CI,
      `Unadjusted p` = Unadjusted_P,
      `Adjusted HR (95% CI)` = Adjusted_HR_CI,
      `Adjusted p` = Adjusted_P,
      Note
    ) %>%
    write_csv_safely(path)
}

make_forest_labeltext <- function(data, covariate_header) {
  plot_df <- data %>%
    filter(
      !is.na(Unadjusted_HR),
      !is.na(Unadjusted_LCL),
      !is.na(Unadjusted_UCL),
      !is.na(Adjusted_HR),
      !is.na(Adjusted_LCL),
      !is.na(Adjusted_UCL),
      is.finite(Unadjusted_HR),
      is.finite(Unadjusted_LCL),
      is.finite(Unadjusted_UCL),
      is.finite(Adjusted_HR),
      is.finite(Adjusted_LCL),
      is.finite(Adjusted_UCL)
    ) %>%
    mutate(
      Covariate = Exposure,
      N.Events.N = Event_Rate,
      Unadjusted.CI = sprintf("%.2f (%.2f, %.2f)", Unadjusted_HR, Unadjusted_LCL, Unadjusted_UCL),
      Adjusted.CI = sprintf("%.2f (%.2f, %.2f)", Adjusted_HR, Adjusted_LCL, Adjusted_UCL),
      Blank_Unadjusted = paste(rep(" ", 20), collapse = " "),
      Blank_Adjusted = paste(rep(" ", 20), collapse = " "),
      Spacer = paste(rep(" ", 5), collapse = " ")
    )

  labeltext <- plot_df[, c(
    "Covariate",
    "N.Events.N",
    "Unadjusted.CI",
    "Blank_Unadjusted",
    "Spacer",
    "Adjusted.CI",
    "Blank_Adjusted"
  )]

  colnames(labeltext) <- c(
    covariate_header,
    "N Events / N (%)",
    "Unadjusted HR (95% CI)",
    "",
    "",
    "Adjusted HR (95% CI)",
    ""
  )

  list(plot_df = plot_df, labeltext = labeltext)
}

forestploter_theme <- function() {
  tm <- forest_theme(
    base_size = 9,
    ci_pch = c(16, 16),
    ci_col = "black",
    ci_fill = "black",
    ci_alpha = 0.8,
    ci_lty = 1,
    ci_lwd = 1.5,
    ci_Theight = 0.2,
    refline_lwd = gpar(lwd = 1, lty = "dashed", col = "grey20"),
    vertline_lwd = 1,
    vertline_lty = "dashed",
    vertline_col = "grey20",
    footnote_cex = 1,
    legend_name = "Model",
    legend_value = c("Unadjusted", "Adjusted"),
    core = list(padding = unit(c(4, 3), "mm"))
  )

  tm$core$fg_params <- list(
    list(fontface = "bold"),
    list(fontface = "plain"),
    list(fontface = "plain"),
    list(fontface = "plain"),
    list(fontface = "plain"),
    list(fontface = "plain"),
    list(fontface = "plain")
  )

  tm
}

forest_page_dimensions <- function(orientation = "landscape", page_size = "letter") {
  orientation <- match.arg(orientation, c("portrait", "landscape"))
  page_size <- match.arg(page_size, c("letter"))

  if (orientation == "portrait") {
    return(list(width = 8.5, height = 11))
  }

  list(width = 11, height = 8.5)
}

choose_forest_orientation <- function(plot_df,
                                      labeltext,
                                      include_unadjusted = TRUE,
                                      page_orientation = "auto") {
  if (!page_orientation %in% c("auto", "portrait", "landscape")) {
    stop("page_orientation must be 'auto', 'portrait', or 'landscape'.")
  }

  if (page_orientation != "auto") {
    return(page_orientation)
  }

  label_width <- max(nchar(as.character(labeltext[[1]])), na.rm = TRUE)
  n_rows <- nrow(plot_df)

  if (include_unadjusted || label_width > 18 || n_rows > 10) {
    return("landscape")
  }

  "portrait"
}

save_forestploter <- function(plot_obj,
                              path_base,
                              page_orientation = "landscape",
                              page_size = "letter",
                              dpi = 300) {
  dir.create(dirname(path_base), recursive = TRUE, showWarnings = FALSE)

  dims <- forest_page_dimensions(
    orientation = page_orientation,
    page_size = page_size
  )

  png(
    filename = paste0(path_base, ".png"),
    width = dims$width,
    height = dims$height,
    units = "in",
    res = dpi,
    bg = "white"
  )
  grid::grid.draw(plot_obj)
  dev.off()

  pdf(
    file = paste0(path_base, ".pdf"),
    width = dims$width,
    height = dims$height,
    bg = "white",
    paper = "special"
  )
  grid::grid.draw(plot_obj)
  dev.off()

  invisible(plot_obj)
}

plot_forest <- function(data,
                        path_base,
                        x_label,
                        width = NULL,
                        height = NULL,
                        x_limits = c(0.95, 5),
                        x_breaks = c(1, 1.5, 2, 3, 5),
                        covariate_header = "Characteristic",
                        arrow_labels = c("Favors no ASD", "Favors ASD"),
                        include_unadjusted = TRUE,
                        page_orientation = "auto",
                        page_size = "letter") {
  prepared <- make_forest_labeltext(data, covariate_header)
  plot_df <- prepared$plot_df
  labeltext <- prepared$labeltext

  if (nrow(plot_df) == 0) {
    warning("No estimable rows available for forest plot: ", path_base)
    return(invisible(NULL))
  }

  p <- forest(
    labeltext,
    est = list(plot_df$Unadjusted_HR, plot_df$Adjusted_HR),
    lower = list(plot_df$Unadjusted_LCL, plot_df$Adjusted_LCL),
    upper = list(plot_df$Unadjusted_UCL, plot_df$Adjusted_UCL),
    ci_column = c(4, 7),
    ref_line = 1,
    xlim = x_limits,
    ticks_at = x_breaks,
    arrow_lab = arrow_labels,
    x_trans = "log",
    xlab = x_label,
    theme = forestploter_theme()
  )

  resolved_orientation <- choose_forest_orientation(
    plot_df = plot_df,
    labeltext = labeltext,
    include_unadjusted = include_unadjusted,
    page_orientation = page_orientation
  )

  save_forestploter(
    p,
    path_base,
    page_orientation = resolved_orientation,
    page_size = page_size
  )
}


figure_survival_theme <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title = element_text(face = "plain"),
      plot.margin = margin(6, 10, 6, 6)
    )
}

prepare_cumulative_incidence_plot_data <- function(df) {
  df %>%
    mutate(
      any_sterol_plot = case_when(
        as.character(any_sterol) %in% c("No SBIM", "No Sterol") ~ "No Sterol Biosynthesis-Inhibiting Medication",
        as.character(any_sterol) %in% c("Any SBIM", "Any Sterol") ~ "Sterol Biosynthesis-Inhibiting Medication",
        TRUE ~ as.character(any_sterol)
      ),
      any_sterol_plot = factor(any_sterol_plot, levels = names(figure1_palette)),
      SBIM_factor = factor(SBIM_factor, levels = names(figure2_palette))
    )
}

year_axis_labels <- function(years) ifelse(years == 1, "1 Year", paste(years, "Years"))

risk_table_from_survfit <- function(fit, times) {
  s <- summary(fit, times = times)
  tibble(
    Stratum = s$strata,
    Time_Days = s$time,
    Time_Years = Time_Days / 365,
    N_Risk = s$n.risk,
    Events_Interval = s$n.event,
    Censor_Interval = s$n.censor,
    Survival = s$surv,
    Cumulative_Incidence = 1 - s$surv
  ) %>%
    group_by(Stratum) %>%
    mutate(
      Cumulative_Events = cumsum(Events_Interval),
      Cumulative_Censor = cumsum(Censor_Interval)
    ) %>%
    ungroup() %>%
    select(Stratum, Time_Days, Time_Years, N_Risk, Cumulative_Events, Cumulative_Censor, Events_Interval, Censor_Interval, Survival, Cumulative_Incidence)
}

save_ggsurvfit_plot <- function(plot_obj, path_base, width, height, dpi = 300) {
  built_plot <- ggsurvfit_build(plot_obj)
  ggsave(filename = paste0(path_base, ".png"), plot = built_plot, width = width, height = height, dpi = dpi)
  ggsave(filename = paste0(path_base, ".pdf"), plot = built_plot, width = width, height = height)
  invisible(built_plot)
}

plot_figure1_cumulative_incidence <- function(data, output_figure_dir = get("figure_dir", envir = .GlobalEnv), output_table_dir = get("table_dir", envir = .GlobalEnv), y_limit = 0.15) {
  plot_df <- prepare_cumulative_incidence_plot_data(data)
  risk_times <- seq(365, 3650, by = 365)
  fit <- survfit2(Surv(ASD_Grouper_time_to_diagnosis, ASD_Grouper_diagnosed) ~ any_sterol_plot, data = plot_df)
  p <- fit %>%
    ggsurvfit(type = "risk", linewidth = 0.8) +
    add_confidence_interval() +
    add_risktable(risktable_stats = c("n.risk", "cum.censor", "cum.event"), risktable_height = 0.28) +
    add_pvalue(caption = "Log-rank {p.value}") +
    coord_cartesian(xlim = c(0, 3650), ylim = c(0, y_limit)) +
    scale_x_continuous(breaks = risk_times, labels = year_axis_labels(seq(1, 10))) +
    scale_y_continuous(labels = scales::percent, limits = c(0, y_limit), expand = c(0.01, 0)) +
    scale_color_manual(values = figure1_palette, drop = FALSE) +
    scale_fill_manual(values = figure1_palette, drop = FALSE) +
    guides(color = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    figure_survival_theme() +
    labs(x = "Years from Birth to Autism Spectrum Disorder", y = "Cumulative Incidence", color = NULL, fill = NULL)
  built_plot <- save_ggsurvfit_plot(p, file.path(output_figure_dir, "Figure_1_cumulative_incidence_any_sbim"), width = 8, height = 7.2)
  write_csv_safely(risk_table_from_survfit(survfit(Surv(ASD_Grouper_time_to_diagnosis, ASD_Grouper_diagnosed) ~ any_sterol_plot, data = plot_df), risk_times), file.path(output_table_dir, "Figure_1_risk_table_summary.csv"))
  invisible(built_plot)
}

plot_figure2_cumulative_incidence <- function(data, output_figure_dir = get("figure_dir", envir = .GlobalEnv), output_table_dir = get("table_dir", envir = .GlobalEnv), y_limit = 0.15) {
  plot_df <- prepare_cumulative_incidence_plot_data(data)
  risk_times <- seq(730, 3650, by = 730)
  fit <- survfit2(Surv(ASD_Grouper_time_to_diagnosis, ASD_Grouper_diagnosed) ~ SBIM_factor, data = plot_df)
  p <- fit %>%
    ggsurvfit(type = "risk", linewidth = 0.8) +
    add_confidence_interval() +
    add_risktable(risktable_stats = c("n.risk", "cum.censor", "cum.event"), risktable_height = 0.34) +
    add_pvalue(caption = "Log-rank {p.value}") +
    coord_cartesian(xlim = c(0, 3650), ylim = c(0, y_limit)) +
    scale_x_continuous(breaks = risk_times, labels = year_axis_labels(seq(2, 10, by = 2))) +
    scale_y_continuous(labels = scales::percent, limits = c(0, y_limit), expand = c(0.01, 0)) +
    scale_color_manual(values = figure2_palette, drop = FALSE) +
    scale_fill_manual(values = figure2_palette, drop = FALSE) +
    guides(color = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    figure_survival_theme() +
    labs(x = "Years from Birth to Autism Spectrum Disorder", y = "Cumulative Incidence", color = NULL, fill = NULL)
  built_plot <- save_ggsurvfit_plot(p, file.path(output_figure_dir, "Figure_2_cumulative_incidence_sbim_count"), width = 8, height = 7.8)
  write_csv_safely(risk_table_from_survfit(survfit(Surv(ASD_Grouper_time_to_diagnosis, ASD_Grouper_diagnosed) ~ SBIM_factor, data = plot_df), risk_times), file.path(output_table_dir, "Figure_2_risk_table_summary.csv"))
  invisible(built_plot)
}

plot_figure4_hr_7dhc_correlation <- function(individual_results, output_figure_dir = get("figure_dir", envir = .GlobalEnv), output_table_dir = get("table_dir", envir = .GlobalEnv)) {
  hr_tbl <- individual_results %>%
    transmute(
      drug = case_when(Exposure == "Trazodone HCl" ~ "Trazodone", Exposure == "Sertraline HCl" ~ "Sertraline", TRUE ~ Exposure),
      hr = Adjusted_HR,
      lcl = Adjusted_LCL,
      ucl = Adjusted_UCL
    ) %>%
    filter(drug %in% c("Aripiprazole", "Trazodone", "Sertraline", "Metoprolol", "Fluoxetine", "Bupropion", "Haloperidol")) %>%
    distinct(drug, .keep_all = TRUE)
  dhc_tbl <- tibble::tribble(
    ~drug,          ~fc_7dhc_mean, ~fc_7dhc_sem,
    "Aripiprazole",  7.5,           3.2,
    "Trazodone",     3.7,           1.7,
    "Sertraline",    2.7,           0.7,
    "Metoprolol",    2.5,           1.3,
    "Fluoxetine",    2.2,           0.5,
    "Bupropion",     2.0,           0.2,
    "Haloperidol",   1.8,           0.3
  )
  plot_df <- hr_tbl %>% left_join(dhc_tbl, by = "drug") %>% filter(!is.na(hr), !is.na(fc_7dhc_mean), !is.na(fc_7dhc_sem))
  if (nrow(plot_df) < 3) {
    warning("Figure 4 was not generated because fewer than 3 drugs had valid HR and 7-DHC values.")
    return(invisible(NULL))
  }
  fit <- lm(fc_7dhc_mean ~ hr, data = plot_df)
  r2lab <- signif(summary(fit)$r.squared, 4)
  plab <- sprintf("%.3f", coef(summary(fit))[2, 4])
  p <- ggplot(plot_df, aes(x = hr, y = fc_7dhc_mean)) +
    geom_point(size = 4, color = "#52BCD5", alpha = 0.85) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 1, color = "#E44A36", fill = "#F2A59B", alpha = 0.20) +
    ggrepel::geom_text_repel(aes(label = drug), size = 3.6, max.overlaps = Inf, color = "black", segment.color = NA) +
    annotate("text", x = 1.10, y = 7.55, hjust = 0, vjust = 1, parse = TRUE, label = paste0("atop(R^2==", r2lab, ",~~p==", plab, ")"), size = 4.2) +
    scale_x_log10(name = "Adjusted ASD Hazard Ratio (log scale)", limits = c(0.95, 2.55), breaks = c(1.00, 1.25, 1.50, 2.00, 2.50)) +
    scale_y_continuous(name = "FC Increase in 7-DHC", limits = c(0, 8), breaks = 0:8, expand = expansion(mult = c(0, 0.02))) +
    theme_minimal(base_size = 13) +
    theme(axis.title = element_text(face = "bold"), panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.3, color = "grey80"), plot.margin = margin(6, 10, 6, 6), axis.line = element_line(linewidth = 0.6, colour = "black"), axis.ticks = element_line(linewidth = 0.6, colour = "black"))
  ggsave(filename = file.path(output_figure_dir, "Figure_4_hr_7dhc_correlation.png"), plot = p, width = 7, height = 5, dpi = 300)
  ggsave(filename = file.path(output_figure_dir, "Figure_4_hr_7dhc_correlation.pdf"), plot = p, width = 7, height = 5)
  write_csv_safely(plot_df, file.path(output_table_dir, "Figure_4_plot_data.csv"))
  invisible(p)
}

ensure_maternal_state <- function(df) {
  if ("maternal_state" %in% names(df)) return(df)
  states <- state.abb
  probs <- rep(1 / length(states), length(states))
  df %>% mutate(maternal_state = sample(states, n(), replace = TRUE, prob = probs))
}

write_static_supplemental_metadata <- function() {
  supp_index <- tibble::tribble(
    ~Supplemental_Material, ~Title, ~Generated_Output, ~Notes,
    "01", "ASD and covariate diagnoses", "Supplemental_01_diagnosis_categories.csv", "Public synthetic repository provides diagnosis category scaffold, not the full proprietary concept export.",
    "02", "Medication names", "Supplemental_02_medication_names.csv", "Medication groups used by the synthetic public analysis.",
    "03", "Medication actions", "Supplemental_03_medication_actions.csv", "Medication class and sterol-related action scaffold.",
    "04", "Medication timing logic and ascertainment strategy", "Supplemental_04_medication_timing_logic.csv", "Public text version of the timing logic.",
    "05", "Patient identification flowchart", "Not generated", "Excluded by request.",
    "06", "Geographic data", "Supplemental_06_geographic_data.csv; Supplemental_Figure_06_geographic_distribution.*", "Synthetic geographic coverage figure/data.",
    "07", "Increases in SBIM utilization", "Supplemental_07_sbim_utilization_by_year.csv; Supplemental_Figure_07_sbim_utilization_by_year.*", "Synthetic annual SBIM utilization.",
    "08", "Polypharmacy data", "Supplemental_08_polypharmacy_full_model_output.csv", "Full Cox outputs for 1+, 2+, 3+, and 4+ SBIM models.",
    "09", "BMI data", "Supplemental_09_bmi_full_model_output.csv", "BMI complete-case model for 1+ SBIM.",
    "10", "Psychiatric diagnoses covariates", "Supplemental_10_psychiatric_interaction_full_model_output.csv", "Adjusted interaction models for individual SBIMs, polypharmacy, and selected combinations.",
    "11", "Psych diagnoses aHR", "Supplemental_Figure_11_mental_health_adjusted_individual_sbim.*; Supplemental_11_mental_health_adjusted_individual_sbim_plot_data.csv", "Mental-health-adjusted individual SBIM forest plot.",
    "12", "HR figure for control meds", "Supplemental_Figure_12_control_medication_hazard_ratios.*", "Unadjusted and adjusted control medication forest plot.",
    "13", "Table HR for control meds", "Supplemental_13_control_medication_hazard_ratios.csv", "Compact control medication HR table.",
    "14", "Control medications and psychiatric diagnoses", "Supplemental_Material_14_control_medications_and_psychiatric_diagnoses.csv", "Compact psychiatric-diagnosis-adjusted control medication models."
  )
  diagnosis_categories <- tibble::tribble(
    ~Category, ~Description,
    "ASD", "Autism spectrum disorder diagnoses.",
    "Diabetes Mellitus", "Diabetes mellitus and diabetes in pregnancy.",
    "Pre-eclampsia/Eclampsia", "Pre-eclampsia and eclampsia diagnoses.",
    "Anxiety Disorder", "Anxiety and related disorders.",
    "Major Depression", "Major depressive disorder diagnoses.",
    "Bipolar Disorder", "Bipolar disorder diagnoses.",
    "Schizophrenia", "Schizophrenia diagnoses.",
    "Schizoaffective Disorders", "Schizoaffective disorder diagnoses."
  )
  medication_names <- tibble::tibble(
    Medication = unname(sbim_map),
    Synthetic_Column = names(sbim_map),
    Exposure_Group = "Sterol biosynthesis-inhibiting medication"
  ) %>% bind_rows(
    tibble::tibble(
      Medication = unname(comparator_map),
      Synthetic_Column = names(comparator_map),
      Exposure_Group = "Control medication"
    )
  )
  medication_actions <- tibble::tribble(
    ~Medication, ~Class, ~Sterol_Related_Action,
    "Cariprazine HCl", "Atypical antipsychotic", "Post-lanosterol inhibition",
    "Aripiprazole", "Atypical antipsychotic", "Post-lanosterol inhibition",
    "Trazodone HCl", "SARI antidepressant", "Post-lanosterol inhibition",
    "Fluoxetine", "SSRI antidepressant", "Post-lanosterol inhibition",
    "Bupropion", "NDRI antidepressant", "Post-lanosterol inhibition",
    "Sertraline HCl", "SSRI antidepressant", "Post-lanosterol inhibition",
    "Buspirone HCl", "Anxiolytic", "Post-lanosterol inhibition",
    "Haloperidol", "Typical antipsychotic", "Post-lanosterol inhibition",
    "Metoprolol", "Beta blocker", "Post-lanosterol inhibition",
    "Nebivolol HCl", "Beta blocker", "Post-lanosterol inhibition",
    "Propranolol HCl", "Beta blocker", "Post-lanosterol inhibition",
    "Atorvastatin Calcium", "Statin", "Pre-squalene inhibition",
    "Simvastatin", "Statin", "Pre-squalene inhibition",
    "Rosuvastatin Calcium", "Statin", "Pre-squalene inhibition",
    "Pravastatin Sodium", "Statin", "Pre-squalene inhibition"
  )
  timing_logic <- tibble::tribble(
    ~Medication_Record_Type, ~Pregnancy_Overlap_Rule, ~Synthetic_Repository_Note,
    "Prescribed/Dispensed/Administered", "Included when medication start/end dates overlap any part of pregnancy.", "Synthetic data encode exposure indicators only.",
    "Ordered", "Included when the active order period overlaps the pregnancy window, including orders initiated before conception and continuing into pregnancy.", "Synthetic data encode exposure indicators only.",
    "Orders ending before pregnancy", "Excluded when medication activity ends before pregnancy start.", "Synthetic data encode exposure indicators only."
  )
  write_csv_safely(supp_index, file.path(table_dir, "Supplemental_Material_Index.csv"))
  write_csv_safely(diagnosis_categories, file.path(table_dir, "Supplemental_01_diagnosis_categories.csv"))
  write_csv_safely(medication_names, file.path(table_dir, "Supplemental_02_medication_names.csv"))
  write_csv_safely(medication_actions, file.path(table_dir, "Supplemental_03_medication_actions.csv"))
  write_csv_safely(timing_logic, file.path(table_dir, "Supplemental_04_medication_timing_logic.csv"))
}


#==============================================================================
# Publication-style supplemental model tables
#==============================================================================

reference_level_map <- list(
  any_sterol = "No SBIM",
  Sterol_1plus = "No SBIM",
  Sterol_2plus = "No SBIM",
  Sterol_3plus = "No SBIM",
  Sterol_4plus = "No SBIM",
  race_clean = "White",
  ethnicity_clean = "Not Hispanic or Latino",
  diabetes_combined = "No Diabetes",
  pre_eclampsia_eclampsia_during_pregnancy = "No Pre-eclampsia/Eclampsia",
  smoked_during_pregnancy = "No Tobacco Use",
  alcohol_use_during_pregnancy = "No Alcohol Use",
  SVI_Quartile = "Q4: Highest SVI",
  RUCA_Category = "Urban",
  bipolar_combined = "No Bipolar Disorder",
  schizophrenia_combined = "No Schizophrenia",
  schizoaffective_combined = "No Schizoaffective Disorder",
  anxiety_combined = "No Anxiety",
  depression_combined = "No Depression",
  bmi_category = "Normal weight (18.5-24.9)"
)

variable_label_map <- c(
  race_clean = "Race",
  ethnicity_clean = "Ethnicity",
  diabetes_combined = "Diabetes",
  pre_eclampsia_eclampsia_during_pregnancy = "Pre-Eclampsia/Eclampsia",
  smoked_during_pregnancy = "Tobacco Use During Pregnancy",
  alcohol_use_during_pregnancy = "Alcohol Use During Pregnancy",
  MaternalAgeYears = "Maternal Age (Years)",
  year_of_birth = "Year of Birth",
  SVI_Quartile = "Social Vulnerability Index (SVI)",
  RUCA_Category = "Rurality",
  bmi_category = "Pre-Pregnancy BMI",
  bipolar_combined = "Bipolar Disorder",
  schizophrenia_combined = "Schizophrenia",
  schizoaffective_combined = "Schizoaffective Disorder",
  anxiety_combined = "Anxiety",
  depression_combined = "Depression"
)

friendly_term_label <- function(x) {
  out <- as.character(x)
  out <- stringr::str_replace_all(out, "1\\+ SBIM", "1+ SBIM")
  out <- stringr::str_replace_all(out, "2\\+ SBIMs", "2+ SBIMs")
  out <- stringr::str_replace_all(out, "3\\+ SBIMs", "3+ SBIMs")
  out <- stringr::str_replace_all(out, "4\\+ SBIMs", "4+ SBIMs")
  out <- stringr::str_replace_all(out, "Hcl", "HCl")
  out <- stringr::str_replace_all(out, "Pre-eclampsia/Eclampsia", "Pre-Eclampsia/Eclampsia")
  out <- stringr::str_replace_all(out, "No Pre-eclampsia/Eclampsia", "No Pre-Eclampsia/Eclampsia")
  out
}

level_values <- function(data, var) {
  vals <- data[[var]]
  if (is.factor(vals)) {
    lev <- levels(droplevels(vals))
  } else {
    lev <- sort(unique(as.character(vals[!is.na(vals)])))
  }
  lev[!is.na(lev)]
}

row_event_summary <- function(data, var, level = NULL) {
  if (is.null(level)) {
    d <- data
  } else {
    d <- data %>% filter(as.character(.data[[var]]) == as.character(level))
  }

  n_total <- nrow(d)
  n_events <- sum(d$ASD_Grouper_diagnosed == 1, na.rm = TRUE)

  if (n_total == 0) return(NA_character_)

  paste0(
    fmt_n(n_events), " / ", fmt_n(n_total), " (",
    scales::percent(n_events / n_total, accuracy = 0.1), ")"
  )
}

model_term_stats <- function(tidy_df, term_name) {
  out <- tidy_df %>% filter(.data$term == term_name) %>% slice(1)
  if (nrow(out) == 0) {
    return(list(hr_ci = NA_character_, p_value = NA_character_, hr = NA_real_, lcl = NA_real_, ucl = NA_real_))
  }

  list(
    hr_ci = format_hr_ci(out$estimate, out$conf.low, out$conf.high),
    p_value = clean_p_value(out$p.value),
    hr = out$estimate,
    lcl = out$conf.low,
    ucl = out$conf.high
  )
}

find_factor_term <- function(tidy_df, var, level) {
  exact <- paste0(var, level)
  if (exact %in% tidy_df$term) return(exact)

  candidates <- tidy_df$term[stringr::str_starts(tidy_df$term, fixed(var))]
  if (length(candidates) == 0) return(NA_character_)

  stripped <- stringr::str_remove(candidates, paste0("^", var))
  match_idx <- which(stripped == level)
  if (length(match_idx) > 0) return(candidates[match_idx[1]])

  match_idx <- which(stringr::str_detect(candidates, fixed(level)))
  if (length(match_idx) > 0) return(candidates[match_idx[1]])

  NA_character_
}

safe_tidy_cox <- function(formula, data) {
  fit <- survival::coxph(formula, data = data)
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE)
}

publication_header_row <- function(model_section, characteristic) {
  tibble::tibble(
    `Model Section` = model_section,
    Characteristic = characteristic,
    `N Events / N (%)` = "",
    `Unadjusted Hazard Ratio (95% CI)` = "",
    `Unadjusted p value` = "",
    `Adjusted Hazard Ratio (95% CI)` = "",
    `Adjusted p value` = ""
  )
}

publication_value_row <- function(model_section,
                                  characteristic,
                                  event_summary = "",
                                  unadjusted_hr = "",
                                  unadjusted_p = "",
                                  adjusted_hr = "",
                                  adjusted_p = "") {
  tibble::tibble(
    `Model Section` = model_section,
    Characteristic = characteristic,
    `N Events / N (%)` = event_summary,
    `Unadjusted Hazard Ratio (95% CI)` = unadjusted_hr,
    `Unadjusted p value` = unadjusted_p,
    `Adjusted Hazard Ratio (95% CI)` = adjusted_hr,
    `Adjusted p value` = adjusted_p
  )
}

publication_factor_rows <- function(data,
                                    var,
                                    section_label,
                                    model_section,
                                    adjusted_tidy,
                                    include_unadjusted = TRUE) {
  levels_all <- level_values(data, var)
  if (length(levels_all) == 0) return(tibble())

  ref <- reference_level_map[[var]]
  if (is.null(ref) || !ref %in% levels_all) ref <- levels_all[1]
  ordered_levels <- c(ref, setdiff(levels_all, ref))

  unadjusted_tidy <- NULL
  if (include_unadjusted && length(ordered_levels) > 1) {
    unadjusted_tidy <- safe_tidy_cox(make_surv_formula(var), data)
  }

  bind_rows(
    publication_header_row(model_section, section_label),
    purrr::map_dfr(ordered_levels, function(lvl) {
      event_summary <- row_event_summary(data, var, lvl)

      if (lvl == ref) {
        return(publication_value_row(
          model_section = model_section,
          characteristic = paste0("  ", friendly_term_label(lvl)),
          event_summary = event_summary,
          unadjusted_hr = "Reference",
          unadjusted_p = "",
          adjusted_hr = "Reference",
          adjusted_p = ""
        ))
      }

      term <- find_factor_term(adjusted_tidy, var, lvl)
      adj <- if (!is.na(term)) model_term_stats(adjusted_tidy, term) else list(hr_ci = NA_character_, p_value = NA_character_)

      uv <- list(hr_ci = "", p_value = "")
      if (include_unadjusted && !is.null(unadjusted_tidy)) {
        uv_term <- find_factor_term(unadjusted_tidy, var, lvl)
        if (!is.na(uv_term)) uv <- model_term_stats(unadjusted_tidy, uv_term)
      }

      publication_value_row(
        model_section = model_section,
        characteristic = paste0("  ", friendly_term_label(lvl)),
        event_summary = event_summary,
        unadjusted_hr = uv$hr_ci,
        unadjusted_p = uv$p_value,
        adjusted_hr = adj$hr_ci,
        adjusted_p = adj$p_value
      )
    })
  )
}

publication_continuous_row <- function(data,
                                       var,
                                       label,
                                       model_section,
                                       adjusted_tidy,
                                       include_unadjusted = TRUE) {
  adj <- model_term_stats(adjusted_tidy, var)

  uv <- list(hr_ci = "", p_value = "")
  if (include_unadjusted) {
    uv_tidy <- safe_tidy_cox(make_surv_formula(var), data)
    uv <- model_term_stats(uv_tidy, var)
  }

  publication_value_row(
    model_section = model_section,
    characteristic = label,
    event_summary = "",
    unadjusted_hr = uv$hr_ci,
    unadjusted_p = uv$p_value,
    adjusted_hr = adj$hr_ci,
    adjusted_p = adj$p_value
  )
}

format_interaction_hr_ci <- function(estimate, conf.low, conf.high) {
  if (
    is.na(estimate) ||
      is.na(conf.low) ||
      is.na(conf.high) ||
      !is.finite(estimate) ||
      !is.finite(conf.low) ||
      !is.finite(conf.high) ||
      estimate <= 0 ||
      conf.low <= 0 ||
      conf.high <= 0 ||
      conf.high / conf.low > 1000 ||
      conf.high > 10000 ||
      conf.low < 0.0001
  ) {
    return("Not estimable")
  }

  format_hr_ci(estimate, conf.low, conf.high)
}

format_interaction_p_value <- function(estimate, conf.low, conf.high, p.value) {
  hr_ci <- format_interaction_hr_ci(estimate, conf.low, conf.high)
  if (hr_ci == "Not estimable") return("")
  clean_p_value(p.value)
}

publication_interaction_rows <- function(model_section,
                                         exposure,
                                         exposure_label,
                                         interaction_vars,
                                         adjusted_tidy) {
  if (is.null(interaction_vars) || length(interaction_vars) == 0) return(tibble())

  rows <- purrr::map_dfr(interaction_vars, function(v) {
    v_label <- variable_label_map[[v]]
    if (is.null(v_label) || is.na(v_label)) v_label <- v

    candidates <- adjusted_tidy %>%
      filter(stringr::str_detect(term, ":")) %>%
      filter(stringr::str_detect(term, fixed(exposure))) %>%
      filter(stringr::str_detect(term, fixed(v)))

    if (nrow(candidates) == 0) return(tibble())

    candidates %>%
      mutate(
        interaction_hr_ci = purrr::pmap_chr(
          list(estimate, conf.low, conf.high),
          ~ format_interaction_hr_ci(..1, ..2, ..3)
        ),
        interaction_p = purrr::pmap_chr(
          list(estimate, conf.low, conf.high, p.value),
          ~ format_interaction_p_value(..1, ..2, ..3, ..4)
        )
      ) %>%
      transmute(
        `Model Section` = model_section,
        Characteristic = paste0("  ", v_label, " * ", exposure_label),
        `N Events / N (%)` = "",
        `Unadjusted Hazard Ratio (95% CI)` = "",
        `Unadjusted p value` = "",
        `Adjusted Hazard Ratio (95% CI)` = interaction_hr_ci,
        `Adjusted p value` = interaction_p
      ) %>%
      slice(1)
  })

  if (nrow(rows) == 0) return(tibble())

  bind_rows(
    publication_header_row(model_section, "Interaction Terms"),
    rows
  )
}

make_publication_model_table <- function(data,
                                         exposure,
                                         target_level,
                                         covars,
                                         model_section,
                                         exposure_section_label,
                                         filter_expr = NULL,
                                         interactions = NULL,
                                         include_unadjusted = TRUE) {
  d <- data
  if (!is.null(filter_expr)) d <- d %>% filter(!!rlang::parse_expr(filter_expr))
  d <- d %>%
    filter(
      !is.na(ASD_Grouper_time_to_diagnosis),
      !is.na(ASD_Grouper_diagnosed),
      !is.na(.data[[exposure]])
    )

  if (is.factor(d[[exposure]])) d[[exposure]] <- droplevels(d[[exposure]])

  rhs <- c(covars, exposure)
  if (!is.null(interactions) && length(interactions) > 0) {
    rhs <- c(rhs, paste0(exposure, ":", interactions))
  }

  adjusted_tidy <- safe_tidy_cox(make_surv_formula(rhs), d)

  covar_rows <- purrr::map_dfr(covars, function(v) {
    label <- variable_label_map[[v]]
    if (is.null(label) || is.na(label)) label <- v

    if (is.numeric(d[[v]]) || is.integer(d[[v]])) {
      publication_continuous_row(d, v, label, model_section, adjusted_tidy, include_unadjusted)
    } else {
      publication_factor_rows(d, v, label, model_section, adjusted_tidy, include_unadjusted)
    }
  })

  bind_rows(
    publication_factor_rows(
      data = d,
      var = exposure,
      section_label = exposure_section_label,
      model_section = model_section,
      adjusted_tidy = adjusted_tidy,
      include_unadjusted = include_unadjusted
    ),
    covar_rows,
    publication_interaction_rows(
      model_section = model_section,
      exposure = exposure,
      exposure_label = target_level,
      interaction_vars = interactions,
      adjusted_tidy = adjusted_tidy
    )
  )
}

make_publication_exposure_only_table <- function(data,
                                                 exposure,
                                                 target_level,
                                                 covars,
                                                 model_section,
                                                 exposure_section_label,
                                                 filter_expr = NULL) {
  d <- data
  if (!is.null(filter_expr)) d <- d %>% filter(!!rlang::parse_expr(filter_expr))
  d <- d %>%
    filter(
      !is.na(ASD_Grouper_time_to_diagnosis),
      !is.na(ASD_Grouper_diagnosed),
      !is.na(.data[[exposure]])
    )

  if (is.factor(d[[exposure]])) d[[exposure]] <- droplevels(d[[exposure]])

  adjusted_tidy <- safe_tidy_cox(make_surv_formula(c(covars, exposure)), d)

  publication_factor_rows(
    data = d,
    var = exposure,
    section_label = exposure_section_label,
    model_section = model_section,
    adjusted_tidy = adjusted_tidy,
    include_unadjusted = TRUE
  )
}

write_publication_model_table <- function(x, path) {
  x %>%
    mutate(across(everything(), ~ tidyr::replace_na(as.character(.x), ""))) %>%
    write_csv_safely(path)
}

write_static_supplemental_metadata <- function() {
  supp_index <- tibble::tribble(
    ~Supplemental_Material, ~Title, ~Generated_Output, ~Notes,
    "06", "Geographic data", "Supplemental_Material_06_geographic_data.csv; Supplemental_Material_06_geographic_distribution.*", "Synthetic geographic coverage figure/data.",
    "07", "Increases in SBIM utilization", "Supplemental_Material_07_increases_in_sbim_utilization.csv; Supplemental_Material_07_increases_in_sbim_utilization.*", "Synthetic annual SBIM utilization.",
    "08", "Polypharmacy data", "Supplemental_Material_08_polypharmacy_data.csv", "Publication-style Cox tables for 1+, 2+, 3+, and 4+ SBIM models.",
    "09", "BMI data", "Supplemental_Material_09_bmi_data.csv", "Publication-style BMI complete-case model.",
    "10", "Psychiatric diagnoses covariates", "Supplemental_Material_10_psychiatric_diagnoses_covariates.csv", "Publication-style psychiatric diagnosis interaction models.",
    "11", "Psych diagnoses aHR", "Supplemental_Material_11_psych_diagnoses_adjusted_hazard_ratios.csv; Supplemental_Material_11_psych_diagnoses_adjusted_hazard_ratios.*", "Mental-health-adjusted individual SBIM forest plot and plot-data table.",
    "12", "HR figure for control meds", "Supplemental_Material_12_hr_figure_for_control_meds.*; Supplemental_Material_12_hr_figure_for_control_meds_plot_data.csv", "Unadjusted and adjusted control medication forest plot.",
    "13", "Table HR for control meds", "Supplemental_Material_13_table_hr_for_control_meds.csv", "Publication-style control medication HR table.",
    "14", "Control medications and psychiatric diagnoses", "Supplemental_Material_14_control_medications_and_psychiatric_diagnoses.csv", "Compact psychiatric-diagnosis-adjusted control medication models."
  )

  write_csv_safely(supp_index, file.path(table_dir, "Supplemental_Material_Index.csv"))
}


# Override table helper with publication-friendly labels for binary outcomes.
cat_rows <- function(data, var, label, by_var = "any_sterol") {
  values <- data %>% filter(!is.na(.data[[var]])) %>% pull(.data[[var]]) %>% as.character()

  if (var == "ASD_Grouper_diagnosed") {
    data <- data %>%
      mutate(
        ASD_Grouper_diagnosed = factor(
          as.integer(ASD_Grouper_diagnosed),
          levels = c(0, 1),
          labels = c("No ASD", "ASD")
        )
      )
    values <- data %>% filter(!is.na(.data[[var]])) %>% pull(.data[[var]]) %>% as.character()
  }

  levels_all <- if (is.factor(data[[var]])) levels(data[[var]]) else sort(unique(values))
  levels_all <- levels_all[levels_all %in% unique(values)]
  denom_all <- nrow(data)
  denom_no <- sum(data[[by_var]] == "No SBIM")
  denom_any <- sum(data[[by_var]] == "Any SBIM")

  bind_rows(
    tibble(Characteristic = label, Overall = "", `No SBIM` = "", `Any SBIM` = ""),
    map_dfr(levels_all, function(lvl) {
      tibble(
        Characteristic = paste0("  ", lvl),
        Overall = fmt_n_pct(sum(as.character(data[[var]]) == lvl, na.rm = TRUE), denom_all),
        `No SBIM` = fmt_n_pct(sum(data[[by_var]] == "No SBIM" & as.character(data[[var]]) == lvl, na.rm = TRUE), denom_no),
        `Any SBIM` = fmt_n_pct(sum(data[[by_var]] == "Any SBIM" & as.character(data[[var]]) == lvl, na.rm = TRUE), denom_any)
      )
    })
  )
}
