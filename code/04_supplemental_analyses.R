###############################################################################
# 04_supplemental_analyses.R
###############################################################################

source("code/02_analysis_helpers.R")

required_supp_packages <- c("usmap")
installed_supp <- rownames(installed.packages())
to_install_supp <- setdiff(required_supp_packages, installed_supp)
if (length(to_install_supp) > 0) install.packages(to_install_supp)

suppressPackageStartupMessages({
  library(usmap)
})

#==============================================================================
# 0) Load analysis-ready synthetic cohort
#==============================================================================

df <- load_synthetic_df() %>%
  prepare_asd_sterol_dataset()

#==============================================================================
# 1) Supplemental helper objects
#==============================================================================

state_births_2022 <- tibble::tribble(
  ~state, ~births_2022,
  "AL", 58364, "AK", 9469, "AZ", 82237, "AR", 36259, "CA", 420608,
  "CO", 61819, "CT", 35670, "DE", 10541, "DC", 8629, "FL", 223630,
  "GA", 124112, "HI", 17138, "ID", 23362, "IL", 134653, "IN", 81115,
  "IA", 37234, "KS", 35467, "KY", 53286, "LA", 56635, "ME", 12379,
  "MD", 68258, "MA", 68796, "MI", 103243, "MN", 63715, "MS", 34925,
  "MO", 68937, "MT", 11374, "NE", 24858, "NV", 35212, "NH", 11635,
  "NJ", 100865, "NM", 21305, "NY", 211948, "NC", 118725, "ND", 10204,
  "OH", 129191, "OK", 49156, "OR", 39820, "PA", 132622, "RI", 10276,
  "SC", 57398, "SD", 11542, "TN", 79713, "TX", 389741, "UT", 46493,
  "VT", 5071, "VA", 95565, "WA", 83882, "WV", 17513, "WI", 60668,
  "WY", 6180
)

synthetic_state_coverage <- tibble::tribble(
  ~state, ~target_coverage_pct,
  "AL", 7.0, "AK", 0.7, "AZ", 24.0, "AR", 35.0, "CA", 20.0,
  "CO", 28.0, "CT", 41.0, "DE", 12.0, "DC", 8.0, "FL", 34.0,
  "GA", 30.0, "HI", 4.0, "ID", 26.0, "IL", 45.0, "IN", 42.0,
  "IA", 38.0, "KS", 27.0, "KY", 31.0, "LA", 26.0, "ME", 24.0,
  "MD", 15.0, "MA", 22.0, "MI", 50.0, "MN", 46.0, "MS", 53.0,
  "MO", 9.0, "MT", 27.0, "NE", 37.0, "NV", 22.0, "NH", 38.0,
  "NJ", 40.0, "NM", 27.0, "NY", 35.0, "NC", 47.0, "ND", 60.0,
  "OH", 66.0, "OK", 31.0, "OR", 29.0, "PA", 44.0, "RI", 21.0,
  "SC", 31.0, "SD", 44.0, "TN", 11.0, "TX", 33.0, "UT", 26.0,
  "VT", 37.0, "VA", 34.0, "WA", 35.0, "WV", 41.0, "WI", 48.0,
  "WY", 30.0
)

supplemental_material_palette <- list(
  geographic = c("#deebf7", "#9ecae1", "#6baed6", "#3182bd", "#08519c", "#08306b"),
  sbim_categories = c(
    "1+ SBIM" = "#E44A36",
    "2+ SBIM" = "#52BCD5",
    "3+ SBIM" = "#01A187",
    "4+ SBIM" = "#3C5388"
  )
)

cosmos_births_state_df <- data.frame(
  state_abbreviation = c("OH","ND","CT","VA","PA","ID","SC","NC","HI","KY","MN","IA","MD","ME","MS",
                         "VT","SD","MI","WI","IL","LA","CO","WV","DE","OR","NE","IN","FL","TX","AR",
                         "WY","NY","MA","OK","GA","NM","NJ","TN","NV","NH","WA","MT","KS","AZ","UT",
                         "MO","CA","DC","AL","RI","AK","PR"),
  births_2022 = c(128231,9567,35332,95630,130252,22391,57820,121562,15535,52315,64015,36506,68782,
                  12093,34675,5316,11201,102321,60049,128350,56479,62383,16929,10816,39493,24345,
                  79649,224433,389741,35471,6049,207774,68584,48332,126130,21614,102893,82265,33193,
                  12077,83333,11175,34401,78547,45768,68985,419104,8075,58149,10269,9359,19112),
  cohort_births = c(84634,5473,20204,53229,67337,10921,27994,58436,7431,24319,28356,16062,29327,
                    5148,14629,2105,4330,39460,22725,47119,20354,21934,5930,3746,13333,7806,25229,
                    65163,110705,10066,1549,51644,16568,10389,22946,3696,17579,13995,5354,1938,
                    12953,1719,5206,11613,4617,6615,39649,685,4024,223,22,24),
  percent_of_state_births = c(66.00,57.21,57.18,55.66,51.70,48.77,48.42,48.07,47.83,46.49,44.30,44.00,
                              42.64,42.57,42.19,39.60,38.66,38.56,37.84,36.71,36.04,35.16,35.03,34.63,
                              33.76,32.06,31.68,29.03,28.40,28.38,25.61,24.86,24.16,21.50,18.19,17.10,
                              17.08,17.01,16.13,16.05,15.54,15.38,15.13,14.78,10.09,9.59,9.46,8.48,
                              6.92,2.17,0.24,0.13)
)

state_abbr_to_name <- data.frame(
  state = c(state.name, "District of Columbia", "Puerto Rico"),
  state_abbreviation = c(state.abb, "DC", "PR"),
  stringsAsFactors = FALSE
)

cosmos_births_state_df <- cosmos_births_state_df %>%
  inner_join(state_abbr_to_name, by = "state_abbreviation") %>%
  mutate(
    cohort_births_censored = ifelse(cohort_births <= 10, 10, cohort_births),
    percent_of_state_births_censored = pmin(percent_of_state_births, 100)
  )

assign_synthetic_maternal_state <- function(data) {
  if ("maternal_state" %in% names(data)) {
    data <- data %>% mutate(maternal_state = toupper(as.character(maternal_state)))
    valid_fraction <- mean(data$maternal_state %in% state_births_2022$state, na.rm = TRUE)
    if (!is.na(valid_fraction) && valid_fraction > 0.90) return(data)
  }

  weights <- state_births_2022 %>%
    left_join(synthetic_state_coverage, by = "state") %>%
    mutate(weight = births_2022 * target_coverage_pct / 100)

  data %>%
    mutate(
      maternal_state = sample(
        weights$state,
        size = n(),
        replace = TRUE,
        prob = weights$weight
      )
    )
}

save_plot <- function(plot_object, path_base, width, height, dpi = 300) {
  ggsave(paste0(path_base, ".png"), plot_object, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(paste0(path_base, ".pdf"), plot_object, width = width, height = height, bg = "white")
  invisible(plot_object)
}

#==============================================================================
# Supplemental Material 6. Geographic data
#==============================================================================

supplemental_material_06_table <- cosmos_births_state_df %>%
  transmute(
    `Maternal residence state` = state_abbreviation,
    `State name` = state,
    `Cohort births in 2022` = cohort_births,
    `Total births in 2022` = births_2022,
    `Percent of births represented` = percent_of_state_births,
    `log10 percent represented` = log10(pmax(percent_of_state_births, 0.1))
  ) %>%
  arrange(desc(`Percent of births represented`))

write_csv_safely(
  supplemental_material_06_table,
  file.path(table_dir, "Supplemental_Material_06_geographic_data.csv")
)

supplemental_figure_06 <- usmap::plot_usmap(
  regions = "states",
  data = cosmos_births_state_df,
  values = "percent_of_state_births_censored",
  include = state.name
) +
  scale_fill_gradientn(
    colors = supplemental_material_palette$geographic,
    trans = "log10",
    breaks = c(0.1, 0.25, 1, 5, 15, 50, 100),
    labels = function(x) paste0(x, "%"),
    limits = c(0.1, max(cosmos_births_state_df$percent_of_state_births_censored, na.rm = TRUE)),
    name = "% of State Births\n(Log Scale)",
    na.value = "#D9D9D9"
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(6, 6, 6, 6)
  )

save_plot(
  supplemental_figure_06,
  file.path(figure_dir, "Supplemental_Material_06_geographic_distribution"),
  width = 8,
  height = 5.5
)

#==============================================================================
# Supplemental Material 7. Increases in SBIM utilization
#==============================================================================

sbim_year_wide <- df %>%
  mutate(
    SBIM_category = case_when(
      sbim_count == 0 ~ "No SBIM",
      sbim_count == 1 ~ "1 SBIM",
      sbim_count == 2 ~ "2 SBIM",
      sbim_count == 3 ~ "3 SBIM",
      sbim_count >= 4 ~ "4+ SBIM"
    ),
    SBIM_category = factor(
      SBIM_category,
      levels = c("No SBIM", "1 SBIM", "2 SBIM", "3 SBIM", "4+ SBIM")
    )
  ) %>%
  count(year_of_birth, SBIM_category, name = "Count") %>%
  tidyr::pivot_wider(
    names_from = SBIM_category,
    values_from = Count,
    values_fill = 0
  )

supplemental_material_07_table <- sbim_year_wide %>%
  mutate(
    Total = `No SBIM` + `1 SBIM` + `2 SBIM` + `3 SBIM` + `4+ SBIM`,
    `1+ SBIM` = `1 SBIM` + `2 SBIM` + `3 SBIM` + `4+ SBIM`,
    `2+ SBIM` = `2 SBIM` + `3 SBIM` + `4+ SBIM`,
    `3+ SBIM` = `3 SBIM` + `4+ SBIM`,
    `4+ SBIM` = `4+ SBIM`
  ) %>%
  select(year_of_birth, Total, `1+ SBIM`, `2+ SBIM`, `3+ SBIM`, `4+ SBIM`) %>%
  pivot_longer(
    cols = c(`1+ SBIM`, `2+ SBIM`, `3+ SBIM`, `4+ SBIM`),
    names_to = "SBIM category",
    values_to = "Exposed births"
  ) %>%
  mutate(
    `Percent of population` = 100 * `Exposed births` / Total,
    `SBIM category` = factor(
      `SBIM category`,
      levels = c("1+ SBIM", "2+ SBIM", "3+ SBIM", "4+ SBIM")
    )
  ) %>%
  rename(`Year of birth` = year_of_birth, `Year births` = Total) %>%
  arrange(`SBIM category`, `Year of birth`)

write_csv_safely(
  supplemental_material_07_table,
  file.path(table_dir, "Supplemental_Material_07_increases_in_sbim_utilization.csv")
)

supplemental_figure_07 <- supplemental_material_07_table %>%
  ggplot(aes(x = `Year of birth`, y = `Percent of population`, color = `SBIM category`)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3, shape = 21, fill = "white", stroke = 1.2) +
  scale_color_manual(values = supplemental_material_palette$sbim_categories, name = "Exposure threshold") +
  scale_x_continuous(breaks = sort(unique(supplemental_material_07_table$`Year of birth`))) +
  scale_y_continuous(labels = scales::label_percent(scale = 1), limits = c(0, NA)) +
  theme_minimal(base_size = 15) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(face = "plain"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    x = "Year",
    y = "Percent of population",
    color = "Exposure threshold"
  )

save_plot(
  supplemental_figure_07,
  file.path(figure_dir, "Supplemental_Material_07_increases_in_sbim_utilization"),
  width = 7,
  height = 5
)

#==============================================================================
# Supplemental Material 8. Polypharmacy data
#==============================================================================

supplemental_material_08 <- bind_rows(
  make_publication_model_table(
    df,
    "Sterol_1plus",
    "1+ SBIM",
    base_covars,
    "A. At least one SBIM during pregnancy",
    "1+ SBIM"
  ),
  make_publication_model_table(
    df,
    "Sterol_2plus",
    "2+ SBIMs",
    base_covars,
    "B. At least two SBIMs during pregnancy",
    "2+ SBIMs",
    "Sterol_2plus != '1 SBIM'"
  ),
  make_publication_model_table(
    df,
    "Sterol_3plus",
    "3+ SBIMs",
    base_covars,
    "C. At least three SBIMs during pregnancy",
    "3+ SBIMs",
    "Sterol_3plus != '1-2 SBIMs'"
  ),
  make_publication_model_table(
    df,
    "Sterol_4plus",
    "4+ SBIMs",
    base_covars,
    "D. At least four SBIMs during pregnancy",
    "4+ SBIMs",
    "Sterol_4plus != '1-3 SBIMs'"
  )
)

write_publication_model_table(
  supplemental_material_08,
  file.path(table_dir, "Supplemental_Material_08_polypharmacy_data.csv")
)

#==============================================================================
# Supplemental Material 9. BMI data
#==============================================================================

df_bmi <- df %>%
  filter(!is.na(PreConception_BMI), bmi_category != "Missing/Unknown") %>%
  mutate(bmi_category = droplevels(bmi_category))

supplemental_material_09 <- make_publication_model_table(
  df_bmi,
  "Sterol_1plus",
  "1+ SBIM",
  bmi_covars,
  "Supplemental Material 9. At least one SBIM during pregnancy, including pre-pregnancy BMI",
  "1+ SBIM"
)

write_publication_model_table(
  supplemental_material_09,
  file.path(table_dir, "Supplemental_Material_09_bmi_data.csv")
)

#==============================================================================
# Supplemental Material 10. Psychiatric diagnoses covariates
#==============================================================================

mh_model_covars <- c(base_covars, mh_covars)

supplemental_material_10_individual <- map2_dfr(
  paste0(names(sbim_map), "_sterol"),
  unname(sbim_map),
  ~ make_publication_model_table(
    df,
    .x,
    .y,
    mh_model_covars,
    paste0("Individual SBIM. ", .y, " during pregnancy with psychiatric diagnoses"),
    .y,
    paste0(.x, " != 'Other SBIM'"),
    interactions = mh_covars
  )
)

supplemental_material_10_poly <- bind_rows(
  make_publication_model_table(df, "Sterol_1plus", "1+ SBIM", mh_model_covars, "Polypharmacy. At least one SBIM during pregnancy with psychiatric diagnoses", "1+ SBIM", interactions = mh_covars),
  make_publication_model_table(df, "Sterol_2plus", "2+ SBIMs", mh_model_covars, "Polypharmacy. At least two SBIMs during pregnancy with psychiatric diagnoses", "2+ SBIMs", "Sterol_2plus != '1 SBIM'", interactions = mh_covars),
  make_publication_model_table(df, "Sterol_3plus", "3+ SBIMs", mh_model_covars, "Polypharmacy. At least three SBIMs during pregnancy with psychiatric diagnoses", "3+ SBIMs", "Sterol_3plus != '1-2 SBIMs'", interactions = mh_covars),
  make_publication_model_table(df, "Sterol_4plus", "4+ SBIMs", mh_model_covars, "Polypharmacy. At least four SBIMs during pregnancy with psychiatric diagnoses", "4+ SBIMs", "Sterol_4plus != '1-3 SBIMs'", interactions = mh_covars)
)

supplemental_material_10_combinations <- map2_dfr(
  combo_map$exposure,
  combo_map$label,
  ~ make_publication_model_table(
    df,
    .x,
    .y,
    mh_model_covars,
    paste0("Combination. ", .y, " during pregnancy with psychiatric diagnoses"),
    .y,
    paste0(.x, " != 'Other SBIM'"),
    interactions = mh_covars
  )
)

write_publication_model_table(
  bind_rows(
    supplemental_material_10_individual,
    supplemental_material_10_poly,
    supplemental_material_10_combinations
  ),
  file.path(table_dir, "Supplemental_Material_10_psychiatric_diagnoses_covariates.csv")
)

#==============================================================================
# Supplemental Material 11. Psych diagnoses aHR
#==============================================================================

supplemental_material_11 <- map2_dfr(
  paste0(names(sbim_map), "_sterol"),
  unname(sbim_map),
  ~ make_compact_model(
    df,
    .x,
    .y,
    mh_model_covars,
    .y,
    paste0(.x, " != 'Other SBIM'")
  )
)

write_model_table(
  supplemental_material_11,
  file.path(table_dir, "Supplemental_Material_11_psych_diagnoses_adjusted_hazard_ratios.csv")
)

plot_forest(
  supplemental_material_11,
  file.path(figure_dir, "Supplemental_Material_11_psych_diagnoses_adjusted_hazard_ratios"),
  "Hazard Ratio for ASD",
  width = 8,
  height = 6,
  x_limits = c(0.95, 5),
  x_breaks = c(1, 1.5, 2, 3, 5),
  covariate_header = "SBIM"
)

#==============================================================================
# Supplemental Material 12. HR figure for control meds
# Supplemental Material 13. Table HR for control meds
#==============================================================================

df_no_sbim <- df %>%
  filter(any_sterol == "No SBIM")

supplemental_material_13 <- map2_dfr(
  names(comparator_map),
  unname(comparator_map),
  ~ make_publication_exposure_only_table(
    df_no_sbim,
    .x,
    .y,
    base_covars,
    .y,
    .y
  )
)

write_publication_model_table(
  supplemental_material_13,
  file.path(table_dir, "Supplemental_Material_13_table_hr_for_control_meds.csv")
)

supplemental_figure_12_model_data <- map2_dfr(
  names(comparator_map),
  unname(comparator_map),
  ~ make_compact_model(df_no_sbim, .x, .y, base_covars, .y)
) %>%
  filter(!is.na(Adjusted_HR), !is.na(Unadjusted_HR))

supplemental_figure_12_data <- supplemental_figure_12_model_data %>%
  select(
    Exposure,
    Unadjusted_HR,
    Unadjusted_LCL,
    Unadjusted_UCL,
    Adjusted_HR,
    Adjusted_LCL,
    Adjusted_UCL
  ) %>%
  pivot_longer(
    cols = -Exposure,
    names_to = c("Model", ".value"),
    names_pattern = "(Unadjusted|Adjusted)_(HR|LCL|UCL)"
  ) %>%
  mutate(
    Model = factor(Model, levels = c("Unadjusted", "Adjusted"))
  )

plot_forest(
  supplemental_figure_12_model_data,
  file.path(figure_dir, "Supplemental_Material_12_hr_figure_for_control_meds"),
  "Hazard Ratio for ASD",
  width = 8,
  height = 4.8,
  x_limits = c(0.95, 3),
  x_breaks = c(1, 1.5, 2, 3),
  covariate_header = "Comparator Medications"
)

write_csv_safely(
  supplemental_figure_12_data,
  file.path(table_dir, "Supplemental_Material_12_hr_figure_for_control_meds_plot_data.csv")
)

#==============================================================================
# Supplemental Material 14. Control medications and psychiatric diagnoses
#==============================================================================

format_compact_supplemental_14 <- function(data, exposure, exposure_label, covars, interactions) {
  model_row <- make_compact_model(
    data = data,
    exposure = exposure,
    target_level = exposure_label,
    covars = covars,
    output_label = exposure_label,
    interactions = interactions
  )

  bind_rows(
    tibble(
      `Comparator Medications` = exposure_label,
      `Adjusted Hazard Ratio (95% CI)` = "",
      `p value` = ""
    ),
    tibble(
      `Comparator Medications` = paste0("No ", exposure_label),
      `Adjusted Hazard Ratio (95% CI)` = "Reference",
      `p value` = ""
    ),
    tibble(
      `Comparator Medications` = exposure_label,
      `Adjusted Hazard Ratio (95% CI)` = model_row$Adjusted_HR_CI[1],
      `p value` = model_row$Adjusted_P[1]
    )
  )
}

supplemental_material_14 <- map2_dfr(
  names(comparator_map),
  unname(comparator_map),
  ~ format_compact_supplemental_14(
    data = df_no_sbim,
    exposure = .x,
    exposure_label = .y,
    covars = mh_model_covars,
    interactions = mh_covars
  )
)

write_csv_safely(
  supplemental_material_14,
  file.path(table_dir, "Supplemental_Material_14_control_medications_and_psychiatric_diagnoses.csv")
)
write_static_supplemental_metadata()

message("Completed Supplemental Materials 6 through 14.")
