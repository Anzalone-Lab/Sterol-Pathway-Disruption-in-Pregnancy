###############################################################################
# 03_main_tables_and_figures.R
###############################################################################

source("code/02_analysis_helpers.R")

df <- load_synthetic_df() %>%
  prepare_asd_sterol_dataset() %>%
  ensure_maternal_state()

table1 <- bind_rows(
  cont_row(df, "GestationalAgeDays", "Gestational age, days"),
  cat_rows(df, "Preterm", "Preterm birth"),
  cat_rows(df, "b_sex", "Child sex"),
  cont_row(df, "MaternalAgeYears", "Maternal age, years"),
  cat_rows(df, "race_clean", "Race"),
  cat_rows(df, "ethnicity_clean", "Ethnicity"),
  cat_rows(df, "SVI_Quartile", "Social Vulnerability Index quartile"),
  cat_rows(df, "RUCA_Category", "Rurality"),
  cat_rows(df, "MultipleBirthFlag", "Multiple birth"),
  cat_rows(df, "year_of_birth", "Year of birth"),
  cont_row(df, "PreConception_BMI", "Pre-pregnancy BMI"),
  cat_rows(df, "bmi_category", "BMI category"),
  cat_rows(df, "diabetes_combined", "Diabetes mellitus"),
  cat_rows(df, "pre_eclampsia_eclampsia_during_pregnancy", "Pre-eclampsia/eclampsia"),
  cat_rows(df, "smoked_during_pregnancy", "Tobacco use during pregnancy"),
  cat_rows(df, "alcohol_use_during_pregnancy", "Alcohol use during pregnancy"),
  cat_rows(df, "bipolar_combined", "Bipolar disorder"),
  cat_rows(df, "schizophrenia_combined", "Schizophrenia"),
  cat_rows(df, "schizoaffective_combined", "Schizoaffective disorder"),
  cat_rows(df, "anxiety_combined", "Anxiety"),
  cat_rows(df, "depression_combined", "Depression"),
  cat_rows(df, "ASD_Grouper_diagnosed", "Autism spectrum disorder")
)
write_csv_safely(table1, file.path(table_dir, "Table_1_descriptive_statistics.csv"))

plot_figure1_cumulative_incidence(df)
plot_figure2_cumulative_incidence(df)

individual_results <- map2_dfr(
  paste0(names(sbim_map), "_sterol"), unname(sbim_map),
  ~ make_compact_model(df, .x, .y, base_covars, .y, paste0(.x, " != 'Other SBIM'"))
)
write_csv_safely(individual_results, file.path(table_dir, "Figure_3_individual_sbim_plot_data.csv"))
plot_forest(
  individual_results,
  file.path(figure_dir, "Figure_3_individual_sbim_hazard_ratios"),
  "Hazard Ratio for ASD",
  width = 8,
  height = 6,
  x_limits = c(0.95, 5),
  x_breaks = c(1, 1.5, 2, 3, 5),
  covariate_header = "SBIM"
)

plot_figure4_hr_7dhc_correlation(individual_results)

poly_results <- bind_rows(
  make_compact_model(df, "Sterol_1plus", "1+ SBIM", base_covars, "At least 1 SBIM"),
  make_compact_model(df, "Sterol_2plus", "2+ SBIMs", base_covars, "At least 2 SBIMs", "Sterol_2plus != '1 SBIM'"),
  make_compact_model(df, "Sterol_3plus", "3+ SBIMs", base_covars, "At least 3 SBIMs", "Sterol_3plus != '1-2 SBIMs'"),
  make_compact_model(df, "Sterol_4plus", "4+ SBIMs", base_covars, "At least 4 SBIMs", "Sterol_4plus != '1-3 SBIMs'")
)

combo_results <- map2_dfr(
  combo_map$exposure, combo_map$label,
  ~ make_compact_model(df, .x, .y, base_covars, .y, paste0(.x, " != 'Other SBIM'"))
)

figure5_results <- bind_rows(poly_results, combo_results)
write_csv_safely(figure5_results, file.path(table_dir, "Figure_5_polypharmacy_combination_plot_data.csv"))
plot_forest(
  figure5_results,
  file.path(figure_dir, "Figure_5_polypharmacy_combination_hazard_ratios"),
  "Hazard Ratio for ASD",
  width = 8,
  height = 6,
  x_limits = c(0.95, 5),
  x_breaks = c(1, 1.5, 2, 3, 5),
  covariate_header = "SBIM Polypharmacy"
)

message("Completed main table and figures.")
