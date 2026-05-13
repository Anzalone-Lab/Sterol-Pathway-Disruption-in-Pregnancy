# Code Availability

This code repository contains the public synthetic-data workflow used to generate the tables, figures, and supplemental materials for this study. To replicate the public synthetic analyses, please execute the code in the following order:

[Synthetic Dataset Generator](01_synthetic_data_generation.R)

[Analysis Helpers](02_analysis_helpers.R)

[Main Tables and Figures](03_main_tables_and_figures.R)

[Supplemental Analyses](04_supplemental_analyses.R)

[Run All Public Analyses](05_run_all_public_analyses.R)

The full workflow can be run from the repository root with:

```r
source("code/05_run_all_public_analyses.R")
```

The synthetic dataset generator creates a public, fully synthetic analytic dataset for code review and reproducibility testing. No patient-level Epic Cosmos data are included in this repository. 

The main analysis script generates Table 1 and Figures 1 through 5. The supplemental analysis script generates Supplemental Materials 6 through 14, excluding the inclusion and exclusion figure and other non-analytic supplemental materials.
