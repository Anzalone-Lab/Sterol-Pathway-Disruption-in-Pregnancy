# Sterol Pathway Disruption in Pregnancy: A Link to Autism

## Authors

[Eric S. Peeples](https://orcid.org/0000-0002-2892-2678), [A. Jerrod Anzalone](https://orcid.org/0000-0002-3212-7845), Ran Dai, Elizabeth Reisher, [Zeljka Korade](https://orcid.org/0000-0002-8690-4507), [Karoly Mirnics](https://orcid.org/0000-0002-5521-0254)

## Abstract

Cholesterol is essential during embryonic development, and disruption of the cholesterol biosynthetic pathway can occur through pathogenic genetic variation or exposure to prescription medications. This study examined the association between maternal prescription of fifteen sterol biosynthesis-inhibiting medications (SBIMs) during pregnancy and autism spectrum disorder (ASD) diagnoses in offspring. Using linked maternal and child records from the Epic Cosmos database, the study included 6,135,213 children born between 2014 and 2023 with follow-up through December 2025. Cox proportional hazards models were used to evaluate ASD incidence associated with maternal prescription of aripiprazole, atorvastatin, bupropion, buspirone, fluoxetine, haloperidol, metoprolol, nebivolol, pravastatin, propranolol, rosuvastatin, sertraline, simvastatin, and/or trazodone during pregnancy. Exposure to at least one SBIM during pregnancy was associated with a 1.47-fold increased risk of ASD after adjustment for potential confounders. Each additional co-prescribed SBIM was associated with a 1.33-fold increased risk of ASD, reaching a 2.33-fold risk when four or more SBIMs were prescribed simultaneously. SBIM utilization during pregnancy increased from 4.6% in 2014 to 16.8% in 2023.

## Repository Usage

This repository is broken down into two sections:

[Concept Sets](concept-sets)

[Code](code)

The repository also includes a synthetic data generation workflow to support public code review and reproducibility testing. No patient-level Epic Cosmos data are included.

## Epic Cosmos

The original study used Epic Cosmos, a de-identified and de-duplicated electronic health record dataset. Patient-level Cosmos data cannot be shared publicly. This repository therefore uses a fully synthetic dataset that mirrors the analytic structure needed to generate manuscript-style tables, figures, and supplemental materials. The synthetic data are intended for code demonstration and should not be interpreted as reproducing the original study estimates.

SQL query code for the Cosmos data model is available upon request to individuals associated with an Epic Cosmos-participating organization. Code will be shared securely within the Cosmos GitLab instance with qualified investigators.

## License

[MIT](https://choosealicense.com/licenses/mit/)
