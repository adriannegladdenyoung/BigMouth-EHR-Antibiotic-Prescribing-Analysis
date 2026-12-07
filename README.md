
# Racial and Ethnic Differences in Exposure to Antibiotics Associated with *Clostridioides difficile* Infection in US Academic Dental Care

## Overview

This repository contains computational analysis and figure-generation scripts developed for a large-scale electronic health record (EHR) study investigating racial and ethnic differences in antibiotic prescribing and cumulative antibiotic exposure across five US academic dental institutions.

The study integrates clinical data processing, statistical modeling, socioeconomic data linkage, and sensitivity analyses to investigate inequities in exposure to antibiotics associated with *Clostridioides difficile* infection (CDI).

## Associated Manuscript

**Racial and Ethnic Differences in Exposure to Antibiotics Associated with *Clostridioides difficile* Infection in US Academic Dental Care**

Adrianne D. Gladden, Leo K. Westgard, Rachel A. Tam, Martin C. Ugbala, Kap Sum Foong, and Alysse G. Wurcel

- DOI: [10.64898/2026.06.25.26356622](https://doi.org/10.64898/2026.06.25.26356622)
- Publication status: medRxiv preprint; not yet peer-reviewed

## Data Overview

- BigMouth Dental Data Repository
- Five US academic dental institutions
- Clinical study period: 2021–2023
- 552,428 encounters among 132,770 patients with documented race/ethnicity
- Patient-level, prescription-level, and encounter-level clinical data
- US Census American Community Survey socioeconomic data

## Computational Analyses

- Large-scale electronic health record preprocessing and quality control
- Clinical data harmonization and integration
- Race and ethnicity data harmonization
- Patient-level and patient-month cohort construction
- Antibiotic prescription classification
- Cumulative antibiotic dose calculations
- Multivariable logistic regression
- Adjusted odds ratio and confidence interval estimation
- Institution-stratified analyses
- Interaction testing
- Multiple imputation
- Missing-data sensitivity analyses
- Geospatial analysis and socioeconomic data linkage
- Data visualization and manuscript figure and table generation

## Computational Tools

- R
- tidyverse
- dplyr
- tidyr
- ggplot2
- broom
- mice
- tidycensus
- tigris
- sf
- gt
- patchwork
- High-performance computing (HPC)

## Key Findings

- Racial and ethnic differences in antibiotic exposure extended beyond antibiotic receipt to cumulative antibiotic dose.
- Black, Hispanic, and Other patient encounters had slightly lower adjusted odds of receiving an oral antibiotic compared with White patient encounters.
- Among encounters in which clindamycin was prescribed, Black patient encounters had greater adjusted odds of receiving a higher-than-standard cumulative clindamycin dose compared with White patient encounters (adjusted OR: 2.19; 95% CI: 1.25–3.82).

These findings highlight inequities in cumulative antibiotic exposure that may contribute to disparities in CDI-associated harm. CDI outcomes were not directly measured in this study.

## Repository Contents

R scripts supporting clinical data preprocessing, cohort construction, antibiotic exposure characterization, statistical modeling, socioeconomic data integration, sensitivity analyses, and generation of manuscript figures and tables.

## Data Availability and Confidentiality

This repository contains analytical code only. Patient-level electronic health records, derived clinical datasets, confidential institutional identifiers, and restricted geographic mappings are not included.

Access to the underlying clinical data is subject to applicable institutional approvals and data-use agreements.

Institutional file paths have been replaced with configurable project paths. Analyses requiring confidential geographic mappings require a separate authorized configuration file.

See `PATH_CONFIGURATION.md` for configuration instructions.

## Author

**Adrianne D. Gladden-Young, PhD**

