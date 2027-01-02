# Sex differences in the first change of lipid-lowering therapy

R code for a new-user cohort study of lipid-lowering therapy (LLT) in Swiss health insurance claims data (initiation 2019-2021, follow-up of up to three years). Women and men are compared with regard to treatment changes, persistence and prescribing quality (13 prescribing quality indicators).

## Scripts

| Script | Purpose |
|---|---|
| `00_setup.R` | Folder paths, packages and study settings, used by all scripts |
| `01_import.R` | Reads the yearly dispensing files and the insurance file |
| `02_cohort.R` | Study population, insurance enrolment, comorbidities, initial LLT regimen |
| `03_durations.R` | Duration of supply (Sessa Empirical Estimator) |
| `04_treatment_episodes.R` | Product strength, end of follow-up, treatment episodes (AdhereR), co-exposure |
| `05_representativeness.R` | Insured population compared with the Swiss population, coverage by canton |
| `06_main_analysis.R` | Loads the datasets and runs the main script |
| `first_treatment_change_sex_quality_final.R` | Main script: classification of the first treatment change, analyses, tables and figures |
| `07_manual_review.R` | Validation of the classification by manual review of a stratified random sample |
| `run_all.R` | Runs scripts 01 to 06 in order, each in a new R session |

## How to run

1. Put all scripts in one folder and make it the working directory.
2. Set the folders in `00_setup.R`.
3. Run `source("run_all.R")`, or run the scripts one by one.
4. Run `07_manual_review.R` separately, because the review forms are filled in by hand.

`expected_n` in `00_setup.R` checks the size of the original study population. Set it to `NULL` for other data.

## Data

The individual-level claims data are not included and cannot be shared. Population statistics come from the Swiss Federal Statistical Office (STAT-TAB, px-x-0102010000_102).

## Data preparation

- Dispensing and insurance data are linked with a pseudonymised individual identifier.
- Duplicate insurance records are removed. Consecutive records are combined into one continuous coverage period, and gaps of up to 31 days are bridged.
- Individuals without insurance coverage on the index date are excluded.
- Product strength is extracted from the product name, standardised and combined with the ATC code.
- Before the main analysis, the script checks that the initial LLT is the same in the dispensing data and the cohort dataset, that strength and intensity are available for all statins, and that every individual has a valid reason for the end of insurance coverage.

## Datasets created by the scripts

| Dataset | One record per | Used for |
|---|---|---|
| `final_analysis_cohort` | Individual | Baseline characteristics and prescribing quality indicators |
| `cleaned_final_c10_drugs_see` | LLT dispensing | Construction of treatment episodes |
| `TEs3_episodes` | Treatment episode | Treatment changes, discontinuation and persistence (permissible gap of 60 days) |
| `TEs3_episodes_90` | Treatment episode | Sensitivity analysis (permissible gap of 90 days) |

## Requirements

R (developed with version 4.5.3) and the packages listed in `00_setup.R`.

| Package | Version | Used for |
|---|---|---|
| dplyr, tidyr | 1.2.1, 1.3.2 | Linking and restructuring the data |
| lubridate | 1.9.5 | Dates and insurance coverage periods |
| stringr | 1.6.0 | Product names and strengths |
| purrr | 1.2.2 | Repeated operations |
| AdhereR | 0.8.3 | Treatment episodes |
| survival | 3.8.6 | Cumulative incidence |

## Disclosure control

Counts of 1-4 are suppressed in the exported tables. All output must still be checked before it is shared. The folders `output/data`, `output/checks`, `output/logs` and `output/main/PRIVATE` must never be shared.
