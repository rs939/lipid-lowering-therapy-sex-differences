[README (1).md](https://github.com/user-attachments/files/37068686/README.1.md)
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

## Requirements

R (developed with version 4.5.3) and the packages listed in `00_setup.R`.

## Disclosure control

Counts of 1-4 are suppressed in the exported tables. All output must still be checked before it is shared. The folders `output/data`, `output/checks`, `output/logs` and `output/main/PRIVATE` must never be shared.
