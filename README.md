# Sex differences in the first change of lipid-lowering therapy

R code for a new-user cohort study of lipid-lowering therapy (LLT) in Swiss health insurance claims data (initiation 2019-2021, follow-up of up to three years).

The script classifies the first treatment outcome after LLT initiation (switch, add-on, unknown change, discontinuation or no treatment change) and compares women and men with regard to treatment changes, persistence and prescribing quality (13 prescribing quality indicators).

## Data

The individual-level claims data are not included and cannot be shared. The script needs four objects in the R session:

| Object | Content |
|---|---|
| `final_analysis_cohort` | One row per person: sex, age, index date, insurance variables, statin intensity, comorbidities |
| `cleaned_final_c10_drugs_see` | One row per LLT dispensing, with the estimated duration of supply |
| `TEs3_episodes` | Treatment episodes (AdhereR), permissible gap of 60 days |
| `TEs3_episodes_90` | Treatment episodes, permissible gap of 90 days (sensitivity analysis) |

The expected variables are described at the top of the script. Other column names can be set with `params$cols`.

## Requirements

R with the packages `dplyr`, `tidyr`, `lubridate`, `stringr`, `tibble`, `ggplot2`, `survival` and `patchwork`. `openxlsx` is optional and writes all tables to one Excel file.

## How to run

```r
# 1. Load the four datasets
# 2. Choose the settings
params_override <- list(
  save_outputs = TRUE,
  allow_unvalidated_draft_export = TRUE,   # check all output before sharing it
  output_dir = "output",
  expected_n_persons = NULL,               # checks for the original dataset only
  expected_n_changes = NULL
)
# 3. Run the whole script
source("first_treatment_change_sex_quality_final.R", encoding = "UTF-8")
```

Unit tests on simulated dispensing histories run first. The script stops if a test fails.

The figure of the manual validation needs the tables from the separate manual review and is skipped if they are not available.

## Disclosure control

Counts of 1-4 are suppressed in the exported tables. Check all output before sharing it. Files in `PRIVATE/` and the objects `patients`, `changes` and `review_cases` must never be shared.
