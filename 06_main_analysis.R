#=======================================================================================
# 06 - MAIN ANALYSIS
#=======================================================================================
# Purpose : Load the datasets, choose the settings and run
#           first_treatment_change_sex_quality_final.R, which contains the classification of
#           the first treatment change, the analyses, the tables and the figures.
# Input   : final_analysis_cohort, cleaned_final_c10_drugs_see, TEs3_episodes and
#           TEs3_episodes_90 (.Rdata)
# Output  : tables, figures and an Excel file in main_dir; individual-level files in
#           main_dir/PRIVATE (never share)

source("00_setup.R")

# TRUE: new study population with the dispensings and episodes of the earlier version
# (old_dir). Shows the effect of the corrected comorbidities alone. The results go to a
# separate folder.
use_old_episodes <- FALSE

episode_dir <- if (use_old_episodes) old_dir else data_dir
out         <- if (use_old_episodes) paste0(main_dir, "_old_episodes") else main_dir
if (is.null(episode_dir)) stop("use_old_episodes needs old_dir in 00_setup.R")

final_analysis_cohort       <- read_rdata("final_analysis_cohort")
cleaned_final_c10_drugs_see <- read_rdata("cleaned_final_c10_drugs_see", episode_dir)
TEs3_episodes               <- read_rdata("TEs3_episodes", episode_dir)
TEs3_episodes_90            <- read_rdata("TEs3_episodes_90", episode_dir)

params_override <- list(
  output_dir                     = out,
  save_outputs                   = TRUE,
  allow_unvalidated_draft_export = TRUE      # Check all tables and figures before sharing them
)
# Assigned with [ ], because NULL must be kept as "no check"
params_override["expected_n_persons"] <- list(expected_n)
params_override["expected_n_changes"] <- list(expected_changes)

main_script <- "first_treatment_change_sex_quality_final.R"
message("Main script: ", main_script, " (MD5 ", tools::md5sum(main_script), ")")
source(main_script, encoding = "UTF-8")

# Individual-level results, needed for the manual review (07)
private_dir <- file.path(out, "PRIVATE")
dir.create(private_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(patients = patients, prep = prep, changes = changes, review_cases = review_cases,
             column_map = column_map, params = params),
        file.path(private_dir, "first_change_results_PRIVATE.rds"))

print(prep$flow)
message("Finished: results in ", out)
