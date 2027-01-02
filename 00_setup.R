#=======================================================================================
# 00 - SETUP
#=======================================================================================
# Purpose : Folder paths, packages and settings used by all scripts.
# Use     : Keep all scripts in one folder, make it the working directory, and change only
#           the paths in Section 1. Each script starts with source("00_setup.R").
#
# Order   : 01_import.R               read the raw data
#           02_cohort.R               study population, comorbidities, initial regimen
#           03_durations.R            duration of supply
#           04_treatment_episodes.R   follow-up and treatment episodes
#           05_representativeness.R   insured population compared with the Swiss population
#           06_main_analysis.R        treatment changes, persistence, prescribing quality
#           07_manual_review.R        validation of the algorithm
#           run_all.R runs the scripts in this order.


#=======================================================================================
# 1. FOLDERS (change these lines only)
#=======================================================================================

raw_dir     <- "raw_data"          # Yearly dispensing files and insurance file (.txt)
data_dir    <- "output/data"       # Datasets made by these scripts (individual-level, never share)
results_dir <- "output/results"    # Tables and figures
check_dir   <- "output/checks"     # Internal checks (may contain small counts, never share)
main_dir    <- "output/main"       # Results of the main analysis (subfolder PRIVATE: never share)

# Optional: folder with the datasets of an earlier version. Scripts 02 and 03 then compare
# the new datasets with the old ones. The old files are only read. NULL = no comparison.
old_dir     <- NULL

for (d in c(data_dir, results_dir, check_dir, main_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!is.null(old_dir) && normalizePath(old_dir, mustWork = TRUE) == normalizePath(data_dir)) {
  stop("old_dir and data_dir are the same folder: the old datasets would be overwritten.")
}


#=======================================================================================
# 2. PACKAGES
#=======================================================================================

packages <- c(
  "readr",        # Read the text files
  "readxl",       # Read the Excel file of the Federal Statistical Office
  "dplyr",        # Data management
  "tidyr",        # Reshape data
  "purrr",        # Apply functions to lists
  "stringr",      # Text functions
  "lubridate",    # Dates
  "ggplot2",      # Figures
  "scales",       # Axis labels and colours
  "patchwork",    # Combine figures
  "factoextra",   # Silhouette analysis
  "AdhereR",      # Treatment episodes
  "flextable",    # Word tables
  "openxlsx",     # Excel tables and review forms
  "survival"      # Cumulative incidence
)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Install first: install.packages(c(", paste0('"', missing, '"', collapse = ", "), "))")
}
for (p in packages) suppressPackageStartupMessages(library(p, character.only = TRUE))


#=======================================================================================
# 3. STUDY SETTINGS
#=======================================================================================

data_years      <- 2018:2024                  # Years with dispensing data
enrolment_years <- 2019:2021                  # Years in which treatment could be initiated
study_end       <- as.Date("2024-12-31")
followup_years  <- 3
min_cell        <- 5                          # Smaller counts are not shown
expected_n      <- 57267                      # Expected size of the study population (NULL = no check)
expected_changes <- NULL                      # Expected number of first switches and add-ons (NULL = no check)


#=======================================================================================
# 4. HELPER FUNCTION
#=======================================================================================

# Read one dataset from an .Rdata file without using anything left in the workspace
read_rdata <- function(name, dir = data_dir) {
  file <- file.path(dir, paste0(name, ".Rdata"))
  if (!file.exists(file)) stop("File not found: ", file)
  e <- new.env()
  load(file, envir = e)
  if (!exists(name, envir = e, inherits = FALSE)) stop(name, " not found in ", file)
  as_tibble(as.data.frame(get(name, envir = e)))
}
