#=======================================================================================
# RUN ALL SCRIPTS
#=======================================================================================
# Runs the scripts in order. Each script runs in a new R session, so nothing is carried over
# from one script, or from an earlier run, to the next. If a script fails, the run stops.
# What each script printed is saved in output/logs.
#
# First set the folders in 00_setup.R. 07_manual_review.R is not included, because the
# review forms are filled in by hand; run it separately.

scripts <- c(
  "01_import.R",
  "02_cohort.R",
  "03_durations.R",
  "04_treatment_episodes.R",
  "05_representativeness.R",
  "06_main_analysis.R"
)

log_dir <- "output/logs"
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
missing_files <- setdiff(c("00_setup.R", scripts), list.files())
if (length(missing_files) > 0) {
  stop("Not found in the working directory: ", paste(missing_files, collapse = ", "))
}

for (script in scripts) {
  log_file <- file.path(log_dir, sub("\\.R$", ".txt", script))
  message(format(Sys.time(), "%H:%M"), "  ", script)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--no-save", "--no-restore", shQuote(script)),
                    stdout = log_file, stderr = log_file)
  if (status != 0) {
    writeLines(tail(readLines(log_file, warn = FALSE), 15))
    stop(script, " stopped. The full log is in ", log_file, call. = FALSE)
  }
}
message(format(Sys.time(), "%H:%M"), "  All scripts finished")
