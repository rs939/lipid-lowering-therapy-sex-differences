#=======================================================================================
# 01 - IMPORT THE RAW DATA
#=======================================================================================
# Purpose : Read the yearly dispensing files and the insurance file, and keep the
#           individuals with at least one lipid-lowering (C10) dispensing in the enrolment
#           years.
# Input   : AMR25_pos18.txt to AMR25_pos24.txt, AMR25_best.txt (in raw_dir)
# Output  : all_rx_2018_2024.Rdata    all dispensings 2018-2024 of these individuals
#           c10_2018_2021.Rdata       their C10 dispensings 2018-2021, with all variables
#           AMR25_best.Rdata          insurance periods of all insured individuals

source("00_setup.R")

read_raw <- function(file, ...) {
  d <- read_delim(file.path(raw_dir, file), delim = "|", escape_double = FALSE, trim_ws = TRUE,
                  show_col_types = FALSE, ...)
  n_bad <- nrow(problems(d))
  if (n_bad > 0) warning(file, ": ", n_bad, " values could not be read and were set to missing", call. = FALSE)
  d
}
dispensing_file <- function(year) paste0("AMR25_pos", year %% 100, ".txt")


#=======================================================================================
# 1. INDIVIDUALS WITH A C10 DISPENSING IN THE ENROLMENT YEARS
#=======================================================================================

ids <- character()
for (year in enrolment_years) {
  d   <- read_raw(dispensing_file(year), col_select = c("E_VP_ID", "ATC_X"))
  ids <- union(ids, as.character(d$E_VP_ID[startsWith(coalesce(d$ATC_X, ""), "C10")]))
}
message(length(ids), " individuals with a C10 dispensing in ", min(enrolment_years), "-", max(enrolment_years))


#=======================================================================================
# 2. ALL DISPENSINGS OF THESE INDIVIDUALS
#=======================================================================================

# The individuals are selected across all years, not within each year. Otherwise the
# dispensings from the calendar year before the first C10 dispensing would be lost for new
# users, and comorbidities could not be identified in the full 12 months before the index date.
keep <- c(
  "E_VP_ID", "LEIST_VON_D", "ATC_X",
  "ARTIKEL_BEZ_X", "MARKE_ARTIKEL_BEZ_X",                     # Product and brand name
  "SINGLE_DOSE_FG", "AVG_TGL_DOSIS_N", "DOSIS_EINHEIT",       # Single-dose indicator, daily dose and unit
  "PACKAGE_ANZ_EINHEIT_N", "D_MENGEN_EINHEIT_BEZ",            # Package quantity and unit
  "PACKUNG_ANZ_EINHEIT_N", "ARTIKEL_DETAIL_FORM_X"            # Package size and pharmaceutical form
)
rx  <- list()
c10 <- list()
for (year in data_years) {
  message("Reading ", year)
  d <- filter(read_raw(dispensing_file(year)), as.character(E_VP_ID) %in% ids)
  rx[[as.character(year)]] <- select(d, all_of(keep))
  if (year <= max(enrolment_years)) {
    c10[[as.character(year)]] <- filter(d, startsWith(ATC_X, "C10"))
  }
  rm(d); gc()
}
all_rx_2018_2024 <- bind_rows(rx);  rm(rx)
c10_2018_2021    <- bind_rows(c10); rm(c10)
save(all_rx_2018_2024, file = file.path(data_dir, "all_rx_2018_2024.Rdata"))
save(c10_2018_2021,    file = file.path(data_dir, "c10_2018_2021.Rdata"))


#=======================================================================================
# 3. INSURANCE PERIODS
#=======================================================================================

AMR25_best <- read_raw("AMR25_best.txt")
save(AMR25_best, file = file.path(data_dir, "AMR25_best.Rdata"))

message("Import finished: ", nrow(all_rx_2018_2024), " dispensings, ", nrow(c10_2018_2021),
        " C10 dispensings until ", max(enrolment_years), ", ", n_distinct(AMR25_best$E_VP_ID), " insured individuals")
