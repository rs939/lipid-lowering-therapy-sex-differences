#=======================================================================================
# 04 - FOLLOW-UP AND TREATMENT EPISODES
#=======================================================================================
# Purpose : Add the product strength and the end of follow-up to the dispensings, and
#           construct treatment episodes with a permissible gap of 60 days (main analysis)
#           and 90 days (sensitivity analysis SA1). Co-exposure is derived from the episodes.
# Input   : final_c10_drugs_see.Rdata, final_analysis_cohort.Rdata
# Output  : cleaned_final_c10_drugs_see.Rdata   dispensings with strength and follow-up
#           TEs3_episodes.Rdata                 episodes, 60-day gap
#           TEs3_episodes_90.Rdata              episodes, 90-day gap
#           co_exposure.Rdata                   periods with two or more active substances
#           table of follow-up, and check files

source("00_setup.R")

# Insurers can be changed on 31 December, and on 30 June only by individuals with the
# ordinary deductible and the standard insurance model
ordinary_deductible        <- 300
standard_model_codes       <- "STD"
june_needs_standard_model  <- TRUE     # FALSE = deductible only

cohort <- read_rdata("final_analysis_cohort")
rx     <- read_rdata("final_c10_drugs_see") %>%
  mutate(eksd = as.Date(eksd), end_of_supply = as.Date(end_of_supply), index_date = as.Date(index_date))
n_rx   <- nrow(rx)
stopifnot("Dispensings of individuals outside the study population" = all(rx$E_VP_ID %in% cohort$E_VP_ID))
if (june_needs_standard_model && !any(cohort$VMOD %in% standard_model_codes)) {
  stop("The code of the standard insurance model was not found. Codes in the data: ",
       paste(sort(unique(cohort$VMOD)), collapse = ", "))
}


#=======================================================================================
# 1. PRODUCT STRENGTH
#=======================================================================================

# All strengths in the product name, for example "10/20mg". The numbers are sorted in
# descending order, so that the same product always gets the same label.
strength_pattern <- paste0("(?i)(\\d+(?:[.,]\\d+)?(?:/\\d+(?:[.,]\\d+)?){0,2})\\s*",
                           "(mg/1\\.5ml|mg/1ml|mg/ml|mcg/ml|ug/ml|g/ml|mg|g|ml|mcg|ug|IE|UI|mmol)\\b")
get_strength <- function(name) {
  x <- str_extract_all(name, strength_pattern)[[1]] %>%
    tolower() %>%
    str_replace_all(",", ".") %>%
    str_replace_all(fixed("mg/1ml"), "mg/ml") %>%
    str_replace_all("\\s+(?=mg|mcg|ug|ml|g|ie|ui|mmol)", "") %>%
    paste(collapse = "/")
  numbers <- as.numeric(str_extract_all(x, "\\d+\\.?\\d*")[[1]])
  if (length(numbers) <= 1) return(x)
  paste0(paste(sort(numbers, decreasing = TRUE), collapse = "/"), str_extract(x, "[a-z/\\.]+$"))
}
product_names <- unique(rx$ARTIKEL_BEZ_X)
rx <- rx %>%
  mutate(
    strength_all = map_chr(product_names, get_strength)[match(ARTIKEL_BEZ_X, product_names)],
    # Ezetimibe 10 mg/rosuvastatin 5 mg: the descending order would be read as rosuvastatin 10 mg
    strength_all = if_else(ATC == "C10BA06" & strength_all == "10/5mg", "5/10mg", strength_all),
    ATC_strength = paste(ATC, strength_all, sep = "_")
  )
no_strength <- rx %>% filter(strength_all == "") %>% count(ATC, ARTIKEL_BEZ_X)
if (nrow(no_strength) > 0) {
  warning("Products without a strength in the name:", call. = FALSE, immediate. = TRUE)
  print(no_strength, n = Inf)
}


#=======================================================================================
# 2. END OF FOLLOW-UP
#=======================================================================================

# Follow-up ends after three years, or earlier when the insurance ends. The reason is not
# recorded in the data and is derived from the date on which the insurance ended.
followup <- cohort %>%
  transmute(
    E_VP_ID, SEX_C,
    index_date         = as.Date(index_date),
    insurance_end_date = as.Date(continuous_end),
    deductible         = FRANCH,
    insurance_model    = VMOD,
    study_cap_date     = index_date %m+% years(followup_years) - 1,
    last_day           = pmin(study_cap_date, study_end),
    early_end          = coalesce(insurance_end_date < last_day, FALSE),
    day                = format(insurance_end_date, "%m-%d"),
    june_allowed       = deductible %in% ordinary_deductible &
                         (!june_needs_standard_model | insurance_model %in% standard_model_codes),
    followup_end_reason = case_when(
      early_end & day == "12-31"                 ~ "Change of insurer (31 December)",
      early_end & day == "06-30" & june_allowed  ~ "Change of insurer (30 June)",
      early_end                                  ~ "Death or emigration",
      study_cap_date <= study_end                ~ "Completed 3-year follow-up",
      TRUE                                       ~ "End of study period"
    ),
    followup_end_date  = pmin(insurance_end_date, last_day, na.rm = TRUE),
    followup_days      = as.numeric(followup_end_date - index_date) + 1     # Both days included
  ) %>%
  select(-last_day, -day, -june_allowed)

# The estimated duration is rounded to whole days, because AdhereR compares the exact
# duration with the permissible gap. The unrounded value is kept in Median_raw.
cleaned_final_c10_drugs_see <- rx %>%
  select(-any_of(setdiff(names(followup), c("E_VP_ID", "index_date")))) %>%
  left_join(followup, by = c("E_VP_ID", "index_date"), relationship = "many-to-one") %>%
  mutate(Median_raw = Median, Median = round(Median))
stopifnot(
  "Number of dispensings changed"         = nrow(cleaned_final_c10_drugs_see) == n_rx,
  "Dispensings without end of follow-up"  = !anyNA(cleaned_final_c10_drugs_see$followup_end_date),
  "Dispensings with a duration of 0 days" = all(cleaned_final_c10_drugs_see$Median >= 1)
)
save(cleaned_final_c10_drugs_see, file = file.path(data_dir, "cleaned_final_c10_drugs_see.Rdata"))


#=======================================================================================
# 3. TREATMENT EPISODES
#=======================================================================================

# Episodes are constructed separately for each ATC code and strength. Unused supply is
# carried over to the next dispensing, and a new episode starts after a gap longer than
# the permissible gap. Follow-up starts on the index date for every drug; otherwise AdhereR
# would start it at the first dispensing of each drug and it would end too late.
# In the output, episode.end is the first day without supply.
make_episodes <- function(gap_days) {
  episodes <- lapply(split(cleaned_final_c10_drugs_see, cleaned_final_c10_drugs_see$ATC_strength), function(d) {
    d <- as.data.frame(select(d, pnr, eksd, Median, ATC_strength, index_date, followup_days))
    AdhereR::compute.treatment.episodes(
      d,
      ID.colname                                    = "pnr",
      event.date.colname                            = "eksd",
      event.duration.colname                        = "Median",
      medication.class.colname                      = "ATC_strength",
      carryover.within.obs.window                   = TRUE,
      carry.only.for.same.medication                = TRUE,
      medication.change.means.new.treatment.episode = TRUE,
      maximum.permissible.gap                       = gap_days,
      maximum.permissible.gap.unit                  = "days",
      followup.window.start                         = "index_date",
      followup.window.duration                      = "followup_days",
      followup.window.duration.unit                 = "days",
      date.format                                   = "%Y-%m-%d"
    )
  })
  nothing <- names(episodes)[vapply(episodes, function(e) is.null(e) || nrow(e) == 0, logical(1))]
  if (length(nothing) > 0) message("No episodes within follow-up for: ", paste(nothing, collapse = ", "))

  episodes <- bind_rows(lapply(episodes[setdiff(names(episodes), nothing)], as_tibble), .id = "ATC_strength") %>%
    mutate(ATC = sub("_.*", "", ATC_strength)) %>%
    left_join(distinct(cleaned_final_c10_drugs_see, pnr, SEX_C, followup_end_date), by = "pnr")
  restarted <- episodes %>% group_by(pnr, ATC_strength) %>% filter(episode.ID < max(episode.ID)) %>% ungroup()
  stopifnot(
    "An episode ends after the end of follow-up" = all(episodes$episode.end <= episodes$followup_end_date + 1),
    "A new episode starts within the permissible gap" = all(restarted$end.episode.gap.days > gap_days)
  )
  select(episodes, -followup_end_date)
}

TEs3_episodes    <- make_episodes(60)
TEs3_episodes_90 <- make_episodes(90)
save(TEs3_episodes,    file = file.path(data_dir, "TEs3_episodes.Rdata"))
save(TEs3_episodes_90, file = file.path(data_dir, "TEs3_episodes_90.Rdata"))


#=======================================================================================
# 4. CO-EXPOSURE
#=======================================================================================

# Co-exposure is the overlap of treatment episodes (60-day gap) with different ATC codes.
# Episodes of a fixed-dose combination are co-exposure by themselves. Not used in the main
# analysis.
ep <- TEs3_episodes %>%
  filter(episode.end > episode.start) %>%
  transmute(pnr, SEX_C, ATC, start = as.Date(episode.start), end = as.Date(episode.end) - 1)   # Last covered day

co_exposure <- bind_rows(
  `Overlapping episodes` = inner_join(ep, select(ep, -SEX_C),
                                      by = join_by(pnr, ATC < ATC, overlaps(start, end, start, end)), suffix = c("_1", "_2")) %>%
    transmute(pnr, SEX_C, products = paste(ATC_1, ATC_2, sep = " + "),
              start = pmax(start_1, start_2), end = pmin(end_1, end_2)),
  `Fixed-dose combination` = ep %>%
    filter(startsWith(ATC, "C10B")) %>%
    transmute(pnr, SEX_C, products = ATC, start, end),
  .id = "type"
) %>%
  mutate(days = as.numeric(end - start) + 1) %>%
  arrange(pnr, start)
save(co_exposure, file = file.path(data_dir, "co_exposure.Rdata"))


#=======================================================================================
# 5. TABLE: FOLLOW-UP BY SEX
#=======================================================================================

fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
followup_column <- function(d) {
  n_pct <- function(reason) {
    n <- sum(d$followup_end_reason == reason)
    if (n > 0 && n < min_cell) paste0("<", min_cell) else sprintf("%s (%.1f)", fmt_n(n), 100 * n / nrow(d))
  }
  q <- quantile(d$followup_days, c(0.5, 0.25, 0.75), names = FALSE)
  c(`N`                                      = fmt_n(nrow(d)),
    `Follow-up, median (IQR), days`          = sprintf("%s (%s–%s)", fmt_n(q[1]), fmt_n(q[2]), fmt_n(q[3])),
    `Completed 3-year follow-up, n (%)`      = n_pct("Completed 3-year follow-up"),
    `Change of insurer (31 December), n (%)` = n_pct("Change of insurer (31 December)"),
    `Change of insurer (30 June), n (%)`     = n_pct("Change of insurer (30 June)"),
    `Death or emigration, n (%)`             = n_pct("Death or emigration"))
}
columns <- lapply(list(All = followup, Women = filter(followup, SEX_C == "w"), Men = filter(followup, SEX_C == "m")),
                  followup_column)
table_followup <- bind_cols(Measure = names(columns$All), as_tibble(lapply(columns, unname)))
print(table_followup, width = Inf)

flextable(table_followup) %>%
  bold(part = "header") %>%
  align(j = 2:4, align = "right", part = "all") %>%
  set_table_properties(layout = "autofit", width = 1) %>%
  save_as_docx(path = file.path(results_dir, "Table_followup_summary.docx"))


#=======================================================================================
# 6. CHECKS (internal use only, not for publication)
#=======================================================================================

# Insurance ended on 30 June, by deductible and insurance model
followup %>%
  filter(early_end, format(insurance_end_date, "%m-%d") == "06-30") %>%
  count(ordinary_deductible = deductible %in% ordinary_deductible, insurance_model, followup_end_reason) %>%
  write.csv(file.path(check_dir, "check_30_june.csv"), row.names = FALSE)

# Strength labels per product name
cleaned_final_c10_drugs_see %>%
  count(ATC_strength, ARTIKEL_BEZ_X) %>%
  write.csv(file.path(check_dir, "check_strengths.csv"), row.names = FALSE)

# Comparison with an earlier version
if (!is.null(old_dir) && file.exists(file.path(old_dir, "TEs3_episodes.Rdata"))) {
  old_rx <- read_rdata("cleaned_final_c10_drugs_see", old_dir)
  reasons <- old_rx %>%
    distinct(E_VP_ID, old_reason = followup_end_reason) %>%
    full_join(select(followup, E_VP_ID, new_reason = followup_end_reason), by = "E_VP_ID") %>%
    count(old_reason, new_reason)
  write.csv(reasons, file.path(check_dir, "check_followup_old_new.csv"), row.names = FALSE)

  key     <- function(d) transmute(d, pnr, ATC_strength, start = as.Date(episode.start), end = as.Date(episode.end))
  compare <- function(name, new) {
    old_key <- key(read_rdata(name, old_dir))
    new_key <- key(new)
    tibble(dataset = name, n_old = nrow(old_key), n_new = nrow(new_key),
           n_identical = nrow(semi_join(new_key, old_key, by = names(old_key))))
  }
  episodes_old_new <- bind_rows(compare("TEs3_episodes", TEs3_episodes), compare("TEs3_episodes_90", TEs3_episodes_90))
  write.csv(episodes_old_new, file.path(check_dir, "check_episodes_old_new.csv"), row.names = FALSE)
  print(reasons, n = Inf)
  print(episodes_old_new)
}
message("Finished: ", nrow(TEs3_episodes), " episodes (60-day gap), ", nrow(TEs3_episodes_90), " episodes (90-day gap)")
