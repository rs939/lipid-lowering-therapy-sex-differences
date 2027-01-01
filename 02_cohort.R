#=======================================================================================
# 02 - STUDY POPULATION
#=======================================================================================
# Purpose : Identify adults who initiated lipid-lowering therapy (LLT) in 2019-2021, and
#           describe their insurance enrolment, comorbidities and initial LLT regimen.
# Input   : c10_2018_2021.Rdata, all_rx_2018_2024.Rdata, AMR25_best.Rdata
# Output  : final_analysis_cohort.Rdata (one row per individual), figure of the look-back
#           and follow-up periods, and check files

source("00_setup.R")

c10    <- read_rdata("c10_2018_2021") %>% mutate(rx_date = as.Date(LEIST_VON_D))
all_rx <- read_rdata("all_rx_2018_2024")
insurance <- read_rdata("AMR25_best")


#=======================================================================================
# 1. INDEX DATE AND NEW USERS
#=======================================================================================

# Index date: first C10 dispensing in the enrolment years. The other variables of this
# dispensing (age, sex, canton, deductible, insurance model) describe the index date.
cohort <- c10 %>%
  filter(year(rx_date) %in% enrolment_years) %>%
  group_by(E_VP_ID) %>%
  slice_min(rx_date, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(index_date = rx_date)

# Prevalent users: any C10 dispensing in the 12 months before the index date
prevalent_ids <- c10 %>%
  select(E_VP_ID, rx_date) %>%
  inner_join(select(cohort, E_VP_ID, index_date), by = "E_VP_ID") %>%
  filter(rx_date >= index_date %m-% months(12), rx_date < index_date) %>%
  distinct(E_VP_ID) %>%
  pull(E_VP_ID)


#=======================================================================================
# 2. CONTINUOUS INSURANCE ENROLMENT
#=======================================================================================

# A new insurance record can start without a break in coverage, for example with a change of
# model, deductible or canton. Records are merged, and gaps of up to 31 days are bridged.
enrolment <- insurance %>%
  transmute(E_VP_ID,
            start = as.Date(PROD_LOG_BEG_D),
            end   = pmin(coalesce(as.Date(PROD_LOG_END_D), study_end), study_end)) %>%   # 3000-01-01 = still insured
  filter(E_VP_ID %in% cohort$E_VP_ID, !is.na(start), end >= start) %>%
  distinct() %>%
  arrange(E_VP_ID, start) %>%
  group_by(E_VP_ID) %>%
  mutate(previous_end = lag(cummax(as.numeric(end))),
         period       = cumsum(is.na(previous_end) | as.numeric(start) > previous_end + 32)) %>%
  group_by(E_VP_ID, period) %>%
  summarise(continuous_start = min(start), continuous_end = max(end), .groups = "drop")

# Keep the period that contains the index date. Individuals not insured on the index date
# have no such period and are excluded.
n_c10  <- nrow(cohort)
cohort <- cohort %>%
  inner_join(select(enrolment, -period), by = "E_VP_ID", relationship = "one-to-many") %>%
  filter(continuous_start <= index_date, continuous_end >= index_date) %>%
  mutate(CAW           = as.numeric(index_date - continuous_start) / 365.25,   # Look-back (years)
         covered_years = as.numeric(continuous_end - index_date) / 365.25)     # Follow-up (years), descriptive only
stopifnot(!anyDuplicated(cohort$E_VP_ID))
enrolled <- cohort   # All insured individuals with a C10 dispensing in 2019-2021 (for the figure)


#=======================================================================================
# 3. EXCLUSION CRITERIA
#=======================================================================================

# Active LLT ingredients of the fixed-dose combinations (FDC); other products contain the
# ingredient of their own ATC code. Amlodipine and perindopril are not LLTs.
fdc_ingredients <- list(
  C10BA02 = c("C10AA01", "C10AX09"),   # Simvastatin, ezetimibe
  C10BA04 = c("C10AA01", "C10AB05"),   # Simvastatin, fenofibrate
  C10BA05 = c("C10AA05", "C10AX09"),   # Atorvastatin, ezetimibe
  C10BA06 = c("C10AA07", "C10AX09"),   # Rosuvastatin, ezetimibe
  C10BA10 = c("C10AX15", "C10AX09"),   # Bempedoic acid, ezetimibe
  C10BX03 = "C10AA05",                 # Atorvastatin (with amlodipine)
  C10BX11 = "C10AA05",                 # Atorvastatin (with perindopril and amlodipine)
  C10BX15 = "C10AA05"                  # Atorvastatin (with perindopril)
)
llt_class <- function(atc) case_when(
  startsWith(atc, "C10AA")         ~ "Statin",
  startsWith(atc, "C10AB")         ~ "Fibrate",
  startsWith(atc, "C10AC")         ~ "Bile acid sequestrant",
  startsWith(atc, "C10AD")         ~ "Nicotinic acid derivative",
  atc == "C10AX09"                 ~ "Ezetimibe",
  atc %in% c("C10AX13", "C10AX14") ~ "PCSK9 inhibitor",
  atc == "C10AX15"                 ~ "Bempedoic acid",
  atc == "C10AX16"                 ~ "Inclisiran",
  TRUE                             ~ "Other"
)

# All LLT products dispensed on the index date
index_rx <- c10 %>%
  select(E_VP_ID, rx_date, ATC_X, ARTIKEL_BEZ_X) %>%
  inner_join(select(cohort, E_VP_ID, index_date), by = "E_VP_ID") %>%
  filter(rx_date == index_date) %>%
  distinct(E_VP_ID, ATC_X, ARTIKEL_BEZ_X)
new_fdc <- setdiff(grep("^C10B", index_rx$ATC_X, value = TRUE), names(fdc_ingredients))
if (length(new_fdc) > 0) stop("Fixed-dose combination not in fdc_ingredients: ", paste(new_fdc, collapse = ", "))

# More than one product with an LLT of the same class on the index date. This includes
# the same drug in another strength, pack size or brand.
same_class <- index_rx %>%
  mutate(ingredient = map(ATC_X, ~ fdc_ingredients[[.x]] %||% .x)) %>%
  unnest(ingredient) %>%
  group_by(E_VP_ID, class = llt_class(ingredient)) %>%
  summarise(n_products = n_distinct(ARTIKEL_BEZ_X), n_drugs = n_distinct(ingredient), .groups = "drop") %>%
  filter(n_products > 1)

# Apply the criteria one after the other and count the individuals after each step
flow <- tibble(step = c("C10 dispensing in 2019-2021", "Insured on the index date"), n = c(n_c10, nrow(cohort)))
exclude <- function(d, step, keep) {
  d <- d[keep, ]
  flow <<- add_row(flow, step = step, n = nrow(d))
  d
}
cohort <- exclude(cohort, "No LLT in the 12 months before the index date", !cohort$E_VP_ID %in% prevalent_ids)
cohort <- exclude(cohort, "Aged 18 years or older", cohort$AGE >= 18)
cohort <- exclude(cohort, "At least 12 months of continuous enrolment before the index date",
                  cohort$continuous_start <= cohort$index_date %m-% years(1))
cohort <- exclude(cohort, "Index LLT is not an omega-3 preparation (food supplement)", cohort$ATC_X != "C10AX06")
cohort <- exclude(cohort, "One product per LLT class on the index date", !cohort$E_VP_ID %in% same_class$E_VP_ID)
flow   <- mutate(flow, excluded = lag(n) - n)
print(flow)
write.csv(flow, file.path(check_dir, "check_flow.csv"), row.names = FALSE)

if (!is.null(expected_n) && nrow(cohort) != expected_n) {
  warning("The study population has ", nrow(cohort), " individuals, but ", expected_n, " were expected.",
          call. = FALSE, immediate. = TRUE)
}
index_rx <- filter(index_rx, E_VP_ID %in% cohort$E_VP_ID)


#=======================================================================================
# 4. COMORBIDITIES IN THE 12 MONTHS BEFORE THE INDEX DATE
#=======================================================================================

# Each dispensing is assigned to one category based on its ATC code
rx_caw <- all_rx %>%
  filter(E_VP_ID %in% cohort$E_VP_ID) %>%
  transmute(E_VP_ID, rx_date = as.Date(LEIST_VON_D), ATC_X = coalesce(ATC_X, ""), ARTIKEL_BEZ_X) %>%
  inner_join(select(cohort, E_VP_ID, index_date), by = "E_VP_ID") %>%
  filter(rx_date >= index_date %m-% months(12), rx_date < index_date)
rm(all_rx)

antiretroviral <- c("J05AE", "J05AF", "J05AG", "J05AJ", "J05AR")
comorb_rx <- rx_caw %>%
  mutate(category = case_when(
    startsWith(ATC_X, "A10") ~ "diabetes",
    # CVD including hypertension, without C02KX (pulmonary arterial hypertension)
    substr(ATC_X, 1, 3) %in% c("C02", "C03", "C07", "C08", "C09") & !startsWith(ATC_X, "C02KX") ~ "CVD",
    # ASCVD, without B01AC09, B01AC11 and B01AC27 (pulmonary arterial hypertension)
    (startsWith(ATC_X, "B01AC") | startsWith(ATC_X, "C01DA")) &
      !ATC_X %in% c("B01AC09", "B01AC11", "B01AC27") ~ "ASCVD",
    # Psychological and major psychiatric disorders, without bupropion and prochlorperazine
    (startsWith(ATC_X, "N06A") | startsWith(ATC_X, "N05A")) & !ATC_X %in% c("N06AX12", "N05AB04") ~ "psychiatric",
    startsWith(ATC_X, "H03AA") ~ "hypothyroidism",
    # Dementia, without ginkgo biloba
    startsWith(ATC_X, "N06D") & ATC_X != "N06DX02" ~ "dementia",
    # Advanced renal disease
    ATC_X %in% c("B03XA01", "B03XA02", "B03XA03", "V03AE02", "V03AE03", "V03AE05") ~ "renal",
    # Emtricitabine/tenofovir disoproxil: HIV only together with another antiretroviral (see below)
    ATC_X == "J05AR03" ~ "HIV_prep",
    # HIV, without drugs for hepatitis B (including lamivudine 100 mg)
    (substr(ATC_X, 1, 5) %in% antiretroviral | ATC_X %in% c("J05AX07", "J05AX09")) &
      !ATC_X %in% c("J05AF08", "J05AF10", "J05AF11", "J05AF13") &
      !(ATC_X == "J05AF05" & grepl("ZEFFIX|100 ?mg", ARTIKEL_BEZ_X, ignore.case = TRUE)) ~ "HIV",
    # Solid organ transplantation: calcineurin inhibitor and second immunosuppressant
    ATC_X %in% c("L04AD01", "L04AD02") ~ "transplant_1",
    ATC_X %in% c("L04AA06", "L04AA10", "L04AA18", "L04AH01", "L04AH02") ~ "transplant_2",
    startsWith(ATC_X, "H02AB") ~ "corticosteroids"
  )) %>%
  filter(!is.na(category)) %>%
  group_by(E_VP_ID) %>%
  mutate(category = if_else(category == "HIV_prep" & any(category == "HIV"), "HIV", category)) %>%
  ungroup() %>%
  distinct(E_VP_ID, category, rx_date) %>%       # Several dispensings on one day count once
  count(E_VP_ID, category)

# 1 if the individual had at least k dispensing dates in the category, otherwise 0
has <- function(name, k) {
  as.integer(cohort$E_VP_ID %in% comorb_rx$E_VP_ID[comorb_rx$category == name & comorb_rx$n >= k])
}
# Main analysis: at least 1 dispensing (corticosteroids: 2)
# Sensitivity analysis (_sens): at least 2 dispensings (corticosteroids: 1)
for (x in c("diabetes", "CVD", "ASCVD", "psychiatric", "hypothyroidism", "dementia", "renal", "HIV")) {
  cohort[[paste0("comorb_", x)]]           <- has(x, 1)
  cohort[[paste0("comorb_", x, "_sens")]]  <- has(x, 2)
}
cohort <- cohort %>% mutate(
  comorb_transplant           = has("transplant_1", 1) * has("transplant_2", 1),   # Both components required
  comorb_transplant_sens      = has("transplant_1", 2) * has("transplant_2", 2),
  comorb_corticosteroids      = has("corticosteroids", 2),
  comorb_corticosteroids_sens = has("corticosteroids", 1)
)


#=======================================================================================
# 5. INITIAL LLT REGIMEN
#=======================================================================================

# Statin strength (mg) from the product name. In a statin/ezetimibe FDC it is the number
# other than ezetimibe 10 mg ("10/40 mg" = 40, "10/10 mg" = 10).
strength_mono <- function(x) as.numeric(str_extract(x, "(?i)\\d+(?=\\s*mg)"))
strength_fdc  <- function(x) map_dbl(x, function(name) {
  name <- gsub("(?i)\\s*mg\\b", "", name, perl = TRUE)
  mg   <- as.numeric(str_extract_all(str_extract(name, "\\d+\\s*/\\s*\\d+"), "\\d+")[[1]])
  if (length(mg) != 2 || !10 %in% mg) NA_real_ else mg[-match(10, mg)]
})

# Statin intensity: 2018 AHA/ACC guideline; simvastatin 80 mg is classified as moderate
# intensity based on trial results
statin_intensity <- function(atc, mg) case_when(
  is.na(atc)                                  ~ NA_character_,
  atc == "C10AA05" & mg %in% c(40, 80)        ~ "High",        # Atorvastatin
  atc == "C10AA07" & mg %in% c(20, 40)        ~ "High",        # Rosuvastatin
  atc == "C10AA05" & mg %in% c(10, 20)        ~ "Moderate",
  atc == "C10AA07" & mg %in% c(5, 10)         ~ "Moderate",
  atc == "C10AA01" & mg %in% c(20, 40, 80)    ~ "Moderate",    # Simvastatin
  atc == "C10AA03" & mg == 40                 ~ "Moderate",    # Pravastatin
  atc == "C10AA04" & mg == 80                 ~ "Moderate",    # Fluvastatin
  atc == "C10AA08" & mg %in% c(1, 2, 4)       ~ "Moderate",    # Pitavastatin
  atc == "C10AA01" & mg == 10                 ~ "Low",
  atc == "C10AA03" & mg %in% c(10, 20)        ~ "Low",
  atc == "C10AA04" & mg %in% c(20, 40)        ~ "Low",
  TRUE                                        ~ "Unclassified"
)

index_llt <- index_rx %>%
  mutate(
    component = case_when(
      startsWith(ATC_X, "C10AA")                    ~ "statin",
      ATC_X %in% c("C10BA02", "C10BA05", "C10BA06") ~ "fdc_ezetimibe",   # Statin/ezetimibe
      ATC_X == "C10BA10"                            ~ "fdc_bempedoic",   # Bempedoic acid/ezetimibe
      startsWith(ATC_X, "C10B")                     ~ "fdc_other",       # Statin/fenofibrate or antihypertensive
      ATC_X == "C10AX09"                            ~ "ezetimibe",
      startsWith(ATC_X, "C10AB")                    ~ "fibrate",
      startsWith(ATC_X, "C10AC")                    ~ "bile_acid",
      ATC_X %in% c("C10AX13", "C10AX14")            ~ "pcsk9",
      ATC_X == "C10AX16"                            ~ "inclisiran",
      ATC_X == "C10AX15"                            ~ "bempedoic",
      startsWith(ATC_X, "C10AD")                    ~ "nicotinic_acid",
      TRUE                                          ~ "other"
    ),
    statin = case_when(
      component == "statin" ~ ATC_X,
      ATC_X == "C10BA02"    ~ "C10AA01",
      ATC_X == "C10BA05"    ~ "C10AA05",
      ATC_X == "C10BA06"    ~ "C10AA07"
    ),
    mg = case_when(component == "statin"        ~ strength_mono(ARTIKEL_BEZ_X),
                   component == "fdc_ezetimibe" ~ strength_fdc(ARTIKEL_BEZ_X)),
    intensity = statin_intensity(statin, mg)
  )
not_classified <- index_llt %>% filter(intensity == "Unclassified") %>% count(ATC_X, ARTIKEL_BEZ_X, mg)
if (nrow(not_classified) > 0) {
  warning("Statin products without an intensity:", call. = FALSE, immediate. = TRUE)
  print(not_classified, n = Inf)
}

component_names <- c(
  statin = "Statin", fdc_ezetimibe = "Statin/ezetimibe (FDC)", fdc_bempedoic = "Bempedoic acid/ezetimibe (FDC)",
  fdc_other = "Statin/other agent (FDC)", ezetimibe = "Ezetimibe", fibrate = "Fibrate",
  bile_acid = "Bile acid sequestrant", pcsk9 = "PCSK9 inhibitor", inclisiran = "Inclisiran",
  bempedoic = "Bempedoic acid", nicotinic_acid = "Nicotinic acid derivative", other = "Other"
)
llt_levels <- c(
  "High-intensity statin", "Moderate-intensity statin", "Low-intensity statin",
  "High-intensity statin + ezetimibe, fixed-dose combination",
  "Moderate-intensity statin + ezetimibe, fixed-dose combination",
  "Low-intensity statin + ezetimibe, fixed-dose combination",
  "Statin + other agent, fixed-dose combination",
  "Bempedoic acid + ezetimibe, fixed-dose combination",
  "Free-dose combination",
  "Ezetimibe", "Fibrates", "Bile acid sequestrants", "PCSK9 inhibitors",
  "Inclisiran", "Bempedoic acid", "Nicotinic acid derivatives", "Other"
)

# One regimen per individual; two or more separate products are a free-dose combination
regimen <- index_llt %>%
  group_by(E_VP_ID) %>%
  summarise(
    components = paste(sort(unique(component)), collapse = " + "),
    intensity  = case_when(any(intensity == "High", na.rm = TRUE)     ~ "High",
                           any(intensity == "Moderate", na.rm = TRUE) ~ "Moderate",
                           any(intensity == "Low", na.rm = TRUE)      ~ "Low"),
    free_dose_detail = if (n_distinct(component) > 1)
      paste(sort(unique(component_names[component])), collapse = " + ") else NA_character_,
    .groups = "drop"
  ) %>%
  mutate(llt_initiation = factor(case_when(
    grepl(" + ", components, fixed = TRUE)            ~ "Free-dose combination",
    components == "statin" & !is.na(intensity)        ~ paste0(intensity, "-intensity statin"),
    components == "fdc_ezetimibe" & !is.na(intensity) ~ paste0(intensity, "-intensity statin + ezetimibe, fixed-dose combination"),
    components == "fdc_other"                         ~ "Statin + other agent, fixed-dose combination",
    components == "fdc_bempedoic"                     ~ "Bempedoic acid + ezetimibe, fixed-dose combination",
    components == "ezetimibe"                         ~ "Ezetimibe",
    components == "fibrate"                           ~ "Fibrates",
    components == "bile_acid"                         ~ "Bile acid sequestrants",
    components == "pcsk9"                             ~ "PCSK9 inhibitors",
    components == "inclisiran"                        ~ "Inclisiran",
    components == "bempedoic"                         ~ "Bempedoic acid",
    components == "nicotinic_acid"                    ~ "Nicotinic acid derivatives",
    TRUE                                              ~ "Other"), levels = llt_levels))

cohort <- left_join(cohort, select(regimen, -intensity), by = "E_VP_ID")

# For Table 1: regimens with fewer than five individuals are shown as "Other"
small_llt <- names(which(table(cohort$llt_initiation) < min_cell))
cohort <- cohort %>%
  mutate(llt_initiation_tab1 = factor(
    if_else(llt_initiation %in% small_llt, "Other", as.character(llt_initiation)),
    levels = c(setdiff(llt_levels, c(small_llt, "Other")), "Other")))

final_analysis_cohort <- cohort
save(final_analysis_cohort, file = file.path(data_dir, "final_analysis_cohort.Rdata"))


#=======================================================================================
# 6. FIGURE: LOOK-BACK AND FOLLOW-UP
#=======================================================================================

# Continuous enrolment before (A, B) and after (C, D) the index date, among all insured
# individuals with a C10 dispensing in 2019-2021
enrolment_panels <- function(years, threshold, pct, when) {
  med  <- median(years)
  p95  <- quantile(years, 0.95, names = FALSE)
  grid <- seq(0, ceiling(max(years)), by = 0.1)
  title <- if (when == "before") "Look-back" else "Follow-up"
  line_label <- function(x, text) annotate("text", x = x, y = 0.15, label = text, angle = 90, vjust = -0.5, hjust = 0)

  cumulative <- ggplot(tibble(years), aes(years)) +
    stat_ecdf(geom = "step", linewidth = 1) +
    geom_hline(yintercept = c(0.50, 0.95), linetype = "dotted") +
    geom_vline(xintercept = c(med, p95), linetype = "dashed") +
    geom_vline(xintercept = threshold, linetype = "longdash") +
    line_label(med, sprintf("Median = %.1f years", med)) +
    line_label(p95, sprintf("P95 = %.1f years", p95)) +
    coord_cartesian(xlim = c(0, p95)) +
    scale_y_continuous(labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.1)) +
    labs(title = paste0(title, ": cumulative distribution"),
         x = paste("Continuous enrolment", when, "the index date (years)"), y = "Cumulative (%)")

  reverse <- ggplot(tibble(grid, pct_at_least = map_dbl(grid, ~ 100 * mean(years >= .x))), aes(grid, pct_at_least)) +
    geom_step(linewidth = 1) +
    geom_vline(xintercept = threshold, linetype = "dashed") +
    geom_hline(yintercept = pct, linetype = "dotted") +
    annotate("point", x = threshold, y = pct, size = 3) +
    annotate("text", x = threshold, y = if (pct > 90) pct - 15 else pct + 5, hjust = -0.05,
             label = sprintf("%.1f%% with at least %d year%s", pct, threshold, if (threshold > 1) "s" else "")) +
    coord_cartesian(xlim = c(0, p95), ylim = c(0, 100)) +
    scale_y_continuous(labels = function(y) paste0(y, "%"), breaks = seq(0, 100, 10)) +
    labs(title = paste0(title, ": reverse cumulative distribution"),
         x = paste("Minimum continuous enrolment", when, "the index date (years)"), y = "Individuals (%)")
  cumulative | reverse
}

fig_enrolment <- enrolment_panels(enrolled$CAW, 1, when = "before",
                   pct = 100 * mean(enrolled$continuous_start <= enrolled$index_date %m-% years(1))) /
  enrolment_panels(enrolled$covered_years, 3, when = "after", pct = 100 * mean(enrolled$covered_years >= 3)) +
  plot_annotation(tag_levels = "A") &
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
        plot.tag = element_text(face = "bold", size = 12))
ggsave(file.path(results_dir, "Fig_S_lookback_followup.png"), fig_enrolment, width = 18, height = 7, dpi = 600)


#=======================================================================================
# 7. CHECKS (internal use only, not for publication)
#=======================================================================================

stopifnot(
  "More than one row per individual" = !anyDuplicated(cohort$E_VP_ID),
  "Individuals without an initial regimen" = !anyNA(cohort$llt_initiation)
)

# Regimens, and omega-3 preparations dispensed together with the index LLT (expected: 0)
write.csv(count(cohort, llt_initiation, .drop = FALSE), file.path(check_dir, "check_regimens.csv"), row.names = FALSE)
message("Individuals with an omega-3 preparation next to their index LLT: ",
        n_distinct(index_rx$E_VP_ID[index_rx$ATC_X == "C10AX06"]))

# Comorbidities by month of the index date. The percentages should be similar in all months.
# A rise from January to December means that dispensings from the year before are missing.
by_month <- function(d) d %>%
  group_by(month = month(index_date)) %>%
  summarise(n = n(), across(c(starts_with("comorb_") & !ends_with("_sens")), ~ round(100 * mean(.x), 1)))
write.csv(by_month(cohort), file.path(check_dir, "check_comorbidities_by_month.csv"), row.names = FALSE)
print(select(by_month(cohort), month, n, comorb_diabetes, comorb_CVD, comorb_ASCVD))

# Comparison with an earlier version of the study population
if (!is.null(old_dir)) {
  old  <- read_rdata("final_analysis_cohort", old_dir)
  both <- inner_join(select(cohort, E_VP_ID, index_date, llt_initiation),
                     select(old, E_VP_ID, index_date, llt_initiation), by = "E_VP_ID", suffix = c("", "_old"))
  message("Individuals: old ", nrow(old), ", new ", nrow(cohort), ", in both ", nrow(both),
          "; same index date: ", sum(both$index_date == as.Date(both$index_date_old)),
          "; same regimen: ", sum(as.character(both$llt_initiation) == as.character(both$llt_initiation_old)))
  flags <- intersect(grep("^comorb_", names(cohort), value = TRUE), names(old))
  pct   <- function(d, label) d %>%
    group_by(SEX_C) %>%
    summarise(across(all_of(flags), ~ round(100 * mean(.x), 1))) %>%
    pivot_longer(-SEX_C, names_to = "comorbidity", values_to = label)
  comparison <- left_join(pct(old, "old_pct"), pct(cohort, "new_pct"), by = c("SEX_C", "comorbidity"))
  write.csv(comparison, file.path(check_dir, "check_comorbidities_old_new.csv"), row.names = FALSE)
  print(comparison, n = Inf)
}
message("Study population: ", nrow(cohort), " individuals")
