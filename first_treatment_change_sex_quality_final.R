# ==============================================================================
#  FIRST LIPID-LOWERING TREATMENT CHANGE AFTER INITIATION: WOMEN VS MEN
#  New-user cohort study, Helsana claims data (index dates 2019-2021)
# ------------------------------------------------------------------------------
#  Script : first_treatment_change_sex_quality_final.R
# ==============================================================================
#
#  WHAT THE SCRIPT ANSWERS
#  ---------------------------------------------------------------------------
#  Primary    Time to and type of the first change of the initial LLT regimen
#             (switch, add-on, unknown change, discontinuation) in women and men
#             -> Sections 6-8 (classification) and 10 (analysis)
#  Secondary  Prescribing quality at initiation: 13 prescribing quality
#             indicators (PQIs 1a-11)   -> Section 11
#
#  DESIGN IN ONE PARAGRAPH
#  ---------------------------------------------------------------------------
#  Day 0 is the index date (first LLT dispensing). The initial regimen is every
#  treatment episode that starts on the index date. Follow-up ends at the
#  earliest of: first treatment change, discontinuation (>60 days without supply
#  of the initial treatment), death or emigration (competing event), change of
#  insurer or the end of the 3-year observation window (censoring). Results are
#  reported separately for women and men. Occurrence is described with incidence
#  rates, cumulative incidence and restricted mean time lost (RMTL). PQIs are
#  compared with risk ratios, risk differences and numbers needed to treat.
#  Baseline differences are described with SMDs. No hypothesis tests are made.
#
#  SENSITIVITY ANALYSES
#  ---------------------------------------------------------------------------
#  SA1   permissible gap of 90 instead of 60 days (TEs3_episodes_90)
#  SA3   stricter comorbidity definitions (>=2 dispensings; corticosteroids >=1)
#  SA-R  outcomes within the same initial LLT regimen (Section 16)
#  CC    individuals with complete information only
#
#  HOW TO RUN
#  ---------------------------------------------------------------------------
#  1. Load the four datasets into the R session (object names as below).
#  2. Run the WHOLE script (source), not a selection: some sections are inside
#     { } blocks. The script first prints the COLUMN MAP: which column of each
#     dataset is used for each variable. If a required column is not found, it
#     stops; then set the right name before running the script, e.g.:
#       params_override <- list(cols = list(fu_reason = "reason_end_fu"))
#  3. Unit tests on invented persons run first (Section 9).
#  4. Set params$save_outputs = TRUE to write the tables (cells 1-4 suppressed)
#     and figures to params$output_dir (default: folder "output" in the working
#     directory). Files that list persons go to
#     params$private_dir and are never shared.
#  5. The validation figure (Section 17) needs the tables written by Step B of
#     the manual review. After Step B, run:
#       make_validation_figure(params$output_dir)
#
#  INPUTS (objects that must exist in the R session; individual-level claims data,
#  not publicly available)
#  ---------------------------------------------------------------------------
#  final_analysis_cohort       one row per person: ID, sex, age, index date,
#      canton, deductible, insurance model, statin intensity at index and
#      comorbidity flags (main and SA3 definitions).
#  cleaned_final_c10_drugs_see one row per C10 dispensing: ID, date,
#      ATC_strength, supply duration, end of supply, end of follow-up and its
#      reason (end of 3 years, change of insurer, death or emigration).
#  TEs3_episodes               AdhereR treatment episodes (60-day gap): ID,
#      ATC_strength, episode start, episode end, gap after the episode.
#  TEs3_episodes_90            the same with a 90-day gap (SA1).
#
#  MAIN OUTPUTS (object -> content)
#  ---------------------------------------------------------------------------
#  patients              patient-level analysis file (never export)
#  changes               every classified event, one row per event (never export)
#  review_cases          persons to check by hand (never export)
#  column_map            which input column was used for which variable
#  flowchart             counts for the flowchart
#  table1, table1_sa3    baseline characteristics (main and SA3 definitions)
#  followup_summary      person-years and observed follow-up by sex
#  leaving               characteristics of persons leaving the cohort
#  occurrence            events, person-years, IR per 1,000 PY (exact CI)
#  occurrence_agestd     age-standardised incidence rates
#  incidence_panels      incidence rates overall, by age group and index year
#  change_types_tbl      the same for every subcategory of treatment change
#  cif_landmarks, rmtl   cumulative incidence at 6 months and 1/2/3 years; RMTL
#  time_to_change_tbl    time to the first outcome
#  pqi_results(_sa3)     PQIs by sex; pqi_effect_main: RR, RD and NNT
#  sensitivity_summary   main analysis, SA1 and CC
#  data_checks           input and classification checks by sex
#  figures               list of ggplot objects
#  tables_for_release    disclosure-controlled versions of the tables
#
#  CONVENTIONS
#  ---------------------------------------------------------------------------
#  * Time: elapsed days since index (index = day 0). Person-time uses
#    inclusive days (elapsed + 1). A same-day treatment change wins over
#    discontinuation and censoring.
#  * Supply: a 30-day supply dispensed on day 0 covers days 0-29 (inclusive).
#    Episode ends are converted to "first day without supply" (AdhereR
#    episode.end convention, detected automatically; params$episode_end_convention).
#  * Discontinuation date = first day without supply (end of supply). The
#    permissible gap only decides WHO discontinued and is not counted as time on
#    treatment (supply to day 29, no supply for >60 days -> discontinued on day 30).
#    Used everywhere: rates, cumulative incidence, RMTL, time to first outcome, follow-up.
#    The same applies when one product of a combination is stopped (switch:
#    modification of combination therapy): dated when that product ran out.
#  * Missing or unassessable information is reported as such, never as zero.
# ==============================================================================


# 1 | PACKAGES, PARAMETERS AND COLUMN MAP --------------------------------------
# Packages are not installed automatically. If missing:
# install.packages(c("dplyr","tidyr","lubridate","stringr","tibble","ggplot2","survival","patchwork"))
# (patchwork: combined figures; openxlsx is optional: Excel workbook of all tables)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(lubridate); library(stringr)
  library(tibble); library(ggplot2); library(survival); library(patchwork)
})
# Sort text the same way on every computer. In some locales
# "AA" sorts as A-ring, after Z, so C10AA05 would come after C10AX09. The C
# order is used for the run; the previous setting is kept in collate_before_run.
if (!exists("collate_before_run", envir = globalenv())) assign("collate_before_run", Sys.getlocale("LC_COLLATE"), envir = globalenv())
invisible(Sys.setlocale("LC_COLLATE", "C"))

params <- list(
  # -- Study period and follow-up --
  study_end_date   = as.Date("2024-12-31"),
  followup_years   = 3L,          # observation window after index

  # -- Treatment change algorithm --
  grace_days       = 60L,         # permissible gap; must match the episode file
  # (TEs3_episodes = 60, TEs3_episodes_90 = 90)
  episode_end_convention = "first_uncovered_day",# how AdhereR's episode end is coded:
  # "first_uncovered_day" (AdhereR default),
  # "last_covered_day", "gap_appended", or "auto"
  supply_end_convention = "inclusive", # end of supply in the dispensing file:
  # "inclusive" (last covered day), "exclusive"
  # (first day without supply) or "auto"
  carryover        = TRUE,        # leftover supply of the same ATC_strength is
  # carried over (as in AdhereR) when the remaining
  # supply of the initial drug is computed
  exclude_llt_atc  = c("C10AX06"),# omega-3 is not LLT (IHAMZ guideline)
  max_events_per_person = 25L,    # safety limit for the sequential classification

  # -- Reporting --
  rate_per         = 1000,        # incidence rates per 1,000 person-years
  landmarks_days   = c(182L, 365L, 730L, 1095L),   # 6 months, 1, 2 and 3 years
  rmtl_tau_days    = 1095L,
  rmtl_bootstrap_B = 1000L,          # e.g. 500 for final CIs (slow)
  min_risk_set     = 10L,         # landmark/RMTL shown only if >= this at risk
  min_report_n     = 5L,          # disclosure control for exported tables
  age_breaks       = c(18, 50, 65, 75, Inf),   # 18-49/50-64/65-74/>=75
  age_labels       = c("18-49", "50-64", "65-74", "75+"),

  # -- Insurance end (used only if the dispensing file has no follow-up reason):
  #    mid-year change only with CHF 300 deductible and standard model
  june_change_requires_standard_model = TRUE,
  standard_model_codes = c("STD"),

  # -- Data checks: inconsistent persons below this share are excluded with a
  #    warning (counted in the flowchart); above it, the run stops
  max_excluded_share = 0.01,
  # -- Size of the study population and number of first switches and add-ons: the
  #    run stops if they differ. Set to NULL for another dataset.
  expected_n_persons = 57267L,
  expected_n_changes = 10273L,

  regimen_min_n    = 20L,         # detailed initial regimens with fewer persons are pooled as "Other"

  # -- Column names in the input datasets (Section 1.1). Give a single name to
  #    force a column; NULL = search the candidate names below.
  cols = list(),
  comorbidity_cols = list(),      # e.g. list(renal = c(main = "renal_1", sa3 = "renal_2"))

  # -- Execution --
  run_unit_tests   = TRUE,
  run_sensitivity  = TRUE,        # SA1 reruns the classification (a few minutes)
  save_outputs     = FALSE,
  output_dir       = "output",   # aggregate results: tables/, figures/, workbook
  private_dir      = NULL                # patient-level files; NULL = <output_dir>/PRIVATE
)
# Settings in a list called `params_override` replace the defaults above.
if (exists("params_override", envir = globalenv(), inherits = FALSE)) {
  params <- modifyList(params, get("params_override", envir = globalenv()))
  message("params_override applied: ", paste(names(get("params_override", envir = globalenv())), collapse = ", "))
}
stopifnot(params$grace_days >= 0, params$followup_years > 0,
          params$episode_end_convention %in% c("auto", "first_uncovered_day", "last_covered_day", "gap_appended"),
          params$supply_end_convention %in% c("auto", "inclusive", "exclusive"))

# 1.1 Candidate column names --------------------------------------------------
# The script looks for each variable under these names (case and punctuation
# ignored: "episode.start" = "Episode_Start"). The first name found is used and
# reported in `column_map`. Names given in params$cols win.
col_candidates <- list(
  # final_analysis_cohort
  id               = c("E_VP_ID", "PATIENT", "patient_id", "PATIENT_ID", "pat_id", "ID", "id"),
  sex              = c("SEX_C", "sex", "SEX", "gender", "Geschlecht"),
  age              = c("AGE", "age", "age_index", "AGE_INDEX", "age_at_index"),
  index_date       = c("index_date", "INDEX_DATE", "indexdate", "index_dispensing_date", "date_index"),
  deductible       = c("FRANCH", "deductible", "franchise", "Franchise"),
  insurance_model  = c("VMOD", "insurance_model", "model", "Versicherungsmodell"),
  canton           = c("WOHN_KT_KBEZ_X", "canton", "KANTON", "Kanton"),
  continuous_end   = c("continuous_end", "enrolment_end", "enrollment_end", "coverage_end", "end_coverage"),
  statin_intensity = c("statin_intensity", "statin_intensity_index", "intensity", "intensity_index", "index_statin_intensity"),
  index_atc_strength = c("index_ATC_strength", "ATC_strength_index", "ATC_strength"),
  # cleaned_final_c10_drugs_see
  disp_date        = c("eksd", "LEIST_VON_D", "dispensing_date", "rx_date", "date", "DISP_DATE"),
  disp_atc         = c("ATC_X", "ATC", "atc", "ATC_code"),
  disp_atc_strength = c("ATC_strength", "atc_strength"),
  disp_product     = c("ARTIKEL_BEZ_X", "product", "product_name"),
  disp_duration    = c("Median", "duration", "supply_duration", "expected_duration", "duration_days", "supply_days", "SEE", "see_duration"),
  disp_supply_end  = c("end_of_supply", "supply_end", "end_supply", "end_of_supply_date"),
  fu_end           = c("followup_end_date", "end_of_followup", "end_followup", "followup_end", "fu_end", "end_fu", "end_of_follow_up",
                       "follow_up_end", "end_date_followup", "window_end", "obs_end", "end_observation"),
  fu_reason        = c("reason_end_followup", "end_of_followup_reason", "followup_end_reason", "end_followup_reason",
                       "reason_end_fu", "fu_end_reason", "end_reason", "reason_end", "reason", "censor_reason", "end_of_follow_up_reason"),
  # TEs3_episodes (AdhereR compute.treatment.episodes output)
  ep_atc_strength  = c("ATC_strength", "atc_strength", "medication.class", "MED_GROUP", ".MED_GROUP_ID"),
  ep_start         = c("episode.start", "episode_start", "start"),
  ep_end           = c("episode.end", "episode_end", "end"),
  ep_gap           = c("end.episode.gap.days", "end_episode_gap_days", "gap_after", "gap_days", "episode.gap"))
required_cols <- list(
  cohort = c("id", "sex", "age", "index_date"),
  disp   = c("id", "disp_date", "disp_atc_strength"),
  ep     = c("id", "ep_atc_strength", "ep_start", "ep_end"))

# Comorbidities: internal key, label, base names searched
# with the prefixes "", "comorb_", "cm_", "com_" and, for SA3, the suffixes
# "_sens", "_sa3", "_sensitivity", "_sa", "_2", "_s".
comorbidity_spec <- tribble(
  ~key,              ~label,                                          ~bases,
  "diabetes",        "Diabetes",                                      list(c("diabetes", "diab", "dm")),
  "CVD",             "CVD, including hypertension",                   list(c("cvd", "cvd_hypertension", "cvd_htn", "hypertension_cvd", "cardiovascular")),
  "ASCVD",           "ASCVD",                                         list(c("ascvd")),
  "psychiatric",     "Psychological and major psychiatric disorders", list(c("psychiatric", "psych", "psychological", "mental", "psychiatric_disorders")),
  "hypothyroidism",  "Hypothyroidism",                                list(c("hypothyroidism", "hypothyroid", "hypothy")),
  "dementia",        "Dementia",                                      list(c("dementia")),
  "renal",           "Advanced renal disease",                        list(c("advanced_renal", "advanced_renal_disease", "renal", "renal_disease", "ckd", "adv_renal")),
  "HIV",             "HIV",                                           list(c("hiv")),
  "transplant",      "Solid organ transplantation",                   list(c("transplant", "transplantation", "organ_transplant", "solid_organ_transplant", "sot")),
  "corticosteroids", "Systemic corticosteroid use",                   list(c("corticosteroids", "corticosteroid", "cortico", "systemic_corticosteroids", "steroids", "corticosteroid_use")))


# 2 | REFERENCE TABLES (CODE LISTS) ---------------------------------------------
# Everything clinical that the algorithm relies on is listed here, so that it
# can be checked without reading the code.

# 2.1 Combination products: ALL components, in the order of the WHO name.
#     Lipid components start with C10; the others (amlodipine C08CA01,
#     perindopril C09AA04, ASA ...) make a product an "FDC with non-LLTs".
#     Verified against the WHO ATC/DDD index (C10BA01-16, C10BX01-24), 2026.
#     Products in the dataset: C10BA02, C10BA04, C10BA05,
#     C10BA06, C10BA10, C10BX03, C10BX11, C10BX15.
combo_definition <- c(
  C10BA01 = "C10AA02+C10AD02", C10BA02 = "C10AA01+C10AX09",
  C10BA03 = "C10AA03+C10AB05", C10BA04 = "C10AA01+C10AB05",
  C10BA05 = "C10AA05+C10AX09", C10BA06 = "C10AA07+C10AX09",
  C10BA07 = "C10AA07+C10AX06", C10BA08 = "C10AA05+C10AX06",
  C10BA09 = "C10AA07+C10AB05", C10BA10 = "C10AX15+C10AX09",
  C10BA11 = "C10AA03+C10AX09", C10BA12 = "C10AA03+C10AX09+C10AB05",
  C10BA13 = "C10AA08+C10AX09", C10BA14 = "C10AA08+C10AB05",
  C10BA15 = "C10AA07+C10AX09+C10AB05", C10BA16 = "C10AA05+C10AB05",
  C10BX01 = "C10AA01+B01AC06", C10BX02 = "C10AA03+B01AC06",
  C10BX03 = "C10AA05+C08CA01", C10BX04 = "C10AA01+B01AC06+C09AA05",
  C10BX05 = "C10AA07+B01AC06", C10BX06 = "C10AA05+B01AC06+C09AA05",
  C10BX07 = "C10AA07+C08CA01+C09AA03", C10BX08 = "C10AA05+B01AC06",
  C10BX09 = "C10AA07+C08CA01", C10BX10 = "C10AA07+C09CA03",
  C10BX11 = "C10AA05+C08CA01+C09AA04", C10BX12 = "C10AA05+B01AC06+C09AA04",
  C10BX13 = "C10AA07+C09AA04+C03BA11", C10BX14 = "C10AA07+C08CA01+C09AA04",
  C10BX15 = "C10AA05+C09AA04", C10BX16 = "C10AA07+C09CA10",
  C10BX17 = "C10AA07+C09AA05", C10BX18 = "C10AA05+C08CA01+C09AA05",
  C10BX19 = "C10AA05+C08CA01+C09CA06", C10BX20 = "C10AA07+C09CA07",
  C10BX21 = "C10AA07+C09AA04", C10BX22 = "C10AA07+C07AB12",
  C10BX23 = "C10AA07+C08CA01+C09AA05", C10BX24 = "C10AA07+C08CA01+C09CA07")

# 2.2 Ingredient names and pharmacological classes.
#     "Same pharmacological class" (intraclass switch) = same class
#     below. For C10AA, C10AB, C10AC and C10AD this is the same as ATC level 4;
#     C10AX holds four different classes (ezetimibe, PCSK9 mAb, PCSK9 siRNA,
#     ACL inhibitor), which are kept separate.
ingredient_names <- c(
  C10AA01 = "simvastatin", C10AA02 = "lovastatin", C10AA03 = "pravastatin",
  C10AA04 = "fluvastatin", C10AA05 = "atorvastatin", C10AA07 = "rosuvastatin",
  C10AA08 = "pitavastatin", C10AB02 = "bezafibrate", C10AB04 = "gemfibrozil",
  C10AB05 = "fenofibrate", C10AC01 = "colestyramine", C10AC02 = "colestipol",
  C10AC04 = "colesevelam", C10AC = "divistyramine", C10AD02 = "nicotinic acid",
  C10AD06 = "acipimox", C10AX06 = "omega-3 fatty acids", C10AX09 = "ezetimibe",
  C10AX13 = "evolocumab", C10AX14 = "alirocumab", C10AX15 = "bempedoic acid",
  C10AX16 = "inclisiran")
drug_class <- function(ing) dplyr::case_when(
  startsWith(ing, "C10AA") ~ "Statin",
  startsWith(ing, "C10AB") ~ "Fibrate",
  startsWith(ing, "C10AC") ~ "Bile acid sequestrant",
  startsWith(ing, "C10AD") ~ "Nicotinic acid derivative",
  ing == "C10AX09" ~ "Ezetimibe",
  ing %in% c("C10AX13", "C10AX14") ~ "PCSK9 mAb",
  ing == "C10AX16" ~ "Inclisiran (PCSK9 siRNA)",
  ing == "C10AX15" ~ "Bempedoic acid",
  TRUE ~ "Other LLT")
STATIN_PREFIX <- "C10AA"; EZETIMIBE <- "C10AX09"; PCSK9_MAB <- c("C10AX13", "C10AX14")
GEMFIBROZIL <- "C10AB04"; SIMVASTATIN <- "C10AA01"; ROSU_EZE_FDC <- "C10BA06"
HIV_PREFERRED_STATINS <- c("C10AA03", "C10AA04", "C10AA08", "C10AA07") # prava, fluva, pitava, rosuva (PQI 4)

# 2.3 Strengths marketed per component (mg). Used to give the numbers of an
#     ATC_strength such as "C10BA05_40/10mg" to the right components
#     (ezetimibe is always 10 mg -> atorvastatin 40), whatever their order.
allowed_strengths <- list(
  C10AA01 = c(10, 20, 40, 80), C10AA02 = c(10, 20, 40), C10AA03 = c(10, 20, 40, 80),
  C10AA04 = c(20, 40, 80), C10AA05 = c(10, 20, 40, 80), C10AA07 = c(5, 10, 15, 20, 40),
  C10AA08 = c(1, 2, 4), C10AX09 = 10, C10AX15 = 180,
  C10AB02 = c(200, 400), C10AB04 = c(450, 600, 900),
  C10AB05 = c(48, 54, 67, 100, 145, 160, 200, 250, 267),
  C10AD02 = c(375, 500, 750, 1000), C10AD06 = 250, C10AX06 = 1000,
  C10AX13 = c(140, 420), C10AX14 = c(75, 150, 300),
  C08CA01 = c(2.5, 5, 10), B01AC06 = c(75, 81, 100), C09AA05 = c(1.25, 2.5, 5, 10),
  C09AA04 = c(2, 2.5, 3.5, 4, 5, 7, 8, 10, 14), C09AA03 = c(5, 10, 20),
  C09CA03 = c(80, 160, 320), C03BA11 = c(0.625, 1.25, 1.5, 2.5), C09CA07 = c(40, 80),
  C09CA06 = c(8, 16, 32), C07AB12 = 5, C09CA10 = c(30, 60, 120))

# 2.4 Statin intensity by daily dose (2018 AHA/ACC; Swiss
#     tablet strengths). Simvastatin 80 mg = moderate (Ose 2000). Fluvastatin
#     80 mg exists only as retard. Strengths not listed stay unclassified.
statin_intensity_table <- tribble(
  ~atc,      ~mg, ~intensity,
  "C10AA05", 40, "High",     "C10AA05", 80, "High",
  "C10AA07", 20, "High",     "C10AA07", 40, "High",
  "C10AA05", 10, "Moderate", "C10AA05", 20, "Moderate",
  "C10AA07",  5, "Moderate", "C10AA07", 10, "Moderate",
  "C10AA01", 20, "Moderate", "C10AA01", 40, "Moderate", "C10AA01", 80, "Moderate",
  "C10AA03", 40, "Moderate", "C10AA04", 80, "Moderate",
  "C10AA08",  1, "Moderate", "C10AA08",  2, "Moderate", "C10AA08",  4, "Moderate",
  "C10AA01", 10, "Low",      "C10AA03", 20, "Low",
  "C10AA04", 20, "Low",      "C10AA04", 40, "Low")
INTENSITY_LEVELS <- c("Low", "Moderate", "High")
statin_intensity_of <- function(atc, mg) {
  out <- statin_intensity_table$intensity[match(paste(atc, mg), paste(statin_intensity_table$atc, statin_intensity_table$mg))]
  ifelse(!is.na(atc) & startsWith(atc, STATIN_PREFIX), out, NA_character_)
}
# Intensity as written in the dataset ("high", "High intensity", "H", 3 ...) -> Low/Moderate/High
intensity_norm <- function(x) {
  y <- tolower(trimws(as.character(x)))
  dplyr::case_when(y %in% c("h", "3", "hoch") | startsWith(y, "high") ~ "High",
                   y %in% c("m", "2", "mittel") | startsWith(y, "moderate") ~ "Moderate",
                   y %in% c("l", "1", "tief", "niedrig") | startsWith(y, "low") ~ "Low", TRUE ~ NA_character_)
}

# 2.5 Categories and subcategories of treatment change
taxonomy <- tribble(
  ~category,              ~subcategory,
  "Switch",               "Up-titration",
  "Switch",               "Down-titration",
  "Switch",               "Intraclass switch",
  "Switch",               "Interclass switch",
  "Switch",               "Formulation switch",
  "Switch",               "Modification of combination therapy",
  "Switch",               "Switch to free-dose combination",
  "Switch",               "Switch to fixed-dose combination (FDC)",
  "Switch",               "Switch involving FDC with non-LLTs",
  "Switch",               "Switch to mixed combination therapy",
  "Add-on",               "Add-on as free-dose combination",
  "Add-on",               "Add-on of LLT as FDC",
  "Add-on",               "Add-on of non-LLT as FDC",
  "Unknown", "Unclear treatment continuation",
  "Unknown", "Insufficient follow-up",
  "Unknown", "Ambiguous within-class replacement",
  "No treatment change",  "Continued to end of follow-up",
  "No treatment change",  "Discontinuation",
  "No treatment change",  "Death or emigration",
  "No treatment change",  "Change of insurer")
CHANGE_SUBCATEGORIES <- taxonomy$subcategory[taxonomy$category %in% c("Switch", "Add-on", "Unknown")]
# First outcome of the main analysis. Competing: switch, add-on, unknown change,
# discontinuation, death or emigration. Censoring: change of insurer, end of the
# 3-year observation window.
OUTCOME_STATES <- c("Switch", "Add-on", "Unknown change", "Discontinuation", "Death or emigration")
OUTCOME_LEVELS <- c(OUTCOME_STATES, "Change of insurer", "Continued to end of follow-up")


# 3 | SMALL HELPER FUNCTIONS -----------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a
NA_date <- as.Date(NA_character_)
as_date_int <- function(x) as.Date(x, origin = "1970-01-01")
normalize_atc  <- function(x) toupper(trimws(as.character(x)))
valid_text <- function(x) !is.na(x) & nzchar(trimws(x))
name_of <- function(codes) { out <- unname(ingredient_names[codes]); out[is.na(out)] <- codes[is.na(out)]; out }
cap1 <- function(x) ifelse(is.na(x) | !nzchar(x), x, paste0(toupper(substr(x, 1, 1)), substring(x, 2)))

# Identifiers: numeric IDs are written without scientific notation
id_chr <- function(x) if (is.numeric(x)) formatC(x, format = "f", digits = 0) else trimws(as.character(x))
# Numbers: "300", "300.00", "2'500", "1,5" and "CHF 300" all work
num_flex <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  y <- gsub("[^0-9,.-]", "", as.character(x)); y <- sub(",", ".", y, fixed = TRUE)
  suppressWarnings(as.numeric(ifelse(nzchar(y), y, NA)))
}
# Dates: Date, POSIXct (local calendar day kept), "2019-01-31", "31.01.2019",
# "20190131", 20190131, or days since 1970; stops if a column cannot be read
as_date_flex <- function(x, what = "date") {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, c("POSIXct", "POSIXlt"))) return(as.Date(format(x, "%Y-%m-%d")))
  if (is.numeric(x)) {
    v <- x[!is.na(x)]
    if (!length(v)) return(as.Date(x, origin = "1970-01-01"))
    if (all(v > 19000101 & v < 21001231)) return(as.Date(as.character(x), "%Y%m%d"))
    if (all(v > 5000 & v < 30000)) return(as.Date(x, origin = "1970-01-01"))
    stop("Cannot interpret numeric ", what, " values (e.g. ", v[1], ").")
  }
  y <- trimws(as.character(x)); y[y == ""] <- NA
  for (f in c("%Y-%m-%d", "%d.%m.%Y", "%Y%m%d", "%d/%m/%Y", "%Y/%m/%d")) {
    d <- as.Date(substr(y, 1, 10), f)
    if (sum(!is.na(d)) >= 0.99 * sum(!is.na(y))) return(d)
  }
  stop("Cannot read ", what, " values such as '", y[!is.na(y)][1], "'. Convert the column to Date first.")
}
clean_text <- function(x) {
  x <- as.character(x); bad <- !is.na(x) & !validUTF8(x)
  if (any(bad)) x[bad] <- iconv(x[bad], "latin1", "UTF-8")
  trimws(x)
}
# Administrative sex: m/w as documented, plus common spellings and 1/2
sex_label <- function(x) {
  y <- tolower(clean_text(x))
  factor(dplyr::case_when(
    y %in% c("w", "f", "female", "woman", "women", "weiblich", "frau", "femme", "donna", "2") ~ "Women",
    y %in% c("m", "male", "man", "men", "maennlich", "männlich", "mann", "homme", "uomo", "1") ~ "Men",
    TRUE ~ "Unknown/other"), levels = c("Women", "Men", "Unknown/other"))
}
# Yes/no variables (1/0, TRUE/FALSE, "ja"/"nein", ...)
to_flag <- function(x) {
  if (is.logical(x)) return(x)
  y <- tolower(trimws(as.character(x)))
  ifelse(y %in% c("1", "true", "yes", "ja", "y", "t"), TRUE,
         ifelse(y %in% c("0", "false", "no", "nein", "n", "f"), FALSE, NA))
}
q_or_na <- function(x, p) if (any(!is.na(x))) as.numeric(quantile(x, p, na.rm = TRUE, names = FALSE)) else NA_real_

# 3.1 Confidence intervals (descriptive precision only) -------------------------
# Wilson score interval for a proportion (percent scale); used for the PQIs
wilson_ci <- function(x, n, conf = 0.95) {
  z <- qnorm(1 - (1 - conf) / 2)
  p <- ifelse(n > 0, x / n, NA_real_)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(pct = 100 * p, pct_low = 100 * pmax(0, centre - half), pct_high = 100 * pmin(1, centre + half))
}
# Format frequencies and proportions with Wilson 95% CI
format_n_pct_ci <- function(n, N, digits = 1) {

  ci <- wilson_ci(n, N)

  fmt <- paste0(
    "%s (%.", digits, "f%%; 95%% CI: %.",
    digits, "f–%.", digits, "f%%)"
  )

  result <- sprintf(
    fmt,
    formatC(n, format = "d", big.mark = ","),
    ci$pct,
    ci$pct_low,
    ci$pct_high
  )

  invalid <- is.na(n) | is.na(N) |
    N <= 0 | n < 0 | n > N

  result[invalid] <- NA_character_

  result
}
# Exact (Garwood) Poisson interval for a rate per `per` person-years
poisson_rate_ci <- function(x, py, per = params$rate_per) {
  ok <- !is.na(py) & py > 0
  tibble(ir      = ifelse(ok, per * x / py, NA_real_),
         ir_low  = ifelse(ok, per * qchisq(0.025, 2 * x) / 2 / py, NA_real_),
         ir_high = ifelse(ok, per * qchisq(0.975, 2 * (x + 1)) / 2 / py, NA_real_))
}
# Standardised differences (size of a baseline difference, not a test)
smd_binary <- function(pa, pb) {
  s <- sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2); ifelse(is.na(s) | s == 0, NA_real_, (pa - pb) / s)
}

# 95% CI of the SMD: Wald-type, large-sample variance (Borenstein 2009)
# V = (n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)); side = -1 lower, +1 upper
smd_ci <- function(d, n1, n2, side, conf = 0.95) {
  d + side * qnorm(1 - (1 - conf) / 2) * sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)))
}

# 3.2 Products: from ATC_strength to components and strengths -----------------
# ATC_strength is "<ATC>_<curated strength text>", e.g. "C10AA05_20mg",
# "C10BA05_40/10mg" (numbers sorted in decreasing order by the curation rule).
all_components <- function(atc) if (atc %in% names(combo_definition)) strsplit(combo_definition[[atc]], "+", fixed = TRUE)[[1]] else atc
llt_components <- function(atc, exclude = params$exclude_llt_atc) {
  comp <- all_components(atc); comp[startsWith(comp, "C10") & !comp %in% exclude]
}
perm_index <- function(k) {   # all permutations of 1..k (k <= 4)
  if (k == 1L) return(matrix(1L))
  p <- perm_index(k - 1L)
  do.call(rbind, lapply(seq_len(k), function(i) cbind(i, matrix(setdiff(seq_len(k), i)[p], ncol = k - 1L))))
}
# Numbers of a strength text in mg: "40/10mg" -> c(40, 10); "150mg/ml" -> 150;
# "4g" -> 4000; "284/1.5ml" -> c(284, 1.5) (resolved, or not, by the components)
strength_numbers <- function(txt) {
  if (is.na(txt) || !nzchar(txt)) return(numeric(0))
  t <- gsub(",", ".", tolower(txt), fixed = TRUE)
  nums <- as.numeric(regmatches(t, gregexpr("[0-9]+(?:\\.[0-9]+)?", t, perl = TRUE))[[1]])
  if (grepl("^[^a-z]*g\\b|[0-9]\\s*g$", t) && !grepl("mg|mcg|ug", t)) nums <- nums * 1000
  nums
}
# Named mg vector for the LLT components of a product, or empty if ambiguous:
# a combination is resolved only if exactly one assignment of the numbers to
# the components fits the marketed strengths (Section 2.3).
assign_component_strengths <- function(atc, nums, exclude = params$exclude_llt_atc) {
  empty <- setNames(numeric(0), character(0))
  comps <- all_components(atc); llt <- llt_components(atc, exclude)
  # CHOLIB: verified 145/20 and 145/40; fenofibrate first, simvastatin second.
  if (identical(atc, "C10BA04") && length(nums) == 2L && 145 %in% nums && any(nums %in% c(20, 40)))
    return(c(C10AA01 = nums[nums %in% c(20, 40)][1], C10AB05 = 145))
  if (!length(nums) || !length(llt)) return(empty)
  fits <- function(comp, x) { a <- allowed_strengths[[comp]]; is.null(a) || x %in% a }
  if (length(comps) == 1L) {
    cand <- unique(nums[vapply(nums, function(x) fits(comps, x), logical(1))])
    return(if (length(cand) == 1L) setNames(cand, comps) else empty)
  }
  if (length(nums) != length(comps)) return(empty)
  perms <- perm_index(length(comps)); sols <- list()
  for (r in seq_len(nrow(perms))) {
    v <- nums[perms[r, ]]
    if (all(mapply(fits, comps, v))) { s <- setNames(v, comps)[llt]; sols[[length(sols) + 1L]] <- s[order(names(s), method = "radix")] }
  }
  sols <- unique(sols)
  if (length(sols) == 1L) sols[[1]] else empty
}
# One row per distinct ATC_strength: components, strengths and product type
product_table <- function(atc_strength, exclude = params$exclude_llt_atc) {
  u <- sort(unique(atc_strength[valid_text(atc_strength)]), method = "radix")
  atc <- normalize_atc(stringr::str_extract(u, "^[Cc]10[A-Za-z]{2}[0-9]{0,2}"))
  txt <- trimws(sub("^[Cc]10[A-Za-z]{2}[0-9]{0,2}[_ :-]*", "", u))
  rows <- lapply(seq_along(u), function(i) {
    a <- atc[i]
    if (is.na(a)) return(list(ingr = character(0), mg = numeric(0), nonllt = FALSE))
    ingr <- llt_components(a, exclude)
    mg <- assign_component_strengths(a, strength_numbers(txt[i]), exclude)
    list(ingr = sort(ingr, method = "radix"), mg = mg, nonllt = any(!startsWith(all_components(a), "C10")))
  })
  tibble(atc_strength = u, atc = atc, strength_text = txt,
         ingr = lapply(rows, `[[`, "ingr"), mg = lapply(rows, `[[`, "mg"),
         nonllt = vapply(rows, `[[`, TRUE, "nonllt")) %>%
    mutate(n_llt = lengths(ingr),
           fdc = !is.na(atc) & startsWith(atc, "C10B"),
           fdc_llt = n_llt >= 2L,
           strength_known = lengths(mg) == n_llt & n_llt > 0,
           omega3_only = !is.na(atc) & atc %in% exclude,
           parse_ok = !is.na(atc) & (n_llt > 0 | omega3_only))
}


# 4 | INPUTS: COLUMN MAP, STANDARD TABLES, FOLLOW-UP -----------------------------
# WHAT: finds the columns of the four datasets (Section 1.1), converts them to
#   one standard form, sets each person's end of observation and its reason,
#   and links dispensings and episodes to products (Section 3.2).
# OUTPUT: list(cohort, disp, ep, products, column_map, fu_reason_map, notes,
#   flow, excluded). Nothing here looks at outcomes.

norm_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))
find_col <- function(role, nms, override = params$cols[[role]], cands = col_candidates[[role]]) {
  if (!is.null(override)) {
    if (override %in% nms) return(override)
    stop("params$cols$", role, " = '", override, "' is not a column of this dataset. Columns: ", paste(nms, collapse = ", "))
  }
  hit <- nms[match(tolower(cands), tolower(nms))]; hit <- hit[!is.na(hit)]
  if (length(hit)) return(hit[1])
  hit <- nms[match(norm_name(cands), norm_name(nms))]; hit <- hit[!is.na(hit)]
  if (length(hit)) hit[1] else NA_character_
}
comorbidity_candidates <- function(bases, which = c("main", "sa3")) {
  which <- match.arg(which)
  pre <- c("", "comorb_", "cm_", "com_", "comorbidity_")
  if (which == "main") {
    c(as.vector(outer(pre, bases, paste0)), as.vector(outer(as.vector(outer(pre, bases, paste0)), c("_main", "_m", "_1", "_primary"), paste0)))
  } else {
    c(as.vector(outer(as.vector(outer(pre, bases, paste0)), c("_sens", "_sa3", "_sensitivity", "_sa", "_2", "_s", "_alt"), paste0)),
      as.vector(outer(c("sens_", "sa3_", "sensitivity_"), bases, paste0)))
  }
}

map_columns <- function(cohort_in, disp_in, ep_in, p = params) {
  roles <- list(
    cohort = c("id", "sex", "age", "index_date", "deductible", "insurance_model", "canton", "continuous_end",
               "statin_intensity", "index_atc_strength"),
    disp = c("id", "disp_date", "disp_atc", "disp_atc_strength", "disp_product", "disp_duration", "disp_supply_end", "fu_end", "fu_reason"),
    ep = c("id", "ep_atc_strength", "ep_start", "ep_end", "ep_gap"))
  data <- list(cohort = cohort_in, disp = disp_in, ep = ep_in)
  cm <- bind_rows(lapply(names(roles), function(d) {
    nms <- names(data[[d]])
    # the episode file's ID column may be named differently from the cohort's
    tibble(dataset = d, variable = roles[[d]],
           column = vapply(roles[[d]], function(r) find_col(r, nms), character(1)),
           required = roles[[d]] %in% required_cols[[d]])
  }))
  # comorbidities: main and SA3 columns
  com <- bind_rows(lapply(seq_len(nrow(comorbidity_spec)), function(i) {
    k <- comorbidity_spec$key[i]; b <- unlist(comorbidity_spec$bases[[i]]); nms <- names(cohort_in)
    ov <- p$comorbidity_cols[[k]]
    tibble(dataset = "cohort", variable = paste0(c("comorbidity_main_", "comorbidity_sa3_"), k),
           column = c(find_col(k, nms, ov[["main"]] %||% NULL, comorbidity_candidates(b, "main")),
                      find_col(k, nms, if (!is.null(ov) && "sa3" %in% names(ov)) ov[["sa3"]] else NULL, comorbidity_candidates(b, "sa3"))),
           required = c(TRUE, FALSE))
  }))
  cm <- bind_rows(cm, com) %>% mutate(found = !is.na(column))
  miss <- cm %>% filter(required, !found)
  if (nrow(miss)) {
    msg <- vapply(unique(miss$dataset), function(d) paste0("  ", c(cohort = "final_analysis_cohort", disp = "cleaned_final_c10_drugs_see",
                                                                   ep = "TEs3_episodes")[[d]], ": missing ", paste(miss$variable[miss$dataset == d], collapse = ", "),
                                                           "\n    its columns are: ", paste(names(data[[d]]), collapse = ", ")), "")
    stop("Required columns not found:\n", paste(msg, collapse = "\n"),
         "\nSet the right names in params$cols (comorbidities: params$comorbidity_cols), e.g.:\n",
         "  params_override <- list(cols = list(fu_reason = \"<name>\"), comorbidity_cols = list(renal = c(main = \"<name>\", sa3 = \"<name>\")))",
         call. = FALSE)
  }
  cm
}

# End of observation: reason as written in the data -> standard reason
fu_reason_standard <- function(raw) {
  y <- tolower(clean_text(raw))
  dplyr::case_when(
    is.na(y) | !nzchar(y) ~ NA_character_,
    grepl("death|died|dead|deceas|emig|tod|verst|ausw|deces|morte", y) ~ "Death or emigration",
    grepl("insur|versich|kasse|insurer|change of ins|wechsel|switch", y) ~ "Change of insurer",
    grepl("end of (the )?study|study end|admin", y) ~ "End of study period",
    grepl("3|three|complet", y) ~ "Completed 3-year follow-up",
    TRUE ~ "Not recognised")
}

standardise_inputs <- function(cohort_in, disp_in, ep_in, p = params) {
  # Episode files use pnr; map through the dispensing file, never by row order.
  if (!"E_VP_ID" %in% names(ep_in) && "pnr" %in% names(ep_in)) {
    key <- as_tibble(disp_in) %>% distinct(pnr, E_VP_ID)
    stopifnot(!anyNA(key$pnr), !anyNA(key$E_VP_ID), !anyDuplicated(key$pnr), !anyDuplicated(key$E_VP_ID))
    ep_in <- as_tibble(ep_in) %>% left_join(key, by = "pnr")
    stopifnot(!anyNA(ep_in$E_VP_ID))
  }
  cmap <- map_columns(cohort_in, disp_in, ep_in, p)
  col <- function(d, v) cmap$column[cmap$dataset == d & cmap$variable == v]
  getc <- function(df, d, v) { cc <- col(d, v); if (length(cc) && !is.na(cc)) df[[cc]] else NULL }
  flow <- tibble(step = "Persons in final_analysis_cohort", n = nrow(cohort_in))
  excluded <- list(); notes <- character()

  # (a) cohort ------------------------------------------------------------------
  co <- tibble(E_VP_ID = id_chr(getc(cohort_in, "cohort", "id")))
  if (any(!valid_text(co$E_VP_ID)) || anyDuplicated(co$E_VP_ID))
    stop("final_analysis_cohort must have one row per person with a non-missing ID (column ", col("cohort", "id"), ").")
  co$sex <- sex_label(getc(cohort_in, "cohort", "sex"))
  co$AGE <- num_flex(getc(cohort_in, "cohort", "age"))
  co$index_date <- as_date_flex(getc(cohort_in, "cohort", "index_date"), "index date")
  opt <- function(v, f = identity, default = NA) { x <- getc(cohort_in, "cohort", v); if (is.null(x)) rep(default, nrow(co)) else f(x) }
  co$deductible <- opt("deductible", num_flex, NA_real_)
  co$insurance_model <- opt("insurance_model", function(x) clean_text(x), NA_character_)
  co$canton <- opt("canton", function(x) clean_text(x), NA_character_)
  co$continuous_end <- opt("continuous_end", function(x) as_date_flex(x, "continuous_end"), NA_date)
  co$statin_intensity_data <- opt("statin_intensity", intensity_norm, NA_character_)
  co$index_atc_strength_data <- opt("index_atc_strength", function(x) clean_text(x), NA_character_)
  for (k in comorbidity_spec$key) {
    co[[paste0("cm_", k)]] <- to_flag(cohort_in[[col("cohort", paste0("comorbidity_main_", k))]])
    c3 <- col("cohort", paste0("comorbidity_sa3_", k))
    co[[paste0("cm3_", k)]] <- if (!is.na(c3)) to_flag(cohort_in[[c3]]) else NA
  }
  if (anyNA(co$index_date)) stop(sum(is.na(co$index_date)), " persons have no index date.")

  # (b) dispensings ----------------------------------------------------------------
  norm_as <- function(x) { x <- gsub("\\s+", "", clean_text(x)); paste0(toupper(substr(x, 1, 7)), substring(x, 8)) }
  ds <- tibble(E_VP_ID = id_chr(getc(disp_in, "disp", "id")),
               rx_date = as_date_flex(getc(disp_in, "disp", "disp_date"), "dispensing date"),
               atc_strength = norm_as(getc(disp_in, "disp", "disp_atc_strength")))
  # Targeted correction verified against original ATC_X, not a general NA recode.
  bad_col <- !is.na(ds$atc_strength) &
    toupper(ds$atc_strength) == "NA_625MG"
  raw_atc <- getc(disp_in, "disp", "disp_atc")
  if (any(bad_col)) {
    stopifnot(!is.null(raw_atc), all(raw_atc[bad_col] == "C10AC04"))
    ds$atc_strength[bad_col] <- "C10AC04_625mg"
    notes <- c(notes, sprintf("Colesevelam dispensing identifiers corrected: %d.", sum(bad_col)))
  }
  pr <- getc(disp_in, "disp", "disp_product"); ds$product <- if (is.null(pr)) ds$atc_strength else clean_text(pr)
  du <- getc(disp_in, "disp", "disp_duration"); ds$duration <- if (is.null(du)) NA_real_ else num_flex(du)
  se <- getc(disp_in, "disp", "disp_supply_end"); ds$supply_end_raw <- if (is.null(se)) NA_date else as_date_flex(se, "end of supply")
  fe <- getc(disp_in, "disp", "fu_end"); ds$fu_end <- if (is.null(fe)) NA_date else as_date_flex(fe, "end of follow-up")
  fr <- getc(disp_in, "disp", "fu_reason"); ds$fu_reason_raw <- if (is.null(fr)) NA_character_ else clean_text(fr)
  bad <- is.na(ds$rx_date) | !valid_text(ds$atc_strength)
  if (any(bad)) {
    if (mean(bad) > p$max_excluded_share) stop(sum(bad), " dispensings lack a date or ATC_strength; check the dispensing file.")
    warning(sum(bad), " dispensings without date or ATC_strength were ignored.", call. = FALSE); ds <- ds[!bad, ]
  }
  ds <- ds %>% filter(E_VP_ID %in% co$E_VP_ID)
  # supply end as the LAST covered day (inclusive)
  conv <- p$supply_end_convention; d0 <- as.integer(ds$supply_end_raw - ds$rx_date) - ds$duration
  if (conv == "auto") {
    tab <- table(factor(d0[!is.na(d0)], levels = c(-1, 0)))
    conv <- if (sum(tab) == 0) "inclusive" else if (tab[["0"]] > tab[["-1"]]) "exclusive" else "inclusive"
    notes <- c(notes, sprintf("End of supply read as %s (%.1f%% of dispensings: end = date + duration - 1; %.1f%%: end = date + duration).",
                              conv, 100 * mean(d0 == -1, na.rm = TRUE), 100 * mean(d0 == 0, na.rm = TRUE)))
  }
  ds$supply_end <- dplyr::case_when(!is.na(ds$supply_end_raw) & conv == "exclusive" ~ ds$supply_end_raw - 1L,
                                    !is.na(ds$supply_end_raw) ~ ds$supply_end_raw,
                                    !is.na(ds$duration) ~ ds$rx_date + pmax(1, ceiling(ds$duration)) - 1L,
                                    TRUE ~ NA_date)
  ds$supply_end <- if_else(!is.na(ds$supply_end) & ds$supply_end < ds$rx_date, ds$rx_date, ds$supply_end)

  # (c) episodes ---------------------------------------------------------------------
  ep <- tibble(E_VP_ID = id_chr(getc(ep_in, "ep", "id")),
               atc_strength = norm_as(getc(ep_in, "ep", "ep_atc_strength")),
               ep_start = as_date_flex(getc(ep_in, "ep", "ep_start"), "episode start"),
               ep_end_raw = as_date_flex(getc(ep_in, "ep", "ep_end"), "episode end"))
  g <- getc(ep_in, "ep", "ep_gap"); ep$gap_after <- if (is.null(g)) NA_real_ else num_flex(g)
  ep <- ep %>% filter(E_VP_ID %in% co$E_VP_ID, !is.na(ep_start), !is.na(ep_end_raw))

  bad_ep_col <- !is.na(ep$atc_strength) &
    toupper(ep$atc_strength) == "NA_625MG"
  if (any(bad_ep_col)) {
    stopifnot(all(ep$E_VP_ID[bad_ep_col] %in% ds$E_VP_ID[ds$atc_strength == "C10AC04_625mg"]))
    ep$atc_strength[bad_ep_col] <- "C10AC04_625mg"
    notes <- c(notes, sprintf("Colesevelam episode identifiers corrected: %d.", sum(bad_ep_col)))
  }
  # Verified exclusive-end AdhereR intervals; remove empty intervals before conversion.
  if (any(ep$ep_end_raw < ep$ep_start)) stop("Reversed episode dates.")
  if (p$episode_end_convention == "first_uncovered_day") {
    notes <- c(notes, sprintf("Zero-length episodes removed: %d.", sum(ep$ep_end_raw == ep$ep_start)))
    ep <- ep %>% filter(ep_end_raw > ep_start)
  }

  # (d) products; omega-3 and non-C10 products are not LLT --------------------------
  products <- product_table(union(ds$atc_strength, ep$atc_strength), p$exclude_llt_atc)
  bad_prod <- products %>% filter(!parse_ok)
  if (nrow(bad_prod)) warning(nrow(bad_prod), " ATC_strength values could not be read and are ignored: ",
                              paste(head(bad_prod$atc_strength, 8), collapse = ", "), call. = FALSE)
  llt_prod <- products$atc_strength[products$parse_ok & products$n_llt > 0]
  n_omega <- sum(!ds$atc_strength %in% llt_prod)
  ds <- ds %>% filter(atc_strength %in% llt_prod); ep <- ep %>% filter(atc_strength %in% llt_prod)
  if (n_omega) notes <- c(notes, sprintf("%d dispensings of non-LLT products (omega-3 or unreadable ATC_strength) ignored.", n_omega))

  # (e) end of observation and its reason ----------------------------------------------
  fu <- ds %>% group_by(E_VP_ID) %>% summarise(
    n_fu_end = n_distinct(fu_end, na.rm = TRUE),
    fu_end = suppressWarnings(min(fu_end, na.rm = TRUE)),
    fu_reason_raw = { r <- fu_reason_raw[!is.na(fu_reason_raw)]; if (length(r)) r[1] else NA_character_ },
    .groups = "drop") %>% mutate(fu_end = if_else(is.finite(fu_end), fu_end, NA_date))
  if (any(fu$n_fu_end > 1)) warning(sum(fu$n_fu_end > 1), " persons have several end-of-follow-up dates in the dispensing file; the earliest is used.", call. = FALSE)
  co <- co %>% left_join(fu %>% select(-n_fu_end), by = "E_VP_ID") %>% mutate(
    study_cap_date = pmin((index_date %m+% years(p$followup_years)) - 1L, p$study_end_date),
    end_md = format(coalesce(fu_end, continuous_end), "%m-%d"),
    june_eligible = deductible %in% 300 & (!p$june_change_requires_standard_model | insurance_model %in% p$standard_model_codes),
    reason_std = fu_reason_standard(fu_reason_raw))
  has_reason <- any(!is.na(co$reason_std))
  if (!has_reason) {
    # No reason in the dispensing file: derived from the end of insurance 
    notes <- c(notes, "End-of-follow-up reason not in the data: derived from continuous_end, deductible and insurance model.")
    if (all(is.na(co$continuous_end)) && all(is.na(co$fu_end))) stop("Neither an end of follow-up (dispensing file) nor continuous_end (cohort) was found.")
    co <- co %>% mutate(
      fu_end = coalesce(fu_end, pmin(continuous_end, study_cap_date)),
      early = coalesce(continuous_end, study_cap_date) < study_cap_date,
      reason_std = case_when(!early ~ "Completed 3-year follow-up",
                             end_md == "12-31" | (end_md == "06-30" & june_eligible) ~ "Change of insurer",
                             TRUE ~ "Death or emigration")) %>% select(-early)
  }
  co <- co %>% mutate(
    fu_end = coalesce(fu_end, study_cap_date),
    reason_std = coalesce(reason_std, if_else(fu_end >= study_cap_date, "Completed 3-year follow-up", "Not recognised")),
    capped = fu_end > study_cap_date,
    censor_date = pmin(fu_end, study_cap_date),
    reason_std = if_else(capped, "Completed 3-year follow-up", reason_std),
    censor_reason = case_when(
      reason_std == "Change of insurer" & end_md == "12-31" ~ "Change of insurer (31 December)",
      reason_std == "Change of insurer" & end_md == "06-30" ~ "Change of insurer (30 June)",
      reason_std == "Change of insurer" ~ "Change of insurer (other date)",
      reason_std == "Not recognised" ~ "End of observation (reason not recognised)",
      TRUE ~ reason_std),
    admin_followup_days = as.integer(censor_date - index_date)) %>% select(-end_md, -capped)
  fu_reason_map <- co %>% count(reason_in_data = coalesce(fu_reason_raw, "(missing)"), standard_reason = reason_std, censor_reason, name = "n_persons")

  # (f) checks: exclusions of a few inconsistent persons, or stop ---------------------
  drop_persons <- function(ids, reason) {
    ids <- unique(ids); if (!length(ids)) return(invisible(NULL))
    if (length(ids) > p$max_excluded_share * nrow(co))
      stop(length(ids), " persons: ", reason, ". That is more than ", 100 * p$max_excluded_share,
           "% of the cohort: check the input files (and the ID columns in column_map) before continuing.", call. = FALSE)
    warning(length(ids), " persons excluded: ", reason, " (IDs in prep$excluded).", call. = FALSE)
    excluded[[reason]] <<- ids
    co <<- co %>% filter(!E_VP_ID %in% ids); ds <<- ds %>% filter(!E_VP_ID %in% ids); ep <<- ep %>% filter(!E_VP_ID %in% ids)
    flow <<- add_row(flow, step = paste("Excluded:", reason), n = -length(ids))
  }
  drop_persons(co$E_VP_ID[co$admin_followup_days < 0], "end of observation before the index date")
  ep <- ep %>% inner_join(co %>% select(E_VP_ID, index_date, censor_date), by = "E_VP_ID")
  n_before <- sum(ep$ep_start < ep$index_date)
  if (n_before) notes <- c(notes, sprintf("%d episodes starting before the index date ignored.", n_before))
  ep <- ep %>% filter(ep_start >= index_date, ep_start <= censor_date)
  has_index_ep <- co$E_VP_ID %in% ep$E_VP_ID[ep$ep_start == ep$index_date]
  drop_persons(co$E_VP_ID[!has_index_ep], "no treatment episode starts on the index date")
  ds <- ds %>% inner_join(co %>% select(E_VP_ID, index_date, censor_date), by = "E_VP_ID") %>%
    filter(rx_date >= index_date, rx_date <= censor_date)
  flow <- add_row(flow, step = "Analysed", n = nrow(co))

  # (g) supply with carry-over per person and product (last covered day) -------------
  ds <- ds %>% arrange(E_VP_ID, atc_strength, rx_date)
  ds$cov_end <- if (isTRUE(p$carryover)) carryover_end(paste(ds$E_VP_ID, ds$atc_strength), ds$rx_date, ds$supply_end) else ds$supply_end

  # (h) episode end -> first day without supply (convention detected from the data) ---
  gap <- as.integer(p$grace_days)
  off <- switch(p$episode_end_convention, first_uncovered_day = 1L, last_covered_day = 0L, gap_appended = gap + 1L, NA_integer_)
  chk <- ep %>% select(E_VP_ID, atc_strength, ep_start, ep_end_raw) %>%
    inner_join(ds %>% select(E_VP_ID, atc_strength, rx_date, cov_end),
               by = join_by(E_VP_ID, atc_strength, ep_start <= rx_date, ep_end_raw >= rx_date)) %>%
    group_by(E_VP_ID, atc_strength, ep_start, ep_end_raw) %>% summarise(L = max(cov_end), .groups = "drop") %>%
    mutate(d = as.integer(ep_end_raw - L))
  if (is.na(off)) {
    tab <- table(factor(chk$d, levels = c(0L, 1L, gap, gap + 1L)))
    off <- if (sum(tab)) as.integer(names(tab)[which.max(tab)]) else 1L
    notes <- c(notes, sprintf("Episode end read as %s (episode end - last covered day = %d in %.1f%% of episodes; AdhereR default: 1).",
                              c(`0` = "the last covered day", `1` = "the first day without supply", setNames(rep("first day without supply + gap", 2), c(gap, gap + 1)))[[as.character(off)]],
                              off, 100 * mean(chk$d == off)))
  }
  ep_agree <- if (nrow(chk)) mean(chk$d == off) else NA_real_
  ep <- ep %>% mutate(ep_end_excl = ep_end_raw - off + 1L) %>%
    mutate(ep_end_excl = if_else(ep_end_excl <= ep_start, ep_start + 1L, ep_end_excl)) %>%
    arrange(E_VP_ID, ep_start, atc_strength)
  # dispensings that fall in no episode of the same product (should be none)
  covered <- ds %>% select(E_VP_ID, atc_strength, rx_date) %>%
    semi_join(ep, by = join_by(E_VP_ID, atc_strength, rx_date >= ep_start, rx_date < ep_end_excl))
  notes <- c(notes, sprintf("Dispensings inside an episode of the same ATC_strength: %.1f%%.", 100 * nrow(covered) / max(1, nrow(ds))))

  # (i) dispensing table in the form used by the review module -------------------------
  pm <- match(ds$atc_strength, products$atc_strength)
  ds <- ds %>% mutate(atc = products$atc[pm], ingr = products$ingr[pm], strength = products$mg[pm],
                      mixed = products$nonllt[pm], fixed = products$fdc[pm], end_of_supply = cov_end)
  list(cohort = co, disp = ds, ep = ep, products = products, column_map = cmap, fu_reason_map = fu_reason_map,
       notes = notes, flow = flow, excluded = excluded, episode_end_offset = off, episode_end_agreement = ep_agree,
       grace_days = gap)
}

# Carry-over: a refill before the previous supply ends starts the day after it
# ends (same person, same ATC_strength; input sorted by key and date).
carryover_end <- function(key, rx_date, supply_end) {
  n <- length(rx_date); if (!n) return(as_date_int(integer(0)))
  newg <- c(TRUE, key[-1] != key[-n]); s <- as.integer(rx_date); e0 <- as.integer(supply_end)
  dur <- e0 - s + 1L; e <- integer(n); pe <- NA_integer_
  for (i in seq_len(n)) {
    if (newg[i]) pe <- NA_integer_
    if (is.na(dur[i])) { e[i] <- NA_integer_; pe <- NA_integer_; next }
    st <- if (!is.na(pe) && pe >= s[i]) pe + 1L else s[i]
    e[i] <- st + dur[i] - 1L; pe <- e[i]
  }
  as_date_int(e)
}


# 5 | REGIMENS AND RULES FOR TREATMENT CHANGES -------------------------------------------
# A regimen is the set of products (ATC_strength) in use. Its LLT content is
# summarised by reg_info(): ingredients, mg per ingredient, classes and the
# kind of products (separate LLT, FDC of LLTs, FDC with non-LLTs).
make_product_lookup <- function(products) list(
  ingr = setNames(products$ingr, products$atc_strength), mg = setNames(products$mg, products$atc_strength),
  nonllt = setNames(products$nonllt, products$atc_strength), fdc = setNames(products$fdc, products$atc_strength),
  text = setNames(products$strength_text, products$atc_strength))

reg_info <- function(prods, P) {
  ingr_l <- P$ingr[prods]; mg_l <- P$mg[prods]
  ing <- unlist(ingr_l, use.names = FALSE); u <- sort(unique(ing), method = "radix")
  mg <- vapply(u, function(i) {
    tot <- 0
    for (k in seq_along(prods)) if (i %in% ingr_l[[k]]) { m <- mg_l[[k]]; if (i %in% names(m)) tot <- tot + m[[i]] else return(NA_real_) }
    tot
  }, numeric(1))
  nl <- lengths(ingr_l); fdc <- unname(P$fdc[prods]); non <- unname(P$nonllt[prods])
  list(ingr = u, mg = mg, n = length(u), cls = sort(unique(drug_class(u)), method = "radix"),
       n_fdc = sum(fdc), n_fdc_llt = sum(nl >= 2L), n_sep = sum(nl == 1L & !fdc), nonllt_any = any(non),
       dup = anyDuplicated(ing) > 0,
       sig = paste(u, ifelse(is.na(mg), "?", format(mg, trim = TRUE)), sep = ":", collapse = "+"),
       struct = paste(sum(nl >= 2L), sum(non), sum(nl == 1L & !fdc), sep = "/"))
}

# Label of a change: R = products in use before, Acont = products of R
# dispensed again after the change date, B = new products starting on the
# change date. Returns category "NOCHANGE" when the LLT content did not change
# (e.g. only the amlodipine strength of an atorvastatin/amlodipine FDC changed).
# The rules follow the operational definitions in the methods chapter.
LAB <- function(category, sub = NA_character_, flag = "") list(category = category, sub = sub, flag = flag)
label_change <- function(R, Acont, B, P) {

  r0 <- reg_info(R, P)
  rB <- reg_info(B, P)

  # Within-class replacement of a single LLT product
  # Subsequent dispensing of the original product does
  # not establish simultaneous use.

  if (length(R) == 1L &&
      length(B) == 1L &&
      r0$n == 1L &&
      rB$n == 1L &&
      identical(r0$cls, rB$cls)) {

    a_non <- r0$nonllt_any
    b_non <- rB$nonllt_any

    if (identical(rB$ingr, r0$ingr)) {

      a <- r0$mg[[1]]
      b <- rB$mg[[1]]

      if (is.na(a) || is.na(b))
        return(LAB("NOCHANGE",
                   flag = "strength not comparable"))

      if (a == b) {

        if (!a_non && b_non)
          return(LAB("Add-on",
                     "Add-on of non-LLT as FDC"))

        if (a_non && !b_non)
          return(LAB("Switch",
                     "Switch involving FDC with non-LLTs",
                     "FDC with non-LLT -> same LLT alone"))

        return(LAB("NOCHANGE",
                   flag = "same LLT and strength, other product"))
      }

      if (b_non && !a_non)
        return(LAB("Switch",
                   "Switch involving FDC with non-LLTs"))

      return(LAB(
        "Switch",
        if (b > a) "Up-titration" else "Down-titration",
        "within-class replacement"
      ))
    }

    if (b_non && !a_non)
      return(LAB("Switch",
                 "Switch involving FDC with non-LLTs"))

    return(LAB(
      "Switch",
      "Intraclass switch",
      "within-class replacement"
    ))
  }

  # (1) Everything initial continued

  if (length(Acont) == length(R)) {

    if (r0$n == 1L) {

      if (all(rB$ingr %in% r0$ingr)) {

        return(LAB(
          "Switch",
          "Modification of combination therapy",
          "multiple products: strength not comparable"
        ))
      }

      new_cls <- drug_class(setdiff(rB$ingr, r0$ingr))

      if (r0$cls %in% new_cls)
        return(LAB(
          "Switch",
          "Intraclass switch",
          "drug of the same class added, initial drug continued"
        ))

      if (rB$n_fdc > 0)
        return(LAB(
          "Switch",
          "Switch to mixed combination therapy",
          "FDC added, initial drug continued"
        ))

      return(LAB("Add-on",
                 "Add-on as free-dose combination"))
    }

    new_ing <- setdiff(rB$ingr, r0$ingr)

    if (rB$n_fdc == 0 &&
        length(new_ing) == rB$n &&
        !any(drug_class(new_ing) %in% r0$cls))
      return(LAB("Add-on",
                 "Add-on as free-dose combination"))

    return(LAB("Switch",
               "Modification of combination therapy"))
  }

  if (length(Acont) > 0)
    return(LAB(
      "Switch",
      "Modification of combination therapy",
      "part of the initial combination continued"
    ))

  # (2) Replacement of the initial regimen

  if (r0$n == 1L) {

    a_non <- r0$nonllt_any
    b_non <- rB$nonllt_any

    if (rB$n == 1L) {

      if (identical(rB$ingr, r0$ingr)) {

        if (length(R) > 1L || length(B) > 1L)
          return(LAB(
            "Switch",
            "Modification of combination therapy",
            "multiple products: strength not comparable"
          ))

        a <- r0$mg[[1]]
        b <- rB$mg[[1]]

        if (is.na(a) || is.na(b))
          return(LAB("NOCHANGE",
                     flag = "strength not comparable"))

        if (a == b) {

          if (!a_non && b_non)
            return(LAB("Add-on",
                       "Add-on of non-LLT as FDC"))

          if (a_non && !b_non)
            return(LAB(
              "Switch",
              "Switch involving FDC with non-LLTs",
              "FDC with non-LLT -> same LLT alone"
            ))

          return(LAB(
            "NOCHANGE",
            flag = "same LLT and strength, other product"
          ))
        }

        if (b_non && !a_non)
          return(LAB("Switch",
                     "Switch involving FDC with non-LLTs"))

        return(LAB(
          "Switch",
          if (b > a) "Up-titration" else "Down-titration"
        ))
      }

      if (b_non && !a_non)
        return(LAB("Switch",
                   "Switch involving FDC with non-LLTs"))

      if (identical(rB$cls, r0$cls))
        return(LAB("Switch", "Intraclass switch"))

      return(LAB("Switch", "Interclass switch"))
    }

    if (rB$n_fdc >= 1 && rB$n_sep >= 1)
      return(LAB("Switch",
                 "Switch to mixed combination therapy"))

    if (rB$n_fdc == 0)
      return(LAB("Switch",
                 "Switch to free-dose combination"))

    i0 <- r0$ingr

    if (length(B) == 1L &&
        rB$n_fdc_llt == 1L &&
        i0 %in% rB$ingr &&
        !is.na(r0$mg[[1]]) &&
        isTRUE(unname(rB$mg[i0]) == r0$mg[[1]]))
      return(LAB("Add-on",
                 "Add-on of LLT as FDC"))

    return(LAB("Switch",
               "Switch to fixed-dose combination (FDC)"))
  }

  if (identical(rB$ingr, r0$ingr) &&
      (anyNA(r0$mg) || anyNA(rB$mg)))
    return(LAB("NOCHANGE",
               flag = "strength not comparable"))

  if (identical(rB$sig, r0$sig)) {

    if (!identical(rB$struct, r0$struct))
      return(LAB("Switch", "Formulation switch"))

    return(LAB(
      "NOCHANGE",
      flag = "same LLT content, other product"
    ))
  }

  LAB("Switch", "Modification of combination therapy")
}


# 6 | SEQUENTIAL CLASSIFICATION OF ONE PERSON -----------------------------------
# Inputs (integer days): the person's episodes (product, start, first day
# without supply) and dispensings (product, date, last covered day with
# carry-over), the index date and the end of observation.
# Steps, repeated until discontinuation or the end of observation:
#  1 Current regimen R: at the start, every episode starting on the index date.
#  2 Next candidate dates:
#    - a NEW episode (product not in R) starts                     -> change
#    - every product of R has been >gap days without supply        -> discontinuation
#      (confirmed at the end of the gap, dated at the end of supply)
#    - one product of a combination stopped (>gap days) while the
#      others were dispensed after it ran out                      -> modification
#      (confirmed at the end of the gap, dated when the stopped product ran out)
#    The earliest wins; a change wins a tie.
#  3 For a new episode on day t: B = all new products starting on t. A product
#    of R is "continued" if it is dispensed again after t within its episode.
#    Unknown overrides the label when nothing of R was dispensed again and
#    - follow-up ended before the remaining supply of R ran out
#      -> "Insufficient follow-up" (the course ends here), or
#    - B started during the remaining supply of R and B was dispensed only once
#      -> "Unclear treatment continuation".
#  4 R becomes the continued products plus B; go back to 2.
classify_person <- function(e_prod, e_start, e_endx, d_prod, d_date, d_cov, index, fu_end, gap, P, max_ev) {
  idx <- unique(e_prod[e_start == index])
  res <- list(n = 0L, date = integer(0), category = character(0), sub = character(0), flag = character(0),
              from = character(0), to = character(0), n_from = integer(0), n_to = integer(0), b_disp = integer(0),
              a_cont = character(0), a_stop = character(0), index_products = paste(sort(idx, method = "radix"), collapse = " | "),
              end_type = "Censored", end_date = fu_end, n_nochange = 0L, nochange_flag = "")
  if (!length(idx)) { res$end_type <- "No index episode"; return(res) }
  key <- function(x) paste(sort(unique(x), method = "radix"), collapse = " | ")
  add <- function(date, lab, from, to, b_disp = NA_integer_, a_cont = "", a_stop = "") {
    res$n <<- res$n + 1L; res$date <<- c(res$date, as.integer(date)); res$category <<- c(res$category, lab$category)
    res$sub <<- c(res$sub, lab$sub); res$flag <<- c(res$flag, lab$flag); res$from <<- c(res$from, key(from))
    res$to <<- c(res$to, key(to)); res$n_from <<- c(res$n_from, reg_info(from, P)$n); res$n_to <<- c(res$n_to, reg_info(to, P)$n)
    res$b_disp <<- c(res$b_disp, as.integer(b_disp)); res$a_cont <<- c(res$a_cont, a_cont); res$a_stop <<- c(res$a_stop, a_stop)
  }
  R <- idx
  R_endx <- vapply(idx, function(c) max(e_endx[e_prod == c & e_start == index]), numeric(1))
  t0 <- index
  # end of supply; never before the last treatment change of the course
  supply_end <- function(confirmed) max(confirmed - gap, res$date, index)
  repeat {
    disc <- R_endx + gap                                       # day on which the gap is exceeded
    gone <- disc <= t0                                         # ended earlier without an event (safety)
    if (any(gone)) {
      if (all(gone)) { res$end_type <- "Discontinuation"; res$end_date <- supply_end(max(disc)); break }
      R <- R[!gone]; R_endx <- R_endx[!gone]; disc <- disc[!gone]
    }
    disc_c <- ifelse(disc > fu_end, Inf, disc)
    cand <- e_start > t0 & e_start <= fu_end & !(e_prod %in% R)
    t_new <- if (any(cand)) min(e_start[cand]) else Inf
    t_disc <- max(disc_c)
    t_step <- Inf; step_i <- NA_integer_
    if (length(R) >= 2L) {
      i <- which.min(disc_c)
      if (is.finite(disc_c[i]) && disc_c[i] < t_disc) {
        cont_after <- any(vapply(seq_along(R)[-i], function(j)
          any(d_prod == R[j] & d_date >= R_endx[i] & d_date < R_endx[j]), logical(1)))
        if (cont_after) { t_step <- disc_c[i]; step_i <- i }
      }
    }
    nxt <- min(t_new, t_step, t_disc)
    if (!is.finite(nxt) || nxt > fu_end) break
    if (res$n >= max_ev) { res$end_type <- "Stopped: event limit"; res$end_date <- t0; break }
    if (t_new <= nxt) {                                           # a new product starts
      B <- unique(e_prod[e_start == t_new & !(e_prod %in% R)])
      B_endx <- vapply(B, function(c) max(e_endx[e_prod == c & e_start == t_new]), numeric(1))
      # continued = dispensed again AFTER day t within its episode (a pick-up on day t itself,
      # together with the new product, is the last supply of a replaced drug or the start of
      # an add-on; only a later dispensing shows that it goes on). Its supply counts as remaining.
      a_cont <- vapply(seq_along(R), function(j) any(d_prod == R[j] & d_date > t_new & d_date < R_endx[j] & d_date <= fu_end), logical(1))
      a_stop <- R[!a_cont]
      a_sup <- if (length(a_stop)) { v <- d_cov[d_prod %in% a_stop & d_date <= t_new]; if (length(v)) max(v) else -Inf } else -Inf
      b_n <- sum(d_prod %in% B & d_date >= t_new & d_date <= fu_end &
                   d_date < B_endx[match(d_prod, B, nomatch = 1L)])
      b_cont <- any(vapply(seq_along(B), function(j) any(d_prod == B[j] & d_date > t_new & d_date < B_endx[j] & d_date <= fu_end), logical(1)))
      # Identify LLT classes in newly introduced products
      new_classes <- unique(reg_info(B, P)$cls)

      # Identify classes contained in each original product
      initial_classes <- lapply(
        R,
        function(pr) reg_info(pr, P)$cls
      )

      # Identify original products fully covered by
      # the newly introduced LLT classes
      replaced_initial <- vapply(
        initial_classes,
        function(cl) {
          length(cl) > 0L &&
            any(cl %in% new_classes)
        },
        logical(1)
      )
      # Retain observed continuation for products
      # not replaced by the newly introduced products
      keep_initial <- a_cont & !replaced_initial

      # Classify using the operational replacement rule
      # Identify LLT classes in each newly introduced product
      new_product_classes <- lapply(
        B,
        function(pr) unique(reg_info(pr, P)$cls)
      )

      # Detect multiple newly introduced products
      # belonging to the same LLT class
      ambiguous_within_class <- anyDuplicated(
        unlist(new_product_classes, use.names = FALSE)
      ) > 0L

      # Classify the treatment change
      if (ambiguous_within_class) {

        lab <- LAB(
          "Unknown",
          "Ambiguous within-class replacement",
          "multiple newly introduced products from the same LLT class"
        )

      } else {

        lab <- label_change(
          R,
          R[keep_initial],
          B,
          P
        )

      }
      # Reconstruct the new treatment regimen
      R_new <- c(R[keep_initial], B)

      R_new_endx <- c(
        R_endx[keep_initial],
        B_endx
      )
      if (lab$category == "NOCHANGE") {

        res$n_nochange <- res$n_nochange + 1L

        res$nochange_flag <- paste(
          unique(c(
            res$nochange_flag[nzchar(res$nochange_flag)],
            lab$flag
          )),
          collapse = "; "
        )

        R <- R_new
        R_endx <- R_new_endx
        t0 <- t_new
        next
      }
      # Preserve ambiguous within-class replacement
      # before applying other uncertainty rules
      if (ambiguous_within_class) {

        add(
          t_new,
          lab,
          R,
          R_new,
          b_n,
          key(R[a_cont]),
          key(a_stop)
        )

        R <- R_new
        R_endx <- R_new_endx
        t0 <- t_new

        next
      }
      ac <- key(R[a_cont])
      as <- key(a_stop)

      if (length(a_stop) && fu_end < a_sup) {

        add(
          t_new,
          LAB(
            "Unknown",
            "Insufficient follow-up",
            paste("would be:", lab$sub)
          ),
          R, c(R, B), b_n, ac, as
        )

        res$end_type <- "Censored"
        res$end_date <- fu_end
        break
      }

      if (!any(a_cont) && !b_cont && t_new <= a_sup) {

        add(
          t_new,
          LAB(
            "Unknown",
            "Unclear treatment continuation",
            paste("would be:", lab$sub)
          ),
          R, c(R, B), b_n, ac, as
        )

        R <- c(R, B)
        R_endx <- c(R_endx, B_endx)
        t0 <- t_new
        next
      }

      add(t_new, lab, R, R_new, b_n, ac, as)

      R <- R_new
      R_endx <- R_new_endx
      t0 <- t_new
    } else if (t_step <= nxt) {                                  # one product of a combination stopped
      # dated at the end of supply of the product that stopped, not at the end of the gap
      add(supply_end(t_step), LAB("Switch", "Modification of combination therapy", "one product of the combination stopped (>gap), others continued"),
          R, R[-step_i], NA_integer_, key(R[-step_i]), R[step_i])
      R <- R[-step_i]; R_endx <- R_endx[-step_i]; t0 <- t_step
    } else {                                                     # everything stopped
      res$end_type <- "Discontinuation"; res$end_date <- supply_end(t_disc); break
    }
  }
  res
}

# All persons. Returns list(events = one row per event, courses = one row per person)
classify_all <- function(prep, p = params) {
  P <- make_product_lookup(prep$products); gap <- as.integer(p$grace_days)
  co <- prep$cohort; ids <- co$E_VP_ID
  ep <- prep$ep; ds <- prep$disp
  ei <- split(seq_len(nrow(ep)), factor(ep$E_VP_ID, levels = ids))
  di <- split(seq_len(nrow(ds)), factor(ds$E_VP_ID, levels = ids))
  e_prod <- ep$atc_strength; e_start <- as.integer(ep$ep_start); e_endx <- as.integer(ep$ep_end_excl)
  d_prod <- ds$atc_strength; d_date <- as.integer(ds$rx_date); d_cov <- as.integer(ds$cov_end)
  idx_day <- as.integer(co$index_date); fu_day <- as.integer(co$censor_date)
  res <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    e <- ei[[k]]; d <- di[[k]]
    res[[k]] <- classify_person(e_prod[e], e_start[e], e_endx[e], d_prod[d], d_date[d], d_cov[d],
                                idx_day[k], fu_day[k], gap, P, p$max_events_per_person)
  }
  n <- vapply(res, `[[`, 0L, "n")
  g <- function(f) unlist(lapply(res, `[[`, f), use.names = FALSE)
  events <- tibble(E_VP_ID = rep(ids, n), event_no = sequence(n), event_date = as_date_int(g("date")),
                   category = g("category"), subcategory = g("sub"), flag = g("flag"),
                   from_products = g("from"), to_products = g("to"), n_llt_before = g("n_from"), n_llt_after = g("n_to"),
                   new_drug_dispensings = g("b_disp"), initial_continued = g("a_cont"), initial_stopped = g("a_stop"))
  courses <- tibble(E_VP_ID = ids, index_products = vapply(res, `[[`, "", "index_products"),
                    course_end_type = vapply(res, `[[`, "", "end_type"),
                    course_end_date = as_date_int(vapply(res, function(r) as.numeric(r$end_date), 0)),
                    n_events = n, n_nochange = vapply(res, `[[`, 0L, "n_nochange"),
                    nochange_flag = vapply(res, `[[`, "", "nochange_flag"))
  list(events = events, courses = courses)
}

# Descriptors of each distinct regimen (products joined by " | ")
regimen_descriptors <- function(regs, P) {
  u <- unique(regs[valid_text(regs)])
  if (!length(u)) return(tibble(regimen = character()))
  bind_rows(lapply(u, function(r) {
    pr <- strsplit(r, " | ", fixed = TRUE)[[1]]; ri <- reg_info(pr, P)
    st <- ri$ingr[startsWith(ri$ingr, STATIN_PREFIX)]
    st_mg <- if (length(st) == 1L) unname(ri$mg[st]) else NA_real_
    tibble(regimen = r, n_llt = ri$n, ingredients = paste(ri$ingr, collapse = " + "),
           drug_label = paste(name_of(ri$ingr), collapse = " + "),
           drug_mg_label = paste(paste0(name_of(ri$ingr), ifelse(is.na(ri$mg), "", paste0(" ", format(ri$mg, trim = TRUE), " mg"))), collapse = " + "),
           class_label = paste(ri$cls, collapse = " + "),
           n_statins = length(st), statin = if (length(st) == 1L) st else NA_character_, statin_mg = st_mg,
           intensity_table2 = if (length(st) == 1L) statin_intensity_of(st, st_mg) else NA_character_,
           has_statin = length(st) > 0, has_eze = EZETIMIBE %in% ri$ingr, has_pcsk9_mab = any(PCSK9_MAB %in% ri$ingr),
           has_fibrate = any(startsWith(ri$ingr, "C10AB")), has_gemfibrozil = GEMFIBROZIL %in% ri$ingr,
           any_fdc = ri$n_fdc > 0, n_fdc_llt = ri$n_fdc_llt, nonllt_fdc = ri$nonllt_any,
           rosu_eze_fdc = any(startsWith(pr, ROSU_EZE_FDC)),
           strength_known = !anyNA(ri$mg),
           pathway_label = pathway_label(ri))
  }))
}
# Short regimen names
pathway_label <- function(ri) {
  if (ri$n == 0L) return("No LLT")
  if (ri$n == 1L) {
    i <- ri$ingr
    return(if (startsWith(i, STATIN_PREFIX)) cap1(name_of(i)) else ri$cls)
  }
  cl <- ri$cls; st <- "Statin" %in% cl
  others <- setdiff(cl, "Statin")
  lower1 <- function(x) ifelse(grepl("^PCSK9|^Inclisiran", x), x, paste0(tolower(substr(x, 1, 1)), substring(x, 2)))
  if (st && length(others)) paste("Statin +", paste(lower1(others), collapse = " + ")) else
    if (st) "Two statins" else paste(cl, collapse = " + ")
}


# 7 | EPISODES FROM DISPENSINGS (for the unit tests only) ------------------------
# The study uses AdhereR's episodes (TEs3_episodes). For invented test persons
# the same kind of episodes is built here: one episode per product while the
# days without supply between refills do not exceed the permissible gap;
# leftover supply is carried over; episode end = first day without supply.
make_episodes <- function(d, gap) {
  d <- d[order(d$E_VP_ID, d$atc_strength, d$rx_date), ]
  key <- paste(d$E_VP_ID, d$atc_strength)
  cov <- as.integer(carryover_end(key, d$rx_date, d$supply_end))
  n <- nrow(d); s <- as.integer(d$rx_date); newg <- c(TRUE, key[-1] != key[-n])
  epi <- integer(n); e <- 0L; last <- NA_integer_
  for (i in seq_len(n)) {
    if (newg[i] || s[i] - (last + 1L) > gap) e <- e + 1L
    epi[i] <- e; last <- if (newg[i] || s[i] - (last + 1L) > gap) cov[i] else max(last, cov[i])
  }
  tibble(E_VP_ID = d$E_VP_ID, ATC_strength = d$atc_strength, epi = epi, s = s, cov = cov) %>%
    group_by(E_VP_ID, ATC_strength, epi) %>%
    summarise(episode.start = as_date_int(min(s)), episode.end = as_date_int(max(cov) + 1L), .groups = "drop") %>%
    group_by(E_VP_ID, ATC_strength) %>% arrange(episode.start, .by_group = TRUE) %>%
    mutate(episode.ID = row_number(), end.episode.gap.days = as.integer(lead(episode.start) - episode.end)) %>%
    ungroup() %>% select(E_VP_ID, ATC_strength, episode.ID, episode.start, end.episode.gap.days, episode.end)
}


# 8 | FROM INPUT TABLES TO ONE ROW PER PERSON --------------------------------------
# Wrapped in a function so that SA1 reruns exactly the same steps with the
# 90-day episode file.
build_patients <- function(prep, cls, p = params) {
  P <- make_product_lookup(prep$products)
  ev <- cls$events
  first <- ev %>% filter(event_no == 1L) %>%
    transmute(E_VP_ID, first_date = event_date, first_category = category, first_sub = subcategory,
              first_flag = flag, first_from = from_products, first_to = to_products, n0 = n_llt_before, n1 = n_llt_after,
              new_drug_dispensings, initial_continued, initial_stopped)
  cnt <- ev %>% group_by(E_VP_ID) %>% summarise(n_switch = sum(category == "Switch"), n_addon = sum(category == "Add-on"),
                                                n_unknown = sum(category == "Unknown"), .groups = "drop")
  desc <- regimen_descriptors(c(cls$courses$index_products, first$first_to), P)
  idx_d <- desc %>% rename_with(~ paste0("idx_", .x), -regimen) %>% rename(index_products = regimen)
  new_d <- desc %>% rename_with(~ paste0("new_", .x), -regimen) %>% rename(first_to = regimen)
  x <- prep$cohort %>% left_join(cls$courses, by = "E_VP_ID") %>% left_join(first, by = "E_VP_ID") %>%
    left_join(cnt, by = "E_VP_ID") %>% left_join(idx_d, by = "index_products") %>% left_join(new_d, by = "first_to") %>%
    mutate(across(c(n_switch, n_addon, n_unknown), ~ coalesce(.x, 0L)))
  x %>% mutate(
    outcome = case_when(
      first_category %in% "Unknown" ~ "Unknown change",
      !is.na(first_category) ~ first_category,
      course_end_type == "Discontinuation" & course_end_date <= censor_date ~ "Discontinuation",
      reason_std == "Death or emigration" ~ "Death or emigration",
      reason_std == "Change of insurer" ~ "Change of insurer",
      reason_std == "Completed 3-year follow-up" ~ "Continued to end of follow-up",
      TRUE ~ "Censored: reason not recognised"),
    outcome_subcategory = if_else(outcome %in% c("Switch", "Add-on", "Unknown change"), first_sub, outcome),
    end_date = case_when(!is.na(first_date) ~ first_date, outcome == "Discontinuation" ~ course_end_date, TRUE ~ censor_date),
    aj_state = factor(if_else(outcome %in% OUTCOME_STATES, outcome, "Censored"), levels = c("Censored", OUTCOME_STATES)),
    any_change = outcome %in% c("Switch", "Add-on", "Unknown change"),
    elapsed_days = as.integer(end_date - index_date),
    followup_days = elapsed_days + 1L,                    # inclusive person-time
    person_years = followup_days / 365.25,
    # observed time of the first treatment course (index -> discontinuation or end of observation)
    course_py = (as.integer(pmin(coalesce(course_end_date, censor_date), censor_date) - index_date) + 1L) / 365.25,
    age_group = cut(AGE, p$age_breaks, right = FALSE, labels = p$age_labels),
    index_year = factor(year(index_date)),
    deductible_cat = factor(case_when(deductible <= 500 ~ "Low (300-500)", deductible <= 1500 ~ "Medium (1,000-1,500)",
                                      deductible > 1500 ~ "High (2,000-2,500)", TRUE ~ "Missing"),
                            levels = c("Low (300-500)", "Medium (1,000-1,500)", "High (2,000-2,500)", "Missing")),
    # statin intensity at index: the dataset's value; the list in Section 2.4 only if absent
    idx_intensity = if_else(idx_has_statin %in% TRUE, coalesce(statin_intensity_data, idx_intensity_table2), NA_character_),
    intensity_source = case_when(!idx_has_statin %in% TRUE ~ NA_character_, !is.na(statin_intensity_data) ~ "dataset",
                                 !is.na(idx_intensity_table2) ~ "Table 2 (script)", TRUE ~ "not classifiable"),
    regimen_cat = factor(case_when(
      idx_n_llt >= 2 & idx_n_fdc_llt > 0 ~ "Fixed-dose combination",
      idx_n_llt >= 2 ~ "Free-dose combination",
      idx_has_statin & idx_intensity %in% "High" ~ "High-intensity statin",
      idx_has_statin & idx_intensity %in% "Moderate" ~ "Moderate-intensity statin",
      idx_has_statin & idx_intensity %in% "Low" ~ "Low-intensity statin",
      idx_has_statin ~ "Statin, intensity not classifiable",
      TRUE ~ idx_class_label),
      levels = c("High-intensity statin", "Moderate-intensity statin", "Low-intensity statin", "Statin, intensity not classifiable",
                 "Fixed-dose combination", "Free-dose combination", "Ezetimibe", "Fibrate", "Bile acid sequestrant",
                 "PCSK9 mAb", "Inclisiran (PCSK9 siRNA)", "Bempedoic acid", "Nicotinic acid derivative")),
    # Intensity after the first switch or add-on.
    # Multiple statin-containing products are not assigned
    # an intensity because the intended daily dose is uncertain.

    n_statin_products_after = vapply(
      strsplit(coalesce(first_to, ""), " | ", fixed = TRUE),
      function(x) {
        x <- x[nzchar(x)]
        as.integer(sum(vapply(
          x,
          function(pr) {
            any(startsWith(P$ingr[[pr]], "C10AA"))
          },
          logical(1)
        )))
      },
      integer(1)
    ),

    new_intensity = if_else(
      outcome %in% c("Switch", "Add-on") &
        n_statin_products_after == 1L,
      new_intensity_table2,
      NA_character_
    ),

    intensity_direction = case_when(
      !outcome %in% c("Switch", "Add-on") ~ NA_character_,
      !idx_has_statin & !new_has_statin ~ "No statin before or after",
      !idx_has_statin ~ "Statin started",
      !new_has_statin ~ "Statin stopped",
      is.na(idx_intensity) | is.na(new_intensity) ~ "Not assessable",
      match(new_intensity, INTENSITY_LEVELS) >
        match(idx_intensity, INTENSITY_LEVELS) ~ "Higher intensity",
      match(new_intensity, INTENSITY_LEVELS) <
        match(idx_intensity, INTENSITY_LEVELS) ~ "Lower intensity",
      TRUE ~ "Same intensity"
    ),
    strength_assessment_incomplete = !idx_strength_known %in% TRUE | grepl("strength not comparable", coalesce(nochange_flag, "")),
    event_day_products = first_to,
    complete_information = !strength_assessment_incomplete & reason_std != "Not recognised" &
      !(intensity_source %in% "not classifiable"))
}

run_first_change_pipeline <- function(cohort_input, disp_input, ep_input, p = params) {
  prep <- standardise_inputs(cohort_input, disp_input, ep_input, p)
  cls <- classify_all(prep, p)
  pts <- build_patients(prep, cls, p)
  # internal consistency checks: stop rather than produce wrong numbers
  with(pts, stopifnot(
    nrow(pts) == nrow(prep$cohort), !anyDuplicated(E_VP_ID),
    all(elapsed_days >= 0), all(end_date <= censor_date),
    all(elapsed_days[any_change | outcome == "Discontinuation"] > 0),
    !anyNA(outcome)))
  stopifnot(all(cls$events$event_date > prep$cohort$index_date[match(cls$events$E_VP_ID, prep$cohort$E_VP_ID)]))
  list(prep = prep, events = cls$events, courses = cls$courses, patients = pts)
}


# 9 | UNIT TESTS ON INVENTED PERSONS (no real persons) ------------------------------
# One test per subcategory and per known pitfall. Each builds a
# dispensing history for one invented person (day 0 = 2020-01-01), makes the
# episodes as AdhereR would, and checks the classification.
test_products <- c(ator10 = "C10AA05_10mg", ator20 = "C10AA05_20mg", ator40 = "C10AA05_40mg",
                   rosu10 = "C10AA07_10mg", rosu20 = "C10AA07_20mg", simv40 = "C10AA01_40mg", prav40 = "C10AA03_40mg",
                   eze10 = "C10AX09_10mg", feno145 = "C10AB05_145mg", beza400 = "C10AB02_400mg", alir150 = "C10AX14_150mg/ml",
                   atez1020 = "C10BA05_20/10mg", atez1040 = "C10BA05_40/10mg", roez1010 = "C10BA06_10/10mg",
                   caduet510 = "C10BX03_10/5mg", caduet1010 = "C10BX03_10/10mg", caduet520 = "C10BX03_20/5mg", caduet1040 = "C10BX03_40/10mg")
mock_run <- function(days, keys, supply = 30, end = 1095, p = params) {
  index <- as.Date("2020-01-01"); supply <- rep_len(supply, length(days))
  d <- tibble(E_VP_ID = "T", rx_date = index + days, atc_strength = unname(test_products[keys]),
              supply_end = index + days + supply - 1L) %>% arrange(atc_strength, rx_date)
  e <- make_episodes(d, p$grace_days)
  d$cov_end <- carryover_end(d$atc_strength, d$rx_date, d$supply_end)
  P <- make_product_lookup(product_table(unname(test_products)))
  r <- classify_person(e$ATC_strength, as.integer(e$episode.start), as.integer(e$episode.end),
                       d$atc_strength, as.integer(d$rx_date), as.integer(d$cov_end),
                       as.integer(index), as.integer(index + end), p$grace_days, P, p$max_events_per_person)
  r$first <- if (r$n) list(outcome = r$category[1], sub = r$sub[1], day = r$date[1] - as.integer(index)) else
    if (r$end_type == "Discontinuation") list(outcome = "Discontinuation", sub = NA_character_, day = r$end_date - as.integer(index)) else
      list(outcome = "No change", sub = NA_character_, day = r$end_date - as.integer(index))
  r
}
n_unit_checks <- 0L
expect <- function(label, r, outcome, sub = NULL, day = NULL) {
  n_unit_checks <<- n_unit_checks + 1L; f <- r$first
  ok <- identical(f$outcome, outcome) && (is.null(sub) || identical(f$sub, sub)) && (is.null(day) || identical(as.integer(f$day), as.integer(day)))
  if (!ok) stop(sprintf("Unit test '%s' failed: got %s / %s / day %s", label, f$outcome, f$sub, f$day), call. = FALSE)
  invisible(r)
}

run_unit_tests <- function(p = params) {
  m <- function(...) mock_run(..., p = p)
  S <- "Switch"; A <- "Add-on"; U <- "Unknown"
  # --- titration and single-drug switches
  expect("up-titration", m(c(0, 30, 60, 90), c("ator20", "ator20", "ator40", "ator40")), S, "Up-titration", 60)
  expect("down-titration", m(c(0, 30, 60, 90), c("ator40", "ator40", "ator20", "ator20")), S, "Down-titration", 60)
  expect("refills, same strength = no change", m(seq(0, 300, 30), rep("ator20", 11), end = 340), "No change", day = 340)
  expect("intraclass switch", m(c(0, 30, 60, 90), c("ator20", "ator20", "rosu10", "rosu10")), S, "Intraclass switch", 60)
  expect("switch during a 100-day supply", m(c(0, 100, 130, 230), c("simv40", "simv40", "ator20", "ator20"), supply = 100), S, "Intraclass switch", 130)
  expect("interclass switch", m(c(0, 30, 60, 158), c("rosu10", "rosu10", "eze10", "eze10"), supply = c(30, 30, 98, 98)), S, "Interclass switch", 60)
  expect("intraclass switch, fibrates", m(c(0, 30, 60, 90), c("feno145", "feno145", "beza400", "beza400")), S, "Intraclass switch", 60)
  # --- formulation and combinations
  expect("FDC -> free combination, same strengths", m(c(0, 90, 180, 180, 270, 270), c("roez1010", "roez1010", "rosu10", "eze10", "rosu10", "eze10"), supply = 90, end = 400),
         S, "Formulation switch", 180)
  expect("free combination -> FDC", m(c(0, 0, 90, 90, 180, 270), c("rosu10", "eze10", "rosu10", "eze10", "roez1010", "roez1010"), supply = 90, end = 400),
         S, "Formulation switch", 180)
  expect("combination, strength of one drug changed", m(c(0, 0, 30, 30, 60, 60, 90, 90), c("rosu10", "eze10", "rosu10", "eze10", "rosu20", "eze10", "rosu20", "eze10")),
         S, "Modification of combination therapy", 60)
  expect("combination, ezetimibe stopped (step-down)", m(c(0, 0, seq(30, 150, 30)), c("rosu10", "eze10", rep("rosu10", 5))), S, "Modification of combination therapy", 30)
  expect("combination stopped completely", m(c(0, 0, 30, 30), c("rosu10", "eze10", "rosu10", "eze10")), "Discontinuation", day = 60)
  expect("switch to free-dose combination", m(c(0, 30, 60, 60, 90, 90), c("ator20", "ator20", "rosu10", "eze10", "rosu10", "eze10")), S, "Switch to free-dose combination", 60)
  expect("switch to FDC (statin strength changed)", m(c(0, 30, 60, 90), c("ator20", "ator20", "atez1040", "atez1040")), S, "Switch to fixed-dose combination (FDC)", 60)
  expect("add-on of LLT as FDC (same strength)", m(c(0, 30, 60, 90), c("ator20", "ator20", "atez1020", "atez1020")), A, "Add-on of LLT as FDC", 60)
  expect("switch to FDC with non-LLT", m(c(0, 30, 60, 90), c("ator20", "ator20", "caduet1040", "caduet1040")), S, "Switch involving FDC with non-LLTs", 60)
  expect("add-on of non-LLT as FDC", m(c(0, 30, 60, 90), c("ator20", "ator20", "caduet520", "caduet520")), A, "Add-on of non-LLT as FDC", 60)
  expect("switch to mixed combination", m(c(0, 30, 60, 60, 90, 90), c("ator20", "ator20", "atez1040", "feno145", "atez1040", "feno145")), S, "Switch to mixed combination therapy", 60)
  expect("mixed: FDC added to a continued fibrate", m(c(0, 30, 30, 60, 60, 90), c("feno145", "feno145", "atez1020", "feno145", "atez1020", "feno145")), S, "Switch to mixed combination therapy", 30)
  # --- add-ons
  expect("add-on as free-dose combination", m(c(0, 30, 45, 60, 75, 90), c("ator40", "ator40", "eze10", "ator40", "eze10", "ator40")), A, "Add-on as free-dose combination", 45)
  expect("add-on although A refilled late (100-day packs)", m(c(0, 30, 128, 130, 230), c("ator40", "eze10", "eze10", "ator40", "eze10"), supply = c(100, 98, 98, 100, 98)),
         A, "Add-on as free-dose combination", 30)
  expect("combination only if started the same day", m(c(0, 30, 30, 60, 60), c("ator20", "ator20", "eze10", "ator20", "eze10")), A, "Add-on as free-dose combination", 30)
  expect("FDC picked up with the free products on the switch day, not again = formulation",
         m(c(0, 85, 175, 175, 175, 268, 270), c("roez1010", "roez1010", "roez1010", "rosu10", "eze10", "eze10", "rosu10"), supply = 90),
         S, "Formulation switch", 175)
  expect("A picked up with B on day t and later again = add-on", m(c(0, 30, 30, 60, 60, 90), c("ator20", "ator20", "eze10", "ator20", "eze10", "ator20")),
         A, "Add-on as free-dose combination", 30)
  expect("B once, A continued = add-on", m(c(0, 30, 45, 60, 90, 120), c("ator20", "ator20", "eze10", "ator20", "ator20", "ator20")), A, "Add-on as free-dose combination", 45)
  # --- unknown
  expect("unclear continuation", m(c(0, 30, 45), c("ator20", "ator20", "eze10")), U, "Unclear treatment continuation", 45)
  expect("unclear continuation (titration once)", m(c(0, 30, 45), c("ator20", "ator20", "ator40")), U, "Unclear treatment continuation", 45)
  expect("B once after A ran out = switch", m(c(0, 50), c("ator20", "eze10")), S, "Interclass switch", 50)
  expect("insufficient follow-up", m(c(0, 50), c("rosu10", "ator10"), supply = c(100, 30), end = 80), U, "Insufficient follow-up", 50)
  # --- decision rules for special cases
  r <- expect("second statin while the first continues", m(c(0, 30, 30, 60, 60, 90), c("ator20", "ator20", "rosu10", "ator20", "rosu10", "ator20")), S, "Intraclass switch", 30)
  stopifnot(nzchar(r$flag[1]))
  r <- expect("amlodipine strength only = no change", m(c(0, 30, 60, 90, 120), c("caduet510", "caduet510", "caduet1010", "caduet1010", "caduet1010"), end = 200), "No change", day = 200)
  stopifnot(r$n_nochange == 1L)
  expect("FDC with non-LLT -> same statin alone", m(c(0, 30, 60, 90), c("caduet510", "caduet510", "ator10", "ator10")), S, "Switch involving FDC with non-LLTs", 60)
  # --- discontinuation and the permissible gap
  expect("discontinuation (supply to day 59)", m(c(0, 30), c("simv40", "simv40")), "Discontinuation", day = 60)
  expect("gap first, then new drug", m(c(0, 150, 180), c("ator20", "rosu10", "rosu10")), "Discontinuation", day = 30)
  expect("refill exactly 60 days without supply later = no gap", m(c(0, 90, 120), c("ator20", "ator20", "ator20"), end = 140), "No change", day = 140)
  expect("gap of 80 days: discontinuation with 60", m(c(0, 110, 140), c("ator20", "ator20", "ator20"), end = 200), "Discontinuation", day = 30)
  expect("gap of 80 days: no discontinuation with 90 (SA1)", mock_run(c(0, 110, 140), c("ator20", "ator20", "ator20"), end = 200, p = modifyList(p, list(grace_days = 90L))),
         "No change", day = 200)
  # --- the first treatment course: changes after the first one
  r <- m(c(0, 30, 60, 90, 120, 120, 150, 150, 180, 180), c("ator20", "ator20", "ator40", "ator40", "ator40", "eze10", "ator40", "eze10", "ator40", "eze10"))
  stopifnot(identical(r$category, c("Switch", "Add-on")), identical(r$sub, c("Up-titration", "Add-on as free-dose combination")),
            r$end_type == "Discontinuation", r$end_date - as.integer(as.Date("2020-01-01")) == 210L)
  n_unit_checks <<- n_unit_checks + 1L
  # --- reading ATC_strength and statin intensity
  pt <- product_table(c("C10BA05_40/10mg", "C10BX03_10/5mg", "C10BA06_5/10mg", "C10AC01_4g", "C10BX11_20/10/5mg", "C10AA05_20mg", "C10AX06_1000mg"))
  g <- function(a) pt$mg[[match(a, pt$atc_strength)]]
  same_mg <- function(a, b) length(a) == length(b) && setequal(names(a), names(b)) && all(a[names(b)] == b)
  stopifnot(same_mg(g("C10BA05_40/10mg"), c(C10AA05 = 40, C10AX09 = 10)), same_mg(g("C10BX03_10/5mg"), c(C10AA05 = 10)),
            same_mg(g("C10BA06_5/10mg"), c(C10AA07 = 5, C10AX09 = 10)), same_mg(g("C10AC01_4g"), c(C10AC01 = 4000)),
            same_mg(g("C10BX11_20/10/5mg"), c(C10AA05 = 20)), same_mg(g("C10AA05_20mg"), c(C10AA05 = 20)),
            pt$n_llt[pt$atc_strength == "C10AX06_1000mg"] == 0L, pt$nonllt[pt$atc_strength == "C10BX03_10/5mg"],
            identical(statin_intensity_of(c("C10AA05", "C10AA01", "C10AA01", "C10AA04", "C10AA03"), c(40, 80, 10, 80, 20)),
                      c("High", "Moderate", "Low", "Moderate", "Low")),
            identical(intensity_norm(c("high", "Moderate intensity", "LOW", NA)), c("High", "Moderate", "Low", NA)))
  e <- carryover_end(rep("T", 3), as.Date("2020-01-01") + c(0, 20, 40), as.Date("2020-01-01") + c(29, 49, 69))
  stopifnot(identical(as.integer(e - as.Date("2020-01-01")), c(29L, 59L, 89L)))
  message("Unit tests passed (", n_unit_checks, " classification cases + ATC_strength, intensity and carry-over checks).")
  invisible(TRUE)
}
if (isTRUE(params$run_unit_tests)) run_unit_tests(params)


# 10 | MAIN ANALYSIS ------------------------------------------------------

# 10.0 Run the pipeline on the study data --------------------------------------
for (obj in c("final_analysis_cohort", "cleaned_final_c10_drugs_see", "TEs3_episodes"))
  if (!exists(obj)) stop("Load ", obj, " first (see the header: INPUTS).")
main <- run_first_change_pipeline(final_analysis_cohort, cleaned_final_c10_drugs_see, TEs3_episodes, p = params)
prep <- main$prep
prep$rx <- prep$disp                        # dispensing table as used by the manual-review scripts
patients <- main$patients                   # patient-level: inspect privately, never export
changes <- main$events                      # one row per event of the first treatment course (private)
column_map <- prep$column_map
message("COLUMN MAP (dataset / variable -> column used):\n",
        paste(sprintf("  %-6s %-32s %s", column_map$dataset, column_map$variable, coalesce(column_map$column, "(not found)")), collapse = "\n"))
message(paste(prep$notes, collapse = "\n"))
# Persons to look at before interpreting results: unknown changes, and changes
# that needed a decision rule for a special situation (flag)
review_cases <- patients %>%
  filter(outcome == "Unknown change" | (any_change & nzchar(coalesce(first_flag, ""))) | strength_assessment_incomplete) %>%
  select(E_VP_ID, sex, outcome, outcome_subcategory, first_flag, first_date, index_products, event_day_products,
         initial_continued, initial_stopped, new_drug_dispensings, nochange_flag)

SEXES <- c("Women", "Men")
two_sexes <- function(x) x %>% filter(sex %in% SEXES) %>% mutate(sex = factor(as.character(sex), levels = SEXES))
COMORB_LABELS <- setNames(comorbidity_spec$label, comorbidity_spec$key)
VAR_LABELS <- c(AGE = "Age (years)", age_group = "Age group (years)", index_year = "Index year", canton = "Canton",
                deductible_cat = "Deductible (CHF)", insurance_model = "Insurance model", regimen_cat = "LLT at initiation",
                idx_intensity = "Statin intensity at initiation (statin starters)")

# 10.1 Baseline characteristics (Table 1) ------------------------------------
# Age: median [IQR], missing. Categorical: n (%) incl. Missing.
# SMD = standardised difference women vs men for categorical variables (age: by age group).
# Comorbidities: main definition (cm_) or SA3 definition (cm3_).
make_table1 <- function(x, cm_prefix = "cm_", p = params) {
  cm <- paste0(cm_prefix, comorbidity_spec$key)
  yn <- function(v) factor(ifelse(is.na(v), "Missing", ifelse(v, "Yes", "No")), levels = c("Yes", "No", "Missing"))
  x <- x %>% mutate(across(any_of(cm), yn))
  cat_vars <- c("age_group", "index_year", "canton", "deductible_cat", "insurance_model", "regimen_cat", "idx_intensity", cm)
  cat_vars <- cat_vars[cat_vars %in% names(x)]
  cat_vars <- cat_vars[vapply(cat_vars, function(v) !all(is.na(x[[v]])) && !all(as.character(x[[v]]) %in% "Missing"), logical(1))]
  groups <- list(Overall = x, Women = filter(x, sex == "Women"), Men = filter(x, sex == "Men"))
  num <- bind_rows(lapply(names(groups), function(gn) { z <- groups[[gn]]$AGE; tibble(
    characteristic = "AGE", level = c("Median [IQR]", "Missing"), group = gn, N = length(z), n = c(NA, sum(is.na(z))),
    value1 = c(q_or_na(z, .5), NA), value2 = c(q_or_na(z, .25), NA), value3 = c(q_or_na(z, .75), NA),
    smd = NA_real_, smd_low = NA_real_, smd_high = NA_real_) }))
  one_cat <- function(v, data, label_suffix = "") {
    gr <- list(Overall = data, Women = filter(data, sex == "Women"), Men = filter(data, sex == "Men"))
    if (v == "idx_intensity") gr <- lapply(gr, function(g) filter(g, idx_has_statin %in% TRUE))
    lv <- if (is.factor(data[[v]])) union(levels(data[[v]]), "Missing") else sort(unique(coalesce(as.character(data[[v]]), "Missing")))
    bind_rows(lapply(names(gr), function(gn) {
      z <- coalesce(as.character(gr[[gn]][[v]]), "Missing")
      tibble(characteristic = paste0(v, label_suffix), level = lv, group = gn, N = length(z), n = vapply(lv, function(l) sum(z == l), 0L))
    })) %>% filter(!(level == "Missing" & ave(n, characteristic, level, FUN = sum) == 0)) %>%
      group_by(level) %>%
      mutate(smd = { pw <- n[group == "Women"] / N[group == "Women"]; pm <- n[group == "Men"] / N[group == "Men"]
      if (length(pw) && length(pm)) smd_binary(pw, pm) else NA_real_ },
      smd_low  = if (any(group == "Women") && any(group == "Men")) smd_ci(smd, N[group == "Women"][1], N[group == "Men"][1], -1) else NA_real_,
      smd_high = if (any(group == "Women") && any(group == "Men")) smd_ci(smd, N[group == "Women"][1], N[group == "Men"][1], +1) else NA_real_) %>% ungroup()
  }
  cat <- bind_rows(lapply(cat_vars, function(v) one_cat(v, x)))
  long <- bind_rows(num, cat %>% mutate(value1 = 100 * n / N)) %>%
    group_by(characteristic, level) %>% filter(!(all(n %in% 0L) & !level %in% c("Yes", "No"))) %>% ungroup() %>%
    mutate(label = label_of(characteristic), .after = characteristic)
  list(long = long, formatted = format_table1(long))
}
label_of <- function(v) {
  key <- sub("^cm3?_", "", v)
  lab <- dplyr::coalesce(unname(VAR_LABELS[v]), ifelse(grepl("^cm3?_", v), unname(COMORB_LABELS[key]), NA_character_), v)
  paste0(lab, ifelse(grepl("^cm3_", v), " [SA3 definition]", ""))
}
format_table1 <- function(long) {

  sup <- if ("suppressed_small_cell" %in% names(long)) {
    long$suppressed_small_cell
  } else {
    rep(FALSE, nrow(long))
  }

  long %>%
    mutate(
      cell = case_when(
        sup ~ "suppressed",

        level == "Median [IQR]" ~
          sprintf("%.0f [%.0f–%.0f]",
                  value1, value2, value3),

        TRUE ~ format_n_pct_ci(n, N)
      )
    ) %>%
    select(characteristic, label, level, group, cell, smd, any_of(c("smd_low", "smd_high"))) %>%
    pivot_wider(
      names_from = group,
      values_from = cell
    ) %>%
    mutate(smd_95ci = if (all(c("smd_low", "smd_high") %in% names(.)))
      ifelse(is.na(smd), NA_character_, sprintf("%.3f (%.3f to %.3f)", smd, smd_low, smd_high))
      else NA_character_) %>%
    select(-any_of(c("smd_low", "smd_high"))) %>%
    relocate(smd, smd_95ci, .after = last_col()) %>%
    mutate(smd = round(smd, 3))
}
# 10.2 Flowchart and follow-up ----------------------------------------------------
flowchart_table <- function(x, prep) {
  by_sex <- function(z, step) z %>% count(sex) %>% complete(sex = factor(c(SEXES, "Unknown/other"), levels = levels(x$sex)), fill = list(n = 0L)) %>%
    pivot_wider(names_from = sex, values_from = n) %>% mutate(step = step, .before = 1)
  start <- final_analysis_cohort_sex_counts(prep)
  bind_rows(
    start,
    tibble(step = prep$flow$step[grepl("^Excluded", prep$flow$step)], Total = -prep$flow$n[grepl("^Excluded", prep$flow$step)]),
    by_sex(x, "Analysed (initial regimen found in TEs3_episodes)"),
    bind_rows(lapply(c(OUTCOME_LEVELS, "Censored: reason not recognised"), function(o) if (any(x$outcome == o)) by_sex(x %>% filter(outcome == o), paste("First outcome:", o)))),
    bind_rows(lapply(c("Change of insurer", "Death or emigration"), function(r) by_sex(x %>% filter(reason_std == r), paste("Left the cohort within 3 years:", tolower(r)))))) %>%
    mutate(Total = coalesce(Total, rowSums(across(any_of(c(SEXES, "Unknown/other"))), na.rm = TRUE)))
}
final_analysis_cohort_sex_counts <- function(prep) {
  s <- sex_label(final_analysis_cohort[[prep$column_map$column[prep$column_map$dataset == "cohort" & prep$column_map$variable == "sex"]]])
  tibble(step = "Persons in final_analysis_cohort", Women = sum(s == "Women"), Men = sum(s == "Men"),
         `Unknown/other` = sum(s == "Unknown/other"), Total = length(s))
}
followup_table <- function(x) {

  summarise_followup <- function(d) {

    d %>%
      summarise(
        N = n(),

        # Follow-up until first outcome or censoring
        person_years_first_outcome = sum(person_years),
        median_days_first_outcome = q_or_na(elapsed_days, .5),
        q1_days_first_outcome = q_or_na(elapsed_days, .25),
        q3_days_first_outcome = q_or_na(elapsed_days, .75),

        # Overall observation period
        person_years_observation =
          sum((admin_followup_days + 1) / 365.25),
        median_days_observation =
          q_or_na(admin_followup_days, .5),

        # Cohort retention
        n_completed_3y =
          sum(reason_std == "Completed 3-year follow-up"),
        n_left_change_of_insurer =
          sum(reason_std == "Change of insurer"),
        n_left_death_emigration =
          sum(reason_std == "Death or emigration"),

        # Time to change of insurer
        median_days_insurer = q_or_na(
          admin_followup_days[
            reason_std == "Change of insurer"], .5),
        q1_days_insurer = q_or_na(
          admin_followup_days[
            reason_std == "Change of insurer"], .25),
        q3_days_insurer = q_or_na(
          admin_followup_days[
            reason_std == "Change of insurer"], .75),

        # Time to death or emigration
        median_days_death_emigration = q_or_na(
          admin_followup_days[
            reason_std == "Death or emigration"], .5),
        q1_days_death_emigration = q_or_na(
          admin_followup_days[
            reason_std == "Death or emigration"], .25),
        q3_days_death_emigration = q_or_na(
          admin_followup_days[
            reason_std == "Death or emigration"], .75),

        .groups = "drop"
      )
  }

  bind_rows(
    summarise_followup(x) %>%
      mutate(sex = "Overall", .before = 1),

    x %>%
      mutate(sex = as.character(sex)) %>%
      group_by(sex) %>%
      summarise_followup()
  )
}
# 10.3 Persons leaving the cohort ------
# "Leaving" = the 3-year observation window ended early: change of insurer, or
# death or emigration. Their baseline characteristics are compared with those
# of the persons who remained for 3 years, separately for women and men
# (SMD = left vs remained; size of the difference, not a test).
LEAVE_LEVELS <- c("Remained (3 years)", "Left: change of insurer", "Left: death or emigration", "Other end of observation")
leaving_group <- function(x) factor(case_when(x$reason_std == "Change of insurer" ~ LEAVE_LEVELS[2],
                                              x$reason_std == "Death or emigration" ~ LEAVE_LEVELS[3],
                                              x$reason_std == "Completed 3-year follow-up" ~ LEAVE_LEVELS[1],
                                              TRUE ~ LEAVE_LEVELS[4]), levels = LEAVE_LEVELS)
leaving_table <- function(x) {
  x <- x %>% filter(sex %in% SEXES) %>% mutate(leave = leaving_group(.), sex = factor(as.character(sex), levels = SEXES))
  yn <- function(v) factor(ifelse(is.na(v), "Missing", ifelse(v, "Yes", "No")), levels = c("Yes", "No", "Missing"))
  cm <- paste0("cm_", comorbidity_spec$key)
  x <- x %>% mutate(across(all_of(cm), yn))
  vars <- c("age_group", cm, "deductible_cat", "insurance_model", "regimen_cat", "index_year")
  vars <- vars[vars %in% names(x) & vapply(vars, function(v) v %in% names(x) && !all(is.na(x[[v]])), logical(1))]
  cat <- bind_rows(lapply(vars, function(v) {
    lv <- if (is.factor(x[[v]])) union(levels(x[[v]]), "Missing") else sort(unique(coalesce(as.character(x[[v]]), "Missing")))
    x %>% mutate(level = factor(coalesce(as.character(.data[[v]]), "Missing"), levels = lv)) %>%
      count(sex, leave, level, .drop = FALSE) %>% group_by(sex, leave) %>% mutate(N = sum(n)) %>% ungroup() %>%
      mutate(characteristic = v, level = as.character(level))
  })) %>% filter(!(level == "Missing" & ave(n, characteristic, level, FUN = sum) == 0)) %>%
    mutate(pct = ifelse(N > 0, 100 * n / N, NA_real_))
  ref <- cat %>% filter(leave == LEAVE_LEVELS[1]) %>% select(sex, characteristic, level, pct_ref = pct, N_ref = N)
  cat <- cat %>% left_join(ref, by = c("sex", "characteristic", "level")) %>%
    mutate(smd_vs_remained = ifelse(leave == LEAVE_LEVELS[1], NA_real_, smd_binary(pct / 100, pct_ref / 100)),
           smd_vs_remained_low  = smd_ci(smd_vs_remained, N, N_ref, -1),
           smd_vs_remained_high = smd_ci(smd_vs_remained, N, N_ref, +1)) %>% select(-pct_ref, -N_ref)
  age <- x %>% group_by(sex, leave) %>% summarise(N = n(), median = q_or_na(AGE, .5), q1 = q_or_na(AGE, .25),
                                                  q3 = q_or_na(AGE, .75), .groups = "drop") %>%
    mutate(characteristic = "AGE", level = "Median [IQR]")
  timing <- x %>% filter(leave != LEAVE_LEVELS[1]) %>% group_by(sex, leave) %>%
    summarise(N = n(), median_days_to_leaving = q_or_na(admin_followup_days, .5), q1 = q_or_na(admin_followup_days, .25),
              q3 = q_or_na(admin_followup_days, .75), .groups = "drop")
  list(categorical = cat %>% mutate(label = label_of(characteristic), .after = characteristic), age = age, timing = timing)
}

# 10.4 Measures of occurrence (events, person-years, IR) -------
# Cause-specific incidence rate of each FIRST outcome = persons with that first
# outcome / person-time until the first outcome or censoring.
outcome_flags <- function(x) tibble(
  `Any treatment change` = x$any_change, Switch = x$outcome == "Switch", `Add-on` = x$outcome == "Add-on",
  `Unknown change` = x$outcome == "Unknown change", Discontinuation = x$outcome == "Discontinuation",
  `Death or emigration` = x$outcome == "Death or emigration")
occurrence_by <- function(x, by = character(), flags = outcome_flags(x), p = params) {
  long <- bind_cols(x %>% select(sex, all_of(by), person_years), flags) %>%
    pivot_longer(all_of(names(flags)), names_to = "outcome", values_to = "flag") %>%
    group_by(across(all_of(c(by, "outcome", "sex")))) %>%
    summarise(n_events = sum(flag), N_persons = n(), person_years = sum(person_years), .groups = "drop") %>%
    mutate(outcome = factor(outcome, levels = names(flags)))
  bind_cols(long, poisson_rate_ci(long$n_events, long$person_years, p$rate_per)) %>% arrange(across(all_of(c(by, "outcome", "sex"))))
}
# Direct age standardisation (supplementary; women are older than men). Standard =
# person-time of the whole cohort by age group. CI: Fay & Feuer (1997) gamma method.
age_standardised <- function(x, flags = outcome_flags(x), p = params) {
  z <- bind_cols(x %>% select(sex, age_group, person_years), flags) %>% filter(sex %in% SEXES, !is.na(age_group))
  w <- z %>% group_by(age_group) %>% summarise(py = sum(person_years), .groups = "drop") %>% mutate(w = py / sum(py))
  res <- bind_rows(lapply(names(flags), function(o) {
    z %>% group_by(sex, age_group) %>% summarise(n = sum(.data[[o]]), py = sum(person_years), .groups = "drop") %>%
      inner_join(w %>% select(age_group, w), by = "age_group") %>% group_by(sex) %>%
      summarise(outcome = o, r = sum(ifelse(py > 0, w * n / py, 0)), v = sum(ifelse(py > 0, w^2 * n / py^2, 0)),
                wm = max(ifelse(py > 0, w / py, 0)), n_events = sum(n), .groups = "drop")
  })) %>% mutate(
    dsr = p$rate_per * r,
    dsr_low = p$rate_per * ifelse(r > 0, qgamma(0.025, shape = r^2 / v, scale = v / r), 0),
    dsr_high = p$rate_per * qgamma(0.975, shape = (r + wm)^2 / (v + wm^2), scale = (v + wm^2) / (r + wm)))
  list(rates = res %>% select(outcome, sex, n_events, dsr, dsr_low, dsr_high), standard = w)
}

# 10.5 Cumulative incidence (Aalen-Johansen) and RMTL --------------------------------
# Competing first outcomes: switch, add-on, unknown change, discontinuation,
# death or emigration. Censoring: change of insurer, end of the 3-year window.
# Time scale: inclusive days. Pointwise 95% CI on the log(-log(1 - F)) scale.
fit_cif <- function(z, states) {
  st <- as.character(z$aj_state); st[!st %in% states] <- "Censored"
  used <- intersect(states, unique(st))
  if (!length(used)) return(bind_rows(lapply(states, function(o) tibble(outcome = o, day = c(0, sort(unique(z$followup_days))), cif = 0, se = 0))))
  f <- survfit(Surv(z$followup_days, factor(st, levels = c("Censored", used))) ~ 1)
  ps <- as.matrix(f$pstate); se <- as.matrix(f$std.err)
  bind_rows(lapply(states, function(o) {
    j <- match(o, f$states)
    if (is.na(j)) return(tibble(outcome = o, day = c(0, f$time), cif = 0, se = 0))
    tibble(outcome = o, day = c(0, f$time), cif = c(0, ps[, j]), se = c(0, se[, j]))
  }))
}
add_cif_ci <- function(cf) {
  g <- log(-log(1 - cf$cif)); sg <- cf$se / ((1 - cf$cif) * -log(1 - cf$cif))
  ok <- cf$cif > 0 & cf$cif < 1 & is.finite(sg)
  cf$lower <- ifelse(ok, 1 - exp(-exp(g - 1.96 * sg)), NA_real_); cf$upper <- ifelse(ok, 1 - exp(-exp(g + 1.96 * sg)), NA_real_)
  cf
}
cif_by_sex <- function(x, collapse_changes = FALSE) {
  if (collapse_changes) x$aj_state <- ifelse(x$aj_state %in% c("Switch", "Add-on", "Unknown change"), "Any treatment change", as.character(x$aj_state))
  states <- c(if (collapse_changes) "Any treatment change" else c("Switch", "Add-on", "Unknown change"),
              "Discontinuation", "Death or emigration")
  bind_rows(lapply(split(x, x$sex, drop = TRUE), function(z) {
    cf <- add_cif_ci(fit_cif(z, states))
    cf$n_risk <- vapply(cf$day, function(t) sum(z$followup_days >= t), 0L)
    cf %>% mutate(sex = z$sex[1], .before = 1)
  }))
}
cif_at <- function(cf, x, times = params$landmarks_days, min_risk = params$min_risk_set) {
  cf %>% group_by(sex, outcome) %>% group_modify(~ {
    g <- x[x$sex == .y$sex, ]
    bind_rows(lapply(times, function(t) {
      i <- max(which(.x$day <= t)); nr <- sum(g$followup_days >= t); ok <- nr >= min_risk
      tibble(day = t, n_at_risk = nr, cif = if (ok) .x$cif[i] else NA_real_, se = if (ok) .x$se[i] else NA_real_,
             lower = if (ok) .x$lower[i] else NA_real_, upper = if (ok) .x$upper[i] else NA_real_)
    }))
  }) %>% ungroup()
}
# Restricted mean time lost: area under the CIF up to tau = average number of
# days (of the first 3 years) spent after that first outcome. Per sex only.
rmtl_from_curve <- function(cf, tau) { z <- cf[cf$day < tau, ]; sum(diff(c(z$day, tau)) * z$cif) }
rmtl_table <- function(cf, x, p = params) {
  tau <- p$rmtl_tau_days
  cf %>%
    group_by(sex, outcome) %>%
    summarise(
      rmtl_days = rmtl_from_curve(pick(day, cif), tau),
      .groups = 'drop'
    ) %>%
    left_join(
      x %>% group_by(sex) %>%
        summarise(
          n_at_risk_tau = sum(followup_days >= tau),
          .groups = 'drop'
        ),
      by = 'sex'
    ) %>%
    mutate(
      rmtl_days = ifelse(
        n_at_risk_tau >= p$min_risk_set,
        rmtl_days, NA_real_
      ),
      tau_days = tau
    )
}

# 10.6 Types and patterns of the first change ---------------------------------
change_types <- function(x, p = params) {
  grid <- taxonomy %>% filter(category != "No treatment change") %>%
    mutate(category = ifelse(category == "Unknown", "Unknown change", category)) %>% tidyr::crossing(sex = factor(SEXES, levels = SEXES))
  den <- x %>% filter(sex %in% SEXES) %>% group_by(sex) %>% summarise(py = sum(person_years), .groups = "drop")
  out <- grid %>% left_join(x %>% filter(any_change, sex %in% SEXES) %>% count(sex, category = outcome, subcategory = outcome_subcategory, name = "n_events"),
                            by = c("category", "subcategory", "sex")) %>%
    mutate(n_events = coalesce(n_events, 0L)) %>% left_join(den, by = "sex") %>% rename(person_years = py)
  bind_cols(out, poisson_rate_ci(out$n_events, out$person_years, p$rate_per))
}
time_to_change <- function(x) x %>% filter(any_change | outcome == "Discontinuation", sex %in% SEXES) %>%
  group_by(sex, outcome) %>% summarise(n = n(), median_days = q_or_na(elapsed_days, .5),
                                       q1_days = q_or_na(elapsed_days, .25), q3_days = q_or_na(elapsed_days, .75), .groups = "drop")


regimen_display <- function(x, prefix, intensity) {
  get <- function(k) x[[paste0(prefix, k)]]
  cl <- as.character(get("class_label"))
  st <- get("has_statin") %in% TRUE
  # sub() replacement is scalar; replace per row for differing intensities.
  label <- vapply(seq_along(cl), function(i) if (st[i] && !is.na(cl[i])) sub("Statin", if (is.na(intensity[i])) "Statin (unknown intensity)" else paste0(intensity[i], "-intensity statin"), cl[i], fixed = TRUE) else cl[i], character(1))
  multi <- get("n_llt") >= 2
  label <- case_when(multi & get("n_fdc_llt") > 0 ~ paste0("FDC: ", label), multi ~ paste0("Free-dose: ", label), get("nonllt_fdc") %in% TRUE ~ "FDC: statin + non-LLT agent", TRUE ~ label)
  coalesce(label, "Unknown regimen")
}
# Detailed initial LLT regimen per person. Regimens with fewer than
# params$regimen_min_n persons (counted at initiation and after the first switch or
# add-on) are pooled as "Other FDC", "Other free-dose combination" or "Other regimen".
initial_regimen_detailed <- function(x, p = params) {
  a <- regimen_display(x, "idx_", x$idx_intensity)
  b <- regimen_display(x, "new_", x$new_intensity)[x$outcome %in% c("Switch", "Add-on")]
  counts <- table(c(a, b))
  rare <- names(counts)[counts < p$regimen_min_n]
  ifelse(a %in% rare, ifelse(startsWith(a, "FDC:"), "Other FDC",
                             ifelse(startsWith(a, "Free-dose:"), "Other free-dose combination", "Other regimen")), a)
}

# 10.7 Results of Section 10 ------------------------------------------------------
table1 <- make_table1(patients)
flowchart <- flowchart_table(patients, prep)
followup_summary <- followup_table(patients)
leaving <- leaving_table(patients)
occurrence <- occurrence_by(patients)
occurrence_agestd <- age_standardised(patients)
cif_curves <- bind_rows(cif_by_sex(patients),
                        cif_by_sex(patients, collapse_changes = TRUE) %>% filter(outcome == "Any treatment change"))
cif_landmarks <- cif_at(cif_curves, patients)
rmtl <- rmtl_table(cif_curves, patients)

# Patient-level bootstrap for the RMTL
rmtl_states <- c(
  "Censored", "Switch", "Add-on",
  "Unknown change", "Discontinuation",
  "Death or emigration"
)

rmtl_from_counts <- function(counts, tau = 1095L) {
  risk <- rev(cumsum(rev(rowSums(counts))))
  events <- counts[, -1, drop = FALSE]
  event_probability <- rowSums(events) / pmax(risk, 1)
  survival_before <- c(1, head(cumprod(1 - event_probability), -1))
  weights <- survival_before / pmax(risk, 1)
  integration_time <- pmax(tau - seq_len(nrow(counts)), 0)
  estimates <- colSums(events * weights * integration_time)
  any_change <- sum(estimates[c('Switch', 'Add-on', 'Unknown change')])
  c(
    estimates,
    'Any treatment change' = any_change,
    'Treatment change or discontinuation' =
      any_change + estimates[['Discontinuation']]
  )
}

bootstrap_rmtl_patients <- function(z, B, tau) {
  n <- nrow(z)
  K <- length(rmtl_states)
  D <- max(z$followup_days)
  state_index <- match(as.character(z$aj_state), rmtl_states)
  stopifnot(all(!is.na(state_index)))
  cell <- (state_index - 1L) * D + z$followup_days
  original_counts <- table(
    factor(z$followup_days, levels = seq_len(D)),
    factor(z$aj_state, levels = rmtl_states)
  )
  point <- rmtl_from_counts(original_counts, tau)
  results <- matrix(NA_real_, length(point), B)
  for (b in seq_len(B)) {
    sampled <- sample.int(n, n, replace = TRUE)
    boot_counts <- matrix(
      tabulate(cell[sampled], nbins = D * K),
      nrow = D, ncol = K,
      dimnames = list(NULL, rmtl_states)
    )
    results[, b] <- rmtl_from_counts(boot_counts, tau)
  }
  rownames(results) <- names(point)
  list(point = point, bootstrap = results)
}

# Fixed seed and patient-level resampling within each sex
set.seed(20261213)
rmtl_patient_boot <- lapply(
  split(patients, patients$sex, drop = TRUE),
  bootstrap_rmtl_patients,
  B = params$rmtl_bootstrap_B,
  tau = params$rmtl_tau_days
)

# Bootstrap percentile confidence intervals
rmtl_boot_ci <- bind_rows(lapply(names(rmtl_patient_boot), function(s) {
  z <- rmtl_patient_boot[[s]]
  tibble(
    sex = s,
    outcome = rownames(z$bootstrap),
    rmtl_low = apply(z$bootstrap, 1, quantile, probs = 0.025),
    rmtl_high = apply(z$bootstrap, 1, quantile, probs = 0.975)
  )
}))

# Add CIs to the original RMTL estimates
rmtl <- rmtl %>%
  left_join(rmtl_boot_ci, by = c('sex', 'outcome')) %>%
  mutate(
    rmtl_low = ifelse(n_at_risk_tau >= params$min_risk_set, rmtl_low, NA_real_),
    rmtl_high = ifelse(n_at_risk_tau >= params$min_risk_set, rmtl_high, NA_real_),
    bootstrap_B = params$rmtl_bootstrap_B
  )

# Add combined outcome (Any treatment change
# is already included in the original RMTL table)
rmtl_combined <- bind_rows(lapply(names(rmtl_patient_boot), function(s) {
  z <- rmtl_patient_boot[[s]]
  outcome <- 'Treatment change or discontinuation'
  risk_n <- sum(
    patients$sex == s &
      patients$followup_days >= params$rmtl_tau_days
  )
  lower <- quantile(z$bootstrap[outcome, ], 0.025)
  upper <- quantile(z$bootstrap[outcome, ], 0.975)
  eligible <- risk_n >= params$min_risk_set
  tibble(
    sex = s,
    outcome = outcome,
    rmtl_days = if (eligible) as.numeric(z$point[outcome]) else NA_real_,
    rmtl_low = if (eligible) as.numeric(lower) else NA_real_,
    rmtl_high = if (eligible) as.numeric(upper) else NA_real_,
    n_at_risk_tau = risk_n,
    tau_days = params$rmtl_tau_days,
    bootstrap_B = params$rmtl_bootstrap_B
  )
}))

rmtl <- bind_rows(rmtl, rmtl_combined)

change_types_tbl <- change_types(patients)
time_to_change_tbl <- time_to_change(patients)


# 11 | PRESCRIBING QUALITY INDICATORS: 13 PQIs
# Dose = recorded product strength, not verified daily dose. Low dose (PQI 3) = lowest available dose of each statin.
pqi_catalogue <- tribble(
  ~id, ~indicator, ~denominator, ~numerator,
  "PQI 1a", "High-intensity statin initiation in ASCVD (18–65 years)", "Statin initiators aged 18–65 with ASCVD", "High-intensity statin",
  "PQI 1b", "High-intensity statin initiation in ASCVD (>65 years)", "Statin initiators aged >65 with ASCVD", "High-intensity statin",
  "PQI 2a", "High-intensity statin initiation in diabetes with ASCVD", "Statin initiators with diabetes and ASCVD", "High-intensity statin",
  "PQI 2b", "High-intensity statin initiation in diabetes with CVD, including hypertension, without ASCVD", "Statin initiators with diabetes and CVD, including hypertension, without ASCVD", "High-intensity statin",
  "PQI 3", "Low-dose statin initiation in solid organ transplantation", "Statin initiators with solid organ transplantation", "Statin at the lowest available dose (mg: simvastatin 10, atorvastatin 10, pravastatin 20, fluvastatin 20, rosuvastatin 5, pitavastatin 1) or lower",
  "PQI 4", "Guideline-preferred statin initiation in HIV", "Statin initiators with HIV", "Pravastatin, fluvastatin, rosuvastatin or pitavastatin",
  "PQI 5", "Statin-gemfibrozil combination at initiation or first switch/add-on (lower is better)", "Patients with concurrent statin and fibrate at initiation or first classified switch/add-on", "Concurrent statin and gemfibrozil at either eligible occasion; once per person",
  "PQI 6", "Simvastatin 80 mg initiation (lower is better)", "Statin initiators", "Recorded simvastatin 80 mg strength",
  "PQI 7", "High-intensity statin initiation in patients with neither ASCVD nor diabetes", "LLT initiators without ASCVD or diabetes", "High-intensity statin",
  "PQI 8", "Statin initiation, with or without ezetimibe, in advanced renal disease", "LLT initiators with advanced renal disease", "Exactly one statin, alone or with ezetimibe, and no other LLT",
  "PQI 9", "High-intensity statin initiation in advanced renal disease", "LLT initiators with advanced renal disease", "High-intensity statin",
  "PQI 10", "Non-statin LLT initiation in HIV", "LLT initiators with HIV", "No statin at initiation",
  "PQI 11", "Statin initiation in patients aged >75 years without ASCVD", "LLT initiators aged >75 without ASCVD", "Any statin"
) %>% mutate(denominator=paste("Adults:",denominator), Exclusions=if_else(id %in% c("PQI 1a","PQI 1b","PQI 2a","PQI 2b","PQI 7","PQI 11"),"Solid organ transplantation; HIV; advanced renal disease","None additional"))
is_low_dose_statin <- function(atc,mg) {
  limits <- c(C10AA01=10,C10AA03=20,C10AA04=20,C10AA05=10,C10AA07=5,C10AA08=1)
  lim <- unname(limits[as.character(atc)])
  ifelse(is.na(lim)|is.na(mg)|mg<=0,NA,mg<=lim)
}
pqi_person_level <- function(x, cm_prefix="cm_") {
  cm <- function(k) coalesce(x[[paste0(cm_prefix,k)]],FALSE)
  adult <- !is.na(x$AGE) & x$AGE>=18
  st <- x$idx_has_statin %in% TRUE
  # NA = statin with unclassified intensity: counted as missing, not as "not met"
  high <- if_else(st, as.character(x$idx_intensity)=="High", FALSE)
  ascvd <- cm("ASCVD"); dm <- cm("diabetes"); renal <- cm("renal")
  sot <- cm("transplant"); hiv <- cm("HIV"); cvd <- cm("CVD")
  special <- sot | hiv | renal   # groups in which the condition itself affects statin choice or dose
  eligible <- adult & st & !special
  first_change <- x$outcome %in% c("Switch","Add-on")
  comb <- (st & x$idx_has_fibrate %in% TRUE) | (first_change & x$new_has_statin %in% TRUE & x$new_has_fibrate %in% TRUE)
  gem <- (st & x$idx_has_gemfibrozil %in% TRUE) | (first_change & x$new_has_statin %in% TRUE & x$new_has_gemfibrozil %in% TRUE)
  d <- list(
    "PQI 1a"=list(den=eligible & ascvd & x$AGE<=65,num=high),
    "PQI 1b"=list(den=eligible & ascvd & x$AGE>65,num=high),
    "PQI 2a"=list(den=eligible & dm & ascvd,num=high),
    "PQI 2b"=list(den=eligible & dm & cvd & !ascvd,num=high),
    "PQI 3"=list(den=adult & sot & st,num=is_low_dose_statin(x$idx_statin,x$idx_statin_mg)),
    "PQI 4"=list(den=adult & hiv & st,num=x$idx_statin %in% HIV_PREFERRED_STATINS),
    "PQI 5"=list(den=adult & comb,num=gem),
    "PQI 6"=list(den=adult & st,num=x$idx_statin %in% SIMVASTATIN & x$idx_statin_mg %in% 80),
    "PQI 7"=list(den=adult & !ascvd & !dm & !special,num=high),
    "PQI 8"=list(den=adult & renal,num=st & x$idx_n_statins %in% 1L & (x$idx_n_llt %in% 1L | (x$idx_has_eze %in% TRUE & x$idx_n_llt %in% 2L))),
    "PQI 9"=list(den=adult & renal,num=high),
    "PQI 10"=list(den=adult & hiv,num=!st),
    "PQI 11"=list(den=adult & x$AGE>75 & !ascvd & !special,num=st))
  bind_rows(lapply(names(d),function(k) tibble(id=k,E_VP_ID=x$E_VP_ID,sex=as.character(x$sex),in_den=d[[k]]$den,num=d[[k]]$den & d[[k]]$num)))
}
summarise_pqi <- function(pl) {
  z <- bind_rows(pl,mutate(pl,sex="All")) %>% group_by(id,sex) %>%
    summarise(N_denominator=sum(in_den,na.rm=TRUE),n_numerator=sum(num,na.rm=TRUE),n_missing=sum(in_den & is.na(num),na.rm=TRUE),.groups="drop") %>%
    mutate(N_evaluable=N_denominator-n_missing)
  bind_cols(z,wilson_ci(z$n_numerator,z$N_evaluable)) %>% left_join(pqi_catalogue,by="id") %>%
    mutate(id=factor(id,levels=pqi_catalogue$id),sex=factor(sex,levels=c("Women","Men","All"))) %>% arrange(id,sex)
}
pqi_persons_main <- pqi_person_level(patients)
pqi_results_main <- summarise_pqi(pqi_persons_main)
pqi_results <- pqi_results_main
sa3_available <- all(vapply(comorbidity_spec$key, function(k) any(!is.na(patients[[paste0("cm3_", k)]])), logical(1)))


# 12 | SENSITIVITY ANALYSES ----------------------------------------------
#   SA1  TEs3_episodes_90: episodes and discontinuation with a 90-day gap
#   SA3  comorbidities with the sensitivity definitions (>=2 dispensings;
#        corticosteroids >=1): Table 1 and PQIs (table1_sa3, pqi_results_sa3)
#   CC   complete-information subset: strength of every regimen known, intensity
#        classifiable, end-of-follow-up reason recognised
key_estimates <- function(pts, label) {

  sex_counts <- pts %>%
    filter(sex %in% SEXES) %>%
    count(sex, name = "N_persons")

  occ <- occurrence_by(pts) %>%
    filter(sex %in% SEXES)

  cf <- bind_rows(
    cif_by_sex(pts),
    cif_by_sex(pts, collapse_changes = TRUE) %>%
      filter(outcome == "Any treatment change")
  )

  lm3 <- cif_at(
    cf, pts,
    times = max(params$landmarks_days)
  )

  occ %>%
    select(
      outcome, sex, n_events,
      person_years, ir, ir_low, ir_high
    ) %>%
    mutate(outcome = as.character(outcome)) %>%
    left_join(
      lm3 %>%
        select(
          outcome, sex,
          cif_3y = cif,
          cif_3y_low = lower,
          cif_3y_high = upper
        ),
      by = c("outcome", "sex")
    ) %>%
    left_join(sex_counts, by = "sex") %>%
    mutate(scenario = label, .before = 1) %>%
    relocate(N_persons, .after = scenario)
}
sensitivity_summary <- key_estimates(patients, "Main analysis")
if (isTRUE(params$run_sensitivity)) {
  if (exists("TEs3_episodes_90")) {
    message("Sensitivity analysis SA1: TEs3_episodes_90 (permissible gap 90 days)")
    sa1 <- run_first_change_pipeline(final_analysis_cohort, cleaned_final_c10_drugs_see, TEs3_episodes_90,
                                     p = modifyList(params, list(grace_days = 90L)))
    sensitivity_summary <- bind_rows(sensitivity_summary, key_estimates(sa1$patients, "SA1: permissible gap 90 days (TEs3_episodes_90)"))
    sa1_agreement <- patients %>% select(E_VP_ID, sex, main = outcome) %>%
      inner_join(sa1$patients %>% select(E_VP_ID, sa1 = outcome), by = "E_VP_ID") %>% two_sexes() %>% count(sex, main, sa1, name = "n")
  } else message("TEs3_episodes_90 not loaded: SA1 skipped.")
}
sensitivity_summary <- bind_rows(sensitivity_summary,
                                 key_estimates(patients %>% filter(complete_information), "CC: complete-information subset"))
if (sa3_available) {
  table1_sa3 <- make_table1(patients, "cm3_")
  pqi_persons_sa3 <- pqi_person_level(patients,"cm3_")
  pqi_results_sa3 <- summarise_pqi(pqi_persons_sa3)
} else message("SA3 comorbidity columns not found: SA3 (Table 1 and PQIs) skipped. Set params$comorbidity_cols.")

# 12.1 Data checks by sex -----------------------------------------------------------
data_checks <- bind_rows(patients %>% mutate(sex = as.character(sex)), patients %>% mutate(sex = "All")) %>%
  group_by(sex) %>% summarise(
    N = n(),
    index_product_differs_from_cohort = sum(!is.na(index_atc_strength_data) &
                                              vapply(seq_along(index_products), function(i) !all(strsplit(gsub("\\s", "", index_atc_strength_data[i]), "\\+|\\|")[[1]] %in%
                                                                                                   strsplit(gsub("\\s", "", index_products[i]), "\\|")[[1]]), TRUE)),
    index_combination = sum(idx_n_llt >= 2),
    statin_start_intensity_missing = sum(idx_has_statin & is.na(idx_intensity)),
    statin_start_intensity_from_table2 = sum(intensity_source %in% "Table 2 (script)"),
    intensity_dataset_differs_from_table2 = sum(!is.na(statin_intensity_data) & !is.na(idx_intensity_table2) & statin_intensity_data != idx_intensity_table2),
    index_strength_unknown = sum(!idx_strength_known %in% TRUE),
    product_changes_without_llt_change = sum(n_nochange > 0),
    strength_not_comparable = sum(grepl("strength not comparable", nochange_flag)),
    first_change_needed_decision_rule = sum(any_change & nzchar(coalesce(first_flag, "")) & !grepl("^would be", coalesce(first_flag, ""))),
    end_reason_not_recognised = sum(reason_std == "Not recognised"),
    complete_information = sum(complete_information), .groups = "drop") %>%
  mutate(sex = factor(sex, levels = c(SEXES, "Unknown/other", "All"))) %>% arrange(sex)
decision_rule_counts <- patients %>% filter(any_change, nzchar(coalesce(first_flag, ""))) %>% two_sexes() %>%
  mutate(rule = ifelse(grepl("^would be", first_flag), "Unknown change (label it would otherwise have)", first_flag)) %>%
  count(sex, outcome_subcategory, rule, name = "n")
run_notes <- tibble(note = c(prep$notes, sprintf("Episode end agreement with dispensings: %.1f%%.", 100 * prep$episode_end_agreement)))
atc_strength_review <- prep$products %>% mutate(n_dispensings = as.integer(table(factor(prep$disp$atc_strength, levels = atc_strength))[atc_strength]),
                                                ingredients = vapply(ingr, paste, "", collapse = " + "), mg = vapply(mg, function(v) paste(names(v), v, sep = "=", collapse = "; "), ""),
                                                statin_intensity_table2 = mapply(function(i, m) { s <- i[startsWith(i, STATIN_PREFIX)]; if (length(s) == 1 && s %in% names(m)) statin_intensity_of(s, m[[s]]) else NA_character_ }, ingr, mg)) %>%
  select(atc_strength, atc, strength_text, ingredients, mg, nonllt, fdc, strength_known, statin_intensity_table2, n_dispensings)


# 13 | FIGURES ------------------------------------------------------------------------
sex_colors <- c(Women = "#B34D74", Men = "#287C8E")
base_theme <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
                                                    legend.position = "top", plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 8),
                                                    strip.text = element_text(face = "bold"), strip.text.y = element_text(angle = 0, hjust = 0),
                                                    plot.background = element_rect(fill = "white", colour = NA))
figures <- list()


suppress_small <- function(df, count_cols, group_sets = list(), min_n = params$min_report_n) {
  if (is.null(df) || !nrow(df) || !length(count_cols)) return(df)
  small <- rep(FALSE, nrow(df))
  for (cc in count_cols) small <- small | (!is.na(df[[cc]]) & df[[cc]] > 0 & df[[cc]] < min_n)
  key <- df[[count_cols[1]]]
  repeat {
    changed <- FALSE
    for (g in group_sets) {
      grp <- interaction(df[g], drop = TRUE)
      for (lv in levels(grp)) {
        idx <- which(grp == lv)
        if (length(idx) > 1 && sum(small[idx]) == 1) {
          cand <- idx[!small[idx] & !is.na(key[idx]) & key[idx] > 0]
          if (length(cand)) { small[cand[which.min(key[cand])]] <- TRUE; changed <- TRUE }
        }
      }
    }
    if (!changed) break
  }
  num <- names(df)[vapply(df, is.numeric, logical(1))]
  df[small, num] <- NA
  df$suppressed_small_cell <- small
  df
}
first_events <- c("Switch", "Add-on", "Unknown change", "Discontinuation")
panel_data <- function(x, fun, age=TRUE, yr=TRUE) {
  one <- function(z, panel, group) fun(z) %>% mutate(panel=panel, group=group, .before=1)
  out <- one(x, "A. Overall", "Overall")
  if (age) out <- bind_rows(out, bind_rows(lapply(split(x, x$age_group, drop=TRUE), function(z) one(z,"B. Age group",as.character(z$age_group[1])))))
  if (yr) out <- bind_rows(out, bind_rows(lapply(split(x, x$index_year, drop=TRUE), function(z) one(z,"C. Index year",as.character(z$index_year[1])))))
  out
}
plot_pts <- patients %>% mutate(initial_regimen=initial_regimen_detailed(.)) %>% two_sexes() %>% mutate(first_outcome=ifelse(outcome %in% first_events,outcome,"No event observed"))
incidence_panels <- panel_data(plot_pts,occurrence_by)

# Panels: overall, by age group and by index year
# Small cells are blanked; final cross-table disclosure review remains required.
count_panel <- function(x,v) panel_data(x,function(z) z %>% count(sex, category=.data[[v]],name="n") %>% group_by(sex) %>% mutate(N=sum(n),pct=100*n/N) %>% ungroup())
index_regimen_panels <- count_panel(plot_pts,"initial_regimen")
first_outcome_panels <- count_panel(plot_pts,"first_outcome")
# First treatment outcome: annotated heatmap

outcome_order <- c(
  "Switch",
  "Add-on",
  "Unknown change",
  "Discontinuation",
  "No event observed"
)


# Prepare heatmap data with disclosure control

outcome_heatmap_data <- suppress_small(
  first_outcome_panels,
  "n",
  list(c("panel", "group", "sex"))
) %>%
  mutate(
    category = factor(
      category,
      levels = rev(outcome_order)
    ),
    pct_plot = ifelse(
      suppressed_small_cell, NA_real_, pct
    ),
    label = ifelse(
      suppressed_small_cell,
      "S",
      sprintf("%.1f%%", pct_plot)
    ),
    group = factor(
      group,
      levels = c(
        "Overall",
        "18-49", "50-64", "65-74", "75+",
        "2019", "2020", "2021"
      )
    )
  ) %>%
  arrange(panel, group, sex) %>%
  mutate(
    subgroup = paste(group, sex, sep = "\n"),
    subgroup = factor(
      subgroup,
      levels = unique(subgroup)
    )
  )


# Generate the figure

figures$first_outcome <- ggplot(
  outcome_heatmap_data,
  aes(x = subgroup, y = category, fill = pct_plot)
) +
  geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +
  geom_text(
    aes(
      label = label,
      colour = !is.na(pct_plot) & pct_plot >= 30
    ),
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      "FALSE" = "#263746",
      "TRUE" = "white"
    ),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F0F5FA",
    high = "#24476B",
    na.value = "#D9D9D9",
    limits = c(0, 100),
    name = "Percentage"
  ) +
  facet_grid(
    . ~ panel,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(
    title = "First treatment outcome",
    x = NULL,
    y = NULL,
    caption = "S = suppressed cell."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.spacing = grid::unit(1, "lines"),
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

# Incidence rates of first treatment outcomes
incidence_outcomes <- c("Discontinuation", "Switch", "Add-on")
incidence_plot_data <- incidence_panels %>%
  filter(outcome %in% incidence_outcomes) %>%
  group_by(panel, group, outcome) %>%
  mutate(hide = any(is.na(n_events) | (n_events > 0 & n_events < 5))) %>%   # 1-4 events in women or men: hide both
  ungroup() %>%
  mutate(
    ir_plot = ifelse(hide, NA_real_, ir),
    low_plot = ifelse(hide, NA_real_, ir_low),
    high_plot = ifelse(hide, NA_real_, ir_high),
    panel = factor(
      panel,
      levels = c("A. Overall", "B. Age group", "C. Index year"),
      labels = c("Overall", "Age group", "Index year")
    ),
    group = factor(
      group,
      levels = rev(c("Overall", "18-49", "50-64", "65-74", "75+", "2019", "2020", "2021"))
    ),
    outcome = factor(outcome, levels = incidence_outcomes),
    sex = factor(sex, levels = c("Women", "Men"))
  )
incidence_dodge <- position_dodge(width = 0.5)

figures$incidence_rates <- ggplot(
  incidence_plot_data,
  aes(x = ir_plot, y = group, colour = sex, group = sex)
) +
  geom_errorbar(
    aes(xmin = low_plot, xmax = high_plot),
    orientation = "y",
    width = 0.15,
    linewidth = 0.65,
    position = incidence_dodge,
    na.rm = TRUE
  ) +
  geom_point(
    position = incidence_dodge,
    size = 3,
    na.rm = TRUE
  ) +
  facet_grid(
    panel ~ outcome,
    scales = "free",
    space = "free_y"
  ) +
  expand_limits(x = 0) +
  scale_x_continuous(
    breaks = scales::breaks_extended(n = 4),
    expand = expansion(mult = c(0.03, 0.06))
  ) +
  scale_colour_manual(
    values = c("Women" = "#B34D76", "Men" = "#287D8E")
  ) +
  labs(
    title = "Incidence rates of first treatment outcomes",
    x = "Events per 1,000 person-years (95% CI)",
    y = NULL,
    colour = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(1, "lines"),
    strip.background = element_rect(fill = "#F0F5FA", colour = NA),
    strip.text = element_text(face = "bold", size = 11),
    axis.title.x = element_text(margin = margin(t = 10)),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )
figures$incidence_rates <- figures$incidence_rates +
  facet_grid(panel ~ outcome, scales = "free", space = "free_y", switch = "y") +
  labs(title = NULL) +
  theme(
    panel.spacing.y = grid::unit(2, "lines"),
    panel.spacing.x = grid::unit(1.2, "lines"),
    panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.5),
    panel.grid.major.y = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_blank(),
    strip.background.y = element_blank(),
    strip.switch.pad.grid = grid::unit(0, "cm"),
    strip.text.x = element_text(size = 13, face = "bold"),
    axis.text.y = element_text(size = 13, colour = "#263746", margin = margin(r = 6)),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(size = 13, margin = margin(t = 10)),
    legend.text = element_text(size = 13),
    legend.position = "bottom",
    plot.margin = margin(t = 8, r = 15, b = 8, l = 8)
  )

cif_panels <- panel_data(plot_pts,function(z) {
  cf <- cif_by_sex(z)
  counts <- z %>% count(sex,outcome,name="event_n")
  cf %>% left_join(counts,by=c("sex","outcome")) %>% mutate(event_n=coalesce(event_n,0L))
}) %>% filter(outcome %in% first_events,n_risk>=max(params$min_risk_set,params$min_report_n),event_n>=params$min_report_n) %>% mutate(stratum=paste(panel,group,sep=": "))
# Common year comparison horizon: shortest maximum observed follow-up across year/sex.
year_horizon <- plot_pts %>% group_by(index_year,sex) %>% summarise(t=max(followup_days),.groups="drop") %>% summarise(t=min(t)) %>% pull(t)
cif_panels <- cif_panels %>% filter(panel!="C. Index year" | day<=year_horizon)

# Cumulative incidence of first events

cif_overall <- cif_panels %>%
  filter(
    panel == "A. Overall",
    outcome %in% c(
      "Switch",
      "Add-on",
      "Unknown change",
      "Discontinuation"
    )
  ) %>%
  mutate(
    outcome = factor(
      outcome,
      levels = c(
        "Discontinuation",
        "Switch",
        "Add-on",
        "Unknown change"
      )
    ),
    sex = factor(
      sex,
      levels = c("Women", "Men")
    ),
    years = day / 365.25,
    cif_pct = 100 * cif,
    lower_pct = 100 * lower,
    upper_pct = 100 * upper
  )

# Generate the figure

figures$cumulative_incidence <- ggplot(
  cif_overall,
  aes(
    x = years,
    y = cif_pct,
    colour = sex,
    fill = sex,
    group = sex
  )
) +
  geom_ribbon(
    aes(
      ymin = lower_pct,
      ymax = upper_pct
    ),
    alpha = 0.15,
    colour = NA,
    na.rm = TRUE
  ) +
  geom_step(
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  facet_wrap(
    ~ outcome,
    ncol = 2,
    scales = "free_y"
  ) +
  scale_colour_manual(
    values = sex_colors
  ) +
  scale_fill_manual(
    values = sex_colors
  ) +
  scale_x_continuous(
    breaks = c(0, 0.5, 1, 2, 3),
    labels = c("0", "0.5", "1", "2", "3"),
    limits = c(0, 3),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Cumulative incidence of first events",
    x = "Years since LLT initiation",
    y = "Cumulative incidence (%)",
    colour = NULL,
    fill = NULL,
    caption = paste(
      "Aalen-Johansen estimates with 95% confidence intervals.",
      "Death or emigration treated as a competing event.",
      "Overall cohort; follow-up up to three years."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing = grid::unit(1.5, "lines"),
    strip.background = element_rect(
      fill = "#F0F5FA",
      colour = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "top",
    plot.title = element_text(
      face = "bold"
    ),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    )
  )
figures$cumulative_incidence <- figures$cumulative_incidence +
  labs(caption = NULL) +
  theme(
    axis.title.x = element_text(margin = margin(t = 12)),
    axis.title.y = element_text(margin = margin(r = 12)),
    plot.margin = margin(10, 15, 10, 10)
  )
figures$cumulative_incidence <- figures$cumulative_incidence + theme(legend.position = "bottom")

# Time to first observed event
# Overall cohort, stratified by sex

time_panels_overall <- panel_data(
  filter(plot_pts, outcome %in% first_events),
  identity,
  yr = FALSE
) %>%
  filter(panel == "A. Overall") %>%
  group_by(sex, outcome) %>%
  filter(n() >= params$min_report_n) %>%
  ungroup()

figures$time_to_change <- ggplot(
  time_panels_overall,
  aes(x = sex, y = elapsed_days, fill = sex)
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6
  ) +
  facet_wrap(
    ~ factor(
      outcome,
      levels = c(
        "Switch",
        "Add-on",
        "Unknown change",
        "Discontinuation"
      )
    ),
    ncol = 2,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = sex_colors,
    guide = "none"
  ) +
  base_theme +
  labs(
    title = "Time to first observed event",
    x = NULL,
    y = "Days since LLT initiation",
    caption = "Overall cohort; conditional on experiencing the event. Discontinuation: end of supply, without the permissible gap."
  )
# Distribution of time to first observed event

density_plot_data <- time_panels_overall %>%
  mutate(
    outcome = factor(
      outcome,
      levels = c(
        "Switch",
        "Add-on",
        "Unknown change",
        "Discontinuation"
      )
    )
  )

figures$time_density <- ggplot(
  density_plot_data,
  aes(x = elapsed_days, colour = sex)
) +
  geom_density(
    adjust = 1.5,
    linewidth = 1,
    key_glyph = "path"
  ) +
  facet_wrap(
    ~ outcome,
    ncol = 2,
    scales = "free_y"
  ) +
  scale_colour_manual(
    values = c(
      "Women" = "#B34D76",
      "Men" = "#287D8E"
    )
  ) +
  scale_x_continuous(
    breaks = c(0, 365, 730, 1095)
  ) +
  scale_y_continuous(n.breaks = 3) +
  guides(
    colour = guide_legend(
      override.aes = list(
        linewidth = 1.2,
        linetype = 1
      )
    )
  ) +
  labs(
    title = "Distribution of time to first observed event",
    x = "Days since LLT initiation",
    y = "Density",
    colour = NULL,
    caption = "Conditional on experiencing the event; not cumulative incidence. Discontinuation: end of supply, without the permissible gap."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing = grid::unit(1.5, "lines"),
    strip.background = element_rect(
      fill = "#F0F5FA",
      colour = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "top",
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    )
  )

# Baseline differences by cohort retention

# ---- PART 1: age groups and comorbidities ----

retention_order <- c(
  "Aged 18-49 years",
  "Aged 50-64 years",
  "Aged 65-74 years",
  "Aged ≥75 years",
  "CVD, including hypertension",
  "ASCVD",
  "Diabetes",
  "Advanced renal disease",
  "Hypothyroidism",
  "Psychological and major psychiatric disorders",
  "Dementia",
  "HIV",
  "Solid organ transplantation",
  "Systemic corticosteroid use"
)

retention_smd_suppressed <- suppress_small(
  leaving$categorical,
  "n",
  list(
    c("sex", "characteristic", "level"),
    c("sex", "leave", "characteristic")
  )
)

retention_smd_comorbidity <- retention_smd_suppressed %>%
  filter(startsWith(characteristic, "cm_"), level == "Yes") %>%
  select(sex, leave, label, smd_vs_remained, smd_vs_remained_low, smd_vs_remained_high, suppressed_small_cell)

retention_smd_agegroup <- retention_smd_suppressed %>%
  filter(characteristic == "age_group", level != "Missing") %>%
  mutate(label = ifelse(level == "75+", "Aged ≥75 years", paste0("Aged ", level, " years"))) %>%
  select(sex, leave, label, smd_vs_remained, smd_vs_remained_low, smd_vs_remained_high, suppressed_small_cell)

retention_smd_all <- bind_rows(retention_smd_agegroup, retention_smd_comorbidity)

retention_reference <- retention_smd_all %>%
  filter(leave == "Remained (3 years)") %>%
  select(sex, label, reference_suppressed = suppressed_small_cell)

retention_smd_data <- retention_smd_all %>%
  filter(leave %in% c("Left: change of insurer", "Left: death or emigration")) %>%
  left_join(retention_reference, by = c("sex", "label")) %>%
  mutate(
    smd_plot = ifelse(
      suppressed_small_cell | is.na(reference_suppressed) | reference_suppressed,
      NA_real_,
      smd_vs_remained
    ),
    smd_plot_low  = ifelse(is.na(smd_plot), NA_real_, smd_vs_remained_low),
    smd_plot_high = ifelse(is.na(smd_plot), NA_real_, smd_vs_remained_high),
    leave = ifelse(leave == "Left: change of insurer", "Change of insurer", "Death or emigration")
  )

# ---- PART 2: index LLT and figure ----
retention_llt <- c("High-intensity statin", "Moderate-intensity statin", "Low-intensity statin",
                   "Fixed-dose combination", "Fibrate", "Bile acid sequestrant", "Other LLT")

# SMD for each level = difference in proportions / pooled SD (left vs remained, within sex)
smd_by_level <- leaving$categorical %>%
  mutate(across(c(sex, leave, characteristic, level), as.character),
         level = ifelse(characteristic == "regimen_cat" & !level %in% retention_llt, "Other LLT", level)) %>%
  group_by(sex, leave, characteristic, level) %>%                       # small groups combined as in the table
  summarise(n = sum(n), smd_vs_remained = first(smd_vs_remained), .groups = "drop") %>%
  group_by(sex, leave, characteristic) %>%
  mutate(N_tot = sum(n, na.rm = TRUE), p = n / N_tot) %>%
  ungroup()

smd_by_level <- smd_by_level %>%
  filter(leave %in% c("Left: change of insurer", "Left: death or emigration")) %>%
  left_join(smd_by_level %>% filter(leave == "Remained (3 years)") %>%
              select(sex, characteristic, level, n_ref = n, p_ref = p, N_ref_tot = N_tot),
            by = c("sex", "characteristic", "level")) %>%
  mutate(smd_new = (p - p_ref) / sqrt((p * (1 - p) + p_ref * (1 - p_ref)) / 2),
         smd_new_low  = smd_ci(smd_new, N_tot, N_ref_tot, -1),
         smd_new_high = smd_ci(smd_new, N_tot, N_ref_tot, +1))

# Check: largest deviation from the SMDs the script already calculated (should be about 0)
smd_by_level %>% filter(startsWith(characteristic, "cm_"), level == "Yes") %>%
  summarise(compared = sum(!is.na(smd_vs_remained)), max_deviation = max(abs(smd_new - smd_vs_remained), na.rm = TRUE)) %>%
  print()

retention_llt_data <- smd_by_level %>%
  filter(characteristic == "regimen_cat", level %in% retention_llt) %>%
  group_by(sex, level) %>%
  mutate(hide = any(is.na(n) | n < 5 | is.na(n_ref) | n_ref < 5)) %>%   # fewer than 5 in any group: not shown
  ungroup() %>%
  transmute(sex, label = level, block = "Index LLT",
            leave = ifelse(leave == "Left: change of insurer", "Change of insurer", "Death or emigration"),
            smd_plot = ifelse(hide, NA_real_, smd_new),
            smd_plot_low  = ifelse(hide, NA_real_, smd_new_low),
            smd_plot_high = ifelse(hide, NA_real_, smd_new_high))

retention_plot_data <- retention_smd_data %>%
  mutate(across(c(sex, leave, label), as.character)) %>%
  filter(label %in% retention_order) %>%
  transmute(sex, label,
            block = ifelse(startsWith(label, "Aged "), "Age group", "Characteristics"),
            leave, smd_plot, smd_plot_low, smd_plot_high) %>%
  bind_rows(retention_llt_data) %>%
  mutate(sex = factor(sex, levels = c("Women", "Men")),
         label = factor(label, levels = rev(c(retention_order, retention_llt))),
         block = factor(block, levels = c("Index LLT", "Age group", "Characteristics")))

figures$leaving_cohort <- ggplot(retention_plot_data, aes(x = smd_plot, y = label, colour = sex, group = sex)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.6) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed", colour = "black") +
  geom_errorbar(aes(xmin = smd_plot_low, xmax = smd_plot_high), orientation = "y", width = 0.3, linewidth = 0.65,
                position = position_dodge(width = 0.5), na.rm = TRUE) +
  geom_point(position = position_dodge(width = 0.5), size = 2, na.rm = TRUE) +
  facet_grid(block ~ leave, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("Women" = "#B34D76", "Men" = "#287D8E")) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 30)) +
  expand_limits(x = c(-0.8, 0.8)) +
  labs(x = "Standardised mean difference (SMD) with 95% CI", y = NULL, colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.spacing.x = grid::unit(1.2, "lines"),
    panel.spacing.y = grid::unit(1.5, "lines"),
    panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.5),
    strip.background.x = element_rect(fill = "#F0F5FA", colour = NA),
    strip.background.y = element_blank(),
    strip.text.x = element_text(face = "bold", size = 13),
    strip.text.y = element_blank(),
    axis.text.y = element_text(size = 12, colour = "#263746", margin = margin(r = 6)),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    legend.text = element_text(size = 12),
    legend.position = "bottom"
  )


if(isTRUE(params$run_sensitivity) && !exists("sa1",inherits=FALSE)) stop("SA1 required: load TEs3_episodes_90")
if(isTRUE(params$run_sensitivity) && !exists("pqi_results_sa3",inherits=FALSE)) stop("SA3 required: check comorbidity column map")


# 14 | DISCLOSURE CONTROL AND EXPORT -----------------------------------------------
# All reported results rest on >= 5 persons. Counts 1-4 (and every
# number in that row) are replaced by NA, with complementary suppression so that
# a hidden cell cannot be recovered from a total. Final manual check still needed.

flow_long <- flowchart %>% pivot_longer(any_of(c(SEXES, "Unknown/other", "Total")), names_to = "group", values_to = "n")
export_tables <- list(
  index_regimen_panels = list(index_regimen_panels, "n", list(c("panel", "group", "sex"))),
  first_outcome_panels = list(first_outcome_panels, "n", list(c("panel", "group", "sex"))),
  incidence_panels = list(incidence_panels, "n_events", list()),
  table1                = list(table1$long, "n", list(c("characteristic", "level"), c("characteristic", "group"))),
  flowchart             = list(flow_long, "n", list("step")),
  followup_summary      = list(followup_summary, c("N", "n_left_change_of_insurer", "n_left_death_emigration"), list()),
  leaving_cohort        = list(leaving$categorical, "n", list(c("sex", "characteristic", "level"), c("sex", "leave", "characteristic"))),
  leaving_cohort_age    = list(leaving$age, "N", list("sex")),
  leaving_cohort_timing = list(leaving$timing, "N", list("sex")),
  occurrence            = list(occurrence, "n_events", list("outcome")),
  occurrence_age_standardised = list(occurrence_agestd$rates, "n_events", list("outcome")),
  cif_landmarks         = list(cif_landmarks, "n_at_risk", list()),
  rmtl                  = list(rmtl, "n_at_risk_tau", list()),
  time_to_change        = list(time_to_change_tbl, "n", list()),
  sensitivity_summary   = list(sensitivity_summary, "n_events", list(c("scenario", "outcome"))),
  data_checks           = list(data_checks, character(), list()),
  decision_rules        = list(decision_rule_counts, "n", list(c("sex", "outcome_subcategory"))),
  fu_reason_map         = list(prep$fu_reason_map, "n_persons", list()),
  column_map            = list(column_map, character(), list()),
  run_notes             = list(run_notes, character(), list()))
if (exists("table1_sa3")) export_tables$table1_sa3 <- list(table1_sa3$long, "n", list(c("characteristic", "level"), c("characteristic", "group")))
if (exists("sa1_agreement")) export_tables$sa1_agreement <- list(sa1_agreement, "n", list(c("sex", "main"), c("sex", "sa1")))
tables_for_release <- lapply(export_tables, function(e) suppress_small(e[[1]], e[[2]], e[[3]]))
# Wilson 95% confidence intervals for baseline proportions
for (nm in c("table1", "table1_sa3")) {

  if (!is.null(tables_for_release[[nm]])) {

    z <- tables_for_release[[nm]]

    ci <- wilson_ci(z$n, z$N)

    valid <- !z$suppressed_small_cell &
      !is.na(z$n) &
      !is.na(z$N) &
      z$N > 0 &
      z$n >= 0 &
      z$n <= z$N &
      z$level != "Median [IQR]"

    ci[!valid, ] <- NA_real_

    z <- bind_cols(z, ci)

    # No SMD (or CI) for a level with a suppressed cell: the SMD could
    # otherwise be used to recover the suppressed count.
    z <- z %>%
      group_by(characteristic, level) %>%
      mutate(across(any_of(c("smd", "smd_low", "smd_high")),
                    ~ ifelse(any(suppressed_small_cell), NA_real_, .x))) %>%
      ungroup()

    tables_for_release[[nm]] <- z
  }
}
# Index LLT regimen by the Table 1 groups ----------
# Same groups as the baseline table (statins in an FDC with a non-LLT counted by
# statin intensity). Incidence proportions with Wilson 95% CIs within each sex
# and group. Counts 1-4 are hidden; if only one cell in a column is hidden, the
# next smallest is hidden as well.
index_llt_corrected <- local({
  REG <- c("High-intensity statin","Moderate-intensity statin","Low-intensity statin","Ezetimibe","Fibrate",
           "Bile acid sequestrant","Fixed-dose combination","Free-dose combination","Other LLT regimens")
  GRP <- c("Overall","18-49","50-64","65-74","75+","2019","2020","2021")
  pat <- patients %>% filter(sex %in% SEXES) %>%
    transmute(sex=factor(as.character(sex),levels=SEXES),age=as.character(age_group),year=as.character(index_year),
              regimen=ifelse(as.character(regimen_cat) %in% REG,as.character(regimen_cat),"Other LLT regimens"))
  stopifnot(all(pat$age %in% GRP),all(pat$year %in% GRP))
  bind_rows(pat %>% count(panel="Overall",group="Overall",sex,category=regimen),
            pat %>% count(panel="Age group",group=age,sex,category=regimen),
            pat %>% count(panel="Index year",group=year,sex,category=regimen)) %>%
    group_by(panel,group,sex) %>%
    mutate(N=sum(n),hide=n<5,hide=if (sum(hide)==1L) hide | n==min(n[!hide]) else hide) %>% ungroup() %>%
    bind_cols(wilson_ci(.$n,.$N)) %>%
    mutate(across(c(pct,pct_low,pct_high),~ifelse(hide,NA_real_,.x)),
           label=ifelse(hide,"S",sprintf("%.1f%%",pct)),
           panel=factor(panel,levels=c("Overall","Age group","Index year")),category=factor(category,levels=rev(REG)),
           column=factor(paste(group,sex,sep="\n"),levels=as.vector(t(outer(GRP,SEXES,paste,sep="\n")))))
})
figures$index_llt <- ggplot(index_llt_corrected,aes(column,category,fill=pct)) +
  geom_tile(colour="white",linewidth=0.7) + geom_text(aes(label=label,colour=!is.na(pct) & pct>=30),size=3.7) +
  scale_colour_manual(values=c(`FALSE`="#263746",`TRUE`="white"),guide="none") +
  scale_fill_gradient(low="#F0F5FA",high="#24476B",na.value="#D9D9D9",limits=c(0,100),name="Incidence proportions (%)") +
  facet_grid(.~panel,scales="free_x",space="free_x",
             labeller=as_labeller(c(Overall="A. Overall",`Age group`="B. Age group",`Index year`="C. Index year"))) +
  labs(title="Index LLT regimen",x=NULL,y=NULL,caption="S = suppressed cell.") +
  theme_minimal(base_size=11) + theme(panel.grid=element_blank(),panel.spacing=grid::unit(0.6,"lines"),
                                      axis.text.x=element_text(size=10,colour="#263746"),axis.text.y=element_text(size=12,colour="#263746"),
                                      strip.text=element_text(face="bold",size=12),legend.key.height=grid::unit(0.3,"cm"),legend.margin=margin(0,0,0,0),
                                      legend.position="bottom",plot.title=element_text(face="bold",size=14),plot.background=element_rect(fill="white",colour=NA))
# Released table: proportions and Wilson CIs only (no counts); S = suppressed
tables_for_release$index_llt_table1_groups <- index_llt_corrected %>%
  transmute(panel,group,sex,category=factor(category,levels=rev(levels(category))),pct,pct_low,pct_high,
            estimate=ifelse(hide,"S",sprintf("%.1f (%.1f–%.1f)",pct,pct_low,pct_high)),suppressed=hide) %>%
  arrange(panel,group,sex,category)
# Check: these percentages should be the same as in the baseline table
cat("\nIndex LLT, overall (compare with the baseline table):\n")
print(as.data.frame(index_llt_corrected %>% filter(panel=="Overall") %>% arrange(desc(category),sex) %>% select(category,sex,label)),row.names=FALSE)

pool_regimen_category <- function(x) {
  
  x <- as.character(x)
  
  case_when(
    grepl("^FDC:", x) |
      x == "Other FDC" ~
      "Fixed-dose combination",
    
    grepl("^Free-dose:", x) |
      x == "Other free-dose combination" ~
      "Free-dose combination",
    
    x %in% c("Other regimen", "PCSK9 mAb") ~
      "Other LLT regimens",
    
    TRUE ~ x
  )
}

# The pooled groups (percentages in index_llt_table1_groups) must not reveal a hidden
# detailed regimen: if one detailed regimen within a pooled group is hidden, the
# smallest visible one is hidden as well.
index_regimen_pooled <- index_regimen_panels %>%
  mutate(category = pool_regimen_category(category),
         category = ifelse(category %in% c("High-intensity statin", "Moderate-intensity statin", "Low-intensity statin", "Ezetimibe", "Fibrate",
                                           "Bile acid sequestrant", "Fixed-dose combination", "Free-dose combination"), category, "Other LLT regimens")) %>%
  group_by(panel, group, sex, category) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  suppress_small("n", list(c("panel", "group", "sex")))
apply_regimen_pooled_suppression <- function(
    df, figure_data) {
  
  keys <- c(
    "panel", "group", "sex", "pooled_category"
  )
  
  pooled_reference <- figure_data %>%
    transmute(
      panel = as.character(panel),
      group = as.character(group),
      sex = as.character(sex),
      pooled_category = as.character(category),
      
      pooled_available =
        !is.na(n) & !suppressed_small_cell
    )
  
  working_data <- df %>%
    mutate(
      row_id = row_number(),
      
      pooled_category =
        pool_regimen_category(category),
      
      across(all_of(keys), as.character)
    )
  
  # Identify pooled categories with exactly one
  # suppressed detailed count and an available total.
  
  risk_groups <- working_data %>%
    group_by(across(all_of(keys))) %>%
    summarise(
      missing_counts = sum(is.na(n)),
      
      available_positive_cells = sum(
        !suppressed_small_cell &
          !is.na(n) & n > 0
      ),
      
      .groups = "drop"
    ) %>%
    left_join(
      pooled_reference,
      by = keys
    ) %>%
    filter(
      missing_counts == 1L,
      pooled_available
    )
  
  # Stop if complementary suppression is not possible.
  
  if (any(risk_groups$available_positive_cells == 0L)) {
    stop(
      "Regimen disclosure control requires review."
    )
  }
  
  # Select the smallest available positive count
  # within each affected pooled category.
  
  secondary_cells <- working_data %>%
    semi_join(
      risk_groups,
      by = keys
    ) %>%
    filter(
      !suppressed_small_cell,
      !is.na(n),
      n > 0
    ) %>%
    group_by(across(all_of(keys))) %>%
    arrange(n, category, .by_group = TRUE) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    pull(row_id)
  
  stopifnot(
    length(secondary_cells) == nrow(risk_groups)
  )
  
  df$suppressed_pooled_aggregation <-
    seq_len(nrow(df)) %in% secondary_cells
  
  numeric_cols <- names(df)[
    vapply(df, is.numeric, logical(1))
  ]
  
  df[
    df$suppressed_pooled_aggregation,
    numeric_cols
  ] <- NA
  
  df <- df %>%
    mutate(
      suppressed_small_cell =
        suppressed_small_cell |
        suppressed_pooled_aggregation
    )
  
  df
}

tables_for_release$index_regimen_panels <-
  apply_regimen_pooled_suppression(
    df = tables_for_release$index_regimen_panels,
    figure_data = index_regimen_pooled
  )
# Wilson 95% CIs for regimen and outcome proportions

for (nm in c(
  "index_regimen_panels",
  "first_outcome_panels"
)) {

  z <- tables_for_release[[nm]]

  ci <- wilson_ci(z$n, z$N)

  valid <- !z$suppressed_small_cell &
    !is.na(z$n) &
    !is.na(z$N) &
    z$N > 0 &
    z$n >= 0 &
    z$n <= z$N

  ci[!valid, ] <- NA_real_

  z$pct_low <- ci$pct_low
  z$pct_high <- ci$pct_high

  tables_for_release[[nm]] <- z
}
# Additional statistical disclosure control:
# Suppress SMDs when the corresponding reference
# population characteristic has been suppressed.
# Retain otherwise reportable counts and percentages.

suppress_reference_smd <- function(df) {

  df %>%
    group_by(sex, characteristic, level) %>%
    mutate(
      suppressed_reference_smd = any(
        leave == "Remained (3 years)" &
          suppressed_small_cell,
        na.rm = TRUE
      ) & !is.na(smd_vs_remained),

      across(
        any_of(c("smd_vs_remained", "smd_vs_remained_low", "smd_vs_remained_high")),
        ~ ifelse(suppressed_reference_smd, NA_real_, .x)
      )
    ) %>%
    ungroup()
}

tables_for_release$leaving_cohort <-
  suppress_reference_smd(
    tables_for_release$leaving_cohort
  )
# Wilson 95% CIs for characteristics by cohort retention

for (nm in "leaving_cohort") {

  z <- tables_for_release[[nm]]

  ci <- wilson_ci(z$n, z$N)

  valid <- !z$suppressed_small_cell &
    !is.na(z$n) &
    !is.na(z$N) &
    z$N > 0 &
    z$n >= 0 &
    z$n <= z$N

  ci[!valid, ] <- NA_real_

  z$pct_low <- ci$pct_low
  z$pct_high <- ci$pct_high

  tables_for_release[[nm]] <- z
}
# Wilson 95% confidence intervals for follow-up proportions

z <- tables_for_release$followup_summary

for (v in c(
  "n_completed_3y",
  "n_left_change_of_insurer",
  "n_left_death_emigration"
)) {

  ci <- wilson_ci(z[[v]], z$N)

  ci[z$suppressed_small_cell, ] <- NA_real_

  prefix <- sub("^n_", "", v)

  z[[paste0(prefix, "_pct")]] <- ci$pct
  z[[paste0(prefix, "_pct_low")]] <- ci$pct_low
  z[[paste0(prefix, "_pct_high")]] <- ci$pct_high
}

tables_for_release$followup_summary <- z
# Formatted follow-up table with Wilson 95% CIs

fmt_n <- function(x) {
  formatC(x, format = "d", big.mark = ",")
}

fmt_py <- function(x) {
  formatC(x, format = "f", digits = 1, big.mark = ",")
}

fmt_iqr <- function(m, q1, q3) {
  sprintf(
    "%d [%d–%d]",
    floor(m + 0.5),
    floor(q1 + 0.5),
    floor(q3 + 0.5)
  )
}

followup_formatted <- tibble(
  Characteristic = c(
    "Analytical follow-up",
    "Person-years at risk",
    "Median follow-up [IQR], days",
    "Overall observation",
    "Total person-years of observation",
    "Median observation time, days",
    "Completed three-year observation, n (%)",
    "Change of insurer",
    "Individuals, n (%)",
    "Time from LLT initiation, median [IQR], days",
    "Death or emigration",
    "Individuals, n (%)",
    "Time from LLT initiation, median [IQR], days"
  )
)

for (s in c("Overall", "Women", "Men")) {

  z <- tables_for_release$followup_summary %>%
    filter(sex == s)

  stopifnot(nrow(z) == 1L)

  column_name <- paste0(
    s, " (N = ", fmt_n(z$N), ")"
  )

  followup_formatted[[column_name]] <- c(
    "",
    fmt_py(z$person_years_first_outcome),
    fmt_iqr(
      z$median_days_first_outcome,
      z$q1_days_first_outcome,
      z$q3_days_first_outcome
    ),
    "",
    fmt_py(z$person_years_observation),
    fmt_n(z$median_days_observation),
    format_n_pct_ci(z$n_completed_3y, z$N),
    "",
    format_n_pct_ci(z$n_left_change_of_insurer, z$N),
    fmt_iqr(
      z$median_days_insurer,
      z$q1_days_insurer,
      z$q3_days_insurer
    ),
    "",
    format_n_pct_ci(z$n_left_death_emigration, z$N),
    fmt_iqr(
      z$median_days_death_emigration,
      z$q1_days_death_emigration,
      z$q3_days_death_emigration
    )
  )

  if (isTRUE(z$suppressed_small_cell)) {
    followup_formatted[[column_name]] <- ifelse(
      seq_len(nrow(followup_formatted)) %in% c(1, 4, 8, 11),
      "",
      "suppressed"
    )
  }
}

tables_for_release$followup_formatted <- followup_formatted
tables_for_release$table1_formatted <- format_table1(tables_for_release$table1)
if (!is.null(tables_for_release$table1_sa3)) tables_for_release$table1_sa3_formatted <- format_table1(tables_for_release$table1_sa3)
first_tabs <- intersect(c("table1", "table1_formatted", "table1_sa3", "table1_sa3_formatted", "flowchart"), names(tables_for_release))
tables_for_release <- tables_for_release[c(first_tabs, setdiff(names(tables_for_release), first_tabs))]
# Supplementary sensitivity analysis tables
# S1: Main analysis versus SA1 (90-day permissible gap)

if (!is.null(tables_for_release$sensitivity_summary) &&
    any(startsWith(
      tables_for_release$sensitivity_summary$scenario,
      "SA1:"
    ))) {

  sensitivity_sa1_comparison <-
    tables_for_release$sensitivity_summary %>%
    filter(
      scenario %in% c(
        "Main analysis",
        "SA1: permissible gap 90 days (TEs3_episodes_90)"
      )
    ) %>%
    mutate(
      analysis = ifelse(
        scenario == "Main analysis",
        "Main", "SA1"
      ),
      across(
        c(
          N_persons, n_events, person_years,
          ir, ir_low, ir_high,
          cif_3y, cif_3y_low, cif_3y_high
        ),
        ~ ifelse(
          suppressed_small_cell,
          NA_real_, .x
        )
      )
    ) %>%
    select(
      outcome, sex, analysis,
      N_persons, n_events, person_years,
      ir, ir_low, ir_high,
      cif_3y, cif_3y_low, cif_3y_high,
      suppressed_small_cell
    ) %>%
    pivot_wider(
      names_from = analysis,
      values_from = c(
        N_persons, n_events, person_years,
        ir, ir_low, ir_high,
        cif_3y, cif_3y_low, cif_3y_high,
        suppressed_small_cell
      )
    ) %>%
    arrange(outcome, sex)

  tables_for_release$sensitivity_sa1_comparison <-
    sensitivity_sa1_comparison
}
# Sensitivity figure: permissible gap of 60 vs 90 days
# First outcomes within three years (cumulative incidence, adds up to 100%)
if (!is.null(tables_for_release$sensitivity_sa1_comparison)) {
  gap_outcomes <- c("Switch","Add-on","Unknown change","Discontinuation")
  REST <- "Continued initial regimen, died or emigrated"
  s1 <- tables_for_release$sensitivity_sa1_comparison %>% filter(outcome %in% gap_outcomes, sex %in% SEXES)
  if (nrow(s1) == 8L && !anyNA(s1$cif_3y_Main) && !anyNA(s1$cif_3y_SA1) && max(s1$cif_3y_Main) <= 1) {
    gap <- bind_rows(transmute(s1,outcome,sex,gap="60 days",pct=100*cif_3y_Main),
                     transmute(s1,outcome,sex,gap="90 days",pct=100*cif_3y_SA1))
    gap <- bind_rows(gap,gap %>% group_by(sex,gap) %>% summarise(pct=100-sum(pct),.groups="drop") %>% mutate(outcome=REST))
    stopifnot(all(gap$pct>=0))
    GAP_ORDER <- c("Discontinuation","Switch","Add-on","Unknown change",REST)
    gap <- gap %>% mutate(outcome=factor(outcome,levels=rev(GAP_ORDER)),sex=factor(sex,levels=SEXES),gap=factor(gap,levels=c("90 days","60 days")))
    figures$sensitivity_permissible_gap <- ggplot(gap,aes(pct,gap,fill=outcome)) +
      geom_col(width=0.72,colour="white",linewidth=0.4) +
      geom_text(aes(label=sprintf("%.1f",pct),size=pct<3,colour=outcome,group=outcome),position=position_stack(vjust=0.5),show.legend=FALSE) +
      scale_size_manual(values=c(`FALSE`=3.6,`TRUE`=2.6)) +
      scale_colour_manual(values=setNames(c("white","white","black","black","black"),GAP_ORDER)) +
      scale_fill_manual(values=setNames(c("#33475B","#287D8E","#E3A857","#B9C4CE","#EEF1F4"),GAP_ORDER),breaks=GAP_ORDER) +
      facet_grid(sex~.) + scale_x_continuous(expand=expansion(mult=c(0,0.01)),breaks=seq(0,100,20)) +
      labs(x="Individuals with each first outcome within three years (%)",y="Permissible gap",fill=NULL) +
      theme_minimal(base_size=11) +
      theme(panel.grid.minor=element_blank(),panel.grid.major=element_blank(),
            strip.background=element_rect(fill="#F0F5FA",colour=NA),strip.text=element_text(face="bold",size=11),
            axis.text.y=element_text(size=10,colour="#263746"),axis.title.x=element_text(margin=margin(t=8)),
            legend.position="bottom",plot.background=element_rect(fill="white",colour=NA),
            strip.text.y.right=element_text(angle=0),axis.title.y=element_text(margin=margin(r=14)),
            panel.spacing=grid::unit(1,"lines")) + guides(fill=guide_legend(nrow=2))
  } else message("Permissible gap figure skipped: SA1 comparison incomplete or suppressed.")
}
# S2: Main analysis versus SA3: comorbidity definitions

if (!is.null(tables_for_release$table1_sa3)) {

  sensitivity_sa3_comorbidities <- bind_rows(
    tables_for_release$table1 %>%
      mutate(analysis = "Main"),
    tables_for_release$table1_sa3 %>%
      mutate(analysis = "SA3")
  ) %>%
    filter(
      grepl("^cm3?_", characteristic),
      level == "Yes"
    ) %>%
    mutate(
      comorbidity = sub(
        "^cm3?_", "", characteristic
      ),
      prevalence = ifelse(
        suppressed_small_cell | N <= 0,
        NA_real_,
        100 * n / N
      ),
      prevalence_low = ifelse(suppressed_small_cell | N <= 0, NA_real_, wilson_ci(n, N)$pct_low),
      prevalence_high = ifelse(suppressed_small_cell | N <= 0, NA_real_, wilson_ci(n, N)$pct_high),
      n = ifelse(
        suppressed_small_cell, NA_real_, n
      ),
      N = ifelse(
        suppressed_small_cell, NA_real_, N
      )
    ) %>%
    select(
      comorbidity, group, analysis,
      N, n, prevalence, prevalence_low, prevalence_high,
      suppressed_small_cell
    ) %>%
    pivot_wider(
      names_from = analysis,
      values_from = c(
        N, n, prevalence, prevalence_low, prevalence_high,
        suppressed_small_cell
      )
    ) %>%
    mutate(
      difference_pp = round(
        prevalence_SA3 - prevalence_Main, 2
      ),
      prevalence_Main = round(prevalence_Main, 2),
      prevalence_SA3 = round(prevalence_SA3, 2),
      across(starts_with("prevalence_low") | starts_with("prevalence_high"), ~ round(.x, 2))
    ) %>%
    arrange(comorbidity, group)

  tables_for_release$sensitivity_sa3_comorbidities <-
    sensitivity_sa3_comorbidities
}
mask_rows <- function(z, flag) {
  z$suppressed <- flag
  z[flag, vapply(z, is.numeric, logical(1))] <- NA
  z
}
small_event <- function(n,N) N < 5 | between(n,1,4) | between(N-n,1,4)
# Joint preliminary suppression, shared by both tables and figures.
pqi_combined <- bind_rows(mutate(pqi_results_main,definition="Main"),
                          if (sa3_available) mutate(pqi_results_sa3,definition="SA3")) %>%
  group_by(id) %>% mutate(suppressed=any(N_denominator<5 | small_event(n_numerator,N_evaluable) | between(n_missing,1,4))) %>% ungroup()
pqi_combined <- mask_rows(pqi_combined,pqi_combined$suppressed)
format_pqi_table <- function(z) {
  z %>% arrange(id,sex) %>% mutate(result=if_else(suppressed,"S",sprintf("%d/%d (%.1f%%; %.1f–%.1f)",n_numerator,N_evaluable,pct,pct_low,pct_high))) %>%
    select(id,indicator,denominator,numerator,Exclusions,sex,result) %>%
    pivot_wider(names_from=sex,values_from=result)
}
# One panel: incidence proportions by sex (used for SA3; the main figure is the
# combined PQI figure below)
plot_pqi <- function(z) {
  z <- z %>% filter(sex %in% SEXES) %>% mutate(
    label = factor(paste0(id, "  ", indicator), levels = rev(paste0(pqi_catalogue$id, "  ", pqi_catalogue$indicator))),
    sex = factor(as.character(sex), levels = SEXES))
  dodge <- position_dodge(width = 0.6)
  ggplot(filter(z, !suppressed), aes(pct, label, colour = sex, group = sex)) +
    geom_errorbar(aes(xmin = pct_low, xmax = pct_high), orientation = "y", width = 0.2, linewidth = 0.65, position = dodge) +
    geom_point(size = 3, position = dodge) +
    geom_text(data = distinct(filter(z, suppressed), label), aes(x = 0, y = label, label = "S"),
              inherit.aes = FALSE, colour = "grey45", size = 3.8) +
    scale_colour_manual(values = c(Women = "#B34D76", Men = "#287D8E"), limits = SEXES) +
    scale_y_discrete(limits = levels(droplevels(z$label)),
                     labels = function(x) vapply(strwrap(x, width = 55, simplify = FALSE), paste, character(1), collapse = "\n")) +
    scale_x_continuous(breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%"),
                       limits = c(0, 100), expand = expansion(mult = c(0.03, 0.03))) +
    labs(x = "Incidence proportion (%) with 95% CI", y = NULL, colour = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.5),
      axis.text.y = element_text(size = 10, colour = "#263746", lineheight = 1, margin = margin(r = 6)),
      axis.title.x = element_text(margin = margin(t = 10)),
      legend.position = "bottom",
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

pqi_table_main <- format_pqi_table(filter(pqi_combined,definition=="Main"))
tables_for_release$pqi_results <- pqi_table_main

# 11.1 Measures of effect for all PQIs: women vs men ------------------------------
# 2 x 2 table per PQI: a/b = women who met/did not meet the PQI, c/d = men.
# RR with Koopman asymptotic score CI; RD with Newcombe hybrid score CI (from
# the Wilson limits); NNT = 1/|RD| with CI from the reciprocals of the RD
# limits (NNTB/NNTH; through infinity if the RD CI includes 0). Benefit =
# meeting the PQI, except PQIs 5, 6 and 10 (lower is better). PQIs 7, 8, 9 and 11
# have no preferred direction, so no NNT is given for them. Fagerland 2015.
# Computed from the masked PQI counts: suppressed PQIs get no measures.
PQI_LOWER_IS_BETTER <- c("PQI 5", "PQI 6", "PQI 10")   # not meeting the PQI is the benefit
PQI_NO_DIRECTION    <- c("PQI 7", "PQI 8", "PQI 9", "PQI 11")   # no preferred direction: RR and RD only, no NNT
koopman_rr_ci <- function(a, n1, c, n2, conf = 0.95) {
  out <- c(NA_real_, NA_real_)
  if (anyNA(c(a, n1, c, n2)) || n1 <= 0 || n2 <= 0 || (a + c) == 0 || (a == n1 && c == n2)) return(out)
  chi <- qchisq(conf, 1); N <- n1 + n2
  stat <- function(th) {   # Koopman score statistic at RR = th
    A <- th * (n1 + c) + a + n2
    p1 <- (A - sqrt(pmax(A^2 - 4 * th * N * (a + c), 0))) / (2 * N); p2 <- p1 / th
    (a - n1 * p1)^2 / (n1 * p1 * (1 - p1)) + (c - n2 * p2)^2 / (n2 * p2 * (1 - p2))
  }
  rr <- (a / n1) / (c / n2)
  lo <- if (a == 0) 0 else tryCatch(exp(uniroot(function(l) stat(exp(l)) - chi, c(log(rr) - 20, log(rr)), tol = 1e-10)$root), error = function(e) NA_real_)
  hi <- if (c == 0) Inf else tryCatch(exp(uniroot(function(l) stat(exp(l)) - chi, c(log(rr), log(rr) + 20), tol = 1e-10)$root), error = function(e) NA_real_)
  c(lo, hi)
}
pqi_effect_measures <- function(z) {
  w <- z %>% filter(sex == "Women") %>% transmute(id, indicator, suppressed, a = n_numerator, n1 = N_evaluable)
  m <- z %>% filter(sex == "Men") %>% transmute(id, c = n_numerator, n2 = N_evaluable)
  d <- inner_join(w, m, by = "id") %>% mutate(id = as.character(id))
  wl <- wilson_ci(d$a, d$n1); ml <- wilson_ci(d$c, d$n2)
  rr_ci <- matrix(unlist(Map(koopman_rr_ci, d$a, d$n1, d$c, d$n2)), ncol = 2, byrow = TRUE)
  d <- d %>% mutate(
    ip_w = a / n1, ip_m = c / n2,
    rr = ip_w / ip_m, rr_low = rr_ci[, 1], rr_high = rr_ci[, 2],
    rd = ip_w - ip_m,
    rd_low  = rd - sqrt((ip_w - wl$pct_low / 100)^2 + (ml$pct_high / 100 - ip_m)^2),
    rd_high = rd + sqrt((wl$pct_high / 100 - ip_w)^2 + (ip_m - ml$pct_low / 100)^2),
    higher_is_better = ifelse(id %in% PQI_NO_DIRECTION, NA, !id %in% PQI_LOWER_IS_BETTER),
    # RD on the benefit scale: positive = women more often in the better category
    b = ifelse(higher_is_better %in% FALSE, -rd, rd),
    b_low = ifelse(higher_is_better %in% FALSE, -rd_high, rd_low),
    b_high = ifelse(higher_is_better %in% FALSE, -rd_low, rd_high),
    nnt = ifelse(b == 0, Inf, 1 / abs(b)),
    nnt_type = ifelse(b > 0, "NNTB", ifelse(b < 0, "NNTH", "")))
  fmt_nnt <- function(x) {
    out <- rep("\u221e", length(x)); ok <- is.finite(x)
    out[ok] <- formatC(ceiling(x[ok]), format = "d", big.mark = ","); out[is.na(x)] <- NA_character_; out
  }
  d %>% mutate(
    nnt_ci = case_when(
      is.na(b_low) ~ NA_character_,
      b_low > 0 ~ paste("NNTB", fmt_nnt(1 / b_high), "to NNTB", fmt_nnt(1 / b_low)),
      b_high < 0 ~ paste("NNTH", fmt_nnt(1 / abs(b_low)), "to NNTH", fmt_nnt(1 / abs(b_high))),
      TRUE ~ paste("NNTH", fmt_nnt(1 / abs(b_low)), "to \u221e to NNTB", fmt_nnt(1 / b_high))),
    women = sprintf("%d/%d (%.1f%%)", a, n1, 100 * ip_w),
    men = sprintf("%d/%d (%.1f%%)", c, n2, 100 * ip_m),
    rr_95ci = sprintf("%.2f (%.2f to %.2f)", rr, rr_low, rr_high),
    # percentage points; 2 decimals when the whole CI lies within -1 to 1
    rd_95ci = ifelse(pmax(abs(rd_low), abs(rd_high)) < 0.01,
                     sprintf("%.2f (%.2f to %.2f)", 100 * rd, 100 * rd_low, 100 * rd_high),
                     sprintf("%.1f (%.1f to %.1f)", 100 * rd, 100 * rd_low, 100 * rd_high)),
    nnt_95ci = paste0(trimws(paste(nnt_type, fmt_nnt(nnt))), " (", nnt_ci, ")"),
    nnt_95ci = ifelse(is.na(higher_is_better), "Not applicable (no preferred direction)", nnt_95ci),
    nnt = ifelse(is.na(higher_is_better), NA_real_, nnt),
    nnt_type = ifelse(is.na(higher_is_better), NA_character_, nnt_type),
    across(c(women, men, rr_95ci, rd_95ci), ~ ifelse(suppressed, "S", .x)),
    nnt_95ci = ifelse(suppressed & !is.na(higher_is_better), "S", nnt_95ci),
    across(c(rr, rr_low, rr_high, rd, rd_low, rd_high, nnt), ~ ifelse(suppressed, NA_real_, .x)),
    nnt_type = ifelse(suppressed, NA_character_, nnt_type),
    across(c(rd, rd_low, rd_high), ~ 100 * .x)) %>%
    select(id, indicator, women, men, rr_95ci, rd_95ci, nnt_95ci,
           rr, rr_low, rr_high, rd_pp = rd, rd_pp_low = rd_low, rd_pp_high = rd_high, nnt, nnt_type, higher_is_better, suppressed) %>%
    mutate(id = factor(id, levels = pqi_catalogue$id)) %>% arrange(id)
}
pqi_effect_main <- pqi_effect_measures(filter(pqi_combined, definition == "Main"))
tables_for_release$pqi_effect_measures <- pqi_effect_main
if (sa3_available) tables_for_release$pqi_effect_measures_sa3 <- pqi_effect_measures(filter(pqi_combined, definition == "SA3"))


# ---- Combined PQI figure: IP (A), RR (B), RD (C) ----

# Display labels (catalogue unchanged)
pqi_labels <- pqi_catalogue %>%
  transmute(
    id,
    label = indicator %>%
      gsub(" \\(lower is better\\)", "", .) %>%
      gsub("–", "-", .) %>%
      gsub("patients", "individuals", .),
    label = case_when(
      id %in% PQI_LOWER_IS_BETTER ~ paste0(label, " (lower is better)"),
      id %in% PQI_NO_DIRECTION ~ paste0(label, " (no preferred direction)"),
      TRUE ~ label
    ),
    label = paste0(id, ". ", label)
  )
label_levels <- rev(pqi_labels$label)

# A: incidence proportions by sex
ip_data <- pqi_combined %>%
  filter(definition == "Main", sex %in% c("Women", "Men")) %>%
  mutate(id = as.character(id), sex = factor(as.character(sex), levels = c("Women", "Men"))) %>%
  select(-any_of(c("label", "block"))) %>%
  left_join(pqi_labels, by = "id") %>%
  mutate(label = factor(label, levels = label_levels))

# B and C: RR and RD
cmp_data <- pqi_effect_main %>%
  transmute(id = as.character(id),
            rr, rr_low, rr_high,
            rd = rd_pp, rd_low = rd_pp_low, rd_high = rd_pp_high,
            suppressed = suppressed %in% TRUE) %>%
  right_join(pqi_labels, by = "id") %>%
  mutate(suppressed = suppressed | is.na(rr),
         label = factor(label, levels = label_levels))

pqi_theme <- theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.5),
    plot.title = element_text(face = "bold", size = 14),
    axis.text.y = element_text(size = 11, colour = "#263746", lineheight = 0.9),
    legend.position = "bottom"
  )
wrap_lab <- function(x) vapply(strwrap(x, width = 55, simplify = FALSE), paste, character(1), collapse = "\n")
dodge <- position_dodge(width = 0.6)
y_scale <- function(show_labels = TRUE) {
  scale_y_discrete(limits = label_levels, labels = if (show_labels) wrap_lab else NULL, drop = FALSE)
}

p_ip <- ggplot(filter(ip_data, !suppressed),
               aes(pct, label, colour = sex, group = factor(sex, levels = c("Men", "Women")))) +
  geom_errorbar(aes(xmin = pct_low, xmax = pct_high), orientation = "y", width = 0.3, linewidth = 0.6, position = dodge) +
  geom_point(size = 2, position = dodge) +
  geom_text(data = distinct(filter(ip_data, suppressed), label), aes(x = 0, y = label, label = "S"),
            inherit.aes = FALSE, colour = "grey45", size = 3.5) +
  scale_colour_manual(values = c(Women = "#B34D76", Men = "#287D8E"), breaks = c("Women", "Men")) +
  y_scale(TRUE) +
  scale_x_continuous(breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%"), limits = c(0, 100)) +
  labs(title = "A", x = "Incidence proportion (%)\nwith 95% CI", y = NULL, colour = NULL) +
  pqi_theme

p_rr <- ggplot(filter(cmp_data, !suppressed), aes(rr, label)) +
  geom_vline(xintercept = 1, colour = "black") +
  geom_errorbar(aes(xmin = rr_low, xmax = rr_high), orientation = "y", width = 0.3, linewidth = 0.6, colour = "#263746") +
  geom_point(size = 2, colour = "#263746") +
  geom_text(data = filter(cmp_data, suppressed), aes(x = 1, y = label, label = "S"),
            inherit.aes = FALSE, colour = "grey45", size = 3.5) +
  y_scale(FALSE) +
  scale_x_log10(breaks = c(0.6, 0.8, 1, 1.25)) +
  labs(title = "B", x = "Risk ratio, women vs men\n(95% CI)", y = NULL) +
  pqi_theme

p_rd <- ggplot(filter(cmp_data, !suppressed), aes(rd, label)) +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbar(aes(xmin = rd_low, xmax = rd_high), orientation = "y", width = 0.3, linewidth = 0.6, colour = "#263746") +
  geom_point(size = 2, colour = "#263746") +
  geom_text(data = filter(cmp_data, suppressed), aes(x = 0, y = label, label = "S"),
            inherit.aes = FALSE, colour = "grey45", size = 3.5) +
  y_scale(FALSE) +
  labs(title = "C", x = "Risk difference, women minus men\n(percentage points, 95% CI)", y = NULL) +
  pqi_theme

figures$pqi_combined <- (p_ip | p_rr | p_rd) +
  patchwork::plot_layout(widths = c(1.6, 1, 1), guides = "collect") &
  theme(legend.position = "bottom",
        axis.title.x = element_text(size = 11),
        plot.margin = margin(t = 5, r = 12, b = 5, l = 5))

if (sa3_available) {
  pqi_table_sa3 <- format_pqi_table(filter(pqi_combined,definition=="SA3"))
  pqi_figure_sa3 <- plot_pqi(filter(pqi_combined,definition=="SA3"))
  tables_for_release$pqi_results_sa3 <- pqi_table_sa3
  figures$quality_indicators_sa3 <- pqi_figure_sa3
}
# Detailed first transitions by active substance and strength.
# Non-LLT FDC strengths retained in source order, not assigned to individual
# ingredients until the original product-level strength ordering is verified.
transition_product_label <- function(i) {
  z <- prep$products[i, ]; a <- z$atc[[1]]; ing <- z$ingr[[1]]; mg <- z$mg[[1]]
  if (a == "C10AX16") return("inclisiran 284 mg/1.5 mL")
  if (z$nonllt[[1]]) {
    nm <- switch(a, C10BX03="atorvastatin + amlodipine", C10BX11="atorvastatin + perindopril arginine + amlodipine", C10BX15="atorvastatin + perindopril arginine", a)
    return(paste0("[",nm,"; recorded strength ",z$strength_text[[1]],"] (non-LLT FDC)"))
  }
  nm <- unname(ingredient_names[ing]); nm[is.na(nm)] <- ing[is.na(nm)]
  strength <- unname(mg[match(ing,names(mg))])
  if (is.null(names(mg)) && length(mg)==length(ing)) strength <- mg
  if (length(strength)!=length(ing)) strength <- rep(NA_real_,length(ing))
  lab <- paste(nm,ifelse(is.na(strength),paste0("(recorded strength ",z$strength_text[[1]],")"),paste(strength,"mg")),collapse=" + ")
  if(z$fdc[[1]]) paste0("[",lab,"] (FDC)") else lab
}
transition_product_map <- setNames(vapply(seq_len(nrow(prep$products)),transition_product_label,character(1)),prep$products$atc_strength)
transition_regimen_label <- function(x) vapply(strsplit(x," | ",fixed=TRUE),function(k) {
  z <- unname(transition_product_map[k]); stopifnot(!anyNA(z)); paste(z,collapse=" + ")
},character(1))
format_transition <- function(x) vapply(x,function(z) {
  m <- gregexpr("\\[[^]]+\\] *\\(FDC\\)",z,perl=TRUE); parts <- regmatches(z,m)
  parts <- lapply(parts,function(v) gsub(" +\\+ +","/",sub("\\] *\\(FDC\\)$","",sub("^\\[","",v))))
  regmatches(z,m) <- parts; z
},character(1),USE.NAMES=FALSE)
transition_person <- patients %>% filter(sex %in% SEXES,outcome %in% c("Switch","Add-on")) %>% mutate(sex=as.character(sex),transition=format_transition(paste(transition_regimen_label(first_from),"→",transition_regimen_label(first_to))))
stopifnot(!anyDuplicated(transition_person$E_VP_ID))
transition_detail <- transition_person %>% group_by(outcome,outcome_subcategory,transition,sex) %>% summarise(n=n(),median_days=q_or_na(elapsed_days,.5),q1_days=q_or_na(elapsed_days,.25),q3_days=q_or_na(elapsed_days,.75),.groups="drop") %>% tidyr::complete(nesting(outcome,outcome_subcategory,transition),sex=SEXES,fill=list(n=0L)) %>% group_by(outcome,outcome_subcategory,sex) %>% mutate(N=sum(n)) %>% ungroup()
transition_detail <- bind_cols(transition_detail,wilson_ci(transition_detail$n,transition_detail$N))
stopifnot(sum(transition_detail$n)==nrow(transition_person))
subcat_internal <- change_types_tbl %>% transmute(outcome=category,outcome_subcategory=subcategory,sex=as.character(sex),n=n_events,person_years,ir,ir_low,ir_high) %>% group_by(outcome,sex) %>% mutate(N=sum(n)) %>% ungroup()
subcat_internal <- bind_cols(subcat_internal,wilson_ci(subcat_internal$n,subcat_internal$N))
# Master suppression for the three switch categories.
subcat_internal <- subcat_internal %>% mutate(suppressed=small_event(n,N) | outcome_subcategory %in% c("Switch involving FDC with non-LLTs","Switch to free-dose combination","Switch to mixed combination therapy")) %>% group_by(outcome,outcome_subcategory) %>% mutate(suppressed=any(suppressed)) %>% ungroup()
# Ensure at least two hidden categories per outcome where any is hidden.
subcat_internal <- subcat_internal %>% group_by(outcome) %>% mutate(suppressed=if(sum(suppressed)==2L) suppressed | outcome_subcategory==outcome_subcategory[which.min(ifelse(suppressed,Inf,n))] else suppressed) %>% ungroup()
subcat_release <- mask_rows(subcat_internal,subcat_internal$suppressed)
transition_detail <- transition_detail %>% left_join(subcat_internal %>% select(outcome,outcome_subcategory,sex,master=suppressed),by=c("outcome","outcome_subcategory","sex"))
stopifnot(!anyNA(transition_detail$master))
# Conservative joint-sex reporting: only pairs with both counts >=5 and
# both complements >=5; omit hidden labels entirely.
transition_detail <- transition_detail %>% group_by(outcome,outcome_subcategory,transition) %>% mutate(suppressed=any(master | n<5 | N-n<5),pooled_n=sum(n)) %>% ungroup()
transition_release <- transition_detail %>% filter(!suppressed) %>% select(-master,-pooled_n)
transition_rank <- transition_detail %>% filter(!suppressed) %>% distinct(outcome,outcome_subcategory,transition,pooled_n) %>% group_by(outcome,outcome_subcategory) %>% arrange(desc(pooled_n),transition,.by_group=TRUE) %>% mutate(display_rank=row_number()) %>% filter(display_rank<=10) %>% ungroup() %>% select(-pooled_n)
transition_top <- inner_join(transition_release,transition_rank,by=c("outcome","outcome_subcategory","transition"))
tables_for_release$subcategory_reporting <- subcat_release
# Appendix table: events and rates by subcategory, small switch types combined
other_switch <- c("Switch to free-dose combination","Switch to mixed combination therapy","Switch involving FDC with non-LLTs")
change_types_combined <- change_types_tbl %>%
  mutate(subcategory=ifelse(subcategory %in% other_switch,"Other switch",subcategory)) %>%
  group_by(category,subcategory,sex) %>% summarise(n_events=sum(n_events),person_years=first(person_years),.groups="drop")
change_types_combined <- bind_cols(change_types_combined,poisson_rate_ci(change_types_combined$n_events,change_types_combined$person_years)) %>%
  group_by(category,subcategory) %>% mutate(hide=any(between(n_events,1,4))) %>% ungroup()
tables_for_release$change_types_combined <- change_types_combined %>%
  mutate(events=ifelse(hide,"S",formatC(n_events,format="d",big.mark=",")),
         ir=ifelse(hide,"S",sprintf("%.1f (%.1f–%.1f)",ir,ir_low,ir_high))) %>%
  select(category,subcategory,sex,events,ir) %>%
  pivot_wider(names_from=sex,values_from=c(events,ir),names_glue="{sex}_{.value}") %>%
  arrange(match(category,c("Switch","Add-on","Unknown change")),match(subcategory,c(taxonomy$subcategory,"Other switch")))
tables_for_release$detailed_transitions <- transition_release
tables_for_release$top10_transitions <- transition_top %>% mutate(proportion=sprintf("%.1f (%.1f–%.1f)",pct,pct_low,pct_high),time_to_change=sprintf("%.1f (%.1f–%.1f)",median_days,q1_days,q3_days)) %>% select(outcome,outcome_subcategory,display_rank,transition,sex,n,proportion,time_to_change) %>% pivot_wider(names_from=sex,values_from=c(n,proportion,time_to_change),names_glue="{sex}_{.value}") %>% arrange(outcome,outcome_subcategory,display_rank)
# Subcategories of treatment change: incidence rates and proportions
subcat_labels <- function(x) sub("Unclear treatment continuation","Unconfirmed treatment continuation",as.character(x),fixed=TRUE)
subcat_order <- c("Up-titration","Down-titration","Intraclass switch","Interclass switch","Formulation switch",
                  "Switch to fixed-dose combination (FDC)","Switch to free-dose combination","Switch to mixed combination therapy",
                  "Switch involving FDC with non-LLTs","Modification of combination therapy",
                  "Add-on as free-dose combination","Add-on of LLT as FDC","Add-on of non-LLT as FDC",
                  "Unconfirmed treatment continuation","Insufficient follow-up","Ambiguous within-class replacement")
subcat_plot <- subcat_release %>% mutate(
  suppressed=as.logical(suppressed) | is.na(ir),
  label=factor(subcat_labels(outcome_subcategory),levels=rev(subcat_order)),
  outcome=factor(as.character(outcome),levels=c("Switch","Add-on","Unknown change")),
  sex=factor(as.character(sex),levels=SEXES))
stopifnot(!anyNA(subcat_plot$label),!anyNA(subcat_plot$outcome))
make_subcat_plot <- function(value,lo,hi,xlab) {
  shown <- filter(subcat_plot,!suppressed); hidden <- distinct(filter(subcat_plot,suppressed),outcome,label)
  ggplot(shown,aes(x=.data[[value]],y=label,colour=sex,group=sex)) +
    geom_blank(data=distinct(subcat_plot,outcome,label),aes(x=0,y=label),inherit.aes=FALSE) +
    geom_errorbar(aes(xmin=.data[[lo]],xmax=.data[[hi]]),orientation="y",width=0.15,linewidth=0.65,position=position_dodge(width=0.5)) +
    geom_point(size=3,position=position_dodge(width=0.5)) +
    geom_text(data=hidden,aes(x=0,y=label,label="S"),inherit.aes=FALSE,colour="grey45") +
    facet_grid(outcome~.,scales="free_y",space="free_y") +
    scale_colour_manual(values=c(Women="#B34D76",Men="#287D8E"),breaks=SEXES) +
    labs(title="First treatment-change subcategories",x=xlab,y=NULL,colour=NULL) +
    theme_minimal(base_size=11) +
    theme(panel.grid.major.y=element_line(colour="#EEEEEE",linewidth=0.3),panel.grid.major.x=element_line(colour="#E0E0E0",linewidth=0.4),
          panel.grid.minor=element_blank(),panel.spacing=grid::unit(0.5,"lines"),strip.background=element_rect(fill="#F0F5FA",colour=NA),
          strip.text.y=element_text(angle=0,face="bold",size=10),axis.text.y=element_text(size=10,colour="#263746"),
          legend.position="top",plot.title=element_text(face="bold",hjust=0),plot.title.position="plot",
          plot.background=element_rect(fill="white",colour=NA))
}
figures$change_types <- make_subcat_plot("ir","ir_low","ir_high","Events per 1,000 person-years (95% CI)")
figures$subcategory_proportions <- make_subcat_plot("pct","pct_low","pct_high","Proportion within category (%) (95% CI)")
for (sc in unique(transition_top$outcome_subcategory)) {
  z <- filter(transition_top,outcome_subcategory==sc) %>% arrange(display_rank) %>% mutate(label=factor(transition,levels=rev(unique(transition))))
  nm <- paste0("detailed_",gsub("[^a-z0-9]+","_",tolower(sc)))
  figures[[nm]] <- ggplot(z,aes(pct,label,colour=sex)) + geom_pointrange(aes(xmin=pct_low,xmax=pct_high),orientation="y",position=position_dodge(width=.55)) + scale_y_discrete() + scale_x_continuous(limits=c(0,100)) + scale_colour_manual(values=c(Women="#B34D76",Men="#287D8E"),breaks=SEXES) + base_theme + theme(legend.position="bottom",plot.caption=element_blank()) + labs(title=sc,subtitle="Most frequent treatment transitions",x="Proportion within subcategory (%) (95% CI)",y=NULL,colour=NULL)
}
# Propagate the master subtype mask to overlapping tables.
hidden_subtypes <- unique(subcat_internal$outcome_subcategory[subcat_internal$suppressed])
for(nm in "decision_rules") {
  z <- tables_for_release[[nm]]
  if(!is.null(z)) {
    key <- intersect(c("subcategory","outcome_subcategory"),names(z))
    if(length(key)) {flag <- z[[key[1]]] %in% hidden_subtypes; z[flag,vapply(z,is.numeric,logical(1))] <- NA; z$suppressed_master <- flag; tables_for_release[[nm]] <- z}
  }
}
# Detailed transition figures.
compact <- function(key,upper,paired=FALSE) {
  figures[[key]] + scale_x_continuous(breaks=seq(0,upper,if(upper<=20) 5 else 10),expand=expansion(mult=c(.02,.03))) + coord_cartesian(xlim=c(0,upper)) + labs(x="Proportion (%) with 95% CI",subtitle=NULL) + theme(axis.text.y=element_text(size=if(paired)13 else 11,colour="black"),plot.title=element_text(size=if(paired)17 else 15,face="bold"),legend.position="bottom")
}
report_combined <- list(
  combined_detailed_A_titration=patchwork::wrap_plots(compact("detailed_up_titration",40,TRUE),compact("detailed_down_titration",40,TRUE),ncol=2,guides="collect"),
  combined_detailed_B_class_switches=patchwork::wrap_plots(compact("detailed_intraclass_switch",30,TRUE),compact("detailed_interclass_switch",30,TRUE),ncol=2,guides="collect"),
  detailed_switch_to_fdc=compact("detailed_switch_to_fixed_dose_combination_fdc_",20),
  detailed_combination_modification=compact("detailed_modification_of_combination_therapy",10),
  combined_detailed_D_add_on=patchwork::wrap_plots(compact("detailed_add_on_as_free_dose_combination",50,TRUE),compact("detailed_add_on_of_llt_as_fdc",50,TRUE),ncol=1,heights=c(7,8),guides="collect"))
report_combined <- lapply(report_combined,function(z) z & theme(legend.position="bottom"))
figures[grep("^detailed_",names(figures),value=TRUE)] <- NULL
# Formatted tables from the masked data only.
tables_for_release$time_to_change_formatted <- tables_for_release$time_to_change %>% mutate(duration=ifelse(is.na(n),"S",sprintf("%.0f [%.0f–%.0f]",median_days,q1_days,q3_days))) %>% select(outcome,sex,n,duration) %>% pivot_wider(names_from=sex,values_from=c(n,duration))
ret <- tables_for_release$leaving_cohort %>% filter(grepl("^cm_",characteristic),tolower(as.character(level)) %in% c("yes","true","1"),leave %in% c("Remained (3 years)","Left: change of insurer","Left: death or emigration")) %>% mutate(estimate=ifelse(is.na(n),"S",sprintf("%d (%.1f%%; %.1f–%.1f)",n,pct,pct_low,pct_high)),smd_95ci=ifelse(is.na(smd_vs_remained),NA_character_,sprintf("%.3f (%.3f to %.3f)",smd_vs_remained,smd_vs_remained_low,smd_vs_remained_high))) %>% select(sex,characteristic,leave,estimate,smd_vs_remained,smd_95ci) %>% pivot_wider(names_from=leave,values_from=c(estimate,smd_vs_remained,smd_95ci))
ret_age <- tables_for_release$leaving_cohort_age %>% filter(leave %in% c("Remained (3 years)","Left: change of insurer","Left: death or emigration")) %>% mutate(characteristic="Age (years), median [IQR]",estimate=ifelse(is.na(N),"S",sprintf("%.0f [%.0f–%.0f]",median,q1,q3))) %>% select(sex,characteristic,leave,estimate) %>% pivot_wider(names_from=leave,values_from=estimate,names_prefix="estimate_")
tables_for_release$leaving_cohort_formatted <- bind_rows(ret_age,ret)
for(nm in c("table1_formatted","table1_sa3_formatted")) if(!is.null(tables_for_release[[nm]])) tables_for_release[[nm]] <- filter(tables_for_release[[nm]],!characteristic %in% c("idx_intensity","canton"))
# Readable incidence and CIF tables.
tables_for_release$occurrence_formatted <- tables_for_release$occurrence %>% filter(sex %in% SEXES) %>% mutate(estimate=ifelse(is.na(n_events),"S",sprintf("%.1f (%.1f–%.1f)",ir,ir_low,ir_high))) %>% select(outcome,sex,n_events,person_years,estimate) %>% pivot_wider(names_from=sex,values_from=c(n_events,person_years,estimate))

# Consistency checks
if (!is.null(params$expected_n_persons)) stopifnot(nrow(patients)==params$expected_n_persons)
if (!is.null(params$expected_n_changes)) stopifnot(sum(transition_detail$n)==params$expected_n_changes)
n_ind <- nrow(pqi_catalogue)
stopifnot(n_ind==13L,nrow(pqi_results_main)==3L*n_ind,nrow(pqi_table_main)==n_ind)
if (sa3_available) {
  independent <- c("PQI 5","PQI 6")   # no comorbidity in the definition: identical in SA3
  stopifnot(nrow(pqi_results_sa3)==3L*n_ind,nrow(pqi_table_sa3)==n_ind,identical(filter(pqi_results_main,id %in% independent),filter(pqi_results_sa3,id %in% independent)))
}


results_index <- tibble::tribble(
  ~table, ~content, ~used_for,
  "table1", "Baseline characteristics by sex, long format with SMD", "Table 1",
  "table1_formatted", "Table 1 as printed: n (%), median [IQR]", "Table 1",
  "table1_sa3", "Baseline characteristics using SA3 comorbidity definitions", "Sensitivity analysis SA3",
  "table1_sa3_formatted", "Formatted baseline characteristics using SA3 definitions", "Sensitivity analysis SA3",
  "flowchart", "Counts for the cohort flowchart, by sex", "Flowchart",
  "followup_summary", "Analytical follow-up and overall observation with Wilson 95% CIs for proportions", "Results: study population",
  "followup_formatted", "Formatted follow-up table with Wilson 95% CIs", "Results: study population",
  "leaving_cohort", "Characteristics of persons leaving versus remaining in the cohort", "Figure: cohort retention",
  "leaving_cohort_age", "Age of persons leaving versus remaining in the cohort", "Results: cohort retention",
  "leaving_cohort_timing", "Days from index to leaving the cohort", "Results: follow-up",
  "occurrence", "First outcomes: events, person-years and incidence rates with 95% CI", "Occurrence of treatment change",
  "occurrence_age_standardised", "Directly age-standardised incidence rates by sex", "Age-adjusted description",
  "cif_landmarks", "Cumulative incidence at 6 months and 1, 2 and 3 years", "Time to treatment change",
  "rmtl", "Restricted mean time lost to each first outcome by 3 years", "Time to treatment change",
  "time_to_change", "Time to observed first outcomes; discontinuation at end of supply (without permissible gap)", "Persistence with the initial regimen",
  "pqi_results", "13 prescribing quality indicators by sex", "Prescribing quality",
  "pqi_results_sa3", "13 prescribing quality indicators using SA3 definitions", "Sensitivity analysis SA3",
  "index_llt_table1_groups", "Index LLT regimen by the Table 1 groups, by sex, age group and index year: % with Wilson 95% CIs (no counts)", "Figure: initial LLT regimens",
  "pqi_effect_measures", "PQIs 1a-11, women vs men: RR (Koopman CI), RD (Newcombe CI, percentage points) and NNT", "Prescribing quality",
  "pqi_effect_measures_sa3", "PQIs 1a-11 with SA3 definitions: RR, RD and NNT, women vs men", "Sensitivity analysis SA3",
  "sensitivity_summary", "Key estimates for main analysis, SA1 and CC", "Sensitivity analyses",
  "sa1_agreement", "Agreement of first outcomes between main analysis and SA1", "Sensitivity analyses",
  "data_checks", "Input and classification checks by sex", "Methods / limitations",
  "decision_rules", "Documented decision rules for first treatment changes", "Methods / limitations",
  "fu_reason_map", "Mapping of end-of-follow-up reasons", "Methods",
  "column_map", "Input column mapping", "Reproducibility",
  "run_notes", "Data conventions and analytical run notes", "Reproducibility",
  "first_outcome_panels", "First treatment outcomes by sex, age and index year", "Supplementary figure: first outcome",
  "incidence_panels", "Incidence rates by sex, age and index year", "Figure: incidence rates",
  "sensitivity_sa1_comparison", "Main versus SA1: event counts, person-years, incidence rates and cumulative incidence", "Supplementary Table S1",
  "sensitivity_sa3_comorbidities", "Main versus SA3: comorbidity prevalence", "Supplementary Table S2",
  "leaving_cohort_formatted", "Cohort retention table as printed", "Appendix: cohort retention",
  "subcategory_reporting", "Subcategories of treatment change: counts, rates and proportions after master suppression", "Figure: types of treatment change",
  "detailed_transitions", "Switches and add-ons by active substance and strength", "Table: treatment changes that differed; appendix",
  "top10_transitions", "Ten most frequent transitions per subcategory", "Supplementary figures",
  "time_to_change_formatted", "Time to first outcome as printed", "Table: rates and persistence",
  "occurrence_formatted", "Incidence rates as printed", "Table: rates and persistence",
  "change_types_combined", "Events and rates by subcategory; small switch types combined as Other switch", "Appendix: rates by subcategory",
  "index_regimen_panels", "Detailed initial LLT regimens by sex, age group and index year with Wilson 95% CIs", "Appendix: initial LLT regimens"
)

new_names <- setdiff(names(tables_for_release),results_index$table)
results_index <- bind_rows(results_index,tibble(table=new_names,content=new_names,used_for="Review only"))
# Retain only tables generated in the current run
results_index <- results_index %>%
  filter(table %in% names(tables_for_release))

# Verify unique entries and complete table coverage
stopifnot(
  !anyDuplicated(results_index$table),
  setequal(
    results_index$table,
    names(tables_for_release)
  )
)
results_index <- results_index %>% mutate(
  rows = vapply(tables_for_release[table], nrow, 0L), file = file.path("tables", paste0(table, ".csv")),
  note = if_else(table %in% c("pqi_results","pqi_results_sa3"), "n/N (%; Wilson 95% CI); S = suppressed.", "Counts of 1-4 suppressed; check all tables together before sharing."))

print(occurrence %>% filter(sex %in% SEXES) %>% select(outcome, sex, n_events, person_years, ir, ir_low, ir_high), n = Inf)
print(cif_landmarks %>% filter(sex %in% SEXES, day == max(params$landmarks_days)), n = Inf)
if (interactive() && isTRUE(params$preview_figures)) for (f in figures) print(f)
if (isTRUE(params$save_outputs)) {
  if (!isTRUE(params$allow_unvalidated_draft_export)) stop("Export is blocked by default. Output must be checked for small cells before it is shared. To write it, set params_override <- list(save_outputs = TRUE, allow_unvalidated_draft_export = TRUE).")
  out <- params$output_dir   # figures/, tables/ and PRIVATE/ directly in the output folder
  private <- if (is.null(params$private_dir)) file.path(out, "PRIVATE") else params$private_dir
  for (d in c(file.path(out, "tables"), file.path(out, "figures"), private)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(tables_for_release)) write.csv(tables_for_release[[nm]], file.path(out, "tables", paste0(nm, ".csv")), row.names = FALSE)
  write.csv(results_index, file.path(out, "tables", "README_tables.csv"), row.names = FALSE)

  # ============================================================
  # High-resolution figure export
  # All figures: PNG, 1200 DPI
  # ============================================================
  fig_size <- list(                       # width, height (inches)
    # Figures in the results chapter
    leaving_cohort              = c(12, 8),
    index_llt                   = c(11.5, 4.8),
    incidence_rates             = c(12, 8),
    cumulative_incidence        = c(10, 8),
    change_types                = c(12, 10),
    pqi_combined                = c(14, 9),
    sensitivity_permissible_gap = c(11, 3.8),
    # Supplementary figures
    first_outcome               = c(13, 6),
    time_to_change              = c(10, 8),
    time_density                = c(10, 7),
    subcategory_proportions     = c(12, 10),
    quality_indicators_sa3      = c(14, 11),
    combined_detailed_A_titration      = c(16, 6),
    combined_detailed_B_class_switches = c(16, 6),
    detailed_switch_to_fdc             = c(12, 6),
    detailed_combination_modification  = c(12, 5),
    combined_detailed_D_add_on         = c(12, 10)
  )
  figures_to_export <- c(figures, report_combined)

  stopifnot(
    !anyDuplicated(names(figures_to_export)),
    all(names(figures_to_export) %in% names(fig_size))
  )

  # Export sequentially to limit memory consumption
  for (nm in names(figures_to_export)) {

    sz <- fig_size[[nm]]

    message("Exporting figure: ", nm)

    figure_filename <- paste0("fig_", nm, ".png")

    ggsave(
      filename = file.path(
        out,
        "figures",
        figure_filename
      ),
      plot = figures_to_export[[nm]],
      width = sz[1],
      height = sz[2],
      units = "in",
      dpi = 1200,
      bg = "white"
    )

    invisible(gc())
  }

  message(
    "Figure export completed: ",
    length(figures_to_export),
    " PNG files at 1200 DPI."
  )
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    hs <- openxlsx::createStyle(fontName="Times New Roman",fontSize=11,textDecoration = "bold", fgFill = "#E8EEF4",wrapText=TRUE)
    openxlsx::modifyBaseFont(wb,fontName="Times New Roman",fontSize=11)
    sheets <- c(README = list(results_index %>% select(table, content, used_for, rows, note)), tables_for_release)
    for (nm in names(sheets)) {
      sn <- substr(nm, 1, 31)
      if(sn %in% names(wb)) sn <- paste0(substr(nm,1,25),"_",length(names(wb)))
      openxlsx::addWorksheet(wb, sn); openxlsx::writeData(wb, sn, as.data.frame(sheets[[nm]]), headerStyle = hs)
      openxlsx::freezePane(wb, sn, firstRow = TRUE); openxlsx::setColWidths(wb, sn, cols = seq_along(sheets[[nm]]), widths = "auto")
      for(j in grep("smd",names(sheets[[nm]]),ignore.case=TRUE)) {
        v <- sheets[[nm]][[j]]; if(is.numeric(v)) {
          openxlsx::addStyle(wb,sn,openxlsx::createStyle(numFmt="0.000"),rows=seq_len(nrow(sheets[[nm]]))+1L,cols=j,stack=TRUE)
          rr <- if (grepl("_(low|high)$", names(sheets[[nm]])[j])) integer(0) else which(!is.na(v)&abs(v)>=.1)+1L
          if(length(rr)) openxlsx::addStyle(wb,sn,openxlsx::createStyle(textDecoration="bold"),rows=rr,cols=j,stack=TRUE)
        }
      }
    }
    openxlsx::saveWorkbook(wb, file.path(out, "results_REVIEW_ONLY.xlsx"), overwrite = TRUE)
  } else message("Package openxlsx not installed: workbook skipped; the CSV files in tables/ hold the same content.")
  # product list (no persons; counts of dispensings) stays private until checked
  write.csv(atc_strength_review, file.path(private, "atc_strength_review_PRIVATE.csv"), row.names = FALSE)
  # Detailed cumulative incidence estimates:
  # Internal use only due to potential disclosure
  # through successive time-point differences.

  write.csv(
    cif_curves,
    file.path(private, "cif_curves_PRIVATE.csv"),
    row.names = FALSE
  )
  message("Results written to ", out, " (", length(tables_for_release), " tables, ", length(figures), " figures).")
  capture.output(cat("Run:", format(Sys.time()), "\nScript: first_treatment_change_sex_quality_final.R\n"), print(run_notes, n = Inf), str(params[setdiff(names(params), "cols")]),
                 print(column_map, n = Inf), sessionInfo(), file = file.path(out, "reproducibility.txt"))
}


# 15 | BEFORE INTERPRETING OR PUBLISHING -------------------------------------------
#  1 Read `column_map` and `run_notes` once: right columns? supply end and
#    episode end read as expected (AdhereR settings)?
#  2 Look at `data_checks` and `decision_rules` (special cases).
#  3 Review `review_cases` and the manual-review sample (manual review module).
#  4 Report incidence rates and the cumulative incidence as the main measures;
#    age-standardised rates are supplementary. No hypothesis tests.
#  5 Compare SA1, SA3, SA-R and CC with the main analysis; report all.
#  6 Prescribing indicators are claims-based; not individual guideline adherence.
#  7 Check every exported cell (>= 5 persons; complementary cells; figures).
#  8 Never export `patients`, `changes`, `review_cases` or anything in PRIVATE/.
# Sources: ESC/EAS 2019 dyslipidaemia guidelines (doi:10.1093/eurheartj/ehz455);
# 2018 AHA/ACC cholesterol guideline (doi:10.1016/j.jacc.2018.11.003); Ose 2000
# (simvastatin 80 mg); IHAMZ; FOPH Spezialitaetenliste; WHO ATC/DDD index 2026.


# 16 | SENSITIVITY ANALYSIS SA-R: THE SAME INITIAL REGIMEN ---------------------------
# Question: do the sex differences in the first outcome remain when women and men
# who started the same kind of treatment are compared? Cumulative incidence
# (Aalen-Johansen, same competing events as the main analysis) at three years,
# separately for each initial LLT regimen. Estimated only for regimens with at
# least 20 women and 20 men. "S" = suppressed in both sexes.
if (isTRUE(params$run_sensitivity)) {
  sar_min_per_sex <- 20L
  sar_outcomes <- c("Discontinuation", "Switch", "Add-on", "Unknown change")
  sar_regimens <- c("High-intensity statin", "Moderate-intensity statin", "Low-intensity statin",
                    "Fixed-dose combination", "Ezetimibe", "Fibrate", "PCSK9 mAb")   # shown in the figure and table
  sar_persons <- two_sexes(patients) %>% mutate(regimen = as.character(regimen_cat))
  sar_size <- sar_persons %>% count(regimen, sex, .drop = FALSE) %>% group_by(regimen) %>%
    summarise(estimable = min(n) >= sar_min_per_sex, .groups = "drop")
  sar_cif <- bind_rows(lapply(intersect(sar_regimens, sar_size$regimen[sar_size$estimable]), function(g) {
    z <- filter(sar_persons, regimen == g)
    cif_at(cif_by_sex(z), z, times = max(params$landmarks_days)) %>% mutate(regimen = g, .before = 1)
  })) %>% filter(outcome %in% sar_outcomes) %>%
    left_join(sar_persons %>% count(regimen, sex, outcome, name = "n_events"), by = c("regimen", "sex", "outcome")) %>%
    group_by(regimen, outcome) %>%
    mutate(hide = any(is.na(cif) | coalesce(n_events, 0L) < params$min_report_n)) %>% ungroup() %>%
    # Additional cells suppressed manually (fixed list: check again if the data change)
    mutate(hide = hide | regimen == "PCSK9 mAb" |
             (outcome == "Add-on" & regimen %in% c("Low-intensity statin", "Fixed-dose combination", "Fibrate")),
           outcome = factor(outcome, levels = sar_outcomes))

  figure_initial_regimen <- ggplot(filter(sar_cif, !hide), aes(100 * cif, regimen, colour = sex, group = factor(sex, levels = c("Men", "Women")))) +
    geom_errorbar(aes(xmin = 100 * lower, xmax = 100 * upper), orientation = "y", width = 0.3, linewidth = 0.65, position = position_dodge(width = 0.5)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    geom_text(data = distinct(filter(sar_cif, hide), outcome, regimen), aes(x = 0, y = regimen, label = "S"), inherit.aes = FALSE, colour = "grey45") +
    facet_wrap(~ outcome, nrow = 1, scales = "free_x") + expand_limits(x = 0) +
    scale_colour_manual(values = c(Women = "#B34D76", Men = "#287D8E")) +
    scale_y_discrete(limits = rev(sar_regimens)) +
    labs(x = "Three-year cumulative incidence, % (95% CI)", y = NULL, colour = NULL) +
    theme_minimal(base_size = 11) +
    theme(aspect.ratio = 1.3, legend.position = "bottom", panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "#EEEEEE", linewidth = 0.3), panel.spacing = grid::unit(1, "lines"),
          strip.background = element_rect(fill = "#F0F5FA", colour = NA), strip.text = element_text(face = "bold", size = 11),
          axis.text.y = element_text(size = 10, colour = "#263746"), axis.title.x = element_text(margin = margin(t = 10)),
          plot.background = element_rect(fill = "white", colour = NA))

  cif_by_initial_regimen <- sar_cif %>%
    mutate(regimen = factor(regimen, levels = sar_regimens),
           estimate = ifelse(hide, "S", sprintf("%.1f (%.1f-%.1f)", 100 * cif, 100 * lower, 100 * upper))) %>%
    select(Outcome = outcome, `Initial LLT regimen` = regimen, sex, estimate) %>%
    pivot_wider(names_from = sex, values_from = estimate) %>%
    arrange(Outcome, `Initial LLT regimen`)

  if (isTRUE(params$save_outputs)) {
    ggsave(file.path(params$output_dir, "figures", "Figure_3year_initial_LLT.png"), figure_initial_regimen,
           width = 13, height = 5.5, units = "in", dpi = 1200, bg = "white")
    write.csv2(cif_by_initial_regimen, file.path(params$output_dir, "tables", "cif_by_initial_regimen.csv"), row.names = FALSE)
  }
}

# 17 | FIGURE: MANUAL VALIDATION OF THE TREATMENT OUTCOMES ------------------------
# Draws the aggregate tables that Step B of the manual review writes to
# <output_dir>/tables/ (cells <5 already suppressed there). Nothing is recalculated
# and no patient-level file is opened. Suppressed estimates are labelled "S".
#   Panel A  manual_review_ac1_algorithm.csv    AC1, algorithm vs reviewer
#   Panel B  manual_review_accuracy.csv         PPV by classified outcome and sex
#   Panel C  manual_review_unknown_by_sex.csv   unknown changes classified as switch
#   Panel D  manual_review_cohort_estimate.csv  reviewer-based incidence
# The manual review needs the results of this script, so on a first run the tables
# do not exist yet and the figure is skipped. Run again after every Step B:
#   make_validation_figure(params$output_dir)
make_validation_figure <- function(out_dir, dpi = 1200) {
  tab <- c("ac1_algorithm", "accuracy", "unknown_by_sex", "cohort_estimate")
  files <- setNames(file.path(out_dir, "tables", paste0("manual_review_", tab, ".csv")), tab)
  if (!all(file.exists(files))) {
    message("Validation figure skipped; not found: ", paste(basename(files[!file.exists(files)]), collapse = ", "),
            ".\n  Run Step B of the manual review, then make_validation_figure(params$output_dir).")
    return(invisible(NULL))
  }
  read_tab <- function(name) read.csv(files[[name]], stringsAsFactors = FALSE, check.names = FALSE)
  ac1_tab <- read_tab("ac1_algorithm"); est_tab <- read_tab("cohort_estimate")
  ppv_strata <- c("Switch (classified)" = "Switch", "Add-on (classified)" = "Add-on",
                  "Discontinuation (classified)" = "Discontinuation", "No change (classified)" = "No treatment change")

  # Data for the four panels
  ac1 <- ac1_tab %>% mutate(group = ifelse(sex == "All", "Overall", sex)) %>%
    transmute(category = group, group, est = ac1, low = ac1_low, high = ac1_high)
  overall <- ac1_tab %>% filter(sex == "All")
  overall_agreement <- if (nrow(overall) == 1L && !is.na(overall$agreement_pct))
    sprintf("Overall agreement: %.1f%% (%d/%d; 95%% CI %.1f-%.1f%%)", overall$agreement_pct, as.integer(overall$n_agree),
            as.integer(overall$n), overall$agreement_low, overall$agreement_high) else "Overall agreement: S"
  ppv <- read_tab("accuracy") %>% filter(stratum %in% names(ppv_strata)) %>%
    transmute(category = unname(ppv_strata[stratum]), group = sex, est = ppv_pct, low = ppv_low, high = ppv_high)
  unknown_switch <- read_tab("unknown_by_sex") %>% filter(group == "Unknown change, all subcategories") %>%
    transmute(category = sex, group = sex, est = pct, low = pct_low, high = pct_high)
  incidence <- est_tab %>% filter(category %in% c("Switch", "Add-on")) %>%
    transmute(category, group = sex, est = estimated_pct, low = pct_low, high = pct_high)
  n_behind <- est_tab$n_reviewed_behind_estimate
  n_reviewed_text <- if (anyNA(n_behind)) "Based on final classifications after manual review" else
    paste0("Based on final classifications of ", format(sum(n_behind), big.mark = ","), " reviewed individuals")

  # Appearance (same colours for women and men as in the other figures)
  cols <- c(Women = "#B34D76", Men = "#287D8E", Overall = "#3D4A5C")
  shapes <- c(Women = 16, Men = 15, Overall = 18)
  base <- 11
  fmt_ci <- function(e, l, h, digits) {
    f <- function(x) formatC(x, format = "f", digits = digits)
    ifelse(is.na(e), "S", paste0(f(e), " (", f(l), "-", f(h), ")"))
  }
  # Forest panel: one row per category; women above men within a row
  forest_panel <- function(d, levels, xlab, xlim, breaks, digits, title, subtitle, dodge = 0, legend = FALSE) {
    if (any(c(d$low, d$high) < xlim[1] | c(d$low, d$high) > xlim[2], na.rm = TRUE))
      message("Note: values outside the axis range of '", title, "'; adjust xlim.")
    d <- d %>% filter(category %in% levels) %>%
      mutate(pos = match(category, rev(levels)) + dodge * case_when(group == "Women" ~ 1, group == "Men" ~ -1, TRUE ~ 0),
             label = fmt_ci(est, low, high, digits), group = factor(group, levels = names(cols)))
    label_x <- xlim[2] + diff(xlim) * 0.06
    p <- ggplot(d, aes(x = est, y = pos, colour = group, shape = group)) +
      geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.15, linewidth = 0.6, na.rm = TRUE, key_glyph = "path") +
      geom_point(size = 2.6, na.rm = TRUE) +
      geom_text(aes(x = label_x, label = label), hjust = 0, size = base / 3.2, show.legend = FALSE) +
      annotate("text", x = label_x, y = length(levels) + 0.6, label = "Estimate (95% CI)",
               hjust = 0, fontface = "bold", size = base / 3.4, colour = "grey30") +
      scale_colour_manual(values = cols, limits = names(cols), drop = FALSE) +
      scale_shape_manual(values = shapes, limits = names(cols), drop = FALSE) +
      scale_y_continuous(breaks = seq_along(levels), labels = rev(levels), limits = c(0.5, length(levels) + 0.7)) +
      scale_x_continuous(breaks = breaks) + coord_cartesian(xlim = xlim, clip = "off") +
      labs(x = xlab, title = title, subtitle = subtitle) +
      theme_minimal(base_size = base) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
            axis.line.x = element_line(colour = "grey40"), axis.ticks.x = element_line(colour = "grey40"),
            axis.title.y = element_blank(), axis.text.y = element_text(colour = "grey15", size = base),
            plot.title = element_text(face = "bold", size = base + 2), plot.title.position = "plot",
            plot.subtitle = element_text(colour = "grey35", size = base - 1), plot.margin = margin(8, 110, 8, 8))
    if (legend) p else p + guides(colour = "none", shape = "none")   # one legend only (panel A)
  }

  pA <- forest_panel(ac1, c("Overall", "Women", "Men"), "AC1", c(0.80, 1.00), seq(0.80, 1.00, 0.05), 2,
                     "A   Agreement between classifications", overall_agreement, legend = TRUE)
  pB <- forest_panel(ppv, unname(ppv_strata), "PPV (%)", c(55, 100), seq(60, 100, 10), 0,
                     "B   Positive predictive value", "Algorithm classifications compared with manual review", dodge = 0.15)
  pC <- forest_panel(unknown_switch, SEXES, "Proportion of unknown changes (%)", c(40, 100), seq(40, 100, 10), 1,
                     "C   Unknown changes classified as switches", "Initial manual review of unknown treatment changes")
  pD <- forest_panel(incidence, c("Switch", "Add-on"), "Incidence proportion (%)", c(0, 22), seq(0, 20, 5), 1,
                     "D   Estimated incidence after manual review", n_reviewed_text, dodge = 0.15)
  fig <- (pA | pB) / (pC | pD) + plot_layout(guides = "collect") +
    plot_annotation(
      title = "Manual validation of treatment outcomes",
      caption = "Points represent estimates; horizontal lines represent 95% confidence intervals. S, suppressed because of small numbers.",
      theme = theme(plot.title = element_text(face = "bold", size = base + 8),
                    plot.caption = element_text(hjust = 0, colour = "grey35", size = base - 1))) &
    theme(legend.position = "bottom", legend.justification = "center",
          legend.title = element_blank(), legend.text = element_text(size = base))

  dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
  fig_file <- file.path(out_dir, "figures", "manual_review_validation")
  ggsave(paste0(fig_file, ".png"), fig, width = 13, height = 8.5, dpi = dpi, bg = "white")
  ggsave(paste0(fig_file, ".pdf"), fig, width = 13, height = 8.5, bg = "white")
  message("Validation figure written to: ", fig_file, ".png / .pdf")
  invisible(fig)
}
if (isTRUE(params$save_outputs)) make_validation_figure(params$output_dir)
