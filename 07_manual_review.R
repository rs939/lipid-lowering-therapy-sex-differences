#=======================================================================================
# 07 - MANUAL REVIEW OF THE FIRST TREATMENT OUTCOMES
#=======================================================================================
# Purpose : Validate the classification algorithm. A stratified random sample of dispensing
#           histories is classified by one or two reviewers who do not see the result of the
#           algorithm, and the classifications are compared.
# Input   : first_change_results_PRIVATE.rds (written by 06_main_analysis.R)
# Output  : review packets (PDF), assessment forms (Excel) and key in review_dir (private);
#           aggregate tables (counts of 1-4 suppressed) and the validation figure in main_dir
#
# Steps   : A         draw the sample and write packets and forms
#           progress  show how many pages are done
#           B         analyse the completed forms
# With step = "auto" the script shows the progress, or runs Step B once the form of
# reviewer 1 is complete. A sample is only drawn with step = "A", and an existing sample is
# never overwritten.
#
# Agreement is measured with Gwet's AC1 (Gwet 2008, Br J Math Stat Psychol 61:29-48).


# 1 | SETTINGS ----------------------------------------------------------------
source("00_setup.R")
out_dir      <- main_dir
results_file <- file.path(out_dir, "PRIVATE", "first_change_results_PRIVATE.rds")
review_dir   <- file.path(out_dir, "PRIVATE", "manual_review")   # Folder of the review sample
step         <- "auto"                                           # "auto", "A", "progress" or "B"

# Sample design (change only before the sample is drawn)
n_uncertain   <- 20      # per stratum and sex: unknown changes and decision-rule cases
n_validation  <- 25      # per stratum and sex: classified switches and add-ons
n_negative    <- 10      # per stratum and sex: discontinuation and no change
double_review_fraction <- 0.20   # share of each stratum that is seen by reviewer 2 as well
day_tolerance <- 7       # change days within +/- 7 days count as the same change
seed          <- 20261210


# 2 | PACKAGES ------------------------------------------------------------------
library(grid)
has_openxlsx <- TRUE   # loaded in 00_setup.R


# 3 | REFERENCE LISTS AND SMALL HELPERS (same as in the main script) --------------
SEXES <- c("Women", "Men")
ingredient_names <- c(
  C10AA01 = "simvastatin", C10AA02 = "lovastatin", C10AA03 = "pravastatin", C10AA04 = "fluvastatin",
  C10AA05 = "atorvastatin", C10AA07 = "rosuvastatin", C10AA08 = "pitavastatin", C10AB02 = "bezafibrate",
  C10AB04 = "gemfibrozil", C10AB05 = "fenofibrate", C10AC01 = "colestyramine", C10AC02 = "colestipol",
  C10AC04 = "colesevelam", C10AC = "divistyramine", C10AD02 = "nicotinic acid",
  C10AD06 = "acipimox", C10AX06 = "omega-3 fatty acids", C10AX09 = "ezetimibe", C10AX12 = "lomitapide",
  C10AX13 = "evolocumab", C10AX14 = "alirocumab", C10AX15 = "bempedoic acid", C10AX16 = "inclisiran",
  C10AX17 = "evinacumab")
name_of <- function(codes) { out <- unname(ingredient_names[codes]); out[is.na(out)] <- codes[is.na(out)]; out }
drug_class <- function(ing) dplyr::case_when(
  startsWith(ing, "C10AA") ~ "Statin", startsWith(ing, "C10AB") ~ "Fibrate",
  startsWith(ing, "C10AC") ~ "Bile acid sequestrant", startsWith(ing, "C10AD") ~ "Nicotinic acid",
  ing == "C10AX09" ~ "Ezetimibe", ing %in% c("C10AX13", "C10AX14") ~ "PCSK9 mAb",
  ing == "C10AX16" ~ "Inclisiran", ing == "C10AX15" ~ "Bempedoic acid", ing == "C10AX06" ~ "Omega-3",
  TRUE ~ "Other LLT")
wilson_ci <- function(x, n, conf = 0.95) {
  z <- qnorm(1 - (1 - conf) / 2); p <- ifelse(n > 0, x / n, NA_real_)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n); half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(pct = 100 * p, pct_low = 100 * pmax(0, centre - half), pct_high = 100 * pmin(1, centre + half))
}
suppress_small <- function(df, count_cols, min_n = 5) {      # cells 1-4 hidden with their row
  if (is.null(df) || !nrow(df) || !length(count_cols)) return(df)
  small <- rep(FALSE, nrow(df))
  for (cc in count_cols) small <- small | (!is.na(df[[cc]]) & df[[cc]] > 0 & df[[cc]] < min_n)
  num <- names(df)[vapply(df, is.numeric, logical(1))]
  df[small, num] <- NA; df$suppressed_small_cell <- small; df
}

REVIEW_CATEGORIES <- c("Switch", "Add-on", "Unknown (cannot classify)",
                       "No change before end of observation", "Discontinuation first (>gap days without the initial treatment)")
SUBCATEGORIES <- c(  # switch and add-on subcategories
  "Up-titration", "Down-titration", "Intraclass switch", "Interclass switch", "Formulation switch",
  "Modification of combination therapy", "Switch to free-dose combination", "Switch to fixed-dose combination (FDC)", "Switch involving FDC with non-LLTs", "Switch to mixed combination therapy",
  "Add-on as free-dose combination", "Add-on of LLT as FDC", "Add-on of non-LLT as FDC")
review_lists <- list(
  category = REVIEW_CATEGORIES,
  subcategory = c(SUBCATEGORIES, "Not applicable"),
  initial_drug_after_change = c("Continued", "Stopped", "Partly continued (combination)", "Cannot tell", "Not applicable"),
  new_drug_dispensings = c("More than once", "Once", "No new drug (same drug or strength only)", "Cannot tell", "Not applicable"),
  confidence = c("Certain", "Probable", "Uncertain"),
  main_difficulty = c("None", "Overlapping supplies", "Change during the remaining supply of the initial drug",
                      "New drug dispensed only once", "Follow-up ends soon after the change", "Strength missing or unclear",
                      "Irregular refills or gaps", "Product or formulation unclear", "Other (explain in comment)"))
review_codebook <- tribble(
  ~field, ~question, ~how_to_fill,
  "review_id", "Case to review", "Pre-filled. Matches the page header in the review packet.",
  "packet_page", "Page in the review packet", "Pre-filled.",
  "change_day", "On which day did the FIRST change of the initial regimen happen?", "Whole number of days since day 0 (x axis). Leave empty if there was no change. Discontinuation, or one drug of a combination stopped: the last day covered by supply (end of the bar), without the permissible gap.",
  "category", "What was the first event?", "Choose one. Discontinuation first: the supply of the initial treatment (including the dashed extension of the permissible gap) ran out before any change.",
  "subcategory", "Which type of switch or add-on?", "Label from the operational definitions; 'Not applicable' for Unknown, no change or discontinuation.",
  "initial_drug_after_change", "Was the initial drug dispensed again after the change?", "Continued = the initial drug is dispensed again after the change day, before its supply plus the permissible gap ran out.",
  "new_drug_dispensings", "How often was the new drug dispensed?", "Count the ticks in the new drug's lane up to the end of observation.",
  "confidence", "How sure are you?", "Certain = any reviewer would agree; Probable = most likely; Uncertain = could go either way.",
  "main_difficulty", "What made it hard (if anything)?", "The single most important reason; 'None' if it was clear.",
  "comment", "Anything else", "Free text, no names or identifiers.",
  "reviewer", "Your initials", "e.g. AB",
  "date_reviewed", "Date", "YYYY-MM-DD",
  "adjudicated_category", "Final category after the adjudication meeting", "Only for cases discussed at the meeting; leave empty otherwise.",
  "adjudicated_subcategory", "Final subcategory after the adjudication meeting", "As above.")

say <- function(...) cat(..., "\n", sep = "")
box <- function(title, lines) {
  cat("\n", strrep("=", 78), "\n  ", title, "\n", strrep("-", 78), "\n", sep = "")
  cat(paste0("  ", lines), sep = "\n"); cat(strrep("=", 78), "\n", sep = "")
}
f_review <- function(x) file.path(review_dir, x)
FILES <- list(key = "review_key_PRIVATE.rds", data = "review_data_PRIVATE.rds",
              packet_r1 = "review_packet_reviewer1.pdf", packet_r2 = "review_packet_reviewer2.pdf",
              form_r1 = "assessment_form_reviewer1", form_r2 = "assessment_form_reviewer2",
              adjudication = "review_packet_adjudication_UNBLINDED.pdf", sampling = "sampling_table.csv",
              analysis = "manual_review_analysis_PRIVATE.rds")
form_file <- function(r) {                     # Excel form, or CSV when openxlsx was missing
  f <- f_review(paste0(if (r == 1) FILES$form_r1 else FILES$form_r2, c(".xlsx", ".csv")))
  f <- f[file.exists(f)]; if (length(f)) f[1] else NULL
}


# 4 | WHO IS REVIEWED (strata) -----------------------------------------------------
review_stratum <- function(x) {
  # a first switch or add-on that needed a documented decision rule (D-rules):
  # the definitions do not name the situation, so these are reviewed as "uncertain"
  rule <- x$outcome %in% c("Switch", "Add-on") & nzchar(coalesce(x$first_flag, "")) &
    !grepl("combination (stopped|continued)", coalesce(x$first_flag, ""))
  tibble(
    stratum = case_when(
      x$outcome == "Unknown change" ~ paste0("Unknown: ", x$outcome_subcategory),
      rule ~ paste0(x$outcome, ": decision rule (", x$outcome_subcategory, ")"),
      x$outcome %in% c("Switch", "Add-on") ~ paste0(x$outcome, " (classified)"),
      x$outcome == "Discontinuation" ~ "Discontinuation (classified)",
      TRUE ~ "No change (classified)"),
    stratum_type = case_when(
      x$outcome == "Unknown change" | rule ~ "uncertain",
      x$outcome %in% c("Switch", "Add-on") ~ "validation",
      TRUE ~ "negative"))
}
algorithm_category <- function(x) case_when(
  x$outcome == "Switch" ~ "Switch", x$outcome == "Add-on" ~ "Add-on",
  x$outcome == "Unknown change" ~ "Unknown (cannot classify)",
  x$outcome == "Discontinuation" ~ REVIEW_CATEGORIES[5],
  TRUE ~ REVIEW_CATEGORIES[4])


# 5 | THE TREATMENT SEQUENCE PAGE -------------------------------------------------------
supply_runs <- function(start, end) {
  if (!length(start)) return(tibble(run_start = integer(), run_end = integer()))
  o <- order(start); s <- start[o]; e <- end[o]; out <- list(); cs <- s[1]; ce <- e[1]
  for (i in seq_along(s)[-1]) { if (s[i] <= ce + 1L) ce <- max(ce, e[i]) else { out[[length(out) + 1]] <- c(cs, ce); cs <- s[i]; ce <- e[i] } }
  out[[length(out) + 1]] <- c(cs, ce)
  tibble(run_start = vapply(out, `[`, 0L, 1), run_end = vapply(out, `[`, 0L, 2))
}
end_reason_text <- function(r) case_when(
  grepl("Change of insurer", r) ~ "insurance ended (change of insurer)",
  grepl("Death or emigration", r) ~ "death or emigration",
  r == "Completed 3-year follow-up" ~ "3 years after day 0",
  TRUE ~ "end of observation")

sequence_plot <- function(d, pt, review_id, page, n_pages, grace, show_algorithm = FALSE) {
  index <- d$index_date[1]; end_day <- as.integer(pt$censor_date - index)
  d <- d %>% mutate(n_llt = lengths(ingr), row = row_number())
  long <- d %>% tidyr::unnest_longer(ingr, values_to = "ingredient") %>% mutate(
    day = as.integer(rx_date - index), end = as.integer(end_of_supply - index),
    mg = mapply(function(s, i) if (!is.null(s) && i %in% names(s)) s[[i]] else NA_real_, strength, ingredient),
    product_type = case_when(mixed ~ "Combination with a non-LLT drug", n_llt > 1 ~ "Fixed-dose combination of LLTs",
                             TRUE ~ "Single-ingredient product"))
  first_day <- long %>% group_by(ingredient) %>% summarise(f = min(day), .groups = "drop")
  initial <- unique(long$ingredient[long$day == 0])
  lanes <- first_day %>% mutate(init = ingredient %in% initial) %>% arrange(desc(init), f, ingredient) %>%
    mutate(lane = rev(seq_len(n())), label = paste0(name_of(ingredient), "\n(", drug_class(ingredient), ")", ifelse(init, "\ninitial", "")))
  long <- long %>% left_join(lanes %>% select(ingredient, lane), by = "ingredient")
  known <- long %>% filter(!is.na(end))
  xmax <- max(end_day, long$day) + 20
  runs <- known %>% group_by(ingredient, lane) %>% group_modify(~ supply_runs(.x$day, .x$end)) %>%
    mutate(next_start = lead(run_start, default = NA_integer_)) %>% ungroup() %>%
    mutate(gap_from = run_end + 1, gap_to = pmin(run_end + 1 + grace, coalesce(next_start, Inf), end_day + 1)) %>%
    filter(gap_to > gap_from)
  long <- long %>% arrange(lane, day) %>% group_by(lane) %>%
    mutate(show_label = row_number() == 1 | is.na(mg) | coalesce(mg != lag(mg), TRUE)) %>% ungroup()
  g <- ggplot() +
    geom_vline(xintercept = 0, colour = "grey55") +
    geom_vline(xintercept = end_day, colour = "black", linewidth = 0.6) +
    geom_rect(data = known, aes(xmin = day, xmax = end + 1, ymin = lane - 0.28, ymax = lane + 0.28, fill = product_type), alpha = 0.55) +
    geom_segment(data = runs, aes(x = gap_from, xend = gap_to, y = lane, yend = lane), linetype = "22", linewidth = 0.6) +
    geom_segment(data = long, aes(x = day, xend = day, y = lane - 0.36, yend = lane + 0.36), linewidth = 0.55) +
    geom_label(data = long %>% filter(show_label), aes(x = day, y = lane + 0.47, label = ifelse(is.na(mg), "? mg", paste(format(mg, trim = TRUE), "mg"))),
               size = 2.6, vjust = 0, label.size = 0.15, label.padding = unit(0.08, "lines"), fill = "white") +
    annotate("text", x = end_day, y = max(lanes$lane) + 0.85, label = paste0("End of observation: day ", end_day, "\n", end_reason_text(pt$censor_reason)),
             hjust = 1.02, size = 2.8, vjust = 1) +
    scale_y_continuous(breaks = lanes$lane, labels = lanes$label) +
    scale_x_continuous(breaks = seq(0, xmax, 90), minor_breaks = seq(0, xmax, 30)) +
    coord_cartesian(xlim = c(-15, xmax), ylim = c(0.4, max(lanes$lane) + 0.9), expand = FALSE) +
    scale_fill_manual(values = c("Single-ingredient product" = "#4C78A8", "Fixed-dose combination of LLTs" = "#E45756",
                                 "Combination with a non-LLT drug" = "#B279A2"), drop = FALSE) +
    labs(title = paste0("Review ID ", review_id, "   (page ", page, " of ", n_pages, ")"),
         subtitle = paste("Bars: days covered by supply | ticks: dispensing days | label: strength at first dispensing and at every change (? = unknown)",
                          paste0("| dashed: uncovered days, drawn up to the ", grace, "-day permissible gap"), sep = "\n"),
         x = "Days since the first LLT dispensing (day 0)", y = NULL, fill = NULL) +
    theme_minimal(base_size = 9) + theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
                                         plot.title = element_text(face = "bold", size = 12), plot.background = element_rect(fill = "white", colour = NA))
  if (show_algorithm && !is.na(pt$alg_change_day)) {
    g <- g + geom_vline(xintercept = pt$alg_change_day, colour = "#D62728", linetype = "dashed") +
      annotate("text", x = pt$alg_change_day, y = 0.5, label = paste0(" Algorithm: ", pt$algorithm_category, "\n ", coalesce(pt$outcome_subcategory, "")),
               hjust = 0, vjust = 0, size = 2.8, colour = "#D62728")
  }
  tab <- d %>% transmute(day = as.integer(rx_date - index), product = product,
                         content = vapply(seq_along(ingr), function(k) { i <- ingr[[k]]; s <- strength[[k]]
                         paste(paste0(name_of(i), ifelse(i %in% names(s), paste0(" ", s[i]), "")), collapse = " + ") }, ""),
                         covers_to = ifelse(is.na(end_of_supply), "unknown", as.character(as.integer(end_of_supply - index)))) %>% arrange(day)
  wide <- nrow(tab) <= 34
  wp <- if (wide) 46 else 27; wc <- if (wide) 40 else 31
  fmt <- paste0("%5s  %-", wp, "s  %-", wc, "s  %s")
  lines <- c(sprintf(fmt, "Day", "Product", "LLT content (mg)", "Supply to day"),
             sprintf(fmt, tab$day, substr(tab$product, 1, wp), substr(tab$content, 1, wc), tab$covers_to))
  list(plot = g, lines = lines)
}

write_packet <- function(file, cases, rx, grace, show_algorithm = FALSE) {
  rx_by <- split(rx, rx$E_VP_ID)
  pdf(file, width = 11.69, height = 8.27, onefile = TRUE)
  on.exit(dev.off())
  for (k in seq_len(nrow(cases))) {
    pt <- cases[k, ]
    sp <- sequence_plot(rx_by[[pt$E_VP_ID]], pt, pt$review_id, k, nrow(cases), grace, show_algorithm = show_algorithm)
    grid.newpage()
    nl <- length(sp$lines); split_at <- if (nl > 34) ceiling(nl / 2) else nl
    pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.58, 0.42), "npc"))))
    print(sp$plot, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
    fs <- if (nl > 34) 6 else 7.5
    grid.text(paste(sp$lines[seq_len(split_at)], collapse = "\n"), x = 0.02, y = 0.97, just = c("left", "top"),
              gp = gpar(fontfamily = "mono", fontsize = fs))
    if (split_at < nl) grid.text(paste(c(sp$lines[1], sp$lines[(split_at + 1):nl]), collapse = "\n"), x = 0.50, y = 0.97,
                                 just = c("left", "top"), gp = gpar(fontfamily = "mono", fontsize = fs))
    popViewport(2)
  }
  invisible(file)
}


# 6 | THE ASSESSMENT FORM -------------------------------------------------------------
write_form <- function(file, cases, reviewer_label) {
  form <- tibble(review_id = cases$review_id, packet_page = seq_len(nrow(cases)),
                 change_day = NA_integer_, category = NA_character_, subcategory = NA_character_,
                 initial_drug_after_change = NA_character_, new_drug_dispensings = NA_character_,
                 confidence = NA_character_, main_difficulty = NA_character_, comment = NA_character_,
                 reviewer = NA_character_, date_reviewed = NA_character_,
                 adjudicated_category = NA_character_, adjudicated_subcategory = NA_character_)
  if (!has_openxlsx) {
    write.csv(form, paste0(file, ".csv"), row.names = FALSE, na = "")
    write.csv(review_codebook, paste0(file, "_codebook.csv"), row.names = FALSE)
    return(invisible(paste0(file, ".csv")))
  }
  validate <- function(...) withCallingHandlers(openxlsx::dataValidation(...), warning = function(w)
    if (grepl("argument not used by format", conditionMessage(w))) invokeRestart("muffleWarning"))
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Assessment"); openxlsx::addWorksheet(wb, "Codebook"); openxlsx::addWorksheet(wb, "Lists")
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDE7F0", wrapText = TRUE, valign = "top", border = "Bottom")
  openxlsx::writeData(wb, "Assessment", form, headerStyle = hs, keepNA = FALSE)
  rows <- 2:(nrow(form) + 1)
  for (j in seq_along(review_lists)) {
    openxlsx::writeData(wb, "Lists", review_lists[[j]], startCol = j, startRow = 2)
    openxlsx::writeData(wb, "Lists", names(review_lists)[j], startCol = j, startRow = 1)
    col_letter <- openxlsx::int2col(j)
    ref <- sprintf("'Lists'!$%s$2:$%s$%d", col_letter, col_letter, length(review_lists[[j]]) + 1)
    validate(wb, "Assessment", cols = match(names(review_lists)[j], names(form)), rows = rows, type = "list", value = ref)
  }
  validate(wb, "Assessment", cols = match("change_day", names(form)), rows = rows, type = "whole", operator = "between", value = c(1, 1200))
  for (fld in c("category", "subcategory")) {
    j <- match(fld, names(review_lists)); col_letter <- openxlsx::int2col(j)
    validate(wb, "Assessment", cols = match(paste0("adjudicated_", fld), names(form)), rows = rows, type = "list",
             value = sprintf("'Lists'!$%s$2:$%s$%d", col_letter, col_letter, length(review_lists[[j]]) + 1))
  }
  openxlsx::writeData(wb, "Codebook", review_codebook, headerStyle = hs)
  openxlsx::writeData(wb, "Codebook", paste("Reviewer:", reviewer_label, "| Blinded form: sex, age and the algorithm's result are not shown."),
                      startRow = nrow(review_codebook) + 3)
  openxlsx::setColWidths(wb, "Assessment", cols = seq_along(form), widths = c(10, 11, 11, 34, 44, 26, 26, 12, 38, 40, 9, 13, 34, 44))
  openxlsx::setColWidths(wb, "Codebook", cols = 1:3, widths = c(26, 60, 90))
  openxlsx::addStyle(wb, "Codebook", openxlsx::createStyle(wrapText = TRUE, valign = "top"), rows = 2:(nrow(review_codebook) + 1), cols = 1:3, gridExpand = TRUE)
  openxlsx::freezePane(wb, "Assessment", firstRow = TRUE, firstCol = TRUE)
  vis <- openxlsx::sheetVisibility(wb); vis[3] <- "hidden"
  wb <- openxlsx::`sheetVisibility<-`(wb, value = vis)
  openxlsx::saveWorkbook(wb, paste0(file, ".xlsx"), overwrite = TRUE)
  invisible(paste0(file, ".xlsx"))
}

read_form <- function(file) {
  z <- if (grepl("\\.xlsx$", file)) openxlsx::read.xlsx(file, sheet = "Assessment", detectDates = FALSE) else
    read.csv(file, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  z <- as_tibble(z) %>% mutate(
    across(any_of(c("category", "subcategory", "initial_drug_after_change", "new_drug_dispensings", "confidence",
                    "main_difficulty", "adjudicated_category", "adjudicated_subcategory")), ~ na_if(trimws(as.character(.x)), "")),
    change_day = suppressWarnings(as.integer(change_day)))
  for (v in c("adjudicated_category", "adjudicated_subcategory")) if (!v %in% names(z)) z[[v]] <- NA_character_
  z
}
# Rows with values that are not in the drop-down lists (typed by hand or pasted)
invalid_rows <- function(z) z %>% filter(
  !is.na(category) & !category %in% review_lists$category |
    !is.na(subcategory) & !subcategory %in% review_lists$subcategory |
    !is.na(confidence) & !confidence %in% review_lists$confidence |
    !is.na(adjudicated_category) & !adjudicated_category %in% review_lists$category)
row_done <- function(z) !is.na(z$category) & !is.na(z$confidence)


# 7 | INPUT DATA -------------------------------------------------------------------------
# The results file of 06_main_analysis.R holds the patient file (`patients`) and the claims
# (`prep$rx`). If it is missing but the main script was run in this R session,
# those objects are used instead.
load_results <- function() {
  if (file.exists(results_file)) {
    z <- readRDS(results_file)
    return(list(patients = z$patients, rx = z$prep$rx, grace = z$params$grace_days %||% 60L,
                min_n = z$params$min_report_n %||% 5L, source = results_file, time = file.mtime(results_file)))
  }
  if (exists("patients", envir = globalenv()) && exists("prep", envir = globalenv())) {
    p <- if (exists("params", envir = globalenv())) get("params", envir = globalenv()) else list()
    return(list(patients = get("patients", envir = globalenv()), rx = get("prep", envir = globalenv())$rx,
                grace = p$grace_days %||% 60L, min_n = p$min_report_n %||% 5L, source = "objects in this R session", time = Sys.time()))
  }
  stop("The results of the main analysis were not found.\n",
       "  Looked for: ", results_file, "\n",
       "  Fix (one of):\n",
       "   a) In the R session where the main script has just run, type:\n",
       "      saveRDS(list(patients = patients, prep = prep, params = params), \"", results_file, "\")\n",
       "      and run this script again;\n",
       "   b) run 06_main_analysis.R (it writes this file);\n",
       "   c) check `main_dir` in 00_setup.R.", call. = FALSE)
}
`%||%` <- function(a, b) if (is.null(a)) b else a


# 8 | STEP A: DRAW THE SAMPLE, WRITE PACKETS AND FORMS -------------------------------------
step_A <- function() {
  if (file.exists(f_review(FILES$key)))
    stop("A sample already exists in ", review_dir, ". It is never overwritten.\n",
         "  To draw a new sample, rename or move that folder first, then run this script again.")
  dat <- load_results()
  set.seed(seed)
  x <- dat$patients %>% filter(sex %in% SEXES) %>% bind_cols(review_stratum(.)) %>%
    mutate(algorithm_category = algorithm_category(.),
           alg_change_day = if_else(any_change | outcome == "Discontinuation", elapsed_days, NA_integer_))
  sizes <- x %>% count(stratum, stratum_type, sex, name = "N_stratum")
  target <- function(type) unname(c(uncertain = n_uncertain, validation = n_validation, negative = n_negative)[type])
  smp <- x %>% group_by(stratum, stratum_type, sex) %>%
    group_modify(~ slice_sample(.x, n = min(nrow(.x), target(.y$stratum_type)))) %>% ungroup() %>%
    left_join(sizes, by = c("stratum", "stratum_type", "sex")) %>%
    group_by(stratum, sex) %>% mutate(n_sampled = n(), weight = N_stratum / n_sampled) %>% ungroup()
  smp <- smp[sample(nrow(smp)), ] %>% mutate(review_id = sprintf("R%04d", row_number()))
  smp <- smp %>% group_by(stratum) %>%
    mutate(double_review = row_number() %in% sample(n(), if (n() >= 3) max(1, round(double_review_fraction * n())) else 0)) %>% ungroup()
  key <- smp %>% select(review_id, E_VP_ID, sex, stratum, stratum_type, N_stratum, n_sampled, weight, double_review,
                        algorithm_category, outcome, outcome_subcategory, alg_change_day, person_years,
                        index_products, event_day_products, censor_reason, censor_date, index_date)
  sampling_table <- sizes %>% left_join(smp %>% count(stratum, sex, name = "n_sampled"), by = c("stratum", "sex")) %>%
    mutate(n_sampled = coalesce(n_sampled, 0L)) %>% arrange(stratum_type, stratum, sex)
  # what Step B needs later, frozen now: the claims of the sampled persons and the
  # size of each algorithm category by sex (so a later rerun of the main analysis
  # cannot change the denominators of the review)
  rx_sample <- dat$rx %>% filter(E_VP_ID %in% smp$E_VP_ID)
  cohort_counts <- x %>% count(sex, category = algorithm_category, name = "algorithm_n") %>% mutate(sex = as.character(sex))
  dir.create(review_dir, recursive = TRUE, showWarnings = FALSE)
  r2 <- smp %>% filter(double_review); r2 <- r2[sample(nrow(r2)), ]
  say("Writing the packet of reviewer 1 (", nrow(smp), " pages); this takes a few minutes...")
  write_packet(f_review(FILES$packet_r1), smp, rx_sample, dat$grace)
  f1 <- write_form(f_review(FILES$form_r1), smp, "Reviewer 1")
  if (nrow(r2)) { write_packet(f_review(FILES$packet_r2), r2, rx_sample, dat$grace); f2 <- write_form(f_review(FILES$form_r2), r2, "Reviewer 2") }
  saveRDS(key, f_review(FILES$key))
  saveRDS(list(rx = rx_sample, cohort_counts = cohort_counts, grace = dat$grace, min_n = dat$min_n,
               drawn = Sys.time(), results_source = dat$source, results_time = dat$time,
               design = list(n_uncertain = n_uncertain, n_validation = n_validation, n_negative = n_negative,
                             double_review_fraction = double_review_fraction, seed = seed)), f_review(FILES$data))
  write.csv(sampling_table, f_review(FILES$sampling), row.names = FALSE)
  h1 <- round(nrow(smp) * 2 / 60, 1); h2 <- round(nrow(r2) * 2 / 60, 1)
  box("STEP A DONE: the review sample is ready", c(
    paste0("Folder: ", review_dir),
    paste0("Reviewer 1: ", basename(FILES$packet_r1), " + ", basename(f1), "  (", nrow(smp), " pages, about ", h1, " hours)"),
    if (nrow(r2)) paste0("Reviewer 2: ", basename(FILES$packet_r2), " + ", basename(f2), "  (", nrow(r2), " pages, about ", h2, " hours)"),
    paste0("Supervisor only, do not open until both forms are done: ", FILES$key),
    "",
    "NEXT: each reviewer fills in their own form, one row per page, in page order",
    "      (rules: reviewer guide). Run this script again at any time to see progress."))
  print(as.data.frame(sampling_table %>% select(stratum, sex, N_stratum, n_sampled)), row.names = FALSE)
  invisible(key)
}


# 9 | PROGRESS ------------------------------------------------------------------------------
progress <- function(quiet = FALSE) {
  out <- list()
  for (r in 1:2) {
    f <- form_file(r); if (is.null(f)) next
    z <- read_form(f); done <- row_done(z); bad <- invalid_rows(z)
    nxt <- z$packet_page[!done]
    out[[r]] <- list(file = f, n = nrow(z), done = sum(done), next_page = if (length(nxt)) min(nxt) else NA,
                     invalid = bad$review_id, complete = all(done) && !nrow(bad))
  }
  if (!quiet) {
    lines <- unlist(lapply(seq_along(out), function(r) { o <- out[[r]]; if (is.null(o)) return(NULL)
    c(sprintf("Reviewer %d: %d of %d pages done (%.0f%%)%s", r, o$done, o$n, 100 * o$done / o$n,
              if (is.na(o$next_page)) " - complete" else paste0(" - next page to do: ", o$next_page)),
      if (length(o$invalid)) paste0("   values outside the drop-down lists, please correct: ", paste(head(o$invalid, 15), collapse = ", "))) }))
    box("PROGRESS OF THE MANUAL REVIEW", c(lines, "",
                                           "A row counts as done when 'category' and 'confidence' are filled in.",
                                           "Step B starts automatically when reviewer 1's form is complete."))
  }
  invisible(out)
}


# 10 | STEP B: ANALYSIS OF THE COMPLETED FORMS -----------------------------------------------
# Gwet's AC1 for two raters (Gwet 2008, Br J Math Stat Psychol 61:29-48):
# AC1 = (p_a - p_e) / (1 - p_e), p_e = 1/(Q-1) * sum pi_k (1 - pi_k) (eqs 37-38);
# variance: eq. 43 without the finite population correction; 95% CI = AC1 +/- 1.96 SE.
# Q = categories used by either rater.
gwet_ac1 <- function(a, b, levels = union(unique(a), unique(b))) {
  ok <- !is.na(a) & !is.na(b); a <- factor(a[ok], levels); b <- factor(b[ok], levels)
  n <- length(a); q <- length(levels)
  if (n < 2 || q < 2) return(tibble(n = n, n_agree = NA_integer_, agreement_pct = NA_real_, agreement_low = NA_real_, agreement_high = NA_real_,
                                    chance_agreement_pct = NA_real_, ac1 = NA_real_, ac1_se = NA_real_, ac1_low = NA_real_, ac1_high = NA_real_))
  p <- unclass(table(a, b)) / n                        # p_kl: rows = first rater, columns = second rater
  pa <- sum(diag(p)); pik <- (rowSums(p) + colSums(p)) / 2
  pe <- sum(pik * (1 - pik)) / (q - 1)
  ac1 <- (pa - pe) / (1 - pe)
  t2 <- sum(diag(p) * (1 - pik)) / (q - 1) - pa * pe
  t3 <- sum(p * (1 - outer(pik, pik, "+") / 2)^2) / (q - 1)^2 - pe^2
  v <- (pa * (1 - pa) - 4 * (1 - ac1) * t2 + 4 * (1 - ac1)^2 * t3) / (n * (1 - pe)^2)
  se <- sqrt(max(v, 0))
  n_agree <- as.integer(sum(a == b)); ag <- wilson_ci(n_agree, n)   # Wilson 95% CI of the observed agreement
  # CI limits of the AC1 truncated at -1 and 1
  tibble(n = n, n_agree = n_agree, agreement_pct = ag$pct, agreement_low = ag$pct_low, agreement_high = ag$pct_high,
         chance_agreement_pct = 100 * pe, ac1 = ac1, ac1_se = se,
         ac1_low = max(-1, ac1 - qnorm(0.975) * se), ac1_high = min(1, ac1 + qnorm(0.975) * se))
}

review_inputs <- function(key) {
  if (file.exists(f_review(FILES$data))) return(readRDS(f_review(FILES$data)))
  # sample without frozen data: take claims and counts from the results file
  dat <- load_results()
  if (dat$time > file.mtime(f_review(FILES$key)))
    warning("The main analysis was rerun after the sample was drawn. The algorithm labels in the key are those at ",
            "the time of sampling; the cohort counts come from the newer run.", call. = FALSE)
  x <- dat$patients %>% filter(sex %in% SEXES)
  list(rx = dat$rx %>% filter(E_VP_ID %in% key$E_VP_ID), grace = dat$grace, min_n = dat$min_n,
       cohort_counts = x %>% mutate(algorithm_category = algorithm_category(.)) %>%
         count(sex, category = algorithm_category, name = "algorithm_n") %>% mutate(sex = as.character(sex)))
}

step_B <- function() {
  if (!file.exists(f_review(FILES$key))) stop("No review sample in ", review_dir, ": run Step A first.")
  if (is.null(form_file(1))) stop("The form of reviewer 1 is missing in ", review_dir, ".")
  key <- readRDS(f_review(FILES$key)); inp <- review_inputs(key)
  r1 <- read_form(form_file(1))
  bad1 <- invalid_rows(r1)
  if (nrow(bad1)) warning(nrow(bad1), " rows of reviewer 1 have values outside the drop-down lists and are left out: ",
                          paste(head(bad1$review_id, 15), collapse = ", "), call. = FALSE)
  r1 <- r1 %>% filter(row_done(.), !review_id %in% bad1$review_id)
  if (!nrow(r1)) stop("Reviewer 1 has not completed any row yet.")
  if (anyDuplicated(r1$review_id)) stop("Duplicated review IDs in reviewer 1's form: do not copy or sort rows.")
  cases <- key %>% inner_join(r1, by = "review_id") %>% mutate(
    sex = as.character(sex),
    final_category = coalesce(adjudicated_category, category),
    category_agrees = category == algorithm_category,
    subcategory_agrees = category_agrees & coalesce(subcategory == outcome_subcategory |
                                                      (subcategory == "Not applicable" & !algorithm_category %in% c("Switch", "Add-on")), FALSE),
    day_agrees = is.na(alg_change_day) & is.na(change_day) |
      (!is.na(alg_change_day) & !is.na(change_day) & abs(alg_change_day - change_day) <= day_tolerance))
  
  # (a) accuracy of the algorithm where it gave a label
  acc <- cases %>% filter(stratum_type != "uncertain") %>% group_by(stratum, sex) %>%
    summarise(n_reviewed = n(), n_category_agree = sum(category_agrees), n_subcategory_agree = sum(subcategory_agrees),
              n_day_agree = sum(category_agrees & day_agrees), .groups = "drop")
  acc <- bind_cols(acc, wilson_ci(acc$n_category_agree, acc$n_reviewed) %>% rename(ppv_pct = pct, ppv_low = pct_low, ppv_high = pct_high))
  confusion <- cases %>% count(sex, algorithm = algorithm_category, reviewer = category, name = "n")
  ac1_alg <- bind_rows(
    cases %>% filter(stratum_type != "uncertain") %>% { gwet_ac1(.$algorithm_category, .$category) } %>% mutate(sex = "All"),
    bind_rows(lapply(SEXES, function(s) cases %>% filter(stratum_type != "uncertain", sex == s) %>%
                       { gwet_ac1(.$algorithm_category, .$category) } %>% mutate(sex = s)))) %>%
    mutate(comparison = "Algorithm vs reviewer 1 (classified strata; unweighted)", .before = 1)
  # (b) what the uncertain cases turned out to be
  uncertain <- cases %>% filter(stratum_type == "uncertain") %>% count(stratum, sex, category, name = "n") %>%
    group_by(stratum, sex) %>% mutate(N_reviewed = sum(n)) %>% ungroup()
  uncertain <- bind_cols(uncertain, wilson_ci(uncertain$n, uncertain$N_reviewed))
  # (b2) initial review classification of unknown changes and of selected switch
  # subcategories (decision-rule strata), by sex: confirmed as switch (Wilson 95% CI).
  # If either count is 1-4, both counts and the proportion are hidden.
  SELECTED_SWITCH <- paste0("Switch: decision rule (", c("Up-titration", "Down-titration", "Intraclass switch",
                                                         "Switch involving FDC with non-LLTs"), ")")
  unknown_by_sex <- cases %>%
    mutate(group = case_when(startsWith(stratum, "Unknown:") ~ "Unknown change, all subcategories",
                             stratum %in% SELECTED_SWITCH ~ "Selected subcategories of switch")) %>%
    filter(!is.na(group)) %>%
    group_by(group, sex) %>% summarise(N_reviewed = n(), n_switch = sum(category == "Switch"), .groups = "drop") %>%
    mutate(n_other = N_reviewed - n_switch,
           group = factor(group, levels = c("Unknown change, all subcategories", "Selected subcategories of switch")),
           sex = factor(sex, levels = SEXES)) %>% arrange(group, sex)
  unknown_by_sex <- bind_cols(unknown_by_sex, wilson_ci(unknown_by_sex$n_switch, unknown_by_sex$N_reviewed)) %>%
    mutate(suppressed = (n_switch > 0 & n_switch < inp$min_n) | (n_other > 0 & n_other < inp$min_n),
           across(c(n_switch, n_other, pct, pct_low, pct_high), ~ ifelse(suppressed, NA, .x)),
           confirmed_as_switch = ifelse(suppressed, "S", sprintf("%d (%.1f; %.1f\u2013%.1f)", n_switch, pct, pct_low, pct_high)),
           other_first_outcome = ifelse(suppressed, "S", sprintf("%d (%.1f)", n_other, 100 - pct)))
  # (c) reviewer-based estimate for the whole cohort (stratified sampling estimator)
  N_sex <- inp$cohort_counts %>% group_by(sex) %>% summarise(N_sex = sum(algorithm_n), .groups = "drop")
  est <- cases %>% mutate(category = final_category) %>% group_by(sex, stratum) %>% mutate(n_rev = n()) %>% ungroup() %>%
    group_by(sex, category, stratum) %>% summarise(k = n(), n_rev = first(n_rev), N = first(N_stratum), .groups = "drop") %>%
    complete(nesting(sex, stratum, n_rev, N), category = REVIEW_CATEGORIES, fill = list(k = 0L)) %>%
    mutate(p = k / n_rev, total = N * p, var = ifelse(n_rev > 1, N^2 * (1 - n_rev / N) * p * (1 - p) / (n_rev - 1), 0)) %>%
    group_by(sex, category) %>% summarise(estimated_n = sum(total), se = sqrt(sum(var)), .groups = "drop") %>%
    left_join(N_sex, by = "sex") %>% left_join(inp$cohort_counts, by = c("sex", "category")) %>%
    mutate(algorithm_n = coalesce(algorithm_n, 0L), estimated_pct = 100 * estimated_n / N_sex,
           pct_low = 100 * pmax(0, estimated_n - 1.96 * se) / N_sex, pct_high = 100 * pmin(N_sex, estimated_n + 1.96 * se) / N_sex,
           algorithm_pct = 100 * algorithm_n / N_sex)
  not_reviewed <- setdiff(unique(paste(key$sex, key$stratum, sep = ": ")), unique(paste(cases$sex, cases$stratum, sep = ": ")))
  single <- cases %>% count(sex, stratum) %>% filter(n == 1L)
  # (d) inter-rater agreement
  inter <- NULL; inter_cases <- tibble(review_id = character(), agree = logical())
  f2 <- form_file(2)
  if (!is.null(f2)) {
    r2 <- read_form(f2) %>% filter(row_done(.))
    if (nrow(r2)) {
      inter_cases <- r1 %>% select(review_id, cat1 = category, sub1 = subcategory, day1 = change_day) %>%
        inner_join(r2 %>% select(review_id, cat2 = category, sub2 = subcategory, day2 = change_day), by = "review_id") %>%
        left_join(key %>% select(review_id, sex, stratum), by = "review_id") %>%
        mutate(agree = cat1 == cat2, agree_sub = agree & coalesce(sub1 == sub2, FALSE))
      inter <- bind_rows(gwet_ac1(inter_cases$cat1, inter_cases$cat2) %>% mutate(level = "Category"),
                         gwet_ac1(inter_cases$sub1, inter_cases$sub2) %>% mutate(level = "Subcategory")) %>%
        mutate(comparison = "Reviewer 1 vs reviewer 2", .before = 1)
    }
  }
  res <- list(cases = cases, accuracy = acc, confusion = confusion, ac1_algorithm = ac1_alg, uncertain = uncertain,
              unknown_by_sex = unknown_by_sex,
              cohort_estimate = est, interrater = inter, interrater_cases = inter_cases,
              difficulty = cases %>% count(stratum_type, sex, main_difficulty, name = "n"),
              confidence = cases %>% count(stratum_type, sex, confidence, name = "n"))
  saveRDS(res, f_review(FILES$analysis))
  
  # unblinded adjudication packet: disagreements only (private)
  ids <- unique(c(cases$review_id[cases$stratum_type != "uncertain" & !cases$category_agrees],
                  inter_cases$review_id[!inter_cases$agree]))
  adj <- key %>% filter(review_id %in% ids) %>% arrange(review_id)
  if (nrow(adj)) write_packet(f_review(FILES$adjudication), adj, inp$rx, inp$grace, show_algorithm = TRUE)
  
  # aggregate export (cells < 5 suppressed)
  est_base <- cases %>% count(sex, category = final_category, name = "n_reviewed_behind_estimate")
  tabs <- list(accuracy = list(acc, c("n_reviewed", "n_category_agree", "n_subcategory_agree", "n_day_agree")),
               confusion = list(confusion, "n"), ac1_algorithm = list(ac1_alg, "n"),
               uncertain = list(uncertain, c("n", "N_reviewed")),
               unknown_by_sex = list(unknown_by_sex, character()),   # already masked above
               cohort_estimate = list(est %>% left_join(est_base, by = c("sex", "category")), c("n_reviewed_behind_estimate", "algorithm_n")),
               interrater = list(inter, "n"), difficulty = list(res$difficulty, "n"), confidence = list(res$confidence, "n"))
  tabs <- tabs[!vapply(tabs, function(e) is.null(e[[1]]), logical(1))]
  rel <- lapply(tabs, function(e) suppress_small(e[[1]], e[[2]], inp$min_n))
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  for (nm in names(rel)) write.csv(rel[[nm]], file.path(out_dir, "tables", paste0("manual_review_", nm, ".csv")), row.names = FALSE)
  if (has_openxlsx) {
    wb <- openxlsx::createWorkbook()
    for (nm in names(rel)) { openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, as.data.frame(rel[[nm]])); openxlsx::freezePane(wb, nm, firstRow = TRUE) }
    openxlsx::saveWorkbook(wb, file.path(out_dir, "manual_review_results.xlsx"), overwrite = TRUE)
  }
  
  # summary on screen
  n_key <- nrow(key); n_adj <- sum(cases$review_id %in% adj$review_id & !is.na(cases$adjudicated_category))
  low <- acc %>% filter(n_reviewed >= 5, ppv_pct < 80)
  box("STEP B DONE: analysis of the manual review", c(
    sprintf("Reviewer 1: %d of %d pages analysed%s", nrow(cases), n_key, if (nrow(cases) < n_key) " (form not complete: results are interim)" else ""),
    if (!is.null(inter)) sprintf("Reviewer 1 vs 2: %d pages, agreement %.0f%%, AC1 %.2f (95%% CI %.2f to %.2f)", inter$n[1], inter$agreement_pct[1], inter$ac1[1], inter$ac1_low[1], inter$ac1_high[1])
    else "Reviewer 2: no completed rows yet (inter-rater agreement not computed)",
    sprintf("Algorithm vs reviewer 1 (classified strata): agreement %.0f%%, AC1 %.2f (95%% CI %.2f to %.2f)", ac1_alg$agreement_pct[1], ac1_alg$ac1[1], ac1_alg$ac1_low[1], ac1_alg$ac1_high[1]),
    if (nrow(low)) paste0("Strata confirmed in < 80% of cases: ", paste0(low$stratum, " (", low$sex, ")", collapse = "; ")) else "No stratum confirmed in < 80% of cases.",
    if (length(not_reviewed)) paste0("Not yet reviewed (sex: stratum): ", paste(not_reviewed, collapse = "; ")),
    if (nrow(single)) paste0(nrow(single), " sex x stratum cells rest on one reviewed person (variance set to 0)."),
    "",
    paste0("Results for the thesis (aggregate): ", file.path(out_dir, "manual_review_results.xlsx")),
    paste0("Private: ", FILES$analysis, if (nrow(adj)) paste0(", ", FILES$adjudication, " (", nrow(adj), " cases)") else ""),
    "",
    if (nrow(adj) && n_adj == 0) "NEXT: adjudication meeting. Go through the unblinded packet, enter the agreed label in the columns" else
      if (nrow(adj)) sprintf("Adjudicated so far: %d of %d cases. %s", n_adj, nrow(adj),
                             if (n_adj < nrow(adj)) "Finish the rest, then run this script again." else "All adjudicated: these are the final results.") else
                               "No disagreements: no adjudication needed.",
    if (nrow(adj) && n_adj == 0) "      adjudicated_category / adjudicated_subcategory of reviewer 1's form, then run this script again."))
  cat("\nAccuracy of the algorithm (PPV) by stratum and sex:\n")
  print(as.data.frame(acc %>% transmute(stratum, sex, n_reviewed, n_agree = n_category_agree,
                                        PPV = sprintf("%.0f%% (%.0f-%.0f)", ppv_pct, ppv_low, ppv_high))), row.names = FALSE)
  cat("\nUnknown changes and selected switch subcategories confirmed as switch (initial review):\n")
  print(as.data.frame(unknown_by_sex %>% select(group, sex, N_reviewed, confirmed_as_switch, other_first_outcome)), row.names = FALSE)
  cat("\nReviewer-based estimate for the whole cohort:\n")
  print(as.data.frame(est %>% transmute(sex, category, algorithm = sprintf("%.1f%%", algorithm_pct),
                                        review_based = sprintf("%.1f%% (%.1f-%.1f)", estimated_pct, pct_low, pct_high))), row.names = FALSE)
  invisible(res)
}


# 11 | RUN -----------------------------------------------------------------------------------
run_review <- function(step) {
  # sort text the same way on every computer; restored at the end
  old <- Sys.getlocale("LC_COLLATE"); invisible(Sys.setlocale("LC_COLLATE", "C"))
  on.exit(invisible(Sys.setlocale("LC_COLLATE", old)), add = TRUE)
  if (step == "auto") {
    if (!file.exists(f_review(FILES$key)))
      stop("No review sample found in ", review_dir, ".\n  Existing sample: set review_dir to its folder. New sample: set step <- \"A\".", call. = FALSE)
    p <- progress(quiet = TRUE)
    step <- if (length(p) && !is.null(p[[1]]) && p[[1]]$complete) "B" else "progress"
    say("Step chosen automatically: ", switch(step, progress = "progress check", B = "B (analysis)"))
  }
  switch(step, A = step_A(), progress = progress(), B = step_B(),
         stop("`step` must be \"auto\", \"A\", \"progress\" or \"B\"."))
}
old_width <- options(width = max(getOption("width"), 160))   # wide tables print on one line
review_result <- run_review(step)
options(old_width)


# 12 | VALIDATION FIGURE ----------------------------------------------------------------------
# The figure function is defined in the main script; only this function is read from it
main_script <- "first_treatment_change_sex_quality_final.R"
if (file.exists(file.path(out_dir, "tables", "manual_review_accuracy.csv"))) {
  code <- parse(main_script, encoding = "UTF-8")
  is_figure <- vapply(code, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                        identical(e[[2]], as.name("make_validation_figure")), logical(1))
  eval(code[is_figure])
  make_validation_figure(out_dir)
}
