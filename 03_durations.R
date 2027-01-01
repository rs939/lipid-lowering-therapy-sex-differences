#=======================================================================================
# 03 - DURATION OF SUPPLY (SESSA EMPIRICAL ESTIMATOR)
#=======================================================================================
# Purpose : Estimate the duration of each lipid-lowering dispensing with the Sessa
#           Empirical Estimator (SEE), and replace implausible durations with the
#           duration based on the recommended daily dose (RDD).
# Input   : final_analysis_cohort.Rdata, all_rx_2018_2024.Rdata
# Output  : final_c10_drugs_see.Rdata, table and figure of the estimated durations,
#           and check files
#
# Every run starts from scratch: the input is read again, each drug is analysed inside
# its own function, and no object from an earlier run or another drug is used.
# The same input and the same seed always give the same result.


#=======================================================================================
# 1. SETTINGS
#=======================================================================================

# Folders (change these two lines only)
data_dir <- "data"                 # Folder with the input data
out_dir  <- "output/durations"     # New folder for the results of this script

# Optional: an earlier final_c10_drugs_see.Rdata to compare the new durations with (NULL = skip)
compare_with <- NULL

see_seed       <- 1234             # Used for every drug
see_ecdf_limit <- 0.80             # Part of the refill-interval distribution that is retained
min_cell       <- 5                # Smaller counts are not shown

library(dplyr)
library(ggplot2)
library(lubridate)
library(factoextra)                # Silhouette analysis
library(patchwork)                 # Combined figure
library(flextable)                 # Word table


#=======================================================================================
# 2. DRUGS AND RECOMMENDED DAILY DOSE
#=======================================================================================

# strength = PACKAGE_ANZ_EINHEIT_N, size = PACKUNG_ANZ_EINHEIT_N
# tablets : strength x size = number of tablets; per_day = tablets per day
# single  : as tablets, but no RDD-based duration for single-dose dispensings, because the
#           package quantity cannot be interpreted reliably
# pens    : one pen every 14 days
# grams   : per_day = grams per day
# sachets : size = number of sachets; per_day = sachets per day
# inclisiran: 90 days after the first injection, 180 days after later injections
drugs <- tribble(
  ~atc,      ~drug,                                 ~rule,        ~per_day, ~see,
  "C10AA01", "Simvastatin",                         "single",     1,        TRUE,
  "C10AA03", "Pravastatin",                         "tablets",    1,        TRUE,
  "C10AA04", "Fluvastatin",                         "tablets",    1,        TRUE,
  "C10AA05", "Atorvastatin",                        "single",     1,        TRUE,
  "C10AA07", "Rosuvastatin",                        "single",     1,        TRUE,
  "C10AA08", "Pitavastatin",                        "single",     1,        TRUE,
  "C10AB02", "Bezafibrate",                         "tablets",    1,        TRUE,
  "C10AB04", "Gemfibrozil",                         "tablets",    2,        TRUE,
  "C10AB05", "Fenofibrate",                         "tablets",    1,        TRUE,
  "C10AC",   "Divistyramine",                       "sachets",    1,        TRUE,   # 1 double sachet (6 g) per day
  "C10AC01", "Colestyramine",                       "sachets",    3,        TRUE,   # Midpoint of 2-4 sachets per day
  "C10AC02", "Colestipol",                          "grams",      20,       TRUE,   # WHO DDD
  "C10AC04", "Colesevelam",                         "tablets",    6,        FALSE,  # Too few repeat dispensings for the SEE
  "C10AD06", "Acipimox",                            "tablets",    2,        TRUE,
  "C10AX09", "Ezetimibe",                           "tablets",    1,        TRUE,
  "C10AX13", "Evolocumab",                          "pens",       NA,       TRUE,
  "C10AX14", "Alirocumab",                          "pens",       NA,       TRUE,
  "C10AX15", "Bempedoic acid",                      "tablets",    1,        TRUE,
  "C10AX16", "Inclisiran",                          "inclisiran", NA,       TRUE,
  "C10BA02", "Ezetimibe/simvastatin",               "tablets",    1,        TRUE,
  "C10BA04", "Fenofibrate/simvastatin",             "tablets",    1,        TRUE,
  "C10BA05", "Ezetimibe/atorvastatin",              "tablets",    1,        TRUE,
  "C10BA06", "Ezetimibe/rosuvastatin",              "tablets",    1,        TRUE,
  "C10BA10", "Bempedoic acid/ezetimibe",            "tablets",    1,        TRUE,
  "C10BX03", "Amlodipine/atorvastatin",             "tablets",    1,        TRUE,
  "C10BX11", "Atorvastatin/perindopril/amlodipine", "tablets",    1,        TRUE,
  "C10BX15", "Atorvastatin/perindopril",            "tablets",    1,        TRUE
)

# Duration based on package quantity and recommended daily dose (days)
rdd_duration <- function(d, rule, per_day) {
  strength <- d$PACKAGE_ANZ_EINHEIT_N
  size     <- d$PACKUNG_ANZ_EINHEIT_N
  switch(rule,
    tablets    = strength * size / per_day,
    single     = ifelse(d$SINGLE_DOSE_FG == 1, NA, strength * size / per_day),
    pens       = size * 14,
    grams      = strength * size / per_day,
    sachets    = size / per_day,
    inclisiran = ifelse(ave(seq_len(nrow(d)), d$pnr, FUN = seq_along) == 1, 90, 180),
    stop("Unknown RDD rule: ", rule)
  )
}


#=======================================================================================
# 3. SESSA EMPIRICAL ESTIMATOR FOR ONE DRUG
#=======================================================================================

# d = all dispensings of one drug. Returns the dispensings with their duration (Median) and
# cluster, the cluster ranges and the median refill interval per patient.
estimate_see <- function(d, drug) {

  # Refill intervals between distinct dispensing dates. Dispensings on the same day count
  # as one occasion, which avoids intervals of zero days.
  intervals <- d %>%
    distinct(pnr, eksd) %>%
    arrange(pnr, eksd) %>%
    group_by(pnr) %>%
    mutate(interval = as.numeric(eksd - lag(eksd))) %>%
    ungroup() %>%
    filter(!is.na(interval))

  # Randomly select one interval per patient. The seed is set first, so that the selection
  # is the same in every run.
  set.seed(see_seed)
  n_int  <- rle(intervals$pnr)$lengths
  start  <- cumsum(c(0, n_int))[seq_along(n_int)]
  one    <- intervals[start + vapply(n_int, function(n) sample(n, 1), integer(1)), ]

  # Retain the lower part of the empirical cumulative distribution
  x <- one$interval
  x <- x[ecdf(x)(x) <= see_ecdf_limit]
  if (length(x) < 2) stop(drug, ": too few refill intervals for the SEE")

  # Number of clusters: silhouette analysis of the density of the log intervals
  dens <- density(log(x))
  set.seed(see_seed)
  sil  <- fviz_nbclust(scale(cbind(x = dens$x, y = dens$y)), kmeans, method = "silhouette")$data
  k    <- as.numeric(sil$clusters[which.max(sil$y)])

  # K-means clustering of the intervals (one cluster if there are fewer than three intervals)
  if (length(x) < 3) {
    cluster <- rep(1, length(x))
  } else {
    set.seed(see_seed)
    cluster <- kmeans(x, min(k, length(x) - 1))$cluster
  }

  # Range and median of each cluster. The median is calculated on the log scale.
  # A cluster with a median of one day is not used.
  ranges <- tibble(x, cluster) %>%
    group_by(Cluster = as.character(cluster)) %>%
    summarise(Minimum = min(x), Maximum = max(x), Median = exp(median(log(x))), .groups = "drop") %>%
    filter(Median > 1)

  # Assign each patient to the cluster that contains the selected interval
  hit          <- vapply(one$interval, function(i)
                    which(i >= ranges$Minimum & i <= ranges$Maximum)[1], integer(1))
  one$Cluster  <- ranges$Cluster[hit]
  one$Median   <- ranges$Median[hit]

  # Patients without a refill interval, or with an interval outside the retained part, get the
  # median of the most frequent cluster and are labelled as cluster 0
  freq    <- table(one$Cluster)
  default <- ranges$Median[match(names(freq)[which.max(freq)], ranges$Cluster)]

  m <- match(d$pnr, one$pnr)
  d$Median  <- coalesce(one$Median[m], default)
  d$Cluster <- coalesce(one$Cluster[m], "0")

  # Median refill interval per patient (for the figure)
  patient_median <- intervals %>%
    group_by(pnr) %>%
    summarise(patient_median = median(interval), .groups = "drop") %>%
    mutate(Cluster = one$Cluster[match(pnr, one$pnr)]) %>%
    filter(!is.na(Cluster))

  ranges$n_patients <- as.integer(freq[ranges$Cluster])
  ranges$default    <- ranges$Median == default
  list(data = d, ranges = ranges, patient_median = patient_median)
}


#=======================================================================================
# 4. READ THE INPUT AND SELECT THE DISPENSINGS
#=======================================================================================

# Read one object from an .Rdata file without using anything from the workspace
read_rdata <- function(file, name) {
  e <- new.env()
  load(file, envir = e)
  if (!exists(name, envir = e, inherits = FALSE)) stop(name, " not found in ", file)
  as_tibble(as.data.frame(get(name, envir = e)))
}

cohort <- read_rdata(file.path(data_dir, "final_analysis_cohort.Rdata"), "final_analysis_cohort")
all_rx <- read_rdata(file.path(data_dir, "all_rx_2018_2024.Rdata"), "all_rx_2018_2024")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Lipid-lowering dispensings from the index date up to three years later
# (%m+% handles leap-year dates such as 29 February)
window <- cohort %>%
  transmute(E_VP_ID, index_date = as.Date(index_date), window_end = index_date %m+% years(3)) %>%
  distinct()
stopifnot("More than one index date per patient" = !anyDuplicated(window$E_VP_ID))

c10 <- all_rx %>%
  filter(!is.na(ATC_X), startsWith(ATC_X, "C10")) %>%
  select(-any_of(c("index_date", "window_end"))) %>%
  mutate(LEIST_VON_D = as.Date(LEIST_VON_D)) %>%
  inner_join(window, by = "E_VP_ID") %>%
  filter(LEIST_VON_D >= index_date, LEIST_VON_D <= window_end) %>%
  mutate(ATC = ATC_X, pnr = E_VP_ID, eksd = LEIST_VON_D) %>%
  arrange(pnr, eksd)
rm(all_rx)

# Every ATC code must be in the drug table, otherwise dispensings would be lost
unknown_atc <- setdiff(unique(c10$ATC_X), drugs$atc)
if (length(unknown_atc) > 0) {
  message("ATC codes not in the drug table (not included): ", paste(unknown_atc, collapse = ", "))
}


#=======================================================================================
# 5. ESTIMATE THE DURATION FOR ALL DRUGS
#=======================================================================================

results <- list()
for (i in which(drugs$atc %in% c10$ATC_X)) {
  message(drugs$drug[i])
  d <- filter(c10, ATC_X == drugs$atc[i])
  d$expected_duration <- rdd_duration(d, drugs$rule[i], drugs$per_day[i])
  if (drugs$see[i]) {
    results[[drugs$atc[i]]] <- estimate_see(d, drugs$drug[i])
  } else {
    d$Median  <- d$expected_duration
    d$Cluster <- "RDD"
    results[[drugs$atc[i]]] <- list(data = d, ranges = NULL, patient_median = NULL)
  }
}
final_c10_drugs_see <- bind_rows(lapply(results, `[[`, "data"))
stopifnot(nrow(final_c10_drugs_see) == sum(c10$ATC_X %in% drugs$atc),
          !anyNA(final_c10_drugs_see$Median))


#=======================================================================================
# 6. REPLACE IMPLAUSIBLE DURATIONS
#=======================================================================================

# The ratio SEE/RDD is rounded to a whole number. Durations with a ratio of 0 or of at least 2
# are considered implausible and replaced by the RDD-based duration. The original SEE duration
# is kept in Median_SEE.
final_c10_drugs_see <- final_c10_drugs_see %>%
  mutate(
    Median_SEE      = Median,
    ratio_SEE_RDD   = floor(Median / expected_duration + 0.5),
    implausible     = !is.na(ratio_SEE_RDD) & (ratio_SEE_RDD >= 2 | ratio_SEE_RDD == 0),
    Median          = ifelse(implausible, expected_duration, Median),
    Duration_source = case_when(
      Cluster == "RDD" ~ "RDD (SEE not applied)",
      implausible      ~ "RDD (implausible SEE)",
      TRUE             ~ "SEE"
    ),
    end_of_supply   = eksd + round(Median) - 1
  )

save(final_c10_drugs_see, file = file.path(out_dir, "final_c10_drugs_see.Rdata"))


#=======================================================================================
# 7. TABLE: DISPENSINGS WITH RDD-BASED DURATION BY DRUG
#=======================================================================================

fmt_n   <- function(x) formatC(x, format = "d", big.mark = ",")
n_pct   <- function(n, N) paste0(fmt_n(n), " (", sprintf("%.1f", 100 * n / N), ")")
small   <- function(n) n > 0 & n < min_cell
rdd_col <- "Dispensings with RDD-based duration, n (%)"

table_see_rdd <- final_c10_drugs_see %>%
  mutate(rdd = Duration_source != "SEE") %>%
  group_by(ATC_X) %>%
  summarise(n_ind = n_distinct(pnr), n_disp = n(), n_rdd = sum(rdd),
            ind_rdd = n_distinct(pnr[rdd]), ind_see = n_distinct(pnr[!rdd]),
            not_applied = any(Cluster == "RDD"), .groups = "drop") %>%
  transmute(
    Drug        = paste0(drugs$drug[match(ATC_X, drugs$atc)], " (", ATC_X, ")"),
    Individuals = ifelse(n_ind < min_cell, paste0("<", min_cell), fmt_n(n_ind)),
    Dispensings = ifelse(n_ind < min_cell, "–", fmt_n(n_disp)),
    "{rdd_col}" := ifelse(n_ind < min_cell | small(ind_rdd) | small(ind_see), "–", n_pct(n_rdd, n_disp)),
    `Duration estimation` = case_when(
      not_applied     ~ "RDD (SEE not applied)",
      n_rdd == n_disp ~ "RDD (all SEE durations implausible)",
      TRUE            ~ "SEE, implausible durations replaced by RDD")
  )
n_rdd_all <- sum(final_c10_drugs_see$Duration_source != "SEE")
table_see_rdd <- bind_rows(table_see_rdd, tibble(
  Drug = "All drugs", Individuals = fmt_n(n_distinct(final_c10_drugs_see$pnr)),
  Dispensings = fmt_n(nrow(final_c10_drugs_see)),
  "{rdd_col}" := n_pct(n_rdd_all, nrow(final_c10_drugs_see)), `Duration estimation` = ""))

flextable(table_see_rdd) %>%
  bold(part = "header") %>%
  bold(i = nrow(table_see_rdd), part = "body") %>%
  align(j = 2:4, align = "right", part = "all") %>%
  set_table_properties(layout = "autofit", width = 1) %>%
  save_as_docx(path = file.path(out_dir, "Table_S_SEE_RDD_by_drug.docx"))


#=======================================================================================
# 8. FIGURE: DENSITY OF THE MEDIAN REFILL INTERVAL BY CLUSTER
#=======================================================================================

# Only clusters with at least five patients are shown. Drugs without such a cluster, and the
# drugs listed here, are left out.
not_in_figure <- c("C10AD06", "C10AC02", "C10AC04")

fig_data <- lapply(results[setdiff(names(results), not_in_figure)], function(r)
  r$patient_median %>% group_by(Cluster) %>% filter(n() >= min_cell) %>% ungroup())
fig_data <- fig_data[vapply(fig_data, nrow, integer(1)) > 0]
fig_data <- fig_data[order(drugs$drug[match(names(fig_data), drugs$atc)])]

levels_k <- as.character(seq_len(max(7, as.integer(unlist(lapply(fig_data, `[[`, "Cluster"))))))
colours  <- setNames(scales::hue_pal()(length(levels_k)), levels_k)

panels <- lapply(names(fig_data), function(a)
  ggplot(fig_data[[a]], aes(patient_median, fill = factor(Cluster, levels = levels_k))) +
    geom_density(alpha = 0.4, colour = "black", show.legend = TRUE) +
    scale_fill_manual(values = colours, limits = levels_k, drop = FALSE) +
    labs(title = paste0(drugs$drug[drugs$atc == a], " (", a, ")"),
         x = "Median (days)", y = "Density", fill = "Cluster") +
    theme_bw() +
    theme(plot.title = element_text(size = 9, face = "bold"),
          axis.title = element_text(size = 8), axis.text = element_text(size = 7)))

fig_see <- wrap_plots(panels, ncol = 5) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal") &
  guides(fill = guide_legend(nrow = 1))
ggsave(file.path(out_dir, "Fig_S_SEE_density_all_drugs.png"), fig_see,
       width = 20, height = 16, dpi = 600)


#=======================================================================================
# 9. CHECKS (internal use only, not for publication)
#=======================================================================================

# Cluster ranges per drug; "default" marks the cluster used for patients in cluster 0
see_clusters <- bind_rows(lapply(results, `[[`, "ranges"), .id = "ATC_X")
write.csv(see_clusters, file.path(out_dir, "check_clusters.csv"), row.names = FALSE)

# Comparison with an earlier version: how many dispensings keep the same duration?
if (!is.null(compare_with)) {
  key <- function(d) d %>%
    transmute(ATC_X, pnr, eksd = as.Date(eksd), expected_duration, days = round(Median)) %>%
    arrange(ATC_X, pnr, eksd, expected_duration, days) %>%
    group_by(ATC_X, pnr, eksd) %>%
    mutate(nr = row_number()) %>%
    ungroup()
  see_comparison <- full_join(
      key(read_rdata(compare_with, "final_c10_drugs_see")), key(final_c10_drugs_see),
      by = c("ATC_X", "pnr", "eksd", "nr"), suffix = c("_old", "_new")) %>%
    group_by(ATC_X) %>%
    summarise(
      dispensings   = n(),
      only_old      = sum(is.na(days_new)),
      only_new      = sum(is.na(days_old)),
      same_pct      = round(100 * mean(days_old == days_new, na.rm = TRUE), 1),
      within_7_pct  = round(100 * mean(abs(days_old - days_new) <= 7, na.rm = TRUE), 1),
      median_old    = median(days_old, na.rm = TRUE),
      median_new    = median(days_new, na.rm = TRUE), .groups = "drop")
  write.csv(see_comparison, file.path(out_dir, "check_comparison.csv"), row.names = FALSE)
  print(see_comparison, n = Inf)
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
message("Finished. Results are in: ", out_dir)
