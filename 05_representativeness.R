#=======================================================================================
# 05 - COVERAGE AND REPRESENTATIVENESS
#=======================================================================================
# Purpose : Compare the insured adults with the Swiss adult population by sex, age group and
#           canton on 31 December 2019, 2020 and 2021, and calculate the coverage by canton.
# Input   : AMR25_best.Rdata
#           Excel file with the Swiss population by canton, sex and age (Federal Statistical
#           Office, STAT-TAB, px-x-0102010000_102; sheet "Raw data")
# Output  : two Word tables, love plot, coverage figure

source("00_setup.R")

fso_file   <- file.path(raw_dir, "swiss_population_fso.xlsx")   # Change if your file has another name
age_groups <- c("18-49", "50-64", "65-74", "75+")
groups     <- c("Helsana", "FSO")
age_group  <- function(age) cut(age, c(18, 50, 65, 75, Inf), right = FALSE, labels = age_groups)


#=======================================================================================
# 1. SWISS POPULATION
#=======================================================================================

# One row per year, canton, population type and sex, and one column per year of age.
# The data start in row 4. Age 100 stands for 100 years or older.
fso_raw <- read_excel(fso_file, sheet = "Raw data", skip = 3, col_names = FALSE, col_types = "text",
                      .name_repair = "minimal")
if (ncol(fso_raw) != 91) stop("The FSO file should have 91 columns (8 + ages 18 to 100), but has ", ncol(fso_raw))
names(fso_raw) <- c("Year", "Year2", "Canton", "Canton_name", "Pop_code", "Pop_type", "Sex_code", "Sex",
                    paste0("age_", 18:100))

# Permanent and non-permanent residents are added
fso <- fso_raw %>%
  fill(Year, Canton, Pop_type) %>%                       # Merged cells
  filter(Sex %in% c("Male", "Female")) %>%               # Drops the notes below the data
  pivot_longer(starts_with("age_"), names_to = "AGE", names_prefix = "age_", values_to = "n") %>%
  mutate(across(c(Year, AGE, n), as.numeric)) %>%
  filter(Year %in% enrolment_years) %>%
  group_by(Year, Canton, Sex, AGE) %>%
  summarise(n = sum(n, na.rm = TRUE), .groups = "drop")

# Code 8100 is Switzerland; the 26 cantons must add up to it
fso_total <- filter(fso, Canton == "8100")
fso       <- filter(fso, Canton != "8100")
stopifnot("The FSO data should contain 26 cantons" = n_distinct(fso$Canton) == 26,
          "The cantons do not add up to the Swiss total" = sum(fso$n) == sum(fso_total$n))


#=======================================================================================
# 2. INSURED POPULATION
#=======================================================================================

# Adults insured on 31 December, with the age, sex and canton recorded for that year
insured <- read_rdata("AMR25_best") %>%
  filter(JAHR_VERS_N %in% enrolment_years) %>%
  mutate(day = as.Date(paste0(JAHR_VERS_N, "-12-31"))) %>%
  filter(as.Date(PROD_LOG_BEG_D) <= day, as.Date(PROD_LOG_END_D) >= day) %>%
  arrange(E_VP_ID, JAHR_VERS_N, desc(JAHR_MONAT_VERS_N)) %>%
  distinct(E_VP_ID, JAHR_VERS_N, .keep_all = TRUE) %>%          # Latest record of the year
  filter(AGE >= 18, !is.na(WOHN_KT_KBEZ_X), SEX_C %in% c("m", "w")) %>%
  count(Year = JAHR_VERS_N, Canton = WOHN_KT_KBEZ_X, Sex = if_else(SEX_C == "w", "Female", "Male"), AGE)
unknown_cantons <- setdiff(insured$Canton, fso$Canton)
if (length(unknown_cantons) > 0) stop("Cantons not in the FSO data: ", paste(unknown_cantons, collapse = ", "))

population <- bind_rows(Helsana = insured, FSO = fso, .id = "Group") %>%
  mutate(Group = factor(Group, levels = groups))


#=======================================================================================
# 3. PERCENTAGES AND STANDARDISED MEAN DIFFERENCES
#=======================================================================================

variables <- c("Sex", "Age group, years", "Canton")
shares <- population %>%
  mutate(Sex = recode(Sex, Female = "Women", Male = "Men"), Age = as.character(age_group(AGE))) %>%
  pivot_longer(c(Sex, Age, Canton), names_to = "Variable", values_to = "Category") %>%
  mutate(Variable = factor(recode(Variable, Age = "Age group, years"), levels = variables)) %>%
  group_by(Year, Group, Variable, Category) %>%
  summarise(n = sum(n), .groups = "drop_last") %>%
  mutate(N = sum(n), p = n / N) %>%
  ungroup()

# SMD of two proportions with Wald 95% CI
smd <- shares %>%
  select(-n) %>%
  pivot_wider(names_from = Group, values_from = c(N, p), values_fill = list(p = 0)) %>%
  group_by(Year) %>%
  mutate(N_Helsana = max(N_Helsana, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(SMD       = (p_Helsana - p_FSO) / sqrt((p_Helsana * (1 - p_Helsana) + p_FSO * (1 - p_FSO)) / 2),
         se        = sqrt((N_Helsana + N_FSO) / (N_Helsana * N_FSO) + SMD^2 / (2 * (N_Helsana + N_FSO))),
         low       = SMD - 1.96 * se,
         high      = SMD + 1.96 * se,
         imbalance = abs(SMD) >= 0.1 & (low > 0 | high < 0))

category_order <- c("Women", "Men", age_groups, sort(unique(fso$Canton)))
show_age       <- function(x) sub("75+", "\u226575", x, fixed = TRUE)


#=======================================================================================
# 4. WORD TABLES
#=======================================================================================

fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
save_table <- function(ft, file) {
  ft %>%
    bold(part = "header") %>%
    align(j = -1, align = "center", part = "all") %>%
    fontsize(size = 8, part = "all") %>%
    set_table_properties(layout = "autofit", width = 1) %>%
    save_as_docx(path = file.path(results_dir, file))
}
# Header with the year above its columns
year_header <- function(ft) ft %>%
  separate_header(split = "_") %>%
  merge_h(part = "header")

# Table 1: distribution and SMDs. SMDs that indicate imbalance are bold.
table_smd <- smd %>%
  arrange(Variable, match(Category, category_order), Year) %>%
  transmute(Variable, Category = show_age(Category), Year, imbalance,
            `Helsana, %` = sprintf("%.1f", 100 * p_Helsana), `FSO, %` = sprintf("%.1f", 100 * p_FSO),
            `SMD (95% CI)` = sprintf(if_else(low < 0, "%.3f (%.3f to %.3f)", "%.3f (%.3f-%.3f)"), SMD, low, high)) %>%
  pivot_wider(names_from = Year, values_from = c(`Helsana, %`, `FSO, %`, `SMD (95% CI)`, imbalance),
              names_glue = "{Year}_{.value}", names_vary = "slowest")
is_bold <- select(table_smd, ends_with("_imbalance"))
ft <- select(table_smd, -ends_with("_imbalance")) %>%
  as_grouped_data(groups = "Variable") %>%
  as_flextable(hide_grouplabel = TRUE) %>%
  year_header()
data_rows <- which(!is.na(ft$body$dataset$Category))
for (k in seq_along(enrolment_years)) {
  ft <- bold(ft, i = data_rows[is_bold[[k]]], j = paste0(enrolment_years[k], "_SMD (95% CI)"))
}
save_table(ft, "Table_S_representativeness.docx")

# Table 2: size, age and sex. The quantiles are calculated from the number of persons per
# year of age and equal quantile() on the individual ages.
quantile_from_counts <- function(age, n, p) {
  o <- order(age); age <- age[o]; cum <- cumsum(n[o])
  h <- 1 + (sum(n) - 1) * p
  lower <- age[which(cum >= floor(h))[1]]
  upper <- age[which(cum >= ceiling(h))[1]]
  lower + (h - floor(h)) * (upper - lower)
}
pct_rows <- shares %>%
  filter(Variable != "Canton") %>%
  arrange(Variable == "Sex", match(Category, category_order)) %>%
  transmute(Year, Group, Characteristic = paste0(show_age(Category), if_else(Variable == "Sex", ", %", " years, %")),
            value = sprintf("%.1f", 100 * p))
table_population <- population %>%
  group_by(Year, Group) %>%
  summarise(N = fmt_n(sum(n)),
            `Age, years, median (IQR)` = sprintf("%.0f (%.0f-%.0f)", quantile_from_counts(AGE, n, 0.50),
                                                 quantile_from_counts(AGE, n, 0.25), quantile_from_counts(AGE, n, 0.75)),
            .groups = "drop") %>%
  pivot_longer(-c(Year, Group), names_to = "Characteristic") %>%
  bind_rows(pct_rows) %>%
  arrange(Year, Group) %>%
  pivot_wider(names_from = c(Year, Group), values_from = value)
print(table_population, width = Inf)
save_table(year_header(flextable(table_population)), "Table_S_population_characteristics.docx")


#=======================================================================================
# 5. LOVE PLOT
#=======================================================================================

love_plot <- smd %>%
  mutate(Category = factor(Category, levels = rev(category_order))) %>%
  ggplot(aes(SMD, Category, colour = factor(Year))) +
  geom_vline(xintercept = 0) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.3, linewidth = 0.5,
                position = position_dodge(width = 0.6)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) +
  facet_grid(Variable ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = show_age) +
  labs(x = "Standardised mean difference (SMD) with 95% CI", y = NULL, colour = "Year") +
  theme_bw(base_size = 11) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"), legend.position = "bottom")
ggsave(file.path(results_dir, "Fig_S_love_plot_representativeness.png"), love_plot, width = 8, height = 9, dpi = 600)


#=======================================================================================
# 6. COVERAGE BY CANTON
#=======================================================================================

# Coverage = insured adults / Swiss adults. Cantons with an imbalance (SMD) are orange.
coverage <- population %>%
  group_by(Year, Canton, Group) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = Group, values_from = n, values_fill = 0) %>%
  mutate(pct = 100 * Helsana / FSO,
         label = if_else(Helsana < min_cell, "S", sprintf("%.1f%% (%s/%s)", pct, comma(Helsana), comma(FSO)))) %>%
  left_join(smd %>% filter(Variable == "Canton") %>% select(Year, Canton = Category, imbalance), by = c("Year", "Canton")) %>%
  mutate(Canton = reorder(Canton, pct, mean))          # Same order in all panels
x_max <- max(coverage$pct) * 1.45                      # Room for the labels

coverage_panel <- function(year) {
  d <- filter(coverage, Year == year)
  overall <- 100 * sum(d$Helsana) / sum(d$FSO)
  ggplot(d, aes(pct, Canton)) +
    geom_col(aes(fill = imbalance), width = 0.6, show.legend = FALSE) +
    scale_fill_manual(values = c(`FALSE` = "#4C72B0", `TRUE` = "#DD8452")) +
    geom_text(aes(label = label), hjust = -0.05, size = 3.2) +
    geom_vline(xintercept = overall, linetype = "dotted", colour = "red") +
    annotate("text", x = x_max / 2, y = Inf, vjust = -0.5, colour = "red", size = 4,
             label = sprintf("Overall coverage: %.1f%%\n(%s/%s)", overall, comma(sum(d$Helsana)), comma(sum(d$FSO)))) +
    scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = 0)) +
    coord_cartesian(clip = "off") +
    labs(title = year, x = "Coverage (%)", y = NULL) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 40)),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text = element_text(colour = "black"))
}
fig_coverage <- wrap_plots(lapply(enrolment_years, coverage_panel), nrow = 1) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))
ggsave(file.path(results_dir, "Fig_S_coverage_canton.png"), fig_coverage, width = 18, height = 7.5, dpi = 600)
message("Finished: coverage and representativeness")
