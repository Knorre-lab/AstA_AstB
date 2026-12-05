#!/usr/bin/env Rscript
# AstA/AstB: PI-negative cells and colony-forming ability (v3)
# Run: Rscript AstA_AstB_PI_CFU_v3.R
# Requires tidyverse; svglite optional. No patchwork required.
# install.packages(c("tidyverse", "svglite"))

suppressPackageStartupMessages(library(tidyverse))

DATA_DIR <- "/media/dima/KINGSTON/Papers_submition/00000_AstAAstB/Datasets/"
# Optional override: ASTOLIDES_DATA_DIR=/another/path Rscript AstA_AstB_PI_CFU.R
DATA_DIR <- Sys.getenv("ASTOLIDES_DATA_DIR", unset = DATA_DIR)
OUT_DIR <- file.path("/media/dima/KINGSTON/Papers_submition/00000_AstAAstB/FiguresSpawnHere/", "PI_CFU_figures_v3")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Analysis choices ---------------------------------------------------------
# WT OD comparison: use dates with both densities, so the primary figure is
# not confounded by inclusion of the later OD=2-only mutant experiments.
# FALSE includes all W303 3-h observations, including November (OD=2 only).
WT_CFU_MATCHED_OD_DATES_ONLY <- TRUE
# S5: use the W303 OD=2 observations from the mutant-experiment dates, rather
# than pooling additional September W303 observations with November mutants.
# FALSE reuses ALL W303 OD=2 measurements in S5.
MUTANT_CFU_MATCHED_DATES_ONLY <- TRUE
# Both pre-growth conditions are retained by default and distinguished by shape.
# Set to "YPD plate" or "YNB+ plate" for a pre-growth-specific analysis.
CFU_PRE_GROWTH <- c("YPD plate", "YNB+ plate")
MUTANT_DOSES <- c(5, 10)
OD_LEVELS <- c(0.2, 2)

# Strain identifiers -------------------------------------------------------
# Prior growth script: pet10 = rho- 1, Rho- = rho- 2.
# CFU calls the *other* petite (strain number 2367) "rho- 1". It is not pet10
# (strain number 3333). The cross-file correspondence below is provisional:
# verify that CFU strain 2367 is the strain called rho- in the PI table.
# Use the manuscript labels as requested; original source IDs are exported.
strain_levels <- c("W303", "Δpdr1Δpdr3", "Δlam1234", "pet10", "rho_other", "BY", "Δhog1")
strain_labels <- c("W303" = "W303", "Δpdr1Δpdr3" = "Δpdr1Δpdr3",
                   "Δlam1234" = "Δlam1234", "pet10" = "rho⁻ 1",
                   "rho_other" = "rho⁻ 2", "BY" = "BY", "Δhog1" = "Δhog1")
# Verify strain 2367 is rho⁻ 2; mapping follows the main growth plots.
# Source strain names are retained in the parsed CSVs for auditing.
standardize_strain <- function(x) {
  x <- str_trim(x)
  case_when(x %in% c("hog1", "Δhog1") ~ "Δhog1",
            x %in% c("rho-", "Rho-", "rho- 1", "rho- 2", "Rho-2") ~ "rho_other",
            TRUE ~ x)
}
strain_factor <- function(x) {
  unknown <- setdiff(unique(x), strain_levels)
  if (length(unknown)) stop("Unexpected strain(s): ", paste(unknown, collapse = ", "))
  factor(x, levels = strain_levels)
}
drug_levels <- c("AstA", "AstB")
drug_colors <- c(AstA = "#0072B2", AstB = "#D55E00")
medium_shapes <- c("YPD plate" = 16, "YNB+ plate" = 17)

# Import and validate ------------------------------------------------------
read_source <- function(filename, required, reader = read_csv) {
  path <- file.path(DATA_DIR, filename)
  if (!file.exists(path)) stop("File not found: ", path)
  d <- reader(path, col_types = cols(.default = col_character()),
              na = c("", "NA"), trim_ws = TRUE, name_repair = "minimal",
              show_col_types = FALSE)
  names(d) <- str_trim(names(d)) # All Events has a trailing space in source
  missing <- setdiff(required, names(d))
  if (length(missing)) stop(filename, ": missing fields ", paste(missing, collapse = ", "))
  d %>% mutate(source_row = row_number())
}
num <- function(x) suppressWarnings(as.numeric(x))
check_finite <- function(x, label) {
  if (any(!is.finite(x))) stop("Missing or invalid numerical values: ", label)
}

pi_data <- read_source("AstAAstB - PI_flowCytometry.tsv",
                       c("date_of_exp", "Tube Name:", "V1L Events", "V1R Events",
                         "All Events", "concentration", "drug", "strain_phenotype", "od"),
                       reader = read_tsv) %>%
  transmute(source_row, date = as.Date(date_of_exp, format = "%d.%m.%Y"),
            tube = `Tube Name:`, strain_raw = strain_phenotype,
            strain = strain_factor(standardize_strain(strain_raw)),
            od = num(od), drug = str_trim(drug), concentration = num(concentration),
            pi_negative_events = num(`V1L Events`),
            pi_positive_events = num(`V1R Events`), total_events = num(`All Events`),
            PI_pct = 100 * pi_positive_events / total_events,
            PI_negative_pct = 100 * pi_negative_events / total_events)
check_finite(pi_data$PI_pct, "PI percentage")
check_finite(pi_data$concentration, "PI concentration")
check_finite(pi_data$od, "PI OD")
stopifnot(!anyNA(pi_data$date), all(pi_data$total_events > 0),
          all(pi_data$pi_positive_events >= 0), all(pi_data$pi_negative_events >= 0),
          all(pi_data$pi_negative_events + pi_data$pi_positive_events == pi_data$total_events),
          all(pi_data$PI_pct >= 0 & pi_data$PI_pct <= 100))

cfu_data <- read_source("Astolides_spots_strains_dec2026_.csv",
                        c("date_exp", "strain_phenotype", "strain_number",
                          "grow_conditions_prot", "od", "drug", "time_expos",
                          "concentration", "CFU_perc")) %>%
  transmute(source_row, date = as.Date(date_exp, format = "%d.%m.%Y"),
            strain_raw = strain_phenotype, strain_number,
            strain = strain_factor(standardize_strain(strain_raw)),
            pre_growth = str_trim(grow_conditions_prot), od = num(od),
            drug = str_trim(drug), time_h = num(time_expos),
            concentration = num(concentration), CFU_pct = num(CFU_perc))
check_finite(cfu_data$CFU_pct, "CFU percentage")
check_finite(cfu_data$od, "CFU OD")
check_finite(cfu_data$time_h, "CFU exposure time")
check_finite(cfu_data$concentration, "CFU concentration")
stopifnot(!anyNA(cfu_data$date), all(cfu_data$CFU_pct >= 0))
# CFU_perc already uses each experiment's time-zero CFU = 100%.
# Do NOT normalize again to the 3-h untreated control, or truncate >100%.
# The raw colony-count columns contain entries such as "many" and are not
# used to re-estimate CFU from dilution counts in this script.
if (any(cfu_data$time_h == 0 & abs(cfu_data$CFU_pct - 100) > 1e-6)) {
  warning("Some time-zero CFU percentages differ from 100; inspect source.")
}

# Each CSV row is plotted as one observation. For inference, aggregate within
# date/condition and compare matched date blocks; do not treat events as replicates.
# Do not deduplicate automatically: repeated date/condition rows may be real
# independent replicates. The identical 28 Sep heat-shock controls remain in QC.
write_csv(pi_data, file.path(OUT_DIR, "PI_parsed.csv"))
write_csv(cfu_data, file.path(OUT_DIR, "CFU_parsed.csv"))
write_csv(filter(pi_data, drug %in% c("control", "heat-shock")),
          file.path(OUT_DIR, "PI_controls_QC.csv"))

# Helpers ------------------------------------------------------------------
# Repeat the shared 0-dose untreated control in both drug series only for
# display. It is not a second observation or an independent drug-specific control.
add_common_control <- function(drug_rows, control_rows) {
  bind_rows(drug_rows, mutate(control_rows, drug = "AstA"),
            mutate(control_rows, drug = "AstB")) %>%
    mutate(drug = factor(drug, levels = drug_levels))
}
summary_table <- function(d, value, groups) {
  d %>% group_by(across(all_of(groups))) %>%
    summarise(n_rows = n(), n_dates = n_distinct(date),
              mean = mean(.data[[value]]),
              SD = if (n() > 1) sd(.data[[value]]) else NA_real_,
              min = min(.data[[value]]), max = max(.data[[value]]),
              .groups = "drop")
}
plot_theme <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey94", colour = "grey70"),
        strip.text = element_text(face = "bold"),
        axis.title = element_text(face = "plain"),
        legend.position = "bottom", plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10),
        plot.caption = element_text(hjust = 0, size = 8))

save_plot <- function(p, basename, width, height) {
  ggsave(file.path(OUT_DIR, paste0(basename, ".png")), p,
         width = width, height = height, units = "in", dpi = 300, bg = "white")
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggsave(file.path(OUT_DIR, paste0(basename, ".svg")), p,
           width = width, height = height, units = "in", device = svglite::svglite,
           bg = "white")
  }
  invisible(p)
}

# Plot data ----------------------------------------------------------------
pi_wt_all <- filter(pi_data, strain == "W303", od %in% OD_LEVELS)
pi_wt <- add_common_control(
  filter(pi_wt_all, drug %in% drug_levels, concentration > 0),
  filter(pi_wt_all, drug == "control", concentration == 0)) %>%
  mutate(OD = factor(od, levels = OD_LEVELS, labels = c("OD = 0.2", "OD = 2")))
pi_wt_mean <- summary_table(pi_wt, "PI_negative_pct", c("OD", "drug", "concentration"))

cfu_3h <- cfu_data %>% filter(time_h == 3, od %in% OD_LEVELS,
                            pre_growth %in% CFU_PRE_GROWTH)
cfu_wt_all <- filter(cfu_3h, strain == "W303")
matched_wt_dates <- cfu_wt_all %>% distinct(date, od) %>% count(date) %>%
  filter(n == 2) %>% pull(date)
cfu_wt_base <- if (WT_CFU_MATCHED_OD_DATES_ONLY) {
  filter(cfu_wt_all, date %in% matched_wt_dates)
} else cfu_wt_all
if (!nrow(cfu_wt_base)) stop("No WT CFU observations selected.")
cfu_wt <- add_common_control(
  filter(cfu_wt_base, drug %in% drug_levels, concentration > 0),
  filter(cfu_wt_base, concentration == 0)) %>%
  mutate(OD = factor(od, levels = OD_LEVELS, labels = c("OD = 0.2", "OD = 2")))
cfu_wt_mean <- summary_table(cfu_wt, "CFU_pct", c("OD", "drug", "concentration"))

# PI: all WT measurements, including September. CFU: matched mutant dates
# by default, as in v1. Inference below uses only paired date blocks.
pi_mut <- pi_data %>% filter(drug %in% drug_levels, concentration %in% MUTANT_DOSES) %>%
  mutate(drug = factor(drug, levels = drug_levels),
         Dose = factor(concentration, levels = MUTANT_DOSES,
                       labels = paste0(MUTANT_DOSES, " µg/mL")))
cfu_mut_all <- cfu_3h %>% filter(od == 2, drug %in% drug_levels,
                               concentration %in% MUTANT_DOSES)
mutant_dates <- cfu_mut_all %>% filter(strain != "W303") %>% distinct(date) %>% pull(date)
cfu_mut <- cfu_mut_all %>%
  filter(strain != "W303" | !MUTANT_CFU_MATCHED_DATES_ONLY | date %in% mutant_dates) %>%
  mutate(drug = factor(drug, levels = drug_levels),
         Dose = factor(concentration, levels = MUTANT_DOSES,
                       labels = paste0(MUTANT_DOSES, " µg/mL")))
pi_mut_mean <- summary_table(pi_mut, "PI_negative_pct", c("strain", "drug", "Dose"))
cfu_mut_mean <- summary_table(cfu_mut, "CFU_pct", c("strain", "drug", "Dose"))

# WT figure: horizontal facets = measurement; colour = drug; linetype and shape = OD.
# PI-negative percentage is membrane integrity, NOT a direct viability assay.
# CFU is relative to time zero, not bounded by 100%. PI and CFU use independent y-axes.
endpoint_levels <- c("PI-negative (OD = 0.2)", "PI-negative (OD = 2)",
                     "CFU (OD = 0.2)", "CFU (OD = 2)")
wt_combined <- bind_rows(
  pi_wt %>% transmute(date, source_row, od, drug, concentration,
                      endpoint = if_else(od == 0.2, endpoint_levels[1], endpoint_levels[2]),
                      Survival_pct = PI_negative_pct),
  cfu_wt %>% transmute(date, source_row, od, drug, concentration,
                       endpoint = if_else(od == 0.2, endpoint_levels[3], endpoint_levels[4]),
                       Survival_pct = CFU_pct)) %>%
  mutate(endpoint = factor(endpoint, levels = endpoint_levels),
         drug = factor(drug, levels = drug_levels))
wt_combined_mean <- summary_table(wt_combined, "Survival_pct", c("endpoint", "od", "drug", "concentration"))
# Keep CFU values above 100% visible; all PI plots have a 0–100% y-axis.
# Reserve room for significance stars; expand automatically with data.
y_max <- max(250, 50 * ceiling((max(c(wt_combined$Survival_pct,
                   pi_mut$PI_negative_pct, cfu_mut$CFU_pct), na.rm = TRUE) + 10) / 50))
common_y <- function(limits = c(0, y_max)) {
  scale_y_continuous(breaks = seq(0, y_max, by = 50), limits = limits,
                     expand = expansion(mult = c(0.015, 0)))
}
pi_y <- function() {
  scale_y_continuous(breaks = seq(0, 100, by = 20), limits = c(0, 100),
                     expand = expansion(mult = c(0.015, 0)))
}
# Two horizontal facets have independent y-axes. OD encodings are identical
# across assays: solid/circle for 0.2; dashed/square for 2.
wt_panel_data <- function(d) {
  d %>% mutate(
    Assay = factor(if_else(endpoint %in% endpoint_levels[1:2], "PI-negative cells", "CFU"),
                   levels = c("PI-negative cells", "CFU")),
    OD = factor(od, levels = OD_LEVELS),
    # Small horizontal offsets separate overlapping points within each facet.
    x_plot = concentration + if_else(drug == "AstA", -0.07, 0.07) +
      case_when(Assay == "PI-negative cells" ~ 0,
                OD == "0.2" ~ -0.12, TRUE ~ 0.12))
}
wt_y_ranges <- tibble(
  Assay = factor(rep(c("PI-negative cells", "CFU"), each = 2),
                 levels = c("PI-negative cells", "CFU")),
  x_plot = 0,
  Survival_pct = c(0, 100, 0, y_max)
)
plot_wt <- ggplot(wt_panel_data(wt_combined),
                  aes(x_plot, Survival_pct, colour = drug, shape = OD)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey55", linewidth = 0.45) +
  geom_blank(data = wt_y_ranges, aes(x_plot, Survival_pct), inherit.aes = FALSE) +
  geom_point(alpha = 0.32, size = 2.2,
             position = position_jitter(width = 0.065, height = 0, seed = 41)) +
  geom_line(data = wt_panel_data(wt_combined_mean),
            aes(y = mean, linetype = OD, group = interaction(drug, OD)),
            linewidth = 1.05) +
  geom_point(data = wt_panel_data(wt_combined_mean), aes(y = mean), size = 3.6) +
  facet_wrap(~Assay, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = drug_colors) +
  scale_shape_manual(values = c("0.2" = 16, "2" = 15), name = "OD") +
  scale_linetype_manual(values = c("0.2" = "solid", "2" = "dashed"), name = "OD") +
  scale_x_continuous(breaks = c(0, 3, 5, 10)) + common_y(limits = NULL) +
  labs(x = "Astolide concentration (µg/mL)", y = "Cell survival (%)", colour = NULL) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2),
         linetype = guide_legend(order = 2)) + plot_theme
# Separate endpoint plots retained in case useful for figure assembly.
plot_pi_wt <- ggplot(pi_wt, aes(concentration, PI_negative_pct, colour = drug)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey55") +
  geom_point(alpha = .35, position = position_jitter(width = .09, height = 0, seed = 42)) +
  geom_line(data = pi_wt_mean, aes(y = mean, group = drug), linewidth = 1.05) +
  geom_point(data = pi_wt_mean, aes(y = mean), size = 3.6) + facet_wrap(~OD, nrow = 1) +
  scale_colour_manual(values = drug_colors) + scale_x_continuous(breaks = c(0,3,5,10)) +
  pi_y() + labs(x = "Astolide concentration (µg/mL)", y = "PI-negative cells (%)", colour = NULL) + plot_theme
plot_cfu_wt <- ggplot(cfu_wt, aes(concentration, CFU_pct, colour = drug)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey55") +
  geom_point(alpha = .35, position = position_jitter(width = .09, height = 0, seed = 43)) +
  geom_line(data = cfu_wt_mean, aes(y = mean, group = drug), linewidth = 1.05) +
  geom_point(data = cfu_wt_mean, aes(y = mean), size = 3.6) + facet_wrap(~OD, nrow = 1) +
  scale_colour_manual(values = drug_colors) + scale_x_continuous(breaks = c(0,3,5,10)) +
  common_y() + labs(x = "Astolide concentration (µg/mL)", y = "CFU (% of initial CFU)", colour = NULL) + plot_theme

# Mutant statistics --------------------------------------------------------
# Use date-matched parental controls: W303 for W303-derived strains, BY for
# delta hog1. For CFU, also match pre-growth medium. Date is the conservative
# experimental block because the CSV does not specify independent replicate IDs.
# Average repeated observations within date/medium before matching; if a date
# has multiple matched media, average those differences for one date-level pair.
# Two-sided exact Wilcoxon signed-rank randomization, conditional on nonzero
# absolute ranks; average tied ranks; enumerate signs, including ties. No normal
# approximation at tiny n. Requires independent blocks and sign symmetry under H0.
# For >20 nonzero pairs use normal approximation (not expected in these files).
exact_signed_rank <- function(d) {
  d <- d[is.finite(d)]
  d <- d[abs(d) > 1e-10]
  n <- length(d)
  if (!n) return(1)
  if (n > 20) return(suppressWarnings(wilcox.test(d, mu = 0, exact = FALSE, correct = TRUE)$p.value))
  r <- rank(abs(d), ties.method = "average")
  observed <- abs(sum(sign(d) * r))
  null <- 0
  for (ri in r) null <- c(null - ri, null + ri)
  mean(abs(null) >= observed - 1e-10)
}
paired_analysis <- function(data, value, endpoint, match_medium = FALSE) {
  keys <- c("date", "drug", "concentration", if (match_medium) "pre_growth")
  block <- data %>% mutate(strain = as.character(strain), drug = as.character(drug)) %>%
    group_by(across(all_of(c("strain", keys)))) %>%
    summarise(value = mean(.data[[value]]), n_observations = n(), .groups = "drop")
  mutants <- block %>% filter(!strain %in% c("W303", "BY")) %>%
    mutate(parent = if_else(strain == "Δhog1", "BY", "W303")) %>%
    rename(mutant_value = value, mutant_rows = n_observations)
  controls <- block %>% filter(strain %in% c("W303", "BY")) %>%
    rename(parent = strain, parent_value = value, parent_rows = n_observations)
  pairs <- inner_join(mutants, controls, by = c("parent", keys)) %>%
    mutate(difference = mutant_value - parent_value)
  date_pairs <- pairs %>% group_by(strain, parent, drug, concentration, date) %>%
    summarise(mutant_value = mean(mutant_value), parent_value = mean(parent_value),
              difference = mean(difference), .groups = "drop")
  results <- date_pairs %>% group_by(strain, parent, drug, concentration) %>%
    summarise(n_pairs = n(), n_nonzero = sum(abs(difference) > 1e-10),
              mutant_mean_matched = mean(mutant_value), parent_mean_matched = mean(parent_value),
              mean_difference_pp = mean(difference), median_difference_pp = median(difference),
              p = if (n() >= 2) exact_signed_rank(difference) else NA_real_,
              .groups = "drop") %>%
    mutate(p_adj = p.adjust(p, method = "BH"),
           stars = case_when(is.na(p_adj) ~ "", p_adj < .001 ~ "***",
                             p_adj < .01 ~ "**", p_adj < .05 ~ "*", TRUE ~ ""),
           endpoint = endpoint, strain_label = unname(strain_labels[strain]),
           minimum_possible_p = if_else(n_nonzero > 0, 2^(1-n_nonzero), 1))
  # Include unmatched comparisons (if new data have no appropriate parent).
  all_comparisons <- mutants %>% distinct(strain, parent, drug, concentration)
  results <- all_comparisons %>% left_join(results, by = c("strain", "parent", "drug", "concentration")) %>%
    mutate(n_pairs = replace_na(n_pairs, 0L), stars = replace_na(stars, ""),
           endpoint = endpoint, strain_label = unname(strain_labels[strain]))
  list(results = results, pairs = pairs, date_pairs = date_pairs)
}
pi_stats <- paired_analysis(pi_mut, "PI_negative_pct", "PI-negative", FALSE)
cfu_stats <- paired_analysis(cfu_mut, "CFU_pct", "CFU", TRUE)
write_csv(bind_rows(pi_stats$results, cfu_stats$results), file.path(OUT_DIR, "Mutants_paired_statistics.csv"))
write_csv(pi_stats$pairs, file.path(OUT_DIR, "Mutants_PI_matched_observations.csv"))
write_csv(cfu_stats$pairs, file.path(OUT_DIR, "Mutants_CFU_matched_observations.csv"))
write_csv(pi_stats$date_pairs, file.path(OUT_DIR, "Mutants_PI_date_pairs.csv"))
write_csv(cfu_stats$date_pairs, file.path(OUT_DIR, "Mutants_CFU_date_pairs.csv"))

# Supplementary plots: identical facet layout, x order and y coordinates.
# Bold diamond = arithmetic mean of displayed observations; stars (if present)
# refer to BH-adjusted tests of matched date-level pairs, not unmatched means.
# With these files no comparisons reach significance. Do not equate no stars
# with evidence of equivalent survival. Raw source strain names remain in CSVs.
make_mutant_plot <- function(d, value, means, stats, use_medium = FALSE) {
  d <- mutate(d, Survival_pct = .data[[value]])
  y_ceiling <- if (use_medium) y_max else 100
  y_scale <- if (use_medium) common_y() else pi_y()
  stars <- stats %>% filter(stars != "") %>%
    mutate(strain = factor(strain, levels = strain_levels),
           drug = factor(drug, levels = drug_levels),
           Dose = factor(concentration, levels = MUTANT_DOSES,
                         labels = paste0(MUTANT_DOSES, " µg/mL"))) %>%
    left_join(d %>% group_by(strain, drug, Dose) %>% summarise(top = max(Survival_pct), .groups = "drop"),
              by = c("strain", "drug", "Dose")) %>% mutate(y = pmin(top + 10, y_ceiling - 3))
  p <- ggplot(d, aes(strain, Survival_pct)) +
    geom_hline(yintercept = 100, linetype = "dashed", colour = "grey55", linewidth = .45) +
    geom_vline(xintercept = 5.5, colour = "grey76", linetype = "dotted")
  if (use_medium) {
    p <- p + geom_point(aes(colour = drug, shape = pre_growth), alpha = .38, size = 2.5,
      position = position_jitter(width = .11, height = 0, seed = 44)) +
      scale_shape_manual(values = medium_shapes)
  } else {
    p <- p + geom_point(aes(colour = drug), alpha = .38, size = 2.5,
      position = position_jitter(width = .11, height = 0, seed = 44))
  }
  p + geom_point(data = means, aes(y = mean, fill = drug), shape = 23,
                 colour = "black", stroke = .7, size = 3.7) +
    geom_text(data = stars, aes(x = strain, y = y, label = stars), inherit.aes = FALSE,
              fontface = "bold", size = 5) +
    facet_grid(drug ~ Dose, drop = FALSE) + scale_x_discrete(labels = strain_labels, drop = FALSE) +
    scale_colour_manual(values = drug_colors) + scale_fill_manual(values = drug_colors) +
    y_scale + labs(x = NULL, y = "Cell survival (%)", shape = NULL) +
    guides(colour = "none", fill = "none") + plot_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = if (use_medium) "bottom" else "none")
}
plot_pi_mut <- make_mutant_plot(pi_mut, "PI_negative_pct", pi_mut_mean, pi_stats$results)
plot_cfu_mut <- make_mutant_plot(cfu_mut, "CFU_pct", cfu_mut_mean, cfu_stats$results, TRUE)

# Export ------------------------------------------------------------------
# Names S4/S5 are provisional (the existing peroxide control may require renumbering).
save_plot(plot_wt, "WT_PI_CFU_combined", 6, 5)
save_plot(plot_pi_wt, "WT_PI_concentration", 9.0, 4.6)
save_plot(plot_cfu_wt, "WT_CFU_concentration_by_OD", 9.0, 4.6)
save_plot(plot_pi_mut, "Figure_S4_mutants_PI", 10.3, 6.4)
save_plot(plot_cfu_mut, "Figure_S5_mutants_CFU", 10.3, 6.4)
write_csv(wt_combined, file.path(OUT_DIR, "WT_combined_plot_data.csv"))
write_csv(wt_combined_mean, file.path(OUT_DIR, "WT_combined_summary.csv"))
write_csv(pi_wt_mean, file.path(OUT_DIR, "WT_PI_negative_summary.csv"))
write_csv(cfu_wt_mean, file.path(OUT_DIR, "WT_CFU_summary.csv"))
write_csv(pi_mut_mean, file.path(OUT_DIR, "Mutants_PI_negative_summary.csv"))
write_csv(cfu_mut_mean, file.path(OUT_DIR, "Mutants_CFU_summary.csv"))
write_csv(summary_table(cfu_mut, "CFU_pct", c("strain", "drug", "Dose", "pre_growth")),
          file.path(OUT_DIR, "Mutants_CFU_summary_by_pre_growth.csv"))
write_csv(pi_wt, file.path(OUT_DIR, "WT_PI_plot_data.csv"))
write_csv(cfu_wt, file.path(OUT_DIR, "WT_CFU_plot_data.csv"))
write_csv(pi_mut, file.path(OUT_DIR, "Mutants_PI_plot_data.csv"))
write_csv(cfu_mut, file.path(OUT_DIR, "Mutants_CFU_plot_data.csv"))
message("WT CFU selected dates: ", paste(format(sort(unique(cfu_wt$date)), "%d.%m.%Y"), collapse = ", "))
message("Matched date-level mutant pairs: PI ", paste(range(pi_stats$results$n_pairs), collapse = "–"),
        "; CFU ", paste(range(cfu_stats$results$n_pairs), collapse = "–"))
message("Number of BH-significant comparisons: PI ", sum(pi_stats$results$p_adj < .05, na.rm = TRUE),
        "; CFU ", sum(cfu_stats$results$p_adj < .05, na.rm = TRUE))
message("Verify rho⁻ 2 mapping: PI rho- and CFU rho- 1 (strain 2367).")
message("Outputs saved to: ", normalizePath(OUT_DIR, mustWork = FALSE))
if (interactive()) { print(plot_wt); print(plot_pi_mut); print(plot_cfu_mut) }
