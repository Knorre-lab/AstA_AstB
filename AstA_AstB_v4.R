################################################################################
# Astolide A / B resistance: growth-curve figures for the manuscript
#
# Figure 2  - W303 growth at different AstA / AstB concentrations
# Figure 3  - W303 vs Δpdr1Δpdr3 and Δpdr5
# Figure 4  - Δpmp3, Δerg3, lam1234 and lam1234 LAM2
# Figure 5  - Respiration-deficient strains (pet10, rho-, atp2, coq1)
# Figure 6  - BY vs Δhog1, separate YPD and YNB figures
# Supplementary figure 1 - W303 YPD concentration-response (AUC and mu-max)
# Supplementary figure 2 - Oxidative-stress strains (PGAL-CTT1, yap1)
# Supplementary figure 3 - tBOOH resistance and Δhog1 NaCl sensitivity
# Supplementary figure 4 - lam strains
#
# Structure:
#   1. Libraries, data and global variables
#   2. Functions
#   3. Blocks that can be run one by one; each figure block saves SVG and PNG
#   4. Figure calls to copy and run manually for display
################################################################################


################################################################################
# 1. LIBRARIES, DATA AND GLOBAL VARIABLES
################################################################################

library(tidyverse)
# ggh4x is optional: it merges repeated drug names in the column headers
# (one "AstA" above "2.25" and "3.0"). Without it the headers still work,
# but the drug name is repeated above every column.
# install.packages("ggh4x")

data_dir   <- "/media/dima/KINGSTON/Papers_submition/00000_AstAAstB/Datasets/"
figure_dir <- "/media/dima/KINGSTON/Papers_submition/00000_AstAAstB/FiguresSpawnHere/"

# Retain YPD throughout and both YPD and YNB for the BY / Δhog1 Figure 6 data.
# Each row is one well; ignore Exp_n and assign a unique well ID after filtering.
raw_data <- read_tsv(file.path(data_dir, "AstAAstB_YPD.tsv")) %>%
  filter(Medium == "YPD" |
           Medium == "YNB" & Strain %in% c("BY", "Δhog1")) %>%
  mutate(Exp_n = row_number())
control_data <- read_tsv(file.path(data_dir, "AstAAstB - ControlDataset.tsv")) %>%
  filter(Medium == "YPD") %>%
  mutate(Exp_n = row_number())

glimpse(raw_data)
unique(raw_data$Strain)
unique(raw_data$date)

# Base ggplot theme used by all figures
my_theme <- theme_bw() +
  theme(axis.text.x  = element_text(size = 13),
        axis.text.y  = element_text(size = 13),
        strip.text.x = element_text(size = 13),
        axis.title   = element_text(size = 13))

# Order of strains in the W303 background (rows of the figures follow this
# order). A strain that is in the data but missing here becomes NA and is
# dropped, so add every new W303-background strain to this vector.
strain_levels_W303 <- c("W303",
                        "Δpdr1Δpdr3",
                        "Δpdr5",
                        "Δpmp3",
                        "Δerg3",
                        "lam1234",
                        "lam1234 LAM2",
                        "lam56",
                        "lam123456",
                        "Δlam2",
                        "LAM2",
                        "Δlam2 LAM2",
                        "Δlam13",
                        "Δlam24",
                        "UPC2-1",
                        "yap1",
                        "PGAL-CTT1",
                        "pet10",
                        "Rho-",
                        "atp2",
                        "coq1")

# Order of strains in the BY background
strain_levels_BY <- c("BY", "Δhog1")

# Strains shown in each W303 comparison. Figure 3 includes the W303 reference
# row; the other comparisons retain only its averaged dashed reference curve.
strains_Fig3 <- c("Δpdr1Δpdr3", "Δpdr5")
strains_Fig4 <- c("Δpmp3", "Δerg3", "lam1234", "lam1234 LAM2")
strains_Fig5 <- c("pet10", "Rho-", "atp2", "coq1")
strains_FigS2 <- c("PGAL-CTT1", "yap1")
strains_FigS4 <- str_subset(strain_levels_W303, regex("lam", ignore_case = TRUE))

# Strains shown in the BY figure (BY reference row is added automatically)
strains_Fig6 <- c("Δhog1")

# Row labels of the figures, written as plotmath expressions:
# italic names, P with subscript GAL, rho with superscript minus.
# If a new strain appears in the figures, add its label here.
strain_labels <- c(
  "W303"       = 'atop(italic("W303"), italic("control"))',
  "BY"         = 'atop(italic("BY"), italic("control"))',
  "Δpdr1Δpdr3" = 'italic("Δpdr1Δpdr3")',
  "Δpdr5"      = 'italic("Δpdr5")',
  "Δpmp3"      = 'italic("Δpmp3")',
  "Δerg3"      = 'italic("Δerg3")',
  "lam1234"      = 'italic("Δlam1234")',
  "lam1234 LAM2" = 'atop(italic("Δlam1234"), italic("LAM2"))',
  "lam56"        = 'italic("Δlam56")',
  "lam123456"    = 'italic("Δlam123456")',
  "Δlam2"        = 'italic("Δlam2")',
  "LAM2"         = 'italic("LAM2")',
  "Δlam2 LAM2"   = 'atop(italic("Δlam2"), italic("LAM2"))',
  "Δlam13"       = 'italic("Δlam13")',
  "Δlam24"       = 'italic("Δlam24")',
  "UPC2-1"       = 'italic("UPC2-1")',          # gain-of-function allele
  "PGAL-CTT1"  = 'italic("CTT1")*"↓"',           # CTT1 under PGAL, down-regulated in glucose
  "yap1"       = 'italic("Δyap1")',
  "pet10"      = 'italic("rho")^"-"~"1"',     # pet10 strain is shown as rho- 1
  "Rho-"       = 'italic("rho")^"-"~"2"',     # Rho- strain is shown as rho- 2
  "Rho-1"      = 'italic("rho")^"-"~"1"',
  "Rho-2"      = 'italic("rho")^"-"~"2"',
  "atp2"       = 'italic("Δatp2")',
  "coq1"       = 'italic("Δcoq1")',
  "Δhog1"      = 'italic("Δhog1")'
)

# Order of drug columns. DMSO is renamed to "Solvent" and shown as
# "Solvent / control" in the header.
drug_levels <- c("AmB", "AstA", "AstB", "Solvent")

# Growth curves include observations up to this time point (minutes)
max_time_min <- 1075

# Width of all figures (cm). Height of the strain-comparison figures is
# base + per_row * number of rows, so that panels have the same size in
# every figure.
figure_width_cm      <- 20
figure_height_base   <- 4
figure_height_perrow <- 2.6


################################################################################
# 2. FUNCTIONS
################################################################################

# Converts the wide table (one column per time point, "0" ... "1485")
# into a long table with columns time_min and OD, and sets strain order.
make_long_table <- function(data, strain_levels) {
  data %>%
    pivot_longer(`0`:`1485`, names_to = "time_min", values_to = "OD") %>%
    mutate(time_min = as.integer(time_min),
           Strain   = factor(Strain, levels = strain_levels)) %>%
    filter(!is.na(OD))
}


# Area under the growth curve (trapezoid rule, time in hours) for every
# replicate (Exp_n) of every strain / drug / concentration.
auc_per_replicate <- function(data,
                              facet_vars = c("Strain", "Drug", "concentration"),
                              rep_vars   = "Exp_n") {
  data %>%
    group_by(across(all_of(c(facet_vars, rep_vars)))) %>%
    arrange(time_min, .by_group = TRUE) %>%
    summarise(
      AUC = sum(diff(time_min / 60) * (head(OD, -1) + tail(OD, -1)) / 2),
      .groups = "drop"
    )
}


# Relative AUC: AUC of each drug replicate divided by the mean solvent-control
# AUC of the same strain on the same date. This removes differences in basic
# growth rate (e.g. slow-growing petite strains), so that the test reflects
# drug sensitivity only.
#   Pairing: Exp_n uniquely identifies each well, so drug wells use the mean
#   solvent AUC of that strain on the same date. Drug replicates with no
#   solvent control on the same date are dropped (a message says how many).
#   Solvent replicates keep their raw AUC (relative AUC would always be 1),
#   so the solvent column still shows and tests the growth defect itself.
auc_relative_to_solvent <- function(data,
                                    facet_vars = c("Strain", "Drug", "concentration"),
                                    rep_vars   = "Exp_n",
                                    solvent    = "Solvent") {
  auc_table <- auc_per_replicate(data, facet_vars, unique(c(rep_vars, "date")))
  
  solvent_auc <- auc_table %>%
    filter(Drug == solvent) %>%
    select(Strain, all_of(rep_vars), date, AUC_solvent_same_exp = AUC)
  
  solvent_auc_same_date <- solvent_auc %>%
    group_by(Strain, date) %>%
    summarise(AUC_solvent_same_date = mean(AUC_solvent_same_exp), .groups = "drop")
  
  paired <- auc_table %>%
    left_join(solvent_auc, by = c("Strain", rep_vars, "date")) %>%
    left_join(solvent_auc_same_date, by = c("Strain", "date")) %>%
    mutate(
      AUC_solvent = coalesce(AUC_solvent_same_exp, AUC_solvent_same_date),
      AUC         = if_else(Drug == solvent, AUC, AUC / AUC_solvent)
    )
  
  n_dropped <- sum(is.na(paired$AUC))
  if (n_dropped > 0)
    message(n_dropped, " drug replicate(s) dropped: no solvent control of the same strain on the same date")
  
  paired %>%
    filter(!is.na(AUC)) %>%
    select(all_of(c(facet_vars, rep_vars)), AUC)
}


# AUC per replicate, raw or relative to the solvent control
replicate_auc <- function(data, facet_vars, rep_vars, normalize_to_solvent = FALSE) {
  if (normalize_to_solvent)
    auc_relative_to_solvent(data, facet_vars, rep_vars)
  else
    auc_per_replicate(data, facet_vars, rep_vars)
}


# Wilcoxon rank-sum test of AUC: every strain vs the reference strain,
# separately for each drug / concentration. p-values are corrected for
# multiple comparisons (BH by default) across all tests in `data`,
# i.e. within one figure.
wilcox_vs_ref <- function(data,
                          ref        = "W303",
                          group_vars = c("Drug", "concentration"),
                          rep_vars   = "Exp_n",
                          p_adjust   = "BH",
                          normalize_to_solvent = FALSE) {   # TRUE: test relative AUC (see auc_relative_to_solvent)
  
  # remember the strain order set manually
  strain_levels <- if (is.factor(data$Strain)) levels(data$Strain) else unique(data$Strain)
  
  auc_table <- replicate_auc(data, c("Strain", group_vars), rep_vars,
                             normalize_to_solvent) %>%
    mutate(Strain = as.character(Strain))
  
  auc_table %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(function(d, key) {
      ref_auc <- d$AUC[d$Strain == ref]
      
      d %>%
        filter(Strain != ref) %>%
        group_by(Strain) %>%
        summarise(
          n_ref    = length(ref_auc),
          n        = n(),
          mean_ref = if (length(ref_auc) > 0) mean(ref_auc) else NA_real_,
          mean_AUC = mean(AUC),
          p_value  = if (length(ref_auc) > 0)
            suppressWarnings(wilcox.test(AUC, ref_auc, paired = FALSE)$p.value)
          else NA_real_,
          .groups = "drop"
        )
    }) %>%
    ungroup() %>%
    mutate(
      p_adj  = p.adjust(p_value, method = p_adjust),
      signif = cut(p_adj, c(-Inf, 0.001, 0.01, 0.05, Inf),
                   labels = c("***", "**", "*", "ns")),
      Strain = factor(Strain, levels = strain_levels)   # restore strain order
    ) %>%
    arrange(Drug, concentration, Strain)
}


# Returns a list of ggplot layers that write into each panel:
#   line 1: AUC = mean ± SD (or SEM)
#   line 2: n = number of replicates
#   line 3: p-value from wilcox_tbl (red if significant)
# and, if borders = TRUE, draws a frame around each panel
# (red and thicker for significant panels).
facet_stats_layer <- function(data, wilcox_tbl,
                              facet_vars = c("Strain", "Drug", "concentration"),
                              rep_vars   = "Exp_n",
                              spread     = c("sd", "sem"),
                              p_col      = c("p_adj", "p_value"),
                              digits     = 1,
                              p_digits   = 3,
                              alpha      = 0.05,
                              text_size  = 3.5,
                              line_step  = 1.25,    # distance between text lines
                              color_sig  = "red",
                              color_ns   = "black",
                              label_x    = -Inf,    # x (hours) of the left edge of the text; 0 = all lines start at t = 0
                              show_ns    = TRUE,    # FALSE: write p-values only in significant panels
                              borders    = FALSE,   # TRUE: draw panel frames here, significant ones in red
                              border_ns  = "grey20",
                              border_lwd = c(ns = 0.5, sig = 1.2),
                              normalize_to_solvent = FALSE,   # TRUE: drug panels show relative AUC as "rAUC"
                              rel_digits = 0) {
  spread <- match.arg(spread)
  p_col  <- match.arg(p_col)
  
  strain_levels <- if (is.factor(data$Strain)) levels(data$Strain) else unique(data$Strain)
  
  # AUC: mean and spread across replicates
  panel_stats <- replicate_auc(data, facet_vars, rep_vars, normalize_to_solvent) %>%
    group_by(across(all_of(facet_vars))) %>%
    summarise(n = n(), mean = mean(AUC), sd = sd(AUC), .groups = "drop") %>%
    mutate(
      spread_value = if (spread == "sem") sd / sqrt(n) else sd,
      spread_value = ifelse(is.na(spread_value), 0, spread_value),
      Strain       = as.character(Strain)
    )
  
  # p-values from the test table
  p_table <- wilcox_tbl %>%
    mutate(Strain = as.character(Strain), p = .data[[p_col]]) %>%
    select(all_of(facet_vars), p)
  
  panel_stats <- panel_stats %>%
    left_join(p_table, by = facet_vars) %>%
    mutate(
      Strain    = factor(Strain, levels = strain_levels),
      sig       = !is.na(p) & p < alpha,
      is_relative = normalize_to_solvent & Drug != "Solvent",
      label_auc = ifelse(is_relative,
                         paste0("rAUC = ", round(100 * mean, rel_digits),
                                " ± ", round(100 * spread_value, rel_digits), " %"),
                         paste0("AUC = ", round(mean, digits), " ± ", round(spread_value, digits))),
      label_n   = paste0("n = ", n),
      label_p   = ifelse(is.na(p), NA_character_,
                         ifelse(p < 10^-p_digits,
                                paste0("p < ", format(10^-p_digits, scientific = FALSE)),
                                paste0("p = ", formatC(p, format = "f", digits = p_digits))))
    )
  
  text_line <- function(d, label_col, line, col = "black") {
    geom_text(
      data = d, aes(label = .data[[label_col]]),
      # with x = -Inf the hjust offset depends on string length, so lines
      # are not aligned; with a finite label_x all lines are left-aligned
      x = label_x, y = Inf, hjust = if (is.finite(label_x)) 0 else -0.08,
      vjust = 1.2 + (line - 1) * line_step,
      size = text_size, color = col, inherit.aes = FALSE
    )
  }
  
  layers <- list(
    text_line(panel_stats, "label_auc", 1),
    text_line(panel_stats, "label_n",   2),
    text_line(panel_stats %>% filter(sig), "label_p", 3, color_sig)
  )
  if (show_ns)
    layers <- c(layers, list(
      text_line(panel_stats %>% filter(!is.na(p), !sig), "label_p", 3, color_ns)))
  
  # Frame around each panel. Half of the line width is clipped by the panel
  # edge, so significant panels are drawn thicker.
  # The theme must contain panel.border = element_blank().
  if (borders) {
    panel_frame <- function(d, col, lwd)
      geom_rect(data = d, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
                fill = NA, colour = col, linewidth = lwd, inherit.aes = FALSE)
    layers <- c(layers, list(
      panel_frame(panel_stats %>% filter(!sig), border_ns, border_lwd[["ns"]]),
      panel_frame(panel_stats %>% filter(sig),  color_sig, border_lwd[["sig"]])
    ))
  }
  layers
}


# Column headers: drug name above concentration; for the solvent column
# "Solvent" above "control".
column_labeller <- function(labels) {
  is_control <- labels$Drug == "Solvent"
  conc_text  <- vapply(as.numeric(as.character(labels$concentration)),
                       function(v) format(v, nsmall = 1), "")   # 1 -> "1.0", 2.25 -> "2.25"
  list(as.character(labels$Drug), ifelse(is_control, "control", conc_text))
}
class(column_labeller) <- c("function", "labeller")   # so ggplot passes both variables at once


# Strain-comparison figure (used for Figures 3-6 and supplementary comparisons).
#   figure_data - long table with the reference strain and the compared strains
#   reference   - reference strain ("W303" or "BY")
#   strains     - compared strains, in the order of the rows
# Rows = strains, columns = drug + concentration.
# Black dots: all replicates; dashed green line: mean of the reference strain;
# red line: mean of the strain in that row. Wilcoxon test vs the reference,
# BH correction within the figure.
#   show_reference - TRUE adds the reference as the first row; FALSE shows only
#                    its averaged dashed curve in the compared-strain rows.
#   medium_point_colors - optional named colors for individual points by Medium;
#                         means and statistical tests still pool both media.
#   normalize_to_solvent - FALSE (default): test raw AUC.
#                          TRUE: in drug columns, test AUC relative to the
#                          strain's own solvent control (corrects for slow
#                          growth, see auc_relative_to_solvent); the solvent
#                          column keeps the raw-AUC test. Curves are not changed.
# Returns a list: plot, wilcox (test table), n_rows (for figure height).
strain_comparison_figure <- function(figure_data, reference, strains,
                                     normalize_to_solvent = FALSE,
                                     nested_strips = TRUE,
                                     show_reference = FALSE,
                                     medium_point_colors = NULL) {
  plot_data <- figure_data %>%
    filter(Strain %in% c(reference, strains)) %>%
    mutate(Strain = factor(Strain, levels = c(reference, strains)))
  
  wilcox_table <- wilcox_vs_ref(plot_data, ref = reference,
                                normalize_to_solvent = normalize_to_solvent)
  
  # mean curve of the reference strain, drawn in every row
  reference_curve <- plot_data %>%
    filter(Strain == reference) %>%
    group_by(time_min, Drug, concentration) %>%
    summarise(OD = mean(OD), .groups = "drop")
  
  # mean curve of each compared strain
  strain_curves <- plot_data %>%
    filter(Strain != reference) %>%
    group_by(Strain, time_min, Drug, concentration) %>%
    summarise(OD = mean(OD), .groups = "drop")

  display_data <- if (show_reference) {
    plot_data
  } else {
    plot_data %>% filter(Strain != reference)
  }
  
  facet_labels <- labeller(Strain = as_labeller(strain_labels, default = label_parsed),
                           .cols  = column_labeller)
  
  # ggh4x merges repeated drug names (AstA above 2.25 and 3.0) and draws a
  # dotted line under them. Without ggh4x the drug name is repeated.
  facets <- if (nested_strips && requireNamespace("ggh4x", quietly = TRUE)) {
    ggh4x::facet_nested(Strain ~ Drug + concentration, labeller = facet_labels,
                        nest_line = element_line(linetype = "dotted"),
                        resect = unit(4, "mm"))
  } else {
    facet_grid(Strain ~ Drug + concentration, labeller = facet_labels)
  }
  
  individual_points <- if (is.null(medium_point_colors)) {
    geom_point(size = 1, alpha = 0.03)
  } else {
    geom_point(aes(color = Medium), size = 1, alpha = 0.03)
  }

  plot <- display_data %>% ggplot(aes(x = time_min / 60, y = OD)) +
    individual_points +
    geom_line(data = reference_curve, linetype = 2, color = "darkgreen", linewidth = 1) +
    geom_line(data = strain_curves, color = "darkred", linewidth = 1) +
    scale_y_continuous(limits = c(0, NA), breaks = seq(0, 1.5, 0.5),
                       expand = expansion(mult = c(0.03, 0.25))) +
    scale_x_continuous(breaks = seq(0, 15, 5)) +
    facets +
    xlab("Time, h") + ylab("OD") +
    my_theme +
    theme(strip.background = element_blank(),
          strip.text.x     = element_text(size = 16),
          strip.text.y     = element_text(size = 13, angle = -90),
          panel.border     = element_blank(),      # frames are drawn by facet_stats_layer
          panel.spacing.x  = unit(0.8, "lines"),
          panel.spacing.y  = unit(0.5, "lines")) +
    facet_stats_layer(display_data, wilcox_table, show_ns = FALSE, borders = TRUE,
                      text_size = 3, label_x = 0,
                      normalize_to_solvent = normalize_to_solvent)

  if (!is.null(medium_point_colors))
    plot <- plot + scale_color_manual(values = medium_point_colors, guide = "none")
  
  list(plot = plot, wilcox = wilcox_table,
       n_rows = length(strains) + as.integer(show_reference))
}


# Saves SVG, a 1000-pixel-wide PNG, and a 200-mm-wide 300-DPI PNG.
save_figure <- function(plot, file_name, width_cm, height_cm) {
  base_name <- tools::file_path_sans_ext(file_name)
  svg_path <- file.path(figure_dir, paste0(base_name, ".svg"))
  low_res_path <- file.path(figure_dir, paste0(base_name, "_lowRes.png"))
  high_res_path <- file.path(figure_dir, paste0(base_name, "_highRes.png"))
  ggsave(svg_path, plot = plot, width = width_cm, height = height_cm,
         device = "svg", units = "cm")

  convert <- Sys.which("convert")
  if (convert == "") stop("ImageMagick 'convert' not found")
  low_status <- system2(convert, c(
    "-density", "300", shQuote(svg_path),
    "-background", "white", "-alpha", "remove", "-alpha", "off",
    "-resize", "1000x", shQuote(low_res_path)))
  high_status <- system2(convert, c(
    "-density", "300", shQuote(svg_path),
    "-background", "white", "-alpha", "remove", "-alpha", "off",
    "-resize", "2362x", "-units", "PixelsPerInch", "-density", "300",
    shQuote(high_res_path)))
  if (low_status != 0 || high_status != 0)
    stop("PNG conversion failed for ", file_name)
}


# Height grows with the number of rows in a strain-comparison figure.
save_strain_figure <- function(figure, file_name) {
  save_figure(figure$plot, file_name,
              width_cm = figure_width_cm,
              height_cm = figure_height_base + figure_height_perrow * figure$n_rows)
}


################################################################################
# 3. ANALYSIS BLOCKS (run one by one)
################################################################################

######################## 3.1 Long tables per genetic background ################

# W303 background: everything except the BY strains and "petit"
long_data_W303 <- raw_data %>%
  filter(!Strain %in% c("Δhog1", "BY", "petit")) %>%
  make_long_table(strain_levels_W303)

# BY background for Figure 6: YPD and YNB are analyzed in separate figures
long_data_BY <- raw_data %>%
  filter(Strain %in% strain_levels_BY) %>%
  make_long_table(strain_levels_BY)

# Strains present in the data but missing from strain_levels_W303
# (they were turned into NA and dropped). Should be empty.
setdiff(unique(raw_data$Strain), c(strain_levels_W303, strain_levels_BY, "petit"))


######################## 3.2 Figure 2: choosing the concentration #############

# DMSO wells are relabelled as AstA so that the solvent control appears as
# concentration 0 in the AstA row
data_Fig2 <- long_data_W303 %>%
  filter(Strain == "W303") %>%
  mutate(Drug = str_replace_all(Drug, "DMSO", "AstA")) %>%
  filter(concentration != 1.5) %>%
  filter(Drug %in% c("AstA", "AstB")) %>%
  filter(time_min <= max_time_min) %>%
  filter(!date %in% c("2026_07_16",
                      "2026_07_17",
                      "2026_03_24"))

mean_curve_Fig2 <- data_Fig2 %>%
  group_by(time_min, Drug, concentration) %>%
  summarise(OD = mean(OD), .groups = "drop")

Fig2 <- data_Fig2 %>% ggplot(aes(x = time_min / 60, y = OD)) +
  geom_point(size = 1, alpha = 0.03) +
  geom_line(data = mean_curve_Fig2, color = "darkred", linewidth = 1) +
  ylim(0, NA) +
  facet_grid(Drug ~ concentration) +
  xlab("Time, h") +
  ylab("OD") +
  guides(color = guide_legend(override.aes = list(alpha = 1))) +
  my_theme

## Fig2
save_figure(Fig2, "Fig2_concentrations.svg",
            width_cm = figure_width_cm, height_cm = 12)


######################## 3.3 Supplementary figure 1: YPD concentration-response ##

# Include all W303 YPD data, including dates with only one tested concentration.
data_FigS1_dose <- long_data_W303 %>%
  filter(Strain == "W303", Medium == "YPD",
         Drug %in% c("AstA", "AstB", "DMSO"), time_min <= max_time_min)

auc_FigS1 <- data_FigS1_dose %>%
  auc_per_replicate(facet_vars = c("Strain", "Drug", "concentration"),
                    rep_vars = c("Exp_n", "date"))

share_zero_FigS1 <- function(data) {
  zero_data <- data %>%
    filter(Drug == "DMSO") %>%
    select(-Drug)
  data %>%
    filter(Drug != "DMSO") %>%
    bind_rows(zero_data %>% mutate(Drug = "AstA"),
              zero_data %>% mutate(Drug = "AstB"))
}

auc_FigS1_dose <- auc_FigS1 %>%
  share_zero_FigS1() %>%
  mutate(Drug = factor(Drug, levels = c("AstA", "AstB")))

# GrowthCurves.R requires one time column and one column per well.
growth_script <- file.path(getwd(), "GrowthCurves.R")
growth_input_dir <- file.path(figure_dir, "GrowthCurves_inputs")
dir.create(growth_input_dir, recursive = TRUE, showWarnings = FALSE)

growth_input <- data_FigS1_dose %>%
  select(time_min, Exp_n, OD) %>%
  pivot_wider(names_from = Exp_n, values_from = OD) %>%
  arrange(time_min) %>%
  rename(Time = time_min)
input_path <- file.path(growth_input_dir, "W303_YPD_growth.tsv")
out_dir <- file.path(figure_dir, "GrowthCurves_YPD")
write_tsv(growth_input, input_path)
status <- system2("Rscript", c(shQuote(growth_script), shQuote(input_path),
                               "5", shQuote(out_dir), "FALSE"))
if (status != 0) stop("GrowthCurves.R failed for the YPD analysis")

report_path <- file.path(out_dir, "W303_YPD_growth_report.csv")
metadata <- data_FigS1_dose %>%
  distinct(Exp_n, Drug, concentration, date)
# Mu_14 gives every well a maximum-slope estimate; unlike the main Mu column,
# it does not discard low-R2 or no-growth fits. R2_14 and QC stay in the report.
mu_FigS1 <- read_delim(report_path, delim = ";", show_col_types = FALSE) %>%
  mutate(Exp_n = as.integer(conditions)) %>%
  inner_join(metadata, by = "Exp_n") %>%
  select(Exp_n, Drug, concentration, date, Mu = Mu_14)

mu_FigS1_dose <- mu_FigS1 %>%
  share_zero_FigS1() %>%
  mutate(Drug = factor(Drug, levels = c("AstA", "AstB")))

dose_response_FigS1 <- function(data, value_col, y_label) {
  plot_stats <- data %>%
    group_by(Drug, concentration) %>%
    summarise(n = sum(!is.na(.data[[value_col]])),
              mean = mean(.data[[value_col]], na.rm = TRUE),
              sd = sd(.data[[value_col]], na.rm = TRUE),
              .groups = "drop") %>%
    filter(n > 0) %>%
    mutate(sd = if_else(is.na(sd), 0, sd))
  dodge <- position_dodge(width = 0.08)
  ggplot(plot_stats,
         aes(x = concentration, y = mean, color = Drug, group = Drug)) +
    geom_line(position = dodge, linewidth = 0.8) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  position = dodge, width = 0.06, linewidth = 0.8) +
    geom_point(position = dodge, size = 3) +
    scale_color_manual(values = c("AstA" = "#0072B2", "AstB" = "#D55E00")) +
    scale_x_continuous(breaks = sort(unique(plot_stats$concentration)),
                       labels = as.character) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.03, 0.05))) +
    xlab("Concentration") +
    ylab(y_label) +
    my_theme +
    theme(legend.position = "bottom")
}

FigS1_AUC <- auc_FigS1_dose %>%
  dose_response_FigS1("AUC", "Mean AUC (OD × h)") +
  labs(tag = "A")
FigS1_MuMax <- mu_FigS1_dose %>%
  dose_response_FigS1("Mu", expression("Mean " * mu[max] * " (" * h^-1 * ")")) +
  labs(tag = "B")

FigS1_legend_table <- ggplotGrob(FigS1_AUC)
FigS1_legend <- FigS1_legend_table$grobs[[
  which(vapply(FigS1_legend_table$grobs,
               function(grob) identical(grob$name, "guide-box"), logical(1)))]]
FigS1_panels <- gridExtra::arrangeGrob(
  FigS1_AUC + guides(color = "none"),
  FigS1_MuMax + guides(color = "none"), ncol = 2
)
FigS1 <- gridExtra::arrangeGrob(FigS1_panels, FigS1_legend,
                                ncol = 1, heights = c(1, 0.08))

## FigS1
save_figure(FigS1, "Supplementary_figure_1.svg",
            width_cm = figure_width_cm, height_cm = 10)


######################## 3.4 Data for Figures 3-5 (W303 background) ###########

# One drug concentration set shared by Figures 3, 4, 5 and Supplementary figure 2.
# These figures use the same W303 replicates (same green reference curve and the
# same W303 values in the Wilcoxon test). BH correction is done within each figure.
data_W303_figures <- long_data_W303 %>%
  filter(!Strain %in% c("lam56", "lam123456")) %>%
  filter(Drug == "AmB"  & concentration == 1 |
           Drug == "AstA" & concentration %in% c(2.25, 3) |
           Drug == "AstB" & concentration %in% c(2.25, 3) |
           Drug == "DMSO") %>%
  filter(!date %in% c("2026_03_13",
                      "2026_07_16",
                      "2026_07_17",
                      "2026_03_28",
                      "2026_03_24")) %>%
  filter(time_min <= max_time_min) %>%
  mutate(Drug = factor(recode(Drug, DMSO = "Solvent"), levels = drug_levels))

# replicates per strain / drug / concentration (quick check before plotting)
data_W303_figures %>%
  distinct(Strain, Drug, concentration, Exp_n) %>%
  count(Strain, Drug, concentration) %>%
  print(n = Inf)


######################## 3.5 Figure 3: W303 vs Δpdr1Δpdr3 and Δpdr5 #############

Fig3 <- strain_comparison_figure(data_W303_figures, reference = "W303",
                                 strains = strains_Fig3,
                                 show_reference = TRUE)
Fig3$wilcox %>% print(n = Inf)

## Fig3$plot
save_strain_figure(Fig3, "Fig3_W303_pdr1pdr3_pdr5.svg")


######################## 3.6 Figure 4: membrane and LAM mutants #################

Fig4 <- strain_comparison_figure(data_W303_figures, reference = "W303",
                                 strains = strains_Fig4)
Fig4$wilcox %>% print(n = Inf)

## Fig4$plot
save_strain_figure(Fig4, "Fig4_pmp3_erg3_lam.svg")


######################## 3.7 Figure 5: respiration-deficient strains ##########

Fig5 <- strain_comparison_figure(data_W303_figures, reference = "W303",
                                 strains = strains_Fig5)
Fig5$wilcox %>% print(n = Inf)

## Fig5$plot
save_strain_figure(Fig5, "Fig5_W303_respiration.svg")


######################## 3.7b Figure 5, corrected for slow growth #############

# Petite strains grow slowly even without drug, so with raw AUC almost every
# panel is significant. Here each drug replicate's AUC is divided by the mean
# solvent-control AUC of the same strain on the same date ("rAUC" in the
# panels), and the Wilcoxon test compares this ratio with W303's ratio.
# The solvent column keeps the raw-AUC test (it shows the growth defect).
Fig5_relative <- strain_comparison_figure(data_W303_figures, reference = "W303",
                                          strains = strains_Fig5,
                                          normalize_to_solvent = TRUE)
Fig5_relative$wilcox %>% print(n = Inf)

## Fig5_relative$plot
save_strain_figure(Fig5_relative, "Fig5_W303_respiration_relative_AUC.svg")


######################## 3.8 Figure 6: BY vs Δhog1 by medium ###################

data_Fig6 <- long_data_BY %>%
  filter(Drug == "AmB"  & concentration == 1 |
           Drug == "AstA" & concentration %in% c(2.25, 3) |
           Drug == "AstB" & concentration %in% c(2.25, 3) |
           Drug == "DMSO") %>%
  filter(!date %in% c("2026_03_13",
                      "2026_07_16",
                      "2026_09_22")) %>%
  filter(time_min <= max_time_min) %>%
  mutate(Drug = factor(recode(Drug, DMSO = "Solvent"), levels = drug_levels))

Fig6_YPD <- strain_comparison_figure(
  data_Fig6 %>% filter(Medium == "YPD"), reference = "BY",
  strains = strains_Fig6, show_reference = TRUE,
  medium_point_colors = c("YPD" = "black")
)
Fig6_YPD$wilcox %>% print(n = Inf)

## Fig6_YPD$plot
save_strain_figure(Fig6_YPD, "Fig6_YPD.svg")

Fig6_YNB <- strain_comparison_figure(
  data_Fig6 %>% filter(Medium == "YNB"), reference = "BY",
  strains = strains_Fig6, show_reference = TRUE,
  medium_point_colors = c("YNB" = "pink")
)
Fig6_YNB$wilcox %>% print(n = Inf)

## Fig6_YNB$plot
save_strain_figure(Fig6_YNB, "Fig6_YNB.svg")


######################## 3.9 Optional: all Wilcoxon results in one table ######

# write_csv(bind_rows(Fig3 = Fig3$wilcox, Fig4 = Fig4$wilcox,
#                     Fig5 = Fig5$wilcox, Fig5_relative = Fig5_relative$wilcox,
#                     Fig6_YPD = Fig6_YPD$wilcox, Fig6_YNB = Fig6_YNB$wilcox,
#                     FigS2 = FigS2$wilcox,
#                     FigS4 = FigS4$wilcox, .id = "Figure"),
#           file.path(figure_dir, "Wilcoxon_vs_reference.csv"))


######################## 3.10 Supplementary figure 2: oxidative-stress strains ##

FigS2 <- strain_comparison_figure(data_W303_figures, reference = "W303",
                                  strains = strains_FigS2)
FigS2$wilcox %>% print(n = Inf)

## FigS2$plot
save_strain_figure(FigS2, "Supplementary_figure_2.svg")


######################## 3.11 Supplementary figure 3: tBOOH and NaCl controls ####

data_FigS3 <- control_data %>%
  pivot_longer(`0`:`1230`, names_to = "time_min", values_to = "OD") %>%
  mutate(time_min = as.integer(time_min),
         Strain   = factor(Strain,
                           levels = c("W303", "yap1", "BY", "Δhog1"))) %>%
  filter(Strain %in% c("W303", "yap1", "BY", "Δhog1"),
         Drug %in% c("mock", "tBOOH", "water", "NaCl"),
         time_min <= max_time_min,
         !is.na(OD))

control_growth_panel_FigS3 <- function(data, panel_title, panel_tag, drug_levels) {
  drug_labels <- c("mock" = "Control", "tBOOH" = "0.3 mM tBOOH",
                   "water" = "Control", "NaCl" = "600 mM NaCl")
  data <- data %>%
    mutate(Drug = factor(Drug, levels = drug_levels,
                         labels = unname(drug_labels[drug_levels])))
  mean_curve <- data %>%
    group_by(Strain, time_min, Drug) %>%
    summarise(OD = mean(OD), .groups = "drop")

  ggplot(data, aes(x = time_min / 60, y = OD, color = Strain)) +
    geom_line(aes(group = Exp_n), alpha = 0.2) +
    geom_line(data = mean_curve, linewidth = 1, alpha = 1) +
    scale_color_manual(
      values = c("W303" = "darkgreen", "yap1" = "darkred",
                 "BY" = "darkgreen", "Δhog1" = "darkred"),
      labels = c(
        "W303" = expression(italic("W303")),
        "yap1" = expression(italic("Δyap1")),
        "BY" = expression(italic("BY")),
        "Δhog1" = expression(italic("Δhog1"))
      )
    ) +
    ylim(0, NA) +
    scale_x_continuous(breaks = seq(0, 15, 5)) +
    facet_grid(~Drug) +
    labs(title = panel_title, tag = panel_tag, x = "Time, h", y = "OD") +
    guides(color = guide_legend(override.aes = list(alpha = 1))) +
    my_theme +
    theme(legend.position = "bottom")
}

FigS3_tBOOH <- data_FigS3 %>%
  filter(Drug %in% c("mock", "tBOOH")) %>%
  control_growth_panel_FigS3("tBOOH resistance", "A", c("mock", "tBOOH"))
FigS3_NaCl <- data_FigS3 %>%
  filter(Drug %in% c("water", "NaCl")) %>%
  control_growth_panel_FigS3("NaCl sensitivity", "B", c("water", "NaCl"))
FigS3 <- gridExtra::arrangeGrob(FigS3_tBOOH, FigS3_NaCl, ncol = 2)

## plot(FigS3)
save_figure(FigS3, "Supplementary_figure_3.svg",
            width_cm = figure_width_cm, height_cm = 12)


######################## 3.12 Supplementary figure 4: LAM strains ################

data_FigS4 <- long_data_W303 %>%
  filter(Drug == "AmB"  & concentration == 1 |
           Drug == "AstA" & concentration %in% c(2.25, 3) |
           Drug == "AstB" & concentration %in% c(2.25, 3) |
           Drug == "DMSO") %>%
  # lam123456 was only measured on dates excluded for the other strains.
  filter(Strain == "lam123456" | !date %in% c("2026_03_13",
                                               "2026_07_16",
                                               "2026_07_17",
                                               "2026_03_28",
                                               "2026_03_24")) %>%
  filter(time_min <= max_time_min) %>%
  mutate(Drug = factor(recode(Drug, DMSO = "Solvent"), levels = drug_levels))

FigS4 <- strain_comparison_figure(data_FigS4, reference = "W303",
                                  strains = strains_FigS4)
FigS4$wilcox %>% print(n = Inf)

## FigS4$plot
save_strain_figure(FigS4, "Supplementary_figure_4.svg")


################################################################################
# 4. MANUAL FIGURE DISPLAY
################################################################################

# Copy and run any of these lines manually after script completion:
## Fig2
## Fig3$plot
## Fig4$plot
## Fig5$plot
## Fig5_relative$plot
## Fig6_YPD$plot
## Fig6_YNB$plot
## plot(FigS1)
## FigS2$plot
## plot(FigS3)
## FigS4$plot
