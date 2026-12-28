# =============================================================================
# SA_analysis.R  --  FG-CORPSE sensitivity post-processing
# 2026-10-05
#
# Reads SA_results.csv (from SA_runner.R) and:
#   1. Computes log-log sensitivity per Allison et al. 2010, Nat. Geosci.,
#      Supplementary Methods, Eq. 16:
#
#         S = |log10(out_high) - log10(out_low)| /
#             |log10(par_high) - log10(par_low)|
#
#      where "high" and "low" are the largest and smallest multiplier tested
#      for each functional_group x parameter combination.  Using the multiplier
#      in place of the raw parameter value is mathematically identical because
#      log10(par_high) - log10(par_low) = log10(mult_high) - log10(mult_low).
#
#   2. Fits a log10(totalC_all) ~ log10(multiplier) OLS line per fg x
#      parameter across ALL perturbation levels (not just the extremes).
#      The OLS slope is the best linear approximation of the Allison
#      sensitivity when more than two perturbation levels exist.
#
#   3. Saves SA_sensitivity_table.csv.
#
#   4. Saves SA_sensitivity_plot.pdf -- one panel per parameter, x-axis is
#      log10(multiplier), y-axis is log10(totalC_all), one fitted line per
#      functional group, slope annotated on each line.
#
# REQUIREMENTS:  ggplot2, dplyr
#   install.packages(c("ggplot2","dplyr"))
# =============================================================================

library(ggplot2)
library(dplyr)
setwd("/Users/tsh00009/Desktop/CORPSE_CLAUDE/")
# =============================================================================
# CONFIGURATION
# =============================================================================
results_file <- "sensitivityAnalysis/SA_results.csv"     # produced by SA_runner.R
output_table <- "sensitivityAnalysis/SA_sensitivity_table.csv"
output_plot  <- "sensitivityAnalysis/SA_sensitivity_plot.pdf"

# Plot dimensions (inches)
plot_width  <- 13
plot_height <- 5.5

# =============================================================================
# LOAD DATA
# =============================================================================
res <- read.csv(results_file, stringsAsFactors = FALSE)

res_ok <- res[res$status == "OK" & is.finite(res$totalC_all) &
                res$totalC_all > 0, ]

n_total <- nrow(res)
n_ok    <- nrow(res_ok)
cat(sprintf("Loaded %d rows  |  %d OK  |  %d failed / skipped\n\n",
            n_total, n_ok, n_total - n_ok))

if (n_ok == 0) stop("No successful runs with positive totalC_all found.")

# log-transformed output column (used throughout)
res_ok$log_totalC    <- log10(res_ok$totalC_all)
res_ok$log_multiplier <- log10(res_ok$multiplier)

# =============================================================================
# SENSITIVITY CALCULATION
# =============================================================================

# Helper: OLS slope of log10(y) ~ log10(x); returns NA if x is constant
log_log_slope <- function(x, y) {
  lx <- log10(x)
  if (diff(range(lx)) < .Machine$double.eps) return(NA_real_)
  unname(coef(lm(log10(y) ~ lx))[2])
}

sens_df <- res_ok %>%
  group_by(functional_group, parameter) %>%
  summarise(
    n_runs = n(),

    # Extreme multiplier rows for Allison formula
    mult_high   = max(multiplier),
    mult_low    = min(multiplier),
    totalC_high = totalC_all[which.max(multiplier)],
    totalC_low  = totalC_all[which.min(multiplier)],

    # Allison et al. 2010, Eq. 16
    sensitivity_allison = abs(log10(totalC_high) - log10(totalC_low)) /
                          abs(log10(mult_high)   - log10(mult_low)),

    # OLS slope across all perturbation levels
    ols_slope = log_log_slope(multiplier, totalC_all),

    .groups = "drop"
  )

cat("=== Allison et al. (2010) Sensitivity  [Eq. 16] ===\n")
print(
  as.data.frame(
    sens_df[order(sens_df$parameter, sens_df$functional_group),
            c("functional_group","parameter","n_runs",
              "mult_low","mult_high",
              "sensitivity_allison","ols_slope")]
  ),
  row.names = FALSE, digits = 4
)

write.csv(sens_df, output_table, row.names = FALSE)
cat(sprintf("\nSensitivity table written to: %s\n\n", output_table))

# =============================================================================
# SCATTER PLOT
# =============================================================================
# Merge slope labels back for annotation
plot_df <- res_ok %>%
  left_join(
    sens_df %>%
      transmute(
        functional_group,
        parameter,
        ann = sprintf("%.2f", sensitivity_allison)
      ),
    by = c("functional_group", "parameter")
  )

# One annotation point per fg x parameter: place at the rightmost x value
ann_df <- plot_df %>%
  group_by(functional_group, parameter, ann) %>%
  slice_max(log_multiplier, n = 1, with_ties = FALSE) %>%
  ungroup()

# ---- colour palette (colour-blind safe, Dark2-inspired) --------------------
fg_colors <- c(
  Fast  = "#D95F02",   # orange
  Slow  = "#1B9E77",   # teal
  Necro = "#7570B3"    # purple
)

# ---- x-axis: show pct-change labels alongside the log10(multiplier) value --
# Build a named vector of breaks -> labels
all_mults   <- sort(unique(plot_df$multiplier))
all_logmult <- log10(all_mults)
pct_vals    <- round((all_mults - 1) * 100)
x_labels    <- ifelse(pct_vals >= 0,
                      paste0("+", pct_vals, "%"),
                      paste0(pct_vals, "%"))
x_labels[pct_vals == 0] <- "0%"

# ---- facet label lookup ----------------------------------------------------
param_labs <- c(Vmax = "Vmax", CUE  = "CUE", Tmic = "Tmic")

# ---- build plot ------------------------------------------------------------
p <- ggplot(plot_df,
            aes(x     = log_multiplier,
                y     = log_totalC,
                colour = functional_group)) +
  # Points
  geom_point(size = 2.6, alpha = 0.90) +
  # OLS regression line (in log-log space -- slope = Allison sensitivity)
  geom_smooth(aes(group = functional_group),
              method    = "lm",
              formula   = y ~ x,
              se        = FALSE,
              linewidth = 0.9) +
  # Slope annotations
  geom_text(
    data    = ann_df,
    mapping = aes(x      = log_multiplier,
                  y      = log_totalC,
                  label  = ann,
                  colour = functional_group),
    hjust        = -0.08,
    vjust        = 1.1,
    size         = 4.0,
    lineheight   = 1.3,
    show.legend  = FALSE,
    parse        = FALSE
  ) +
  # One panel per parameter
  facet_wrap(~ parameter,
             scales    = "free_y",
             ncol      = 3,
             labeller  = labeller(parameter = param_labs)) +
  # Scales
  scale_colour_manual(values = fg_colors, name = "Functional group") +
  scale_x_continuous(
    breaks = all_logmult,
    labels = x_labels,
    expand = expansion(mult = c(0.08, 0.28))   # extra room for right-side labels
  ) +
  # Axis labels
  labs(
    title    = "FG-CORPSE Sensitivity Analysis",
    x        = "Parameter multiplier  (log₁₀ scale)",
    y        = expression(log[10](Total~soil~C~~(kg~C~m^{-2})))
  ) +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor  = element_blank(),
    strip.background  = element_rect(fill = "grey90", colour = NA),
    strip.text        = element_text(face = "bold", size = 14),
    legend.position   = "bottom",
    legend.key.width  = unit(1.6, "lines"),
    legend.text       = element_text(size = 13),
    legend.title      = element_text(size = 13),
    axis.text.x       = element_text(size = 11, angle = 20, hjust = 1),
    axis.text.y       = element_text(size = 11),
    axis.title        = element_text(size = 13),
    plot.title        = element_text(size = 15, face = "bold")
  )

ggsave(output_plot, p,
       width  = plot_width,
       height = plot_height,
       units  = "in",
       dpi    = 300)

cat(sprintf("Plot (log-log) written to: %s\n\n", output_plot))

# =============================================================================
# LINEAR-SCALE SCATTER PLOT (same layout, no log transformation)
# =============================================================================
output_plot_linear <- sub("\\.pdf$", "_linear.pdf", output_plot)

# Annotation placed at the rightmost pct_change per fg x parameter
ann_df_lin <- plot_df %>%
  group_by(functional_group, parameter, ann) %>%
  slice_max(pct_change, n = 1, with_ties = FALSE) %>%
  ungroup()

p_lin <- ggplot(plot_df,
                aes(x      = pct_change,
                    y      = totalC_all,
                    colour = functional_group)) +
  # Points
  geom_point(size = 2.6, alpha = 0.90) +
  # Linear regression line on the raw values
  geom_smooth(aes(group = functional_group),
              method    = "lm",
              formula   = y ~ x,
              se        = FALSE,
              linewidth = 0.9) +
  # Sensitivity values annotated (computed in log-log space, shown for reference)
  geom_text(
    data    = ann_df_lin,
    mapping = aes(x      = pct_change,
                  y      = totalC_all,
                  label  = ann,
                  colour = functional_group),
    hjust        = -0.08,
    vjust        = 1.1,
    size         = 4.0,
    lineheight   = 1.3,
    show.legend  = FALSE,
    parse        = FALSE
  ) +
  # One panel per parameter
  facet_wrap(~ parameter,
             scales   = "free_y",
             ncol     = 3,
             labeller = labeller(parameter = param_labs)) +
  # Scales
  scale_colour_manual(values = fg_colors, name = "Functional group") +
  scale_x_continuous(
    breaks = sort(unique(plot_df$pct_change)),
    labels = ifelse(sort(unique(plot_df$pct_change)) > 0,
                    paste0("+", sort(unique(plot_df$pct_change)), "%"),
                    ifelse(sort(unique(plot_df$pct_change)) == 0,
                           "0% (baseline)",
                           paste0(sort(unique(plot_df$pct_change)), "%"))),
    expand = expansion(mult = c(0.08, 0.28))
  ) +
  # Axis labels
  labs(
    title    = "FG-CORPSE Sensitivity Analysis",
    x        = "Parameter adjustment",
    y        = expression(Total~soil~C~~(kg~C~m^{-2}))
  ) +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor  = element_blank(),
    strip.background  = element_rect(fill = "grey90", colour = NA),
    strip.text        = element_text(face = "bold", size = 14),
    legend.position   = "bottom",
    legend.key.width  = unit(1.6, "lines"),
    legend.text       = element_text(size = 13),
    legend.title      = element_text(size = 13),
    axis.text.x       = element_text(size = 11, angle = 20, hjust = 1),
    axis.text.y       = element_text(size = 11),
    axis.title        = element_text(size = 13),
    plot.title        = element_text(size = 15, face = "bold")
  )

ggsave(output_plot_linear, p_lin,
       width  = plot_width,
       height = plot_height,
       units  = "in",
       dpi    = 300)

cat(sprintf("Plot (linear) written to: %s\n\n", output_plot_linear))

