# =============================================================================
# lhs_analysis.R  --  FG-CORPSE LHS parameter sweep post-processing
# 2026-10-14
#
# Reads lhs_results.csv (from lhs_runner.R) and lhs_param_sets.csv
# (from generate_lhs_params.R), joins them on combo_id, and produces
# seven diagnostic figures:
#
#   Fig 1  --  lhs_fig1_totalC_histogram.pdf
#              Histogram of totalC_all across all runs; observed value marked.
#
#   Fig 2  --  lhs_fig2_rmse_histogram.pdf
#              Histogram of RMSE (absolute error vs observed totalC).
#
#   Fig 3  --  lhs_fig3_rmse_cdf.pdf
#              Empirical CDF of RMSE -- "X% of runs within Y kg C/m2".
#
#   Fig 4  --  lhs_fig4_dotty_plots.pdf
#              21-panel dotty plots: each parameter vs totalC_all, points
#              coloured by RMSE (low = dark blue, high = yellow).
#
#   Fig 5  --  lhs_fig5_behavioral_densities.pdf
#              Density overlays (behavioral vs all runs) for each parameter.
#              Behavioral threshold is the bottom BEHAVIORAL_PCT % of RMSE.
#
#   Fig 6  --  lhs_fig6_correlation_heatmap.pdf
#              Spearman rank correlation of each parameter with totalC_all,
#              displayed as a horizontal bar chart ranked by |correlation|.
#
#   Fig 7  --  lhs_fig7_parallel_coords.pdf
#              Parallel-coordinates plot of the top TOP_N lowest-RMSE combos,
#              parameters normalised to [0,1], lines coloured by RMSE rank.
#
# REQUIREMENTS
#   install.packages(c("ggplot2", "dplyr", "tidyr"))
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# =============================================================================
# CONFIGURATION
# =============================================================================
setwd("/Users/tsh00009/Desktop/CORPSE_CLAUDE/Parameterization/")

results_file  <- "lhs_results.csv"
lhs_file      <- "lhs_param_sets.csv"

# Observed total soil C (kg C/m2) -- must match value used in lhs_runner.R
obs_totalC_kgCm2 <- 8.84   # <-- FILL IN, e.g. 8.5

# Behavioral threshold: bottom X% of RMSE are "behavioral"
BEHAVIORAL_PCT <- 10   # percent

# Number of top combos to show in the parallel-coordinates plot
TOP_N <- 100

# Output directory for figures (created if it doesn't exist)
out_dir <- "lhs_figures"
dir.create(out_dir, showWarnings = FALSE)

# Plot dimensions (inches)
W_wide  <- 14
H_wide  <- 6
W_sq    <- 9
H_sq    <- 9

# =============================================================================
# COLOUR PALETTE
# =============================================================================
# Sequential RMSE colour: viridis-D reversed (low RMSE = dark blue/purple,
# high RMSE = yellow). Applied via scale_color_viridis_c(direction = -1).
#
# Two-group colours (behavioral vs all):
#   All runs  : #AAAAAA  (neutral mid-grey)
#   Behavioral: #2166AC  (strong blue, distinct from grey under CVD)
COL_ALL  <- "#AAAAAA"
COL_BEHV <- "#2166AC"

# Observed-value marker: high-contrast orange
COL_OBS  <- "#D95F02"

# Diverging correlation bar: negative = blue, zero = white, positive = red
COL_NEG  <- "#2166AC"
COL_POS  <- "#B2182B"

# =============================================================================
# SHARED THEME
# =============================================================================
theme_lhs <- function(base_size = 11) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      strip.text        = element_text(face = "bold", size = 9),
      legend.position   = "right",
      legend.key.width  = unit(1.4, "lines"),
      plot.title        = element_text(face = "bold", size = base_size + 1),
      plot.subtitle     = element_text(size = base_size - 1, colour = "grey40"),
      plot.caption      = element_text(size = 8, colour = "grey50", hjust = 1),
      axis.title        = element_text(size = base_size)
    )
}

# =============================================================================
# LOAD AND JOIN DATA
# =============================================================================
results <- read.csv(results_file, stringsAsFactors = FALSE)
lhs     <- read.csv(lhs_file,     stringsAsFactors = FALSE)

ok <- results[results$status == "OK" & is.finite(results$totalC_all), ]

cat(sprintf("Loaded %d results  |  %d OK\n", nrow(results), nrow(ok)))

# Join parameter values to results
df <- merge(ok, lhs, by = "combo_id", all.x = TRUE)

# Parameter column names (21 dimensions)
param_cols <- c(
  "FGf_Vmaxref_Fast",  "FGs_Vmaxref_Fast",  "FGn_Vmaxref_Fast",
  "FGf_Vmaxref_Slow",  "FGs_Vmaxref_Slow",  "FGn_Vmaxref_Slow",
  "FGf_Vmaxref_Necro", "FGs_Vmaxref_Necro", "FGn_Vmaxref_Necro",
  "FGf_eup_Fast",      "FGs_eup_Fast",      "FGn_eup_Fast",
  "FGf_eup_Slow",      "FGs_eup_Slow",      "FGn_eup_Slow",
  "FGf_eup_Necro",     "FGs_eup_Necro",     "FGn_eup_Necro",
  "FGf_Tmic",          "FGs_Tmic",           "FGn_Tmic"
)

# Readable labels for facet strips
param_labels <- c(
  "FGf_Vmaxref_Fast"  = "Vmax_Fast\n(FastFG)",
  "FGs_Vmaxref_Fast"  = "Vmax_Fast\n(SlowFG)",
  "FGn_Vmaxref_Fast"  = "Vmax_Fast\n(NecroFG)",
  "FGf_Vmaxref_Slow"  = "Vmax_Slow\n(FastFG)",
  "FGs_Vmaxref_Slow"  = "Vmax_Slow\n(SlowFG)",
  "FGn_Vmaxref_Slow"  = "Vmax_Slow\n(NecroFG)",
  "FGf_Vmaxref_Necro" = "Vmax_Necro\n(FastFG)",
  "FGs_Vmaxref_Necro" = "Vmax_Necro\n(SlowFG)",
  "FGn_Vmaxref_Necro" = "Vmax_Necro\n(NecroFG)",
  "FGf_eup_Fast"      = "cue_Fast\n(FastFG)",
  "FGs_eup_Fast"      = "cue_Fast\n(SlowFG)",
  "FGn_eup_Fast"      = "cue_Fast\n(NecroFG)",
  "FGf_eup_Slow"      = "cue_Slow\n(FastFG)",
  "FGs_eup_Slow"      = "cue_Slow\n(SlowFG)",
  "FGn_eup_Slow"      = "cue_Slow\n(NecroFG)",
  "FGf_eup_Necro"     = "cue_Necro\n(FastFG)",
  "FGs_eup_Necro"     = "cue_Necro\n(SlowFG)",
  "FGn_eup_Necro"     = "cue_Necro\n(NecroFG)",
  "FGf_Tmic"          = "Tmic\n(FastFG)",
  "FGs_Tmic"          = "Tmic\n(SlowFG)",
  "FGn_Tmic"          = "Tmic\n(NecroFG)"
)

has_obs <- !is.na(obs_totalC_kgCm2)
has_rmse <- has_obs && all(is.finite(df$RMSE))

# Behavioral flag
if (has_rmse) {
  rmse_thresh <- quantile(df$RMSE, BEHAVIORAL_PCT / 100, na.rm = TRUE)
  df$behavioral <- df$RMSE <= rmse_thresh
  n_behav <- sum(df$behavioral)
  cat(sprintf(
    "Behavioral threshold (bottom %d%%): RMSE <= %.4f  (%d combos)\n",
    BEHAVIORAL_PCT, rmse_thresh, n_behav
  ))
}

# =============================================================================
# FIGURE 1 -- totalC_all histogram
# =============================================================================
cat("Plotting Fig 1: totalC histogram ...\n")

p1 <- ggplot(df, aes(x = totalC_all)) +
  geom_histogram(bins = 60, fill = COL_ALL, colour = "white", linewidth = 0.25) +
  { if (has_obs)
      geom_vline(xintercept = obs_totalC_kgCm2,
                 colour = COL_OBS, linewidth = 1.2, linetype = "dashed")
  } +
  { if (has_obs)
      annotate("text",
               x = obs_totalC_kgCm2, y = Inf,
               label = sprintf("Observed\n%.3f", obs_totalC_kgCm2),
               colour = COL_OBS, hjust = -0.1, vjust = 1.3, size = 3.5)
  } +
  labs(
    title    = "Distribution of simulated total soil C across LHS parameter space",
    subtitle = sprintf("%d successful runs  |  500-year FG-CORPSE spinup", nrow(df)),
    x        = expression(Total~soil~C~~(kg~C~m^{-2})),
    y        = "Frequency",
    caption  = "Dashed line = observed value"
  ) +
  theme_lhs() +
  geom_vline(xintercept = 8.84, color = "#CC5500", linewidth = 2, linetype = "dashed") +
  annotate("text", x = 10.2, y = 550, label = "Observed\n8.84", color = "#CC5500")

ggsave(file.path(out_dir, "lhs_fig1_totalC_histogram.pdf"),
       p1, width = W_wide, height = H_wide * 0.75, units = "in", dpi = 150)

# =============================================================================
# FIGURE 2 -- RMSE histogram
# =============================================================================
if (has_rmse) {
  cat("Plotting Fig 2: RMSE histogram ...\n")

  p2 <- ggplot(df, aes(x = RMSE)) +
    geom_histogram(bins = 60, fill = COL_ALL, colour = "white", linewidth = 0.25) +
    { if (exists("rmse_thresh"))
        geom_vline(xintercept = rmse_thresh,
                   colour = COL_BEHV, linewidth = 1.2, linetype = "dashed")
    } +
    { if (exists("rmse_thresh"))
        annotate("text",
                 x = rmse_thresh, y = Inf,
                 label = sprintf("Bottom %d%%\n%.3f", BEHAVIORAL_PCT, rmse_thresh),
                 colour = COL_BEHV, hjust = -0.1, vjust = 1.3, size = 3.5)
    } +
    labs(
      title    = "Distribution of RMSE across LHS parameter combinations",
      subtitle = sprintf("RMSE = |totalC_all - %.3f kg C/m²|", obs_totalC_kgCm2),
      x        = expression(RMSE~~(kg~C~m^{-2})),
      y        = "Count",
      caption  = sprintf("Dashed line = bottom %d%% behavioral threshold", BEHAVIORAL_PCT)
    ) +
    theme_lhs()

  ggsave(file.path(out_dir, "lhs_fig2_rmse_histogram.pdf"),
         p2, width = W_wide, height = H_wide * 0.75, units = "in", dpi = 150)
} else {
  cat("Skipping Fig 2 (no observed value set or RMSE not finite)\n")
}

# =============================================================================
# FIGURE 3 -- RMSE empirical CDF
# =============================================================================
if (has_rmse) {
  cat("Plotting Fig 3: RMSE CDF ...\n")

  p3 <- ggplot(df, aes(x = RMSE)) +
    stat_ecdf(geom = "step", colour = COL_BEHV, linewidth = 1.0) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, 0.1)) +
    labs(
      title    = "Empirical CDF of RMSE",
      subtitle = "Read: 'X% of runs fell within Y kg C/m² of the observed value'",
      x        = expression(RMSE~~(kg~C~m^{-2})),
      y        = "Cumulative proportion of runs",
      caption  = sprintf("n = %d successful runs", nrow(df))
    ) +
    theme_lhs()

  ggsave(file.path(out_dir, "lhs_fig3_rmse_cdf.pdf"),
         p3, width = W_sq * 0.85, height = H_sq * 0.75, units = "in", dpi = 150)
} else {
  cat("Skipping Fig 3 (no observed value set)\n")
}

# =============================================================================
# FIGURE 4 -- Dotty plots (21 panels)
# =============================================================================
cat("Plotting Fig 4: dotty plots ...\n")

dotty_long <- df %>%
  select(combo_id, totalC_all, RMSE, all_of(param_cols)) %>%
  pivot_longer(cols = all_of(param_cols),
               names_to  = "parameter",
               values_to = "param_value") %>%
  mutate(parameter = factor(parameter, levels = param_cols))

p4 <- ggplot(dotty_long,
             aes(x = param_value, y = totalC_all,
                 colour = if (has_rmse) RMSE else NULL)) +
  geom_point(size = 0.6, alpha = 0.35, stroke = 0) +
  { if (has_obs)
      geom_hline(yintercept = obs_totalC_kgCm2,
                 colour = COL_OBS, linewidth = 0.7, linetype = "dashed")
  } +
  facet_wrap(~ parameter,
             scales   = "free_x",
             ncol     = 7,
             labeller = labeller(parameter = param_labels)) +
  { if (has_rmse)
      scale_colour_viridis_c(
        name      = expression(RMSE~~(kg~C~m^{-2})),
        direction = -1,   # low RMSE = dark blue
        option    = "D"
      )
  } +
  { if (!has_rmse)
      scale_colour_manual(values = COL_ALL, guide = "none")
  } +
  labs(
    title    = "Parameter Value vs Simulated Total Soil C",
    x        = "Parameter value",
    y        = expression(Total~soil~C~~(kg~C~m^{-2}))
  ) +
  theme_lhs(base_size = 9) +
  theme(legend.position   = "right",
        axis.text.x       = element_text(size = 7, angle = 30, hjust = 1),
        panel.grid.major  = element_line(colour = "grey92"))

ggsave(file.path(out_dir, "lhs_fig4_dotty_plots.pdf"),
       p4, width = 20, height = 10, units = "in", dpi = 150)

# =============================================================================
# FIGURE 5 -- Behavioral vs all parameter density plots
# =============================================================================
if (has_rmse) {
  cat("Plotting Fig 5: behavioral density overlays ...\n")

  dens_long <- df %>%
    select(combo_id, behavioral, all_of(param_cols)) %>%
    pivot_longer(cols = all_of(param_cols),
                 names_to  = "parameter",
                 values_to = "param_value") %>%
    mutate(
      parameter = factor(parameter, levels = param_cols),
      group     = ifelse(behavioral, "Behavioral", "All runs")
    )

  # Plot all runs first (grey), behavioral on top (blue)
  p5 <- ggplot(dens_long,
               aes(x = param_value,
                   colour = group,
                   fill   = group)) +
    geom_density(data = filter(dens_long, group == "All runs"),
                 alpha = 0.20, linewidth = 0.5) +
    geom_density(data = filter(dens_long, group == "Behavioral"),
                 alpha = 0.40, linewidth = 0.8) +
    facet_wrap(~ parameter,
               scales   = "free",
               ncol     = 7,
               labeller = labeller(parameter = param_labels)) +
    scale_colour_manual(
      name   = NULL,
      values = c("All runs" = COL_ALL, "Behavioral" = COL_BEHV)
    ) +
    scale_fill_manual(
      name   = NULL,
      values = c("All runs" = COL_ALL, "Behavioral" = COL_BEHV)
    ) +
    labs(
      title    = "Parameter distributions: behavioral vs all runs",
      subtitle = sprintf(
        "Behavioral = bottom %d%% of RMSE (RMSE ≤ %.4f kg C/m²)  |  n_behavioral = %d",
        BEHAVIORAL_PCT, rmse_thresh, n_behav
      ),
      x = "Parameter value",
      y = "Density"
    ) +
    theme_lhs(base_size = 9) +
    theme(legend.position  = "bottom",
          axis.text.x      = element_text(size = 7, angle = 30, hjust = 1),
          panel.grid.major = element_line(colour = "grey92"))

  ggsave(file.path(out_dir, "lhs_fig5_behavioral_densities.pdf"),
         p5, width = 20, height = 10, units = "in", dpi = 150)
} else {
  cat("Skipping Fig 5 (no observed value set)\n")
}

# =============================================================================
# FIGURE 6 -- Spearman rank correlation bar chart
# =============================================================================
cat("Plotting Fig 6: Spearman correlation chart ...\n")

spearman_r <- sapply(param_cols, function(p) {
  cor(df[[p]], df$totalC_all, method = "spearman", use = "complete.obs")
})

corr_df <- data.frame(
  parameter = factor(param_cols,
                     levels = param_cols[order(abs(spearman_r))]),
  label     = param_labels[param_cols],
  rho       = spearman_r,
  stringsAsFactors = FALSE
) %>%
  mutate(
    label = factor(label, levels = label[order(abs(rho))]),
    sign  = ifelse(rho >= 0, "Positive", "Negative")
  )

p6 <- ggplot(corr_df,
             aes(x = rho, y = label, fill = sign)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey20", linewidth = 0.4) +
  scale_fill_manual(
    name   = "Direction",
    values = c("Positive" = COL_POS, "Negative" = COL_NEG)
  ) +
  scale_x_continuous(limits = c(-1, 1),
                     breaks = seq(-1, 1, 0.25),
                     labels = function(x) sprintf("%.2f", x)) +
  labs(
    title    = "Spearman rank correlation: parameter vs total soil C",
    subtitle = "Parameters ranked by |ρ|",
    x        = "Spearman ρ  (parameter vs totalC_all)",
    y        = NULL,
    caption  = sprintf("n = %d successful runs", nrow(df))
  ) +
  theme_lhs() +
  theme(legend.position = "bottom",
        axis.text.y     = element_text(size = 8))

ggsave(file.path(out_dir, "lhs_fig6_correlation_heatmap.pdf"),
       p6, width = 10, height = 11, units = "in", dpi = 150)

# =============================================================================
# FIGURE 7 -- Parallel coordinates for top-N combos
# =============================================================================
if (has_rmse) {
  cat(sprintf("Plotting Fig 7: parallel coordinates (top %d combos) ...\n", TOP_N))

  top_df <- df %>%
    arrange(RMSE) %>%
    slice_head(n = min(TOP_N, nrow(df))) %>%
    mutate(rmse_rank = seq_len(n()))

  # Normalise each parameter to [0, 1] across the FULL dataset (not just top-N)
  # so that the lines show where top-N sits relative to the full sampled range.
  norm_min <- sapply(param_cols, function(p) min(df[[p]], na.rm = TRUE))
  norm_max <- sapply(param_cols, function(p) max(df[[p]], na.rm = TRUE))

  pc_long <- top_df %>%
    select(combo_id, rmse_rank, RMSE, all_of(param_cols)) %>%
    pivot_longer(cols = all_of(param_cols),
                 names_to  = "parameter",
                 values_to = "param_value") %>%
    mutate(
      parameter  = factor(parameter, levels = param_cols),
      param_norm = (param_value - norm_min[as.character(parameter)]) /
                   (norm_max[as.character(parameter)] - norm_min[as.character(parameter)])
    )

  p7 <- ggplot(pc_long,
               aes(x      = parameter,
                   y      = param_norm,
                   group  = combo_id,
                   colour = RMSE)) +
    geom_line(alpha = 0.55, linewidth = 0.5) +
    scale_colour_viridis_c(
      name      = expression(RMSE~~(kg~C~m^{-2})),
      direction = -1,
      option    = "D"
    ) +
    scale_x_discrete(labels = param_labels) +
    scale_y_continuous(breaks = c(0, 0.5, 1),
                       labels = c("Min", "Mid", "Max")) +
    labs(
      title    = sprintf("Parallel coordinates: top %d lowest-RMSE parameter combinations",
                         min(TOP_N, nrow(df))),
      subtitle = "Each line = one parameter combo  |  Y-axis = normalised to [min, max] of full LHS range  |  Colour = RMSE (blue = best fit)",
      x        = NULL,
      y        = "Normalised parameter value"
    ) +
    theme_lhs() +
    theme(axis.text.x      = element_text(angle = 40, hjust = 1, size = 8),
          panel.grid.major.x = element_line(colour = "grey80", linewidth = 0.8),
          panel.grid.major.y = element_line(colour = "grey92"),
          legend.position  = "right")

  ggsave(file.path(out_dir, "lhs_fig7_parallel_coords.pdf"),
         p7, width = W_wide + 4, height = H_wide, units = "in", dpi = 150)
} else {
  cat("Skipping Fig 7 (no observed value set)\n")
}

# =============================================================================
# SUMMARY
# =============================================================================
cat(sprintf("\nAll figures written to: %s/\n", out_dir))
cat("  lhs_fig1_totalC_histogram.pdf\n")
if (has_rmse) cat("  lhs_fig2_rmse_histogram.pdf\n")
if (has_rmse) cat("  lhs_fig3_rmse_cdf.pdf\n")
cat("  lhs_fig4_dotty_plots.pdf\n")
if (has_rmse) cat("  lhs_fig5_behavioral_densities.pdf\n")
cat("  lhs_fig6_correlation_heatmap.pdf\n")
if (has_rmse) cat("  lhs_fig7_parallel_coords.pdf\n")

if (!has_obs) {
  cat("\nNOTE: obs_totalC_kgCm2 is NA -- Figs 2, 3, 5, 7 were skipped.\n")
  cat("      Set obs_totalC_kgCm2 in the CONFIGURATION block and re-run.\n")
}

# Print top-10 combos if RMSE available
if (has_rmse) {
  best <- df %>% arrange(RMSE) %>% slice_head(n = 10)
  cat("\nTop 10 lowest-RMSE parameter combinations:\n")
  print(best[, c("combo_id", "totalC_all", "RMSE")],
        row.names = FALSE, digits = 5)
}

