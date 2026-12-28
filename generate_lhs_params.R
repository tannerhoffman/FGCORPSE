# =============================================================================
# generate_lhs_params.R  --  Constrained Latin Hypercube Sampling for FG-CORPSE
# 2026-10-07
#
# Generates n_combos parameter combinations for Vmaxref, eup (CUE), and Tmic
# across all three functional groups (Fast, Slow, Necro), subject to the
# biological ordering constraint that each functional group must be the BEST
# decomposer of its preferred carbon substrate:
#
#   Vmaxref_Fast:  FastFG  > SlowFG  AND FastFG  > NecroFG
#   Vmaxref_Slow:  SlowFG  > FastFG  AND SlowFG  > NecroFG
#   Vmaxref_Necro: NecroFG > FastFG  AND NecroFG > SlowFG
#   eup_Fast:      FastFG  > SlowFG  AND FastFG  > NecroFG
#   eup_Slow:      SlowFG  > FastFG  AND SlowFG  > NecroFG
#   eup_Necro:     NecroFG > FastFG  AND NecroFG > SlowFG
#
# Tmic is sampled freely (no ordering constraint).
# eup values are capped at CUE_MAX after assignment.
#
# SAMPLING STRATEGY
#   1. Generate an n x 21 Latin Hypercube in [0,1].
#   2. Scale each column to the ±50% window around the baseline value.
#   3. For each constrained group (3 columns per group), sort each row so the
#      "home" FG always receives the largest value.  This gives 100% feasible
#      samples with good space-filling coverage.
#
# OUTPUT
#   lhs_param_sets.csv  -- n_combos rows, 22 columns (combo_id + 21 params)
#
# REQUIREMENTS
#   install.packages("lhs")
# =============================================================================

if (!requireNamespace("lhs", quietly = TRUE)) {
  install.packages("lhs", repos = "https://cloud.r-project.org")
}
library(lhs)

# =============================================================================
# CONFIGURATION
# =============================================================================
setwd("/Volumes/GoogleDrive/My Drive/CORPSE_BASIC_NSPP")

# SA manifest -- used to find a 0%-change (baseline) parameter file
manifest_file <- "sensitivity_params/SA_manifest.csv"
sa_params_dir <- "sensitivity_params"

# How many valid parameter combinations to generate
n_combos <- 10000

# Multiplier bounds around each baseline value (0.5 = ±50%)
lower_mult <- 0.5
upper_mult <- 1.5

# CUE physical upper limit (must remain < 1)
CUE_MAX <- 0.95

# Output
output_file <- "lhs_param_sets.csv"

# =============================================================================
# LOAD BASELINE PARAMETERS
# =============================================================================
# Use the first 0%-change run in the manifest as the baseline source
manifest   <- read.csv(manifest_file, stringsAsFactors = FALSE)
base_row   <- manifest[manifest$pct_change == 0, ][1, ]
base_file  <- file.path(sa_params_dir, base_row$file_name)
base_table <- read.csv(base_file, header = TRUE, row.names = 1)

# Convenience: pull one row per FG
b_f <- base_table["Fast",  ]
b_s <- base_table["Slow",  ]
b_n <- base_table["Necro", ]

cat("Baseline parameter file:", base_file, "\n")
cat(sprintf("  FastFG  Vmaxref_Fast=%.3g  eup_Fast=%.4f  Tmic=%.4f\n",
            b_f$Vmaxref_Fast, b_f$eup_Fast, b_f$Tmic))
cat(sprintf("  SlowFG  Vmaxref_Slow=%.3g  eup_Slow=%.4f  Tmic=%.4f\n",
            b_s$Vmaxref_Slow, b_s$eup_Slow, b_s$Tmic))
cat(sprintf("  NecroFG Vmaxref_Necro=%.3g eup_Necro=%.4f Tmic=%.4f\n\n",
            b_n$Vmaxref_Necro, b_n$eup_Necro, b_n$Tmic))

# =============================================================================
# DEFINE SAMPLING RANGES
# Columns of the LHS (21 dimensions, organised as 3 x 7 blocks):
#
#  Dim  1- 3:  Vmaxref_Fast  for [FastFG, SlowFG, NecroFG]   <- constrained
#  Dim  4- 6:  Vmaxref_Slow  for [FastFG, SlowFG, NecroFG]   <- constrained
#  Dim  7- 9:  Vmaxref_Necro for [FastFG, SlowFG, NecroFG]   <- constrained
#  Dim 10-12:  eup_Fast      for [FastFG, SlowFG, NecroFG]   <- constrained
#  Dim 13-15:  eup_Slow      for [FastFG, SlowFG, NecroFG]   <- constrained
#  Dim 16-18:  eup_Necro     for [FastFG, SlowFG, NecroFG]   <- constrained
#  Dim 19-21:  Tmic          for [FastFG, SlowFG, NecroFG]   -- free
# =============================================================================

# Helper: build (lo, hi) vectors for the 3-FG tuple of one parameter
make_range <- function(vf, vs, vn) {
  lo <- c(vf, vs, vn) * lower_mult
  hi <- c(vf, vs, vn) * upper_mult
  list(lo = lo, hi = hi)
}

ranges <- list(
  vm_fast  = make_range(b_f$Vmaxref_Fast,  b_s$Vmaxref_Fast,  b_n$Vmaxref_Fast),
  vm_slow  = make_range(b_f$Vmaxref_Slow,  b_s$Vmaxref_Slow,  b_n$Vmaxref_Slow),
  vm_necro = make_range(b_f$Vmaxref_Necro, b_s$Vmaxref_Necro, b_n$Vmaxref_Necro),
  eup_fast  = make_range(b_f$eup_Fast,  b_s$eup_Fast,  b_n$eup_Fast),
  eup_slow  = make_range(b_f$eup_Slow,  b_s$eup_Slow,  b_n$eup_Slow),
  eup_necro = make_range(b_f$eup_Necro, b_s$eup_Necro, b_n$eup_Necro),
  tmic     = make_range(b_f$Tmic, b_s$Tmic, b_n$Tmic)
)

# =============================================================================
# GENERATE LHS AND SCALE
# =============================================================================
set.seed(42)   # remove or change for a different realisation
cat(sprintf("Generating %d-point LHS in 21 dimensions ...\n", n_combos))
lhs_raw <- randomLHS(n_combos, 21)   # each column is U[0,1]

# Scale [0,1] -> [lo, hi] for each of the 21 columns
scale_cols <- function(lhs, start_col, r) {
  # r$lo and r$hi are length-3 vectors (one per FG)
  for (j in 1:3) {
    lhs[, start_col + j - 1] <- lhs[, start_col + j - 1] *
      (r$hi[j] - r$lo[j]) + r$lo[j]
  }
  lhs
}

lhs_sc <- lhs_raw
lhs_sc <- scale_cols(lhs_sc,  1, ranges$vm_fast)
lhs_sc <- scale_cols(lhs_sc,  4, ranges$vm_slow)
lhs_sc <- scale_cols(lhs_sc,  7, ranges$vm_necro)
lhs_sc <- scale_cols(lhs_sc, 10, ranges$eup_fast)
lhs_sc <- scale_cols(lhs_sc, 13, ranges$eup_slow)
lhs_sc <- scale_cols(lhs_sc, 16, ranges$eup_necro)
lhs_sc <- scale_cols(lhs_sc, 19, ranges$tmic)

# =============================================================================
# APPLY ORDERING CONSTRAINTS
#
# For each constrained group (dims 1-3, 4-6, 7-9, 10-12, 13-15, 16-18):
#   specialist_index:
#     Vmaxref_Fast  -> FG index 1 (FastFG)
#     Vmaxref_Slow  -> FG index 2 (SlowFG)
#     Vmaxref_Necro -> FG index 3 (NecroFG)
#     eup_Fast      -> FG index 1
#     eup_Slow      -> FG index 2
#     eup_Necro     -> FG index 3
#
# SORT-AND-ASSIGN: for each row, sort the three values in descending order,
# then assign the maximum to the specialist and the remaining two to the
# non-specialists.  Non-specialist assignment between SlowFG and NecroFG
# (or FastFG and NecroFG, etc.) is randomised per row for unbiased coverage.
# =============================================================================

enforce_order <- function(mat, start_col, specialist_col) {
  # start_col: first of the 3 columns for this group
  # specialist_col: which of the 3 (1, 2, or 3) must be the largest
  cols <- start_col:(start_col + 2)
  others <- setdiff(1:3, specialist_col)

  for (i in seq_len(nrow(mat))) {
    vals  <- mat[i, cols]
    svals <- sort(vals, decreasing = TRUE)   # [max, mid, min]
    # Assign max to specialist
    mat[i, cols[specialist_col]] <- svals[1]
    # Randomly assign mid and min to the two non-specialists
    perm <- sample(others)
    mat[i, cols[perm[1]]] <- svals[2]
    mat[i, cols[perm[2]]] <- svals[3]
  }
  mat
}

cat("Enforcing ordering constraints ...\n")
lhs_con <- lhs_sc
lhs_con <- enforce_order(lhs_con,  1, specialist_col = 1)   # Vmaxref_Fast:  FastFG
lhs_con <- enforce_order(lhs_con,  4, specialist_col = 2)   # Vmaxref_Slow:  SlowFG
lhs_con <- enforce_order(lhs_con,  7, specialist_col = 3)   # Vmaxref_Necro: NecroFG
lhs_con <- enforce_order(lhs_con, 10, specialist_col = 1)   # eup_Fast:      FastFG
lhs_con <- enforce_order(lhs_con, 13, specialist_col = 2)   # eup_Slow:      SlowFG
lhs_con <- enforce_order(lhs_con, 16, specialist_col = 3)   # eup_Necro:     NecroFG
# Tmic (cols 19-21) is free -- no reordering applied

# =============================================================================
# CUE PHYSICAL CAP
# =============================================================================
cue_cols <- 10:18
lhs_con[, cue_cols] <- pmin(lhs_con[, cue_cols], CUE_MAX)
lhs_con[, cue_cols] <- pmax(lhs_con[, cue_cols], 0.01)   # safety floor

# =============================================================================
# VERIFICATION
# =============================================================================
verify_ordering <- function(mat, start_col, spec_col, label) {
  cols   <- start_col:(start_col + 2)
  others <- setdiff(1:3, spec_col)
  ok <- (mat[, cols[spec_col]] > mat[, cols[others[1]]]) &
        (mat[, cols[spec_col]] > mat[, cols[others[2]]])
  n_bad <- sum(!ok)
  cat(sprintf("  %-20s  %d/%d rows satisfy constraint%s\n",
              label, sum(ok), nrow(mat),
              if (n_bad > 0) paste(" -- WARNING:", n_bad, "violations!") else ""))
}

cat("\nConstraint verification:\n")
verify_ordering(lhs_con,  1, 1, "Vmaxref_Fast (FastFG)")
verify_ordering(lhs_con,  4, 2, "Vmaxref_Slow (SlowFG)")
verify_ordering(lhs_con,  7, 3, "Vmaxref_Necro (NecroFG)")
verify_ordering(lhs_con, 10, 1, "eup_Fast (FastFG)")
verify_ordering(lhs_con, 13, 2, "eup_Slow (SlowFG)")
verify_ordering(lhs_con, 16, 3, "eup_Necro (NecroFG)")

# =============================================================================
# ASSEMBLE OUTPUT DATA FRAME
# =============================================================================
param_df <- data.frame(
  combo_id = seq_len(n_combos),

  # Vmaxref_Fast row: [FastFG, SlowFG, NecroFG]  -- FastFG is specialist
  FGf_Vmaxref_Fast  = lhs_con[,  1],
  FGs_Vmaxref_Fast  = lhs_con[,  2],
  FGn_Vmaxref_Fast  = lhs_con[,  3],

  # Vmaxref_Slow row: SlowFG is specialist
  FGf_Vmaxref_Slow  = lhs_con[,  4],
  FGs_Vmaxref_Slow  = lhs_con[,  5],
  FGn_Vmaxref_Slow  = lhs_con[,  6],

  # Vmaxref_Necro row: NecroFG is specialist
  FGf_Vmaxref_Necro = lhs_con[,  7],
  FGs_Vmaxref_Necro = lhs_con[,  8],
  FGn_Vmaxref_Necro = lhs_con[,  9],

  # eup (CUE) -- same ordering structure as Vmax
  FGf_eup_Fast  = lhs_con[, 10],
  FGs_eup_Fast  = lhs_con[, 11],
  FGn_eup_Fast  = lhs_con[, 12],

  FGf_eup_Slow  = lhs_con[, 13],
  FGs_eup_Slow  = lhs_con[, 14],
  FGn_eup_Slow  = lhs_con[, 15],

  FGf_eup_Necro = lhs_con[, 16],
  FGs_eup_Necro = lhs_con[, 17],
  FGn_eup_Necro = lhs_con[, 18],

  # Tmic -- free
  FGf_Tmic = lhs_con[, 19],
  FGs_Tmic = lhs_con[, 20],
  FGn_Tmic = lhs_con[, 21]
)

write.csv(param_df, output_file, row.names = FALSE)
cat(sprintf("\n%d parameter combinations written to: %s\n", n_combos, output_file))
cat("Column prefix key: FGf_ = FastFG row, FGs_ = SlowFG row, FGn_ = NecroFG row\n")
