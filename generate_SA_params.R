# =============================================================================
# generate_SA_params.R
#
# Generates OAT (one-at-a-time) parameter CSV files for FG-CORPSE sensitivity
# analysis across three microbial parameters and three functional groups.
#
# Parameters varied (group-specific columns only):
#   Vmax  -- Fast → Vmaxref_Fast; Slow → Vmaxref_Slow; Necro → Vmaxref_Necro
#   CUE   -- Fast → eup_Fast;     Slow → eup_Slow;     Necro → eup_Necro
#   Tmic  -- each group's own Tmic row value
#
# Functional groups: Fast, Slow, Necro  ("unspecified" is never changed)
#
# Design: one-at-a-time (OAT)
#   - Only ONE parameter × group combination is perturbed per file.
#   - All other rows and columns stay at reference values.
#
# Output:
#   <output_dir>/SA_<Group>_<Param>_<level>.csv  -- one per run
#   <output_dir>/SA_manifest.csv                 -- index of all runs
# =============================================================================

# =============================================================================
# CONFIGURATION -- edit these before running
# =============================================================================
setwd("/Users/tsh00009/Desktop/CORPSE_CLAUDE/")

# Reference parameter file (all other rows/columns stay at these values)
ref_params_file <- "sensitivityAnalysis/lhsGeneratedParams.csv"

# Where to write the generated parameter files
output_dir <- "sensitivityAnalysis/sensitivity_params"

# Perturbation levels as fractions of the reference value.
# Default: 5 evenly spaced steps from -50 % to +50 %.
# Adjust n_levels or the seq() bounds to change resolution.
n_levels  <- 5
pct_levels <- seq(-0.50, 0.50, length.out = n_levels)
# Resulting levels: -50%, -25%, 0%, +25%, +50%
# The 0% level is numerically identical to the reference and is included so
# every run_id in the manifest can be launched from the same loop.

# =============================================================================
# INTERNALS -- no need to edit below here
# =============================================================================

# Map parameter labels to the group-specific column each functional group controls.
# For Vmax and CUE, only the column matching the functional group is changed.
# For Tmic, every group has a single "Tmic" column (same column name, different row).
param_map <- list(
  Vmax = list(Fast = "Vmaxref_Fast", Slow = "Vmaxref_Slow", Necro = "Vmaxref_Necro"),
  CUE  = list(Fast = "eup_Fast",     Slow = "eup_Slow",     Necro = "eup_Necro"),
  Tmic = list(Fast = "Tmic",         Slow = "Tmic",          Necro = "Tmic")
)

# Functional groups to perturb
fg_groups <- c("Fast", "Slow", "Necro")

# ---- load reference ----------------------------------------------------------
if (!file.exists(ref_params_file)) {
  stop("Reference parameter file not found: ", ref_params_file, call. = FALSE)
}

ref_params <- read.csv(ref_params_file, header = TRUE, row.names = 1,
                       check.names = FALSE)

# Confirm expected rows exist
expected_rows <- c("unspecified", "Fast", "Slow", "Necro")
missing_rows  <- setdiff(expected_rows, rownames(ref_params))
if (length(missing_rows) > 0) {
  stop("Reference parameter table is missing row(s): ",
       paste(missing_rows, collapse = ", "), call. = FALSE)
}

# ---- create output directory ------------------------------------------------
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- generate parameter sets ------------------------------------------------
manifest_rows <- list()

for (fg in fg_groups) {
  for (param_name in names(param_map)) {

    cols <- param_map[[param_name]][[fg]]   # group-specific column(s)

    # Confirm all required columns exist
    missing_cols <- setdiff(cols, colnames(ref_params))
    if (length(missing_cols) > 0) {
      stop("Parameter table missing column(s) needed for ", param_name, ": ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }

    for (pct in pct_levels) {

      # Start from the reference -- only the target row x columns change
      params_mod <- ref_params
      new_vals   <- ref_params[fg, cols] * (1 + pct)

      # Safety check: warn if any value goes negative or (for CUE) above 1
      if (any(new_vals < 0)) {
        warning(sprintf(
          "%s %s at %+.0f%%: scaled value(s) went negative. Check reference.",
          fg, param_name, pct * 100))
      }
      if (param_name == "CUE" && any(new_vals > 1)) {
        warning(sprintf(
          "%s CUE at %+.0f%%: eup value(s) exceed 1.0 (biologically impossible). Check reference.",
          fg, pct * 100))
      }

      params_mod[fg, cols] <- new_vals

      # Build a readable run ID and file name
      # e.g.  SA_Fast_Vmax_neg50pct   SA_Slow_Tmic_pos25pct
      sign_label <- ifelse(pct < 0, "neg", "pos")
      pct_label  <- sprintf("%02dpct", abs(round(pct * 100)))
      if (pct == 0) { sign_label <- ""; pct_label <- "00pct" }

      run_id    <- paste0("SA_", fg, "_", param_name, "_", sign_label, pct_label)
      file_name <- paste0(run_id, ".csv")
      out_path  <- file.path(output_dir, file_name)

      write.csv(params_mod, file = out_path)

      # Record in manifest
      manifest_rows[[length(manifest_rows) + 1]] <- data.frame(
        run_id           = run_id,
        functional_group = fg,
        parameter        = param_name,
        pct_change       = round(pct * 100),
        multiplier       = round(1 + pct, 4),
        file_name        = file_name,
        stringsAsFactors = FALSE
      )
    }
  }
}

# ---- write manifest ----------------------------------------------------------
manifest <- do.call(rbind, manifest_rows)
manifest_path <- file.path(output_dir, "SA_manifest.csv")
write.csv(manifest, file = manifest_path, row.names = FALSE)

# ---- summary -----------------------------------------------------------------
cat(sprintf(
  "\nDone.\n  %d parameter sets written to: %s\n  Manifest: %s\n\n",
  nrow(manifest), output_dir, manifest_path
))

cat("Run breakdown:\n")
cat(sprintf("  Functional groups : %s\n", paste(fg_groups, collapse = ", ")))
cat(sprintf("  Parameters        : %s\n", paste(names(param_map), collapse = ", ")))
cat(sprintf("  Levels per combo  : %d  (%s)\n",
            n_levels,
            paste0(round(pct_levels * 100), "%", collapse = ", ")))
cat(sprintf("  Total runs        : %d x %d x %d = %d\n",
            length(fg_groups), length(param_map), n_levels,
            length(fg_groups) * length(param_map) * n_levels))

cat("\nFirst few rows of manifest:\n")
print(head(manifest, 9), row.names = FALSE)
