# =============================================================================
# lhs_runner_parallel.R  --  FG-CORPSE LHS sweep, parallel edition
# 2026-11-02
#
# Drop-in replacement for lhs_runner.R that runs combos in parallel across
# multiple CPU cores.  Output file (lhs_results.csv) has exactly the same
# columns as the serial version; results from interrupted runs are picked up
# automatically on restart.
#
# HOW IT WORKS
# ------------
#   1. A cluster of R worker processes is created (one per requested core).
#   2. Every worker sources the CORPSE functions file once on start-up,
#      which compiles corpse_kernel.cpp in that worker's temp directory.
#   3. All shared data (initial pools, climate drivers, LHS table, etc.) are
#      exported to every worker.
#   4. Combos are processed in batches (BATCH_SIZE combos per batch).
#      After each batch the results are appended to lhs_results.csv so you
#      can interrupt and resume at any time -- only unfinished combos run.
#   5. Failed combos (model errors) are recorded with status "ERROR: ..."
#      just like the serial runner.
#
# EXPECTED SPEED-UP
#   N_CORES workers → roughly N_CORES× faster wall-clock time.
#   At 30 s/combo and 10,000 combos:
#     1 core  → ~83 h
#     4 cores → ~21 h
#     8 cores → ~10.5 h
#    16 cores → ~5.2 h
#
# REQUIREMENTS
#   install.packages("Rcpp")
#   A C++ compiler (Rtools on Windows, Xcode CLI on macOS, build-essential on Linux)
#   The 'parallel' package ships with base R -- no extra install needed.
# =============================================================================

library(parallel)

# =============================================================================
# CONFIGURATION -- edit these paths before running
# =============================================================================

setwd("/Volumes/GoogleDrive/My Drive/CORPSE_BASIC_NSPP")

# Rcpp wrapper (sources and compiles corpse_kernel.cpp on first run)
corpse_functions_file <- "CORPSE_Functions_Bioenergy_V2_rcpp.R"

# Baseline parameter file
use_sa_manifest     <- TRUE
manifest_file       <- "sensitivity_params/SA_manifest.csv"
sa_params_dir       <- "sensitivity_params"
baseline_param_file <- ""   # used only when use_sa_manifest = FALSE

# LHS parameter combinations produced by generate_lhs_params.R
lhs_file <- "lhs_param_sets.csv"

# Initial pool files
bulk_int_file       <- "FG_CORPSE initial inputs/initial bulk 2023_02_22.csv"
rhizo_int_file      <- "FG_CORPSE initial inputs/initial rhizo 2023_02_22.csv"
litter_int_file     <- "FG_CORPSE initial inputs/initial litter 2023_02_22.csv"
funcgroups_int_file <- "FG_CORPSE initial inputs/initial func_groups 2023_02_22.csv"

# Climate drivers and litter inputs
soilT_file   <- "FG_CORPSE initial inputs/AvgSoilT.csv"
soilVWC_file <- "FG_CORPSE initial inputs/AvgSoilVWC.csv"
input_file   <- "FG_CORPSE initial inputs/input 2023_02_22.csv"

# ===========================================================================
# OBSERVED TOTAL SOIL C (kg C m-2)
# Set this to your field measurement.  RMSE is computed as abs(totalC_all - obs).
# ===========================================================================
obs_totalC_kgCm2 <- NA_real_   # <-- FILL IN before running, e.g. 8.5

# Number of years to run each spinup
nyears <- 2

# Where to write / resume results
results_file <- "lhs_results.csv"

# ---------------------------------------------------------------------------
# PARALLEL SETTINGS
# ---------------------------------------------------------------------------
# Number of worker cores.  Leave as NULL to auto-detect (all logical cores - 1).
# On a shared machine you may want to set this explicitly, e.g. N_CORES <- 4.
N_CORES <- NULL

# Combos processed per batch before writing a checkpoint.
# Larger batches = less I/O overhead; smaller batches = more frequent saves.
# A batch of 50 combos at 30 s/combo takes ~15 min wall-clock on 4 cores.
BATCH_SIZE <- 50

# =============================================================================
# SETUP -- runs once in the main process
# =============================================================================

source(corpse_functions_file)

crash <- function(msg) stop(msg, call. = FALSE)

# ---- load baseline parameter table ------------------------------------------
if (use_sa_manifest) {
  manifest  <- read.csv(manifest_file, stringsAsFactors = FALSE)
  base_row  <- manifest[manifest$pct_change == 0, ][1, ]
  base_file <- file.path(sa_params_dir, base_row$file_name)
} else {
  base_file <- baseline_param_file
}
base_param_table <- read.csv(base_file, header = TRUE, row.names = 1)
cat("Baseline parameter file:", base_file, "\n")

# ---- load LHS combos --------------------------------------------------------
lhs_combos <- read.csv(lhs_file, stringsAsFactors = FALSE)
n_combos   <- nrow(lhs_combos)
cat(sprintf("LHS parameter combinations: %d\n", n_combos))

# ---- load shared data -------------------------------------------------------
bulk_int_raw       <- read.csv(bulk_int_file)
rhizo_int_raw      <- read.csv(rhizo_int_file)
litter_int_raw     <- read.csv(litter_int_file)
funcgroups_int_raw <- read.csv(funcgroups_int_file)

soilT   <- as.matrix(read.csv(soilT_file))
soilVWC <- as.matrix(read.csv(soilVWC_file))

input <- read.csv(input_file, header = TRUE)

in_leaf_litter_fastfrac <- input$leaf_litter_fastfrac
in_root_litter_fastfrac <- input$root_litter_fastfrac
froot_turnover_c        <- input$froot_turnover_c
froot_turnover_n        <- input$froot_turnover_n
litter_production_c     <- input$agrd_turnover_c
litter_production_n     <- input$agrd_turnover_n

# ---- fixed parameters -------------------------------------------------------
nsites    <- 1
timestep  <- nrow(input)
CORPSEstep <- 1 / 365

litter_transfer_to_soil <- 1 / 365
claymod    <- 1.0
inorg_Ndep <- 0.005
rhizoC_flux <- 0.0676 / 365
rhizo_frac  <- 0.10
porosity    <- 0.5

# ---- pool structure ---------------------------------------------------------
pool_column_names <- c(
  "uFastC", "uSlowC", "uNecroC",
  "pFastC", "pSlowC", "pNecroC",
  "livingMicrobeC",
  "uFastN", "uSlowN", "uNecroN",
  "pFastN", "pSlowN", "pNecroN",
  "inorganicN",
  "CO2",
  "livingMicrobeN"
)
ncolnames <- length(pool_column_names)

totalC_cols <- c("uFastC", "uSlowC", "uNecroC",
                 "pFastC", "pSlowC", "pNecroC",
                 "livingMicrobeC")

make_pool <- function() {
  matrix(0, nrow = nsites, ncol = ncolnames,
         dimnames = list(NULL, pool_column_names))
}

init_bulk   <- make_pool()
init_rhizo  <- make_pool()
init_litter <- make_pool()

init_bulk[1:nsites,   1:ncolnames] <- as.matrix(bulk_int_raw[1:nsites,   1:ncolnames])
init_rhizo[1:nsites,  1:ncolnames] <- as.matrix(rhizo_int_raw[1:nsites,  1:ncolnames])
init_litter[1:nsites, 1:ncolnames] <- as.matrix(litter_int_raw[1:nsites, 1:ncolnames])

# ---- column map for LHS parameter overrides ---------------------------------
lhs_col_map <- list(
  list(lhs = "FGf_Vmaxref_Fast",  row = "Fast",  col = "Vmaxref_Fast"),
  list(lhs = "FGs_Vmaxref_Fast",  row = "Slow",  col = "Vmaxref_Fast"),
  list(lhs = "FGn_Vmaxref_Fast",  row = "Necro", col = "Vmaxref_Fast"),
  list(lhs = "FGf_Vmaxref_Slow",  row = "Fast",  col = "Vmaxref_Slow"),
  list(lhs = "FGs_Vmaxref_Slow",  row = "Slow",  col = "Vmaxref_Slow"),
  list(lhs = "FGn_Vmaxref_Slow",  row = "Necro", col = "Vmaxref_Slow"),
  list(lhs = "FGf_Vmaxref_Necro", row = "Fast",  col = "Vmaxref_Necro"),
  list(lhs = "FGs_Vmaxref_Necro", row = "Slow",  col = "Vmaxref_Necro"),
  list(lhs = "FGn_Vmaxref_Necro", row = "Necro", col = "Vmaxref_Necro"),
  list(lhs = "FGf_eup_Fast",      row = "Fast",  col = "eup_Fast"),
  list(lhs = "FGs_eup_Fast",      row = "Slow",  col = "eup_Fast"),
  list(lhs = "FGn_eup_Fast",      row = "Necro", col = "eup_Fast"),
  list(lhs = "FGf_eup_Slow",      row = "Fast",  col = "eup_Slow"),
  list(lhs = "FGs_eup_Slow",      row = "Slow",  col = "eup_Slow"),
  list(lhs = "FGn_eup_Slow",      row = "Necro", col = "eup_Slow"),
  list(lhs = "FGf_eup_Necro",     row = "Fast",  col = "eup_Necro"),
  list(lhs = "FGs_eup_Necro",     row = "Slow",  col = "eup_Necro"),
  list(lhs = "FGn_eup_Necro",     row = "Necro", col = "eup_Necro"),
  list(lhs = "FGf_Tmic",          row = "Fast",  col = "Tmic"),
  list(lhs = "FGs_Tmic",          row = "Slow",  col = "Tmic"),
  list(lhs = "FGn_Tmic",          row = "Necro", col = "Tmic")
)

# ---- check obs_totalC -------------------------------------------------------
if (is.na(obs_totalC_kgCm2)) {
  warning("obs_totalC_kgCm2 is NA -- error_abs, error_sq and RMSE will be NA.\n",
          "Set obs_totalC_kgCm2 in the CONFIGURATION block before running.")
}

# =============================================================================
# WORKER FUNCTION
# run_one_combo(ci) -- runs one LHS combination (ci = row index into lhs_combos)
# Returns a named list with one element per results column.
# All data it needs must be in its environment (exported to the cluster).
# =============================================================================

run_one_combo <- function(ci) {

  combo    <- lhs_combos[ci, ]
  combo_id <- combo$combo_id

  run_start <- proc.time()[["elapsed"]]

  # ---- build parameter table for this combo ----------------------------------
  param_table <- base_param_table

  for (m in lhs_col_map) {
    param_table[m$row, m$col] <- combo[[m$lhs]]
  }

  params   <- param_table["unspecified", ]
  params_f <- param_table["Fast",  ]
  params_s <- param_table["Slow",  ]
  params_n <- param_table["Necro", ]

  params   <- prep_corpse_params(params)
  params_f <- prep_corpse_params(params_f)
  params_s <- prep_corpse_params(params_s)
  params_n <- prep_corpse_params(params_n)

  # ---- reset pool state ------------------------------------------------------
  bulk   <- init_bulk
  rhizo  <- init_rhizo
  litter <- init_litter

  bulk[,   "livingMicrobeN"] <- bulk[,   "livingMicrobeC"] / params$CN_Microbe
  rhizo[,  "livingMicrobeN"] <- rhizo[,  "livingMicrobeC"] / params$CN_Microbe
  litter[, "livingMicrobeN"] <- litter[, "livingMicrobeC"] / params$CN_Microbe

  shared_inorganicN <- numeric(nsites)

  # ---- reset functional group biomass scalars --------------------------------
  bulk_f_c  <- funcgroups_int_raw$bulk_f_c
  bulk_f_n  <- funcgroups_int_raw$bulk_f_n
  bulk_s_c  <- funcgroups_int_raw$bulk_s_c
  bulk_s_n  <- funcgroups_int_raw$bulk_s_n
  bulk_n_c  <- funcgroups_int_raw$bulk_n_c
  bulk_n_n  <- funcgroups_int_raw$bulk_n_n

  rhizo_f_c <- funcgroups_int_raw$rhizo_f_c
  rhizo_f_n <- funcgroups_int_raw$rhizo_f_n
  rhizo_s_c <- funcgroups_int_raw$rhizo_s_c
  rhizo_s_n <- funcgroups_int_raw$rhizo_s_n
  rhizo_n_c <- funcgroups_int_raw$rhizo_n_c
  rhizo_n_n <- funcgroups_int_raw$rhizo_n_n

  litter_f_c <- funcgroups_int_raw$litter_f_c
  litter_f_n <- funcgroups_int_raw$litter_f_n
  litter_s_c <- funcgroups_int_raw$litter_s_c
  litter_s_n <- funcgroups_int_raw$litter_s_n
  litter_n_c <- funcgroups_int_raw$litter_n_c
  litter_n_n <- funcgroups_int_raw$litter_n_n

  # ---- inner timestep loop ---------------------------------------------------
  run_ok <- tryCatch({

    for (i in 1:timestep) {

      k <- i %% 365
      if (k == 0) k <- 365

      T_step     <- soilT[k, 1] + 273.15
      theta_step <- soilVWC[k, 1] / porosity

      # BULK
      bulk_total_c <- bulk_f_c + bulk_s_c + bulk_n_c

      bulk_f <- bulk
      bulk_f[, "livingMicrobeC"] <- bulk_f_c
      bulk_f[, "livingMicrobeN"] <- bulk_f_n
      bulk_f[, "inorganicN"]     <- shared_inorganicN * (bulk_f_c / bulk_total_c)
      results_bulk_f <- CORPSE(bulk_f, T_step, theta_step, params_f, claymod, Litter = FALSE)

      bulk_s <- bulk
      bulk_s[, "livingMicrobeC"] <- bulk_s_c
      bulk_s[, "livingMicrobeN"] <- bulk_s_n
      bulk_s[, "inorganicN"]     <- shared_inorganicN * (bulk_s_c / bulk_total_c)
      results_bulk_s <- CORPSE(bulk_s, T_step, theta_step, params_s, claymod, Litter = FALSE)

      bulk_n <- bulk
      bulk_n[, "livingMicrobeC"] <- bulk_n_c
      bulk_n[, "livingMicrobeN"] <- bulk_n_n
      bulk_n[, "inorganicN"]     <- shared_inorganicN * (bulk_n_c / bulk_total_c)
      results_bulk_n <- CORPSE(bulk_n, T_step, theta_step, params_n, claymod, Litter = FALSE)

      shared_inorganicN <- shared_inorganicN + CORPSEstep * (
        results_bulk_f[, "inorganicN"] +
        results_bulk_s[, "inorganicN"] +
        results_bulk_n[, "inorganicN"]
      )

      # RHIZO
      rhizo_total_c <- rhizo_f_c + rhizo_s_c + rhizo_n_c

      rhizo_f <- rhizo
      rhizo_f[, "livingMicrobeC"] <- rhizo_f_c
      rhizo_f[, "livingMicrobeN"] <- rhizo_f_n
      rhizo_f[, "inorganicN"]     <- shared_inorganicN * (rhizo_f_c / rhizo_total_c)
      results_rhizo_f <- CORPSE(rhizo_f, T_step, theta_step, params_f, claymod, Litter = FALSE)

      rhizo_s <- rhizo
      rhizo_s[, "livingMicrobeC"] <- rhizo_s_c
      rhizo_s[, "livingMicrobeN"] <- rhizo_s_n
      rhizo_s[, "inorganicN"]     <- shared_inorganicN * (rhizo_s_c / rhizo_total_c)
      results_rhizo_s <- CORPSE(rhizo_s, T_step, theta_step, params_s, claymod, Litter = FALSE)

      rhizo_n <- rhizo
      rhizo_n[, "livingMicrobeC"] <- rhizo_n_c
      rhizo_n[, "livingMicrobeN"] <- rhizo_n_n
      rhizo_n[, "inorganicN"]     <- shared_inorganicN * (rhizo_n_c / rhizo_total_c)
      results_rhizo_n <- CORPSE(rhizo_n, T_step, theta_step, params_n, claymod, Litter = FALSE)

      shared_inorganicN <- shared_inorganicN + CORPSEstep * (
        results_rhizo_f[, "inorganicN"] +
        results_rhizo_s[, "inorganicN"] +
        results_rhizo_n[, "inorganicN"]
      )

      # LITTER
      litter_total_c <- litter_f_c + litter_s_c + litter_n_c

      litter_f <- litter
      litter_f[, "livingMicrobeC"] <- litter_f_c
      litter_f[, "livingMicrobeN"] <- litter_f_n
      litter_f[, "inorganicN"]     <- shared_inorganicN * (litter_f_c / litter_total_c)
      results_litter_f <- CORPSE(litter_f, T_step, theta_step, params_f, claymod, Litter = TRUE)

      litter_s <- litter
      litter_s[, "livingMicrobeC"] <- litter_s_c
      litter_s[, "livingMicrobeN"] <- litter_s_n
      litter_s[, "inorganicN"]     <- shared_inorganicN * (litter_s_c / litter_total_c)
      results_litter_s <- CORPSE(litter_s, T_step, theta_step, params_s, claymod, Litter = TRUE)

      litter_n <- litter
      litter_n[, "livingMicrobeC"] <- litter_n_c
      litter_n[, "livingMicrobeN"] <- litter_n_n
      litter_n[, "inorganicN"]     <- shared_inorganicN * (litter_n_c / litter_total_c)
      results_litter_n <- CORPSE(litter_n, T_step, theta_step, params_n, claymod, Litter = TRUE)

      shared_inorganicN <- shared_inorganicN + CORPSEstep * (
        results_litter_f[, "inorganicN"] +
        results_litter_s[, "inorganicN"] +
        results_litter_n[, "inorganicN"]
      )

      # Sum to community level
      results_bulk   <- results_bulk_f   + results_bulk_s   + results_bulk_n
      results_rhizo  <- results_rhizo_f  + results_rhizo_s  + results_rhizo_n
      results_litter <- results_litter_f + results_litter_s + results_litter_n

      # Update functional group scalars
      bulk_f_c <- bulk_f_c + results_bulk_f[, "livingMicrobeC"] * CORPSEstep
      bulk_f_n <- bulk_f_n + results_bulk_f[, "livingMicrobeN"] * CORPSEstep
      bulk_s_c <- bulk_s_c + results_bulk_s[, "livingMicrobeC"] * CORPSEstep
      bulk_s_n <- bulk_s_n + results_bulk_s[, "livingMicrobeN"] * CORPSEstep
      bulk_n_c <- bulk_n_c + results_bulk_n[, "livingMicrobeC"] * CORPSEstep
      bulk_n_n <- bulk_n_n + results_bulk_n[, "livingMicrobeN"] * CORPSEstep

      rhizo_f_c <- rhizo_f_c + results_rhizo_f[, "livingMicrobeC"] * CORPSEstep
      rhizo_f_n <- rhizo_f_n + results_rhizo_f[, "livingMicrobeN"] * CORPSEstep
      rhizo_s_c <- rhizo_s_c + results_rhizo_s[, "livingMicrobeC"] * CORPSEstep
      rhizo_s_n <- rhizo_s_n + results_rhizo_s[, "livingMicrobeN"] * CORPSEstep
      rhizo_n_c <- rhizo_n_c + results_rhizo_n[, "livingMicrobeC"] * CORPSEstep
      rhizo_n_n <- rhizo_n_n + results_rhizo_n[, "livingMicrobeN"] * CORPSEstep

      litter_f_c <- litter_f_c + results_litter_f[, "livingMicrobeC"] * CORPSEstep
      litter_f_n <- litter_f_n + results_litter_f[, "livingMicrobeN"] * CORPSEstep
      litter_s_c <- litter_s_c + results_litter_s[, "livingMicrobeC"] * CORPSEstep
      litter_s_n <- litter_s_n + results_litter_s[, "livingMicrobeN"] * CORPSEstep
      litter_n_c <- litter_n_c + results_litter_n[, "livingMicrobeC"] * CORPSEstep
      litter_n_n <- litter_n_n + results_litter_n[, "livingMicrobeN"] * CORPSEstep

      # External N inputs and losses
      shared_inorganicN <- shared_inorganicN +
        CORPSEstep * (inorg_Ndep - params$iN_loss_rate * shared_inorganicN)

      if (min(shared_inorganicN) < 0) stop("Inorganic N < 0")

      # Update pool states
      bulk[, "livingMicrobeC"] <- bulk_f_c + bulk_s_c + bulk_n_c
      bulk[, "livingMicrobeN"] <- bulk_f_n + bulk_s_n + bulk_n_n
      bulk <- bulk + results_bulk * CORPSEstep
      bulk[, "inorganicN"] <- shared_inorganicN
      if (min(bulk) < 0) stop("Value in bulk < 0")

      rhizo[, "livingMicrobeC"] <- rhizo_f_c + rhizo_s_c + rhizo_n_c
      rhizo[, "livingMicrobeN"] <- rhizo_f_n + rhizo_s_n + rhizo_n_n
      rhizo <- rhizo + results_rhizo * CORPSEstep
      rhizo[, "inorganicN"] <- shared_inorganicN
      if (min(rhizo) < 0) stop("Value in rhizo < 0")

      litter[, "livingMicrobeC"] <- litter_f_c + litter_s_c + litter_n_c
      litter[, "livingMicrobeN"] <- litter_f_n + litter_s_n + litter_n_n
      litter <- litter + results_litter * CORPSEstep
      litter[, "inorganicN"] <- shared_inorganicN
      if (min(litter) < 0) stop("Value in litter < 0")

      # Soil mixing
      froot_turnover_fraction <- 1 / 365
      soilMix_bulk  <- froot_turnover_fraction * bulk
      soilMix_rhizo <- froot_turnover_fraction * rhizo
      soilMix       <- soilMix_bulk + soilMix_rhizo

      bulk  <- bulk  - soilMix_bulk  + soilMix * (1.0 - rhizo_frac)
      rhizo <- rhizo - soilMix_rhizo + soilMix * rhizo_frac

      # Aboveground litter inputs
      litter[, "uFastC"] <- litter[, "uFastC"] + litter_production_c[i] * in_leaf_litter_fastfrac[i]
      litter[, "uSlowC"] <- litter[, "uSlowC"] + litter_production_c[i] * (1 - in_leaf_litter_fastfrac[i])
      litter[, "uFastN"] <- litter[, "uFastN"] + litter_production_n[i] * in_leaf_litter_fastfrac[i]
      litter[, "uSlowN"] <- litter[, "uSlowN"] + litter_production_n[i] * (1 - in_leaf_litter_fastfrac[i])

      # Belowground root litter inputs
      rhizo[, "uFastC"] <- rhizo[, "uFastC"] + froot_turnover_c[i] * in_root_litter_fastfrac[i] * rhizo_frac
      rhizo[, "uSlowC"] <- rhizo[, "uSlowC"] + froot_turnover_c[i] * (1 - in_root_litter_fastfrac[i]) * rhizo_frac
      rhizo[, "uFastN"] <- rhizo[, "uFastN"] + froot_turnover_n[i] * in_root_litter_fastfrac[i] * rhizo_frac
      rhizo[, "uSlowN"] <- rhizo[, "uSlowN"] + froot_turnover_n[i] * (1 - in_root_litter_fastfrac[i]) * rhizo_frac

      bulk[, "uFastC"] <- bulk[, "uFastC"] + froot_turnover_c[i] * in_root_litter_fastfrac[i] * (1 - rhizo_frac)
      bulk[, "uSlowC"] <- bulk[, "uSlowC"] + froot_turnover_c[i] * (1 - in_root_litter_fastfrac[i]) * (1 - rhizo_frac)
      bulk[, "uFastN"] <- bulk[, "uFastN"] + froot_turnover_n[i] * in_root_litter_fastfrac[i] * (1 - rhizo_frac)
      bulk[, "uSlowN"] <- bulk[, "uSlowN"] + froot_turnover_n[i] * (1 - in_root_litter_fastfrac[i]) * (1 - rhizo_frac)

      # Litter-to-soil transfer
      newsoil <- litter * litter_transfer_to_soil
      rhizo   <- rhizo + newsoil * rhizo_frac
      bulk    <- bulk  + newsoil * (1 - rhizo_frac)
      litter  <- litter - newsoil

      # Rhizosphere C input
      rhizo[, "uFastC"] <- rhizo[, "uFastC"] + rhizoC_flux

      if (i == 365 * nyears) break
    }

    TRUE  # success

  }, error = function(e) conditionMessage(e))

  run_elapsed <- proc.time()[["elapsed"]] - run_start

  if (isTRUE(run_ok)) {
    tc_bulk   <- sum(bulk[,   totalC_cols])
    tc_rhizo  <- sum(rhizo[,  totalC_cols])
    tc_litter <- sum(litter[, totalC_cols])
    tc_all    <- tc_bulk + tc_rhizo + tc_litter

    err_abs <- if (!is.na(obs_totalC_kgCm2)) abs(tc_all - obs_totalC_kgCm2) else NA_real_
    err_sq  <- if (!is.na(obs_totalC_kgCm2)) (tc_all - obs_totalC_kgCm2)^2  else NA_real_
    rmse    <- err_abs

    list(
      combo_id      = combo_id,
      totalC_bulk   = tc_bulk,
      totalC_rhizo  = tc_rhizo,
      totalC_litter = tc_litter,
      totalC_all    = tc_all,
      error_abs     = err_abs,
      error_sq      = err_sq,
      RMSE          = rmse,
      run_time_s    = run_elapsed,
      status        = "OK"
    )
  } else {
    list(
      combo_id      = combo_id,
      totalC_bulk   = NA_real_,
      totalC_rhizo  = NA_real_,
      totalC_litter = NA_real_,
      totalC_all    = NA_real_,
      error_abs     = NA_real_,
      error_sq      = NA_real_,
      RMSE          = NA_real_,
      run_time_s    = run_elapsed,
      status        = paste("ERROR:", run_ok)
    )
  }
}

# =============================================================================
# RESUME -- skip combos already in lhs_results.csv
# =============================================================================

if (file.exists(results_file)) {
  completed    <- read.csv(results_file, stringsAsFactors = FALSE)
  done_ids     <- completed$combo_id
  n_done       <- nrow(completed)
  cat(sprintf("Resuming: %d combos already completed, %d remaining.\n",
              n_done, n_combos - n_done))
} else {
  completed <- NULL
  done_ids  <- integer(0)
  cat(sprintf("Starting fresh: %d combos to run.\n", n_combos))
}

# Indices into lhs_combos that still need to run
all_ci    <- seq_len(n_combos)
todo_ci   <- all_ci[!(lhs_combos$combo_id %in% done_ids)]
n_todo    <- length(todo_ci)

if (n_todo == 0) {
  cat("All combos already completed.  Nothing to do.\n")
  quit(save = "no")
}

# =============================================================================
# CLUSTER SETUP
# =============================================================================

n_cores <- if (is.null(N_CORES)) max(1L, detectCores() - 1L) else as.integer(N_CORES)
n_cores <- min(n_cores, n_todo)   # no point spawning more workers than jobs

cat(sprintf("\nStarting cluster with %d workers ...\n", n_cores))
cl <- makeCluster(n_cores)
on.exit(stopCluster(cl), add = TRUE)

# Source CORPSE functions on every worker (compiles corpse_kernel.cpp there)
cat("Initialising workers (compiling Rcpp kernel -- may take ~30 s per worker) ...\n")
invisible(clusterEvalQ(cl, {
  source(corpse_functions_file)   # corpse_functions_file is exported below
}))

# Export everything the worker function needs
vars_to_export <- c(
  "corpse_functions_file",
  "base_param_table",
  "lhs_combos",
  "lhs_col_map",
  "init_bulk", "init_rhizo", "init_litter",
  "funcgroups_int_raw",
  "soilT", "soilVWC",
  "in_leaf_litter_fastfrac", "in_root_litter_fastfrac",
  "froot_turnover_c", "froot_turnover_n",
  "litter_production_c", "litter_production_n",
  "nsites", "timestep", "CORPSEstep",
  "litter_transfer_to_soil", "claymod", "inorg_Ndep",
  "rhizoC_flux", "rhizo_frac", "porosity",
  "pool_column_names", "ncolnames", "totalC_cols",
  "obs_totalC_kgCm2", "nyears",
  "run_one_combo"
)

clusterExport(cl, vars_to_export, envir = environment())

cat(sprintf("Cluster ready.  Running %d remaining combos in batches of %d.\n\n",
            n_todo, BATCH_SIZE))

# =============================================================================
# BATCH LOOP
# =============================================================================

batches     <- split(todo_ci, ceiling(seq_along(todo_ci) / BATCH_SIZE))
n_batches   <- length(batches)
total_start <- Sys.time()
n_completed <- 0L

for (b in seq_along(batches)) {

  batch      <- batches[[b]]
  batch_size <- length(batch)
  batch_start <- Sys.time()

  cat(sprintf("[Batch %d/%d]  combos %d-%d of %d remaining ...",
              b, n_batches,
              n_completed + 1L,
              n_completed + batch_size,
              n_todo))

  # Run in parallel; each call returns a list (one row of results)
  batch_results <- parLapply(cl, batch, run_one_combo)

  # Combine into a data frame
  batch_df <- do.call(rbind, lapply(batch_results, as.data.frame,
                                    stringsAsFactors = FALSE))

  # Append to completed results and write checkpoint
  if (is.null(completed)) {
    completed <- batch_df
  } else {
    completed <- rbind(completed, batch_df)
  }
  write.csv(completed, results_file, row.names = FALSE)

  n_completed <- n_completed + batch_size
  batch_elapsed <- as.numeric(difftime(Sys.time(), batch_start, units = "secs"))

  n_ok_batch  <- sum(batch_df$status == "OK")
  n_err_batch <- batch_size - n_ok_batch

  cat(sprintf(" done (%.0f s) [%d OK, %d errors]\n",
              batch_elapsed, n_ok_batch, n_err_batch))

  # Progress estimate
  elapsed_total <- as.numeric(difftime(Sys.time(), total_start, units = "mins"))
  rate          <- n_completed / elapsed_total   # combos per minute
  remaining     <- n_todo - n_completed
  eta_min       <- if (rate > 0) remaining / rate else NA_real_
  if (!is.na(eta_min)) {
    cat(sprintf("  Progress: %d/%d done  |  elapsed %.1f min  |  ETA %.1f min\n",
                n_completed, n_todo, elapsed_total, eta_min))
  }
}

# =============================================================================
# SUMMARY
# =============================================================================

total_elapsed <- as.numeric(difftime(Sys.time(), total_start, units = "mins"))

# Re-read the full results file (includes any runs from prior sessions)
all_results <- read.csv(results_file, stringsAsFactors = FALSE)
n_ok  <- sum(all_results$status == "OK")
n_err <- sum(all_results$status != "OK")

cat(sprintf(
  "\nDone. %d/%d combos completed successfully (%d errors) in %.1f min\n",
  n_ok, nrow(all_results), n_err, total_elapsed
))
cat(sprintf("Results written to: %s\n\n", results_file))

if (n_ok > 0) {
  ok <- all_results[all_results$status == "OK", ]

  cat(sprintf("totalC_all range: [%.4f, %.4f] kg C/m2\n",
              min(ok$totalC_all), max(ok$totalC_all)))

  if (!is.na(obs_totalC_kgCm2)) {
    cat(sprintf("RMSE range:       [%.4f, %.4f] kg C/m2\n",
                min(ok$RMSE, na.rm = TRUE), max(ok$RMSE, na.rm = TRUE)))

    best <- ok[order(ok$RMSE), ][1:min(10, n_ok), ]
    cat("\nTop 10 lowest-RMSE combos:\n")
    print(best[, c("combo_id", "totalC_all", "RMSE", "run_time_s")],
          row.names = FALSE, digits = 5)
  }
}
