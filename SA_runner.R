# =============================================================================
# SA_runner.R  -- Rcpp edition
#
# Runs the FG-CORPSE sensitivity analysis in a single unattended loop.
# The CORPSE derivative is computed in C++ via corpse_kernel.cpp, which is
# roughly 10x faster than the pure-R matrix version per call.
#
# Workflow:
#   1. Read SA_manifest.csv (produced by generate_SA_params.R).
#   2. Compile the C++ kernel (once per session, cached in tempdir).
#   3. Load all shared data (initial pools, climate drivers, litter inputs) ONCE.
#   4. For each row in the manifest:
#        a. Load the run's parameter CSV.
#        b. Call prep_corpse_params() on each of the four param objects to
#           build the flat numeric vector the C++ kernel indexes positionally.
#        c. Reset pools and functional-group scalars to initial conditions.
#        d. Run the full timestep loop (output recording stripped).
#        e. Compute total C across all three layers at the final timestep.
#        f. Append the result to the summary table.
#   5. Write SA_results.csv -- one row per run.
#
# Output columns in SA_results.csv:
#   run_id, functional_group, parameter, pct_change, multiplier,
#   totalC_bulk, totalC_rhizo, totalC_litter, totalC_all, run_time_s, status
#
# REQUIREMENTS
#  install.packages("Rcpp")
#   A C++ compiler: sudo apt install r-base-dev build-essential  (Ubuntu/WSL)
#                   Xcode command-line tools                      (macOS)
#                   Rtools                                         (Windows)
# =============================================================================

# =============================================================================
# CONFIGURATION -- edit these paths before running
# =============================================================================

require(Rcpp)
setwd("/Users/tsh00009/Desktop/CORPSE_CLAUDE/")
# Rcpp wrapper (sources and compiles corpse_kernel.cpp on first run)
corpse_functions_file <- "sensitivityAnalysis/CORPSE_Functions_Bioenergy_V2_rcpp.R"

# C++ kernel -- must be in the same directory as corpse_functions_file, OR
# set an explicit path here (leave "" to let the wrapper find it automatically)
corpse_kernel_file <- "sensitivityAnalysis/corppse_kernel.cpp"   # e.g. "Soren_Code/corpse_kernel.cpp"

# Initial pool files
bulk_int_file       <- "initialInputs/initial bulk 2023_02_22.csv"
rhizo_int_file      <- "initialInputs/initial rhizo 2023_02_22.csv"
litter_int_file     <- "initialInputs/initial litter 2023_02_22.csv"
funcgroups_int_file <- "initialInputs/initial func_groups 2023_02_22.csv"

# Climate drivers and litter inputs
soilT_file   <- "initialInputs/AvgSoilT.csv"
soilVWC_file <- "initialInputs/AvgSoilVWC.csv"
input_file   <- "initialInputs/input 2023_02_22.csv"

# Sensitivity analysis manifest and parameter files
manifest_file  <- "sensitivityAnalysis/sensitivity_params/SA_manifest.csv"
sa_params_dir  <- "sensitivityAnalysis/sensitivity_params"

# Where to write the results summary
results_file <- "SA_results.csv"

# Number of years to run each spinup
nyears <- 30

# =============================================================================
# SETUP -- runs once

source(corpse_functions_file)

crash <- function(msg) stop(msg, call. = FALSE)

# ---- load shared data -------------------------------------------------------
bulk_int_raw       <- read.csv(bulk_int_file)
rhizo_int_raw      <- read.csv(rhizo_int_file)
litter_int_raw     <- read.csv(litter_int_file)
funcgroups_int_raw <- read.csv(funcgroups_int_file)

soilT   <- as.matrix(read.csv(soilT_file))
soilVWC <- as.matrix(read.csv(soilVWC_file))

input <- read.csv(input_file, header = TRUE)

in_doy                  <- input$doy
in_nyr                  <- input$nyr
in_leaf_litter_fastfrac <- input$leaf_litter_fastfrac
in_root_litter_fastfrac <- input$root_litter_fastfrac
froot_turnover_c        <- input$froot_turnover_c
froot_turnover_n        <- input$froot_turnover_n
agrd_turnover_c         <- input$agrd_turnover_c
agrd_turnover_n         <- input$agrd_turnover_n
litter_production_c     <- agrd_turnover_c
litter_production_n     <- agrd_turnover_n

# ---- fixed parameters -------------------------------------------------------
nsites    <- 1
timestep  <- nrow(input)
CORPSEstep <- 1 / 365

litter_transfer_to_soil <- 1 / 365
claymod    <- 1.0
inorg_Ndep <- 0.0085
rhizoC_flux <- 0.0 / 365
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

# Carbon pool columns used for totalC
totalC_cols <- c("uFastC", "uSlowC", "uNecroC",
                 "pFastC", "pSlowC", "pNecroC",
                 "livingMicrobeC")

make_pool <- function() {
  matrix(0, nrow = nsites, ncol = ncolnames,
         dimnames = list(NULL, pool_column_names))
}

# Pre-compute initial pool matrices from CSVs (reused every run via copy)
init_bulk   <- make_pool()
init_rhizo  <- make_pool()
init_litter <- make_pool()

init_bulk[1:nsites,   1:ncolnames] <- as.matrix(bulk_int_raw[1:nsites,   1:ncolnames])
init_rhizo[1:nsites,  1:ncolnames] <- as.matrix(rhizo_int_raw[1:nsites,  1:ncolnames])
init_litter[1:nsites, 1:ncolnames] <- as.matrix(litter_int_raw[1:nsites, 1:ncolnames])

# ---- read manifest ----------------------------------------------------------
manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
n_runs   <- nrow(manifest)

cat(sprintf("SA runner: %d runs x %d years each\n", n_runs, nyears))
cat(sprintf("Results will be written to: %s\n\n", results_file))

# Pre-allocate results table
results <- data.frame(
  run_id           = character(n_runs),
  functional_group = character(n_runs),
  parameter        = character(n_runs),
  pct_change       = integer(n_runs),
  multiplier       = numeric(n_runs),
  totalC_bulk      = numeric(n_runs),
  totalC_rhizo     = numeric(n_runs),
  totalC_litter    = numeric(n_runs),
  totalC_all       = numeric(n_runs),
  run_time_s       = numeric(n_runs),
  status           = character(n_runs),
  stringsAsFactors = FALSE
)

# =============================================================================
# OUTER LOOP -- one iteration per SA run
# =============================================================================

total_start <- Sys.time()

for (run_idx in seq_len(n_runs)) {

  mrow   <- manifest[run_idx, ]
  run_id <- mrow$run_id

  cat(sprintf("[%3d/%d] %s ...", run_idx, n_runs, run_id))
  run_start <- Sys.time()

  # ---- fill known manifest columns immediately -----------------------------
  results$run_id[run_idx]           <- run_id
  results$functional_group[run_idx] <- mrow$functional_group
  results$parameter[run_idx]        <- mrow$parameter
  results$pct_change[run_idx]       <- mrow$pct_change
  results$multiplier[run_idx]       <- mrow$multiplier

  # ---- load this run's parameter table ------------------------------------
  param_file  <- file.path(sa_params_dir, mrow$file_name)
  param_table <- tryCatch(
    read.csv(param_file, header = TRUE, row.names = 1),
    error = function(e) NULL
  )
  if (is.null(param_table)) {
    results$status[run_idx] <- paste("ERROR: could not read", param_file)
    cat(" SKIPPED (file missing)\n")
    next
  }

  params   <- param_table["unspecified", ]
  params_f <- param_table["Fast",  ]
  params_s <- param_table["Slow",  ]
  params_n <- param_table["Necro", ]

  # Build the flat 29-element numeric vector the C++ kernel indexes
  # positionally. Must be called ONCE per params object after all edits.
  params   <- prep_corpse_params(params)
  params_f <- prep_corpse_params(params_f)
  params_s <- prep_corpse_params(params_s)
  params_n <- prep_corpse_params(params_n)

  # ---- reset pool state to initial conditions ------------------------------
  bulk   <- init_bulk
  rhizo  <- init_rhizo
  litter <- init_litter

  bulk[,   "livingMicrobeN"] <- bulk[,   "livingMicrobeC"] / params$CN_Microbe
  rhizo[,  "livingMicrobeN"] <- rhizo[,  "livingMicrobeC"] / params$CN_Microbe
  litter[, "livingMicrobeN"] <- litter[, "livingMicrobeC"] / params$CN_Microbe

  shared_inorganicN <- numeric(nsites)

  # ---- reset functional group biomass scalars ------------------------------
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

  # ---- inner timestep loop (stripped -- no output matrices, no recording) --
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
      leaf_litter_fastfrac    <- in_leaf_litter_fastfrac[i]
      litter[, "uFastC"] <- litter[, "uFastC"] + litter_production_c[i] * leaf_litter_fastfrac
      litter[, "uSlowC"] <- litter[, "uSlowC"] + litter_production_c[i] * (1 - leaf_litter_fastfrac)
      litter[, "uFastN"] <- litter[, "uFastN"] + litter_production_n[i] * leaf_litter_fastfrac
      litter[, "uSlowN"] <- litter[, "uSlowN"] + litter_production_n[i] * (1 - leaf_litter_fastfrac)

      # Belowground root litter inputs
      root_litter_fastfrac <- in_root_litter_fastfrac[i]

      rhizo[, "uFastC"] <- rhizo[, "uFastC"] + froot_turnover_c[i] * root_litter_fastfrac * rhizo_frac
      rhizo[, "uSlowC"] <- rhizo[, "uSlowC"] + froot_turnover_c[i] * (1 - root_litter_fastfrac) * rhizo_frac
      rhizo[, "uFastN"] <- rhizo[, "uFastN"] + froot_turnover_n[i] * root_litter_fastfrac * rhizo_frac
      rhizo[, "uSlowN"] <- rhizo[, "uSlowN"] + froot_turnover_n[i] * (1 - root_litter_fastfrac) * rhizo_frac

      bulk[, "uFastC"] <- bulk[, "uFastC"] + froot_turnover_c[i] * root_litter_fastfrac * (1 - rhizo_frac)
      bulk[, "uSlowC"] <- bulk[, "uSlowC"] + froot_turnover_c[i] * (1 - root_litter_fastfrac) * (1 - rhizo_frac)
      bulk[, "uFastN"] <- bulk[, "uFastN"] + froot_turnover_n[i] * root_litter_fastfrac * (1 - rhizo_frac)
      bulk[, "uSlowN"] <- bulk[, "uSlowN"] + froot_turnover_n[i] * (1 - root_litter_fastfrac) * (1 - rhizo_frac)

      # Litter-to-soil transfer
      newsoil <- litter * litter_transfer_to_soil
      rhizo   <- rhizo + newsoil * rhizo_frac
      bulk    <- bulk  + newsoil * (1 - rhizo_frac)
      litter  <- litter - newsoil

      # Rhizosphere C input
      rhizo[, "uFastC"] <- rhizo[, "uFastC"] + rhizoC_flux

      if (i == 365 * nyears) break
    }

    TRUE  # signal success

  }, error = function(e) {
    conditionMessage(e)  # return error message string on failure
  })

  run_elapsed <- as.numeric(difftime(Sys.time(), run_start, units = "secs"))

  if (isTRUE(run_ok)) {
    # Extract total C at the final timestep from each layer
    tc_bulk   <- sum(bulk[,   totalC_cols])
    tc_rhizo  <- sum(rhizo[,  totalC_cols])
    tc_litter <- sum(litter[, totalC_cols])

    results$totalC_bulk[run_idx]   <- tc_bulk
    results$totalC_rhizo[run_idx]  <- tc_rhizo
    results$totalC_litter[run_idx] <- tc_litter
    results$totalC_all[run_idx]    <- tc_bulk + tc_rhizo + tc_litter
    results$run_time_s[run_idx]    <- run_elapsed
    results$status[run_idx]        <- "OK"

    cat(sprintf(" done (%.1f s)  totalC = %.4f kg C/m2\n",
                run_elapsed, tc_bulk + tc_rhizo + tc_litter))
  } else {
    results$run_time_s[run_idx] <- run_elapsed
    results$status[run_idx]     <- paste("ERROR:", run_ok)
    cat(sprintf(" FAILED: %s\n", run_ok))
  }

  # Write checkpoint after every run -- safe to interrupt at any point
  write.csv(results[1:run_idx, ], results_file, row.names = FALSE)
}

# =============================================================================
# SUMMARY
# =============================================================================
total_elapsed <- as.numeric(difftime(Sys.time(), total_start, units = "mins"))

n_ok  <- sum(results$status == "OK")
n_err <- sum(results$status != "OK" & results$status != "")

cat(sprintf(
  "\nDone. %d/%d runs completed successfully (%d errors) in %.1f min\n",
  n_ok, n_runs, n_err, total_elapsed
))
cat(sprintf("Results written to: %s\n\n", results_file))

# Print a quick summary of totalC by parameter and group
if (n_ok > 0) {
  ok_rows <- results[results$status == "OK", ]
  for (param in unique(ok_rows$parameter)) {
    cat(sprintf("--- %s ---\n", param))
    sub <- ok_rows[ok_rows$parameter == param, c("functional_group", "pct_change", "totalC_all")]
    sub <- sub[order(sub$functional_group, sub$pct_change), ]
    print(sub, row.names = FALSE)
    cat("\n")
  }
}

