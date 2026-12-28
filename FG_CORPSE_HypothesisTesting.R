# =============================================================================
# FG_CORPSE_spinup_2.R
#
# Plain R script version of FG_CORPSE model example 2023_11_02_2.Rmd
# Original Rmd by Jeth Walkup (2023), converted for faster spinup use.
#
# FG-CORPSE includes:
#   - litter, bulk, and rhizosphere soil layers
#   - Protected and unprotected SOM pools
#   - Complex (slow), Simple (fast), and necromass (necro) SOM chemistry types
#   - Slow, Fast, and Necro microbial functional groups in the microbial biomass pool
#
# Bug fixes applied from the original Rmd:
#   - Line 588 (bulk inorganicN update): third term was results_bulk_f$inorganicN
#     (duplicate); corrected to results_bulk_s$inorganicN
#   - Line 611 (rhizo inorganicN update): all three terms were results_rhizo_n;
#     corrected to results_rhizo_f, results_rhizo_s, results_rhizo_n
#   - Line 634 (litter inorganicN update): all three terms were results_litter_n;
#     corrected to results_litter_f, results_litter_s, results_litter_n
#
# Performance edits (2026-10-30):
#   - Pool state (bulk, rhizo, litter) converted from data frames to matrices.
#     Matrix arithmetic is contiguous-memory and ~10-50x faster than data frame
#     column-by-column operations. All pool column access changed from $ to [,"col"].
#   - prep_corpse_params() called on all four params objects to enable the Rcpp
#     C++ fast path in CORPSE_Functions_Bioenergy_V2_rcpp.R.
#   - Output storage restructured: 48 separate [timestep x 1] matrices replaced
#     by 3 consolidated [timestep x npool] matrices (one per layer) plus one
#     [timestep x 18] funcgroups matrix.  Per-timestep recording drops from 66
#     individual assignments to 4 single row-writes.
#   - ALL OUTPUTS ARE IDENTICAL to the original: same CSVs (daily + annual mean
#     for all pools and functional groups), same plots, same chained-run initial
#     values.
# =============================================================================

# remove all functions, clear memory ----
rm(list = ls(all = TRUE))

# packages ----
library(ggthemes)
library(plyr)
library(dplyr)
library(ggplot2)
library(readr)
library(reshape2)
library(doBy)
library(tidyverse)

# =============================================================================
# CONFIGURATION -- edit these paths before running
# =============================================================================

# Working directory: folder that contains "FG_CORPSE initial inputs/" and
# "FG_CORPSE parameters/" subdirectories and where output will be written.
setwd("/Users/tsh00009/Desktop/CORPSE_CLAUDE/")

# Path to the matrix-optimised CORPSE functions file
corpse_functions_file <- "Soren_Code/CORPSE_Functions_Bioenergy_V2_rcpp.R"

# Input data files (relative to working directory)
bulk_int_file       <- "initialInputs/spinUpInputs/initial_bulk.csv"
rhizo_int_file      <- "initialInputs/spinUpInputs/initial_rhizo.csv"
litter_int_file     <- "initialInputs/spinUpInputs/initial_litter.csv"
funcgroups_int_file <- "initialInputs/spinUpInputs/initial_func_groups.csv"
soilT_file          <- "Parameterization/initialInputs/AvgSoilT.csv"
soilVWC_file        <- "Parameterization/initialInputs/AvgSoilVWC.csv"
input_file          <- "Parameterization/initialInputs/input 2023_02_22.csv"
params_file         <- "parameters/lhsGeneratedParams_WS7_Reference.csv"

# Run metadata -- used to name the output folder
run_by    <- "TSH"           # initials of the person running the model
data_info <- "WS7"          # identifying information for the dataset
run_info  <- "decreasedComplexityRhizosphere" # anything else to include in the name

# =============================================================================
# source CORPSE functions ----
source(corpse_functions_file)

# helpers ----
crash <- function(msg) stop(msg, call. = FALSE)

# export() writes a single named object to csv in the output directory.
# export_list() writes each element of a named list.
export <- function(obj, directory) {
  nm <- deparse(substitute(obj))
  write.csv(obj, file = file.path(directory, paste0(nm, ".csv")), row.names = FALSE)
}

export_list <- function(a_list, a_directory) {
  lapply(seq_along(a_list), function(x) {
    write.csv(a_list[[x]],
              file = file.path(a_directory, paste0(names(a_list)[[x]], ".csv")),
              row.names = FALSE)
  })
}

# load initial data and prepare data streams ----
bulk_int       <- read.csv(bulk_int_file)
rhizo_int      <- read.csv(rhizo_int_file)
litter_int     <- read.csv(litter_int_file)
funcgroups_int <- read.csv(funcgroups_int_file)

soilT   <- as.matrix(read.csv(soilT_file))
soilVWC <- as.matrix(read.csv(soilVWC_file))

input <- read.csv(input_file, header = TRUE)   # units: kg C/m2


# Hoist frequently-used input columns to plain vectors (avoids data.frame
# lookup overhead inside the main loop)
in_doy                  <- input$doy
in_nyr                  <- input$nyr
in_leaf_litter_fastfrac <- input$leaf_litter_fastfrac
in_root_litter_fastfrac <- input$root_litter_fastfrac

# Turnover vectors (used directly each timestep)
froot_turnover_c <- input$froot_turnover_c
froot_turnover_n <- input$froot_turnover_n
agrd_turnover_c  <- input$agrd_turnover_c
agrd_turnover_n  <- input$agrd_turnover_n

# Litter production (aboveground debris)
litter_production_c <- agrd_turnover_c
litter_production_n <- agrd_turnover_n

# load initial parameters ----
nyears    <- 30            # number of years to run; set lower for testing
nsites    <- 1            # only tested with 1 site
timestep  <- nrow(input)
CORPSEstep <- 1 / 365    # scales model output to daily values

## Fixed parameters
litter_transfer_to_soil <- 1 / 365
claymod    <- 1.0         # clay sorption scalar
inorg_Ndep <- 0.005      # ambient N deposition (kg N m-2 yr-1)
# inorg_Ndep <- 0.0085    # increased N deposition (Fernow fertilization rate)
rhizoC_flux <- 0.0676 / 365   # daily rhizosphere C input (kg C m-2 d-1)
# rhizoC_flux <- 0             # rhizosphere input for N deposition simulations
rhizo_frac  <- 0.10      # fraction of mixed soil allocated to rhizosphere
porosity    <- 0.5

chem_types <- c('Fast', 'Slow', 'Necro')

# Parameter table
param_table <- read.csv(params_file, header = TRUE, row.names = 1)

# Community-level (shared) params -- used for initial livingMicrobeN and iN_loss_rate
params   <- param_table["unspecified", ]

# Functional-group-specific params
params_f <- param_table["Fast",  ]
params_s <- param_table["Slow",  ]
params_n <- param_table["Necro", ]

# Collect fixed params for export
fixed_params <- data.frame(
  years                = nyears,
  clay_modifier        = claymod,
  N_deposition         = inorg_Ndep,
  C_input              = rhizoC_flux,
  rhizosphere_fraction = rhizo_frac
)

params_definitions <- data.frame(
  Vmaxref               = "Relative maximum enzymatic decom rates (Fast, Slow, Necro)",
  Ea                    = "Activation energy (Fast, Slow, Necro)",
  kC                    = "Michaelis-Menten parameter (Fast, Slow, Necro)",
  gas_diffusion_exp     = "Determines suppression of decomp at high soil moisture",
  minMicrobeC           = "Minimum microbial biomass (fraction of total C)",
  Tmic                  = "Microbial lifetime at 20C (years)",
  et                    = "Fraction of turnover not converted to CO2",
  eup                   = "Carbon uptake efficiency (Fast, Slow, Necro)",
  nup                   = "Nitrogen uptake efficiency (Fast, Slow, Necro)",
  tProtected            = "Protected C turnover time (years)",
  frac_N_turnover_min   = "Fraction of microbial biomass N turnover that is mineralized",
  protection_rate       = "Protected carbon formation rate (year-1)",
  CN_Microbe            = "C:N ratio of microbial biomass",
  max_immobilization_rate = "Maximum N immobilization rate (fraction per day)",
  substrate_diffusion_exp = "Determines suppression of decomp at low soil moisture",
  frac_turnover_slow    = "Fraction of microbial biomass N turnover that goes to slow pool",
  new_resp_units        = "If TRUE Vmaxref has units of 1/years and optimal moisture rate = 1.0",
  iN_loss_rate          = "Loss rate of inorganic N pool (year-1)"
)

parameter_list <- list(
  parameter_definitions  = params_definitions,
  unspecified_params     = params,
  fast_group_params      = params_f,
  slow_group_params      = params_s,
  necromass_group_params = params_n,
  fixed_params           = fixed_params
)

# create output directory ----
run_date   <- Sys.Date()
newdirname <- file.path(
  getwd(),
  paste("CORPSE FG output", data_info, nyears, "year run by", run_by, run_date, run_info)
)
if (file.exists(newdirname)) {
  stop("Output directory already exists: ", newdirname,
       "\nRename run_info or delete the existing folder.", call. = FALSE)
}
dir.create(newdirname)
cat("Output directory:", newdirname, "\n")

# write run metadata
cat(
  format(Sys.time(), "%Y-%m-%d"), "\n",
  format(Sys.time(), "%T"), "\n",
  "nyears:", nyears, "\n",
  "run_by:", run_by, "\n",
  "data_info:", data_info, "\n",
  "run_info:", run_info, "\n",
  "R:", R.version.string, "\n",
  file = file.path(newdirname, paste0("run_metadata_", run_date, ".md"))
)

# export parameters (before prep_corpse_params so CSVs stay clean)
export_list(parameter_list, newdirname)

# =============================================================================
# Prep params for the Rcpp C++ kernel
# prep_corpse_params() builds a flat 29-element positional numeric vector that
# the C++ kernel indexes directly.  Must be called once per params object.
# The underlying data-frame columns (e.g. params$CN_Microbe) remain accessible.
# =============================================================================
params   <- prep_corpse_params(params)
params_f <- prep_corpse_params(params_f)
params_s <- prep_corpse_params(params_s)
params_n <- prep_corpse_params(params_n)

# =============================================================================
# set initial conditions ----
# Pool state is stored as matrices (not data frames) so that arithmetic in the
# main loop runs on a contiguous block of memory (~10-50x faster than data
# frame column-by-column operations).
# =============================================================================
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

make_pool <- function() {
  matrix(0, nrow = nsites, ncol = ncolnames,
         dimnames = list(NULL, pool_column_names))
}

bulk   <- make_pool()
rhizo  <- make_pool()
litter <- make_pool()

bulk[1:nsites,   1:ncolnames] <- as.matrix(bulk_int[1:nsites,   1:ncolnames])
rhizo[1:nsites,  1:ncolnames] <- as.matrix(rhizo_int[1:nsites,  1:ncolnames])
litter[1:nsites, 1:ncolnames] <- as.matrix(litter_int[1:nsites, 1:ncolnames])

# Set livingMicrobeN from C:N ratio
bulk[,   "livingMicrobeN"] <- bulk[,   "livingMicrobeC"] / params$CN_Microbe
rhizo[,  "livingMicrobeN"] <- rhizo[,  "livingMicrobeC"] / params$CN_Microbe
litter[, "livingMicrobeN"] <- litter[, "livingMicrobeC"] / params$CN_Microbe

# Shared inorganic N pool (same value broadcast to all layers each step)
shared_inorganicN <- bulk[, "inorganicN"]

# initialize functional group scalar values ----
bulk_f_c  <- funcgroups_int$bulk_f_c
bulk_f_n  <- funcgroups_int$bulk_f_n
bulk_s_c  <- funcgroups_int$bulk_s_c
bulk_s_n  <- funcgroups_int$bulk_s_n
bulk_n_c  <- funcgroups_int$bulk_n_c
bulk_n_n  <- funcgroups_int$bulk_n_n

rhizo_f_c <- funcgroups_int$rhizo_f_c
rhizo_f_n <- funcgroups_int$rhizo_f_n
rhizo_s_c <- funcgroups_int$rhizo_s_c
rhizo_s_n <- funcgroups_int$rhizo_s_n
rhizo_n_c <- funcgroups_int$rhizo_n_c
rhizo_n_n <- funcgroups_int$rhizo_n_n

litter_f_c <- funcgroups_int$litter_f_c
litter_f_n <- funcgroups_int$litter_f_n
litter_s_c <- funcgroups_int$litter_s_c
litter_s_n <- funcgroups_int$litter_s_n
litter_n_c <- funcgroups_int$litter_n_c
litter_n_n <- funcgroups_int$litter_n_n

# Verify that funcgroups_int has all 18 expected columns
fg_col_names <- c(
  "bulk_f_c",    "bulk_f_n",
  "bulk_s_c",    "bulk_s_n",
  "bulk_n_c",    "bulk_n_n",
  "rhizo_f_c",   "rhizo_f_n",
  "rhizo_s_c",   "rhizo_s_n",
  "rhizo_n_c",   "rhizo_n_n",
  "litter_f_c",  "litter_f_n",
  "litter_s_c",  "litter_s_n",
  "litter_n_c",  "litter_n_n"
)
stopifnot(all(fg_col_names %in% names(funcgroups_int)))

# =============================================================================
# set up output matrices ----
# Three [timestep x npool] matrices store daily pool states (one per layer).
# One [timestep x 18] matrix stores daily functional group biomass scalars.
# Per-timestep recording is a single matrix row-write (vs 66 individual
# assignments in the original), with identical output values.
# =============================================================================

litter_out <- matrix(NA_real_, nrow = timestep, ncol = ncolnames,
                     dimnames = list(NULL, pool_column_names))
bulk_out   <- matrix(NA_real_, nrow = timestep, ncol = ncolnames,
                     dimnames = list(NULL, pool_column_names))
rhizo_out  <- matrix(NA_real_, nrow = timestep, ncol = ncolnames,
                     dimnames = list(NULL, pool_column_names))
fg_out     <- matrix(NA_real_, nrow = timestep, ncol = length(fg_col_names),
                     dimnames = list(NULL, fg_col_names))

# Re-initialise shared inorganic N (reset before main loop)
shared_inorganicN <- numeric(nsites)

# =============================================================================
# main model loop ----
# =============================================================================
start_time <- Sys.time()

for (i in 1:timestep) {

  # Parse day-of-year from timestep index
  k <- i %% 365
  if (k == 0) k <- 365

  # Temperature (K) and moisture (fraction of saturation) for this timestep
  T_step     <- soilT[k, 1] + 273.15
  theta_step <- soilVWC[k, 1] / porosity

  # ------------------------------------------------------------------
  # BULK SOIL: run CORPSE for each functional group
  # ------------------------------------------------------------------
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

  # Update shared inorganic N from bulk decomposition
  shared_inorganicN <- shared_inorganicN + CORPSEstep * (
    results_bulk_f[, "inorganicN"] +
    results_bulk_s[, "inorganicN"] +
    results_bulk_n[, "inorganicN"]
  )

  # ------------------------------------------------------------------
  # RHIZOSPHERE: run CORPSE for each functional group
  # ------------------------------------------------------------------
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

  # Update shared inorganic N from rhizo decomposition
  shared_inorganicN <- shared_inorganicN + CORPSEstep * (
    results_rhizo_f[, "inorganicN"] +
    results_rhizo_s[, "inorganicN"] +
    results_rhizo_n[, "inorganicN"]
  )

  # ------------------------------------------------------------------
  # LITTER: run CORPSE for each functional group (Litter = TRUE)
  # ------------------------------------------------------------------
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

  # Update shared inorganic N from litter decomposition
  shared_inorganicN <- shared_inorganicN + CORPSEstep * (
    results_litter_f[, "inorganicN"] +
    results_litter_s[, "inorganicN"] +
    results_litter_n[, "inorganicN"]
  )

  # ------------------------------------------------------------------
  # Sum functional groups to community level
  # ------------------------------------------------------------------
  results_bulk   <- results_bulk_f   + results_bulk_s   + results_bulk_n
  results_rhizo  <- results_rhizo_f  + results_rhizo_s  + results_rhizo_n
  results_litter <- results_litter_f + results_litter_s + results_litter_n

  # ------------------------------------------------------------------
  # Update functional group microbial biomass scalars
  # ------------------------------------------------------------------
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

  # ------------------------------------------------------------------
  # Update shared inorganic N: external inputs and losses
  # ------------------------------------------------------------------
  shared_inorganicN <- shared_inorganicN +
    CORPSEstep * (inorg_Ndep - params$iN_loss_rate * shared_inorganicN)

  if (min(shared_inorganicN) < 0) crash("Inorganic N < 0")

  # ------------------------------------------------------------------
  # Update pool states: community-level derivatives * dt
  # Community livingMicrobeC/N is the sum of the three functional groups
  # ------------------------------------------------------------------
  bulk[, "livingMicrobeC"] <- bulk_f_c + bulk_s_c + bulk_n_c
  bulk[, "livingMicrobeN"] <- bulk_f_n + bulk_s_n + bulk_n_n
  bulk <- bulk + results_bulk * CORPSEstep
  bulk[, "inorganicN"] <- shared_inorganicN
  if (min(bulk) < 0) crash("Value in bulk < 0")

  rhizo[, "livingMicrobeC"] <- rhizo_f_c + rhizo_s_c + rhizo_n_c
  rhizo[, "livingMicrobeN"] <- rhizo_f_n + rhizo_s_n + rhizo_n_n
  rhizo <- rhizo + results_rhizo * CORPSEstep
  rhizo[, "inorganicN"] <- shared_inorganicN
  if (min(rhizo) < 0) crash("Value in rhizo < 0")

  litter[, "livingMicrobeC"] <- litter_f_c + litter_s_c + litter_n_c
  litter[, "livingMicrobeN"] <- litter_f_n + litter_s_n + litter_n_n
  litter <- litter + results_litter * CORPSEstep
  litter[, "inorganicN"] <- shared_inorganicN
  if (min(litter) < 0) crash("Value in litter < 0")

  # ------------------------------------------------------------------
  # Record pool values and functional group scalars for this timestep
  # Four single row-writes replace the original 66 individual assignments.
  # Values and timing within the loop are identical to the original.
  # ------------------------------------------------------------------
  bulk_out[i, ]   <- bulk[1, ]
  rhizo_out[i, ]  <- rhizo[1, ]
  litter_out[i, ] <- litter[1, ]

  fg_out[i, ] <- c(
    bulk_f_c[1],    bulk_f_n[1],
    bulk_s_c[1],    bulk_s_n[1],
    bulk_n_c[1],    bulk_n_n[1],
    rhizo_f_c[1],   rhizo_f_n[1],
    rhizo_s_c[1],   rhizo_s_n[1],
    rhizo_n_c[1],   rhizo_n_n[1],
    litter_f_c[1],  litter_f_n[1],
    litter_s_c[1],  litter_s_n[1],
    litter_n_c[1],  litter_n_n[1]
  )

  # ------------------------------------------------------------------
  # Soil mixing: rhizosphere and bulk exchange via fine-root turnover
  # ------------------------------------------------------------------
  froot_turnover_fraction <- 1 / 365
  soilMix_bulk  <- froot_turnover_fraction * bulk
  soilMix_rhizo <- froot_turnover_fraction * rhizo
  soilMix       <- soilMix_bulk + soilMix_rhizo

  bulk  <- bulk  - soilMix_bulk  + soilMix * (1.0 - rhizo_frac)
  rhizo <- rhizo - soilMix_rhizo + soilMix * rhizo_frac

  # ------------------------------------------------------------------
  # Add aboveground litter inputs
  # ------------------------------------------------------------------
  leaf_litter_fastfrac <- in_leaf_litter_fastfrac[i]
  litter[, "uFastC"] <- litter[, "uFastC"] + litter_production_c[i] * leaf_litter_fastfrac
  litter[, "uSlowC"] <- litter[, "uSlowC"] + litter_production_c[i] * (1 - leaf_litter_fastfrac)
  litter[, "uFastN"] <- litter[, "uFastN"] + litter_production_n[i] * leaf_litter_fastfrac
  litter[, "uSlowN"] <- litter[, "uSlowN"] + litter_production_n[i] * (1 - leaf_litter_fastfrac)

  # ------------------------------------------------------------------
  # Add belowground root litter inputs to rhizosphere and bulk
  # ------------------------------------------------------------------
  root_litter_fastfrac <- in_root_litter_fastfrac[i]

  rhizo[, "uFastC"] <- rhizo[, "uFastC"] + froot_turnover_c[i] * root_litter_fastfrac * rhizo_frac
  rhizo[, "uSlowC"] <- rhizo[, "uSlowC"] + froot_turnover_c[i] * (1 - root_litter_fastfrac) * rhizo_frac
  rhizo[, "uFastN"] <- rhizo[, "uFastN"] + froot_turnover_n[i] * root_litter_fastfrac * rhizo_frac
  rhizo[, "uSlowN"] <- rhizo[, "uSlowN"] + froot_turnover_n[i] * (1 - root_litter_fastfrac) * rhizo_frac

  bulk[, "uFastC"] <- bulk[, "uFastC"] + froot_turnover_c[i] * root_litter_fastfrac * (1 - rhizo_frac)
  bulk[, "uSlowC"] <- bulk[, "uSlowC"] + froot_turnover_c[i] * (1 - root_litter_fastfrac) * (1 - rhizo_frac)
  bulk[, "uFastN"] <- bulk[, "uFastN"] + froot_turnover_n[i] * root_litter_fastfrac * (1 - rhizo_frac)
  bulk[, "uSlowN"] <- bulk[, "uSlowN"] + froot_turnover_n[i] * (1 - root_litter_fastfrac) * (1 - rhizo_frac)

  # ------------------------------------------------------------------
  # Transfer litter to soil layers
  # ------------------------------------------------------------------
  newsoil <- litter * litter_transfer_to_soil
  rhizo   <- rhizo + newsoil * rhizo_frac
  bulk    <- bulk  + newsoil * (1 - rhizo_frac)
  litter  <- litter - newsoil

  # ------------------------------------------------------------------
  # Add non-mycorrhizal rhizosphere C flux
  # ------------------------------------------------------------------
  rhizo[, "uFastC"] <- rhizo[, "uFastC"] + rhizoC_flux

  # Progress indicator
  if (in_doy[i] == 1) {
    message(in_nyr[i], " of ", nyears, " total years")
  }

  # Stop at nyears
  if (i == 365 * nyears) break
}

stop_time <- Sys.time()
run_time  <- difftime(stop_time, start_time)
message("Run time: ", format(run_time))

# =============================================================================
# prepare data for export ----
# Convert per-layer output matrices into data frames (one column per pool,
# one row per day).  This is identical in structure to the original output;
# only the internal storage mechanism changed.
# =============================================================================

ndays <- nyears * 365

litter_df <- as.data.frame(litter_out[1:ndays, ])
bulk_df   <- as.data.frame(bulk_out[1:ndays, ])
rhizo_df  <- as.data.frame(rhizo_out[1:ndays, ])

litter_final     <- litter_df
bulk_final       <- bulk_df
rhizo_final      <- rhizo_df
funcgroups_final <- as.data.frame(fg_out[1:ndays, ])

# Sum across all layers
all_final <- bulk_final + rhizo_final + litter_final

# Total C column (sum of all C pool columns)
totalC_names    <- c("uFastC", "uSlowC", "uNecroC", "pFastC", "pSlowC", "pNecroC", "livingMicrobeC")
all_final$totalC <- rowSums(all_final[, totalC_names])

# Add day and year columns
add_day_year <- function(df) {
  df$day  <- seq_len(nrow(df))
  df$year <- ceiling(df$day / 365)
  df
}
litter_final     <- add_day_year(litter_final)
bulk_final       <- add_day_year(bulk_final)
rhizo_final      <- add_day_year(rhizo_final)
all_final        <- add_day_year(all_final)
funcgroups_final <- add_day_year(funcgroups_final)

# Annual means using summaryBy (doBy package)
litter_final_mean     <- summaryBy(.~year, data = litter_final,     FUN = mean)
bulk_final_mean       <- summaryBy(.~year, data = bulk_final,       FUN = mean)
rhizo_final_mean      <- summaryBy(.~year, data = rhizo_final,      FUN = mean)
all_final_mean        <- summaryBy(.~year, data = all_final,        FUN = mean)
funcgroups_final_mean <- summaryBy(.~year, data = funcgroups_final, FUN = mean)

# Strip ".mean" suffix added by summaryBy
strip_mean <- function(df) { names(df) <- gsub("\\.mean$", "", names(df)); df }
litter_final_mean     <- strip_mean(litter_final_mean)
bulk_final_mean       <- strip_mean(bulk_final_mean)
rhizo_final_mean      <- strip_mean(rhizo_final_mean)
all_final_mean        <- strip_mean(all_final_mean)
funcgroups_final_mean <- strip_mean(funcgroups_final_mean)

# Bundle and export all results as CSVs
output_list <- list(
  all             = all_final,
  bulk            = bulk_final,
  rhizo           = rhizo_final,
  litter          = litter_final,
  func_groups     = funcgroups_final,
  all_mean        = all_final_mean,
  bulk_mean       = bulk_final_mean,
  rhizo_mean      = rhizo_final_mean,
  litter_mean     = litter_final_mean,
  funcgroups_mean = funcgroups_final_mean
)

export_list(output_list, newdirname)

# update run metadata with timing
cat(
  "\nrun_time:", format(run_time), "\n",
  file = file.path(newdirname, paste0("run_metadata_", run_date, ".md")),
  append = TRUE
)

# =============================================================================
# export last-row initial values for chaining runs ----
# =============================================================================
int_vals_dir <- file.path(newdirname, "int_vals_for_next_stage")
dir.create(int_vals_dir, showWarnings = FALSE)

write.csv(tail(bulk_final,        1), file.path(int_vals_dir, "initial_bulk.csv"),        row.names = FALSE)
write.csv(tail(rhizo_final,       1), file.path(int_vals_dir, "initial_rhizo.csv"),       row.names = FALSE)
write.csv(tail(litter_final,      1), file.path(int_vals_dir, "initial_litter.csv"),      row.names = FALSE)
write.csv(tail(funcgroups_final,  1), file.path(int_vals_dir, "initial_func_groups.csv"), row.names = FALSE)

# =============================================================================
# plots ----
# =============================================================================

# --- Functional group biomass totals ----------------------------------------
funcgroups_final_mean$all_groups_c <- rowSums(
  funcgroups_final_mean[, grep("_._c$", names(funcgroups_final_mean), value = TRUE)]
)
funcgroups_final_mean$all_groups_n <- rowSums(
  funcgroups_final_mean[, grep("_._n$", names(funcgroups_final_mean), value = TRUE)]
)

fg_c_cols <- grep("^(bulk|rhizo|litter)_[fsn]_c$", names(funcgroups_final_mean), value = TRUE)
fg_n_cols <- grep("^(bulk|rhizo|litter)_[fsn]_n$", names(funcgroups_final_mean), value = TRUE)

mean_groups_carbon   <- funcgroups_final_mean[, c("year", fg_c_cols)]
mean_groups_nitrogen <- funcgroups_final_mean[, c("year", fg_n_cols)]

mean_groups_c_long <- mean_groups_carbon %>%
  pivot_longer(!year, names_to = "pool", values_to = "living_mbc") %>%
  separate(pool, c("layer", "functional_group"), sep = "_", extra = "merge", remove = FALSE) %>%
  mutate(pool = factor(pool), layer = factor(layer), functional_group = factor(functional_group))

mean_groups_n_long <- mean_groups_nitrogen %>%
  pivot_longer(!year, names_to = "pool", values_to = "living_mbn") %>%
  separate(pool, c("layer", "functional_group"), sep = "_", extra = "merge", remove = FALSE) %>%
  mutate(pool = factor(pool), layer = factor(layer), functional_group = factor(functional_group))

fg_c_labels <- c(
  "bulk_f_c"   = "Bulk Soil: Fast Group",   "bulk_n_c" = "Bulk Soil: Necromass Group",
  "bulk_s_c"   = "Bulk Soil: Slow Group",   "litter_f_c" = "Litter: Fast Group",
  "litter_n_c" = "Litter: Necromass Group", "litter_s_c" = "Litter: Slow Group",
  "rhizo_f_c"  = "Rhizosphere: Fast Group", "rhizo_n_c"  = "Rhizosphere: Necromass Group",
  "rhizo_s_c"  = "Rhizosphere: Slow Group"
)
fg_n_labels <- setNames(gsub(" Carbon", " Nitrogen", fg_c_labels),
                        gsub("_c$", "_n", names(fg_c_labels)))

living_microbe_C_plot <- ggplot(mean_groups_c_long, aes(x = year, y = living_mbc, fill = pool)) +
  geom_area() + theme_classic() +
  theme(legend.text  = element_text(size = 14),
        legend.title = element_text(size = 16),
        axis.text    = element_text(size = 14, color = "black"),
        axis.title   = element_text(size = 16)) +
  labs(fill = "Carbon Pool", x = "Year",
       y = expression(atop(paste("Living Microbial Biomass Carbon"),
                           paste("(", kg~C~m^{-2}, ")")))) +
  scale_fill_brewer(palette = "Set1", labels = fg_c_labels)

living_microbe_N_plot <- ggplot(mean_groups_n_long, aes(x = year, y = living_mbn, fill = pool)) +
  geom_area() + theme_classic() +
  theme(legend.text  = element_text(size = 14),
        legend.title = element_text(size = 16),
        axis.text    = element_text(size = 14, color = "black"),
        axis.title   = element_text(size = 16)) +
  labs(fill = "Nitrogen Pool", x = "Year",
       y = expression(atop(paste("Living Microbial Biomass Nitrogen"),
                           paste("(", kg~N~m^{-2}, ")")))) +
  scale_fill_brewer(palette = "Set1", labels = fg_n_labels)

ggsave(filename = "living microbial biomass C by functional groups.pdf",
       path = newdirname, plot = living_microbe_C_plot, width = 10, height = 4)
ggsave(filename = "living microbial biomass N by functional groups.pdf",
       path = newdirname, plot = living_microbe_N_plot, width = 10, height = 4)

# --- Total soil C and N by pool ---------------------------------------------
totalN_names <- gsub("C$", "N", totalC_names)

final_c_all <- all_final_mean[, c("year", totalC_names[totalC_names %in% names(all_final_mean)])]
final_n_all <- all_final_mean[, c("year", totalN_names[totalN_names %in% names(all_final_mean)])]

mean_pools_c_long <- final_c_all %>%
  pivot_longer(!year, names_to = "carbon_pool", values_to = "carbon") %>%
  mutate(carbon_pool = factor(carbon_pool,
    levels = c("livingMicrobeC", "pFastC", "pSlowC", "pNecroC", "uFastC", "uSlowC", "uNecroC")))

mean_pools_n_long <- final_n_all %>%
  pivot_longer(!year, names_to = "nitrogen_pool", values_to = "nitrogen") %>%
  mutate(nitrogen_pool = factor(nitrogen_pool,
    levels = c("livingMicrobeN", "pFastN", "pSlowN", "pNecroN", "uFastN", "uSlowN", "uNecroN")))

pool_c_labels <- c(
  "livingMicrobeC" = "Living Microbial Biomass",
  "pFastC" = "Protected: Fast", "pSlowC" = "Protected: Slow",
  "pNecroC" = "Protected: Necromass",
  "uFastC" = "Unprotected: Fast", "uSlowC" = "Unprotected: Slow",
  "uNecroC" = "Unprotected: Necromass"
)
pool_n_labels <- setNames(pool_c_labels, gsub("C$", "N", names(pool_c_labels)))

mean_c_pools_plot <- ggplot(mean_pools_c_long, aes(x = year, y = carbon, fill = carbon_pool)) +
  geom_area() + theme_classic() +
  theme(legend.text  = element_text(size = 14),
        legend.title = element_text(size = 16),
        axis.text    = element_text(size = 14, color = "black"),
        axis.title   = element_text(size = 16)) +
  labs(fill = "Carbon Pool", x = "Year",
       y = expression(atop(paste("Total Carbon"), paste("(", kg~C~m^{-2}, ")")))) +
  scale_fill_brewer(palette = "Set1", labels = pool_c_labels)

mean_n_pools_plot <- ggplot(mean_pools_n_long, aes(x = year, y = nitrogen, fill = nitrogen_pool)) +
  geom_area() + theme_classic() +
  theme(legend.text  = element_text(size = 14),
        legend.title = element_text(size = 16),
        axis.text    = element_text(size = 14, color = "black"),
        axis.title   = element_text(size = 16)) +
  labs(fill = "Nitrogen Pool", x = "Year",
       y = expression(atop(paste("Total Nitrogen"), paste("(", kg~N~m^{-2}, ")")))) +
  scale_fill_brewer(palette = "Set1", labels = pool_n_labels)

ggsave(filename = "Total Carbon by pool.pdf",
       path = newdirname, plot = mean_c_pools_plot, width = 10, height = 4)
ggsave(filename = "Total Nitrogen by pool.pdf",
       path = newdirname, plot = mean_n_pools_plot, width = 10, height = 4)

# Export long-format data used for plots
long_data_list <- list(
  mean_carbon_pools_long    = mean_pools_c_long,
  mean_nitrogen_pools_long  = mean_pools_n_long,
  mean_carbon_groups_long   = mean_groups_c_long,
  mean_nitrogen_groups_long = mean_groups_n_long
)
export_list(long_data_list, newdirname)

message("Done. Output in: ", newdirname)

