# ---------------------------------------------------------------------------- #
# AUTHORS: Bia Dias
# AFFILIATIONS: CICOES University of Washington
# E-MAIL OF CORRESPONDENCE AUTHOR: bia.dias@noaa.gov
# DATE: 08 June 2026
#
# code/06_run_btarget_ftarget.R
# Purpose: Estimate biomass reference points (B0, Btarget, Blim) and
# climate-informed target fishing mortality (Ftarget) under persist scenario
# for the WGOA fit Rpath model.
# ---------------------------------------------------------------------------- #

#pak::pkg_install("noaa-edab/Rpath@ssb_output_diag")
#library(Rpath)
source("code/01_load_best_model.R")
source("code/Function_F_clim_sim_scene.R")

# Run a quick test
#test_run <- rsim.run(scene_bioen_pcod, method = "AB", years = all_years)

# Check the exact row names the model outputs
#rownames(end_cent_biomass(test_run))
#rownames(end_cent_SSB(test_run))

# Compare them to what you are passing in
#print(managed_sp_list)


# ---------------------------------------------------------------------------- #
#  Configuration ####
# ---------------------------------------------------------------------------- #

managed_sp_list <- c(
  "walleye_pollock_adult",
  "pacific_cod_adult",
  "arrowtooth_flounder_adult",
  "flathead_sole_adult",
  #"octopus",
  "deep_water_flatfish",
  "sablefish_adult",
  "shallow_water_flatfish",
  "rex_sole_adult",
  "pacific_ocean_perch_adult",
  "slope_rockfish",
  "demersal_shelf_rockfish",
  "pelagic_shelf_rockfish",
  "atka_mackerel",
  "big_skate",
  "longnose_skate",
  "other_skates",
  "thornyheads"
  #"pacific_halibut_adult",
  #"salmon_shark",
  #"pacific_sleeper_shark"
)

tier3_sp_list <- c(
  "walleye_pollock_adult",
  "pacific_cod_adult",
  "sablefish_adult",
  "atka_mackerel",
  "slope_rockfish",
  #"demersal_shelf_rockfish", # check with Bridget about this one
  "pelagic_shelf_rockfish",
  "arrowtooth_flounder_adult",
  "shallow_water_flatfish",
  "rex_sole_adult",
  "flathead_sole_adult",
  "deep_water_flatfish"
)


ssb_stocks_list <- c(
  "pacific_herring_adult",
  "pacific_halibut_adult",
  "arrowtooth_flounder_adult",
  "rex_sole_adult",
  "flathead_sole_adult",
  "pacific_ocean_perch_adult",
  "pacific_cod_adult",
  "walleye_pollock_adult"
)

ssb_stocks <- ssb_stocks_list # just for reference

# SSL prey stocks with a B20 cutoff
ssl_sp <- c("atka_mackerel",
            "pacific_cod_adult",
            "walleye_pollock_adult")
# non-SSL prey stocks (including oth_skate)
nonssl_sp <- c(
  "arrowtooth_flounder_adult",
  "flathead_sole_adult",
  #"octopus",
  "deep_water_flatfish",
  "sablefish_adult",
  "shallow_water_flatfish",
  "rex_sole_adult",
  "pacific_ocean_perch_adult",
  "slope_rockfish",
  "demersal_shelf_rockfish",
  "pelagic_shelf_rockfish",
  "big_skate",
  "longnose_skate",
  "other_skates",
  "pacific_halibut_adult",
  "thornyheads"
  #"salmon_shark",
  #"pacific_sleeper_shark"
)
groundfish <- c(ssl_sp, nonssl_sp)
managed_sp <- managed_sp_list
non_managed_sp <- bal$Group[!(bal$Group %in% c(managed_sp, all_gears))]

# species that use medium-lived error parameters in the management loop
medLH <- c("walleye_pollock_adult", "atka_mackerel", "octopus")

ssps <- c("persist", "126", "245", "585")

# Annual row indices (rows in annual_Biomass / annual_Catch / ForcedFRate)
hind_rows       <- seq_along(hind_years)                             # 1:30  (1991-2020)
proj_rows       <- (length(hind_years) + 1):length(all_years)       # 31:109 (2021-2099)
ref_yrs          <- 2016:2020                                        # reference years for status-quo F
ref5_hind_rows   <- match(ref_yrs, hind_years)                       # rows of ref_yrs in hind_years
stopifnot("ref_yrs must all be in hind_years" = !anyNA(ref5_hind_rows))

# Output directory
bftarget_dir <- "data/bftarget"
if (!dir.exists(bftarget_dir))
  dir.create(bftarget_dir, recursive = TRUE)

# ---------------------------------------------------------------------------- #
# 1. Helper functions ####
# ---------------------------------------------------------------------------- #

# Mean end-of-century biomass: mean of the last 60 months (5 years) of
# out_Biomass (monthly output). Column 1 of out_Biomass is a time index;
# species start at column 2. Returns a single-column named matrix (species
# as row names), consistent with EBS indexing: result[species_name, ].
end_cent_biomass <- function(rsim) {
  mean_bio_groups <- matrix(data = NA,
                            nrow = length(2:dim(rsim$out_Biomass)[2]),
                            ncol = 1)
  for (i in 1:(length(2:dim(rsim$out_Biomass)[2]))) {
    mean_bio_groups[i, ] <- mean(rsim$out_Biomass[(dim(rsim$out_Biomass)[1] - 59):dim(rsim$out_Biomass)[1], i + 1]) #60 months =5 years
  }
  row.names(mean_bio_groups) <-
    colnames(rsim$out_Biomass[, 2:dim(rsim$out_Biomass)[2]])
  return(mean_bio_groups)
}

# Mean end-of-century SSB: same last-60-month window as end_cent_biomass but
# reads out_SSB. NOTE: unlike out_Biomass, out_SSB has NO leading time/dummy
# column — columns are directly the stanza "Oldest" species. Do NOT offset by +1.
# Returns a single-column named matrix (species as row names).
end_cent_SSB <- function(rsim) {
  n_spp <- ncol(rsim$out_SSB)
  n_row <- nrow(rsim$out_SSB)
  mean_ssb_groups <- matrix(data = NA,
                            nrow = n_spp,
                            ncol = 1)
  for (i in 1:n_spp) {
    mean_ssb_groups[i, ] <- mean(rsim$out_SSB[(n_row - 59):n_row, i])
  }
  row.names(mean_ssb_groups) <- colnames(rsim$out_SSB)
  return(mean_ssb_groups)
}

# Base F40 values from the most recent assessments mapped to WGOA groups
# (glossary values); used to set the F search range for the optimizers and grid
base_F40_table <- c(
  "walleye_pollock_adult"     = 0.280,
  "pacific_cod_adult"         = 0.460,
  "sablefish_adult"           = 0.086, # this is from Meaghan's document
  "pacific_ocean_perch_adult" = 0.064,
  "slope_rockfish"            = 0.061,# Based on Northern Rockfish
  "pelagic_shelf_rockfish"    = 0.092,# Based on Dusky Rockfish
  "demersal_shelf_rockfish"   = 0.038, # Based on Rougheye & Blackspotted
  "arrowtooth_flounder_adult" = 0.136,
  "flathead_sole_adult"       = 0.290,
  "deep_water_flatfish"       = 0.117,# Based on Dover Sole
  "rex_sole_adult"            = 0.198,
  "shallow_water_flatfish"    = 0.201  # Based on Northern Rock Sole
)

# Upper bound of the F search: the wider of the old rule (5x mean F + 0.1),
# 3x the glossary F40, and a floor of 0.5.
# The old rule alone capped sablefish at 0.25 (mean F is only 0.03).
# F_meanlast is looked up when called (defined in section 2).
f_upper <- function(sp, F_ref = F_meanlast) {
  old  <- F_ref[sp] * 5 + 0.1
  base <- if (sp %in% names(base_F40_table))
    3 * base_F40_table[sp]
  else
    0
  unname(max(old, base, 0.5))
}

# Objective function for cif_wgoa: normalized sum of squared deviations
# between simulated end-of-century biomass/SSB and target biomass/SSB.
#
# ssb_stocks: character vector of species whose reference point is SSB
#             (derived from scene$stanzas$Oldest %in% managed_sp).
#             For those species, end_cent_SSB is used; all others use
#             end_cent_biomass. Pass NULL or character(0) to use biomass only.
sumsq_btarg <- function(F_pars,
                        scene,
                        target_bio,
                        managed_sp,
                        ssb_stocks,
                        all_years,
                        proj_rows) {
  F_pars <- pmax(F_pars, 0)
  scene$fishing$ForcedFRate[proj_rows, managed_sp] <-
    matrix(
      F_pars,
      nrow = length(proj_rows),
      ncol = length(managed_sp),
      byrow = TRUE
    )
  run_tmp <- rsim.run(scene, method = "AB", years = all_years)
  
  # Start with total biomass for all managed species
  sim_bio <- end_cent_biomass(run_tmp)[managed_sp, ]
  
  # Replace SSB-species values with their spawning stock biomass
  if (length(ssb_stocks) > 0) {
    ssb_in_managed <- intersect(ssb_stocks, managed_sp)
    if (length(ssb_in_managed) > 0) {
      sim_bio[ssb_in_managed] <- end_cent_SSB(run_tmp)[ssb_in_managed, ]
    }
  }
  #implementation of the penalty just like sumsq_btarg_single()
  sq_err <- ((sim_bio - target_bio)/pmax(target_bio, 1e-9))^2
  
# Collapse (or non-finite result) penalty; increases with F so the optimizer backs off

  collapsed <- !is.finite(sim_bio) | (sim_bio <0.01*target_bio)
  
  if (any(collapsed)) {
  sq_err[collapsed] <- 10 +F_pars[collapsed] # I will start with 10 as a penalty due to the quasi_Newton nature of the optimizer
  } 
# Return squared relative difference
  sum(sq_err)
  
}

# Climate-informed F (cif): L-BFGS-B optimization across all managed species
# simultaneously. Starting values are F_meanlast.
#
# ssb_stocks: character vector of stanza "Oldest" species (from
#             intersect(scene$stanzas$Oldest, managed_sp)). The caller should
#             set target_biomass[ssb_stocks] to the SSB-based reference point
#             (e.g., B40_SSB) before calling this function.
cif_wgoa <- function(scene,
                     target_biomass,
                     managed_sp,
                     ssb_stocks,
                     F_meanlast,
                     all_years,
                     proj_rows) {
  pars  <- F_meanlast[managed_sp]
  # Species-specific upper bounds (same rule as the individual optimize() search)
  upper <- setNames(vapply(managed_sp, f_upper, numeric(1), F_ref = F_meanlast),
                    managed_sp)
  
  # Optimise on F scaled by its upper bound (0-1) so every species has a
  # comparable finite-difference step size
  fn_scaled <- function(z, ...) sumsq_btarg(z * upper, ...)
  
  res <- optim(
    par        = pars / upper,
    fn         = fn_scaled,
    scene      = scene,
    target_bio = target_biomass[managed_sp],
    managed_sp = managed_sp,
    ssb_stocks = ssb_stocks,
    all_years  = all_years,
    proj_rows  = proj_rows,
    method     = "L-BFGS-B",
    lower      = rep(0, length(pars)),
    upper      = rep(1, length(pars)),
    control    = list(maxit = 200, factr = 1e9)
  )
  
  # Back-transform to F and flag species that finished at the upper bound
  res$par      <- setNames(res$par * upper, managed_sp)
  res$upper    <- upper
  res$at_bound <- res$par >= 0.99 * upper
  res
}

# ---------------------------------------------------------------------------- #
# 2. Hindcast run and F_meanlast ####
# ---------------------------------------------------------------------------- #
# Build a persistence/hindcast-only scene using the fitted best model,
# run through all_years, then derive mean F from hindcast years
# 2016-2020 as catch / biomass.

scene_hind <- F_clim_sim_scene(
  scene                 = scene_bioen_best,
  ssp                   = "persist",
  cons                  = TRUE,
  resp                  = TRUE,
  buf                   = FALSE,
  pcod_rec              = TRUE,
  pcod_rec_method       = "cauchy",
  bioen_sp              = bioen_sp,
  tdc_hind              = tdc_hind,
  tdr_hind              = tdr_hind,
  managed_sp            = managed_sp_list,
  f_equil               = F_equil,
  f_zero                = F_zero,
  f_scenario            = "mean",
  f_ref_yrs             = ref_yrs,
  climate_dir           = "data/climate/",
  hind_yrs              = hind_years,
  proj_yrs              = 2021:2099,
  hind_data_start_yr    = 1991,
  climate_data_start_yr = 1980,
  verbose               = FALSE
)

run_hind <- rsim.run(scene_hind, method = "AB", years = all_years)

# Stanza "Oldest" species that are also in managed_sp_list.
# These species use SSB (not total biomass) as their reference point.
ssb_stocks <- intersect(scene_hind$stanzas$Oldest, managed_sp_list)
ssb_stocks <- setdiff(ssb_stocks, "sablefish_adult") #taking sablefish out of the SSB calculation.
message(
  "SSB stocks (stanza Oldest intersect managed_sp_list): ",
  paste(ssb_stocks, collapse = ", ")
)

frate_cols <- colnames(scene_hind$fishing$ForcedFRate)

# F = catch / biomass, averaged over 2016-2020
catch_ref5 <- run_hind$annual_Catch[ref5_hind_rows, frate_cols]
bio_ref5   <- run_hind$annual_Biomass[ref5_hind_rows, frate_cols]
F_ref5     <- catch_ref5 / bio_ref5
# Drop non-finite years (e.g. zero biomass) before averaging so one bad year
# does not zero out a species' status-quo F. All-bad species fall back to 0.
F_ref5[!is.finite(F_ref5)] <- NA
F_meanlast <- colMeans(F_ref5, na.rm = TRUE)   # kept as F_meanlast for downstream compatibility
F_meanlast[is.nan(F_meanlast)] <- 0

# ---------------------------------------------------------------------------- #
# 3. B0 – persistence scenario only ####
# ---------------------------------------------------------------------------- #
# Approach (one species at a time):
#   - Background (non-focal) species: F_meanlast (mean 2016-2020)
#   - Focal managed species:          F = 0
#   - Run to 2100 under stable climate (persist)
#   - Record both end_cent_biomass and end_cent_SSB
#
# This gives B0 for each managed species under climate-stable conditions.

message("\n============================================================")
message("B0 calculation | SSP: persist")
message("============================================================")

# Build persistence climate scene
scene_persist <- F_clim_sim_scene(
  scene                 = scene_bioen_best,
  ssp                   = "persist",
  cons                  = TRUE,
  resp                  = TRUE,
  buf                   = TRUE,
  pcod_rec              = TRUE,
  pcod_rec_method       = "cauchy",
  bioen_sp              = bioen_sp,
  tdc_hind              = tdc_hind,
  tdr_hind              = tdr_hind,
  managed_sp            = managed_sp_list,
  f_equil               = F_equil,
  f_zero                = F_zero,
  f_scenario            = "mean",
  f_ref_yrs             = ref_yrs,
  climate_dir           = "data/climate/",
  hind_yrs              = hind_years,
  proj_yrs              = 2021:2099,
  hind_data_start_yr    = 1991,
  climate_data_start_yr = 1980,
  verbose               = FALSE
)

# Projection period baseline:
#   - All groups (F_equil names) and managed groups: F_meanlast (mean of ref_yrs)
#   - The focal species is overwritten with F = 0 inside the loop below
frate_cols   <- colnames(scene_persist$fishing$ForcedFRate)
equil_cols   <- intersect(frate_cols, names(F_equil))
managed_cols <- intersect(frate_cols, managed_sp_list)

scene_persist$fishing$ForcedFRate[proj_rows, equil_cols] <-
  matrix(
    F_meanlast[equil_cols],
    nrow = length(proj_rows),
    ncol = length(equil_cols),
    byrow = TRUE
  )
scene_persist$fishing$ForcedFRate[proj_rows, managed_cols] <-
  matrix(
    F_meanlast[managed_cols],
    nrow = length(proj_rows),
    ncol = length(managed_cols),
    byrow = TRUE
  )

# Containers for B0 (biomass and SSB)
B0_biomass_persist <- setNames(numeric(length(managed_sp_list)), managed_sp_list)
B0_SSB_persist     <- setNames(rep(NA, length(managed_sp_list)), managed_sp_list)

ptm <- proc.time()
for (sp in managed_sp_list) {
  message("  B0 persist | F=0 for: ", sp)
  
  # Set focal species F = 0
  scene_persist$fishing$ForcedFRate[proj_rows, sp] <- 0
  
  run_b0 <- rsim.run(scene_persist, method = "AB", years = all_years)
  
  # Record total end-of-century biomass (EVERY species has this)
  B0_biomass_persist[sp] <- end_cent_biomass(run_b0)[sp, ]
  
  # Record end-of-century SSB (ONLY if the species is a multi-stanza stock)
  if (sp %in% ssb_stocks) {
    B0_SSB_persist[sp] <- end_cent_SSB(run_b0)[sp, ]
  }
  
  # Reset focal species F back to status quo
  # Note: Ensure this variable name matches what you defined earlier! (F_meanlast)
  scene_persist$fishing$ForcedFRate[proj_rows, sp] <- F_meanlast[sp]
}
message("persist B0 elapsed: ", round((proc.time() - ptm)[3] / 60, 2), " min")

# Collect into a named list for consistency with downstream reference point code
B0_all <- list(persist = list(biomass = B0_biomass_persist, SSB     = B0_SSB_persist))

# ---------------------------------------------------------------------------- #
# 4. Biomass reference points – persistence scenario ####
# ---------------------------------------------------------------------------- #
# B40 is the standard target for WGOA groundfish (no crab species).
# Blim rules follow NPFMC FMP conventions -- verify before use in assessments:
#   - Most groundfish:  Blim = 0.05 * B40
#   - Pacific cod:      Blim = 0.50 * B40 (precautionary buffer) or B20 when the stock is below a certain threshold
#
# Reference points are derived from B0_biomass (total biomass) and also
# tabulated from B0_SSB (spawning stock biomass) for stocks where SSB is used.

# FLAG end of July for the reference points and August the code for HCRs ####

Btarg_all <- vector("list", 1L)
names(Btarg_all) <- "persist"

ssp <- "persist"

B0     <- B0_all[[ssp]]$biomass
B0_SSB <- B0_all[[ssp]]$SSB

B40 <- 0.40 * B0
B35 <- 0.35 * B0

# Btarget: B40 for all managed groundfish in the WGOA
Btarg <- B40
Btarg[ssb_stocks]         <- 0.4*B0_SSB[ssb_stocks]

# Blim (verify against NPFMC FMP guidance before use)
Blim                      <- 0.05 * Btarg   # 0.02*B0 / 0.05 of B40, 0.02 of B0 B40=Btarg
Blim[intersect(ssl_sp, managed_sp)] <- 0.50*Btarg[intersect(ssl_sp,managed_sp)]
#Blim["pacific_cod_adult"] <- 0.50 * B40["pacific_cod_adult"]  # REVIEW FOR COD – Ask Andy ####


target_bio <- cbind(
  B20        = 0.20 * B0,
  B25        = 0.25 * B0,
  B30        = 0.30 * B0,
  B35        = B35,
  B40        = B40,# this is the closes to Fmsy
  B50        = 0.50 * B0,
  B60        = 0.60 * B0,
  B70        = 0.70 * B0,
  B0         = B0,
  B0_SSB     = B0_SSB,
  B40_SSB    = 0.40 * B0_SSB,
  B35_SSB    = 0.35 * B0_SSB,
  B50_SSB    = 0.50 * B0_SSB,
  Blim       = Blim,
  Btarget_SQ = Btarg #SQ = Status quo target*
)

outfile <- file.path(bftarget_dir,
                     paste0("B_SSB_target_WGOA_nosable", ssp, ".csv"))
write.csv(target_bio, file = outfile, row.names = TRUE)
message("Saved: ", outfile)

Btarg_all[[ssp]] <- target_bio

# ---------------------------------------------------------------------------- #
# 5. Climate-informed Ftarget – persistence scenario Fopt_persist ####
# ---------------------------------------------------------------------------- #
# Find the vector of F (one per managed species) that minimizes the sum of
# squared deviations between simulated end-of-century biomass/SSB and Btarget.
#
# Target reference points:
#   - ssb_stocks:       B40_SSB  (spawning stock biomass × 0.40)
#   - all other managed: B40     (total biomass × 0.40)
#
# Starting values = F_meanlast (mean 2016-2020). Optimiser: L-BFGS-B.
#
# Explanation:
# Fopt_persist:  target fishing mortalities (F) for all managed species (17 in managed_sp_list).
# Because optim() was solving for all species simultaneously, Fopt_persist$par
# is the vector of 17 optimized (managed_species) F values (one for each species)
# that collectively minimized the overall difference between the simulated
# biomasses and the B40 targets.

message("\n============================================================")
message("Ftarget optimization simultaneous | SSP: persist")
message("============================================================")

scene_persist_fopt <- F_clim_sim_scene(
  scene                 = scene_bioen_best,
  ssp                   = "persist",
  cons                  = TRUE,
  resp                  = TRUE,
  buf                   = TRUE, ### WAS FALSE BEFORE ####
  pcod_rec              = TRUE,
  pcod_rec_method       = "cauchy",
  bioen_sp              = bioen_sp,
  tdc_hind              = tdc_hind,
  tdr_hind              = tdr_hind,
  managed_sp            = managed_sp_list,
  f_equil               = F_equil,
  f_zero                = F_zero,
  f_scenario            = "mean",
  f_ref_yrs             = ref_yrs,
  climate_dir           = "data/climate/",
  hind_yrs              = hind_years,
  proj_yrs              = 2021:2099,
  hind_data_start_yr    = 1991,
  climate_data_start_yr = 1980,
  verbose               = FALSE
)

# Projection period baseline: F_meanlast (mean 2016-2020) for all groups
frate_cols   <- colnames(scene_persist_fopt$fishing$ForcedFRate)
equil_cols   <- intersect(frate_cols, names(F_equil))
managed_cols <- intersect(frate_cols, managed_sp_list)

scene_persist_fopt$fishing$ForcedFRate[proj_rows, equil_cols] <-
  matrix(
    F_meanlast[equil_cols],
    nrow = length(proj_rows),
    ncol = length(equil_cols),
    byrow = TRUE
  )
scene_persist_fopt$fishing$ForcedFRate[proj_rows, managed_cols] <-
  matrix(
    F_meanlast[managed_cols],
    nrow = length(proj_rows),
    ncol = length(managed_cols),
    byrow = TRUE
  )

# Build target biomass vector:
#   - ssb_stocks get B40_SSB (SSB-based reference point)
#   - all other managed species get B40 (total biomass reference point)
target_levels <- c("B35", "B40", "B50")
Fopt_persist <- setNames(vector("list", length(target_levels)), target_levels)
for(lvl in target_levels){
  ssb_col <- paste0(lvl, "_SSB")
  
  target_biomass_fopt <- Btarg_all[["persist"]][, lvl]
  target_biomass_fopt[ssb_stocks]    <- Btarg_all[["persist"]][ssb_stocks, ssb_col]

#target_biomass_fopt                <- Btarg_all[["persist"]][, "B40"]
#target_biomass_fopt[ssb_stocks]    <- Btarg_all[["persist"]][ssb_stocks, "B40_SSB"]

ptm <- proc.time()
Fopt_persist[[lvl]] <- cif_wgoa(
  scene          = scene_persist_fopt,
  target_biomass = target_biomass_fopt,
  managed_sp     = managed_sp_list,
  ssb_stocks     = ssb_stocks,
  F_meanlast     = F_meanlast,
  all_years      = all_years,
  proj_rows      = proj_rows
)

message(lvl, " persist Ftarget elapsed: ", round((proc.time() - ptm)[3] / 60, 2), " min")
message(lvl, " convergence: ", Fopt_persist[[lvl]]$convergence, "  (0 = success)")
message(lvl, " at upper bound: ",
        paste(names(which(Fopt_persist[[lvl]]$at_bound)), collapse = ", "))
}
# ---------------------------------------------------------------------------- #
# 6. Save Ftarget results simultaneously ####
# ---------------------------------------------------------------------------- #

Ftarg_matrix <- sapply(Fopt_persist, `[[`, "par")
rownames(Ftarg_matrix) <- managed_sp_list
colnames(Ftarg_matrix) <- c("F35", "F40", "F50")

write.csv(
  Ftarg_matrix,
  file = file.path(bftarget_dir, "Fopt_target_WGOA_persist_nosablessb.csv"),
  row.names = TRUE
)
message("Saved: ",
        file.path(bftarget_dir, "Fopt_target_WGOA_persist_nosablessb.csv"))

# Quick check: compare Ftarget to F_meanlast
Fcomp <- data.frame(F_meanlast    = F_meanlast[managed_sp_list], 
                    Ftarg_matrix)
print(round(Fcomp, 4))
Fcomp <- rownames_to_column(Fcomp, var= "Species")

#NOTES ####
# Observation error from Andy code! Ask Andy about it.
# Single run, but I also will have the observation error/variance that Andy developed on it.
# One B0 under the persist scenario (Climate stable)

# ---------------------------------------------------------------------------- #
# 7.Climate-informed Ftarget– persistence scenario (Individual sp Loop)#####
# ---------------------------------------------------------------------------- #
# Find the F for EACH managed species individually that drives its end-of-century
# biomass/SSB to its specific B40 and B35 target, while all other species are held
# at status quo (F_meanlast) or background level (F_equil).

message("\n============================================================")
message("optimize() Ftarget individual optimization | SSP: persist")
message("============================================================")

# Helper function for single-species optimization
sumsq_btarg_single <- function(F_val,
                               sp,
                               scene,
                               target_bio_val,
                               is_ssb,
                               all_years,
                               proj_rows) {
  # Non-negative F, just in case
  F_val <- max(F_val, 0)
  
  # Set F only for the focal species
  scene$fishing$ForcedFRate[proj_rows, sp] <- F_val
  
  # Run the simulation
  run_tmp <- rsim.run(scene, method = "AB", years = all_years)
  
  # Extract simulated end-of-century metric for the focal species
  if (is_ssb) {
    sim_val <- end_cent_SSB(run_tmp)[sp, ]
  } else {
    sim_val <- end_cent_biomass(run_tmp)[sp, ]
  }
  
  # Collapse (or non-finite result) penalty; increases with F so the optimizer backs off
  if (!is.finite(sim_val) || sim_val < (0.01 * target_bio_val)) {
    return(1000 + F_val)
  }
  
  # Return squared relative difference
  return(((sim_val - target_bio_val) / max(target_bio_val, 1e-9))^2)
}


# Initialize the baseline scenario
scene_persist_f40 <- F_clim_sim_scene(
  scene                 = scene_bioen_best,
  ssp                   = "persist",
  cons                  = TRUE,
  resp                  = TRUE,
  buf                   = TRUE,# Changed to TRUE
  pcod_rec              = TRUE,
  pcod_rec_method       = "cauchy",
  bioen_sp              = bioen_sp,
  tdc_hind              = tdc_hind,
  tdr_hind              = tdr_hind,
  managed_sp            = managed_sp_list,
  f_equil               = F_equil,
  f_zero                = F_zero,
  f_scenario            = "mean",
  f_ref_yrs             = ref_yrs,
  climate_dir           = "data/climate/",
  hind_yrs              = hind_years,
  proj_yrs              = 2021:2099,
  hind_data_start_yr    = 1991,
  climate_data_start_yr = 1980,
  verbose               = FALSE
)



# Set baseline projection rates: mean F 2016-2020 for all groups
frate_cols   <- colnames(scene_persist_f40$fishing$ForcedFRate)
equil_cols   <- intersect(frate_cols, names(F_equil))
managed_cols <- intersect(frate_cols, managed_sp_list)

scene_persist_f40$fishing$ForcedFRate[proj_rows, equil_cols] <-
  matrix(
    F_meanlast[equil_cols],
    nrow = length(proj_rows),
    ncol = length(equil_cols),
    byrow = TRUE
  )

scene_persist_f40$fishing$ForcedFRate[proj_rows, managed_cols] <-
  matrix(
    F_meanlast[managed_cols],
    nrow = length(proj_rows),
    ncol = length(managed_cols),
    byrow = TRUE
  )


# (base_F40_table and f_upper() are defined in section 1, before cif_wgoa())

## 7.1 optimize F40 (target Fishing Mortality) Run the individual optimization loop ####
F40_persist <- setNames(numeric(length(managed_sp_list)), managed_sp_list)

ptm <- proc.time()
for (sp in managed_sp_list) {
  message("  Optimizing F40 for: ", sp)
  
  # Determine if this species uses SSB or total biomass
  is_ssb <- sp %in% ssb_stocks
  
  # Get target value (B40_SSB or B40)
  target_val <- if (is_ssb) {
    Btarg_all[["persist"]][sp, "B40_SSB"]
  } else {
    Btarg_all[["persist"]][sp, "B40"]
  }
  
  # Establish a reasonable upper search bound for F (see f_upper(): max of 5x status quo F + 0.1, 2x glossary F40, and 0.5)
  upper_bound <- f_upper(sp)
  
  # Run 1D optimization
  opt_res <- optimize(
    # 1D optimization with optimize() instead of optim()
    f              = sumsq_btarg_single,
    interval       = c(0, upper_bound),
    sp             = sp,
    scene          = scene_persist_f40,
    target_bio_val = target_val,
    is_ssb         = is_ssb,
    all_years      = all_years,
    proj_rows      = proj_rows,
    tol            = 1e-4
  )
  
  # Record results
  F40_persist[sp] <- opt_res$minimum
  
  # RESET focal species F back to status quo (F_meanlast) before moving to next species
  scene_persist_f40$fishing$ForcedFRate[proj_rows, sp] <- F_meanlast[sp]
}

message("persist F40 individual optimization elapsed: ",
        round((proc.time() - ptm)[3] / 60, 2),
        " min")

## 7.2 optimize F35 = OFL target Fishing Mortality. Run the individual optimization loop ####

F35_persist <- setNames(numeric(length(managed_sp_list)), managed_sp_list)

ptm <- proc.time()
for (sp in managed_sp_list) {
  message("  Optimizing F35 for: ", sp)
  is_ssb <- sp %in% ssb_stocks
  
  target_val_35 <- if (is_ssb) {
    Btarg_all[["persist"]][sp, "B35_SSB"]
  } else {
    Btarg_all[["persist"]][sp, "B35"]
  }
  
  upper_bound <- f_upper(sp)
  
  opt_res_35 <- optimize(
    f              = sumsq_btarg_single,
    interval       = c(0, upper_bound),
    sp             = sp,
    scene          = scene_persist_f40,
    target_bio_val = target_val_35,
    is_ssb         = is_ssb,
    all_years      = all_years,
    proj_rows      = proj_rows,
    tol            = 1e-4
  )
  
  F35_persist[sp] <- opt_res_35$minimum
  scene_persist_f40$fishing$ForcedFRate[proj_rows, sp] <- F_meanlast[sp]
}
message("persist F35 individual optimization elapsed: ",
        round((proc.time() - ptm)[3] / 60, 2),
        " min")

## 7.3 optimize F50 target Fishing Mortality. Run the individual optimization loop ####

F50_persist <- setNames(numeric(length(managed_sp_list)), managed_sp_list)

ptm <- proc.time()
for (sp in managed_sp_list) {
  message("  Optimizing F50 for: ", sp)
  is_ssb <- sp %in% ssb_stocks
  
  target_val_50 <- if (is_ssb) {
    Btarg_all[["persist"]][sp, "B50_SSB"]
  } else {
    Btarg_all[["persist"]][sp, "B50"]
  }
  
  upper_bound <- f_upper(sp)
  
  opt_res_50 <- optimize(
    f              = sumsq_btarg_single,
    interval       = c(0, upper_bound),
    sp             = sp,
    scene          = scene_persist_f40,
    target_bio_val = target_val_50,
    is_ssb         = is_ssb,
    all_years      = all_years,
    proj_rows      = proj_rows,
    tol            = 1e-4
  )
  
  F50_persist[sp] <- opt_res_50$minimum
  scene_persist_f40$fishing$ForcedFRate[proj_rows, sp] <- F_meanlast[sp]
}
message("persist F50 individual optimization elapsed: ",
        round((proc.time() - ptm)[3] / 60, 2),
        " min")





# ---------------------------------------------------------------------------- #
# 8. Save Ftarget and Tier 3 F results ####
# ---------------------------------------------------------------------------- #

Tier3_F_matrix <- data.frame(F40_ABC = F40_persist,
                             F35_OFL = F35_persist,
                             F50 = F50_persist)

write.csv(
  Tier3_F_matrix,
  file = file.path(bftarget_dir, "F_Tier3_WGOA_persist_v2_nosablessb.csv"),
  row.names = TRUE
)
message("Saved: ",
        file.path(bftarget_dir, "F_Tier3_WGOA_persist_v2_nosablessb.csv"))


# Quick check comparison
Fcomp <- data.frame(
  F_meanlast    = F_meanlast[managed_sp_list],
  F40_optim = Ftarg_matrix[, "F40"],
  F35_optim = Ftarg_matrix[, "F35"],
  F50_optim = Ftarg_matrix[, "F50"],
  F40_ABC       = F40_persist,
  F35_OFL       = F35_persist,
  F50           = F50_persist
)
print(round(Fcomp, 4))

# ---------------------------------------------------------------------------- #
# 9. Grid-Search Ftarget (3rd Method) – Predefined F Ranges ####
# ---------------------------------------------------------------------------- #
# Method 3: Iterate through a predefined vector of fishing mortality rates
# based on 2024 F40% base values. F ranges use larger increments from 0 to -30%
# of the base F, and finer increments between -30% and +30%.

stopifnot(
  "Btarg_all[['persist']] is NULL — re-run Step 4 before proceeding." =
    !is.null(Btarg_all[["persist"]])
)

message("\n============================================================")
message("Ftarget Grid Search (3rd Method) | SSP: persist")
message("============================================================")

# base_F40_table is defined above (section 7), shared with the optimizers.

# Function to generate custom F search range
generate_F_search <- function(base_F) {
  if (is.na(base_F) || base_F == 0)
    return(seq(0, 0.5, by = 0.01))
  
  f_minus_50 <- 0.50 * base_F
  f_minus_30 <- 0.70 * base_F
  f_plus_30  <- 1.30 * base_F
  f_plus_100 <- max(2.00 * base_F, 0.5)  #FLAG#####
  #floor of 0.5 guards near-zero F_meanlast species #comfirm if that is the case
  
  vec1 <- seq(0, f_minus_50, length.out = 5)
  vec2 <- seq(f_minus_50, f_minus_30, length.out = 5)
  vec3 <- seq(f_minus_30, f_plus_30, length.out = 30)  # fine: ±30% of base
  vec4 <- seq(f_plus_30, f_plus_100, length.out = 15)  # extension: +30% to +100%
  
  f_vec <- unique(sort(c(vec1, vec2, vec3, vec4)))
  return(f_vec)
}

# result vec
F40_grid <- setNames(numeric(length(managed_sp_list)), managed_sp_list)
F35_grid <- setNames(numeric(length(managed_sp_list)), managed_sp_list)
F50_grid <- setNames(numeric(length(managed_sp_list)), managed_sp_list)
grid_plot_data <- list()

ptm_grid <- proc.time()

for (sp in managed_sp_list) {
  message("  Grid search optimizing F40, F35 and F50 for: ", sp)
  
  is_ssb <- sp %in% ssb_stocks
  target_40 <- if (is_ssb)
    Btarg_all[["persist"]][sp, "B40_SSB"]
  else
    Btarg_all[["persist"]][sp, "B40"]
  target_35 <- if (is_ssb)
    Btarg_all[["persist"]][sp, "B35_SSB"]
  else
    Btarg_all[["persist"]][sp, "B35"]
  target_50 <- if (is_ssb)
    Btarg_all[["persist"]][sp, "B50_SSB"]
  else
    Btarg_all[["persist"]][sp, "B50"]
  
  # Species with a glossary F40 get the base-centred grid. Others (no reliable
  # base F) get a uniform grid over the same upper bound used by optimize(),
  # so resolution does not depend on a small F_meanlast.
  f_test_vec <- if (sp %in% names(base_F40_table)) {
    generate_F_search(base_F40_table[sp])
  } else {
    seq(0, f_upper(sp), length.out = 51)
  }
  
  best_F40 <- NA
  best_F35 <- NA
  best_F50 <- NA
  min_diff_40 <- Inf
  min_diff_35 <- Inf
  min_diff_50 <- Inf
  
  # Vectors to store simulation curve for this species
  sp_f_vals <- numeric(length(f_test_vec))
  sp_sim_bio <- numeric(length(f_test_vec))
  
  for (idx in seq_along(f_test_vec)) {
    f_val <- f_test_vec[idx]
    
    # Set F only for the mnged species
    scene_persist_f40$fishing$ForcedFRate[proj_rows, sp] <- max(f_val, 0)
    
    # Run the simulation
    run_tmp <- rsim.run(scene_persist_f40, method = "AB", years = all_years)
    
    # Extract simulated end-of-century metric for the mnged species
    sim_val <- if (is_ssb)
      end_cent_SSB(run_tmp)[sp, ]
    else
      end_cent_biomass(run_tmp)[sp, ]
    
    sp_f_vals[idx] <- f_val
    sp_sim_bio[idx] <- sim_val
    
    # Penalty (collapse or non-finite result) ####
    if (!is.finite(sim_val) || sim_val < (0.01 * target_40)) {
      diff_40 <- 1000 + f_val
      diff_35 <- 1000 + f_val
      diff_50 <- 1000 + f_val
    } else {
      diff_40 <- ((sim_val - target_40) / max(target_40, 1e-9))^2
      diff_35 <- ((sim_val - target_35) / max(target_35, 1e-9))^2
      diff_50 <- ((sim_val - target_50) / max(target_50, 1e-9))^2
    }
    
    if (diff_40 < min_diff_40) {
      min_diff_40 <- diff_40
      best_F40 <- f_val
    }
    
    if (diff_35 < min_diff_35) {
      min_diff_35 <- diff_35
      best_F35 <- f_val
    }
    
    if (diff_50 < min_diff_50) {
      min_diff_50 <- diff_50
      best_F50 <- f_val
    }
  }
  
  F40_grid[sp] <- best_F40
  F35_grid[sp] <- best_F35
  F50_grid[sp] <- best_F50
  
  # Store species profile data for ggplot
  grid_plot_data[[sp]] <- data.frame(
    species = sp,
    f_val = sp_f_vals,
    sim_bio = sp_sim_bio,
    target_b40 = target_40,
    target_b35 = target_35,
    target_b50 = target_50,
    is_ssb = is_ssb
  )
  
  # RESET focal species F back to status quo (F_meanlast)
  scene_persist_f40$fishing$ForcedFRate[proj_rows, sp] <- F_meanlast[sp]
}

message("persist F40/F35 grid search elapsed: ", round((proc.time() - ptm_grid)[3] / 60, 2), " min")

# ---------------------------------------------------------------------------- #
# 10. Save Grid Search Results and Compare ####
# ---------------------------------------------------------------------------- #

# Combine per-species profiles into one long data frame (used for CSV and plot)
df_plot <- do.call(rbind, grid_plot_data)
rownames(df_plot) <- NULL

write.csv(
  df_plot,
  file = file.path(
    bftarget_dir,
    "grid_plot_data_F_Tier3_WGOA_persist_GridSearch_nosablessb.csv"
  ),
  row.names = FALSE
)

Grid_F_matrix <- data.frame(F40_ABC_Grid = F40_grid,
                            F35_OFL_Grid = F35_grid,
                            F50_Grid     = F50_grid)

write.csv(
  Grid_F_matrix,
  file = file.path(
    bftarget_dir,
    "F_Tier3_WGOA_persist_GridSearch_nosablessb.csv"
  ),
  row.names = TRUE
)
message(
  "Saved: ",
  file.path(
    bftarget_dir,
    "F_Tier3_WGOA_persist_GridSearch_nosablessb.csv"
  )
)

Fcomp_final <- data.frame(
  F_meanlast  = F_meanlast[managed_sp_list],
  F40_optim   = Ftarg_matrix[, "F40"],
  F35_optim   = Ftarg_matrix[, "F35"],
  F50_optim   = Ftarg_matrix[, "F50"],
  F40_ABC     = F40_persist,
  F35_OFL     = F35_persist,
  F50_Seq     = F50_persist,
  F40_Grid    = F40_grid,
  F35_Grid    = F35_grid,
  F50_Grid    = F50_grid
)

message("\nComparison of Ftarget optimization vs grid search:")
print(round(Fcomp_final, 4))

write.csv(
  Fcomp_final,
  file = file.path(bftarget_dir, "Fcomp_final_20261215.csv"),
  row.names = TRUE
)


# ---------------------------------------------------------------------------- #
# 11. Plot Grid Search Profiles ####
# ---------------------------------------------------------------------------- #
message("\nGenerating grid search profile plots...")

# Create the faceted plot
p_grid <- ggplot(df_plot, aes(x = f_val, y = sim_bio)) +
  geom_line(color = "#e6a024", linewidth = 1) +
  geom_point(color = "#e6a024", size = 1.2) +
  geom_hline(
    aes(yintercept = target_b40, color = "B40 Target"),
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_hline(
    aes(yintercept = target_b35, color = "B35 Target"),
    linetype = "dotdash",
    linewidth = 0.8
  ) +
  facet_wrap( ~ species, scales = "free_y", ncol = 4) +
  scale_color_manual(name = "Reference Points",
                     values = c(
                       "B40 Target" = "#009E73",
                       "B35 Target" = "#E69F00"
                     )) +
  labs(
    #title = "Grid Search: Simulated End-of-Century Biomass vs. Fishing Mortality (F)",
    #subtitle = "Intersections indicate F40 and F35 target rates",
    x = "Fishing Mortality Rate (F)",
    y = "End-of-Century Biomass / SSB (t)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    #strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 14
    ),
    axis.text.y = element_text(size = 14),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    panel.background = element_rect(fill = "transparent", color = NA),
    # Transparent panel
    plot.background = element_rect(fill = "transparent", color = NA),
    # Transparent background
    legend.background = element_rect(fill = "transparent", color = NA),
    # Transparent legend
    legend.box.background = element_rect(fill = "transparent", color = NA) # Transparent legend box
  )

# Save the plot
plot_path <- file.path(bftarget_dir, "GridSearch_Profiles_persist_v2.png")
ggsave(
  plot_path,
  plot = p_grid,
  width = 14,
  height = 10,
  bg = "transparent",
  dpi = 300
)
message("Saved plot: ", plot_path)


# ---------------------------------------------------------------------------- #
# 12. Save session objects needed by 08_run_hcrs_code.R ####
# ---------------------------------------------------------------------------- #
save.image(file.path(bftarget_dir, "06_run_btarget_ftarget.RData"))
