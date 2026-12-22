# ---------------------------------------------------------------------------- #
# AUTHOR: Bia Dias
# AFFILIATIONS: CICOES University of Washington
# E-MAIL OF CORRESPONDENCE AUTHOR: bia.dias@noaa.gov
# DATE: 21 December 2026
#
#
# code/12_check_F_vectors_B40.R
# Purpose: Contrast the two Ftarget methodologies from 06_run_btarget_ftarget_v1.R
#   - Fopt  : optim() over all managed species simultaneously
#   - Tier3 : optimize() one species at a time (others held at F_meanlast)
# by running each F40 vector with ALL managed species fished simultaneously
# (as in the HCR runs) and reporting end-of-century B/B40 per species.
#
# Scenarios:
#   StatusQuo   : all species at F_meanlast (2016-2020 mean)
#   Fopt        : Fopt F40 vector, all species at once
#   Tier3       : Tier3 F40_ABC vector, all species at once
#   Tier3_alone : Tier3 F for ONE species, others at F_meanlast. This reproduces
#                 the conditions the Tier3 search used, so B/B40 should be ~1
#                 (validation of this script and of the saved F values).
#
# Setup matches 06 (persist, buf = TRUE, bioen_sp, deterministic AB run).
# B/B40: SSB / B40_SSB for ssb_stocks, total biomass / B40 for the others.
# Output:  results/check_F_vectors_B40.csv / .png
# THIS is the code for Dias et al. Managing for the ecosystem vs managing for the market. 
# ---------------------------------------------------------------------------- #

library(tidyverse)
source("code/01_load_best_model.R")
source("code/Function_F_clim_sim_scene.R")

bftarget_dir <- "data/bftarget"
out_dir      <- "results"

managed_sp_list <- c(
  "walleye_pollock_adult", "pacific_cod_adult", "arrowtooth_flounder_adult",
  "flathead_sole_adult", "deep_water_flatfish", "sablefish_adult",
  "shallow_water_flatfish", "rex_sole_adult", "pacific_ocean_perch_adult",
  "slope_rockfish", "demersal_shelf_rockfish", "pelagic_shelf_rockfish",
  "atka_mackerel", "big_skate", "longnose_skate", "other_skates", "thornyheads"
)
ref_yrs   <- 2016:2020
hind_rows <- seq_along(hind_years)
proj_rows <- (length(hind_years) + 1):length(all_years)

# End-of-century (last 60 months) mean biomass / SSB, as in 06
end_cent_biomass <- function(rsim) {
  b <- rsim$out_Biomass[, -1, drop = FALSE]
  colMeans(b[(nrow(b) - 59):nrow(b), , drop = FALSE])
}
end_cent_SSB <- function(rsim) {
  s <- rsim$out_SSB
  colMeans(s[(nrow(s) - 59):nrow(s), , drop = FALSE])
}

# ---------------------------------------------------------------------------- #
# 1. Inputs ####
# ---------------------------------------------------------------------------- #

target_bio <- read.csv(file.path(bftarget_dir, "B_SSB_target_WGOA_nosablepersist.csv"),
                       row.names = 1)
Fopt_tab  <- read.csv(file.path(bftarget_dir, "Fopt_target_WGOA_persist_nosablessb.csv"),
                      row.names = 1)
Tier3_tab <- read.csv(file.path(bftarget_dir, "F_Tier3_WGOA_persist_v2_nosablessb.csv"),
                      row.names = 1)

F_fopt  <- setNames(Fopt_tab[managed_sp_list, "F40"],       managed_sp_list)
F_tier3 <- setNames(Tier3_tab[managed_sp_list, "F40_ABC"], managed_sp_list)

# ---------------------------------------------------------------------------- #
# 2. Scene and F_meanlast (same as 06, section 2) ####
# ---------------------------------------------------------------------------- #

make_scene <- function(buf) {
  F_clim_sim_scene(
    scene = scene_bioen_best, ssp = "persist", cons = TRUE, resp = TRUE,
    buf = buf, pcod_rec = TRUE, pcod_rec_method = "cauchy",
    bioen_sp = bioen_sp, tdc_hind = tdc_hind, tdr_hind = tdr_hind,
    managed_sp = managed_sp_list, f_equil = F_equil, f_zero = F_zero,
    f_scenario = "mean", f_ref_yrs = ref_yrs, climate_dir = "data/climate/",
    hind_yrs = hind_years, proj_yrs = 2021:2099, hind_data_start_yr = 1991,
    climate_data_start_yr = 1980, verbose = FALSE
  )
}

scene_hind <- make_scene(buf = FALSE)
run_hind   <- rsim.run(scene_hind, method = "AB", years = all_years)

ssb_stocks <- setdiff(intersect(scene_hind$stanzas$Oldest, managed_sp_list),
                      "sablefish_adult")

frate_cols <- colnames(scene_hind$fishing$ForcedFRate)
ref5_rows  <- match(ref_yrs, hind_years)
F_ref5     <- run_hind$annual_Catch[ref5_rows, frate_cols] /
  run_hind$annual_Biomass[ref5_rows, frate_cols]
F_ref5[!is.finite(F_ref5)] <- NA
F_meanlast <- colMeans(F_ref5, na.rm = TRUE)
F_meanlast[is.nan(F_meanlast)] <- 0

# Projection scene (buf = TRUE as in the optimizations), baseline F = F_meanlast
scene_base <- make_scene(buf = TRUE)
equil_cols   <- intersect(frate_cols, names(F_equil))
managed_cols <- intersect(frate_cols, managed_sp_list)
scene_base$fishing$ForcedFRate[proj_rows, equil_cols] <-
  matrix(F_meanlast[equil_cols], nrow = length(proj_rows),
         ncol = length(equil_cols), byrow = TRUE)
scene_base$fishing$ForcedFRate[proj_rows, managed_cols] <-
  matrix(F_meanlast[managed_cols], nrow = length(proj_rows),
         ncol = length(managed_cols), byrow = TRUE)

# ---------------------------------------------------------------------------- #
# 3. Run scenarios ####
# ---------------------------------------------------------------------------- #

# Targets: SSB reference for ssb_stocks, total biomass reference for the rest
B40 <- setNames(target_bio[managed_sp_list, "B40"], managed_sp_list)
B40[ssb_stocks] <- target_bio[ssb_stocks, "B40_SSB"]

run_F <- function(F_vec) {
  sc <- scene_base
  sc$fishing$ForcedFRate[proj_rows, names(F_vec)] <-
    matrix(F_vec, nrow = length(proj_rows), ncol = length(F_vec), byrow = TRUE)
  run <- rsim.run(sc, method = "AB", years = all_years)
  b <- end_cent_biomass(run)[managed_sp_list]
  b[ssb_stocks] <- end_cent_SSB(run)[ssb_stocks]
  b
}

res <- list(
  StatusQuo = run_F(F_meanlast[managed_sp_list]),
  Fopt      = run_F(F_fopt),
  Tier3     = run_F(F_tier3)
)

# Tier3 conditions: one species at its Tier3 F, everything else at F_meanlast
res$Tier3_alone <- map_dbl(managed_sp_list, \(sp) {
  F_vec <- F_meanlast[managed_sp_list]
  F_vec[sp] <- F_tier3[sp]
  run_F(F_vec)[sp]
}) |> setNames(managed_sp_list)

# ---------------------------------------------------------------------------- #
# 4. Summarize ####
# ---------------------------------------------------------------------------- #

F_used <- list(StatusQuo = F_meanlast[managed_sp_list], Fopt = F_fopt,
               Tier3 = F_tier3, Tier3_alone = F_tier3)

check <- purr::imap(res, \(b, scen) { #function that iterates over a vector or list while passing both each element's value and its name (or numeric index) to a function
  tibble(Scenario = scen, Species = managed_sp_list,
         Metric   = if_else(managed_sp_list %in% ssb_stocks, "SSB", "Total_Biomass"),
         F        = unname(F_used[[scen]]),
         B_end    = unname(b), B40 = unname(B40),
         B_over_B40 = B_end / B40)
}) |>
  list_rbind() |>
  mutate(Scenario = factor(Scenario, levels = c("StatusQuo", "Fopt", "Tier3", "Tier3_alone")))

write.csv(check, file.path(out_dir, "check_F_vectors_B40.csv"), row.names = FALSE)

# Objective used by the Fopt optimizer (sum of squared relative deviations)
check |>
  summarise(Objective = sum(((B_end - B40) / B40)^2),
            Mean_abs_dev = mean(abs(B_over_B40 - 1)),
            n_below_0.8 = sum(B_over_B40 < 0.8), n_above_1.2 = sum(B_over_B40 > 1.2),
            .by = Scenario) |>
  print()

check |>
  select(Species, Scenario, F, B_over_B40) |>
  pivot_wider(names_from = Scenario, values_from = c(F, B_over_B40)) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  print(n = Inf, width = Inf)

species_order <- check |> filter(Scenario == "Tier3") |> arrange(B_over_B40) |> pull(Species)

ggplot(mutate(check, Species = factor(Species, levels = species_order)),
       aes(B_over_B40, Species, color = Scenario, shape = Scenario)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_point(size = 2.5) +
  labs(x = "End-of-century B / B40 (all managed species fished simultaneously)", y = NULL)
ggsave(file.path(out_dir, "check_F_vectors_B40.png"), width = 9, height = 7, dpi = 200)
