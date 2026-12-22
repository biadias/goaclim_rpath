# ---------------------------------------------------------------------------- #
# code/11_test_salmon_shark_link.R
# Purpose: Test whether the salmon shark response drives the divergence of
# Pacific halibut under SSP 126 / 245 with primary production forcing (buf = TRUE).
# Salmon shark biomass is forced (ForcedBio) to its persist trajectory for the
# same seed, then halibut is compared with the unforced SSP run.
# Needs the objects loaded by 08b_run_hcrs_replicates.R (run it first, or source
# its setup). Output: data/bftarget/shark_link_test_long.csv
# ---------------------------------------------------------------------------- #

library(tidyverse)

shark   <- "salmon_shark"
test_ssps <- c("126", "245")
seeds_t <- c(4817, 2391, 7260, 913, 5548)
proj_months <- (length(hind_years) * 12 + 1):(length(all_years) * 12)

mk_scene <- function(ssp) {
  F_clim_sim_scene(
    scene = scene_bioen_best, ssp = ssp, cons = TRUE, resp = TRUE, buf = TRUE,
    pcod_rec = TRUE, pcod_rec_method = "cauchy",
    bioen_sp = bioen_sp_noceph, tdc_hind = tdc_hind, tdr_hind = tdr_hind,
    managed_sp = managed_sp_list, f_equil = F_equil, f_zero = F_zero,
    f_scenario = "mean", f_ref_yrs = 2016:2020, climate_dir = "data/climate/",
    hind_yrs = hind_years, proj_yrs = 2021:2099,
    hind_data_start_yr = 1991, climate_data_start_yr = 1980, verbose = FALSE
  )
}

run_hcr1 <- function(scene, seed) {
  invisible(capture.output(
    sim <- a3_hcr_clim_sim(ssps = "x", scene = scene, target_F = F_meanlast,
                           target_B = target_bio, cap = FALSE, hcr = "1b", seed = seed)
  ))
  sim$sim_out
}

annual <- function(o, sp, label, ssp, seed) {
  tibble(Year = as.numeric(rownames(o$annual_Biomass)),
         Biomass = o$annual_Biomass[, sp], Species = sp) |>
    mutate(Run = label, SSP = ssp, Seed = seed)
}

persist_scene <- mk_scene("persist")
ssp_scenes <- setNames(lapply(test_ssps, mk_scene), test_ssps)
out <- list()

for (seed in seeds_t) {
  message("seed ", seed)
  o_p <- run_hcr1(persist_scene, seed)
  # monthly shark biomass in the projection (out_Biomass is indexed by month)
  shark_traj <- o_p$out_Biomass[proj_months, shark]
  out[[length(out) + 1]] <- bind_rows(annual(o_p, "pacific_halibut_adult", "persist", "persist", seed),
                                      annual(o_p, shark, "persist", "persist", seed))
  
  for (ssp in test_ssps) {
    o_u <- run_hcr1(ssp_scenes[[ssp]], seed)
    sc_f <- ssp_scenes[[ssp]]
    sc_f$forcing$ForcedBio[proj_months, shark] <- shark_traj
    o_f <- run_hcr1(sc_f, seed)
    for (sp in c("pacific_halibut_adult", shark)) {
      out[[length(out) + 1]] <- annual(o_u, sp, "unforced", ssp, seed)
      out[[length(out) + 1]] <- annual(o_f, sp, "shark_forced_to_persist", ssp, seed)
    }
  }
}

shark_test <- bind_rows(out)
write.csv(shark_test, "data/bftarget/shark_link_test_long.csv", row.names = FALSE)
