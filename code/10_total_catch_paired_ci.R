# ---------------------------------------------------------------------------- #
# AUTHOR: Bia Dias
# AFFILIATIONS: CICOES University of Washington
# E-MAIL OF CORRESPONDENCE AUTHOR: bia.dias@noaa.gov
# DATE: 21 December 2026
#
# code/10_total_catch_paired_ci.R
# Purpose: Total catch (all living groups) by seed, and the paired
#   Tier3 - Fopt difference with a 95% CI over seeds.
# Input:   results/sim_{fopt,tier3}_ssp<ssp>.rds from 08_run_hcrs_code.R
#          (~870 MB each; read one at a time) 
#          NOTE: I am not savinf RDS on github due to the size of the files.
# Output:  data/bftarget/total_catch_by_seed.csv (seed-level totals, t/km2/yr)
#          results/catch_summary_fopt_vs_tier3_total_paired_ci.csv / .png
# ---------------------------------------------------------------------------- #

library(tidyverse)

ssps           <- c("persist", "126", "245", "585")
ref_sets       <- c(Fopt = "fopt", Tier3 = "tier3")
non_catch_cols <- c("Outside", "discards", "offal", "detritus")  # as in script 09
out_dir        <- "results"
seed_file      <- "data/bftarget/total_catch_by_seed.csv"

# ---------------------------------------------------------------------------- #
# 1. Seed-level total catch ####
# Here I have some temporal autocorrelation, I need to figure out how to fix that
# ---------------------------------------------------------------------------- #

if (!file.exists(seed_file)) {
  seed_totals <- list()
  for (ref in names(ref_sets)) {
    for (ssp in ssps) {
      f <- sprintf("results/sim_%s_ssp%s.rds", ref_sets[[ref]], ssp)
      message("Reading ", f)
      x <- readRDS(f)
      
      seed_totals[[paste(ref, ssp)]] <- imap(x, \(seed_list, hcr) {
        # one row per seed x year
        map(seq_along(seed_list), \(i) {
          m <- seed_list[[i]]$sim_out$annual_Catch
          m <- m[, setdiff(colnames(m), non_catch_cols), drop = FALSE]
          tibble(Seed = i, Year = as.numeric(rownames(m)),
                 Total_t_km2 = rowSums(m, na.rm = TRUE))
        }) |>
          list_rbind() |>
          mutate(RefSet = ref, SSP = ssp, HCR = hcr, .before = 1)
      }) |>
        list_rbind()
      
      rm(x); gc(verbose = FALSE)
    }
  }
  seed_totals <- list_rbind(seed_totals)
  write.csv(seed_totals, seed_file, row.names = FALSE)
} else {
  seed_totals <- read.csv(seed_file, colClasses = c(SSP = "character"))
}

# ---------------------------------------------------------------------------- #
# 2. Paired difference and CI over seeds ####
# ---------------------------------------------------------------------------- #

paired <- seed_totals |>
  pivot_wider(names_from = RefSet, values_from = Total_t_km2) |>
  mutate(Diff = Tier3 - Fopt)

diff_ci <- paired |>
  summarise(
    n_seeds   = n(),
    Diff_se   = sd(Diff) / sqrt(n()),
    Fopt      = mean(Fopt),
    Tier3     = mean(Tier3),
    Diff      = mean(Diff),
    .by = c(SSP, HCR, Year)
  ) |>
  mutate(
    Diff_ci_low  = Diff - qt(0.975, n_seeds - 1) * Diff_se,
    Diff_ci_high = Diff + qt(0.975, n_seeds - 1) * Diff_se,
    Pct_diff     = if_else(Fopt > 0, 100 * Diff / Fopt, NA_real_)
  )

write.csv(diff_ci, file.path(out_dir, "catch_summary_fopt_vs_tier3_total_paired_ci.csv"),
          row.names = FALSE)

diff_ci |>
  filter(Year >= 2021) |>
  mutate(SSP = factor(SSP, levels = ssps)) |>
  ggplot(aes(Year, Diff)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = Diff_ci_low, ymax = Diff_ci_high, fill = SSP), alpha = 0.2) +
  geom_line(aes(color = SSP)) +
  facet_wrap(~HCR) +
  labs(y = "Total catch difference, Tier3 - Fopt (t/km2/yr)\nmean and 95% CI, paired over seeds")
ggsave(file.path(out_dir, "catch_summary_fopt_vs_tier3_total_paired_ci.png"),
       width = 11, height = 5, dpi = 200)
