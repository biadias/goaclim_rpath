# ---------------------------------------------------------------------------- #
# AUTHOR: Bia Dias
# AFFILIATIONS: CICOES University of Washington
# E-MAIL OF CORRESPONDENCE AUTHOR: bia.dias@noaa.gov
# DATE: 08 December 2026
#
# code/09_summarize_catch_oy.R
# Purpose: Summarize projected catch from 08_run_hcrs_code.R:
# NEEDS ATTENTION AND EDITS. 
# This is a placeholder code. After I ran the HCRS I can use this better. 
#   1) total catch across all groups, by HCR and year
#   2) species proportions of total catch over the projection
#   3) comparison to the GOA OY (needs model area and OY, see settings)
#   4) Fopt vs Tier3 reference points: catch comparison
# Input:   data/bftarget/hcr_sim_output_wide_{Fopt,Tier3}_<date>.csv, written by
#          08_run_hcrs_code.R (means over 100 seeds; HCR0, HCR1a, HCR1b)
# Output:  results/catch_summary_*.csv and results/catch_summary_*.png
#          (all tables carry a RefSet column: Fopt or Tier3)
# ---------------------------------------------------------------------------- #

library(tidyverse)

# ---------------------------------------------------------------------------- #
# 1. Settings ####
# ---------------------------------------------------------------------------- #

wide_files <- c(
  Fopt  = "data/bftarget/hcr_sim_output_wide_Fopt_20261221.csv",
  Tier3 = "data/bftarget/hcr_sim_output_wide_Tier3_20261221.csv"
)
out_dir   <- "results"

# Needed to convert model catch (t/km2) to tonnes and compare with the OY.
# Leave NA to skip the OY comparison.
model_area_km2 <- 234769   # area of the model domain (km2)
#FLAG ####
oy_t           <- NA_real_   # OY in tonnes for the same domain as the model! i don't know that yet

# Groups that are not catch of living species
non_catch_cols <- c("Outside", "discards", "offal", "detritus")

# Reference period for "current" catch, and periods for the proportion table
ref_years <- 2016:2020
periods <- list("2021-2040" = 2021:2040,
                "2041-2070" = 2041:2070,
                "2071-2099" = 2071:2099)

# Species shown individually in the proportion plot; the rest go to "other"
n_top <- 10

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---------------------------------------------------------------------------- #
# 2. Load catch ####
# ---------------------------------------------------------------------------- #

# Both reference-point sets stacked, identified by RefSet
wide <- wide_files |>
  imap(\(f, ref) read.csv(f, check.names = FALSE) |> mutate(RefSet = ref)) |>
  list_rbind()

id_cols    <- c("Year", "SSP", "HCR", "RefSet")
hcr_levels <- unique(wide$HCR)

catch_long <- wide |>
  filter(Metric == "Catch") |>
  select(-Metric, -any_of(non_catch_cols)) |>
  pivot_longer(-all_of(id_cols), names_to = "Species", values_to = "Catch") |>
  mutate(Catch  = replace_na(Catch, 0),
         HCR    = factor(HCR, levels = hcr_levels),
         RefSet = factor(RefSet, levels = names(wide_files)))

# ---------------------------------------------------------------------------- #
# 3. Total catch by year ####
# ---------------------------------------------------------------------------- #

total_catch <- catch_long |>
  summarise(Total_t_km2 = sum(Catch), .by = c(RefSet, SSP, HCR, Year)) |>
  mutate(
    Total_t = Total_t_km2 * model_area_km2,
    OY_t    = oy_t,
    Pct_OY  = 100 * Total_t / oy_t
  )

ref_catch <- total_catch |>
  filter(Year %in% ref_years) |>
  summarise(Ref_t_km2 = mean(Total_t_km2), .by = c(RefSet, SSP, HCR))

write.csv(total_catch, file.path(out_dir, "catch_summary_total_by_year.csv"),
          row.names = FALSE)

# Reference-period catch is identical across HCRs (same hindcast), so one line per panel
ggplot(total_catch, aes(Year, Total_t_km2, color = HCR)) +
  geom_hline(data = ref_catch |> summarise(Ref_t_km2 = mean(Ref_t_km2), .by = c(RefSet, SSP)),
             aes(yintercept = Ref_t_km2), linetype = "dotted") +
  geom_line() +
  facet_grid(SSP ~ RefSet) +
  labs(y = "Total catch, all groups (t/km2/yr)",
       caption = paste0("Dotted line: mean ", min(ref_years), "-", max(ref_years)))
ggsave(file.path(out_dir, "catch_summary_total.png"), width = 10, height = 9, dpi = 200)

# ---------------------------------------------------------------------------- #
# 4. Species proportions of total catch ####
# ---------------------------------------------------------------------------- #

proj_catch <- catch_long |> filter(Year >= 2021)

top_sp <- proj_catch |>
  summarise(Catch = sum(Catch), .by = Species) |>
  slice_max(Catch, n = n_top) |>
  pull(Species)

prop_year <- proj_catch |>
  mutate(Group = if_else(Species %in% top_sp, Species, "other")) |>
  summarise(Catch = sum(Catch), .by = c(RefSet, SSP, HCR, Year, Group)) |>
  mutate(Prop = Catch / sum(Catch), .by = c(RefSet, SSP, HCR, Year))

write.csv(prop_year, file.path(out_dir, "catch_summary_proportion_by_year.csv"),
          row.names = FALSE)

# One figure per SSP: rows = RefSet, columns = HCR
for (s in unique(prop_year$SSP)) {
  ggplot(filter(prop_year, SSP == s), aes(Year, Prop, fill = Group)) +
    geom_area() +
    facet_grid(RefSet ~ HCR) +
    labs(y = "Proportion of total catch", fill = NULL, title = paste("SSP:", s))
  ggsave(file.path(out_dir, paste0("catch_summary_proportion_ssp", s, ".png")),
         width = 12, height = 7, dpi = 200)
}

# Proportions by period, all species (reference period included)
period_tbl <- c(list(reference = ref_years), periods) |>
  imap(\(yrs, nm) {
    catch_long |>
      filter(Year %in% yrs) |>
      summarise(Catch = mean(Catch), .by = c(RefSet, SSP, HCR, Species)) |>
      mutate(Period = nm, Prop = Catch / sum(Catch), .by = c(RefSet, SSP, HCR))
  }) |>
  list_rbind() |>
  arrange(RefSet, SSP, HCR, Period, desc(Prop))

write.csv(period_tbl, file.path(out_dir, "catch_summary_proportion_by_period.csv"),
          row.names = FALSE)

# ---------------------------------------------------------------------------- #
# 5. Comparison to OY ####
# ---------------------------------------------------------------------------- #

if (!is.na(model_area_km2) && !is.na(oy_t)) {
  oy_tbl <- total_catch |>
    filter(Year >= 2021) |>
    summarise(Mean_t = mean(Total_t), Mean_pct_OY = mean(Pct_OY),
              Max_pct_OY = max(Pct_OY), .by = c(RefSet, SSP, HCR))
  write.csv(oy_tbl, file.path(out_dir, "catch_summary_vs_OY.csv"), row.names = FALSE)
  print(oy_tbl)

  ggplot(total_catch, aes(Year, Pct_OY, color = HCR)) +
    geom_hline(yintercept = 100, linetype = "dashed") +
    geom_line() +
    facet_grid(SSP ~ RefSet) +
    labs(y = "Total catch as % of OY")
  ggsave(file.path(out_dir, "catch_summary_vs_OY.png"), width = 10, height = 9, dpi = 200)
} else {
  message("model_area_km2 and/or oy_t not set: OY comparison skipped.")
}

# ---------------------------------------------------------------------------- #
# 5b. Fopt vs Tier3 catch comparison ####
# ---------------------------------------------------------------------------- #

# Total catch difference (Tier3 - Fopt) by year; same SSP, HCR and year
catch_diff <- total_catch |>
  select(RefSet, SSP, HCR, Year, Total_t_km2) |>
  pivot_wider(names_from = RefSet, values_from = Total_t_km2) |>
  mutate(Diff_t_km2 = Tier3 - Fopt,
         Pct_diff   = if_else(Fopt > 0, 100 * Diff_t_km2 / Fopt, NA_real_))

write.csv(catch_diff, file.path(out_dir, "catch_summary_fopt_vs_tier3_total.csv"),
          row.names = FALSE)

ggplot(total_catch, aes(Year, Total_t_km2, color = RefSet)) +
  geom_line() +
  facet_grid(SSP ~ HCR) +
  labs(y = "Total catch, all groups (t/km2/yr)", color = "Reference points")
ggsave(file.path(out_dir, "catch_summary_fopt_vs_tier3_total.png"),
       width = 11, height = 9, dpi = 200)

# Species-level: mean catch by period, Tier3 vs Fopt
species_diff <- c(list(reference = ref_years), periods) |>
  imap(\(yrs, nm) {
    catch_long |>
      filter(Year %in% yrs) |>
      summarise(Catch = mean(Catch), .by = c(RefSet, SSP, HCR, Species)) |>
      mutate(Period = nm)
  }) |>
  list_rbind() |>
  pivot_wider(names_from = RefSet, values_from = Catch) |>
  mutate(Diff_t_km2 = Tier3 - Fopt,
         Ratio      = if_else(Fopt > 0, Tier3 / Fopt, NA_real_))

write.csv(species_diff, file.path(out_dir, "catch_summary_fopt_vs_tier3_species.csv"),
          row.names = FALSE)

# Top species, mean catch in the last period, by RefSet
last_period <- names(periods)[length(periods)]

species_diff |>
  filter(Period == last_period, Species %in% top_sp) |>
  pivot_longer(c(Fopt, Tier3), names_to = "RefSet", values_to = "Catch") |>
  ggplot(aes(Species, Catch, fill = RefSet)) +
  geom_col(position = "dodge") +
  facet_grid(SSP ~ HCR) +
  labs(y = paste0("Mean catch ", last_period, " (t/km2/yr)"), x = NULL,
       fill = "Reference points") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(out_dir, "catch_summary_fopt_vs_tier3_species.png"),
       width = 13, height = 10, dpi = 200)

# ---------------------------------------------------------------------------- #
# 5c. Fopt vs Tier3 catch with seed uncertainty ####
# ---------------------------------------------------------------------------- #
# Uses the per-species seed summary (mean, se, 95% CI over 100 seeds) from
# 08_run_hcrs_code.R. Total catch is not done here: the CI of a sum needs the
# seed-level values (the .rds files), not the per-species summaries.

summary_file <- "data/bftarget/hcr0_1a_1b_100seeds_fopt_vs_tier3_summary.csv"

catch_unc <- read.csv(summary_file) |>
  filter(Metric == "Catch", Species %in% top_sp) |>
  mutate(HCR    = factor(HCR, levels = hcr_levels),
         RefSet = factor(RefSet, levels = names(wide_files)))

# Mean catch with 95% CI over seeds, top species, HCR1b (Fopt vs Tier3)
catch_unc |>
  filter(HCR == "HCR1b", Year >= 2021) |>
  ggplot(aes(Year, mean_val, color = RefSet, fill = RefSet)) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.2, color = NA) +
  geom_line() +
  facet_grid(Species ~ SSP, scales = "free_y") +
  labs(y = "Catch (t/km2/yr), mean and 95% CI over seeds",
       color = "Reference points", fill = "Reference points", title = "HCR1b")
ggsave(file.path(out_dir, "catch_summary_fopt_vs_tier3_species_ci.png"),
       width = 13, height = 18, dpi = 200)

# Difference Tier3 - Fopt by species and year. Seeds are paired (same seeds
# in both sets), but the pairing is not in the summary, so the SE of the
# difference below assumes independence. That is conservative if the two sets
# are positively correlated across seeds.
catch_diff_ci <- catch_unc |>
  select(SSP, HCR, Year, Species, RefSet, n_seeds, mean_val, se_val) |>
  pivot_wider(names_from = RefSet, values_from = c(mean_val, se_val)) |>
  mutate(
    Diff    = mean_val_Tier3 - mean_val_Fopt,
    Diff_se = sqrt(se_val_Tier3^2 + se_val_Fopt^2),
    Diff_ci_low  = Diff - qt(0.975, 2 * (n_seeds - 1)) * Diff_se,
    Diff_ci_high = Diff + qt(0.975, 2 * (n_seeds - 1)) * Diff_se
  )

write.csv(catch_diff_ci, file.path(out_dir, "catch_summary_fopt_vs_tier3_species_ci.csv"),
          row.names = FALSE)

catch_diff_ci |>
  filter(HCR == "HCR1b", Year >= 2021) |>
  ggplot(aes(Year, Diff)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = Diff_ci_low, ymax = Diff_ci_high, fill = SSP), alpha = 0.2) +
  geom_line(aes(color = SSP)) +
  facet_wrap(~Species, scales = "free_y", ncol = 2) +
  labs(y = "Catch difference, Tier3 - Fopt (t/km2/yr), approx. 95% CI", title = "HCR1b")
ggsave(file.path(out_dir, "catch_summary_fopt_vs_tier3_diff_ci.png"),
       width = 11, height = 12, dpi = 200)

# ---------------------------------------------------------------------------- #
# 6. Biomass and SSB trajectories: system restructuring ####
# ---------------------------------------------------------------------------- #

# Species shown in trajectory plots (managed groups in 06_run_btarget_ftarget_v1.R)
focus_sp <- c(
  "walleye_pollock_adult", "pacific_cod_adult", "arrowtooth_flounder_adult",
  "flathead_sole_adult", "deep_water_flatfish", "sablefish_adult",
  "shallow_water_flatfish", "rex_sole_adult", "pacific_ocean_perch_adult",
  "slope_rockfish", "demersal_shelf_rockfish", "pelagic_shelf_rockfish",
  "atka_mackerel", "big_skate", "longnose_skate", "other_skates", "thornyheads"
)

read_metric <- function(metric) {
  wide |>
    filter(Metric == metric) |>
    select(-Metric, -any_of(non_catch_cols)) |>
    pivot_longer(-all_of(id_cols), names_to = "Species", values_to = "Value") |>
    filter(!is.na(Value)) |>
    mutate(HCR    = factor(HCR, levels = hcr_levels),
           RefSet = factor(RefSet, levels = names(wide_files)))
}

bio_long <- read_metric("Total_Biomass")
ssb_long <- read_metric("SSB")

# Trajectories: one figure per RefSet; SSPs distinguished by linetype
for (ref in names(wide_files)) {
  ggplot(filter(bio_long, RefSet == ref, Species %in% focus_sp),
         aes(Year, Value, color = HCR, linetype = SSP)) +
    geom_line() +
    facet_wrap(~Species, scales = "free_y", ncol = 4) +
    labs(y = "Total biomass (t/km2)", title = ref)
  ggsave(file.path(out_dir, paste0("biomass_summary_total_biomass_", ref, ".png")),
         width = 14, height = 11, dpi = 200)

  ggplot(filter(ssb_long, RefSet == ref),
         aes(Year, Value, color = HCR, linetype = SSP)) +
    geom_line() +
    facet_wrap(~Species, scales = "free_y", ncol = 3) +
    labs(y = "SSB (t/km2)", title = ref)
  ggsave(file.path(out_dir, paste0("biomass_summary_ssb_", ref, ".png")),
         width = 12, height = 8, dpi = 200)
}

# Change relative to the reference period, by HCR
change_period <- c(2071:2099)

rel_change <- bind_rows(Total_Biomass = bio_long, SSB = ssb_long, .id = "Metric") |>
  summarise(
    Ref    = mean(Value[Year %in% ref_years]),
    Future = mean(Value[Year %in% change_period]),
    .by = c(Metric, RefSet, SSP, HCR, Species)
  ) |>
  mutate(Ratio = Future / Ref)

write.csv(rel_change, file.path(out_dir, "biomass_summary_relative_change.csv"),
          row.names = FALSE)

# Heatmap of total-biomass change for all living groups, ordered by HCR1b
# (Fopt, first SSP in the data); one panel per RefSet x SSP
ord <- rel_change |>
  filter(Metric == "Total_Biomass", HCR == "HCR1b",
         RefSet == "Fopt", SSP == unique(SSP)[1]) |>
  arrange(Ratio) |>
  pull(Species)

rel_change |>
  filter(Metric == "Total_Biomass", Ref > 0) |>
  mutate(Species = factor(Species, levels = ord),
         log2_ratio = pmax(pmin(log2(Ratio), 2), -2)) |>
  ggplot(aes(HCR, Species, fill = log2_ratio)) +
  geom_tile() +
  facet_grid(RefSet ~ SSP) +
  scale_fill_gradient2(limits = c(-2, 2)) +
  labs(fill = "log2(biomass\n2071-2099 /\n2016-2020)\n(capped at +/-2)")
ggsave(file.path(out_dir, "biomass_summary_relative_change.png"),
       width = 14, height = 16, dpi = 200)

# Biomass composition: share of total fish-and-invertebrate biomass
# held by managed groups vs everything else
comp <- bio_long |>
  filter(!Species %in% non_catch_cols) |>
  mutate(Group = if_else(Species %in% focus_sp, "managed", "other")) |>
  summarise(Value = sum(Value), .by = c(RefSet, SSP, HCR, Year, Group)) |>
  mutate(Share = Value / sum(Value), .by = c(RefSet, SSP, HCR, Year))

write.csv(comp, file.path(out_dir, "biomass_summary_managed_share.csv"), row.names = FALSE)

filter(comp, Group == "managed") |>
  ggplot(aes(Year, Share, color = HCR, linetype = SSP)) +
  geom_line() +
  facet_wrap(~RefSet) +
  labs(y = "Managed groups, share of total living biomass")
ggsave(file.path(out_dir, "biomass_summary_managed_share.png"),
       width = 11, height = 5, dpi = 200)
