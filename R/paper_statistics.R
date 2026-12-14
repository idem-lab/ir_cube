# Numbers for the paper from the final run's outputs (#69), printed to the
# log and written to outputs/paper_statistics/ (one csv per section, named
# below; not committed).
#
#   Rscript R/paper_statistics.R
#
# Run after R/fit_model.R, R/fig_illustrate_bioassay_variability.R,
# R/two_stage_maps.R, R/validation_metrics.R, R/validation_level.R,
# R/validation_change.R and R/fig_ento_epi_impact.R. Prints and writes:
#   1. the full fit's sampler settings, and its convergence over every element
#      of its draws (the chains kept, as `draws`): rank-normalised Rhat, and
#      bulk and tail ESS (posterior; sampler_settings.csv, convergence.csv);
#   2. the external overdispersion rho per insecticide, with the replicate-pair
#      check of it (R/fig_illustrate_bioassay_variability.R; rho.csv);
#   3. the second-stage hyperparameters per insecticide: the mode, and the
#      posterior mean and 95% interval from the CCD points
#      (fit_hyper_intervals(); hyperparameters.csv);
#   4. cross-validation coverage of the central 50% and 95% predictive
#      intervals and mean PIT, per model and test (outputs/cv_summary.csv;
#      cv_calibration.csv), and the distance and years from each held-out
#      bioassay to its nearest training bioassay, per test (cv_nearest.csv);
#   5. the cross-validation bars as a % of their panel's ceiling
#      (cv_of_ceiling.csv);
#   6. the +-1 SD ranges of estimates of a true mortality of 50%, from
#      bioassays, the nearest training bioassay and the full model
#      (ranges_at_50.csv);
#   7. the population at risk of malaria in Africa in 2025: as Fig. 5 weights
#      its cells (population times PfPR2-10 in 2000), and as a head count of
#      the people living within the limits of transmission
#      (population_at_risk.csv);
#   8. the allocation of Fig. 5's nets: each cell given its more
#      cost-effective net type instead of dual-AI nets everywhere, and the
#      savings spent on nets for the gap to the cap on mean net use, at each
#      delivery cost (outputs/epi_impact/fig5_allocation.csv, from
#      allocation_summary(), R/fig_ento_epi_impact.R; allocation.csv).
# The mechanistic model's parameters are summarised by R/summarise_posterior.R,
# in-sample calibration by R/in_sample_calibration.R, the data (with the
# countries) by R/summarise_data.R, the drivers by R/fig_covariate_effects.R,
# Fig. 1's mortality by R/fig_temporal_preds_data.R, and single pairs against
# no change by R/validation_change.R.

suppressMessages({
  library(greta)
  library(dplyr)
  library(tidyr)
  library(posterior)
  library(terra)
})
# ir_map_files(); fit_hyper_intervals()
source("R/functions.R")
source("R/two_stage_correction.R")
options(width = 200)

# a section's table, written to outputs/paper_statistics/<name>.csv
numbers_dir <- "outputs/paper_statistics"
dir.create(numbers_dir, showWarnings = FALSE)
save_numbers <- function(table, name) {
  write.csv(table, file.path(numbers_dir, paste0(name, ".csv")),
            row.names = FALSE)
  invisible(table)
}

# 1. sampler and convergence -----------------------------------------------------

fit <- new.env()
load("temporary/fitted_model.RData", envir = fit)
cat("1. full fit: sampler settings (dynamical_mcmc_settings())\n")
str(fit$settings)
save_numbers(tibble(setting = names(fit$settings),
                    value = vapply(fit$settings, function(x) {
                      paste(deparse(x), collapse = " ")
                    }, "")),
             "sampler_settings")
draws_array <- as_draws_array(coda::as.mcmc.list(
  lapply(fit$draws, function(x) coda::mcmc(as.matrix(x)))))
convergence <- summarise_draws(draws_array, rhat, ess_bulk, ess_tail)
worst <- save_numbers(tibble(
  chains_kept = length(fit$draws),
  chains_run = nrow(fit$chain_check$chains),
  elements = nrow(convergence),
  log_density_rhat = fit$chain_check$lp_rhat,
  max_rhat = max(convergence$rhat),
  max_rhat_element = convergence$variable[which.max(convergence$rhat)],
  min_ess_bulk = min(convergence$ess_bulk),
  min_ess_bulk_element = convergence$variable[which.min(convergence$ess_bulk)],
  min_ess_tail = min(convergence$ess_tail),
  min_ess_tail_element = convergence$variable[which.min(convergence$ess_tail)]),
  "convergence")
cat(with(worst, sprintf(paste("chains kept %i of %i; %i elements; log density",
                              "Rhat %.3f; max Rhat %.3f (%s); min bulk ESS",
                              "%.0f (%s); min tail ESS %.0f (%s)\n"),
                        chains_kept, chains_run, elements, log_density_rhat,
                        max_rhat, max_rhat_element, min_ess_bulk,
                        min_ess_bulk_element, min_ess_tail,
                        min_ess_tail_element)))
rm(fit, draws_array)
invisible(gc())


# 2. rho -----------------------------------------------------------------------------

cat("\n2. external overdispersion rho per insecticide (posterior mean and 95%",
    "interval), and its replicate-pair check (ratio of the pair-based noise",
    "to rho's, with its 95% interval)\n")
rho <- read.csv("outputs/bioassay_rho_hierarchical.csv")
pairs <- read.csv("outputs/bioassay_rho_pair_check.csv")
rho_table <- rho %>%
  select(insecticide_type, rho, rho_lower, rho_upper, n_assays, worst_rhat) %>%
  left_join(select(pairs, insecticide_type, pair_assays = assays,
                   ratio, ratio_lower = lower, ratio_upper = upper),
            by = "insecticide_type")
save_numbers(rho_table, "rho")
print(rho_table %>% mutate(across(where(is.double), ~ signif(.x, 3))))


# 3. second-stage hyperparameters ------------------------------------------------

types <- read.csv("outputs/two_stage/maps/hyperparameters.csv")$insecticide_type
hyper <- bind_rows(lapply(types, function(type) {
  fit <- readRDS(file.path("outputs/two_stage/maps", type, "fit.rds"))
  mutate(fit_hyper_intervals(fit), insecticide_type = type,
         .before = everything())
}))
cat("\n3. second-stage hyperparameters (ranges in km; phi the AR(1)",
    "coefficient of xi's increments)\n")
save_numbers(hyper, "hyperparameters")
print(hyper %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf)


# 4. cross-validation calibration ------------------------------------------------

cat("\n4. cross-validation: coverage of the central 50% and 95% predictive",
    "intervals, and mean PIT, per model and test\n")
cv_calibration <- read.csv("outputs/cv_summary.csv") %>%
  select(experiment, model, n, coverage_50, coverage_95, mean_pit) %>%
  arrange(experiment, model)
save_numbers(cv_calibration, "cv_calibration")
print(cv_calibration %>% mutate(across(where(is.double), ~ signif(.x, 3))))

# the distance and years from each held-out bioassay to its nearest training
# bioassay (filled on the nearest-neighbour model's rows, one per held-out
# bioassay)
cv_nearest <- read.csv("outputs/cv_scores.csv") %>%
  filter(!is.na(nearest_km)) %>%
  mutate(year_gap = year - nearest_year) %>%
  group_by(experiment) %>%
  summarise(n = n(),
            median_km = median(nearest_km),
            km_lower_quartile = quantile(nearest_km, 0.25),
            km_upper_quartile = quantile(nearest_km, 0.75),
            median_year_gap = median(year_gap),
            year_gap_lower_quartile = quantile(year_gap, 0.25),
            year_gap_upper_quartile = quantile(year_gap, 0.75),
            .groups = "drop")
save_numbers(cv_nearest, "cv_nearest")
cat("\n   distance (km) and years from each held-out bioassay to its nearest",
    "training bioassay, per test: median [interquartile range]\n")
print(cv_nearest %>%
        transmute(experiment, n,
                  km = sprintf("%.0f [%.0f, %.0f]", median_km,
                               km_lower_quartile, km_upper_quartile),
                  years = sprintf("%g [%g, %g]", median_year_gap,
                                  year_gap_lower_quartile,
                                  year_gap_upper_quartile)) %>%
        as.data.frame(),
      row.names = FALSE)


# 5. variance explained as a % of the ceiling ---------------------------------------

# every bar of CV_variance_explained.png (panels A-E) and CV_in_sample_pooled.png
# (level: panel A with the mean of 2 and 3 local bioassays; change: in-sample
# pairs), as a % of its panel's ceiling, each bootstrap replicate's bar over
# that replicate's ceiling (bootstrap_summary(), R/validation_skill.R)
level <- read.csv("outputs/cv_level_skill.csv")
change <- read.csv("outputs/cv_change_skill.csv")
of_ceiling <- bind_rows(
  level %>% mutate(score = "variance explained"),
  change %>% mutate(score = "skill against no change")) %>%
  filter(bar != "ceiling") %>%
  select(score, panel, bar, estimate, lower, upper, of_ceiling,
         of_ceiling_lower, of_ceiling_upper)
save_numbers(of_ceiling, "cv_of_ceiling")
cat("\n5. cross-validation bars as a % of their panel's ceiling (95% bootstrap",
    "interval); score_percent is the bar as plotted\n")
print(of_ceiling %>%
        transmute(score, panel, bar,
                  score_percent = sprintf("%.1f [%.1f, %.1f]", estimate, lower,
                                          upper),
                  ceiling_percent = sprintf("%.1f [%.1f, %.1f]", of_ceiling,
                                            of_ceiling_lower,
                                            of_ceiling_upper)),
      row.names = FALSE)


# 6. ranges at 50% mortality ----------------------------------------------------

# For a population whose true mortality is 50%, the +-1 SD range of an
# estimate from: one bioassay of 100 mosquitoes at the same pixel-year; the
# mean of three; the nearest training bioassay in the interpolation (B) and
# extrapolation (C) tests; and the full model in sample (A, two-stage). A bar
# worth n* bioassays (n*_CV, R/validation_skill.R, from the variance-explained
# scores pooled over insecticides) has error variance that of one bioassay
# over n*, so its SD is sd_1 / sqrt(n*), with sd_1 the beta-binomial SD of one
# bioassay of 100 mosquitoes at 50%: sqrt(0.25 (1 + 99 rho) / 100), at rho-hat
# averaged over panel A's held-out pyrethroid assays. The local bars are worth
# 1 and 3 by construction.
rho_hat <- setNames(rho$rho, rho$insecticide_type)
panel_a_types <- read.csv("outputs/cv_scores.csv") %>%
  filter(experiment == "spatial_interpolation", model == "dynamical",
         insecticide_class == "Pyrethroids") %>%
  pull(insecticide_type)
rho_pooled <- mean(rho_hat[panel_a_types])
sd_1 <- sqrt(0.25 * (1 + 99 * rho_pooled) / 100)
range_rows <- tibble(
  estimate_from = c("one bioassay of 100 mosquitoes",
                    "mean of three such bioassays",
                    "nearest training bioassay, interpolation (B)",
                    "nearest training bioassay, extrapolation (C)",
                    "full model, in sample (A, two-stage)"),
  panel = c(NA, NA, "B", "C", "A"),
  bar = c(NA, NA, "nearest", "nearest", "two_stage"),
  n_star = c(1, 3, NA, NA, NA), n_star_lower = n_star, n_star_upper = n_star) %>%
  rows_update(level %>% select(panel, bar, n_star, n_star_lower, n_star_upper),
              by = c("panel", "bar"), unmatched = "ignore")
median_km <- level %>% distinct(panel, median_km) %>% filter(!is.na(median_km))
range_rows <- range_rows %>%
  left_join(median_km, by = "panel") %>%
  mutate(sd = 100 * sd_1 / sqrt(n_star),
         # more bioassays' worth, a smaller SD
         sd_lower = 100 * sd_1 / sqrt(n_star_upper),
         sd_upper = 100 * sd_1 / sqrt(n_star_lower),
         range_lower = 50 - sd, range_upper = 50 + sd)
save_numbers(mutate(range_rows, rho_pooled = rho_pooled, sd_1 = 100 * sd_1),
             "ranges_at_50")
cat(sprintf(paste("\n6. +-1 SD ranges of estimates of a true mortality of 50%%",
                  "(rho-hat averaged over panel A's pyrethroid assays %.3f;",
                  "one bioassay",
                  "of 100: SD %.1f points); SD in points with its 95%%",
                  "interval\n"), rho_pooled, 100 * sd_1))
print(range_rows %>%
        transmute(estimate_from, median_km = round(median_km),
                  n_star = sprintf("%.2f [%.2f, %.2f]", n_star, n_star_lower,
                                   n_star_upper),
                  sd = sprintf("%.1f [%.1f, %.1f]", sd, sd_lower, sd_upper),
                  range = sprintf("%.1f-%.1f%%", range_lower, range_upper)),
      row.names = FALSE)


# 7. population at risk ------------------------------------------------------------

# the population at risk of malaria in Africa in 2025, at the cells with a
# susceptibility map: as Fig. 5 weights its cells (R/fig_ento_epi_impact.R,
# compute_epi_draws()), population in 2025 times PfPR2-10 in 2000; and the head
# count, the population in 2025 within the limits of transmission (the cells of
# data/clean/pfpr_water_mask.tif, as Fig. 5's maps and classes use)
population <- c(rast("data/clean/pop_cube.tif"),
                rast("data/clean/pop_cube_future.tif"))
names(population) <- sub("^pop_", "", names(population))
at_risk <- mask(population[["2025"]] * rast("data/clean/pfpr_2000.tif"),
                rast(ir_map_files("llin_effective", 2025)))
population_at_risk <- global(at_risk, "sum", na.rm = TRUE)$sum
in_limits <- mask(mask(population[["2025"]],
                       rast(ir_map_files("llin_effective", 2025))),
                  rast("data/clean/pfpr_water_mask.tif"))
head_count <- global(in_limits, "sum", na.rm = TRUE)$sum
save_numbers(tibble(year = 2025,
                    measure = c("population times PfPR2-10 in 2000",
                                "people within the limits of transmission"),
                    millions = c(population_at_risk, head_count) / 1e6),
             "population_at_risk")
cat(sprintf(paste("\n7. population at risk of malaria in Africa in 2025:",
                  "population times PfPR2-10 in 2000 (Fig. 5's weights)",
                  "%.0f million; people within the limits of transmission",
                  "%.0f million\n"),
            population_at_risk / 1e6, head_count / 1e6))


# 8. allocation of nets ----------------------------------------------------------

# allocation_summary() (R/fig_ento_epi_impact.R): at each delivery cost, the
# people in cells given pyrethroid-only nets, the savings, the nets they buy
# for the coverage gap, and the change in cases averted over the years after
# the campaign, at the same coverage, from the gap's new nets, and net; the
# cases as posterior means with 95% credible intervals. Fewer than 0.1% of the
# people given nets may take a cell beyond the cap (given_beyond_cap)
allocation <- read.csv("outputs/epi_impact/fig5_allocation.csv")
stopifnot(all(allocation$mean[allocation$quantity == "given_beyond_cap"] < 0.001))
save_numbers(allocation, "allocation")
cat("\n8. allocation: each cell given its more cost-effective net type instead",
    "of dual-AI nets everywhere, the savings spent on nets for the coverage",
    "gap (millions; cases over the years after the campaign, posterior mean",
    "[95% credible interval]); delivery cost per net in USD\n")
print(allocation %>%
        filter(!quantity %in% c("gap_filled_max", "given_beyond_cap")) %>%
        transmute(delivery, delivery_usd, quantity,
                  millions = if_else(
                    is.na(lower), sprintf("%.1f", mean / 1e6),
                    sprintf("%.2f [%.2f, %.2f]", mean / 1e6, lower / 1e6,
                            upper / 1e6))) %>%
        pivot_wider(names_from = quantity, values_from = millions) %>%
        as.data.frame(),
      row.names = FALSE)
