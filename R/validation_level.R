# The panels of the main cross-validation figure (#36, A-E;
# fig_variance_explained.R): % of variance explained in single held-out
# bioassays, bioassay-based estimates against the models.
#
#   A  in sample      the interpolation test assays, predicted by the full-data
#                     fit (outputs/full_fit_maps_at_assays.csv), which saw them
#   B  interpolation  the same assays, held out (spatial_interpolation)
#   C  extrapolation  the held-out block assays (spatial_blocks, folds pooled)
#   D  forecast       the held-out assays of 2014-2018, fitted to the data
#                     before 2014 (temporal_forecasting_2014)
#   E  forecast       the same, 2018-2022 from the data before 2018
#
# A and B share their assays, so the step from A to B changes only whether the
# model saw the local data.
#
# Bars, all scored as in R/validation_skill.R:
#   local      A only: expected score of an independent second bioassay at
#              the same pixel-year, from rho-hat: 100 - 2 x noise fraction; and
#              local_2, local_3, of the mean of 2 or 3 (the pooled figure)
#   nearest    the nearest_neighbour null: the single nearest training assay
#              of the same insecticide from the two most recent years
#              (R/null_models.R)
#   dynamical, two-stage
#              the map's point prediction (`map`, #32)
#
# Every bar carries n*_CV (#40), the number of bioassays at the pixel-year it
# is worth (n_star_cv() in R/validation_skill.R). Also the median over
# held-out assays of the distance to the bioassay the nearest bar used, and
# the years from it (nearest_km and nearest_year in outputs/cv_scores.csv),
# for the panel titles.
#
# Reads outputs/cv_scores.csv (R/validation_metrics.R) and
# outputs/full_fit_maps_at_assays.csv (R/full_fit_maps_at_assays.R).
# Writes outputs/cv_level_skill.csv.

source("R/validation_skill.R")

set.seed(2026 - 10 - 5)

scores <- read.csv("outputs/cv_scores.csv",
                   colClasses = c(fold = "character"))

experiments <- c(interpolation = "spatial_interpolation",
                 extrapolation = "spatial_blocks",
                 forecast_2014 = "temporal_forecasting_2014",
                 forecast_2018 = "temporal_forecasting_2018")
models <- c(nearest = "nearest_neighbour", dynamical = "dynamical",
            two_stage = "two_stage")

# One row per held-out assay, one prediction column per bar. The models'
# records are matched on position, checked on record_key(), since identical
# records (#31) make the key not unique
held_out <- function(experiment) {
  data <- scores %>% filter(.data$experiment == !!experiment)
  reference <- data %>% filter(model == "dynamical")
  out <- reference %>%
    transmute(cell, year, insecticide_type, insecticide_class, fold,
              died, mosquito_number, observed, floor)
  for (bar in names(models)) {
    rows <- data %>% filter(model == models[[bar]])
    stopifnot(identical(record_key(rows), record_key(reference)),
              identical(rows$fold, reference$fold))
    out[[bar]] <- rows$map
    if (bar == "nearest") {
      out$nearest_km <- rows$nearest_km
      out$nearest_years <- rows$year - rows$nearest_year
    }
  }
  stopifnot(!anyNA(out[c(names(models), "nearest_km", "nearest_years")]))
  out
}

interpolation <- held_out(experiments[["interpolation"]])
extrapolation <- held_out(experiments[["extrapolation"]])
forecast_2014 <- held_out(experiments[["forecast_2014"]])
forecast_2018 <- held_out(experiments[["forecast_2018"]])

# panel A: the full-data fit's maps at the same assays, as two more columns,
# so that A and B are scored on the same bootstrap resamples and share their
# ceiling and local bar
full_fit_file <- "outputs/full_fit_maps_at_assays.csv"
full_fit <- interpolation %>%
  select(cell, year, insecticide_type) %>%
  left_join(read.csv(full_fit_file),
            by = c("cell", "year", "insecticide_type"),
            relationship = "many-to-one")
if (anyNA(full_fit$dynamical) || anyNA(full_fit$two_stage)) {
  stop(sum(is.na(full_fit$dynamical)), " interpolation test assays have ",
       "no full-fit map in ", full_fit_file,
       "; it must come from the same data as outputs/cv_scores.csv")
}
interpolation$full_dynamical <- full_fit$dynamical
interpolation$full_two_stage <- full_fit$two_stage

rho_draws <- rho_replicates()

# the numbers of pooled bioassays scored in sample
pools <- 1:3

panel_bars <- function(data, bars, pools = 1) {
  bootstrap_summary(data, level_statistic(bars, pools), rho_draws,
                    n_star = TRUE) %>%
    mutate(assays = nrow(data), pixels = n_distinct(data$cell),
           variance = mean((data$observed - mean(data$observed)) ^ 2))
}

interpolation_bars <- panel_bars(interpolation,
                                 c(names(models), "full_dynamical",
                                   "full_two_stage"),
                                 pools)
level <- bind_rows(
  interpolation_bars %>%
    filter(bar %in% c("ceiling", local_names(pools), "full_dynamical",
                      "full_two_stage")) %>%
    mutate(panel = "A", source = "full-data fit (outputs/two_stage/maps)",
           bar = sub("^full_", "", bar)),
  interpolation_bars %>%
    filter(!grepl("^full_", bar)) %>%
    mutate(panel = "B", source = "spatial_interpolation"),
  panel_bars(extrapolation, names(models)) %>%
    mutate(panel = "C", source = "spatial_blocks 1, 2"),
  panel_bars(forecast_2014, names(models)) %>%
    mutate(panel = "D", source = experiments[["forecast_2014"]]),
  panel_bars(forecast_2018, names(models)) %>%
    mutate(panel = "E", source = experiments[["forecast_2018"]])
) %>%
  # the local bioassays only in sample, where they exist
  filter(!grepl("^local", bar) | panel == "A") %>%
  relocate(panel, source, .before = 1)


# distances to the training data ----------------------------------------------------

# the medians, and 5% and 95% quantiles, over held-out assays of the distance
# and years to the bioassay the nearest bar used
nearest_medians <- function(data) {
  tibble(median_km = median(data$nearest_km),
         km_05 = quantile(data$nearest_km, 0.05, names = FALSE),
         km_95 = quantile(data$nearest_km, 0.95, names = FALSE),
         median_years = median(data$nearest_years),
         years_05 = quantile(data$nearest_years, 0.05, names = FALSE),
         years_95 = quantile(data$nearest_years, 0.95, names = FALSE))
}
distances <- bind_rows(
  B = nearest_medians(interpolation),
  C = nearest_medians(extrapolation),
  D = nearest_medians(forecast_2014),
  E = nearest_medians(forecast_2018),
  .id = "panel")

level <- level %>% left_join(distances, by = "panel")


write.csv(level, "outputs/cv_level_skill.csv", row.names = FALSE)

cat("\n% of variance explained in single held-out bioassays:\n")
print(as.data.frame(level %>%
  mutate(value = sprintf("%5.1f [%5.1f, %5.1f]", estimate, lower, upper)) %>%
  select(panel, assays, pixels, median_km, bar, value) %>%
  pivot_wider(names_from = bar, values_from = value)), row.names = FALSE)
