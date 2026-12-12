# The training-leak check of the cross-validation folds: no held-out record may
# have a training observation at the same pixel from a later year. In a
# forecasting experiment that would make the forecast an interpolation. Stops
# if any fold has one. Sourcing this file needs only the fold definitions;
# nothing is refitted.

source("R/validation_functions.R")
source("R/validation_folds.R")
source("R/validation_blocks.R")

suppressMessages({
  library(dplyr)
})

# the held-out records of one fold whose pixel has a training observation from
# a later year
later_in_training <- function(training, test) {
  last_year <- tapply(training$year, training$cell, max)
  test %>%
    mutate(last_training_year = as.numeric(last_year[as.character(cell)])) %>%
    filter(!is.na(last_training_year), last_training_year > year)
}

folds <- c(
  lapply(spatial_blocks, `[`, c("training", "test")),
  list(spatial_interpolation),
  lapply(temporal_forecasting_folds, `[`, c("training", "test"))
)

leaks <- vapply(folds, function(fold) {
  nrow(later_in_training(fold$training, fold$test))
}, integer(1))

cat("held-out records with a later training observation at their pixel, by",
    "fold:", leaks, "\n")
stopifnot(all(leaks == 0))
