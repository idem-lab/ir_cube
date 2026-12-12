# summarise model: the dynamical model's selection effect sizes, and the error
# of the two-stage model (R/two_stage_predictions.R) and the dynamical model
# within sample

# load packages and functions
# greta first, so python starts before terra and sf are attached
source("R/greta_setup.R")
start_greta()
source("R/packages.R")
source("R/functions.R")

# load the fitted model objects here, to set up predictions
load(file = "temporary/fitted_model.RData")

# the two-stage model's predictions, after the fit is loaded, so that the
# current code replaces the functions saved with it
source("R/two_stage_predictions.R")

# summarise the covariate effect sizes (at insecticide class level)
effect_sizes <- summary(calculate(exp(beta_class[, 1]), values = draws))$statistics[, c("Mean", "SD")]
rownames(effect_sizes) <- colnames(x_cell_years)
round(effect_sizes, 2)

# posterior predictive draws of the mortality of new assays at the observed
# ones: for the two-stage model, with fresh pixel-year, pixel and study-year
# noise, at the external per-type overdispersion; and the dynamical model's, at
# its own
sims <- assay_draws(df, types)

# get RMSE and MAE for observed data and posterior mean within-sample
# predictions, of both models
obs <- df$died / df$mosquito_number
error <- function(model) colMeans(sims[[model]]) - obs
within_sample_error <- tibble(
  model = c("two_stage", "dynamical"),
  rmse = sapply(model, function(m) sqrt(mean(error(m) ^ 2))),
  mae = sapply(model, function(m) mean(abs(error(m))))
)
within_sample_error
