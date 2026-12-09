# Fit the hut model (R/hut_model.R) to model data
# temporary/hut_model/model_data/<fit>.rds (R/prep_hut_data.R), one stage per
# call, from the repository root, in a memory-capped scope (on RunPod:
# docker/README.md), e.g.
#   systemd-run --user --scope -p MemoryMax=6G Rscript R/fit_hut_model.R fit final
#   Rscript R/fit_hut_model.R fit <fit> ...   each fit (2000 draws per chain,
#                                             seed 2026):
#                                             temporary/hut_model/fits/<fit>.rds
#   Rscript R/fit_hut_model.R rung <fit> <k>
#       rung k of the fit's stepping stones:
#       temporary/hut_model/ml/rungs/<fit>_<k>.csv
#   Rscript R/fit_hut_model.R ml <fit>        the sum of its K rungs:
#                                             temporary/hut_model/ml/<fit>.csv
#                                             and ml/steps_<fit>.csv
# TensorFlow runs on 2 threads (greta's 4 chains in one process use about 2.4
# cores); one R process per fit or rung.
#
# The saved fit (fit_hut_model()): draws (hut_model()'s m$draws: the parameters,
# the bioassay mortality k and site trajectories, the random effects, the 72 h
# hazard L72 and logit 24 h fraction lf of every arm and the net hazards Hn, Hc,
# Hf, Hd; and the log-likelihoods of R/hut_model_functions.R: mortality summed
# by net type, ll_untr, ll_pyr, ll_pbo, ll_dual, and, with feeding and entry,
# ll_fed_i, ll_det_i pointwise), diag (one row: name, minutes, rejections
# (numerical rejections while sampling), max_rhat, min_ess and the parameter of
# min_ess, worst) and summary (mean, sd, 2.5% and 97.5% quantiles, bulk ESS and
# R-hat of each parameter element, rows "name" or "name[i]").
#
# Stepping stones: the log marginal likelihood of the hut-trial data given the
# bioassays, log p(y_hut | bioassays). Powers t_k = ((k - 1) / K)^3, rung k =
# 1..K (K = 20); at each rung the posterior with every hut-trial likelihood to
# the power t_k (hut_model()'s weight) is sampled (R/hut_model.R's sampler,
# DRAWS = 600 draws per chain, seed 3000 + k), and log r_k = log mean
# exp((t_{k+1} - t_k) ll), ll the hut-trial log-likelihood of each draw
# (hut_ll(), R/hut_model_functions.R). SE by the delta method from each rung's
# variance / squared mean of the weights over the bulk ESS of ll.
source("R/hut_model_functions.R")
args <- commandArgs(TRUE)
stage <- args[1]
args <- args[-1]
stopifnot(stage %in% c("fit", "rung", "ml"))
if (stage != "ml") {
  source("R/greta_setup.R")
  start_greta(threads = 2)
  source("R/hut_model.R")
}

# ---- fits --------------------------------------------------------------------
fit_hut_model <- function(d, name) {
  start_time <- Sys.time()
  # sample the model's saved arrays and the quantities of its likelihood
  m <- hut_model(d)
  arrays <- c(
    m$draws,
    m$likelihood[setdiff(names(m$likelihood), names(m$draws))]
  )
  draws <- sample_hut_model(
    m,
    arrays,
    starting_values[[name]],
    n_samples = 2000,
    seed = 2026
  )
  minutes <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
  # the parameters: what is saved but the arrays by population, arm, product and
  # random effect, and constants (m of the reference pyrethroid); greta's column
  # vectors "x[i,1]" named "x[i]"
  per_unit <- c(
    "k",
    "lev_s",
    "slope_s",
    "L72",
    "lf",
    "Hn",
    "Hc",
    "Hf",
    "Hd",
    grep("^z_", names(m$draws), value = TRUE)
  )
  main <- setdiff(names(m$draws), per_unit)
  parameters <- posterior::as_draws_array(draws)
  posterior::variables(parameters) <- sub(
    ",1\\]$",
    "]",
    posterior::variables(parameters)
  )
  parameters <- posterior::subset_draws(parameters, variable = main)
  parameters <- parameters[,, apply(parameters, 3, sd) > 0]
  summary_table <- posterior::summarise_draws(
    parameters,
    mean,
    sd,
    ~ quantile(.x, c(0.025, 0.975)),
    posterior::ess_bulk,
    posterior::rhat
  )
  summary <- `dimnames<-`(
    as.matrix(summary_table[, -1]),
    list(
      summary_table$variable,
      c("mean", "sd", "2.5%", "97.5%", "ess_bulk", "rhat")
    )
  )
  diag <- data.frame(
    name = name,
    minutes = minutes,
    rejections = numerical_rejections(draws),
    max_rhat = max(summary[, "rhat"]),
    min_ess = min(summary[, "ess_bulk"]),
    worst = rownames(summary)[which.min(summary[, "ess_bulk"])]
  )
  # the saved draws: the model's arrays, the mortality log-likelihood summed by
  # net type, and, with feeding and entry, their pointwise log-likelihoods
  fit_draws <- draws_of(draws, names(arrays))
  ll_mort <- mort_ll(fit_draws, d)
  by_type <- function(t) rowSums(ll_mort[, d$type_a == t, drop = FALSE])
  fit_draws <- c(
    fit_draws[names(m$draws)],
    list(
      ll_untr = by_type(0),
      ll_pyr = by_type(1),
      ll_pbo = by_type(2),
      ll_dual = by_type(3)
    ),
    if (!is.null(d$y_f)) {
      list(ll_fed_i = fed_ll(fit_draws, d), ll_det_i = entry_ll(fit_draws, d))
    }
  )
  print(diag)
  print(round(summary[, c("mean", "2.5%", "97.5%", "ess_bulk", "rhat")], 3))
  list(draws = fit_draws, diag = diag, summary = summary)
}

if (stage == "fit") {
  for (name in args) {
    d <- readRDS(file.path(HUT_TMP, "model_data", paste0(name, ".rds")))
    saveRDS(
      fit_hut_model(d, name),
      file.path(HUT_TMP, "fits", paste0(name, ".rds"))
    )
  }
}

# ---- stepping stones ---------------------------------------------------------
name <- args[1]
rung <- as.integer(args[2])
K <- 20L
# rungs (also in docker/run_pod_job.sh); draws per chain at each rung, of 4
# chains
DRAWS <- 600L
powers <- (0:K / K)^3
rung_file <- function(k) {
  file.path(HUT_TMP, "ml", "rungs", sprintf("%s_%02d.csv", name, k))
}
if (stage == "rung") {
  start_time <- Sys.time()
  d <- readRDS(file.path(HUT_TMP, "model_data", paste0(name, ".rds")))
  m <- hut_model(d, weight = powers[rung])
  draws <- sample_hut_model(
    m,
    m$likelihood,
    starting_values[[name]],
    n_samples = DRAWS,
    seed = 3000 + rung
  )
  # the hut-trial log-likelihood ll of each draw, and the log weights (t_{k+1} -
  # t_k) ll of the step to the next rung (ll_chains: iterations x chains)
  likelihood_draws <- draws_of(draws, names(m$likelihood))
  ll_chains <- matrix(hut_ll(likelihood_draws, d), ncol = length(draws))
  ess <- posterior::ess_bulk(ll_chains)
  log_weights <- (powers[rung + 1] - powers[rung]) * as.vector(ll_chains)
  mean_weight <- log_mean_exp(log_weights)
  weights <- mean_weight$relative
  rung_result <- data.frame(
    step = rung,
    power = powers[rung],
    next_power = powers[rung + 1],
    log_r = mean_weight$log_mean,
    se = sqrt(var(weights) / mean(weights)^2 / ess),
    ess = ess,
    rejections = numerical_rejections(draws),
    rhat_ll = posterior::rhat(ll_chains),
    minutes = as.numeric(difftime(Sys.time(), start_time, units = "mins"))
  )
  print(rung_result)
  write.csv(rung_result, rung_file(rung), row.names = FALSE)
}
if (stage == "ml") {
  steps <- do.call(
    rbind,
    lapply(seq_len(K), function(k) read.csv(rung_file(k)))
  )
  write.csv(
    steps,
    file.path(HUT_TMP, "ml", paste0("steps_", name, ".csv")),
    row.names = FALSE
  )
  ml_result <- data.frame(
    model = name,
    K = K,
    draws = 4 * DRAWS,
    log_ml = sum(steps$log_r),
    se = sqrt(sum(steps$se^2)),
    min_ess = min(steps$ess),
    rejections = sum(steps$rejections),
    max_rhat_ll = max(steps$rhat_ll),
    minutes = sum(steps$minutes)
  )
  write.csv(
    ml_result,
    file.path(HUT_TMP, "ml", paste0(name, ".csv")),
    row.names = FALSE
  )
  print(ml_result)
}
