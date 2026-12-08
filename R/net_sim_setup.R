# The set-up of the transmission simulations behind Fig. 5 (#75), one stage per
# call, from the repository root:
#   Rscript R/net_sim_setup.R retention           the simulations' net
#                                                 retention, from the PMI
#                                                 durability cohorts
#   Rscript R/net_sim_setup.R nets <east | west>  the nets of Fig. 5 from the
#                                                 hut-trial model, for one
#                                                 region (with OpenBLAS)
#   Rscript R/net_sim_setup.R design              the simulation design, after
#                                                 both regions' nets
# The settings are in R/net_sim_functions.R; the runs in R/net_sim_runs.R.
source("R/net_sim_functions.R")
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
stopifnot(stage %in% c("retention", "nets", "design"))

# ---- retention ---------------------------------------------------------------
# The simulations' net retention (R/net_sim_functions.R): the fraction of
# campaign nets still held at net age t, from the PMI durability-monitoring
# cohorts (data/raw/durability: one row per cohort net, its status at rounds
# 0-3, 13 countries; not in git). A net fails when it is no longer in the
# household for any reason (given away, discarded or used otherwise, used by
# family elsewhere, lost; households that moved or refused are censored), and
# its failure time is interval-censored between the last round it was present
# and the round it was found gone (months since distribution, the round's median
# where missing). Fitted by maximum likelihood, all countries pooled: the
# compact sigmoid of Bhatt et al. 2015 (malariasimulation's logistic retention),
#   S(t) = exp(k - k / (1 - (t / tau)^2)) for t < tau, 0 after, median tau
#   sqrt(log 2 / (k + log 2)).
# The simulations take its median, rounded to 2.5 years, with k 20; printed: the
# fit, and the fractions held at 1, 2 and 3 years under it and under the
# simulations' curve.
if (stage == "retention") {
  library(data.table)
  root <- "data/raw/durability"
  files <- c(
    BurkinaFaso = "Burkina Faso DM csv datasets/Burkina Faso_cnet_master_m36_anonym.csv",
    Burundi = "Burundi DM csv datasets/Burundi_cnet_master_m36_anonym.csv",
    DRC = "DRC DM csv Datasets/DRC_36m_csv/drc_cnet_master_m36.csv",
    Ghana = "Ghana DM csv datasets/Ghana_cnet_master_m36_anonym.csv",
    Kenya = "Kenya DM csv datasets/Kenya_cnet_master_m36_anonym.csv",
    Liberia = "Liberia DM csv datasets/Liberia_cnet_master_m36_anonym.csv",
    Madagascar = "Madagascar DM csv datasets/Madagascar_cnet_master_m36_anonym.csv",
    Mozambique = "Mozambique DM csv Datasets/Mozambique DM csv Datasets/Moz 36m csv/moz_cnet_master_m36.csv",
    Niger = "Niger DM csv datasets/Niger_cnet_master_m36_anonym.csv",
    Nigeria = "Nigeria DM csv Datasets/Nigeria DM csv Datasets/Nigeria 36m csv/nga_cnet_master_m36.csv",
    Rwanda = "Rwanda DM csv datasets/Rwanda_cnet_master_m36_anonym.csv",
    SierraLeone = "Sierra Leone DM csv datasets/Sierra Leone_cnet_master_m36_anonym.csv",
    Zanzibar = "Zanzibar DM csv datasets/Zanzibar_cnet_master_m36_anonym.csv"
  )

  # some rows carry an unquoted date "Month D, YYYY" whose comma splits the
  # field; rejoin it before parsing
  read_dm <- function(path) {
    csv_lines <- readLines(path, warn = FALSE, encoding = "latin1")
    csv_lines <- gsub(
      ",([A-Z][a-z]+ [0-9]{1,2}), ([0-9]{4})(?=,|$)",
      ",\\1 \\2",
      csv_lines,
      perl = TRUE,
      useBytes = TRUE
    )
    cohort_table <- fread(
      text = csv_lines,
      sep = ",",
      header = TRUE,
      fill = FALSE,
      na.strings = c("", "NA", ".")
    )
    stopifnot(ncol(cohort_table) == length(strsplit(csv_lines[1], ",")[[1]]))
    as.data.frame(cohort_table)
  }
  # the status codes of a net at a round, from codes or their labels; a net
  # fails (is lost) with codes fail_codes
  status_codes <- c(
    "net present" = 0,
    "given away to others" = 1,
    "discarded or used otherwise" = 2,
    "used by family elsewhere" = 3,
    "hh moved away or refused" = 4,
    "net lost unknown reason" = 5,
    "unknown" = 9
  )
  to_code <- function(x) {
    if (is.numeric(x)) x else unname(status_codes[trimws(x)])
  }
  fail_codes <- c(1, 2, 3, 5)

  # per net: the interval (l, r] of its loss, in years since distribution (r =
  # Inf if it was not seen lost), and the code of the loss (0 if present when
  # last seen and not seen lost; NA if never seen present or lost)
  net_intervals <- function(cohort) {
    rounds <- (0:3)[paste0("attr", 0:3) %in% names(cohort)]
    # nets x rounds
    status <- sapply(rounds, function(round_number) {
      to_code(cohort[[paste0("attr", round_number)]])
    })
    # nets x rounds, since distribution
    months <- sapply(rounds, function(round_number) {
      cohort[[paste0("tdistr", round_number)]]
    })
    round_median <- apply(months, 2, median, na.rm = TRUE)
    for (j in seq_along(rounds)) {
      months[is.na(months[, j]), j] <- round_median[j]
    }
    one_net <- function(status, months) {
      present <- which(status == 0)
      last_present <- if (length(present)) max(present) else 0
      lower <- if (last_present > 0) months[last_present] else 0
      lost <- which(
        seq_along(status) > last_present &
          !is.na(status) &
          status %in% fail_codes
      )
      if (length(lost)) {
        return(c(lower, months[lost[1]], status[lost[1]]))
      }
      c(lower, Inf, if (last_present > 0) 0 else NA)
    }
    intervals <- t(sapply(seq_len(nrow(cohort)), function(i) {
      one_net(status[i, ], months[i, ])
    }))
    data.frame(
      l = intervals[, 1] / 12,
      r = intervals[, 2] / 12,
      code = intervals[, 3]
    )
  }

  # the retention with log shape and log end log_params = (log k, log l), l (the
  # time by which all nets are lost) in years (compact_sigmoid(),
  # R/net_sim_functions.R); the negative log-likelihood of the nets' intervals;
  # the maximum likelihood fit, the best of three starts;
  # its median
  retention_of <- function(t, log_params) {
    compact_sigmoid(t, exp(log_params[1]), exp(log_params[2]))
  }
  negative_log_likelihood <- function(log_params, x) {
    held_l <- retention_of(x$l, log_params)
    held_r <- ifelse(is.finite(x$r), retention_of(x$r, log_params), 0)
    probability <- ifelse(is.finite(x$r), held_l - held_r, held_l)
    -sum(log(pmax(probability, 1e-300)))
  }
  fit_retention <- function(intervals) {
    best <- NULL
    for (start in list(
      c(log(2), log(5)),
      c(log(10), log(8)),
      c(log(0.5), log(3))
    )) {
      fit <- try(
        optim(
          start,
          negative_log_likelihood,
          x = intervals,
          method = "Nelder-Mead",
          control = list(maxit = 2000)
        ),
        silent = TRUE
      )
      if (
        !inherits(fit, "try-error") && (is.null(best) || fit$value < best$value)
      ) {
        best <- fit
      }
    }
    best$par
  }
  median_of <- function(log_params) {
    exp(log_params[2]) * sqrt(log(2) / (exp(log_params[1]) + log(2)))
  }

  # the nets with an interval: seen present at some round, or seen lost
  nets <- do.call(
    rbind,
    lapply(names(files), function(country) {
      intervals <- net_intervals(read_dm(file.path(root, files[[country]])))
      intervals[!is.na(intervals$code) | intervals$l > 0, ]
    })
  )
  pooled_fit <- fit_retention(nets)
  half_life_years <- net_retention_half_life_days / year
  simulation_fit <- c(
    log(net_retention_k),
    log(compact_sigmoid_end(half_life_years, net_retention_k))
  )
  cat(sprintf(
    "%d nets, %d failed; pooled fit: k %.3g, tau %.3g years, median %.3f years\n",
    nrow(nets),
    sum(is.finite(nets$r)),
    exp(pooled_fit[1]),
    exp(pooled_fit[2]),
    median_of(pooled_fit)
  ))
  cat(
    "Shares held at 1, 2, 3 years: fit",
    sprintf("%.3f", retention_of(1:3, pooled_fit)),
    sprintf(
      "; simulations (half-life %.2f years, k %g)",
      half_life_years,
      net_retention_k
    ),
    sprintf("%.3f", retention_of(1:3, simulation_fit)),
    "\n"
  )
}

# ---- nets --------------------------------------------------------------------
# The nets of Fig. 5 from the hut-trial model (supplement notes, not in git:
# "Probabilities that a net kills, repels or allows feeding"): for 200 evenly
# spaced posterior draws of the final fit and bioassay mortality k = 0, 0.01,
# ..., 1, each net type's new-net probabilities that a mosquito attempting to
# feed is killed (dn0), repelled (rn0) or feeds successfully (s = s_n0), q = dn0
# / (dn0 + rn0), and the mean lifetime gamman (days) of its insecticidal effect,
# as the simulations take them (R/net_sim_functions.R).
#
# East African huts, typical site and trial, feeding success without a net K0 =
# 0.699, as in Churcher et al. (2024) (Lines et al. 1987; Curtis et al. 1996;
# Mathenge et al. 2001); for a net with pyrethroid-part hazard Hp and
# chlorfenapyr hazard Hc
#   p_enter = exp(-(lam_det Hp^a_d + lam_det_c Hc^b_d)),
#   p_survive = exp(-(Hp + Hc)),
#   p_feed = exp(-(lam_fed Hp^a_f + lam_fed_c Hc^b_f)),
#   with (a_f, b_f) = zeta_fc and (a_d, b_d) = zeta_dc;
#   p_succeed_untreated_net = exp(-exp(alpha_f[East])) exp(-exp(alpha)),
#   s_n0 = p_enter p_survive p_feed p_succeed_untreated_net / K0,
#   dn0 = p_enter (1 - p_survive), rn0 = 1 - s_n0 - dn0.
# Each type's probabilities are the survey-weighted averages over its products
# (data/raw/hut_trials/survey_product_weights.csv), each product's whole net
# hazard times exp(nu_p), nu_p fitted for products in the hut data, else one new
# draw N(0, sigma_nu^2) per posterior draw (seed 11).
#
# Resistance scaling: each outcome o (killing, feeding, entering) and region r
# has its own pyrethroid term g(1) R_o,r(k), R_o,r(k) = exp(psi_o,r Delta(k)),
# Delta(k) = log g(k) - log g(1), g the spline k form; psi_kill,West = 1 and the
# other five psi = exp(lrc) (kill East, feed West, feed East, enter West, enter
# East), the fit's An. gambiae complex cells, so the nets are those of An.
# gambiae-dominated settings. The pyrethroid part of a net at age t:
#   pyrethroid-only  g(1) R 2^(-t/T_pyr)
#   dual-AI          g(1) R 2^(-t/T_pyr), and Hc = eta_chl 2^(-t/T_chl)
#   PBO              g(1) [ell_B R 2^(-t/T_pyr) + phi_r (1 - R) 2^(-t/T_PBO)]
# p_survive takes the killing term, p_enter the entering term, p_feed the
# feeding term. Net types: pyr (pyrethroid-only) and dual (dual-AI,
# chlorfenapyr) with the region's psi; pbo_east (PBO, the East's psi and phi_E)
# and pbo_west (PBO, West and Central's psi and phi) in both regions' files.
# Regions: east (UN M49 Eastern and Southern Africa, and Sudan) and west (West
# and Central Africa: the rest), as Fig. 5's maps.
#
# Decay: the hazards at net age t decay as above, giving the hut model's d_n0(t)
# and r_n0(t). malariasimulation has one exponential per net, dn(t) = dn0
# exp(-t/gamman) and rn(t) = (rn0 - rnm) exp(-t/gamman) + rnm, which cannot
# follow a net whose insecticides decay at different rates; so gamman and rnm,
# the net's own end point, are fitted together, by least squares on both killing
# and repelling,
#   sum_t w(t) [(dn(t) - d_n0(t))^2 + (rn(t) - r_n0(t))^2],
#   over t = 0, 0.01, ..., 3 years,
# dn0 and rn0 fixed at the new net's, w(t) trapezoid weights times the fraction
# of nets still held, S(t) of the simulations' logistic retention
# (R/net_sim_functions.R). For a given gamman the best rnm is the weighted
# least-squares value, clamped to rnm_range, the design's range of rnm; gamman
# (searched over 1-1e6 days) is the minimum of that profile, from the best of a
# grid of 61 values refined by optimize(). d_n0(t) is insecticide killing only
# (no background mortality, which malariasimulation has separately), so no floor
# is subtracted. Checks (printed, and in net_draws_<region>_check.csv): the
# weighted RMS over age of the misfit of dn, rn and s = 1 - rn - dn; fits at a
# bound of gamman or rnm; and s, q against the design's ranges.
#
# Writes temporary/hut_model/fig5/net_draws_<region>.csv (draw, k, s_<type>,
# q_<type>, dn0_<type>, rn0_<type>, gamman_<type>, days, rnm_<type>), and
# net_draws_<region>_permanet_dual.csv, the same with the dual-AI net as
# PermaNet Dual alone (its nu), for the tornado; and, for east only,
# net_decay_curves_east.csv, the hut model's dn, rn and s of the four net types
# at k = 0.2, 0.5, 0.8 every 0.05 years with each draw's dn0, rn0, gamman and
# rnm, for the decay-fit figure (R/fig_epi_impact_supplement.R net_decay).
if (stage == "nets") {
  suppressMessages({
    library(tidyverse)
    library(parallel)
  })
  region <- args[2]
  stopifnot(region %in% c("east", "west"))
  K0 <- 0.699 # feeding success without a net
  hut_east <- 2 # the column of East African huts in alpha_f
  n_draws <- 200
  age_years <- seq(0, 3, by = 0.01) # net ages t of the decay fit
  cores <- 4
  dual_product <- "PermaNet Dual"

  # the decay fit's weights over age: trapezoid weights times the fraction of
  # nets still held (the simulations' retention, compact_sigmoid(),
  # R/net_sim_functions.R, in years)
  retention_end_years <- compact_sigmoid_end(
    net_retention_half_life_days / year,
    net_retention_k
  )
  n_ages <- length(age_years)
  age_weights <- c(0.5, rep(1, n_ages - 2), 0.5) *
    compact_sigmoid(age_years, net_retention_k, retention_end_years)
  age_weights <- age_weights / sum(age_weights)

  # --- posterior draws and products -------------------------------------------
  # posterior draws, n_draws evenly spaced
  all_draws <- read_draws()
  draw_index <- round(seq(1, length(all_draws$alpha), length.out = n_draws))
  draws <- lapply(all_draws, function(x) {
    if (is.matrix(x)) x[draw_index, , drop = FALSE] else x[draw_index]
  })
  rm(all_draws)
  n_k <- length(k_grid)
  p_succeed_untreated <- exp(-exp(draws$alpha_f[, hut_east])) *
    exp(-exp(draws$alpha))

  # The hazards, probabilities and fits below are on rows of (draw, k), draw
  # fastest, then k; and, where they vary with age, on columns of net age
  rows <- tibble(draw = rep(draw_index, n_k), k = rep(k_grid, each = n_draws))
  per_row <- function(x) rep(x, n_k) # a per-draw vector on the rows

  # the spline k form: the pyrethroid hazard of an unused net, exp(sum_j B_j(k)
  # c_j) (draws x k)
  pyrethroid_hazard <- function(k) {
    exp(draws$c_spl %*% t(spline_basis(k, ncol(draws$c_spl))))
  }

  # each net type's products: their effects nu (draws x products) and their
  # weights within the type
  tables <- hut_tables()
  set.seed(11)
  type_products <- function(weights) {
    list(
      nu = product_nu(draws, seq_len(n_draws), weights, tables$index),
      w = weights$weight / sum(weights$weight)
    )
  }
  products <- list(
    pyr = type_products(filter(tables$weights, type == "Pyrethroid-only")),
    pbo = type_products(filter(tables$weights, type == "PBO")),
    dual = type_products(filter(tables$weights, type == "Dual-AI"))
  )
  stopifnot(dual_product %in% tables$index$product)
  products$dual_product <- type_products(tibble(
    product = dual_product,
    in_huts = TRUE,
    weight = 1
  ))

  # --- the hazards of each net type -------------------------------------------
  # resistance scaling psi_o,r per draw: exp(lrc) at the fit's An. gambiae
  # complex cell (lrc_column(), R/hut_model_functions.R), except killing in West
  # and Central Africa, the reference, 1
  outcomes <- c("kill", "feed", "enter")
  psi <- function(outcome, region) {
    if (outcome == "kill" && region == "west") {
      return(rep(1, n_draws))
    }
    exp(draws$lrc[, lrc_column(
      match(outcome, outcomes),
      east = region == "east"
    )])
  }

  # g(k) on the rows, and g(1) per draw
  g_k <- matrix(pyrethroid_hazard(k_grid), n_draws, n_k)
  g_1 <- as.vector(pyrethroid_hazard(1))
  # 2^(-t / T) on rows x ages, T per draw
  decay <- function(half_life) 2^(-outer(1 / rep(half_life, n_k), age_years))
  decay_pyrethroid <- decay(draws$T_half[, 1])
  decay_pbo <- decay(draws$T_half[, 2])
  # the pyrethroid part of a net's hazard at age t for one outcome: g(1) R(k), R
  # = exp(psi Delta(k)), times decay
  pyrethroid_part <- function(net, psi_or, phi = NULL) {
    # g(1) R(k), rows
    g_r <- as.vector(exp(log(g_1) + psi_or * (log(g_k) - log(g_1))))
    switch(
      net,
      pyr = g_r * decay_pyrethroid,
      dual = g_r * decay_pyrethroid,
      pbo = per_row(draws$ell_B) *
        g_r *
        decay_pyrethroid +
        per_row(phi) * (per_row(g_1) - g_r) * decay_pbo
    )
  }
  pyrethroid_parts <- function(net, region, phi = NULL) {
    setNames(
      lapply(outcomes, function(outcome) {
        pyrethroid_part(net, psi(outcome, region), phi)
      }),
      outcomes
    )
  }
  # the chlorfenapyr hazard eta_chl 2^(-t / T_chl), rows x ages
  chlorfenapyr_part <- per_row(draws$eta_chl) * decay(draws$T_half[, 3])
  # each net type: the products whose effects it averages over, its pyrethroid
  # part for each outcome, and its chlorfenapyr hazard (0 for nets without it)
  types <- list(
    pyr = list(
      products = "pyr",
      pyrethroid = pyrethroid_parts("pyr", region),
      chlorfenapyr = 0
    ),
    pbo_east = list(
      products = "pbo",
      pyrethroid = pyrethroid_parts("pbo", "east", draws$phi_E),
      chlorfenapyr = 0
    ),
    pbo_west = list(
      products = "pbo",
      pyrethroid = pyrethroid_parts("pbo", "west", draws$phi),
      chlorfenapyr = 0
    ),
    dual = list(
      products = "dual",
      pyrethroid = pyrethroid_parts("dual", region),
      chlorfenapyr = chlorfenapyr_part
    ),
    dual_product = list(
      products = "dual_product",
      pyrethroid = pyrethroid_parts("dual", region),
      chlorfenapyr = chlorfenapyr_part
    )
  )
  rm(decay_pyrethroid, decay_pbo)
  # the hut model's entering and feeding parameters, on the rows
  lam_det <- per_row(draws$lam_det)
  lam_det_c <- per_row(draws$lam_det_c)
  lam_fed <- per_row(draws$lam_fed)
  lam_fed_c <- per_row(draws$lam_fed_c)
  zeta_fed_pyrethroid <- per_row(draws$zeta_fc[, 1])
  zeta_fed_chlorfenapyr <- per_row(draws$zeta_fc[, 2])
  zeta_det_pyrethroid <- per_row(draws$zeta_dc[, 1])
  zeta_det_chlorfenapyr <- per_row(draws$zeta_dc[, 2])
  p_succeed_untreated_rows <- per_row(p_succeed_untreated)

  # --- the decay fit: gamman and rnm ------------------------------------------
  # The joint fit of gamman and rnm to the hut model's killing and repelling (at
  # the ages): for each log gamman, rnm is the weighted least-squares value,
  # clamped to rnm_range; log gamman minimises that profile, from the best of a
  # grid refined by optimize()
  age_days <- age_years * year
  log_gamman_limits <- log(c(1, 1e6))
  log_gamman_grid <- seq(
    log_gamman_limits[1],
    log_gamman_limits[2],
    length.out = 61
  )
  decay_grid <- exp(-outer(1 / exp(log_gamman_grid), age_days)) # grid x ages
  # the best rnm for each row of decay_factor, exp(-t / gamman) (gamman values x
  # ages)
  best_rnm <- function(decay_factor, rn0, repelled) {
    numerator <- as.vector(
      ((1 - decay_factor) *
        (rep(repelled, each = nrow(decay_factor)) - rn0 * decay_factor)) %*%
        age_weights
    )
    denominator <- as.vector((1 - decay_factor)^2 %*% age_weights)
    pmin(pmax(numerator / denominator, rnm_range[1]), rnm_range[2])
  }
  # gamman and rnm of one net (row)
  fit_decay <- function(dn0, rn0, killed, repelled) {
    sse <- function(decay_factor, rnm) {
      as.vector(
        ((dn0 * decay_factor - rep(killed, each = nrow(decay_factor)))^2 +
          ((rn0 - rnm) *
            decay_factor +
            rnm -
            rep(repelled, each = nrow(decay_factor)))^2) %*%
          age_weights
      )
    }
    best_on_grid <- which.min(sse(
      decay_grid,
      best_rnm(decay_grid, rn0, repelled)
    ))
    profile <- function(log_gamman) {
      decay_factor <- matrix(exp(-age_days / exp(log_gamman)), 1)
      sse(decay_factor, best_rnm(decay_factor, rn0, repelled))
    }
    log_gamman <- optimize(
      profile,
      log_gamman_grid[c(
        max(best_on_grid - 1, 1),
        min(best_on_grid + 1, length(log_gamman_grid))
      )],
      tol = 1e-8
    )$minimum
    if (profile(log_gamman) > profile(log_gamman_grid[best_on_grid])) {
      log_gamman <- log_gamman_grid[best_on_grid]
    }
    c(
      exp(log_gamman),
      best_rnm(matrix(exp(-age_days / exp(log_gamman)), 1), rn0, repelled)
    )
  }
  weighted_rms <- function(error) sqrt(sum(age_weights * error^2))
  # a row's fit and its misfit: the weighted RMS over age in dn, rn and s, and
  # the largest absolute misfit in dn
  fit_row <- function(killed, repelled) {
    fit <- fit_decay(killed[1], repelled[1], killed, repelled)
    decay_factor <- exp(-age_days / fit[1])
    error_dn <- killed[1] * decay_factor - killed
    error_rn <- (repelled[1] - fit[2]) * decay_factor + fit[2] - repelled
    c(
      gamman = fit[1],
      rnm = fit[2],
      rms_dn = weighted_rms(error_dn),
      max_dn = max(abs(error_dn)),
      rms_rn = weighted_rms(error_rn),
      rms_s = weighted_rms(error_dn + error_rn)
    )
  }

  # --- each net type: probabilities, decay fits and checks --------------------
  net_fits <- list()
  check <- list()
  curves <- list()
  # the hut model's decay curves at three bioassay mortalities, every 0.05
  # years, for the decay-fit figure (R/fig_epi_impact_supplement.R net_decay:
  # East African settings, the four net types)
  curve_rows <- which(round(rows$k, 2) %in% c(0.2, 0.5, 0.8))
  curve_ages <- seq(1, n_ages, by = 5)
  for (type in names(types)) {
    t0 <- Sys.time()
    net <- types[[type]]
    net_products <- products[[net$products]]
    # the probabilities that a mosquito attempting to feed is killed or feeds,
    # the survey-weighted average over the type's products (rows x ages)
    killed <- 0
    fed <- 0
    for (q in seq_along(net_products$w)) {
      effect <- per_row(exp(net_products$nu[, q]))
      hazard_c <- effect * net$chlorfenapyr
      p_enter <- exp(
        -(lam_det *
          (effect * net$pyrethroid$enter)^zeta_det_pyrethroid +
          lam_det_c * hazard_c^zeta_det_chlorfenapyr)
      )
      p_survive <- exp(-(effect * net$pyrethroid$kill + hazard_c))
      p_feed <- exp(
        -(lam_fed *
          (effect * net$pyrethroid$feed)^zeta_fed_pyrethroid +
          lam_fed_c * hazard_c^zeta_fed_chlorfenapyr)
      )
      killed <- killed + net_products$w[q] * p_enter * (1 - p_survive)
      fed <- fed +
        net_products$w[q] *
          p_enter *
          p_survive *
          p_feed *
          p_succeed_untreated_rows /
          K0
    }
    # repelled: neither killed nor fed
    repelled <- 1 - fed - killed
    # fit gamman and rnm to every row, in parallel over `cores` chunks of rows
    row_ids <- seq_len(nrow(rows))
    decay_fits <- do.call(
      rbind,
      mclapply(
        split(row_ids, cut(row_ids, cores, labels = FALSE)),
        function(row_chunk) {
          t(sapply(row_chunk, function(row) {
            fit_row(killed[row, ], repelled[row, ])
          }))
        },
        mc.cores = cores
      )
    )
    # the new net (age 0) and its fitted decay
    net_fits[[type]] <- tibble(
      draw = rows$draw,
      k = rows$k,
      type = type,
      s = fed[, 1],
      dn0 = killed[, 1],
      rn0 = repelled[, 1],
      q = killed[, 1] / (killed[, 1] + repelled[, 1]),
      gamman = decay_fits[, "gamman"],
      rnm = decay_fits[, "rnm"]
    )
    if (region == "east" && type != "dual_product") {
      curve_grid <- expand_grid(row = curve_rows, age = curve_ages)
      curves[[type]] <- tibble(
        draw = rows$draw[curve_grid$row],
        k = round(rows$k[curve_grid$row], 2),
        type = type,
        t = age_years[curve_grid$age],
        dn = killed[cbind(curve_grid$row, curve_grid$age)],
        rn = repelled[cbind(curve_grid$row, curve_grid$age)],
        s = fed[cbind(curve_grid$row, curve_grid$age)],
        dn0 = killed[curve_grid$row, 1],
        rn0 = repelled[curve_grid$row, 1],
        gamman = decay_fits[curve_grid$row, "gamman"],
        rnm = decay_fits[curve_grid$row, "rnm"]
      )
    }
    # the misfit of the fit, and whether it is at a bound
    check[[type]] <- tibble(
      draw = rows$draw,
      k = rows$k,
      type = type,
      rms_dn = decay_fits[, "rms_dn"],
      max_dn = decay_fits[, "max_dn"],
      rms_rn = decay_fits[, "rms_rn"],
      rms_s = decay_fits[, "rms_s"],
      dn_3y = killed[, n_ages],
      dn_max = apply(killed, 1, max),
      g_at_bound = decay_fits[, "gamman"] <= 1.001 |
        decay_fits[, "gamman"] >= 0.999e6,
      rnm_at_bound = decay_fits[, "rnm"] <= rnm_range[1] + 1e-9 |
        decay_fits[, "rnm"] >= rnm_range[2] - 1e-9
    )
    cat(
      type,
      "done in",
      round(as.numeric(Sys.time() - t0, units = "secs")),
      "s\n"
    )
  }
  # --- write the net draws, decay curves and checks ---------------------------
  # the draw sets: the dual-AI net survey-weighted, or PermaNet Dual alone
  write_draws <- function(dual_type, suffix) {
    wide_draws <- bind_rows(net_fits[c(
      "pyr",
      "pbo_east",
      "pbo_west",
      dual_type
    )]) %>%
      mutate(
        k = round(k, 2),
        type = if_else(type == dual_type, "dual", type)
      ) %>%
      pivot_wider(
        names_from = type,
        values_from = c(s, q, dn0, rn0, gamman, rnm)
      ) %>%
      arrange(draw, k)
    stopifnot(
      !anyNA(wide_draws),
      n_distinct(wide_draws$draw) == n_draws,
      n_distinct(wide_draws$k) == n_k
    )
    file <- file.path(fig5_dir, paste0("net_draws_", region, suffix, ".csv"))
    write_csv(wide_draws, file)
    cat("wrote", file, ":", nrow(wide_draws), "rows\n")
  }
  write_draws("dual", "")
  write_draws("dual_product", "_permanet_dual")
  if (region == "east") {
    write_csv(
      bind_rows(curves),
      file.path(fig5_dir, "net_decay_curves_east.csv")
    )
  }
  check <- bind_rows(check)
  write_csv(
    check,
    file.path(fig5_dir, paste0("net_draws_", region, "_check.csv"))
  )

  # --- report -----------------------------------------------------------------
  all_net_fits <- bind_rows(net_fits)
  cat(
    "fits with gamman at a search bound:",
    sum(check$g_at_bound),
    "; rnm at a bound of rnm_range:",
    sum(check$rnm_at_bound),
    "(of",
    nrow(check),
    "); rows with dn(3 y) >= dn0:",
    sum(check$dn_3y >= all_net_fits$dn0),
    "; rows with max dn(t) > dn0 + 0.001:",
    sum(check$dn_max > all_net_fits$dn0 + 0.001),
    "\n"
  )
  print(
    bind_cols(check, rnm = all_net_fits$rnm) %>%
      group_by(type) %>%
      summarise(
        rows = n(),
        both = sum(g_at_bound & rnm_at_bound),
        g_at_bound = sum(g_at_bound),
        rnm_at_low = sum(rnm_at_bound & rnm < 0.5),
        rnm_at_high = sum(rnm_at_bound & rnm > 0.5)
      ),
    width = 200
  )
  median_q975 <- function(x) {
    sprintf("%.4f (%.4f)", median(x), quantile(x, 0.975))
  }
  cat(
    "Weighted RMS over age of the misfit of the exponential decay in dn, rn and s, median (97.5%) over draws:\n"
  )
  print(
    check %>%
      mutate(k = round(k, 2)) %>%
      filter(k %in% c(0.2, 0.5, 0.8)) %>%
      group_by(type, k) %>%
      summarise(
        rms_dn = median_q975(rms_dn),
        max_dn = median_q975(max_dn),
        rms_rn = median_q975(rms_rn),
        rms_s = median_q975(rms_s),
        .groups = "drop"
      ),
    n = 20,
    width = 200
  )
  median_interval <- function(x, digits = 3) {
    sprintf(
      paste0("%.", digits, "f (%.", digits, "f-%.", digits, "f)"),
      median(x),
      quantile(x, 0.025),
      quantile(x, 0.975)
    )
  }
  cat(
    "Fitted rnm and gamman (days; H = gamman log 2 / 365 years), median (95% interval) over draws:\n"
  )
  print(
    all_net_fits %>%
      mutate(k = round(k, 2)) %>%
      filter(k %in% c(0.2, 0.5, 0.8)) %>%
      group_by(type, k) %>%
      summarise(
        rnm = median_interval(rnm),
        H = median_interval(gamman * log(2) / year, 2),
        gamman = median_interval(gamman, 0),
        .groups = "drop"
      ),
    n = 20,
    width = 200
  )
  untreated_r <- 1 - p_succeed_untreated / K0
  cat(
    "untreated-net r (rn at full decay in the hut model), median (95%):",
    sprintf(
      "%.3f (%.3f-%.3f)",
      median(untreated_r),
      quantile(untreated_r, 0.025),
      quantile(untreated_r, 0.975)
    ),
    "\n"
  )
  ranges <- all_net_fits %>%
    group_by(type) %>%
    summarise(
      s_min = min(s),
      s_max = max(s),
      q_min = min(q),
      q_max = max(q),
      n_s_out = sum(s > .env$s_max),
      n_q_out = sum(q > .env$q_max),
      rnm_min = min(rnm),
      rnm_max = max(rnm),
      half_life_y_median = median(gamman * log(2) / year),
      hl_min = min(gamman * log(2) / year),
      hl_max = max(gamman * log(2) / year),
      .groups = "drop"
    )
  print(
    ranges %>% mutate(across(where(is.double), ~ signif(.x, 3))),
    width = 200
  )
}

# ---- design ------------------------------------------------------------------
# The simulation design (R/net_sim_functions.R): per stratum, n_burn_ins
# burn-ins at log EIRs and bioassay mortalities k from a scrambled 2-D Sobol
# sequence, ordered by their Sobol index (burn_in_index), so that the first n of
# each stratum are a space-filling design on their own; each branching into no
# campaign at the switch (branch 0) and n_nets nets placed by a scrambled 4-D
# Sobol sequence over s_n0, q_kill, the half-life and rnm. Each burn-in has its
# own seed; its branches add their branch number to it.
#
# The history's net at each burn-in's k is the hut model's posterior-mean
# pyrethroid-only net: the means over the nets stage's draws of dn0, rn0, the
# decay rate 1 / gamman (gamman is its inverse; the mean of gamman itself is
# dominated by the few draws whose killing barely decays) and rnm, in each
# region (net_draws_<region>.csv), then the mean of the two regions, which
# differ by less than region_tolerance in dn0 and s_n0 at every k (checked
# here), linearly interpolated between the draws' k. So the nets stage runs
# first.
# Writes temporary/hut_model/sim/design.csv (the burn-in's history net in
# hist_dn0, hist_rn0, hist_gamman, hist_rnm) and
# temporary/hut_model/sim/history_nets.csv (the posterior-mean pyrethroid-only
# net by region and k; rate = 1 / gamman, per day).
if (stage == "design") {
  region_tolerance <- 0.02

  # the posterior-mean pyrethroid-only net by region and k
  history_nets <- do.call(
    rbind,
    lapply(c("east", "west"), function(region) {
      net_draws <- read.csv(file.path(
        fig5_dir,
        paste0("net_draws_", region, ".csv")
      ))
      region_means <- aggregate(
        cbind(
          dn0 = dn0_pyr,
          rn0 = rn0_pyr,
          s_n0 = s_pyr,
          rate = 1 / gamman_pyr,
          rnm = rnm_pyr
        ) ~ k,
        net_draws,
        mean
      )
      cbind(region = region, region_means)
    })
  )
  write.csv(
    history_nets,
    file.path(sim_dir, "history_nets.csv"),
    row.names = FALSE
  )
  east <- history_nets[history_nets$region == "east", ]
  west <- history_nets[history_nets$region == "west", ]
  stopifnot(identical(east$k, west$k))
  diff_dn0 <- max(abs(east$dn0 - west$dn0))
  diff_s <- max(abs(east$s_n0 - west$s_n0))
  cat(
    "posterior-mean pyrethroid-only net, largest East - West difference over k: dn0",
    signif(diff_dn0, 3),
    "; s_n0",
    signif(diff_s, 3),
    "\n"
  )
  stopifnot(diff_dn0 < region_tolerance, diff_s < region_tolerance)
  history_net <- function(k, name) {
    approx(east$k, (east[[name]] + west[[name]]) / 2, xout = k)$y
  }

  # each stratum's burn-ins: log EIR and k from the first two dimensions of the
  # stratum's scrambled Sobol sequence (seed 1000 + stratum)
  burn_ins <- do.call(
    rbind,
    lapply(strata$stratum, function(stratum) {
      log_eir_range <- log_eir_ranges[[strata$seasonality[stratum]]]
      sobol_points <- sobol_4d_owen(n_burn_ins, seed = 1000 + stratum)[,
        1:2,
        drop = FALSE
      ]
      data.frame(
        stratum = stratum,
        burn_in_index = seq_len(n_burn_ins),
        burn_in = sprintf("s%d_b%02d", stratum, seq_len(n_burn_ins)),
        log_eir = log_eir_range[1] + sobol_points[, 1] * diff(log_eir_range),
        k = sobol_points[, 2],
        seed = 100000 * stratum + 100 * seq_len(n_burn_ins)
      )
    })
  )
  # each burn-in's history net: the posterior-mean pyrethroid-only net at its k,
  # gamman from the mean decay rate
  for (name in c("dn0", "rn0", "rnm")) {
    burn_ins[[paste0("hist_", name)]] <- history_net(burn_ins$k, name)
  }
  burn_ins$hist_gamman <- 1 / history_net(burn_ins$k, "rate")
  # each burn-in's branches: branch 0 without a campaign at the switch (NA net),
  # then n_nets nets from the burn-in's scrambled 4-D Sobol sequence, scaled to
  # the ranges of s_n0, q_kill, the half-life (on the log scale) and rnm
  log_half_life_range <- log(half_life_range)
  design <- do.call(
    rbind,
    lapply(seq_len(nrow(burn_ins)), function(i) {
      burn_in_row <- burn_ins[i, ]
      sobol_points <- sobol_4d_owen(
        n_sobol,
        seed = 5000 + 100 * burn_in_row$stratum + burn_in_row$burn_in_index
      )[seq_len(n_nets), ]
      s_n0 <- c(NA, s_max * sobol_points[, 1])
      q_kill <- c(NA, q_max * sobol_points[, 2])
      half_life <- c(
        NA,
        exp(
          log_half_life_range[1] + sobol_points[, 3] * diff(log_half_life_range)
        )
      )
      rnm <- c(NA, rnm_range[1] + sobol_points[, 4] * diff(rnm_range))
      data.frame(
        burn_in_row[rep(1, n_nets + 1), ],
        branch = 0:n_nets,
        s_n0 = s_n0,
        q_kill = q_kill,
        dn0 = q_kill * (1 - s_n0),
        rn0 = (1 - q_kill) * (1 - s_n0),
        half_life_years = half_life,
        gamman_days = year * half_life / log(2),
        rnm = rnm,
        row.names = NULL
      )
    })
  )
  design$run <- sprintf("%s_n%d", design$burn_in, design$branch)
  stopifnot(
    !anyDuplicated(design$run),
    all(design$dn0 + design$rn0 <= 1, na.rm = TRUE),
    all(design$hist_dn0 + design$hist_rn0 <= 1)
  )
  write.csv(design, file.path(sim_dir, "design.csv"), row.names = FALSE)
  cat(
    "design:",
    nrow(design),
    "runs,",
    length(unique(design$burn_in)),
    "burn-ins\n"
  )
}
