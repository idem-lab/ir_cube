# The hut-trial model's shared functions in R (#75): the paths of its outputs,
# its data tables, the spline basis of its k form, a fit and its posterior
# draws, the hut-trial log-likelihoods, and the final model in R for posterior
# predictive simulation, with the count statistics the checks score. The model
# itself, in greta, is in R/hut_model.R. Base R where sourced: the scripts load
# the packages (the tidyverse) the functions call.

# ---- paths -------------------------------------------------------------------
# Run scripts from the repository root:
#   HUT_TMP  large outputs, not in git: temporary/hut_model in the repository
#            (model data, fits, marginal likelihoods, simulations, and the
#            tables one step passes to the next), with its folders made here
#   FIGS     the supplement's hut-model figures, in git: figures/hut_model in
#            the repository
#   STATS    the statistics and logs the documents quote, not in git:
#            outputs/hut_model in the repository
#   epi_dir("figures"), epi_dir("outputs")  the same for Fig. 5's supplement:
#                                           figures/epi_impact (in git) and
#                                           outputs/epi_impact (not in git)
#   step_file(name, dir), write_step(x, name, dir, docs)
#       a table one step passes to the next: read from temporary/hut_model/<dir>
#       (default results), written there and copied to docs (default STATS) for
#       the documents
HUT_TMP <- file.path("temporary", "hut_model")
for (d in c(
  "model_data/tables",
  "fits",
  "ml/rungs",
  "results",
  "sim/no_nets",
  "fig5"
)) {
  dir.create(file.path(HUT_TMP, d), recursive = TRUE, showWarnings = FALSE)
}
FIGS <- file.path("figures", "hut_model")
STATS <- file.path("outputs", "hut_model")
fig_file <- function(name) {
  dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)
  file.path(FIGS, name)
}
stat_file <- function(name) {
  dir.create(STATS, recursive = TRUE, showWarnings = FALSE)
  file.path(STATS, name)
}
epi_dir <- function(root) {
  folder <- file.path(root, "epi_impact")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  folder
}
step_file <- function(name, dir = "results") file.path(HUT_TMP, dir, name)
write_step <- function(x, name, dir = "results", docs = STATS) {
  readr::write_csv(x, step_file(name, dir))
  dir.create(docs, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(x, file.path(docs, name))
}
# the fits: the final model, and the k-form comparison (mortality only)
FIT <- "final"
KFORM_FITS <- c(
  spline = "kform_spline",
  linear = "kform_linear",
  churcher_fixed = "kform_churcher_fixed",
  churcher_refit = "kform_churcher_refit",
  nash_logistic = "kform_nash_logistic"
)

# colours blended towards white, white_fraction of the way (vectorised over
# colours): the washed-out fills of the figures' bound rows and percentile
# columns
wash <- function(colours, white_fraction = 0.35) {
  rgb_values <- col2rgb(colours) / 255
  rgb(t(1 - (1 - white_fraction) * (1 - rgb_values)))
}

# x clamped elementwise to the interval range, c(lower, upper)
clamp <- function(x, range) pmin(pmax(x, range[1]), range[2])

# The log of the mean of exp(lw), for log weights lw, by the log-sum-exp trick:
# exp(lw) can overflow or underflow, so the weights are taken relative to the
# largest, w = exp(lw - max(lw)) (at most 1), and log(mean(exp(lw))) = max(lw) +
# log(mean(w)). Returns log_mean and the relative weights w
log_mean_exp <- function(lw) {
  shift <- max(lw)
  relative <- exp(lw - shift)
  list(log_mean = shift + log(mean(relative)), relative = relative)
}

# ---- data tables -------------------------------------------------------------
# Data tables of the hut model: arms, trials (with each trial's dominant species
# and hut design) and bioassays of the final fit (in the order of its model
# data), the product index, survey weights of products within net types, and
# Churcher et al.'s (2024) curves at their medians. Built tables from
# temporary/hut_model/model_data/tables (R/prep_hut_data.R tables), inputs from
# data/raw/hut_trials/.
#   tb <- hut_tables()
hut_tables <- function() {
  read_table <- function(...) read_csv(file.path(...), show_col_types = FALSE)
  tables_dir <- file.path(HUT_TMP, "model_data", "tables")
  list(
    arms = read_table(tables_dir, "arms.csv"),
    trials = read_table(tables_dir, "trials.csv"),
    bioassays = read_table(tables_dir, "bioassays.csv"),
    index = read_table("data/raw/hut_trials", "product_index.csv"),
    weights = read_table("data/raw/hut_trials", "survey_product_weights.csv"),
    churcher = read_table("data/raw/hut_trials", "churcher_scenario.csv")
  )
}

# ---- the spline k form -------------------------------------------------------
# The spline k form of the hut model: cubic B-splines on clamped knots with
# uniform interior knots, the basis of R/hut_model.R's bspline_basis(). The
# pyrethroid hazard of an unused net at bioassay mortality k is exp(sum_j B_j(k)
# c_j).
spline_knots <- function(n_basis = 12) {
  c(
    rep(0, 4),
    seq(0, 1, length.out = n_basis - 2)[-c(1, n_basis - 2)],
    rep(1, 4)
  )
}
spline_basis <- function(k, n_basis = 12) {
  splines::splineDesign(
    spline_knots(n_basis),
    clamp(k, c(0, 1)),
    ord = 4,
    outer.ok = TRUE
  )
}

# ---- a fit and its draws -----------------------------------------------------
# A hut-model fit (R/hut_model.R) and its posterior draws, the product effects
# of a net type's products, and the column of a resistance scaling in the fit's
# lrc.

# a fit (temporary/hut_model/fits/<fit>.rds), and its draws
read_fit <- function(fit = FIT) {
  readRDS(file.path(HUT_TMP, "fits", paste0(fit, ".rds")))
}
read_draws <- function(fit = FIT) read_fit(fit)$draws

# Each product's effect nu on the whole net hazard, for the posterior draws
# draw_ids (draws x products, the products the rows of `products`, a net type's
# survey weights; product_index the product index): the fitted nu_p for products
# in the hut data, else a new draw N(0, sigma_nu^2) per posterior draw, from the
# random number stream
product_nu <- function(draws, draw_ids, products, product_index) {
  nu <- sapply(seq_len(nrow(products)), function(product_row) {
    if (products$in_huts[product_row]) {
      draws$sigma_nu[draw_ids] *
        draws$z_nu[
          draw_ids,
          product_index$p[match(
            products$product[product_row],
            product_index$product
          )]
        ]
    } else {
      draws$sigma_nu[draw_ids] * rnorm(length(draw_ids))
    }
  })
  matrix(nu, nrow = length(draw_ids))
}

# The survey weights (summing to 1) and product effects (product_nu(), draws x
# products) of the products of each net type, for the posterior draws draw_ids:
# list(W, NU), each by net type: pyr (pyrethroid-only), pbo, dual (dual-AI), in
# that list's order (dual, pbo, pyr), which is the order in which new products'
# effects are drawn from the random number stream
net_type_products <- function(tables, draws, draw_ids) {
  type_key <- c(`Pyrethroid-only` = "pyr", PBO = "pbo", `Dual-AI` = "dual")
  weights <- tables$weights[tables$weights$type %in% names(type_key), ]
  stopifnot(all(weights$product[weights$in_huts] %in% tables$index$product))
  by_type <- split(weights, type_key[weights$type])
  list(
    W = lapply(by_type, function(type_products) {
      type_products$weight / sum(type_products$weight)
    }),
    NU = lapply(by_type, function(type_products) {
      product_nu(draws, draw_ids, type_products, tables$index)
    })
  )
}

# The column of the fit's lrc (log resistance scaling, log psi) of outcome
# `outcome` (1 killing, 2 feeding, 3 entry) at East African sites (east 1) or
# not, for An. funestus group (funestus 1) or An. gambiae complex:
# R/hut_model.R's cells
lrc_column <- function(outcome, east, funestus = 0) {
  1 + 4 * (outcome - 1) + 2 * east + funestus
}

# ---- log-likelihoods ---------------------------------------------------------
# Log-likelihoods of the hut-trial counts of a fit, as draws x observations
# matrices, from its draws `draws` (or the quantities of R/hut_model.R's
# m$likelihood at each draw); sd is the fit's model data.
#   log_beta_binomial(x, n, p, phi)
#                        the beta-binomial log pmf of x of n with mean p and
#                        concentration phi (intra-class correlation 1 / (1 +
#                        phi)), elementwise (extraDistr::dbbinom() with shapes
#                        p phi and (1 - p) phi; the result has the dimensions of
#                        p phi); p clamped by clamp_prob()
#   mort_ll(draws, sd)   mortality per arm, from L72 (cumulative 72 h hazard,
#                        background included), lf (logit 24 h fraction) and
#                        rho_h, with the Dirichlet-multinomial factorisation of
#                        the model: survivors to 72 h ~ BB(n, 1 - m); deaths by
#                        24 h among the deaths by 72 h ~ BB(n - x72, f, 1 / (1 +
#                        kappa m)); 24 h-only arms: survivors to 24 h ~ BB(n, 1
#                        - f m)
#   fed_ll(draws, sd)    feeding, from p_fed and rho_fed
#   entry_ll(draws, sd)  entry, from log_mean_d and isp_det
#   hut_ll(draws, sd)    the hut-trial log-likelihood of each draw (a vector):
#                        mortality of the arms in the likelihood (PBO arms only
#                        with pbo_likelihood), feeding and entry
# p clamped to [P_FLOOR, 1 - P_FLOOR], as the model's beta-binomial clamps it
# (R/functions.R's p_floor), so that both beta shapes stay positive
P_FLOOR <- 1e-12
clamp_prob <- function(p) clamp(p, c(P_FLOOR, 1 - P_FLOOR))
log_beta_binomial <- function(x, n, p, phi) {
  p <- clamp_prob(p)
  shape1 <- p * phi
  log_pmf <- extraDistr::dbbinom(x, n, shape1, (1 - p) * phi, log = TRUE)
  dim(log_pmf) <- dim(shape1)
  log_pmf
}
# data `values` at every draw: n_draws x length(values), for draws x
# observations matrices of n_draws rows
repeat_by_draw <- function(values, n_draws) {
  matrix(values, n_draws, length(values), byrow = TRUE)
}
mort_ll <- function(draws, sd) {
  # at every draw (draws x arms): 72 h mortality m, the 24 h fraction f of the
  # deaths by 72 h, and the concentration kappa of the beta-binomials
  m <- -expm1(-draws$L72)
  f <- plogis(draws$lf)
  kappa <- (1 - draws$rho_h) / draws$rho_h
  n_draws <- nrow(m)
  # the arms reporting 72 h counts, only 24 h counts, and both (those with any
  # deaths by 72 h, whose deaths by 24 h are then scored)
  arms_72h <- which(sd$has72 == 1)
  arms_24h_only <- which(sd$has24 == 1 & sd$has72 == 0)
  arms_both <- which(sd$has24 == 1 & sd$has72 == 1 & sd$n_a - sd$x72 > 0)
  ll <- matrix(0, n_draws, ncol(m))
  # survivors to 72 h
  ll[, arms_72h] <- log_beta_binomial(
    repeat_by_draw(sd$x72[arms_72h], n_draws),
    repeat_by_draw(sd$n_a[arms_72h], n_draws),
    1 - m[, arms_72h, drop = FALSE],
    kappa
  )
  # plus the deaths by 24 h among the deaths by 72 h
  ll[, arms_both] <- ll[, arms_both] +
    log_beta_binomial(
      repeat_by_draw(sd$n_a[arms_both] - sd$x24[arms_both], n_draws),
      repeat_by_draw(sd$n_a[arms_both] - sd$x72[arms_both], n_draws),
      f[, arms_both, drop = FALSE],
      kappa * m[, arms_both, drop = FALSE]
    )
  # arms with 24 h counts only: survivors to 24 h
  ll[, arms_24h_only] <- log_beta_binomial(
    repeat_by_draw(sd$x24[arms_24h_only], n_draws),
    repeat_by_draw(sd$n_a[arms_24h_only], n_draws),
    1 - f[, arms_24h_only, drop = FALSE] * m[, arms_24h_only, drop = FALSE],
    kappa
  )
  ll
}
fed_ll <- function(draws, sd) {
  rho <- draws$rho_fed[, sd$hut_f, drop = FALSE]
  n_draws <- nrow(rho)
  log_beta_binomial(
    repeat_by_draw(sd$y_f, n_draws),
    repeat_by_draw(sd$n_f, n_draws),
    draws$p_fed,
    (1 - rho) / rho
  )
}
entry_ll <- function(draws, sd) {
  y <- repeat_by_draw(sd$y_d, nrow(draws$log_mean_d))
  matrix(
    dnbinom(
      y,
      size = 1 / draws$isp_det^2,
      mu = exp(draws$log_mean_d),
      log = TRUE
    ),
    nrow(y)
  )
}
hut_ll <- function(draws, sd) {
  in_likelihood <- sd$type_a != 2 | sd$pbo_likelihood == 1
  feeding_entry <- if (!is.null(sd$y_f)) {
    rowSums(fed_ll(draws, sd)) + rowSums(entry_ll(draws, sd))
  } else {
    0
  }
  rowSums(mort_ll(draws, sd)[, in_likelihood, drop = FALSE]) + feeding_entry
}

# ---- the final model in R, for simulation ------------------------------------
# The final hut model in R, for posterior predictive simulation. For one
# posterior draw: the distribution of every count given a set of random effects,
# either the draw's fitted ones or new ones (new sites, trials and experiment
# blocks drawn from their fitted distributions; site effects shared by the
# trials of a site), and a simulated dataset.
#   sim <- model_sim()   sim$check(c(1, 4000)) compares with the fit's saved
#                        quantities;
#   sim$dist(s, sim$re_fit(s)) / sim$dist(s, sim$re_new(s)); sim$simulate(q) ->
#   list(d24, d2472, fed, ent); sim$count_stats(d24, d72, fed, ent): the
#   statistics the checks score
# Shared by the checks: the statistics of a count (hazard_stat(),
# fraction_24h_stat(), entry_stat()), the simulation of mortality and feeding
# counts (r_mortality(), r_fed()), and summaries of PITs (pit_z(), ks_p()).
# The model: spline k form; resistance scaling of the pyrethroid terms by
# outcome (killing, feeding, entering), East Africa and An. funestus group, R_o
# = R^psi_o with log psi in lrc (index 1 + 4 (o - 1) + 2 East + funestus); PBO
# fraction phi (West and Central) and phi_E (East); the dual-AI net's pyrethroid
# with the pyrethroid-only net's hazard; feeding and entering hazards with
# separate powers on the pyrethroid and chlorfenapyr terms (zeta_fc, zeta_dc);
# exposure from site, trial, era and product effects; Dirichlet-multinomial
# mortality counts, beta-binomial feeding, negative binomial entering.
# x^g for x >= 0, 0 where x is 0
power_or_zero <- function(x, g) ifelse(x > 0, pmax(x, 0)^g, 0)

# The statistics of the counts that the checks score, 0.5 added to each count so
# that they are finite at 0:
#   hazard_stat(x, n)       -log((x + 0.5) / (n + 1)): a hazard from the
#                           fraction x / n that escaped it (survivors for
#                           mortality, fed for feeding: P(fed) = exp(-hazard))
#   fraction_24h_stat(d24, d2472)
#                           log((d24 + 0.5) / (d2472 + 0.5)): the log odds of
#                           the 24 h fraction of the deaths by 72 h
#   entry_stat(y, off)      log(y + 0.5) - off: the log entry rate per hut-night
#                           (off: log hut-nights)
hazard_stat <- function(x, n) -log((x + 0.5) / (n + 1))
fraction_24h_stat <- function(d24, d2472) log((d24 + 0.5) / (d2472 + 0.5))
entry_stat <- function(y, off) log(y + 0.5) - off

# Mortality counts of arms of n mosquitoes, one per element of f (24 h fraction
# of the deaths) and m72 (72 h mortality): Dirichlet-multinomial over (dead by
# 24 h, dead 24-72 h, alive at 72 h) with means (f m72, (1 - f) m72, 1 - m72)
# and concentration phih (extraDistr::rdirmnom()). Its shapes are floored at
# TINY, since rdirmnom() gives NA for a zero shape: a zero mean then gives zero
# deaths.
TINY <- 1e-300
r_mortality <- function(n, f, m72, phih) {
  probs <- cbind(f * m72, (1 - f) * m72, 1 - m72)
  counts <- extraDistr::rdirmnom(nrow(probs), n, pmax(phih * probs, TINY))
  list(d24 = counts[, 1], d2472 = counts[, 2])
}
# Fed counts of n mosquitoes, one per element of p: beta-binomial with mean p
# (clamped as log_beta_binomial()) and concentration phi (extraDistr::rbbinom())
r_fed <- function(n, p, phi) {
  p <- clamp_prob(p)
  extraDistr::rbbinom(length(p), n, p * phi, (1 - p) * phi)
}

# PITs as normal scores, the PITs clamped to [5e-4, 1 - 5e-4] so that a PIT of 0
# or 1 scores about -/+3.3, not -/+Inf; and the Kolmogorov-Smirnov p-value of
# PITs against the uniform
pit_z <- function(u) qnorm(clamp(u, c(5e-4, 1 - 5e-4)))
ks_p <- function(u) suppressWarnings(ks.test(u, "punif")$p.value)
model_sim <- function(fit = FIT) {
  # the fit's draws and model data; draw_value(parameter, s) is a parameter's
  # value at posterior draw s (a row of a parameter with several elements)
  fit_draws <- read_draws(fit)
  sd <- readRDS(file.path(HUT_TMP, "model_data", paste0(fit, ".rds")))
  draw_value <- function(parameter, s) {
    values <- fit_draws[[parameter]]
    if (is.matrix(values)) values[s, ] else values[s]
  }
  # each arm's net type, trial, site, region (east 1), era and net age, and the
  # arm of each feeding and entering observation
  n_arms <- sd$A
  net_type <- sd$type_a
  trial <- sd$trial_a
  site <- sd$site_t[trial]
  east <- sd$east_s[site]
  era <- sd$era_t[trial]
  age <- sd$age_a
  feeding_arm <- sd$a_f
  entry_arm <- sd$a_d
  # random effects of every arm / observation, on the scale they enter: lx
  # exposure (site + trial), lnu product, re0 mortality background, ref 24 h
  # fraction, re0f feeding baseline, recd entering (block + site + trial)
  re_from <- function(s, z_effects) {
    list(
      lx = draw_value("sigma_x", s) *
        z_effects$z_rx[site] +
        draw_value("sigma_epsx", s) * z_effects$z_epsx[trial],
      lnu = draw_value("sigma_nu", s) *
        c(0, draw_value("z_nu", s))[sd$prod_a + 1],
      re0 = draw_value("sigma_0", s) *
        z_effects$z_r0[site] +
        draw_value("sigma_eps0", s) * z_effects$z_eps0[trial],
      ref = draw_value("sigma_f", s) * z_effects$z_f[trial],
      re0f = draw_value("sigma_0f", s) *
        z_effects$z_r0f[sd$site_t[trial[feeding_arm]]] +
        draw_value("sigma_eps0f", s) * z_effects$z_eps0f[trial[feeding_arm]],
      recd = draw_value("sigma_c0", s) *
        z_effects$z_c0[sd$blk_d] +
        draw_value("sigma_cs", s) *
          z_effects$z_cs[sd$site_t[trial[entry_arm]]] +
        draw_value("sigma_ct", s) * z_effects$z_ct[trial[entry_arm]]
    )
  }
  # the draw's fitted standardised effects, or new ones (by site, trial or
  # block; drawn in this order)
  re_fit <- function(s) {
    re_from(
      s,
      sapply(
        c(
          "z_rx",
          "z_epsx",
          "z_r0",
          "z_eps0",
          "z_f",
          "z_r0f",
          "z_eps0f",
          "z_c0",
          "z_cs",
          "z_ct"
        ),
        draw_value,
        s = s,
        simplify = FALSE
      )
    )
  }
  re_new <- function(s) {
    n_sites <- sd$S
    n_trials <- sd$T
    re_from(
      s,
      list(
        z_rx = rnorm(n_sites),
        z_epsx = rnorm(n_trials),
        z_r0 = rnorm(n_sites),
        z_eps0 = rnorm(n_trials),
        z_f = rnorm(n_trials),
        z_r0f = rnorm(n_sites),
        z_eps0f = rnorm(n_trials),
        z_c0 = rnorm(sd$NBK),
        z_cs = rnorm(n_sites),
        z_ct = rnorm(n_trials)
      )
    )
  }
  # The distribution of every count at posterior draw s, given random effects re
  # (re_fit(s) or re_new(s)): the parameters of the mortality, feeding and
  # entering counts, and the hazards check() compares with the fit's
  dist <- function(s, re) {
    # the pyrethroid hazard of an unused net, from the spline: log g(k) at each
    # arm's k (1 at untreated arms, whose hazard is 0), g(1) at k = 1, and log R
    # = log g(k) - log g(1), the log hazard relative to a susceptible population
    k_arm <- rep(1, n_arms)
    k_arm[net_type > 0] <- draw_value("k", s)[sd$lat_a[net_type > 0]]
    c_spl <- draw_value("c_spl", s)
    log_g <- as.vector(spline_basis(k_arm, length(c_spl)) %*% c_spl)
    log_g1 <- c_spl[length(c_spl)]
    g1 <- exp(log_g1)
    log_R <- log_g - log_g1
    # decay with net age, at the half-lives of the pyrethroid, PBO and
    # chlorfenapyr; the PBO fraction phi by region; net exposure from the
    # exposure effects, era and product, 0 at untreated arms
    T_half <- draw_value("T_half", s)
    decay_pyr <- 2^(-age / T_half[1])
    decay_pbo <- 2^(-age / T_half[2])
    decay_chl <- 2^(-age / T_half[3])
    phi_arm <- ifelse(east == 1, draw_value("phi_E", s), draw_value("phi", s))
    ell_B <- draw_value("ell_B", s)
    eta_chl <- draw_value("eta_chl", s)
    era_effect <- draw_value("mu_x", s) * era
    exposure <- exp(re$lx + era_effect + re$lnu) * (net_type > 0)
    # R^psi: the relative hazard under an outcome's resistance scaling psi
    scaled_R <- function(log_psi) exp(exp(log_psi) * log_R)
    # the pyrethroid part of the net hazard at relative hazard R: g(1) R,
    # decaying, on pyrethroid-only and dual-AI nets; on PBO nets ell_B times
    # that, plus the fraction phi of the hazard lost to resistance that PBO
    # restores, decaying at the PBO's half-life; 0 at untreated arms
    pyrethroid_hazard <- function(R) {
      pyr <- g1 * R * decay_pyr
      pbo <- phi_arm * g1 * (1 - R) * decay_pbo
      exposure *
        case_when(
          net_type == 1 ~ pyr,
          net_type == 2 ~ ell_B * pyr + pbo,
          net_type == 3 ~ pyr,
          TRUE ~ 0
        )
    }
    # each outcome's resistance scaling (killing, feeding, entering) by region
    # and species group (lrc_column()), the chlorfenapyr hazard Hc of dual-AI
    # nets, and the pyrethroid hazards P by outcome
    lrc <- draw_value("lrc", s)
    funestus <- sd$fun_t[trial]
    R_kill <- scaled_R(lrc[lrc_column(1, east, funestus)])
    R_fed <- scaled_R(lrc[lrc_column(2, east, funestus)])
    R_entry <- scaled_R(lrc[lrc_column(3, east, funestus)])
    Hc <- exposure * eta_chl * decay_chl * (net_type == 3)
    P_kill <- pyrethroid_hazard(R_kill)
    P_fed <- pyrethroid_hazard(R_fed)
    P_entry <- pyrethroid_hazard(R_entry)
    # mortality: the 72 h hazard L72 (background plus killing) and the logit
    # 24 h fraction lf of the deaths
    L72 <- exp(draw_value("alpha", s) + re$re0) + P_kill + Hc
    beta_f <- draw_value("beta_f", s)
    gamma_f <- draw_value("gamma_f", s)
    lf <- beta_f[net_type + 1] +
      re$ref +
      draw_value("mu_f", s) * era +
      (age > 0) * gamma_f[pmax(net_type, 1)] * age
    # feeding and entering: the insecticide terms, with separate powers on the
    # pyrethroid and chlorfenapyr hazards; P(fed) and the mean entering count
    zeta_fc <- draw_value("zeta_fc", s)
    fed_insecticide <- draw_value("lam_fed", s) *
      power_or_zero(P_fed, zeta_fc[1]) +
      draw_value("lam_fed_c", s) * power_or_zero(Hc, zeta_fc[2])
    zeta_dc <- draw_value("zeta_dc", s)
    entry_insecticide <- draw_value("lam_det", s) *
      power_or_zero(P_entry, zeta_dc[1]) +
      draw_value("lam_det_c", s) * power_or_zero(Hc, zeta_dc[2])
    p_fed <- exp(
      -(exp(draw_value("alpha_f", s)[sd$hut_f] + re$re0f) +
        fed_insecticide[feeding_arm])
    )
    mean_entry <- exp(
      draw_value("mu_c0", s) + re$recd + sd$off_d - entry_insecticide[entry_arm]
    )
    list(
      m72 = -expm1(-L72),
      f = plogis(lf),
      rh = draw_value("rho_h", s),
      pf = p_fed,
      rf = draw_value("rho_fed", s)[sd$hut_f],
      mud = mean_entry,
      phid = 1 / draw_value("isp_det", s)^2,
      L72 = L72,
      lf = lf,
      Hn = P_kill + Hc,
      Hf = P_fed + Hc,
      Hd = P_entry + Hc,
      Hc = Hc
    )
  }
  only_24h <- sd$has24 == 1 & sd$has72 == 0
  # the statistics of the counts (deaths by 24 and 72 h, fed, entered) that the
  # error-model checks score: every arm's mortality (from survivors to 72 h, or
  # to 24 h where only that is reported), the 24 h fraction of the deaths of
  # arms reporting both, feeding and entering
  arms_both <- which(sd$has24 == 1 & sd$has72 == 1)
  n_mosquitoes <- sd$n_a
  count_stats <- function(d24, d72, fed, ent) {
    c(
      ifelse(
        only_24h,
        hazard_stat(n_mosquitoes - d24, n_mosquitoes),
        hazard_stat(n_mosquitoes - d72, n_mosquitoes)
      ),
      fraction_24h_stat(d24[arms_both], d72[arms_both] - d24[arms_both]),
      hazard_stat(fed, sd$n_f),
      entry_stat(ent, sd$off_d)
    )
  }
  # the fitted effects of a draw reproduce its saved hazards and log likelihoods
  # (mort_ll(), fed_ll(), at this one draw)
  check <- function(draws) {
    for (s in draws) {
      quantities <- dist(s, re_fit(s))
      ll_mort <- mort_ll(
        list(
          L72 = matrix(quantities$L72, 1),
          lf = matrix(quantities$lf, 1),
          rho_h = quantities$rh
        ),
        sd
      )[1, ]
      ll_fed <- fed_ll(
        list(
          p_fed = matrix(quantities$pf, 1),
          rho_fed = matrix(draw_value("rho_fed", s), 1)
        ),
        sd
      )[1, ]
      ll_det <- dnbinom(
        sd$y_d,
        size = quantities$phid,
        mu = quantities$mud,
        log = TRUE
      )
      rel_error <- function(a, b) max(abs(a - b) / (1 + abs(b)))
      errors <- c(
        L72 = rel_error(quantities$L72, draw_value("L72", s)),
        lf = rel_error(quantities$lf, draw_value("lf", s)),
        Hn = rel_error(quantities$Hn, draw_value("Hn", s)),
        Hf = rel_error(quantities$Hf, draw_value("Hf", s)),
        Hd = rel_error(quantities$Hd, draw_value("Hd", s)),
        Hc = rel_error(quantities$Hc, draw_value("Hc", s)),
        ll_fed = rel_error(ll_fed, draw_value("ll_fed_i", s)),
        ll_det = rel_error(ll_det, draw_value("ll_det_i", s)),
        ll_mort = max(abs(c(
          sum(ll_mort[net_type == 0]) - draw_value("ll_untr", s),
          sum(ll_mort[net_type == 1]) - draw_value("ll_pyr", s),
          sum(ll_mort[net_type == 2]) - draw_value("ll_pbo", s),
          sum(ll_mort[net_type == 3]) - draw_value("ll_dual", s)
        )))
      )
      cat(sprintf(
        "check draw %d: max error %.2g (%s)\n",
        s,
        max(errors),
        names(errors)[which.max(errors)]
      ))
      stopifnot(max(errors) < 1e-6)
    }
  }
  # one simulated dataset: mortality as the Dirichlet-multinomial (died by 24 h,
  # died 24-72 h, alive at 72 h), blood-fed beta-binomial, entering negative
  # binomial
  simulate <- function(quantities) {
    c(
      r_mortality(
        sd$n_a,
        quantities$f,
        quantities$m72,
        (1 - quantities$rh) / quantities$rh
      ),
      list(
        fed = r_fed(sd$n_f, quantities$pf, (1 - quantities$rf) / quantities$rf),
        ent = rnbinom(sd$ND, size = quantities$phid, mu = quantities$mud)
      )
    )
  }
  list(
    sd = sd,
    D = fit_draws,
    dr = draw_value,
    ndraw = length(fit_draws$alpha),
    re_fit = re_fit,
    re_new = re_new,
    dist = dist,
    check = check,
    simulate = simulate,
    count_stats = count_stats
  )
}
