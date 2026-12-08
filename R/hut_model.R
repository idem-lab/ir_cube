# The hut-trial model in greta (#75): the model, its greta extensions and its
# sampler.
#
# The model: hut mortality, blood feeding and entry, and the bioassays of the
# local mosquitoes (supplement notes, not in git). For a model data list d of
# R/prep_hut_data.R model_data (fields: doc/hut_model_data_fields.md):
#   m <- hut_model(d)               m$draws the greta arrays a fit saves;
#                                   m$likelihood the quantities of the hut-trial
#                                   likelihood (R/hut_model_functions.R);
#                                   m$start the variables given starting values
#                                   (the sampler, below)
#   m <- hut_model(d, weight = t)   every hut-trial likelihood to the power t (a
#                                   stepping-stone rung)
# The k form is d$k_form (one of k_forms). Feeding and entry are in the model
# when d has their counts (the final fit); the k-form fits have none.
#
# Free state. Positive parameters are sampled on the log scale and (0, 1)
# parameters on the logit scale; rho_h and rho_fed as their logits, with
# logit-normal priors. The site and trial SDs of the background, exposure,
# feeding and entry are sampled as total variance V and fraction s, with the
# effects of a site with one trial rotated so that one coordinate carries their
# identified sum (site_trial_effects()); the spline through its 4th coefficient.
# None of these changes the model.

# ---- greta extensions --------------------------------------------------------
# greta extensions for the hut model (below): two count distributions that greta
# does not have in the form the model needs, and the cubic B-spline basis as a
# greta operation. Both distributions take `weight`, a fixed power on the
# likelihood (the log density times weight) for the stepping stones; weight = 1
# leaves the log density as it is. Built on greta::.internals (greta 0.6).

# probabilities are clamped to [p_floor, 1 - p_floor], so that the shapes stay
# positive
p_floor <- 1e-12

# a distribution's log density times `weight`, with its sampler unchanged
weighted <- function(distribution, weight) {
  list(
    log_prob = function(x) weight * distribution$log_prob(x),
    sample = distribution$sample
  )
}

# x of `size`, beta-binomial with mean p and intra-class correlation rho:
# greta's beta-binomial with shapes a = p (1 / rho - 1), b = (1 - p) (1 / rho -
# 1)
beta_binomial_icc <- function(size, p, rho, weight = 1, dim = NULL) {
  greta::.internals$nodes$constructors$distrib(
    "beta_binomial_icc",
    size,
    p,
    rho,
    weight,
    dim
  )
}

beta_binomial_icc_distribution <- R6::R6Class(
  "beta_binomial_icc_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    weight = 1,
    initialize = function(size, p, rho, weight, dim) {
      stopifnot(is.numeric(weight), length(weight) == 1, weight >= 0)
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      size <- as_greta_array(size)
      p <- as_greta_array(p)
      rho <- as_greta_array(rho)
      dim <- greta::.internals$checks$check_dims(size, p, rho, target_dim = dim)
      super$initialize("beta_binomial_icc", dim, discrete = TRUE)
      self$add_parameter(size, "size")
      self$add_parameter(p, "p")
      self$add_parameter(rho, "rho")
      self$weight <- weight
    },
    tf_distrib = function(parameters, dag) {
      tf <- tensorflow::tf
      constant <- function(x) tf$constant(x, dtype = parameters$p$dtype)
      p <- tf$clip_by_value(
        parameters$p,
        constant(p_floor),
        constant(1 - p_floor)
      )
      a <- p * (1 / parameters$rho - 1)
      b <- a * (1 - p) / p
      beta_binomial <- greta::.internals$nodes$distribution_classes$beta_binomial_distribution$public_methods$tf_distrib(
        list(size = parameters$size, alpha = a, beta = b),
        dag
      )
      weighted(beta_binomial, self$weight)
    }
  )
)

# Counts x, negative binomial with log mean eta and size phi: TensorFlow
# Probability's negative binomial with logits eta - log phi. greta's
# negative_binomial(size, prob) takes prob = phi / (phi + exp(eta)), which
# rounds to 1 when a large insecticide term makes eta very negative, and its log
# density is then -Inf where the count's is finite.
negative_binomial_log <- function(eta, phi, weight = 1, dim = NULL) {
  greta::.internals$nodes$constructors$distrib(
    "negative_binomial_log",
    eta,
    phi,
    weight,
    dim
  )
}

negative_binomial_log_distribution <- R6::R6Class(
  "negative_binomial_log_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    weight = 1,
    initialize = function(eta, phi, weight, dim) {
      stopifnot(is.numeric(weight), length(weight) == 1, weight >= 0)
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      eta <- as_greta_array(eta)
      phi <- as_greta_array(phi)
      dim <- greta::.internals$checks$check_dims(eta, phi, target_dim = dim)
      super$initialize("negative_binomial_log", dim, discrete = TRUE)
      self$add_parameter(eta, "eta")
      self$add_parameter(phi, "phi")
      self$weight <- weight
    },
    tf_distrib = function(parameters, dag) {
      tfp <- reticulate::import("tensorflow_probability")
      phi <- parameters$phi
      negative_binomial <- tfp$distributions$NegativeBinomial(
        total_count = phi,
        logits = parameters$eta - tensorflow::tf$math$log(phi)
      )
      weighted(negative_binomial, self$weight)
    }
  )
)

# The cubic B-spline basis (Cox-de Boor) at each element of the column vector x,
# on the clamped knot vector `knots` (nb + 4 knots), x clamped to [knots[1],
# knots[nb + 4] - 1e-10]: a greta array, length(x) x nb.
# R/hut_model_functions.R's spline_basis() is the same basis in R.
bspline_basis <- function(x, knots, nb) {
  stopifnot(length(knots) == nb + 4)
  greta::.internals$nodes$constructors$op(
    "bspline_basis",
    x,
    dim = c(length(x), nb),
    operation_args = list(knots = knots, nb = nb),
    tf_operation = "tf_bspline_basis",
    tf_function_env = environment()
  )
}

# the basis in TensorFlow: x of shape (batch, n, 1), the result (batch, n, nb);
# the knots are data, so the tests on their spacing are made in R
tf_bspline_basis <- function(x, knots, nb) {
  tf <- tensorflow::tf
  constant <- function(v) tf$constant(v, dtype = x$dtype)
  n_knots <- length(knots)
  x <- tf$minimum(
    tf$maximum(x, constant(knots[1])),
    constant(knots[n_knots] - 1e-10)
  )
  zero <- tf$zeros_like(x)
  # degree 0: the indicator of the knot interval that holds x
  B <- lapply(seq_len(n_knots - 1), function(i) {
    tf$cast(
      tf$logical_and(x >= constant(knots[i]), x < constant(knots[i + 1])),
      x$dtype
    )
  })
  # the Cox-de Boor recursion, raising the degree to 3 (cubic)
  for (degree in 1:3) {
    for (i in seq_len(n_knots - 1 - degree)) {
      left <- if (knots[i + degree] > knots[i]) {
        (x - constant(knots[i])) /
          constant(knots[i + degree] - knots[i]) *
          B[[i]]
      } else {
        zero
      }
      right <- if (knots[i + degree + 1] > knots[i + 1]) {
        (constant(knots[i + degree + 1]) - x) /
          constant(knots[i + degree + 1] - knots[i + 1]) *
          B[[i + 1]]
      } else {
        zero
      }
      B[[i]] <- left + right
    }
  }
  tf$concat(B[seq_len(nb)], axis = -1L)
}

# ---- the model ---------------------------------------------------------------
k_forms <- c(
  "spline",
  "linear",
  "churcher_fixed",
  "churcher_refit",
  "nash_logistic"
)

# a half-normal prior, N+(0, sd^2)
half_normal <- function(sd, dim = 1) {
  normal(0, sd, truncation = c(0, Inf), dim = dim)
}

# 2^(-age / half_life)
decay <- function(age, half_life) exp(-log(2) * age / half_life)

# max(x, 0), elementwise: exactly 0 where x <= 0 (greta has no pmax)
positive_part <- function(x) (x + abs(x)) / 2

# x^g for x >= 0, with 0 where `positive` (data, 0 or 1) is 0, from log x: x^g
# at a hazard that underflows to 0 has an infinite gradient in x. Where positive
# is 0, log x is replaced by -1e4 before the exponential, so x^g underflows to 0
power_of_log <- function(log_x, g, positive) {
  exp(g * (positive * log_x - (1 - positive) * 1e4))
}

# Site and trial effects with SDs sigma_site, sigma_trial ~ N+(0, sd^2), sampled
# as total variance V = sigma_site^2 + sigma_trial^2 ~ Exp(1 / (2 sd^2)) and
# fraction s = sigma_site^2 / V ~ Beta(1/2, 1/2) (the same prior), and standard
# normal raw effects. At a site with one trial only the sum of its site and
# trial effects is identified: there (z_site, z_trial) is the rotation of the
# raw pair by the angle of (sigma_site, sigma_trial), so the first raw
# coordinate carries the sum, sigma_site z_site + sigma_trial z_trial = sqrt(V)
# raw_site. effect(site, trial): the sum of the effects of sites and trials
# (index vectors).
site_trial_effects <- function(d, sd) {
  V <- exponential(1 / (2 * sd^2))
  s <- beta(0.5, 0.5)
  raw_site <- normal(0, 1, dim = d$S)
  raw_trial <- normal(0, 1, dim = d$T)
  single <- as.numeric(tabulate(d$site_t, d$S) == 1) # by site
  single_t <- single[d$site_t] # by trial
  first_trial <- match(seq_len(d$S), d$site_t)
  # the rotation at sites with one trial; the raw effects elsewhere
  z_site <- (1 - single) *
    raw_site +
    single * (sqrt(s) * raw_site + sqrt(1 - s) * raw_trial[first_trial])
  z_trial <- (1 - single_t) *
    raw_trial +
    single_t * (sqrt(1 - s) * raw_site[d$site_t] - sqrt(s) * raw_trial)
  sigma_site <- sqrt(V * s)
  sigma_trial <- sqrt(V * (1 - s))
  list(
    sigma_site = sigma_site,
    sigma_trial = sigma_trial,
    z_site = z_site,
    z_trial = z_trial,
    effect = function(site, trial) {
      sigma_site * z_site[site] + sigma_trial * z_trial[trial]
    }
  )
}

# ---- bioassay mortality ------------------------------------------------------
# site trajectory u_s(y) = mu_r + (beta_r + b_s) (y - 2015) / 10 + a_s, region r
# of the site (the mean of the regions for unlocated sites; a_s = 0 and b_s = 0
# where free_a, free_b are 0); u logit survival of a population and pyrethroid,
# k = 1 - inv_logit(u)
bioassays <- function(d) {
  mu <- normal(0, 2, dim = d$R)
  beta <- normal(0, 2, dim = d$R)
  m_free <- normal(0, 1, dim = d$I - 1)
  m <- zeros(d$I) # pyrethroid offsets, 0 for the reference
  m[-d$ref_i] <- m_free
  sigma_a <- half_normal(1)
  sigma_g <- half_normal(2)
  sigma_d <- half_normal(1)
  sigma_c <- half_normal(1)
  z_a <- normal(0, 1, dim = d$S)
  z_b <- normal(0, 1, dim = d$S)
  z_d <- normal(0, 1, dim = d$NLOC)
  z_c <- normal(0, 1, dim = d$P)
  lev_s <- d$region_s %*% mu + sigma_a * z_a * d$free_a
  slope_s <- d$region_s %*% beta + sigma_g * z_b * d$free_b
  latent_site <- d$site_p[d$pop_l]
  u_lat <- lev_s[latent_site] +
    m[d$pyr_l] +
    slope_s[latent_site] * d$year_p[d$pop_l] +
    sigma_c * z_c[d$pop_l]
  bioassay_survivors <- d$X_b
  distribution(bioassay_survivors) <- beta_binomial_icc(
    d$N_b,
    ilogit(u_lat[d$lat_b]),
    d$rho_b
  )
  # nearby bioassays: the mean trajectory of the site group, and a grid-cell
  # effect
  logit_nearby <- (d$W_g %*% lev_s)[d$grp_n] +
    m[d$pyr_n] +
    (d$W_g %*% slope_s)[d$grp_n] * d$t_n +
    sigma_d * z_d[d$loc_n]
  nearby_survivors <- d$X_n
  distribution(nearby_survivors) <- beta_binomial_icc(
    d$N_n,
    ilogit(logit_nearby),
    d$rho_n
  )
  list(
    mu = mu,
    beta = beta,
    m = m,
    sigma_a = sigma_a,
    sigma_g = sigma_g,
    sigma_d = sigma_d,
    sigma_c = sigma_c,
    k = ilogit(-u_lat),
    lev_s = lev_s,
    slope_s = slope_s,
    z_c = z_c
  )
}

# ---- the arms: background hazard and exposure --------------------------------
background_exposure <- function(d, arm) {
  alpha <- normal(-2.8, 1.5) # log background hazard to 72 h
  background_re <- site_trial_effects(d, sd = 1)
  exposure_re <- site_trial_effects(d, sd = 1)
  mu_x <- normal(0, 1)
  list(
    background = exp(alpha + background_re$effect(arm$site, arm$trial)),
    log_exposure = exposure_re$effect(arm$site, arm$trial) + mu_x * arm$era,
    draws = list(
      alpha = alpha,
      sigma_0 = background_re$sigma_site,
      sigma_eps0 = background_re$sigma_trial,
      sigma_x = exposure_re$sigma_site,
      sigma_epsx = exposure_re$sigma_trial,
      mu_x = mu_x,
      z_r0 = background_re$z_site,
      z_rx = exposure_re$z_site,
      z_eps0 = background_re$z_trial,
      z_epsx = exposure_re$z_trial
    )
  )
}

# ---- net hazards, by k form --------------------------------------------------
# the net parameters of every k form: half-lives, PBO fractions and the PBO
# net's pyrethroid level
net_parameters <- function() {
  # half-lives (years): pyrethroid, PBO, chlorfenapyr
  T_half <- lognormal(log(3), 1.5, dim = 3)
  phi <- uniform(0, 1) # PBO fraction, West and Central Africa
  delta_E <- normal(0, 0.5) # East African deviation of logit phi
  logit_phi <- log(phi / (1 - phi))
  # pyrethroid level of PBO nets relative to pyrethroid-only nets
  ell_B <- lognormal(0, 0.5)
  list(
    T_half = T_half,
    phi = phi,
    delta_E = delta_E,
    logit_phi = logit_phi,
    phi_E = ilogit(logit_phi + delta_E),
    ell_B = ell_B
  )
}

# spline and linear k forms g(k): log g(k) of each arm, and log g(1)
spline_form <- function(d, k, arm) {
  # coefficients c_1 + tau_s (0, cumulative increments), increments dz ~ N+(0,
  # 1); sampled through c_4, whose prior given the increments is c_1's, N(log
  # 0.1, 1.5^2), shifted. log 0.1: a hazard of 0.1, which alone kills about 10%
  tau_s <- half_normal(1)
  dz_s <- half_normal(1, dim = d$NBS - 1)
  c_anc_s <- normal(log(0.1) + tau_s * sum(dz_s[1:3]), 1.5)
  c1_s <- c_anc_s - tau_s * sum(dz_s[1:3])
  c_spl <- c(c1_s, c1_s + cumsum(tau_s * dz_s))
  list(
    log_g = (bspline_basis(k, d$knots_s, d$NBS) %*% c_spl)[arm$lat],
    log_g1 = c_spl[d$NBS],
    draws = list(c1_s = c1_s, tau_s = tau_s, c_spl = c_spl),
    start = list(tau_s = tau_s)
  )
}

linear_form <- function(d, k, arm) {
  eta0 <- half_normal(1.5) # pyrethroid hazard of an unused net at k = 0
  eta1 <- half_normal(1.5) # its gain from k = 0 to k = 1
  list(
    log_g = log(eta0 + eta1 * k[arm$lat]),
    log_g1 = log(eta0 + eta1),
    draws = list(eta0 = eta0, eta1 = eta1)
  )
}

# Spline and linear forms: each arm's net hazard by outcome (killing, feeding,
# entry: Hn, Hf, Hd), with the outcome's resistance scaling: pyrethroid g(1)
# R_o(k), decaying at T_pyr; PBO restoring a fraction phi of the hazard lost to
# resistance, decaying at T_PBO; chlorfenapyr Hc. log_P (by outcome) and log_Hc
# are the logs of the hazard less Hc and of Hc, from their factors: the hazards
# can underflow to 0 where feeding and entry take their powers
scaled_hazards <- function(d, k, arm, exposure, net) {
  form <- if (d$k_form == "spline") {
    spline_form(d, k, arm)
  } else {
    linear_form(d, k, arm)
  }
  is_type <- arm$is_type
  # resistance scaling psi: log psi = lr_main effects of feeding or entry
  # (outcome o = 2, 3), East and An. funestus; lrc, log psi by cell 1 + 4 (o -
  # 1) + 2 East + funestus
  lr_main <- normal(0, 0.5, dim = 4) # feeding, entry, East, An. funestus
  cells <- expand.grid(funestus = 0:1, east = 0:1, outcome = 1:3)
  lrc <- cbind(
    cells$outcome == 2,
    cells$outcome == 3,
    cells$east,
    cells$funestus
  ) %*%
    lr_main
  eta_chl <- half_normal(1.5) # chlorfenapyr hazard of an unused net
  sigma_nu <- half_normal(0.5)
  z_nu <- normal(0, 1, dim = d$NP)
  # exposure and product effect
  log_net <- exposure$log_exposure + sigma_nu * z_nu[pmax(d$prod_a, 1)]
  phi_a <- ilogit(net$logit_phi + net$delta_E * arm$east)
  g1 <- exp(form$log_g1)
  log_pyr_part <- function(o) {
    # log g(1) R_o(k) = log g(k) + (psi - 1) (log g(k) - log g(1)), with outcome
    # o's psi
    log_g_r <- form$log_g +
      expm1(lrc[1 + 4 * (o - 1) + 2 * arm$east + arm$funestus]) *
        (form$log_g - form$log_g1)
    log_pyr <- log_g_r - log(2) * arm$age / net$T_half[1]
    # PBO nets: log(ell_B pyr + pbo); log 1 at other arms, so that its unused
    # value stays finite
    log_pbo_net <- log(
      is_type(2) *
        (net$ell_B *
          exp(log_pyr) +
          phi_a * (g1 - exp(log_g_r)) * decay(arm$age, net$T_half[2])) +
        (1 - is_type(2))
    )
    log_net + (1 - is_type(2)) * log_pyr + is_type(2) * log_pbo_net
  }
  log_P <- lapply(1:3, log_pyr_part)
  log_Hc <- log_net + log(eta_chl) - log(2) * arm$age / net$T_half[3]
  Hc <- is_type(3) * exp(log_Hc)
  net_hazards <- lapply(log_P, function(log_p) arm$treated * exp(log_p) + Hc)
  list(
    L72 = exposure$background + net_hazards[[1]],
    Hn = net_hazards[[1]],
    Hf = net_hazards[[2]],
    Hd = net_hazards[[3]],
    Hc = Hc,
    log_P = log_P,
    log_Hc = log_Hc,
    start = form$start,
    draws = c(
      form$draws,
      list(
        eta_chl = eta_chl,
        sigma_nu = sigma_nu,
        z_nu = z_nu,
        lr_main = lr_main,
        lrc = lrc
      )
    )
  )
}

# Churcher et al. (2024): pyrethroid-only hut mortality P(k) = 1 / (1 + (k /
# b)^-a), its logit a (log k - log b);
# Nash et al. (2021): logit P(k) = beta_N (k - alpha_N). Dual-AI hut mortality
# inv_logit(alpha_1 + alpha_2 P(k)). As hazards, -log(1 - inv_logit(x)) = log(1
# + e^x), log1pe(): finite where the probability rounds to 1 (at the extremes of
# the priors, which the stepping stones reach)
churcher_hazards <- function(d, k, arm, exposure, net) {
  k_arm <- k[arm$lat]
  draws <- list()
  if (d$k_form == "churcher_fixed") {
    logit_P <- d$chf_v[1] * (log(k_arm) - log(d$chf_v[2]))
    alpha_1 <- d$chf_v[3]
    alpha_2 <- d$chf_v[4]
  } else {
    # the dual-AI logistic: Churcher et al.'s priors, N(0, 10^2)
    chf_al1 <- normal(0, 10)
    chf_al2 <- normal(0, 10)
    alpha_1 <- chf_al1
    alpha_2 <- chf_al2
    if (d$k_form == "churcher_refit") {
      # Nash et al.'s priors, as Churcher et al. (2024) used them
      chf_a <- half_normal(2)
      chf_b <- cauchy(0, 1, truncation = c(0, Inf))
      logit_P <- chf_a * (log(k_arm) - log(chf_b))
      draws <- list(chf_a = chf_a, chf_b = chf_b)
    } else {
      nash_beta <- cauchy(0, 1, truncation = c(0, Inf)) # Nash et al.'s priors
      nash_alpha <- normal(0, 2)
      logit_P <- nash_beta * (k_arm - nash_alpha)
      draws <- list(nash_beta = nash_beta, nash_alpha = nash_alpha)
    }
    draws <- c(draws, list(chf_al1 = chf_al1, chf_al2 = chf_al2))
  }
  H_P <- log1pe(logit_P)
  H_D <- log1pe(alpha_1 + alpha_2 * ilogit(logit_P))
  # pyrethroid-only nets H_P, PBO nets ell_B H_P, dual-AI nets min(H_P, H_D),
  # decaying at T_pyr, and the rest of the dual-AI hazard, max(H_D - H_P, 0), at
  # T_chl (exactly 0 where H_D <= H_P, so no hazard is negative). The curves are
  # total hut mortality: treated arms have no background hazard
  is_type <- arm$is_type
  H_rest <- positive_part(H_D - H_P)
  pyr <- (is_type(1) *
    H_P +
    is_type(2) * net$ell_B * H_P +
    is_type(3) * (H_D - H_rest)) *
    decay(arm$age, net$T_half[1])
  chl <- is_type(3) * H_rest * decay(arm$age, net$T_half[3])
  Hn <- exp(exposure$log_exposure) * (pyr + chl)
  list(
    L72 = (1 - arm$treated) * exposure$background + Hn,
    Hn = Hn,
    Hf = Hn,
    Hd = Hn,
    Hc = exp(exposure$log_exposure) * chl,
    draws = draws
  )
}

# ---- mortality: 24 h fraction and counts -------------------------------------
# 24 h deaths a fraction f of the 72 h deaths, logit f by net type, trial, era
# and net age. Counts (dead by 24 h, dead 24-72 h, alive at 72 h)
# Dirichlet-multinomial with concentration (1 - rho_h) / rho_h: survivors to 72
# h, then the 24 h deaths among the 72 h deaths, whose intra-class correlation
# is 1 / (1 + m72 (1 - rho_h) / rho_h); arms with 24 h counts only, survivors to
# 24 h. PBO arms carry no likelihood in fits without pbo_likelihood
mortality <- function(d, arm, L72, weight) {
  beta_f <- normal(1.5, 1, dim = 4) # untreated, pyrethroid-only, PBO, dual-AI
  gamma_f <- normal(0, 1, dim = 3) # per year of use, treated types
  sigma_f <- half_normal(1)
  z_f <- normal(0, 1, dim = d$T)
  mu_f <- normal(0, 1)
  lf <- beta_f[d$type_a + 1] +
    sigma_f * z_f[arm$trial] +
    mu_f * arm$era +
    gamma_f[pmax(d$type_a, 1)] * arm$age
  f <- ilogit(lf)
  logit_rho_h <- normal(qlogis(0.15), 1)
  rho_h <- ilogit(logit_rho_h)
  m72 <- -expm1(-L72)
  in_likelihood <- d$type_a != 2 | d$pbo_likelihood == 1
  has72 <- which(in_likelihood & d$has72 == 1)
  both <- which(in_likelihood & d$has24 == 1 & d$has72 == 1 & d$n_a > d$x72)
  only24 <- which(in_likelihood & d$has24 == 1 & d$has72 == 0)
  survivors_72 <- d$x72[has72]
  distribution(survivors_72) <- beta_binomial_icc(
    d$n_a[has72],
    exp(-L72[has72]),
    rho_h,
    weight
  )
  dead_24 <- d$n_a[both] - d$x24[both]
  distribution(dead_24) <- beta_binomial_icc(
    d$n_a[both] - d$x72[both],
    f[both],
    1 / (1 + m72[both] * (1 - rho_h) / rho_h),
    weight
  )
  survivors_24 <- d$x24[only24]
  distribution(survivors_24) <- beta_binomial_icc(
    d$n_a[only24],
    1 - f[only24] * m72[only24],
    rho_h,
    weight
  )
  list(
    lf = lf,
    rho_h = rho_h,
    start = list(logit_rho_h = logit_rho_h),
    draws = list(
      beta_f = beta_f,
      gamma_f = gamma_f,
      sigma_f = sigma_f,
      mu_f = mu_f,
      z_f = z_f
    )
  )
}

# ---- feeding and entry -------------------------------------------------------
# Feeding: P(fed) = exp(-(baseline hazard + insecticide term)), baseline by hut
# design with site and trial effects; insecticide term lam_fed X^zeta_fc[1] +
# lam_fed_c Hc^zeta_fc[2], X = H_feed - Hc. Entry: negative binomial with log
# mean log c - lam_det X^zeta_dc[1] - lam_det_c Hc^zeta_dc[2], X = H_enter - Hc,
# log c with block, site and trial effects and log hut-nights; size 1 /
# isp_det^2
feeding_entry <- function(d, arm, hazards, weight) {
  # feeding: P(fed), beta-binomial
  alpha_f <- normal(log(0.7), 1, dim = d$NH)
  feed_re <- site_trial_effects(d, sd = 1)
  lam_fed <- lognormal(0, 1)
  lam_fed_c <- lognormal(0, 1)
  zeta_fc <- lognormal(0, 0.5, dim = 2)
  logit_rho_fed <- normal(qlogis(0.15), 1, dim = d$NH)
  rho_fed <- ilogit(logit_rho_fed)
  feeding_arm <- d$a_f
  insecticide_f <- lam_fed *
    power_of_log(
      hazards$log_P[[2]][feeding_arm],
      zeta_fc[1],
      arm$treated[feeding_arm]
    ) +
    lam_fed_c *
      power_of_log(
        hazards$log_Hc[feeding_arm],
        zeta_fc[2],
        arm$is_type(3)[feeding_arm]
      )
  p_fed <- exp(
    -(exp(
      alpha_f[d$hut_f] +
        feed_re$effect(arm$site[feeding_arm], arm$trial[feeding_arm])
    ) +
      insecticide_f)
  )
  fed <- d$y_f
  distribution(fed) <- beta_binomial_icc(d$n_f, p_fed, rho_fed[d$hut_f], weight)

  # entering: negative binomial
  mu_c0 <- normal(1.5, 2)
  sigma_c0 <- half_normal(2)
  z_c0 <- normal(0, 1, dim = d$NBK)
  enter_re <- site_trial_effects(d, sd = 2)
  lam_det <- lognormal(0, 1)
  lam_det_c <- lognormal(0, 1)
  zeta_dc <- lognormal(0, 0.5, dim = 2)
  isp_det <- half_normal(1)
  entry_arm <- d$a_d
  insecticide_d <- lam_det *
    power_of_log(
      hazards$log_P[[3]][entry_arm],
      zeta_dc[1],
      arm$treated[entry_arm]
    ) +
    lam_det_c *
      power_of_log(
        hazards$log_Hc[entry_arm],
        zeta_dc[2],
        arm$is_type(3)[entry_arm]
      )
  log_mean_d <- mu_c0 +
    sigma_c0 * z_c0[d$blk_d] +
    d$off_d +
    enter_re$effect(arm$site[entry_arm], arm$trial[entry_arm]) -
    insecticide_d
  entered <- d$y_d
  distribution(entered) <- negative_binomial_log(
    log_mean_d,
    1 / isp_det^2,
    weight
  )
  list(
    likelihood = list(
      p_fed = p_fed,
      rho_fed = rho_fed,
      log_mean_d = log_mean_d,
      isp_det = isp_det
    ),
    start = list(
      logit_rho_fed = logit_rho_fed,
      isp_det = isp_det,
      zeta_dc = zeta_dc
    ),
    draws = list(
      lam_fed = lam_fed,
      lam_fed_c = lam_fed_c,
      alpha_f = alpha_f,
      sigma_0f = feed_re$sigma_site,
      sigma_eps0f = feed_re$sigma_trial,
      zeta_fc = zeta_fc,
      rho_fed = rho_fed,
      lam_det = lam_det,
      lam_det_c = lam_det_c,
      zeta_dc = zeta_dc,
      mu_c0 = mu_c0,
      sigma_c0 = sigma_c0,
      sigma_cs = enter_re$sigma_site,
      sigma_ct = enter_re$sigma_trial,
      isp_det = isp_det,
      z_r0f = feed_re$z_site,
      z_eps0f = feed_re$z_trial,
      z_c0 = z_c0,
      z_cs = enter_re$z_site,
      z_ct = enter_re$z_trial
    )
  )
}

hut_model <- function(d, weight = 1) {
  stopifnot(d$k_form %in% k_forms, all(d$age_a[d$type_a == 0] == 0))
  # resistance scaling, product effects and chlorfenapyr hazard
  scaled <- d$k_form %in% c("spline", "linear")
  joint <- !is.null(d$y_f) # feeding and entry
  stopifnot(!joint || scaled)
  type <- d$type_a
  # each arm's trial, site, era, region (east 1), species group (funestus 1) and
  # net age, the index of its k, and indicators of its net type
  arm <- list(
    trial = d$trial_a,
    site = d$site_t[d$trial_a],
    era = d$era_t[d$trial_a],
    east = d$east_s[d$site_t[d$trial_a]],
    funestus = d$fun_t[d$trial_a],
    age = d$age_a,
    # the arm's k (untreated arms: a placeholder, multiplied by 0)
    lat = pmax(d$lat_a, 1),
    treated = as.numeric(type > 0),
    is_type = function(t) as.numeric(type == t)
  )
  # the model's parts in turn: bioassay mortality k, background and exposure,
  # the net parameters, the net hazards of the k form, mortality counts, and
  # feeding and entry (final fit)
  bioassay <- bioassays(d)
  exposure <- background_exposure(d, arm)
  net <- net_parameters()
  hazards <- if (scaled) {
    scaled_hazards(d, bioassay$k, arm, exposure, net)
  } else {
    churcher_hazards(d, bioassay$k, arm, exposure, net)
  }
  mort <- mortality(d, arm, hazards$L72, weight)
  feed_entry <- if (joint) feeding_entry(d, arm, hazards, weight)
  # the greta arrays a fit saves (m$draws), the quantities of the hut-trial
  # likelihood (m$likelihood) and the variables given starting values (m$start)
  draws <- c(
    bioassay,
    exposure$draws,
    net[c("T_half", "phi", "delta_E", "phi_E", "ell_B")],
    hazards$draws,
    list(rho_h = mort$rho_h),
    mort$draws,
    feed_entry$draws,
    hazards[c("L72", "Hn", "Hc", "Hf", "Hd")],
    list(lf = mort$lf)
  )
  list(
    draws = draws,
    likelihood = c(
      list(L72 = hazards$L72, lf = mort$lf, rho_h = mort$rho_h),
      feed_entry$likelihood
    ),
    start = c(
      list(alpha = exposure$draws$alpha),
      mort$start,
      hazards$start,
      feed_entry$start
    )
  )
}

# ---- the sampler -------------------------------------------------------------
# Sampling the hut model with greta's hmc(): 4 chains, 1000 warm-up iterations,
# the number of leapfrog steps drawn from 30-60 afresh for each batch of 10
# iterations, a few variables started near the posterior (starting_values). Used
# by R/fit_hut_model.R (fits and stepping-stone rungs), after start_greta()
# (R/greta_setup.R).
#   draws <- sample_hut_model(m, arrays, start, n_samples, seed)
#       m from hut_model(); greta draws of the named greta arrays `arrays` (the
#       model's targets)
#   q <- draws_of(draws, names)   named arrays at every draw: draws first,
#                                 scalars as vectors
CHAINS <- 4

# Starting values near the posterior, by fit, of the variables of hut_model()'s
# m$start: warm-up starts there rather than at greta's default (the free state
# near 0). They do not change the model.
starting_values <- list(
  final = list(
    alpha = -2.36,
    logit_rho_h = -3.66,
    tau_s = 0.35,
    logit_rho_fed = c(-3.36, -4.19),
    isp_det = 0.28,
    zeta_dc = c(0.43, 0.73)
  ),
  kform_spline = list(alpha = -2.42, logit_rho_h = -3.55, tau_s = 0.39),
  kform_linear = list(alpha = -2.44, logit_rho_h = -3.55),
  kform_churcher_fixed = list(alpha = -2.33, logit_rho_h = -3.24),
  kform_churcher_refit = list(alpha = -2.39, logit_rho_h = -3.40),
  kform_nash_logistic = list(alpha = -2.39, logit_rho_h = -3.40)
)

# greta's model() names its target arrays by the expressions in its call, so it
# is called with one name per array
model_of <- function(arrays) {
  eval(as.call(c(quote(greta::model), lapply(names(arrays), as.name))), arrays)
}

# The starting values of each chain: `values` of the variables `vars`
# (hut_model()'s m$start), with the jitter greta gives the other variables'
# starting values, N(0, 0.1^2) on the free scale, which each variable's
# constraint sets: log(v - lower) for a variable bounded below, v for an
# unbounded one
chain_initials <- function(values, vars, chains) {
  lower <- lapply(names(values), function(name) {
    node <- attr(vars[[name]], "node")
    stopifnot(
      all(node$upper == Inf),
      all(node$lower == -Inf) || all(is.finite(node$lower))
    )
    as.vector(node$lower)
  })
  lapply(seq_len(chains), function(chain) {
    do.call(
      initials,
      Map(
        function(value, lower_bound) {
          jitter <- rnorm(length(value), 0, 0.1)
          if (all(lower_bound == -Inf)) {
            value + jitter
          } else {
            lower_bound + (value - lower_bound) * exp(jitter)
          }
        },
        values,
        lower
      )
    )
  })
}

sample_hut_model <- function(m, arrays, start, n_samples, seed) {
  set.seed(seed)
  model <- model_of(arrays)
  inits <- chain_initials(start, m$start, chains = CHAINS)
  # greta finds the variables named in initials() where mcmc() is called: among
  # m$start
  with(
    m$start,
    mcmc(
      model,
      sampler = hmc(Lmin = 30, Lmax = 60),
      chains = CHAINS,
      warmup = 1000,
      n_samples = n_samples,
      initial_values = inits,
      pb_update = 10,
      verbose = FALSE
    )
  )
}

# proposals rejected while sampling for a non-finite log density or gradient
numerical_rejections <- function(draws) {
  attr(draws, "model_info")$samplers[[1]]$numerical_rejections
}

# each named array of greta draws `draws`, chains stacked: draws first, then the
# array's elements in column-major order (scalars as vectors)
draws_of <- function(draws, names) {
  draws_rvars <- posterior::as_draws_rvars(draws)
  sapply(
    names,
    function(name) {
      values <- posterior::draws_of(draws_rvars[[name]])
      values <- matrix(values, nrow = dim(values)[1])
      if (ncol(values) == 1) as.vector(values) else values
    },
    simplify = FALSE
  )
}
