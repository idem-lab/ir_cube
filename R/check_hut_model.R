# Posterior predictive checks of the final hut model (#75), one stage per call,
# from the repository root:
#   Rscript R/check_hut_model.R loo     leave-one-out PITs of every count
#   Rscript R/check_hut_model.R panel   the check panel (after loo; about 30
#                                       minutes)
# Both simulate from the final model in R (model_sim(), R/hut_model_functions.R)
# on CORES cores (default 4); the random numbers depend on CORES (one stream per
# worker). Figures of the panel: R/fig_hut_check_panel.R.
suppressMessages({
  library(tidyverse)
  library(parallel)
})
source("R/hut_model_functions.R")
stage <- commandArgs(TRUE)[1]
stopifnot(stage %in% c("loo", "panel"))
# the random numbers depend on CORES (one stream per worker)
CORES <- as.integer(Sys.getenv("CORES", "4"))
RNGkind("L'Ecuyer-CMRG") # reproducible streams in the parallel workers
sim <- model_sim()
sd <- sim$sd
A <- sd$A

# ---- leave-one-out PITs ------------------------------------------------------
# Leave-one-out PITs of the counts for the error-model checks: by
# Pareto-smoothed importance sampling, then, for the counts whose PSIS weights
# are unreliable (Pareto k > 0.7), by integrated leave-one-out. Writes
# temporary/hut_model/results/psis_pit.csv and loo_integrated.csv (and copies in
# STATS).
#
# Leave-one-out PITs of the counts for the error-model checks, by
# Pareto-smoothed importance sampling: each arm's mortality (and its 24 h
# fraction), feeding and entering count against its leave-one-out predictive
# distribution (loo::psis on minus the count's pointwise log likelihood:
# mortality per arm from mort_ll(), feeding ll_fed_i, entering ll_det_i).
# Replicates: one dataset per posterior draw with the draw's fitted effects
# (R/hut_model_functions.R); statistics as the panel stage; randomised PIT = sum
# of weights over replicates below the observed value (plus U x the weight of
# ties). Pareto k > 0.7 marks counts whose leave-one-out weights are unreliable;
# the integrated leave-one-out scores those.
#
# Integrated leave-one-out PITs for the error-model checks: each count whose
# PSIS leave-one-out is unreliable (Pareto k > 0.7 in
# temporary/hut_model/results/psis_pit.csv, which must exist) scored against its
# predictive distribution with that count left out, so it is not scored against
# effects fitted partly from itself (integrated importance sampling, Li et al.
# 2016). For each of S posterior draws, each trial t (site g) and each outcome,
# M proposals of the site, trial (and block) effects that outcome depends on:
#   mortality and 24 h fraction: z_r0[g], z_rx[g] (background, exposure; site),
#   z_eps0[t], z_epsx[t], z_f[t] (trial) feeding: z_r0f[g], z_eps0f[t] (feeding
#   baseline), z_rx[g], z_epsx[t] (exposure)
#   entering: z_cs[g], z_ct[t], z_c0[b] (entering baseline; site, trial, the
#   block b of the left-out count), z_rx[g], z_epsx[t]
# from a defensive mixture 0.5 N(0, 1) + 0.5 N(fitted z, 0.5^2) per coordinate,
# with importance weights prior x likelihood of all the site's data except the
# left-out count / proposal (every mortality, feeding and entering count at the
# site); the other effects and all other parameters stay at the draw's values
# (one count moves those little). RR proposals are resampled by the weights and
# the left-out count simulated (Dirichlet-multinomial mortality, beta-binomial
# feeding, negative binomial entering, as R/hut_model_functions.R). Statistics
# as the panel stage; randomised PITs against the S x RR replicates. Proposals
# whose weight is not finite get weight 0.
# Check (mode "full"): the same weights with the left-out count included target
# the fitted-effects posterior, so they should reproduce the fitted-effects
# PITs, and their weighted mean z_eps0[t], z_epsx[t] the MCMC posterior means.
if (stage == "loo") {
  suppressMessages(library(loo))
  # ---- PSIS leave-one-out ----------------------------------------------------
  # the posterior draws of the fit, and n, the mosquitoes of each arm
  fit_draws <- sim$D
  n <- sd$n_a
  arms_both <- which(sd$has24 == 1 & sd$has72 == 1)
  count_stats <- sim$count_stats
  # the units scored, one row per count statistic, in the order of
  # count_stats(): every arm's mortality, the 24 h fraction of arms reporting
  # both times, then the feeding and entering observations (a: the arm)
  loo_units <- bind_rows(
    tibble(outcome = "Mortality", a = seq_len(A)),
    tibble(outcome = "24 h share", a = arms_both),
    tibble(outcome = "Feeding", a = sd$a_f),
    tibble(outcome = "Entering", a = sd$a_d)
  )
  # the observed statistics, and each unit's pointwise log likelihood (draws x
  # units)
  observed_stats <- count_stats(n - sd$x24, n - sd$x72, sd$y_f, sd$y_d)
  pointwise_ll <- cbind(
    mort_ll(fit_draws, sd)[, c(seq_len(A), arms_both)],
    fit_draws$ll_fed_i,
    fit_draws$ll_det_i
  )
  stopifnot(ncol(pointwise_ll) == nrow(loo_units))
  # one replicate dataset per posterior draw, with the draw's fitted effects
  start_time <- Sys.time()
  set.seed(2026)
  replicate_stats <- do.call(
    cbind,
    mclapply(
      seq_len(sim$ndraw),
      function(draw) {
        counts <- sim$simulate(sim$dist(draw, sim$re_fit(draw)))
        count_stats(
          counts$d24,
          counts$d24 + counts$d2472,
          counts$fed,
          counts$ent
        )
      },
      mc.cores = CORES,
      mc.set.seed = TRUE
    )
  ) # units x draws
  cat(
    "replicates:",
    ncol(replicate_stats),
    "in",
    round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 1),
    "min\n"
  )
  # PSIS weights of the draws (draws x units) for leaving each unit out, and the
  # randomised PIT of each observed statistic against the weighted replicates
  psis_fit <- suppressWarnings(psis(-pointwise_ll, r_eff = NA))
  psis_weights <- exp(weights(psis_fit, log = TRUE, normalize = TRUE))
  pit <- vapply(
    seq_len(nrow(loo_units)),
    function(i) {
      sum(psis_weights[, i] * (replicate_stats[i, ] < observed_stats[i])) +
        runif(1) *
          sum(psis_weights[, i] * (replicate_stats[i, ] == observed_stats[i]))
    },
    numeric(1)
  )
  pit_results <- loo_units %>% mutate(pit = pit, k = pareto_k_values(psis_fit))
  write_step(pit_results, "psis_pit.csv")
  # summary by outcome: units with unreliable weights (Pareto k), and the spread
  # and uniformity of the PITs, with and without those units
  ks_p_rounded <- function(u) signif(ks_p(u), 2)
  options(width = 200)
  print(
    pit_results %>%
      group_by(outcome) %>%
      summarise(
        units = n(),
        k_over_0.7 = sum(k > 0.7),
        k_over_1 = sum(k > 1),
        sd_z = round(sd(pit_z(pit)), 2),
        ks_p = ks_p_rounded(pit),
        sd_z_k_ok = round(sd(pit_z(pit[k <= 0.7])), 2),
        ks_p_k_ok = ks_p_rounded(pit[k <= 0.7])
      ) %>%
      as.data.frame()
  )

  # ---- integrated leave-one-out ----------------------------------------------
  # S posterior draws scored, M proposals of the effects per draw and outcome,
  # RR proposals resampled per left-out count (header above)
  S <- 400
  M <- 4000
  RR <- 5
  # param_at_draw(name, draw): a parameter's value at one posterior draw. Then
  # the type, trial and site of each arm, the arm of each feeding and entering
  # observation, and the arms reporting mortality at 24 h only, or at both times
  param_at_draw <- sim$dr
  type_of_arm <- sd$type_a
  trial_of_arm <- sd$trial_a
  site_of_arm <- sd$site_t[trial_of_arm]
  arm_of_feeding <- sd$a_f
  arm_of_entering <- sd$a_d
  only_24h <- sd$has24 == 1 & sd$has72 == 0
  reports_both <- sd$has24 == 1 & sd$has72 == 1
  # units scored: mortality (arms), 24 h fraction (arms reporting both), feeding
  # and entering observations
  loo_units <- bind_rows(
    tibble(outcome = "Mortality", a = seq_len(A), j = seq_len(A)),
    tibble(outcome = "24 h share", a = arms_both, j = arms_both),
    tibble(outcome = "Feeding", a = arm_of_feeding, j = seq_len(sd$NF)),
    tibble(outcome = "Entering", a = arm_of_entering, j = seq_len(sd$ND))
  ) %>%
    mutate(k = row_number())
  need <- read_csv(step_file("psis_pit.csv"), show_col_types = FALSE) %>%
    filter(k > 0.7) %>%
    mutate(key = paste(outcome, a))
  # the counts to score: those with Pareto k > 0.7, and an arm's mortality
  # wherever its 24 h fraction has k > 0.7 (they are simulated together)
  loo_units <- loo_units %>%
    mutate(
      need = paste(outcome, a) %in%
        need$key |
        (outcome == "Mortality" & paste("24 h share", a) %in% need$key)
    )
  cat("counts to score:", sum(loo_units$need), "of", nrow(loo_units), "\n")
  # the row of loo_units of observation `obs` (arm, or feeding or entering
  # observation) of an outcome
  unit_row <- function(outcome_name, obs) {
    loo_units$k[loo_units$outcome == outcome_name][match(
      obs,
      loo_units$j[loo_units$outcome == outcome_name]
    )]
  }
  stopifnot(length(observed_stats) == nrow(loo_units))

  # The integrated leave-one-out PITs of one posterior draw: the resampled
  # replicate statistics of every count scored (units x RR x mode, mode 1 the
  # count left out, 2 the full-data check), the effective sample sizes of the
  # weights, and each trial's weighted mean z_eps0, z_epsx (the check).
  one_draw <- function(draw) {
    # ---- the draw's parameters -----------------------------------------------
    # the draw's random effects as fitted, and its distributions with the
    # exposure, mortality background and 24 h fraction effects (lx, re0, ref)
    # set to zero: the effects proposed below are added back to the latter
    effects_fitted <- sim$re_fit(draw)
    effects_zeroed <- effects_fitted
    effects_zeroed$lx[] <- 0
    effects_zeroed$re0[] <- 0
    effects_zeroed$ref[] <- 0
    dist_zeroed <- sim$dist(draw, effects_zeroed)
    dist_fitted <- sim$dist(draw, effects_fitted)
    # the hazards without those effects: Hn0 the net's killing hazard, Hc0 the
    # chlorfenapyr hazard, Pf0 and Pd0 the pyrethroid (and PBO) parts of the
    # feeding and deterrence hazards; lf0 the logit 24 h fraction of deaths
    Hn0 <- dist_zeroed$Hn
    Hc0 <- dist_zeroed$Hc
    Pf0 <- dist_zeroed$Hf - dist_zeroed$Hc
    Pd0 <- dist_zeroed$Hd - dist_zeroed$Hc
    lf0 <- dist_zeroed$lf
    # the draw's parameters of the feeding, entering and mortality models
    # (conc_mortality: the Dirichlet-multinomial concentration of the deaths,
    # phi_det the negative binomial size of the entering counts)
    zeta_fc <- param_at_draw("zeta_fc", draw)
    zeta_dc <- param_at_draw("zeta_dc", draw)
    lam_fed <- param_at_draw("lam_fed", draw)
    lam_fed_c <- param_at_draw("lam_fed_c", draw)
    lam_det <- param_at_draw("lam_det", draw)
    lam_det_c <- param_at_draw("lam_det_c", draw)
    alpha <- param_at_draw("alpha", draw)
    rho_h <- param_at_draw("rho_h", draw)
    conc_mortality <- (1 - rho_h) / rho_h
    alpha_f <- param_at_draw("alpha_f", draw)[sd$hut_f]
    rho_fed <- param_at_draw("rho_fed", draw)[sd$hut_f]
    mu_c0 <- param_at_draw("mu_c0", draw)
    phi_det <- 1 / param_at_draw("isp_det", draw)^2
    # the standard deviations and standardised (z) values of the random effects:
    # r0, e0 mortality background (site, trial); rx, ex exposure (site, trial);
    # f the 24 h fraction (trial); r0f, e0f feeding baseline (site, trial); c0,
    # cs, ct entering baseline (block, site, trial)
    effect_sd <- c(
      r0 = param_at_draw("sigma_0", draw),
      e0 = param_at_draw("sigma_eps0", draw),
      rx = param_at_draw("sigma_x", draw),
      ex = param_at_draw("sigma_epsx", draw),
      f = param_at_draw("sigma_f", draw),
      r0f = param_at_draw("sigma_0f", draw),
      e0f = param_at_draw("sigma_eps0f", draw),
      c0 = param_at_draw("sigma_c0", draw),
      cs = param_at_draw("sigma_cs", draw),
      ct = param_at_draw("sigma_ct", draw)
    )
    effect_z <- list(
      r0 = param_at_draw("z_r0", draw),
      e0 = param_at_draw("z_eps0", draw),
      rx = param_at_draw("z_rx", draw),
      ex = param_at_draw("z_epsx", draw),
      f = param_at_draw("z_f", draw),
      r0f = param_at_draw("z_r0f", draw),
      e0f = param_at_draw("z_eps0f", draw),
      c0 = param_at_draw("z_c0", draw),
      cs = param_at_draw("z_cs", draw),
      ct = param_at_draw("z_ct", draw)
    )
    # ---- the likelihood of a site's counts under proposed effects ------------
    # one effect (proposals x units) for units with group ids `group_ids` (site,
    # trial or block): fitted, except that the group `group` takes the
    # proposals' column `effect`
    effect_draws <- function(proposals, effect, group_ids, group) {
      values <- repeat_by_draw(
        effect_sd[effect] * effect_z[[effect]][group_ids],
        M
      )
      if (effect %in% colnames(proposals)) {
        in_group <- group_ids == group
        values[, in_group] <- effect_sd[effect] * proposals[, effect]
      }
      values
    }
    # log-likelihood of every count at site `site` under the proposals (M rows,
    # columns named by effect) for trial `trial` and block `block`; returns the
    # site's arms and observations (ag, jf, jd), the fitted quantities and the
    # log likelihoods of each count, and their total per proposal (tot)
    site_loglik <- function(proposals, site, trial, block) {
      # the site's arms, and its feeding and entering observations
      site_arms <- which(site_of_arm == site)
      site_feeding_obs <- which(site_of_arm[arm_of_feeding] == site)
      site_entering_obs <- which(site_of_arm[arm_of_entering] == site)
      # mortality: the exposure (site and trial effects), the 72 h hazard L72
      # (background plus the net's killing hazard times exposure), the logit
      # 24 h fraction lf, and the log likelihood of each arm's deaths
      exposure <- exp(
        effect_draws(proposals, "rx", site_of_arm[site_arms], site) +
          effect_draws(proposals, "ex", trial_of_arm[site_arms], trial)
      )
      L72 <- exp(
        alpha +
          effect_draws(proposals, "r0", site_of_arm[site_arms], site) +
          effect_draws(proposals, "e0", trial_of_arm[site_arms], trial)
      ) +
        exposure * repeat_by_draw(Hn0[site_arms], M)
      lf <- repeat_by_draw(lf0[site_arms], M) +
        effect_draws(proposals, "f", trial_of_arm[site_arms], trial)
      ll_mort <- mort_ll(
        list(L72 = L72, lf = lf, rho_h = rho_h),
        lapply(sd[c("has24", "has72", "n_a", "x24", "x72")], \(field) {
          field[site_arms]
        })
      )
      m72 <- -expm1(-L72)
      frac_by_24h <- plogis(lf)
      # feeding and entering: nothing (zero columns) where the site has no such
      # observations
      p_fed <- ll_fed <- matrix(0, M, length(site_feeding_obs))
      mu_det <- ll_det <- matrix(0, M, length(site_entering_obs))
      # feeding: the probability of feeding, from the feeding baseline (site and
      # trial effects) and the net's feeding hazards times exposure (to the
      # powers zeta_fc), and the beta-binomial log likelihood of each fed count
      if (length(site_feeding_obs)) {
        exposure_obs <- exposure[,
          match(arm_of_feeding[site_feeding_obs], site_arms),
          drop = FALSE
        ]
        feeding_baseline <- exp(
          repeat_by_draw(alpha_f[site_feeding_obs], M) +
            effect_draws(
              proposals,
              "r0f",
              site_of_arm[arm_of_feeding[site_feeding_obs]],
              site
            ) +
            effect_draws(
              proposals,
              "e0f",
              trial_of_arm[arm_of_feeding[site_feeding_obs]],
              trial
            )
        )
        p_fed <- exp(
          -(feeding_baseline +
            lam_fed *
              power_or_zero(
                exposure_obs *
                  repeat_by_draw(Pf0[arm_of_feeding[site_feeding_obs]], M),
                zeta_fc[1]
              ) +
            lam_fed_c *
              power_or_zero(
                exposure_obs *
                  repeat_by_draw(Hc0[arm_of_feeding[site_feeding_obs]], M),
                zeta_fc[2]
              ))
        )
        ll_fed <- log_beta_binomial(
          repeat_by_draw(sd$y_f[site_feeding_obs], M),
          repeat_by_draw(sd$n_f[site_feeding_obs], M),
          p_fed,
          repeat_by_draw(
            (1 - rho_fed[site_feeding_obs]) / rho_fed[site_feeding_obs],
            M
          )
        )
      }
      # entering: the mean count, from the entering baseline (block, site and
      # trial effects), the hut-nights offset and the net's deterrence hazards
      # times exposure (to the powers zeta_dc), and the negative binomial log
      # likelihood of each count
      if (length(site_entering_obs)) {
        exposure_obs <- exposure[,
          match(arm_of_entering[site_entering_obs], site_arms),
          drop = FALSE
        ]
        entering_re <- effect_draws(
          proposals,
          "c0",
          sd$blk_d[site_entering_obs],
          block
        ) +
          effect_draws(
            proposals,
            "cs",
            site_of_arm[arm_of_entering[site_entering_obs]],
            site
          ) +
          effect_draws(
            proposals,
            "ct",
            trial_of_arm[arm_of_entering[site_entering_obs]],
            trial
          )
        mu_det <- exp(
          mu_c0 +
            entering_re +
            repeat_by_draw(sd$off_d[site_entering_obs], M) -
            (lam_det *
              power_or_zero(
                exposure_obs *
                  repeat_by_draw(Pd0[arm_of_entering[site_entering_obs]], M),
                zeta_dc[1]
              ) +
              lam_det_c *
                power_or_zero(
                  exposure_obs *
                    repeat_by_draw(Hc0[arm_of_entering[site_entering_obs]], M),
                  zeta_dc[2]
                ))
        )
        ll_det <- matrix(
          dnbinom(
            repeat_by_draw(sd$y_d[site_entering_obs], M),
            size = phi_det,
            mu = mu_det,
            log = TRUE
          ),
          M
        )
      }
      list(
        ag = site_arms,
        jf = site_feeding_obs,
        jd = site_entering_obs,
        m72 = m72,
        f = frac_by_24h,
        pf = p_fed,
        mud = mu_det,
        llm = ll_mort,
        llf = ll_fed,
        lld = ll_det,
        tot = rowSums(ll_mort) + rowSums(ll_fed) + rowSums(ll_det)
      )
    }
    # ---- proposals and resampling --------------------------------------------
    # M proposals of the standardised effects named in fitted_z (the draw's
    # fitted values), from the defensive mixture 0.5 N(0, 1) + 0.5 N(fitted z,
    # 0.5^2) per coordinate, and their log prior over proposal density (lw0)
    propose <- function(fitted_z) {
      from_prior <- matrix(runif(M * length(fitted_z)) < 0.5, M)
      proposals <- ifelse(
        from_prior,
        matrix(rnorm(M * length(fitted_z)), M),
        repeat_by_draw(fitted_z, M) +
          0.5 * matrix(rnorm(M * length(fitted_z)), M)
      )
      colnames(proposals) <- names(fitted_z)
      list(
        Z = proposals,
        lw0 = rowSums(dnorm(proposals, log = TRUE)) -
          rowSums(log(
            0.5 *
              dnorm(proposals) +
              0.5 * dnorm(proposals, repeat_by_draw(fitted_z, M), 0.5)
          ))
      )
    }
    # validation: the fitted effects as the only proposal reproduce the fitted
    # quantities.
    # Filled by resample_unit(): the resampled statistics of every unit scored
    # (units x RR x mode), the effective sample size of the weights, and each
    # trial's weighted mean z_eps0, z_epsx in mode 2 (the check).
    resampled_stats <- array(NA_real_, c(nrow(loo_units), RR, 2))
    ess <- matrix(NA_real_, nrow(loo_units), 2)
    z_trial_mean <- matrix(NA_real_, sd$T, 2)
    # weights each proposal by its prior over proposal density times the
    # likelihood of the site's counts, without the left-out count's own term
    # (mode 1, leave-one-out) or with it (mode 2, the check); resamples RR
    # proposals by the weights and simulates the units' statistics from them
    # (simulate_counts(): one vector of RR per unit)
    resample_unit <- function(
      proposal,
      site_terms,
      ll_left_out,
      unit_rows,
      simulate_counts
    ) {
      for (mode_idx in 1:2) {
        log_w <- proposal$lw0 +
          site_terms$tot -
          if (mode_idx == 1) ll_left_out else 0
        log_w[!is.finite(log_w)] <- -Inf
        weight <- exp(log_w - max(log_w))
        weight <- weight / sum(weight)
        resampled <- sample.int(M, RR, replace = TRUE, prob = weight)
        sims <- simulate_counts(resampled)
        for (i in seq_along(unit_rows)) {
          resampled_stats[unit_rows[i], , mode_idx] <<- sims[[i]]
        }
        ess[unit_rows, mode_idx] <<- 1 / sum(weight^2)
        if (
          length(unit_rows) &&
            loo_units$outcome[unit_rows[1]] == "Mortality" &&
            mode_idx == 2
        ) {
          z_trial_mean[trial_of_arm[loo_units$a[unit_rows[1]]], ] <<- c(
            sum(weight * proposal$Z[, "e0"]),
            sum(weight * proposal$Z[, "ex"])
          )
        }
      }
    }
    # ---- each trial: propose its effects and score its counts ----------------
    for (trial in unique(trial_of_arm)) {
      site <- site_of_arm[which(trial_of_arm == trial)[1]]
      trial_arms <- which(trial_of_arm == trial)
      if (trial == trial_of_arm[1]) {
        # decomposition check on the first trial: fitted effects reproduce
        # dist()
        fitted_z <- c(
          r0 = effect_z$r0[site],
          rx = effect_z$rx[site],
          e0 = effect_z$e0[trial],
          ex = effect_z$ex[trial],
          f = effect_z$f[trial]
        )
        fitted_only <- repeat_by_draw(fitted_z, M)
        colnames(fitted_only) <- names(fitted_z)
        fitted_terms <- site_loglik(fitted_only, site, trial, NA)
        stopifnot(
          max(abs(fitted_terms$m72[1, ] - dist_fitted$m72[fitted_terms$ag])) <
            1e-9,
          max(abs(fitted_terms$f[1, ] - dist_fitted$f[fitted_terms$ag])) < 1e-9,
          !length(fitted_terms$jf) ||
            max(abs(fitted_terms$pf[1, ] - dist_fitted$pf[fitted_terms$jf])) <
              1e-9,
          !length(fitted_terms$jd) ||
            max(abs(
              fitted_terms$mud[1, ] / dist_fitted$mud[fitted_terms$jd] - 1
            )) <
              1e-9
        )
      }
      # mortality (and the 24 h fraction): proposals of the site's and trial's
      # mortality background and exposure effects and the trial's 24 h fraction
      # effect, then each arm to score, its deaths simulated
      # (Dirichlet-multinomial)
      proposal <- propose(c(
        r0 = effect_z$r0[site],
        rx = effect_z$rx[site],
        e0 = effect_z$e0[trial],
        ex = effect_z$ex[trial],
        f = effect_z$f[trial]
      ))
      site_terms <- site_loglik(proposal$Z, site, trial, NA)
      for (arm in trial_arms[loo_units$need[unit_row(
        "Mortality",
        trial_arms
      )]]) {
        arm_col <- match(arm, site_terms$ag)
        unit_rows <- c(
          unit_row("Mortality", arm),
          if (reports_both[arm]) unit_row("24 h share", arm)
        )
        resample_unit(
          proposal,
          site_terms,
          site_terms$llm[, arm_col],
          unit_rows,
          function(resampled) {
            counts <- r_mortality(
              n[arm],
              site_terms$f[resampled, arm_col],
              site_terms$m72[resampled, arm_col],
              conc_mortality
            )
            c(
              list(
                if (only_24h[arm]) {
                  hazard_stat(n[arm] - counts$d24, n[arm])
                } else {
                  hazard_stat(n[arm] - counts$d24 - counts$d2472, n[arm])
                }
              ),
              if (reports_both[arm]) {
                list(fraction_24h_stat(counts$d24, counts$d2472))
              }
            )
          }
        )
      }
      # feeding: proposals of the feeding baseline and exposure effects, then
      # each feeding count to score, simulated (beta-binomial)
      trial_feeding_obs <- which(trial_of_arm[arm_of_feeding] == trial)
      trial_feeding_obs <- trial_feeding_obs[loo_units$need[unit_row(
        "Feeding",
        trial_feeding_obs
      )]]
      if (length(trial_feeding_obs)) {
        proposal <- propose(c(
          r0f = effect_z$r0f[site],
          e0f = effect_z$e0f[trial],
          rx = effect_z$rx[site],
          ex = effect_z$ex[trial]
        ))
        site_terms <- site_loglik(proposal$Z, site, trial, NA)
        for (obs in trial_feeding_obs) {
          obs_col <- match(obs, site_terms$jf)
          resample_unit(
            proposal,
            site_terms,
            site_terms$llf[, obs_col],
            unit_row("Feeding", obs),
            function(resampled) {
              list(hazard_stat(
                r_fed(
                  sd$n_f[obs],
                  site_terms$pf[resampled, obs_col],
                  (1 - rho_fed[obs]) / rho_fed[obs]
                ),
                sd$n_f[obs]
              ))
            }
          )
        }
      }
      # entering, by experiment block: proposals of the block's, site's and
      # trial's entering baseline and the exposure effects, then each entering
      # count to score, simulated (negative binomial)
      for (block in unique(sd$blk_d[
        trial_of_arm[arm_of_entering] == trial &
          loo_units$need[unit_row("Entering", seq_len(sd$ND))]
      ])) {
        block_entering_obs <- which(
          trial_of_arm[arm_of_entering] == trial & sd$blk_d == block
        )
        proposal <- propose(c(
          c0 = effect_z$c0[block],
          cs = effect_z$cs[site],
          ct = effect_z$ct[trial],
          rx = effect_z$rx[site],
          ex = effect_z$ex[trial]
        ))
        site_terms <- site_loglik(proposal$Z, site, trial, block)
        for (obs in block_entering_obs[loo_units$need[unit_row(
          "Entering",
          block_entering_obs
        )]]) {
          obs_col <- match(obs, site_terms$jd)
          resample_unit(
            proposal,
            site_terms,
            site_terms$lld[, obs_col],
            unit_row("Entering", obs),
            function(resampled) {
              list(entry_stat(
                rnbinom(
                  RR,
                  size = phi_det,
                  mu = site_terms$mud[resampled, obs_col]
                ),
                sd$off_d[obs]
              ))
            }
          )
        }
      }
    }
    list(Yr = resampled_stats, ess = ess, zm = z_trial_mean)
  }
  # S posterior draws, scored in parallel
  set.seed(2026)
  draws <- sample(sim$ndraw, S)
  start_time <- Sys.time()
  draw_results <- mclapply(
    draws,
    function(draw) {
      tryCatch(one_draw(draw), error = function(e) conditionMessage(e))
    },
    mc.cores = CORES,
    mc.preschedule = FALSE,
    mc.set.seed = TRUE
  )
  failed <- which(!vapply(draw_results, is.list, logical(1)))
  if (length(failed)) {
    cat("failed draws:", draws[failed], "\n")
    print(unique(unlist(draw_results[failed])))
    stop("draws failed")
  }
  cat(
    "draws:",
    S,
    "in",
    round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 1),
    "min\n"
  )
  # the randomised PIT of each unit scored against its S x RR replicates, in
  # each mode (loo: the count left out; full: the check), and the effective
  # sample sizes of the weights
  pit_of <- function(y, replicates) {
    (sum(replicates < y) + runif(1) * sum(replicates == y)) / length(replicates)
  }
  pit_results <- map_dfr(1:2, function(mode_idx) {
    stats <- do.call(
      cbind,
      lapply(draw_results, function(result) result$Yr[,, mode_idx])
    )
    ess_by_draw <- sapply(draw_results, function(result) result$ess[, mode_idx])
    loo_units %>%
      mutate(
        mode = c("loo", "full")[mode_idx],
        pit = vapply(
          seq_len(nrow(loo_units)),
          function(i) {
            if (loo_units$need[i]) {
              pit_of(observed_stats[i], stats[i, ])
            } else {
              NA_real_
            }
          },
          numeric(1)
        ),
        ess_med = apply(ess_by_draw, 1, median, na.rm = TRUE),
        ess_p05 = apply(ess_by_draw, 1, quantile, 0.05, na.rm = TRUE)
      )
  }) %>%
    filter(need) %>%
    select(-need)
  write_step(pit_results, "loo_integrated.csv")
  options(width = 200)
  print(
    pit_results %>%
      group_by(outcome, mode) %>%
      summarise(
        units = n(),
        sd_z = round(sd(pit_z(pit)), 2),
        ks_p = signif(ks_p(pit), 2),
        ess_median = round(median(ess_med)),
        ess_low = round(quantile(ess_med, 0.05)),
        .groups = "drop"
      ) %>%
      as.data.frame()
  )
  # the check: the full-data weights reproduce the MCMC posterior means of each
  # trial's z_eps0, z_epsx
  z_mean_is <- Reduce(`+`, lapply(draw_results, `[[`, "zm")) / S
  mcmc_mean <- function(param) {
    colMeans(param_at_draw(param, seq_len(sim$ndraw)))
  }
  cat(
    "full-data IS vs MCMC posterior means: z_eps0 cor",
    round(cor(z_mean_is[, 1], mcmc_mean("z_eps0"), use = "complete.obs"), 3),
    "; z_epsx cor",
    round(cor(z_mean_is[, 2], mcmc_mean("z_epsx"), use = "complete.obs"), 3),
    "\n"
  )
}

# ---- check panel -------------------------------------------------------------
# Posterior predictive checks of the final hut model at the level of a new
# trial, with every replicate simulated from the full model at once. For each of
# R posterior draws: new site effects (shared by the trials of a site), trial
# and experiment-block effects drawn from their fitted distributions (product,
# k, net age and era as fitted), then every count of every arm
# (R/hut_model_functions.R). Statistics are raw-data estimates, computed in the
# same way from the observed and from each replicate dataset:
#   arm hazards: mortality -log((survivors + 0.5) / (n + 1)) at 72 h (24 h if 72
#     h not reported); feeding -log((fed + 0.5) / (n + 1)); entering
#     log((entered + 0.5) / hut-nights); feeding success (fed and alive per
#     hut-night, as the model treats them: entering rate x P(fed) x P(survive))
#     log rate = entering - feeding - mortality.
# Families of statistics:
#   Arm: each arm's statistic (level: site, trial and exposure effects and the
#     net together)
#   Against control: each treated arm minus its experiment's untreated arm
#     (block; one block per trial for arms with no behavioural counts): killing
#     hazard, feeding hazard, deterrence (minus the log entering ratio) and log
#     feeding-success ratio; mortality at the timepoint both arms report (72 h
#     preferred)
#   Between nets: two treated arms of different types in the same trial and of
#     the same net age: the log ratio of their insecticide hazards, first over
#     second (PBO / pyrethroid-only, dual-AI / pyrethroid-only, dual-AI / PBO),
#     each insecticide hazard the arm's hazard minus that of its experiment's
#     untreated arm (killing, feeding) or the log entering ratio to it
#     (deterrence), floored at hazard_floor = 0.02 before the log (arms doing no
#     better than their control); a ratio, so the trial's exposure, which
#     multiplies both, cancels
#   Aged vs new: the same log ratio, an aged arm over a new arm of the same type
#     and product in the same trial
#   Counts left out (the error model): each count's statistic against its
#     leave-one-out predictive distribution: PSIS (the loo stage) where the
#     count's Pareto k <= 0.7, else integrated leave-one-out (the loo stage, its
#     trial's effects redrawn and weighted by the site's other counts); both
#     must have been run. The replicates kept for these units (pred) are counts
#     given the draw's fitted effects. Leave-one-out PITs are close to
#     independent uniform under the model, so the null of these tests uses
#     independent uniforms (one per unit, shared across the tests that contain
#     it). Outcomes: mortality, feeding, entering, and the 24 h fraction
#     log((24 h deaths + 0.5) / (24-72 h deaths + 0.5)) of arms reporting both;
#     one value per count (no averaging).
# Tests: Kolmogorov-Smirnov of the PITs of a family x outcome, overall and by
# every grouping variable (net type or pair, region, hut design, era, dominant
# species, data source, pyrethroid, net age, mortality timepoints reported,
# bioassay mortality k in thirds). Statistics of one site share its effects, so
# each test averages its statistics within site, in the observed data and in
# every replicate alike, and takes one PIT per site (randomised for ties)
# against the replicates: one conditionally independent value per site; tests
# need >= 3 sites.
# Null distribution: RN null datasets, each simulated from one posterior draw
# with new effects, its site PITs taken against M further datasets from the same
# draw (new effects each), then the same tests: it carries the overlap of groups
# and any dependence left, but not the parameter uncertainty, which every
# statistic of a dataset shares (against the posterior predictive, PITs of a
# dataset simulated from one draw all lean the same way).
# Per test, the calibrated 0.05 threshold is the 5% quantile of its null
# p-values; the familywise (min-p) threshold is the 5% quantile of the smallest
# null p-value over the primary tests (below), the others being exploratory.
# Reads temporary/hut_model/results/psis_pit.csv and loo_integrated.csv; writes
# temporary/hut_model/results/check_panel.csv (and a copy in STATS).
if (stage == "panel") {
  # R replicate datasets; RN null datasets, each with M further datasets (header
  # above); and a check that the fitted effects of two draws reproduce their
  # saved hazards and log likelihoods
  R <- 2000
  RN <- 500
  M <- 300
  sim$check(c(1, 4000))

  # ---- arms, units and their statistics --------------------------------------
  # arm and trial attributes: the grouping variables of the tests (k_mean_arm,
  # each treated arm's posterior mean bioassay mortality k, in thirds)
  tables <- hut_tables()
  arms <- tables$arms
  stopifnot(nrow(arms) == A)
  k_mean_arm <- rep(NA_real_, A)
  k_mean_arm[sd$type_a > 0] <- colMeans(sim$D$k)[sd$lat_a[sd$type_a > 0]]
  k_thirds <- quantile(k_mean_arm, c(1, 2) / 3, na.rm = TRUE)
  arm_attributes <- arms %>%
    transmute(
      a = row_number(),
      arm_id,
      trial,
      product,
      pyrethroid = coalesce(pyrethroid, "none"),
      type = c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")[sd$type_a + 1],
      age = if_else(sd$age_a > 0, "Aged", "New"),
      reported = case_when(
        sd$has24 == 1 & sd$has72 == 1 ~ "24 and 72 h",
        sd$has72 == 1 ~ "72 h only",
        TRUE ~ "24 h only"
      ),
      kband = case_when(
        is.na(k_mean_arm) ~ "untreated",
        k_mean_arm < k_thirds[1] ~ "k lowest third",
        k_mean_arm < k_thirds[2] ~ "k middle third",
        TRUE ~ "k highest third"
      )
    ) %>%
    left_join(
      tables$trials %>% select(trial, site, year, hut_design, dominant_species),
      by = "trial"
    ) %>%
    mutate(
      region = if_else(
        sd$east_s[sd$site_t[sd$trial_a]] == 1,
        "East",
        "West and Central"
      ),
      hut = coalesce(hut_design, "Not known"),
      era = if_else(year < 2015, "Before 2015", "2015 on"),
      species = coalesce(dominant_species, "Not known"),
      source = if_else(str_detect(trial, "^Nash"), "Nash et al.", "Later")
    )
  # each arm's experiment block (from its feeding or entering observations), and
  # its feeding and entering observations
  arm_block <- rep(NA_integer_, A)
  arm_block[sd$a_f] <- sd$blk_f
  arm_block[sd$a_d] <- sd$blk_d
  # arms with no behavioural counts: one block per trial
  arm_block <- ifelse(is.na(arm_block), 10000L + sd$trial_a, arm_block)
  feeding_obs_of_arm <- rep(NA_integer_, A)
  feeding_obs_of_arm[sd$a_f] <- seq_len(sd$NF) # arm -> feeding observation
  entering_obs_of_arm <- rep(NA_integer_, A)
  entering_obs_of_arm[sd$a_d] <- seq_len(sd$ND) # arm -> entering observation

  # arm-level raw statistics from counts (d24, d72 deaths; fed; entered), NA
  # where not reported
  arm_stats <- function(d24, d72, fed, ent) {
    n_arm <- sd$n_a
    hazard_72h <- ifelse(sd$has72 == 1, hazard_stat(n_arm - d72, n_arm), NA)
    hazard_24h <- ifelse(sd$has24 == 1, hazard_stat(n_arm - d24, n_arm), NA)
    feeding_hazard <- rep(NA, A)
    feeding_hazard[sd$a_f] <- hazard_stat(fed, sd$n_f)
    log_entry <- rep(NA, A)
    log_entry[sd$a_d] <- entry_stat(ent, sd$off_d)
    log_ratio_24h <- ifelse(
      sd$has24 == 1 & sd$has72 == 1,
      fraction_24h_stat(d24, d72 - d24),
      NA
    )
    list(
      H72 = hazard_72h,
      H24 = hazard_24h,
      Fh = feeding_hazard,
      Er = log_entry,
      Sh = log_ratio_24h
    )
  }
  observed_arm_stats <- arm_stats(
    sd$n_a - sd$x24,
    sd$n_a - sd$x72,
    sd$y_f,
    sd$y_d
  )

  # statistic units: family, outcome, the arms (a1 minus a2 for contrasts), the
  # mortality timepoint (tp). add_units() gives the units of arm a1 (or of the
  # contrast a1 minus a2): one per outcome that both arms report
  units <- list()
  add_units <- function(family, a1, a2 = NA_integer_) {
    tp <- if (is.na(a2)) {
      if_else(sd$has72[a1] == 1, "72", "24")
    } else {
      case_when(
        sd$has72[a1] == 1 & sd$has72[a2] == 1 ~ "72",
        sd$has24[a1] == 1 & sd$has24[a2] == 1 ~ "24",
        TRUE ~ NA_character_
      )
    }
    has_feeding <- !is.na(feeding_obs_of_arm[a1]) &
      (is.na(a2) | !is.na(feeding_obs_of_arm[a2]))
    has_entering <- !is.na(entering_obs_of_arm[a1]) &
      (is.na(a2) | !is.na(entering_obs_of_arm[a2]))
    unit <- tibble(family = family, a1, a2, tp)
    bind_rows(
      if (!is.na(tp)) mutate(unit, outcome = "Mortality"),
      if (has_feeding) mutate(unit, outcome = "Feeding"),
      if (has_entering) mutate(unit, outcome = "Entering"),
      if (!is.na(tp) && has_feeding && has_entering) {
        mutate(unit, outcome = "Feeding success")
      }
    )
  }
  # the families of units: each arm's statistics ...
  for (a in seq_len(A)) {
    units[[length(units) + 1]] <- add_units("Arm", a)
  }
  # ... each count left out (no feeding success; the 24 h fraction of arms
  # reporting both times) ...
  left_out_family <- "Counts left out"
  for (a in seq_len(A)) {
    units[[length(units) + 1]] <- add_units(left_out_family, a) %>%
      filter(outcome != "Feeding success")
    if (sd$has24[a] == 1 && sd$has72[a] == 1) {
      units[[length(units) + 1]] <- tibble(
        family = left_out_family,
        a1 = a,
        a2 = NA_integer_,
        tp = "72",
        outcome = "24 h share"
      )
    }
  }
  # each arm's own experiment control: the untreated arm of its block, if it has
  # exactly one
  arm_control <- function(arm) {
    untreated <- which(arm_block == arm_block[arm] & sd$type_a == 0)
    if (length(untreated) == 1) untreated else NA_integer_
  }
  # ... each treated arm against its control ...
  for (a in which(sd$type_a > 0)) {
    if (!is.na(arm_control(a))) {
      units[[length(units) + 1]] <- add_units(
        "Against control",
        a,
        arm_control(a)
      )
    }
  }
  # ... between nets: two treated arms of different types (net types 1
  # pyrethroid-only, 2 PBO, 3 dual-AI; first over second) in the same trial and
  # of the same net age ...
  type_pairs <- list(c(2, 1), c(3, 1), c(3, 2))
  for (trial_id in unique(sd$trial_a)) {
    for (pair in type_pairs) {
      arms1 <- which(sd$trial_a == trial_id & sd$type_a == pair[1])
      arms2 <- which(sd$trial_a == trial_id & sd$type_a == pair[2])
      for (a1 in arms1) {
        for (a2 in arms2) {
          if (sd$age_a[a1] == sd$age_a[a2]) {
            units[[length(units) + 1]] <- add_units("Between nets", a1, a2)
          }
        }
      }
    }
  }
  # ... and each aged arm against a new arm of the same type and product in the
  # same trial
  for (a1 in which(sd$type_a > 0 & sd$age_a > 0)) {
    arms2 <- which(
      sd$trial_a == sd$trial_a[a1] &
        sd$type_a == sd$type_a[a1] &
        sd$age_a == 0 &
        arms$product == arms$product[a1]
    )
    for (a2 in arms2) {
      units[[length(units) + 1]] <- add_units("Aged vs new", a1, a2)
    }
  }
  # ratio families: each arm's own experiment control, which must report the
  # same mortality timepoint and the outcome
  stat_units <- bind_rows(units) %>%
    mutate(
      c1 = map_int(a1, arm_control),
      c2 = map_int(a2, \(a) if (is.na(a)) NA_integer_ else arm_control(a))
    )
  ratio_families <- c("Between nets", "Aged vs new")
  # whether a control arm reports the unit's outcome (for mortality, at the
  # unit's timepoint)
  control_reports <- function(control, outcome, tp) {
    !is.na(control) &
      case_when(
        outcome == "Mortality" ~ if_else(
          tp == "72",
          sd$has72[control] == 1,
          sd$has24[control] == 1
        ),
        outcome == "Feeding" ~ !is.na(feeding_obs_of_arm[control]),
        outcome == "Entering" ~ !is.na(entering_obs_of_arm[control]),
        TRUE ~ FALSE
      )
  }
  stat_units <- stat_units %>%
    filter(
      !family %in% ratio_families |
        (control_reports(c1, outcome, tp) & control_reports(c2, outcome, tp))
    ) %>%
    mutate(u = row_number())
  # the floor of the insecticide hazards before the log ratio (ratio families)
  hazard_floor <- 0.02
  cat("statistics:", nrow(stat_units), "\n")
  print(
    count(stat_units, family, outcome) %>%
      pivot_wider(names_from = outcome, values_from = n)
  )

  # statistic of every unit from arm statistics (sign: contrasts as effects,
  # larger = stronger net effect for killing, feeding and deterrence; feeding
  # success as the log ratio, more negative = more protection)
  unit_stats <- function(arm_values) {
    # the mortality hazards of the unit's arms (a1, a2) and of their controls
    # (c1, c2) at the unit's timepoint, and the arms' log feeding success
    # (entering - feeding - mortality)
    hazard1 <- ifelse(
      stat_units$tp == "72",
      arm_values$H72[stat_units$a1],
      arm_values$H24[stat_units$a1]
    )
    hazard2 <- ifelse(
      stat_units$tp == "72",
      arm_values$H72[stat_units$a2],
      arm_values$H24[stat_units$a2]
    )
    success1 <- arm_values$Er[stat_units$a1] -
      arm_values$Fh[stat_units$a1] -
      hazard1
    success2 <- arm_values$Er[stat_units$a2] -
      arm_values$Fh[stat_units$a2] -
      hazard2
    is_level <- stat_units$family %in% c("Arm", left_out_family)
    hazard_control1 <- ifelse(
      stat_units$tp == "72",
      arm_values$H72[stat_units$c1],
      arm_values$H24[stat_units$c1]
    )
    hazard_control2 <- ifelse(
      stat_units$tp == "72",
      arm_values$H72[stat_units$c2],
      arm_values$H24[stat_units$c2]
    )
    insecticide_log_ratio <- function(hazard1, hazard2) {
      log(pmax(hazard1, hazard_floor)) - log(pmax(hazard2, hazard_floor))
    }
    # ratio families: the log ratio of the two arms' insecticide hazards (each
    # minus its control's; deterrence: the log entering ratio to the control)
    ratio <- case_when(
      stat_units$outcome == "Mortality" ~ insecticide_log_ratio(
        hazard1 - hazard_control1,
        hazard2 - hazard_control2
      ),
      stat_units$outcome == "Feeding" ~ insecticide_log_ratio(
        arm_values$Fh[stat_units$a1] - arm_values$Fh[stat_units$c1],
        arm_values$Fh[stat_units$a2] - arm_values$Fh[stat_units$c2]
      ),
      stat_units$outcome == "Entering" ~ insecticide_log_ratio(
        arm_values$Er[stat_units$c1] - arm_values$Er[stat_units$a1],
        arm_values$Er[stat_units$c2] - arm_values$Er[stat_units$a2]
      ),
      TRUE ~ NA_real_
    )
    # the other families: the arm's statistic (Arm, Counts left out), or a1
    # minus a2 (against control; deterrence and feeding success signed as
    # effects)
    if_else(
      stat_units$family %in% ratio_families,
      ratio,
      case_when(
        stat_units$outcome == "24 h share" ~ arm_values$Sh[stat_units$a1],
        stat_units$outcome == "Mortality" ~ if_else(
          is_level,
          hazard1,
          hazard1 - hazard2
        ),
        stat_units$outcome == "Feeding" ~ if_else(
          is_level,
          arm_values$Fh[stat_units$a1],
          arm_values$Fh[stat_units$a1] - arm_values$Fh[stat_units$a2]
        ),
        stat_units$outcome == "Entering" ~ if_else(
          is_level,
          arm_values$Er[stat_units$a1],
          -(arm_values$Er[stat_units$a1] - arm_values$Er[stat_units$a2])
        ),
        TRUE ~ if_else(is_level, success1, success1 - success2)
      )
    )
  }
  y_obs <- unit_stats(observed_arm_stats)
  stopifnot(all(is.finite(y_obs)))

  # ---- replicates ------------------------------------------------------------
  # replicates: new sites, trials, arms and blocks for each of R posterior
  # draws, all counts simulated together
  set.seed(2026)
  draws <- sample(sim$ndraw, R)
  # The statistics of every unit in one replicate dataset of a draw: new
  # effects, except for the counts left out (counts given fitted effects: a
  # second dataset from the same draw with its fitted effects).
  is_left_out <- stat_units$family == left_out_family
  simulate_unit_stats <- function(draw) {
    stats_with_effects <- function(effects) {
      counts <- sim$simulate(sim$dist(draw, effects))
      unit_stats(arm_stats(
        counts$d24,
        counts$d24 + counts$d2472,
        counts$fed,
        counts$ent
      ))
    }
    ifelse(
      is_left_out,
      stats_with_effects(sim$re_fit(draw)),
      stats_with_effects(sim$re_new(draw))
    )
  }
  start_time <- Sys.time()
  replicate_stats <- do.call(
    cbind,
    mclapply(draws, simulate_unit_stats, mc.cores = CORES, mc.set.seed = TRUE)
  ) # units x R
  cat(
    "replicates:",
    R,
    "in",
    round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 1),
    "min\n"
  )

  # ---- tests -----------------------------------------------------------------
  # tests: a family x outcome, overall and by each grouping variable. Statistics
  # of one site share its effects, so each test averages its statistics within
  # site (the same in every replicate) and takes one PIT per site: conditionally
  # independent values, one per site.
  # The grouping variables: each unit takes those of its first arm (a1), its
  # type being the pair of net types for between nets; untreated_hut groups the
  # untreated arms by hut design.
  group_vars <- c(
    "type",
    "region",
    "hut",
    "era",
    "species",
    "source",
    "pyrethroid",
    "age",
    "reported",
    "kband",
    "untreated_hut"
  )
  stat_units <- stat_units %>%
    left_join(
      arm_attributes %>% rename_with(~ paste0(.x, "1"), -a),
      by = c(a1 = "a")
    ) %>%
    mutate(
      type = if_else(
        family == "Between nets",
        paste(type1, "/", arm_attributes$type[a2]),
        type1
      )
    ) # net type, or pair
  for (group_var in setdiff(group_vars, c("type", "untreated_hut"))) {
    stat_units[[group_var]] <- stat_units[[paste0(group_var, "1")]]
  }
  stat_units$untreated_hut <- if_else(
    stat_units$family == "Arm" & stat_units$type1 == "Untreated",
    stat_units$hut1,
    NA_character_
  ) # baseline by hut design
  # every test of a family x outcome: all its units, then the units of each
  # level of each grouping variable (idx: their rows of stat_units), with the
  # site of each unit (each arm its own site for the counts left out) and the
  # number of sites (n)
  tests <- stat_units %>%
    group_by(family, outcome) %>%
    group_modify(function(unit_group, group_key) {
      groupings <- list(tibble(
        var = "All",
        level = "All",
        idx = list(unit_group$u)
      ))
      for (group_var in group_vars) {
        groupings <- c(
          groupings,
          list(
            unit_group %>%
              group_by(level = .data[[group_var]]) %>%
              summarise(idx = list(u), .groups = "drop") %>%
              filter(!is.na(level)) %>%
              mutate(var = group_var)
          )
        )
      }
      bind_rows(groupings)
    }) %>%
    ungroup() %>%
    mutate(key = map_chr(idx, ~ paste(sort(.x), collapse = ","))) %>%
    distinct(family, outcome, key, .keep_all = TRUE) %>%
    # a grouping that repeats a group already tested adds nothing
    select(-key) %>%
    mutate(
      site = map(
        idx,
        ~ factor(if_else(
          stat_units$family[.x] == left_out_family,
          paste("arm", stat_units$a1[.x]),
          stat_units$site1[.x]
        ))
      ),
      n_units = lengths(idx),
      n = map_int(site, nlevels)
    ) %>%
    filter(n >= 3)
  # primary tests, one set per model component, which carry the familywise
  # threshold; the rest are exploratory (calibrated 0.05 only):
  #   error model: counts given fitted effects, each outcome (mortality, 24 h
  #     fraction, feeding, entering) by net type
  #   baseline: untreated arms, each outcome (mortality, feeding, entering), all
  #     sites and by hut design
  #   exposure: against control, each outcome by net type and by era
  #   net structure: between nets, each outcome by pair; aged vs new, each
  #     outcome
  main_outcomes <- c("Mortality", "Feeding", "Entering")
  tests <- tests %>%
    mutate(
      component = case_when(
        family == left_out_family &
          var == "type" &
          outcome %in% c(main_outcomes, "24 h share") ~ "Error model",
        family == "Arm" &
          ((var == "type" & level == "Untreated") | var == "untreated_hut") &
          outcome %in% main_outcomes ~ "Baseline",
        family == "Against control" &
          var %in% c("type", "era") &
          outcome %in% main_outcomes ~ "Exposure",
        family == "Between nets" &
          var == "type" &
          outcome %in% main_outcomes ~ "Net structure",
        family == "Aged vs new" &
          var == "All" &
          outcome %in% main_outcomes ~ "Net structure"
      ),
      primary = !is.na(component)
    )
  cat("tests:", nrow(tests), "; primary:", sum(tests$primary), "\n")

  # ---- PITs, null distribution and thresholds --------------------------------
  # a test's statistics (rows of `values`, columns datasets) averaged within
  # site, and the randomised PIT of each value of y against its row of
  # replicates
  site_means <- function(values, test) {
    rows <- tests$idx[[test]]
    sites <- tests$site[[test]]
    rowsum(values[rows, , drop = FALSE], sites) / as.vector(table(sites))
  }
  pit_of <- function(y, replicates) {
    (rowSums(replicates < y) + runif(length(y)) * rowSums(replicates == y)) /
      ncol(replicates)
  }
  set.seed(7)
  # leave-one-out PITs of the error-model units: PSIS where Pareto k <= 0.7,
  # else integrated
  psis_pits <- read_csv(step_file("psis_pit.csv"), show_col_types = FALSE)
  integrated_pits <- read_csv(
    step_file("loo_integrated.csv"),
    show_col_types = FALSE
  ) %>%
    filter(mode == "loo")
  loo_pits <- psis_pits %>%
    left_join(
      integrated_pits %>% select(outcome, a, pit_i = pit),
      by = c("outcome", "a")
    ) %>%
    mutate(
      pit_loo = if_else(k <= 0.7, pit, pit_i),
      method = if_else(k <= 0.7, "PSIS", "integrated")
    )
  stopifnot(!anyNA(loo_pits$pit_loo))
  unit_match <- match(
    paste(stat_units$outcome, stat_units$a1),
    paste(loo_pits$outcome, loo_pits$a)
  )
  loo_pit <- if_else(
    stat_units$family == left_out_family,
    loo_pits$pit_loo[unit_match],
    NA_real_
  )
  stopifnot(!anyNA(loo_pit[stat_units$family == left_out_family]))
  cat(
    "error-model units: PSIS",
    sum(loo_pits$method == "PSIS"),
    "; integrated (Pareto k > 0.7)",
    sum(loo_pits$method == "integrated"),
    "\n"
  )
  site_ordered_units <- function(test) {
    rows <- tests$idx[[test]]
    rows[order(paste("arm", stat_units$a1[rows]))]
  } # the units in the order of the test's site levels
  # each test's PITs: the leave-one-out PITs of its counts left out, otherwise
  # each site's mean observed statistic against its mean in the R replicates;
  # and the Kolmogorov-Smirnov p-value of the PITs
  tests$pit <- lapply(seq_len(nrow(tests)), function(test) {
    if (tests$family[test] == left_out_family) {
      loo_pit[site_ordered_units(test)]
    } else {
      pit_of(
        site_means(matrix(y_obs), test)[, 1],
        site_means(replicate_stats, test)
      )
    }
  })
  tests$p <- vapply(tests$pit, ks_p, numeric(1))
  # null: RN datasets, each from one posterior draw with new effects, its site
  # PITs against M datasets from the same draw
  null_p_values <- function(draw) {
    null_stats <- vapply(
      seq_len(M + 1),
      function(i) simulate_unit_stats(draw),
      numeric(nrow(stat_units))
    )
    uniforms <- runif(nrow(stat_units))
    # per test: uniform PITs of the counts left out (one per unit); otherwise
    # the first dataset's site means against those of the M others
    vapply(
      seq_len(nrow(tests)),
      function(test) {
        if (tests$family[test] == left_out_family) {
          ks_p(uniforms[tests$idx[[test]]])
        } else {
          site_stats <- site_means(null_stats, test)
          ks_p(pit_of(site_stats[, 1], site_stats[, -1, drop = FALSE]))
        }
      },
      numeric(1)
    )
  }
  start_time <- Sys.time()
  null_p <- do.call(
    cbind,
    mclapply(
      sample(sim$ndraw, RN),
      null_p_values,
      mc.cores = CORES,
      mc.set.seed = TRUE
    )
  ) # tests x RN
  cat(
    "null datasets:",
    RN,
    "x",
    M + 1,
    "in",
    round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 1),
    "min\n"
  )
  # the calibrated 0.05 threshold of each test and the familywise threshold;
  # each test fails or passes
  tests$thr05 <- apply(null_p, 1, quantile, 0.05)
  familywise_threshold <- unname(quantile(
    apply(null_p[tests$primary, , drop = FALSE], 2, min),
    0.05
  )) # familywise over the primary tests
  tests <- tests %>%
    mutate(
      fail = factor(
        case_when(
          primary & p < familywise_threshold ~ "Fails (adjusted)",
          p < thr05 ~ "Fails (0.05, calibrated)",
          TRUE ~ "Passes"
        ),
        c("Passes", "Fails (0.05, calibrated)", "Fails (adjusted)")
      ),
      mean_z = vapply(pit, \(u) mean(pit_z(u)), numeric(1))
    )
  write_step(
    tests %>%
      select(-idx, -site, -pit) %>%
      mutate(thr_adj = familywise_threshold),
    "check_panel.csv"
  )
  cat(
    "\n==",
    FIT,
    ": familywise threshold",
    signif(familywise_threshold, 3),
    "over",
    sum(tests$primary),
    "primary tests\n"
  )
  options(width = 200)
  print(
    tests %>%
      filter(primary) %>%
      transmute(
        component,
        family,
        outcome,
        var,
        level,
        sites = n,
        p = signif(p, 2),
        thr05 = signif(thr05, 2),
        fail
      ) %>%
      as.data.frame()
  )
  print(
    tests %>%
      filter(var == "All") %>%
      transmute(
        family,
        outcome,
        sites = n,
        units = n_units,
        p = signif(p, 2),
        thr05 = signif(thr05, 2),
        fail
      ) %>%
      as.data.frame()
  )
  cat("\nfailing groups (calibrated 0.05 or adjusted):\n")
  print(
    tests %>%
      filter(fail != "Passes", var != "All") %>%
      arrange(p) %>%
      transmute(
        family,
        outcome,
        var,
        level,
        sites = n,
        units = n_units,
        mean_z = round(mean_z, 2),
        p = signif(p, 2),
        thr05 = signif(thr05, 2),
        fail
      ) %>%
      as.data.frame()
  )
}
