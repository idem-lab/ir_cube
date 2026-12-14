# The emulator of the simulations behind Fig. 5 (#75) and the effectiveness
# curves read from it, one stage per call, from the repository root:
#   Rscript R/net_sim_emulator.R fit
#       the emulator, fitted to the runs (R/net_sim_runs.R; with OpenBLAS, about
#       70 minutes)
#   Rscript R/net_sim_emulator.R curves <east | west>
#       each region's effectiveness curves and break-even k* (OpenBLAS)
#   Rscript R/net_sim_emulator.R ratio_panel
#       the data of Fig. 5's ratio panel (B)
source("R/net_sim_functions.R")
suppressMessages({
  library(tidyverse)
  library(mgcv)
})
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
stopifnot(stage %in% c("fit", "curves", "ratio_panel"))

# ---- the emulator ------------------------------------------------------------
# The emulator of the simulations (R/net_sim_setup.R design; runs in
# temporary/hut_model/sim/runs), per stratum. EIR is the no-intervention EIR
# throughout: malariasimulation's init_EIR, the EIR at equilibrium without
# vector control, which fixes the mosquito population for the whole run (the EIR
# during and after the history is lower, an output)
#   effect      y = log(cases with the switch's campaign / cases without it,
#               branch 0 of the same burn-in), a tensor-product smooth of log
#               EIR, the bioassay mortality k (which sets the history's nets),
#               the new net's feeding success s = s_n0, the fraction of blocked
#               attempts killed q = dn0 / (dn0 + rn0), log gamman and rnm:
#               te(log_eir, k, s_n0, q_kill, log_g, rnm), cubic regression
#               splines, basis effect_basis, fitted for speed by fast REML with
#               discretised covariates (bam(), method fREML, discrete), or by
#               gam()'s REML where bam() does not converge
#   prevalence  logit PfPR2-10 without nets (R/net_sim_runs.R no_nets: the
#               annual mean in the last year), a smooth of log EIR fitted to the
#               stratum's no-net runs: s(log_eir), cubic regression spline,
#               basis 10, REML. It takes prevalence without vector control (a
#               map cell's PfPR in 2000, or a prevalence level) to the log EIR
#               of the simulations
#   baseline    log cases per person per year without the switch's campaign
#               (branch 0, with the history's nets; floored as y's), a smooth
#               of log EIR and k fitted to the stratum's burn-ins:
#               te(log_eir, k), cubic regression splines, basis baseline_basis,
#               REML. It turns the fractions of cases averted into cases (the
#               allocation numbers of R/fig_ento_epi_impact.R)
# Also printed: the range of the burn-ins' annual mean PfPR2-10 in the year
# before the switch, with the history's nets. Validation: 5-fold
# cross-validation by burn-in within each stratum (fold = Sobol index mod 5),
# every burn-in's branches and baseline predicted from the fit without it, and
# by no-net run within each stratum (fold = run number mod 5).
# Reported held-out errors: in y; in A = 1 - exp(y), the fraction of cases
# averted; in logit prevalence without nets; and in log baseline cases. The
# errors in A also by prevalence band: each burn-in's prevalence without nets
# at its EIR (the stratum's prevalence smooth), in the band of its nearest
# prevalence level (breaks at the levels' midpoints, as the map's cells), from
# 2.5% to 65% (half a band beyond the lowest and highest levels), the strata
# pooled.
# Writes temporary/hut_model/sim/emulator.rds,
# outputs/epi_impact/emulator_validation.csv,
# outputs/epi_impact/emulator_validation_bands.csv and
# figures/epi_impact/emulator_validation.png.
if (stage == "fit") {
  suppressMessages(library(patchwork))
  # the runs, and the burn-ins' prevalence before the switch
  design <- read_csv(file.path(sim_dir, "design.csv"), show_col_types = FALSE)
  run_files <- file.path(sim_dir, "runs", paste0(design$run, ".rds"))
  burn_files <- file.path(
    sim_dir,
    "burn_ins",
    paste0(unique(design$burn_in), ".rds")
  )
  stopifnot(all(file.exists(c(run_files, burn_files))))
  runs <- map_dfr(run_files, readRDS) %>%
    select(all_of(names(design)), starts_with("cases"))
  burn_in_prevalence <- map_dfr(burn_files, readRDS) %>%
    select(stratum, burn_in, log_eir, k, pfpr_2_10_mean365)
  # the runs without nets, each stratum's in 5 cross-validation folds (row
  # number mod 5, in order of log EIR); runs with no prevalence are left out
  no_nets <- map_dfr(
    list.files(file.path(sim_dir, "no_nets"), "\\.rds$", full.names = TRUE),
    readRDS
  ) %>%
    arrange(stratum, log_eir) %>%
    group_by(stratum) %>%
    mutate(fold = row_number() %% 5) %>%
    ungroup()
  stopifnot(setequal(no_nets$stratum, strata$stratum))
  if (any(no_nets$pfpr_2_10_last == 0)) {
    message(
      sum(no_nets$pfpr_2_10_last == 0),
      " runs without nets with no prevalence: left out of the no-net smooth"
    )
    no_nets <- filter(no_nets, pfpr_2_10_last > 0)
  }

  # the net branches, with y = log(cases with the switch's campaign / cases
  # without it), branch 0 of the same burn-in. Cases are floored at one case in
  # 3 years in 100,000 people (the simulated population), so that a branch
  # without cases keeps a finite y; reported when it happens. (nets: the runs
  # of the net branches. It, form in fit_effect() and s, the stratum, in the
  # emulator's lapply() keep their short names because mgcv saves the call and
  # the formula's environment, with these names, in emulator.rds.)
  floor_cases <- 1 / (malsim_population * post_years)
  if (any(runs$cases < floor_cases)) {
    message(
      sum(runs$cases < floor_cases),
      " runs with no cases: floored at ",
      signif(floor_cases, 3),
      " per person per year"
    )
  }
  nets <- runs %>%
    group_by(burn_in) %>%
    mutate(cases_0 = cases[branch == 0]) %>%
    ungroup() %>%
    filter(branch > 0) %>%
    mutate(
      y = log(pmax(cases, floor_cases) / pmax(cases_0, floor_cases)),
      log_g = log(gamman_days)
    )
  # printed: the numbers of burn-ins and net branches, and the range of the
  # burn-ins' prevalence before the switch
  cat(
    n_distinct(runs$burn_in),
    "burn-ins,",
    nrow(nets),
    "net branches\n"
  )
  cat(
    "Annual mean PfPR2-10 (%) in the year before the switch, with the history's nets, by stratum: lowest and highest",
    "over the burn-ins, with their EIR (infectious bites per person per year) and bioassay mortality k:\n"
  )
  burn_in_prevalence %>%
    group_by(stratum) %>%
    summarise(
      lowest = 100 * min(pfpr_2_10_mean365),
      eir_lowest = exp(log_eir[which.min(pfpr_2_10_mean365)]),
      k_lowest = k[which.min(pfpr_2_10_mean365)],
      highest = 100 * max(pfpr_2_10_mean365),
      eir_highest = exp(log_eir[which.max(pfpr_2_10_mean365)]),
      k_highest = k[which.max(pfpr_2_10_mean365)]
    ) %>%
    as.data.frame() %>%
    print(digits = 3, row.names = FALSE)

  # --- the two smooths, and the emulator of each stratum ----------------------
  # the bases of the effect's margins: log EIR, k, s_n0, q_kill, log gamman, rnm
  # (1,728 coefficients)
  effect_basis <- c(4, 3, 4, 3, 4, 3)
  # bam()'s fREML iteration can fail to converge, with one smoothing parameter
  # running off to infinity, and leave a poor fit: then the fit is redone by
  # gam()'s REML, slower but reliable (reported)
  fit_effect <- function(data) {
    form <- y ~ te(
      log_eir,
      k,
      s_n0,
      q_kill,
      log_g,
      rnm,
      bs = "cr",
      k = effect_basis
    )
    tryCatch(
      bam(form, data = data, method = "fREML", discrete = TRUE),
      warning = function(w) {
        message("bam() warned (", conditionMessage(w), "): refitted by gam()")
        gam(form, data = data, method = "REML")
      }
    )
  }
  # the effect's fit without what prediction does not use, its penalty and
  # covariance matrices (each 1,728 x 1,728), which would make the emulator
  # about 2 GB
  for_prediction <- function(fit) {
    fit$smooth <- lapply(fit$smooth, function(smooth_term) {
      smooth_term$S <- NULL
      smooth_term
    })
    fit[c("R", "Vp", "Ve", "Vc")] <- NULL
    fit
  }
  # the baseline smooth: log cases per person per year without the switch's
  # campaign (branch 0, with the history's nets), against log EIR and k, fitted
  # to the stratum's burn-ins (one row each)
  baseline_basis <- c(5, 4)
  fit_baseline <- function(data) {
    gam(
      log(pmax(cases_0, floor_cases)) ~
        te(log_eir, k, bs = "cr", k = baseline_basis),
      data = data,
      method = "REML"
    )
  }
  baselines <- distinct(
    nets,
    stratum,
    burn_in,
    burn_in_index,
    log_eir,
    k,
    cases_0
  )
  # the prevalence smooth: logit PfPR2-10 without nets against log EIR
  fit_no_net <- function(data) {
    data$z <- qlogis(data$pfpr_2_10_last)
    gam(z ~ s(log_eir, bs = "cr", k = 10), data = data, method = "REML")
  }

  # each stratum's emulator: the two smooths, and the design's ranges of the
  # covariates (the curves stage clamps the net draws to them); s the stratum
  emulator <- lapply(strata$stratum, function(s) {
    list(
      effect = for_prediction(fit_effect(filter(
        nets,
        stratum == s
      ))),
      prevalence = fit_no_net(filter(no_nets, stratum == s)),
      baseline = fit_baseline(filter(baselines, stratum == s)),
      log_eir_range = range(nets$log_eir[
        nets$stratum == s
      ]),
      s_range = c(0, s_max),
      q_range = c(0, q_max),
      log_g_range = log(year * half_life_range / log(2)),
      rnm_range = rnm_range
    )
  })
  saveRDS(emulator, file.path(sim_dir, "emulator.rds"))
  cat(format(Sys.time(), "%H:%M"), "emulator fitted\n")
  # the no-intervention EIR at no-net PfPR2-10 5%, 10% and 60%, against the
  # burn-ins' range (the curves stage stops if a prevalence level lies outside
  # it): the inverse of each stratum's prevalence smooth over the no-net runs'
  # range of log EIR (NA outside it)
  eir_at <- function(stratum_id, prevalence) {
    exp(inverse_prevalence(
      emulator[[stratum_id]]$prevalence,
      range(no_nets$log_eir),
      prevalence
    ))
  }
  cat(
    "No-intervention EIR (infectious bites per person per year) at no-net PfPR2-10 of 5%, 10% and 60%, and the",
    "burn-ins' range:\n"
  )
  print(
    as.data.frame(tibble(
      stratum = strata$stratum,
      seasonality = strata$seasonality,
      eir_5 = map_dbl(stratum, eir_at, 0.05),
      eir_10 = map_dbl(stratum, eir_at, 0.1),
      eir_60 = map_dbl(stratum, eir_at, 0.6),
      burn_in_min = map_dbl(emulator, ~ exp(.x$log_eir_range[1])),
      burn_in_max = map_dbl(emulator, ~ exp(.x$log_eir_range[2]))
    )),
    digits = 3,
    row.names = FALSE
  )

  # --- cross-validation -------------------------------------------------------
  # the effect: each fold of burn-ins (Sobol index mod 5) held out in turn, its
  # branches predicted from a fit to the other folds
  n_folds <- 5
  cv <- map_dfr(strata$stratum, function(stratum_id) {
    held_out <- map_dfr(0:(n_folds - 1), function(test_fold) {
      train <- filter(
        nets,
        stratum == stratum_id,
        burn_in_index %% n_folds != test_fold
      )
      test <- filter(
        nets,
        stratum == stratum_id,
        burn_in_index %% n_folds == test_fold
      )
      test$y_hat <- as.vector(predict(
        fit_effect(train),
        test,
        discrete = FALSE
      ))
      test
    })
    cat(format(Sys.time(), "%H:%M"), "stratum", stratum_id, "cross-validated\n")
    held_out
  }) %>%
    mutate(a = 1 - exp(y), a_hat = 1 - exp(y_hat))

  # the prevalence smooth: each fold of no-net runs held out in turn
  no_net_cv <- map_dfr(strata$stratum, function(stratum_id) {
    map_dfr(0:(n_folds - 1), function(test_fold) {
      test <- filter(no_nets, stratum == stratum_id, fold == test_fold)
      mutate(
        test,
        z_hat = as.vector(predict(
          fit_no_net(filter(no_nets, stratum == stratum_id, fold != test_fold)),
          test
        ))
      )
    })
  })

  # the baseline smooth: each fold of burn-ins held out in turn
  baseline_cv <- map_dfr(strata$stratum, function(stratum_id) {
    map_dfr(0:(n_folds - 1), function(test_fold) {
      test <- filter(
        baselines,
        stratum == stratum_id,
        burn_in_index %% n_folds == test_fold
      )
      train <- filter(
        baselines,
        stratum == stratum_id,
        burn_in_index %% n_folds != test_fold
      )
      mutate(
        test,
        log_c_hat = as.vector(predict(fit_baseline(train), test))
      )
    })
  })

  # the held-out errors by stratum and with the strata pooled ("all")
  rmse <- function(x) sqrt(mean(x^2))
  no_net_rmse <- no_net_cv %>%
    mutate(stratum = as.character(stratum)) %>%
    bind_rows(mutate(no_net_cv, stratum = "all")) %>%
    group_by(stratum) %>%
    summarise(
      no_net_prevalence_logit_rmse = rmse(z_hat - qlogis(pfpr_2_10_last)),
      .groups = "drop"
    )
  validation <- cv %>%
    mutate(stratum = as.character(stratum)) %>%
    bind_rows(mutate(cv, stratum = "all")) %>%
    group_by(stratum) %>%
    summarise(
      burn_ins = n_distinct(burn_in),
      y_rmse = rmse(y_hat - y),
      y_max_abs = max(abs(y_hat - y)),
      a_rmse = rmse(a_hat - a),
      a_q95_abs = quantile(abs(a_hat - a), 0.95),
      a_max_abs = max(abs(a_hat - a)),
      .groups = "drop"
    ) %>%
    left_join(no_net_rmse, by = "stratum") %>%
    left_join(
      baseline_cv %>%
        mutate(stratum = as.character(stratum)) %>%
        bind_rows(mutate(baseline_cv, stratum = "all")) %>%
        group_by(stratum) %>%
        summarise(
          baseline_log_cases_rmse = rmse(
            log_c_hat - log(pmax(cases_0, floor_cases))
          ),
          .groups = "drop"
        ),
      by = "stratum"
    )
  write_csv(
    validation,
    file.path(epi_dir("outputs"), "emulator_validation.csv")
  )
  cat(
    "\nHeld-out error (5-fold CV by burn-in). y: log(cases with the campaign / without), no units; a: fraction of cases",
    "averted, 1 - exp(y), no units; prevalence: logit PfPR2-10 without nets; baseline: log cases per person per",
    "year without the campaign:\n"
  )
  print(as.data.frame(validation), digits = 3, row.names = FALSE)

  # the held-out errors in A by prevalence band: each burn-in's prevalence
  # without nets from its stratum's prevalence smooth, banded by the nearest
  # prevalence level
  level_midpoints <- (head(prevalence_levels, -1) +
    tail(prevalence_levels, -1)) /
    2
  band_edges <- c(0, 0.025, level_midpoints, 0.65, 1)
  band_names <- c(
    "below 2.5%",
    paste0(100 * prevalence_levels, "%"),
    "above 65%"
  )
  cv_bands <- cv %>%
    group_by(stratum) %>%
    mutate(
      prevalence = plogis(as.vector(predict(
        emulator[[stratum[1]]]$prevalence,
        tibble(log_eir = log_eir)
      )))
    ) %>%
    ungroup() %>%
    mutate(
      band = factor(
        band_names[findInterval(
          prevalence,
          band_edges,
          rightmost.closed = TRUE
        )],
        band_names
      )
    ) %>%
    group_by(band, .drop = FALSE) %>%
    summarise(
      burn_ins = n_distinct(burn_in),
      a_rmse = rmse(a_hat - a),
      a_q95_abs = quantile(abs(a_hat - a), 0.95),
      a_max_abs = max(abs(a_hat - a)),
      .groups = "drop"
    )
  write_csv(
    cv_bands,
    file.path(epi_dir("outputs"), "emulator_validation_bands.csv")
  )
  cat(
    "\nHeld-out error in a by prevalence band (PfPR2-10 without nets at the burn-in's EIR; bands of the prevalence",
    "levels, as the map's cells), the strata pooled:\n"
  )
  print(as.data.frame(cv_bands), digits = 3, row.names = FALSE)

  # --- the validation figure --------------------------------------------------
  # the figure: held-out against simulated (y, a), and the error in y against
  # log EIR and against the half-life
  blues <- c("#C6DBEF", "#08306B")
  colour_scale <- scale_colour_gradient(
    low = blues[1],
    high = blues[2],
    name = "Feeding\nsuccess s"
  )
  panel_y <- ggplot(cv, aes(y, y_hat, colour = s_n0)) +
    geom_abline(colour = grey(0.6), linewidth = 0.3) +
    geom_point(size = 0.4) +
    colour_scale +
    labs(
      x = "Simulated log(cases with campaign / without)",
      y = "Emulated (held out)",
      title = "Log cases ratio"
    ) +
    theme_minimal(base_size = 9)
  panel_averted <- ggplot(cv, aes(a, a_hat, colour = s_n0)) +
    geom_abline(colour = grey(0.6), linewidth = 0.3) +
    geom_point(size = 0.4) +
    colour_scale +
    guides(colour = "none") +
    labs(
      x = "Simulated fraction of cases averted",
      y = "Emulated (held out)",
      title = "Cases averted"
    ) +
    theme_minimal(base_size = 9)
  panel_eir <- ggplot(cv, aes(log_eir, y_hat - y, colour = s_n0)) +
    geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
    geom_point(size = 0.3) +
    colour_scale +
    guides(colour = "none") +
    facet_wrap(~stratum, nrow = 2) +
    labs(
      x = "log EIR",
      y = "Held-out error in log cases ratio",
      title = "Error by stratum"
    ) +
    theme_minimal(base_size = 8)
  panel_half_life <- ggplot(
    cv,
    aes(half_life_years, y_hat - y, colour = s_n0)
  ) +
    geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
    geom_point(size = 0.3) +
    colour_scale +
    guides(colour = "none") +
    scale_x_log10() +
    labs(
      x = "Half-life of insecticidal decay (years)",
      y = "Held-out error in log cases ratio",
      title = "Error by half-life"
    ) +
    theme_minimal(base_size = 8)
  fig <- (panel_y | panel_averted) /
    panel_eir /
    panel_half_life +
    plot_layout(heights = c(1, 1.1, 0.7))
  file <- file.path(epi_dir("figures"), "emulator_validation.png")
  ggsave(file, fig, width = 9, height = 10, dpi = 200, bg = "white")
  cat("wrote", file, "\n")
}

# ---- effectiveness curves ----------------------------------------------------
# Effectiveness curves and break-even susceptibility of one region's nets, from
# the emulator (R/net_sim_emulator.R) at the hut-model draws of each net type's
# new-net feeding success s = s_n0, killed fraction of blocked attempts q = dn0
# / (dn0 + rn0), insecticidal decay gamman and rnm against bioassay mortality k
# (R/net_sim_setup.R nets; types pyr, pbo_east, pbo_west, dual). The draws are
# clamped to the design's ranges (R/net_sim_functions.R: s <= s_max, q <= q_max,
# half-life in half_life_range, rnm in rnm_range), as the emulator is not
# extrapolated; the fractions clamped are reported. At each prevalence level,
# read as the annual mean PfPR2-10 without nets, each stratum's log
# no-intervention EIR (R/net_sim_emulator.R) giving that prevalence (the inverse
# of its no-net prevalence smooth), and there, with the history's nets at each
# k, the fraction of cases averted by the switch's campaign, A = 1 - exp(y),
# relative to pyrethroid-only nets against susceptible mosquitoes (k = 1):
#   e(k)          = A(pyr(k)) / A(pyr(1))         pyrethroid-only nets
#   e_d(k)        = A(dual(k)) / A(pyr(1))        dual-AI nets
#   e_pbo_east(k) = A(pbo_east(k)) / A(pyr(1))    pyrethroid-PBO nets, East
#   e_pbo_west(k) = A(pbo_west(k)) / A(pyr(1))    pyrethroid-PBO nets, West and
#                                                 Central
# on k = 0, 0.01, ..., 1; then, with the 8 strata averaged with equal weight as
# in Fig. 5, the break-even k* of each draw, where e(k) = e* e_d(k) (break_even
# and break_even_susceptibility() of R/net_effectiveness.R: 1 = none, dual-AI
# nets more cost-effective at every k).
# Also the baseline cases c0 per person per year at k (the emulator's baseline
# smooth) and a_ref, the A of the draw's pyrethroid-only net at k = 1, so that
# c0 a_ref e is the cases averted per person per year.
# Writes temporary/hut_model/fig5/curves_<region>.rds (stratum_curves: every
# stratum, prevalence, draw and k; levels: each stratum's log EIR at each
# prevalence level; break_even; campaign_coverage, the fraction of people given
# nets by the switch's campaign; post_years; use_after and mean_use, net use the
# night after that campaign and its mean over the post_years) and outputs/epi_impact/k_star_<region>.csv.
if (stage == "curves") {
  source("R/net_effectiveness.R")
  region <- args[2]
  stopifnot(region %in% c("east", "west"))
  emulator <- read_emulator()

  # the draws, clamped to the design
  types <- c("pyr", "pbo_east", "pbo_west", "dual")
  draw_file <- file.path(fig5_dir, paste0("net_draws_", region, ".csv"))
  draws_wide <- read_csv(draw_file, show_col_types = FALSE)
  stopifnot(
    all(
      c(
        "draw",
        "k",
        paste0(c("s_", "q_", "gamman_", "rnm_"), rep(types, each = 4))
      ) %in%
        names(draws_wide)
    ),
    all(near(sort(unique(draws_wide$k)), k_grid))
  )
  # the simulations' history nets are these draws' posterior-mean
  # pyrethroid-only nets (R/net_sim_setup.R design)
  history <- read_csv(
    file.path(sim_dir, "history_nets.csv"),
    show_col_types = FALSE
  ) %>%
    filter(region == !!region)
  pyr_means <- draws_wide %>%
    group_by(k) %>%
    summarise(dn0 = mean(dn0_pyr), rnm = mean(rnm_pyr), .groups = "drop")
  stopifnot(
    isTRUE(all.equal(history$dn0, pyr_means$dn0)),
    isTRUE(all.equal(history$rnm, pyr_means$rnm))
  )
  # the draws one row per net type, clamped to the design (the fractions clamped
  # reported)
  draws_long <- net_draws_long(draws_wide, types)
  clamped <- clamped_shares(draws_long, emulator)
  draws_long <- clamp_to_design(draws_long, emulator)
  n_draws_used <- n_distinct(draws_long$draw)

  # each stratum's log EIR at each prevalence level
  stratum_eirs <- eir_levels(emulator, prevalence_levels)
  if (anyNA(stratum_eirs$log_eir)) {
    print(filter(stratum_eirs, is.na(log_eir)))
    stop(
      "prevalence levels above lie outside the burn-ins' range of EIR (R/net_sim_emulator.R's log): needs burn-ins at those ",
      "EIRs"
    )
  }

  # A at every draw, k and type, per stratum and level; relative to the draw's
  # pyrethroid-only net at k = 1; with that net's A (a_ref) and the baseline
  # cases (c0), for the allocation numbers of R/fig_ento_epi_impact.R
  stratum_curves <- strata_curves(
    emulator,
    draws_long,
    stratum_eirs,
    absolute = TRUE
  )

  # the strata averaged with equal weight; the break-even k* of each draw at
  # each prevalence level
  curves <- stratum_curves %>%
    group_by(draw, prevalence, k) %>%
    summarise(
      across(c(e, e_d, e_pbo_east, e_pbo_west), mean),
      .groups = "drop"
    ) %>%
    mutate(threshold = break_even * e_d)
  k_star <- curves %>%
    group_by(draw, prevalence) %>%
    summarise(
      k_star = break_even_susceptibility(k, e - threshold),
      .groups = "drop"
    )

  saveRDS(
    list(
      region = region,
      levels = stratum_eirs,
      stratum_curves = stratum_curves,
      break_even = break_even,
      # the fraction of people given nets by the switch's campaign, and the
      # years over which cases are counted
      campaign_coverage = campaign_coverage[length(campaign_coverage)],
      post_years = post_years,
      # net use the night after the switch's campaign, and its mean over the
      # post_years
      use_after = net_use,
      mean_use = mean_post_use
    ),
    file.path(fig5_dir, paste0("curves_", region, ".rds"))
  )

  # --- the printed and saved summaries of k* and of the curves ----------------
  # k* as a percentage, or "none" where dual-AI nets are more cost-effective at
  # every k
  percent_or_none <- function(x) {
    if_else(x >= 1, "none", sprintf("%.1f", 100 * x))
  }
  k_table <- k_star %>%
    group_by(prevalence) %>%
    summarise(
      median = median(k_star),
      lower = quantile(k_star, 0.025, type = 1),
      upper = quantile(k_star, 0.975, type = 1),
      p_none = mean(k_star >= 1),
      .groups = "drop"
    ) %>%
    mutate(
      text = sprintf(
        "%2.0f%%: %s [%s, %s], P(none) %.2f",
        100 * prevalence,
        percent_or_none(median),
        percent_or_none(lower),
        percent_or_none(upper),
        p_none
      )
    )
  write_csv(
    select(k_table, -text),
    file.path(epi_dir("outputs"), paste0("k_star_", region, ".csv"))
  )
  cat(sprintf(
    "\nregion %s, draws %s: e* = %.4f; %d draws\n",
    region,
    draw_file,
    break_even,
    n_draws_used
  ))
  cat(
    "Shares of draw values clamped to the design (s above",
    s_max,
    "; q above",
    q_max,
    "; half-life below or above",
    paste(half_life_range, collapse = "-"),
    "years; rnm below or above",
    paste(rnm_range, collapse = "-"),
    "):\n"
  )
  print(as.data.frame(clamped), digits = 3, row.names = FALSE)
  cat(
    "\nBreak-even k* (bioassay mortality, %) by PfPR: posterior median [95% interval],",
    "P(none = dual-AI more cost-effective at every k):\n"
  )
  cat(k_table$text, sep = "\n")
  cat(
    "\nEffectiveness at k = 0, 0.5, 1 by PfPR (posterior median, strata averaged; relative to pyrethroid-only nets",
    "at k = 1):\n"
  )
  curves %>%
    filter(round(k, 2) %in% c(0, 0.5, 1)) %>%
    group_by(prevalence, k) %>%
    summarise(
      across(c(e, e_d, e_pbo_east, e_pbo_west), median),
      .groups = "drop"
    ) %>%
    as.data.frame() %>%
    print(digits = 3, row.names = FALSE)
  cat(
    "\nCases per person per year without the switch's campaign (c0), and averted by it with pyrethroid-only and",
    "dual-AI nets, at k = 0, 0.5, 1 by PfPR (posterior mean, strata averaged):\n"
  )
  stratum_curves %>%
    filter(round(k, 2) %in% c(0, 0.5, 1)) %>%
    group_by(prevalence, k) %>%
    summarise(
      c0 = mean(c0),
      averted_pyr = mean(c0 * a_ref * e),
      averted_dual = mean(c0 * a_ref * e_d),
      .groups = "drop"
    ) %>%
    as.data.frame() %>%
    print(digits = 3, row.names = FALSE)
}

# ---- Fig. 5's ratio panel ----------------------------------------------------
# The data of Fig. 5's ratio panel (B; drawn by R/fig_ento_epi_impact.R): the
# ratio of the effective coverage of dual-AI to pyrethroid-only nets, e_d(k) /
# e(k), against bioassay mortality k, at one pre-intervention prevalence: the
# mean PfPR2-10 in 2000 over the population at risk in 2025 (population in 2025
# times PfPR in 2000, at the cells in a country within the 2025 resistance map,
# as Fig. 5's map fractions), read as prevalence without nets. Curves from the
# emulator (R/net_sim_emulator.R) at the log EIR giving that prevalence, with
# the history's nets at each k, for the 200 hut-model draws of each region's
# nets (R/net_sim_setup.R nets), clamped to the design and with the 8 strata
# averaged with equal weight, as the curves stage; the regions' e and e_d mixed
# by the East's fraction of the population at risk in 2025 (UN M49 Eastern and
# Southern Africa, and Sudan, as Fig. 5's regions), draw by draw, then the
# ratio: the convention of Fig. 5's panels over Africa. Spread over the draws,
# pointwise in k: the 95% band and the posterior mean. Break-even: dual-AI nets
# are more cost-effective where e_d / e > 1 / e* (pyrethroid-only nets where e >
# e* e_d).
# Where the mean and the band's edges cross 1 / e*.
# Writes temporary/hut_model/fig5/ratio_quantiles.csv (k, lo95, hi95, mean,
# prevalence) and ratio_crossings.csv (quantity, value: threshold, prevalence,
# cross_<mean|lo95|hi95>).
if (stage == "ratio_panel") {
  suppressMessages(library(terra))
  source("R/net_effectiveness.R")

  # --- the mean pre-intervention prevalence over the population at risk, and
  #     the East's fraction of it
  ir_2025 <- rast(file.path(
    "outputs/two_stage/ir_maps/llin_effective",
    "ir_2025_susceptibility.tif"
  ))
  pr2000 <- rast("data/clean/pfpr_2000.tif")
  population <- c(
    rast("data/clean/pop_cube.tif"),
    rast("data/clean/pop_cube_future.tif")
  )
  names(population) <- str_remove(names(population), "^pop_")
  # the population at risk in 2025 (population x PfPR2-10 in 2000), masked to
  # the IR map
  par_2025 <- mask(population[["2025"]] * pr2000, ir_2025)
  # by raster cell: the population at risk in 2025 and the PfPR2-10 in 2000;
  # included marks the cells Fig. 5 includes: a positive population at risk, a
  # PfPR value, and (below) inside a country
  par_cell <- values(par_2025, mat = FALSE)
  pfpr_cell <- values(pr2000, mat = FALSE)
  included <- !is.na(par_cell) & !is.na(pfpr_cell) & par_cell > 0
  country <- as.character(
    terra::extract(
      rast("data/clean/country_raster.tif"),
      which(included)
    )$country_name
  )
  # only cells in a country, as Fig. 5's (compute_epi_draws(),
  # R/fig_ento_epi_impact.R)
  included[which(included)[is.na(country)]] <- FALSE
  country <- country[!is.na(country)]
  # the mean PfPR2-10 in 2000 over the included cells, weighted by their
  # population at risk in 2025
  mean_prevalence <- sum(par_cell[included] * pfpr_cell[included]) /
    sum(par_cell[included])
  cat(sprintf(
    "mean PfPR2-10 in 2000 over the population at risk in 2025: %.4f\n",
    mean_prevalence
  ))
  # the UN M49 regions (country_region_lookup(), R/functions.R, read into its
  # own environment for this one function)
  functions_env <- new.env()
  sys.source("R/functions.R", envir = functions_env)
  regions <- functions_env$country_region_lookup()
  east <- regions$region[match(country, regions$country_name)] %in%
    c("Eastern Africa", "Southern Africa") |
    country %in% "Sudan"
  # the East's fraction of the included cells' population at risk
  east_fraction <- sum(par_cell[included][east]) / sum(par_cell[included])
  cat(sprintf(
    "East share of the population at risk in 2025: %.4f\n",
    east_fraction
  ))
  rm(ir_2025, pr2000, population, par_2025, par_cell, pfpr_cell, included)

  # --- curves at that prevalence (as the curves stage) ------------------------
  e_star <- break_even
  emulator <- read_emulator()
  stratum_eirs <- eir_levels(emulator, mean_prevalence)
  stopifnot(!anyNA(stratum_eirs$log_eir))
  # one region's curves at that prevalence, the strata averaged: draws x k
  region_curves <- function(region) {
    pyr_dual_curves(emulator, read_net_draws(region), stratum_eirs) %>%
      group_by(draw, k) %>%
      summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  }
  # the regions' curves mixed, draw by draw
  west_curves <- region_curves("west")
  curves <- inner_join(
    region_curves("east"),
    west_curves,
    by = c("draw", "k"),
    suffix = c("", "_w")
  ) %>%
    mutate(
      e = east_fraction * e + (1 - east_fraction) * e_w,
      e_d = east_fraction * e_d + (1 - east_fraction) * e_d_w
    ) %>%
    select(draw, k, e, e_d)
  stopifnot(nrow(curves) == nrow(west_curves))
  # the ratio of each draw, and its posterior mean and 95% band, pointwise in k
  curves <- curves %>% mutate(ratio = e_d / e)
  ratio_quantiles <- curves %>%
    group_by(k) %>%
    summarise(
      lo95 = quantile(ratio, 0.025),
      hi95 = quantile(ratio, 0.975),
      mean = mean(ratio),
      .groups = "drop"
    )
  # the break-even ratio 1 / e*, and where the mean and the band's edges cross
  # it
  threshold <- 1 / e_star
  first_crossing <- function(k_values, values, level) {
    # the first k where the values fall through the level, by linear
    # interpolation
    before <- which(diff(sign(values - level)) != 0)[1]
    if (is.na(before)) {
      return(NA_real_)
    }
    k_values[before] +
      (level - values[before]) *
        (k_values[before + 1] - k_values[before]) /
        (values[before + 1] - values[before])
  }
  crossings <- tibble(quantile = c("mean", "lo95", "hi95")) %>%
    mutate(
      k = map_dbl(quantile, \(quantile_name) {
        first_crossing(
          ratio_quantiles$k,
          ratio_quantiles[[quantile_name]],
          threshold
        )
      })
    )
  cat(sprintf("break-even ratio 1/e* = %.4f (e* = %.4f)\n", threshold, e_star))
  print(crossings)
  write_csv(
    mutate(ratio_quantiles, prevalence = mean_prevalence),
    file.path(fig5_dir, "ratio_quantiles.csv")
  )
  write_csv(
    bind_rows(
      tibble(quantity = "threshold", value = threshold),
      tibble(quantity = "prevalence", value = mean_prevalence),
      transmute(crossings, quantity = paste0("cross_", quantile), value = k)
    ),
    file.path(fig5_dir, "ratio_crossings.csv")
  )
}
