# The supplement's figures and sensitivity analyses of Fig. 5 (#75), one stage
# per call, from the repository root:
#   Rscript R/fig_epi_impact_supplement.R net_decay
#       the decay of the nets against its approximation for malariasimulation
#       (after R/net_sim_setup.R nets east)
#   Rscript R/fig_epi_impact_supplement.R ratio_churcher
#       Fig. 5's ratio panel with Churcher et al.'s nets (with OpenBLAS; after
#       R/net_sim_emulator.R ratio_panel)
#   Rscript R/fig_epi_impact_supplement.R tornado
#       the sensitivity tornado (after R/fig_ento_epi_impact.R)
#   Rscript R/fig_epi_impact_supplement.R sensitivity_maps
#       the maps under two tornado items (after tornado)
#   Rscript R/fig_epi_impact_supplement.R classes_2025
#       ITN use and countries by class of Fig. 5D's map (after
#       R/fig_ento_epi_impact.R)
#   Rscript R/fig_epi_impact_supplement.R symons_conversion
#       Symons et al.'s relative effectiveness on clinical incidence, by MAP's
#       route (R/symons_incidence.R; needs MAP's files, data/raw/map_incidence)
#   Rscript R/fig_epi_impact_supplement.R symons
#       relative cases averted against k, with Churcher et al.'s nets and
#       Symons et al. (after R/net_sim_emulator.R curves,
#       R/fig_ento_epi_impact.R, tornado, which saves the curves of Churcher
#       et al.'s nets, and symons_conversion)
source("R/net_sim_functions.R")
suppressMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
stopifnot(
  stage %in% c("net_decay", "ratio_churcher", "tornado", "sensitivity_maps",
               "classes_2025", "symons_conversion", "symons")
)

# shared by the stages: the regions; each region's effectiveness curves
# (R/net_sim_emulator.R curves); Fig. 5's map cells, from its caches
# (temporary/fig_ento_epi_impact_draws.rds and _regions.rds; map_cells(),
# R/cost_effective_maps.R); the maps' class fractions of Fig. 5's render
# (temporary/hut_model/fig5/class_shares.csv); and Churcher et al. (2024)'s nets
# at the switch (churcher_nets()), the same in both regions, with the values of
# k outside the design (clamped) printed
regions <- c(east = "east", west = "west")
read_curves <- function(region) {
  readRDS(file.path(fig5_dir, paste0("curves_", region, ".rds")))
}
fig5_cells <- function() {
  draws <- readRDS("temporary/fig_ento_epi_impact_draws.rds")$data
  map_cells(
    draws,
    readRDS("temporary/fig_ento_epi_impact_regions.rds")$data$east
  )
}
read_rendered <- function() {
  read_csv(step_file("class_shares.csv", "fig5"), show_col_types = FALSE)
}
churcher_switch_nets <- function(emulator) {
  nets <- churcher_nets(k_grid)
  cat(
    "Churcher et al.'s nets: values of k (of",
    length(k_grid),
    ") outside the design, clamped:\n"
  )
  print(
    as.data.frame(
      clamped_shares(net_draws_long(nets, c("pyr", "dual")), emulator) %>%
        mutate(across(-type, ~ .x * length(k_grid)))
    ),
    row.names = FALSE
  )
  nets
}

# ---- net decay ---------------------------------------------------------------
# The decay with age of each net type's killing, repelling and feeding: the hut
# model against its approximation for malariasimulation (R/net_sim_setup.R nets:
# one exponential per net, gamman and rnm fitted together to killing and
# repelling), East African settings. Columns: pyrethroid-only, PBO with the
# East's PBO fraction and resistance scalings, PBO with West and Central's,
# dual-AI; rows: bioassay mortality k = 20, 50 and 80%. Lines: posterior means
# over the 200 draws of the hut model (solid) and of each draw's approximation
# (dashed); bands: the hut model's pointwise 95% intervals. Colours: the
# net-composition figures' (R/fig_hut_net_composition.R; fed in full red).
# Also writes the misfit of the approximation, per net type, k and outcome:
# rms_median and rms_q975, the median and 97.5% quantile over the draws of the
# weighted RMS over age of approximation minus hut model (R/net_sim_setup.R
# nets; net_draws_east_check.csv: t = 0, 0.01, ..., 3 years, trapezoid weights
# times the fraction of nets still held); at_3y, approximation minus hut model
# at 3 years, the mean over the draws. All in probability per feeding attempt.
#   writes figures/epi_impact/net_decay.png and
#   outputs/epi_impact/net_decay_misfit.csv
if (stage == "net_decay") {
  hut_curves <- read_csv(
    file.path(fig5_dir, "net_decay_curves_east.csv"),
    show_col_types = FALSE
  )
  # the approximation: dn0 exp(-t / gamman), (rn0 - rnm) exp(-t / gamman) + rnm,
  # s = 1 - r - d
  approx_curves <- hut_curves %>%
    mutate(
      e = exp(-t * year / gamman),
      dn = dn0 * e,
      rn = (rn0 - rnm) * e + rnm,
      s = 1 - rn - dn
    )
  # each model's curves one row per draw, k, net type, age t and part of the
  # feeding attempts (killed, repelled, fed); then their posterior means and
  # pointwise 95% intervals
  models <- c("Hazard model", "Approximation for malariasimulation")
  long_parts <- function(curves, model_name) {
    curves %>%
      select(draw, k, type, t, Killed = dn, Repelled = rn, Fed = s) %>%
      pivot_longer(Killed:Fed, names_to = "part") %>%
      mutate(model = model_name)
  }
  curve_summary <- bind_rows(
    long_parts(hut_curves, models[1]),
    long_parts(approx_curves, models[2])
  ) %>%
    group_by(model, k, type, t, part) %>%
    summarise(
      mean = mean(value),
      lo = quantile(value, 0.025),
      hi = quantile(value, 0.975),
      .groups = "drop"
    )
  # the figure: the panels' labels and colours, a label on each part in one
  # panel
  net_labels <- c(
    pyr = "Pyrethroid-only",
    pbo_east = "PBO, East",
    pbo_west = "PBO, West and Central",
    dual = "Dual-AI"
  )
  parts <- c("Repelled", "Killed", "Fed")
  part_cols <- setNames(c("#E0A85E", "#6A93BA", "#E41A1C"), parts)
  curve_summary <- curve_summary %>%
    mutate(
      net = factor(net_labels[type], net_labels),
      part = factor(part, parts),
      model = factor(model, models),
      kl = factor(paste0("Bioassay mortality ", 100 * k, "%"))
    )
  part_labels <- curve_summary %>%
    filter(model == models[1], t == 3, type == "pyr", k == 0.2)
  fig <- ggplot(curve_summary, aes(t)) +
    geom_ribbon(
      data = filter(curve_summary, model == models[1]),
      aes(ymin = lo, ymax = hi, fill = part),
      alpha = 0.25
    ) +
    geom_line(aes(y = mean, colour = part, linetype = model), linewidth = 0.6) +
    geom_text(
      data = part_labels,
      aes(x = 2.95, y = mean, label = part),
      colour = "grey10",
      hjust = 1,
      vjust = -0.6,
      size = 2.8
    ) +
    facet_grid(kl ~ net) +
    scale_colour_manual(values = part_cols, guide = "none") +
    scale_fill_manual(values = part_cols, guide = "none") +
    scale_linetype_manual(
      values = setNames(c("solid", "22"), models),
      name = NULL
    ) +
    scale_x_continuous(
      breaks = 0:3,
      expand = c(0, 0),
      name = "Net age (years)"
    ) +
    scale_y_continuous(
      labels = scales::percent,
      limits = c(0, 1),
      expand = c(0, 0),
      name = "Outcome of feeding attempt"
    ) +
    theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      strip.placement = "outside",
      panel.spacing.x = unit(1.2, "lines"),
      panel.spacing.y = unit(0.8, "lines"),
      legend.position = "bottom",
      legend.key.width = unit(2, "lines"),
      plot.margin = margin(5.5, 14, 5.5, 5.5)
    )
  out <- file.path(epi_dir("figures"), "net_decay.png")
  ggsave(out, fig, width = 8, height = 6.4, dpi = 300, bg = "white")
  cat("wrote", out, "\n")

  # the misfit table: the weighted RMS of each draw (R/net_sim_setup.R nets),
  # and the difference at 3 years from the curves
  at_3y <- bind_rows(
    long_parts(hut_curves, "hut_model"),
    long_parts(approx_curves, "approximation")
  ) %>%
    filter(near(t, 3)) %>%
    pivot_wider(names_from = model, values_from = value) %>%
    group_by(type, k, outcome = part) %>%
    summarise(at_3y = mean(approximation - hut_model), .groups = "drop")
  rms <- read_csv(
    file.path(fig5_dir, "net_draws_east_check.csv"),
    show_col_types = FALSE
  ) %>%
    mutate(k = round(k, 2)) %>%
    filter(type %in% names(net_labels), k %in% unique(hut_curves$k)) %>%
    pivot_longer(
      c(rms_dn, rms_rn, rms_s),
      names_to = "outcome",
      values_to = "rms"
    ) %>%
    mutate(
      outcome = c(rms_dn = "Killed", rms_rn = "Repelled", rms_s = "Fed")[
        outcome
      ]
    ) %>%
    group_by(type, k, outcome) %>%
    summarise(
      rms_median = median(rms),
      rms_q975 = quantile(rms, 0.975),
      .groups = "drop"
    ) %>%
    left_join(at_3y, by = c("type", "k", "outcome")) %>%
    mutate(
      type = factor(type, names(net_labels)),
      outcome = factor(outcome, parts)
    ) %>%
    arrange(type, k, outcome)
  stopifnot(nrow(rms) == length(net_labels) * 3 * length(parts), !anyNA(rms))
  out <- file.path(epi_dir("outputs"), "net_decay_misfit.csv")
  write_csv(rms, out)
  cat("wrote", out, "\n")
  print(
    rms %>%
      mutate(across(c(rms_median, rms_q975, at_3y), ~ signif(.x, 2))) %>%
      pivot_wider(
        names_from = outcome,
        values_from = c(rms_median, rms_q975, at_3y)
      ),
    width = 250
  )
}

# ---- the ratio panel with Churcher et al.'s nets -----------------------------
# Fig. 5's ratio panel (B) on its own, with the ratio under Churcher et al.
# (2024)'s nets added as a dashed line: both net types at the switch take their
# published nets at the same bioassay mortality k, as the tornado's "Nets" item
# (churcher_nets(), R/net_sim_functions.R; the same in both regions, so not
# mixed), from the emulator at the log EIR giving panel B's prevalence, the 8
# strata averaged as in R/net_sim_emulator.R ratio_panel. The panel otherwise as
# in Fig. 5 (ratio_panel(), R/ratio_panel.R), the same size.
# Writes figures/epi_impact/ratio_churcher_nets.png.
if (stage == "ratio_churcher") {
  suppressMessages(library(mgcv))
  source("R/net_effectiveness.R")
  source("R/ratio_panel.R")

  crossings <- read_csv(
    file.path(fig5_dir, "ratio_crossings.csv"),
    show_col_types = FALSE
  )
  panel_prevalence <- crossings$value[crossings$quantity == "prevalence"]

  # Churcher et al.'s nets at panel B's prevalence
  emulator <- read_emulator()
  panel_eirs <- eir_levels(emulator, panel_prevalence)
  stopifnot(!anyNA(panel_eirs$log_eir))
  churcher_ratio <- pyr_dual_curves(
    emulator,
    churcher_switch_nets(emulator),
    panel_eirs
  ) %>%
    group_by(k) %>%
    summarise(e = mean(e), e_d = mean(e_d), .groups = "drop") %>%
    mutate(ratio = e_d / e)
  cat(sprintf(
    "prevalence %.4f; break-even ratio 1/e* %.4f\n",
    panel_prevalence,
    1 / break_even
  ))
  cat(
    "Churcher et al.'s nets, ratio at k = 0, 0.25, 0.5, 0.75, 1:",
    sprintf(
      "%.3f",
      churcher_ratio$ratio[match(
        c(0, 25, 50, 75, 100),
        round(100 * churcher_ratio$k)
      )]
    ),
    "\n"
  )

  file <- file.path(epi_dir("figures"), "ratio_churcher_nets.png")
  ggsave(
    file,
    ratio_panel(fig5_dir, churcher_ratio),
    bg = "white",
    width = 3.5,
    height = 2.7,
    scale = 0.75,
    dpi = 400
  )
  cat("wrote", file, "\n")
}

# ---- the sensitivity tornado -------------------------------------------------
# Sensitivity of Fig. 5's maps, one input at a time (supplement), from the saved
# emulator and net draws only: no new simulations, no refit. The baseline is
# Fig. 5 (R/fig_ento_epi_impact.R): each map cell takes its own region's curves
# (curves_east.rds in Eastern and Southern Africa and Sudan, curves_west.rds
# elsewhere); the maps' classes come from each cell's interval probabilities
# between k knots, its band of PfPR in 2000 and its region, read from Fig. 5's
# caches (temporary/fig_ento_epi_impact_draws.rds and _regions.rds).
# Items: the strata (biting on people, indoor biting, seasonality: the strata
# with one level only); prevalence (every cell at PfPR 5% or 60%); the delivery
# cost (US$1.00 and US$3.50 per net, delivery_costs in R/net_effectiveness.R);
# the dual-AI product (PermaNet Dual, its nu alone:
# net_draws_<region>_permanet_dual.csv); the dual-AI net's decay as Churcher et
# al. (2024)'s (the dual-AI net's gamman = their pyrethroid-pyrrole net's at the
# same bioassay mortality k, every draw: data/raw/churcher2024/, appendix 5; its
# other inputs, rnm included, unchanged); the nets as Churcher et al. (2024)'s
# (both net types at the switch take their published dn0, rn0 and gamman at the
# same bioassay mortality, appendices 3 and 5 of data/raw/churcher2024/, and
# their rnm 0.24; the same in both regions and for every hut draw; the history's
# nets unchanged); emulator error (one N(0, RMSE^2) residual on y per stratum,
# prevalence level, hut draw and net type, the stratum's held-out RMSE of y,
# emulator_validation.csv; the same residuals in both regions); and the
# resistance scalings (the East's everywhere, or West and Central's everywhere).
# Outcomes: the maps' class fractions (% of the 2025 population at risk within
# the limits of transmission) of the marginal map (every stratum and hut-model
# draw a setting), and of the maps pinned at the 2.5th and 97.5th percentiles of
# the hut-model posterior of d(k) = e(k) - e* e_d(k). The baseline is checked
# against the fractions of Fig. 5's render
# (temporary/hut_model/fig5/class_shares.csv).
# Writes outputs/epi_impact/tornado.csv (marginal map) and tornado_pinned.csv
# (pinned maps), the dual-AI decay and Churcher et al. nets items' curves for
# their maps (the sensitivity_maps stage) to
# temporary/hut_model/fig5/curves_dual_decay.rds and curves_churcher_nets.rds,
# and figures/epi_impact/tornado.png: one figure of three columns (marginal,
# 2.5th percentile, 97.5th percentile), each a horizontal 100% stacked bar per
# item of the fractions in the maps' five classes, left to right pyrethroid-only
# >= 90%, >= 75%, uncertain, dual-AI >= 75%, >= 90%, in the maps' colours,
# washed out (blended 35% towards white) in the percentile columns as the bound
# rows of the hut-model net-composition figures; one row order for all three,
# ranked by the mean class in the marginal column (pyrethroid-only >= 90% = -2,
# >= 75% = -1, uncertain 0, dual-AI >= 75% = 1, >= 90% = 2, weighted by the
# fractions), highest at the top; the baseline in its place in that ranking, in
# bold, its bar taller than the others', with a gap either side.
if (stage == "tornado") {
  suppressMessages({
    library(mgcv)
    library(terra)
    library(ggtext)
  })
  source("R/net_effectiveness.R")
  source("R/cost_effective_maps.R")
  # the baseline: Fig. 5's curves of each region, with their log EIR at each
  # prevalence level and the break-even e*
  emulator <- read_emulator()
  saved_curves <- lapply(regions, read_curves)
  stopifnot(
    isTRUE(all.equal(saved_curves$east$levels, saved_curves$west$levels)),
    saved_curves$east$break_even == saved_curves$west$break_even
  )
  stratum_eirs <- saved_curves$east$levels
  baseline_break_even <- saved_curves$east$break_even
  baseline_curves <- lapply(saved_curves, function(saved_region) {
    select(saved_region$stratum_curves, stratum, prevalence, draw, k, e, e_d)
  })

  # the map cells (Fig. 5's caches; map_cells(), R/cost_effective_maps.R)
  cells <- fig5_cells()
  stopifnot(length(cells$east) == length(cells$cell))

  # curves from net draws (as R/net_sim_emulator.R curves, pyrethroid-only and
  # dual-AI nets; clamped to the design); eps: optional residuals on y (stratum,
  # prevalence, draw, type)
  curves_from <- function(draws, eps = NULL) {
    pyr_dual_curves(emulator, draws, stratum_eirs, eps)
  }
  # check: the East's net draws reproduce its saved curves
  net_draws <- lapply(regions, read_net_draws)
  check_curves <- curves_from(net_draws$east)
  cat(
    "curves_from vs saved curves (East), max |diff| e, e_d:",
    max(abs(check_curves$e - baseline_curves$east$e)),
    max(abs(check_curves$e_d - baseline_curves$east$e_d)),
    "\n"
  )
  stopifnot(
    max(abs(check_curves$e - baseline_curves$east$e)) < 1e-8,
    max(abs(check_curves$e_d - baseline_curves$east$e_d)) < 1e-8
  )
  rm(check_curves)

  # --- the maps' classes under an item ----------------------------------------
  # the classes' percentages of the map from the regions' stratum curves
  # stratum_curves (east, west), as Fig. 5's maps (R/cost_effective_maps.R):
  # marginal over the hut-model draws, or pinned at their quantile q; each cell
  # at the prevalence level band_prevalence of its band
  classes <- function(
    stratum_curves,
    e_star = baseline_break_even,
    band_prevalence = prevalence_levels,
    q = NULL
  ) {
    curve_points <- function(region_curves) {
      if (is.null(q)) {
        draw_points(region_curves, e_star)
      } else {
        pinned_points(region_curves, e_star, q)
      }
    }
    cell_band_index <- match(band_prevalence, prevalence_levels)[cells$band]
    class_table <- class_shares_table(
      cells,
      list(
        map = cell_classes(
          cells,
          curve_points(stratum_curves$east),
          curve_points(stratum_curves$west),
          cell_band_index
        )
      )
    )
    round(100 * setNames(class_table$share, class_table$class)[class_names], 1)
  }
  # --- the items' curves ------------------------------------------------------
  # the items' curves; Churcher et al. (2024)'s nets from churcher_net() and
  # churcher_nets() (R/net_sim_functions.R) dual-AI decay: the dual-AI net's
  # gamman Churcher et al.'s for pyrethroid-pyrrole nets at each k
  decay_net_draws <- lapply(net_draws, function(draws) {
    mutate(
      draws,
      gamman_dual = churcher_net("pyrethroid_pyrrole_nets.csv", k)$gamman
    )
  })
  # printed: the dual-AI half-lives of the item, and how many draws fall outside
  # the design's range of gamman (clamped)
  log_g_range <- emulator[[1]]$log_g_range
  cat(
    "Dual-AI decay item: Churcher et al. (2024) half-life",
    paste(
      sprintf(
        "%.2f",
        range(churcher_net("pyrethroid_pyrrole_nets.csv", k_grid)$gamman) *
          log(2) /
          year
      ),
      collapse = "-"
    ),
    "years; rows (draw, k) with the dual-AI gamman outside the design, clamped (of",
    nrow(decay_net_draws$east),
    "per region):\n"
  )
  print(map_dfr(
    decay_net_draws,
    function(draws) {
      tibble(
        below = sum(log(draws$gamman_dual) < log_g_range[1]),
        above = sum(log(draws$gamman_dual) > log_g_range[2])
      )
    },
    .id = "region"
  ))
  decay_curves <- lapply(decay_net_draws, curves_from)
  saveRDS(decay_curves, file.path(fig5_dir, "curves_dual_decay.rds"))
  # the dual-AI product: PermaNet Dual's draws
  product_curves <- lapply(regions, function(region) {
    curves_from(read_net_draws(paste0(region, "_permanet_dual")))
  })
  # Churcher et al.'s nets for both net types: without posterior draws, so one
  # draw, the same in both regions
  churcher_net_draws <- churcher_switch_nets(emulator)
  churcher_curves <- curves_from(churcher_net_draws)
  churcher_curves <- list(east = churcher_curves, west = churcher_curves)
  saveRDS(churcher_curves, file.path(fig5_dir, "curves_churcher_nets.rds"))
  # emulator error: one N(0, RMSE^2) residual on y per stratum, prevalence
  # level, draw and net type, with the stratum's held-out RMSE of y (seed 2026)
  validation <- read_csv(
    file.path(epi_dir("outputs"), "emulator_validation.csv"),
    show_col_types = FALSE
  ) %>%
    filter(stratum != "all") %>%
    mutate(stratum = as.integer(stratum))
  eps_of <- function(seed) {
    set.seed(seed)
    expand_grid(
      select(stratum_eirs, stratum, prevalence),
      draw = unique(net_draws$east$draw),
      type = c("pyr", "dual")
    ) %>%
      left_join(select(validation, stratum, y_rmse), by = "stratum") %>%
      mutate(eps = rnorm(n(), 0, y_rmse)) %>%
      select(-y_rmse)
  }
  error_curves <- lapply(net_draws, curves_from, eps = eps_of(2026))
  # the strata with one level of a setting
  strata_subset <- function(column, level) {
    lapply(baseline_curves, function(region_curves) {
      filter(
        region_curves,
        stratum %in% strata$stratum[strata[[column]] == level]
      )
    })
  }

  # --- the items, and their maps' classes -------------------------------------
  # an item: its name and value (the tables' columns), the regions' stratum
  # curves (east, west), its label in the figure (by default "item: value"), the
  # break-even e* and each band's prevalence level
  item <- function(
    item,
    value,
    stratum_curves,
    label = paste0(item, ": ", value),
    e_star = baseline_break_even,
    band_prevalence = prevalence_levels
  ) {
    list(
      item = item,
      value = value,
      label = label,
      sc = stratum_curves,
      estar = e_star,
      band_prev = band_prevalence
    )
  }
  every_band <- function(prevalence) rep(prevalence, length(prevalence_levels))
  items <- list(
    item("Baseline", "as Fig. 5", baseline_curves, label = "Baseline"),
    item("Biting on people", "high", strata_subset("biting_people", "high")),
    item("Biting on people", "low", strata_subset("biting_people", "low")),
    item("Indoor biting", "high", strata_subset("biting_indoors", "high")),
    item("Indoor biting", "low", strata_subset("biting_indoors", "low")),
    item("Seasonality", "seasonal", strata_subset("seasonality", "seasonal")),
    item("Seasonality", "perennial", strata_subset("seasonality", "perennial")),
    item(
      "Prevalence",
      "every cell at PfPR 5%",
      baseline_curves,
      label = "Prevalence: all at PfPR 5%",
      band_prevalence = every_band(0.05)
    ),
    item(
      "Prevalence",
      "every cell at PfPR 60%",
      baseline_curves,
      label = "Prevalence: all at PfPR 60%",
      band_prevalence = every_band(0.6)
    ),
    item(
      "Delivery cost",
      "$1 per net",
      baseline_curves,
      label = "Delivery cost: $1",
      e_star = net_break_even(delivery_costs[["low"]])
    ),
    item(
      "Delivery cost",
      "$3.50 per net",
      baseline_curves,
      label = "Delivery cost: $3.50",
      e_star = net_break_even(delivery_costs[["high"]])
    ),
    item("Dual-AI product", "PermaNet Dual", product_curves),
    item(
      "Dual-AI decay",
      "Churcher et al. (2024): pyrethroid-pyrrole gamman",
      decay_curves,
      label = "Dual-AI decay: Churcher et al."
    ),
    item(
      "Nets",
      "Churcher et al. (2024): dn0, rn0, gamman, rnm 0.24",
      churcher_curves,
      label = "Nets: Churcher et al."
    ),
    item("Emulator error", "added", error_curves),
    item(
      "Resistance scalings",
      "East everywhere",
      list(east = baseline_curves$east, west = baseline_curves$east)
    ),
    item(
      "Resistance scalings",
      "West and Central everywhere",
      list(east = baseline_curves$west, west = baseline_curves$west),
      label = "Resistance scalings: West/Central everywhere"
    )
  )
  # every item's class percentages: of the marginal map (tornado_table), and of
  # the maps pinned at the 2.5th and 97.5th percentiles (tornado_pinned)
  class_columns <- function(percentages) {
    as_tibble(as.list(percentages[class_names]))
  }
  tornado_table <- map_dfr(items, function(this_item) {
    bind_cols(
      tibble(item = this_item$item, value = this_item$value),
      class_columns(classes(this_item$sc, this_item$estar, this_item$band_prev))
    )
  })
  tornado_pinned <- map_dfr(items, function(this_item) {
    map_dfr(c(0.025, 0.975), function(q) {
      bind_cols(
        tibble(item = this_item$item, value = this_item$value, quantile = q),
        class_columns(classes(
          this_item$sc,
          this_item$estar,
          this_item$band_prev,
          q
        ))
      )
    })
  })
  # the baseline against Fig. 5's render
  rendered <- read_rendered()
  render_shares <- function(map_name) {
    with(
      filter(rendered, map == map_name),
      setNames(100 * share, class)[class_names]
    )
  }
  baseline_marginal <- unlist(tornado_table[1, class_names])
  baseline_pinned <- as.matrix(tornado_pinned[
    tornado_pinned$item == "Baseline",
    class_names
  ])
  stopifnot(
    isTRUE(all.equal(
      baseline_marginal,
      render_shares("marginal"),
      check.attributes = FALSE,
      tolerance = 0.002
    )),
    isTRUE(all.equal(
      baseline_pinned[1, ],
      render_shares("pinned_lo"),
      check.attributes = FALSE,
      tolerance = 0.002
    )),
    isTRUE(all.equal(
      baseline_pinned[2, ],
      render_shares("pinned_hi"),
      check.attributes = FALSE,
      tolerance = 0.002
    ))
  )
  write_csv(tornado_table, file.path(epi_dir("outputs"), "tornado.csv"))
  write_csv(tornado_pinned, file.path(epi_dir("outputs"), "tornado_pinned.csv"))
  options(width = 250)
  print(as.data.frame(tornado_table), digits = 3, row.names = FALSE)
  print(as.data.frame(tornado_pinned), digits = 3, row.names = FALSE)

  # --- the figure -------------------------------------------------------------
  plot_tab <- bind_rows(
    select(tornado_table, item, value, all_of(class_names)) %>%
      mutate(map = "Marginal"),
    tornado_pinned %>%
      mutate(map = sprintf("%.1fth percentile", 100 * quantile)) %>%
      select(-quantile)
  ) %>%
    mutate(
      map = factor(map, c("Marginal", "2.5th percentile", "97.5th percentile"))
    )
  stopifnot(!anyNA(plot_tab$map), all(count(plot_tab, item, value)$n == 3))

  class_labels <- c(
    pyrethroid = "Pyrethroid-only ≥90%",
    pyrethroid_probable = "Pyrethroid-only ≥75%",
    uncertain = "Uncertain",
    dual_ai_probable = "Dual-AI ≥75%",
    dual_ai = "Dual-AI ≥90%"
  )
  class_values <- c(
    pyrethroid = -2,
    pyrethroid_probable = -1,
    uncertain = 0,
    dual_ai_probable = 1,
    dual_ai = 2
  )

  item_labels <- map_dfr(items, function(this_item) {
    tibble(
      item = this_item$item,
      value = this_item$value,
      label = this_item$label
    )
  })

  # the rows ranked by the mean class in the marginal column; y with the
  # baseline at 0 and a gap of half a row either side
  plot_long <- plot_tab %>%
    pivot_longer(all_of(class_names), names_to = "class", values_to = "share")
  item_rows <- plot_long %>%
    filter(map == "Marginal") %>%
    group_by(item, value) %>%
    summarise(
      score = sum(share * class_values[class]) / 100,
      .groups = "drop"
    ) %>%
    left_join(item_labels, by = c("item", "value")) %>%
    arrange(desc(score)) %>%
    mutate(
      r = seq_len(n()),
      rb = r[item == "Baseline"],
      y = case_when(r < rb ~ rb - r + 0.5, r > rb ~ rb - r - 0.5, TRUE ~ 0),
      side = if_else(item == "Baseline", "baseline", "other")
    )
  stopifnot(!anyNA(item_rows$label))
  cat("rows from the top (mean class, marginal map):\n")
  print(
    as.data.frame(select(item_rows, label, score)),
    digits = 3,
    row.names = FALSE
  )

  # the percentile columns washed out: the maps' colours blended 35% towards
  # white, as the bound rows of the hut-model net-composition figures
  # (R/fig_hut_net_composition.R); the legend in full colour
  fill_values <- c(
    class_colours,
    setNames(wash(class_colours), paste0(names(class_colours), "_wash"))
  )
  plot_data <- plot_long %>%
    left_join(select(item_rows, item, value, y), by = c("item", "value")) %>%
    mutate(
      fill = if_else(map == "Marginal", class, paste0(class, "_wash")),
      class = factor(class, rev(names(class_colours))),
      share = share / 100
    )
  stopifnot(!anyNA(plot_data$y), all(plot_data$fill %in% names(fill_values)))

  # the baseline's bars taller than the others'
  fig <- ggplot(plot_data, aes(x = share, y = y, fill = fill, group = class)) +
    geom_col(
      data = filter(plot_data, item != "Baseline"),
      orientation = "y",
      width = 0.6,
      position = position_fill()
    ) +
    geom_col(
      data = filter(plot_data, item == "Baseline"),
      orientation = "y",
      width = 0.9,
      position = position_fill()
    ) +
    facet_wrap(~map, nrow = 1) +
    scale_fill_manual(
      values = fill_values,
      labels = class_labels,
      breaks = names(class_colours),
      name = NULL
    ) +
    scale_x_continuous(
      labels = scales::percent,
      breaks = c(0, 0.5, 1),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = item_rows$y,
      labels = if_else(
        item_rows$side == "baseline",
        paste0("**", item_rows$label, "**"),
        item_rows$label
      ),
      expand = expansion(add = 0.5)
    ) +
    labs(x = "Population at risk", y = NULL) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.y.left = element_markdown(colour = "black"),
      strip.text = element_text(size = 9),
      panel.spacing.x = unit(0.8, "cm"),
      legend.position = "bottom",
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.35, "cm"),
      plot.margin = margin(5.5, 14, 5.5, 5.5)
    ) +
    guides(fill = guide_legend(nrow = 1))
  file <- file.path(epi_dir("figures"), "tornado.png")
  ggsave(file, fig, width = 7, height = 4.6, dpi = 300, bg = "white")
  cat("wrote", file, "\n")
}

# ---- the sensitivity maps ----------------------------------------------------
# The map of Fig. 5 (panel D: the most cost-effective net type in 2025, marginal
# over the hut-model posterior) under tornado items, one map per item in
# map_items: dual_decay, the dual-AI net's gamman Churcher et al. (2024)'s for
# pyrethroid-pyrrole nets at the same bioassay mortality; and churcher_nets,
# both net types at the switch Churcher et al.'s nets (the tornado stage, which
# writes each item's curves to temporary/hut_model/fig5/curves_<item>.rds). The
# maps are drawn by Fig. 5's own functions (R/cost_effective_maps.R) from Fig.
# 5's caches (temporary/fig_ento_epi_impact_draws.rds and _regions.rds), as the
# map of the two-map figure, map A, with its legend. Checks: Fig. 5's map from
# the same functions has the class fractions of Fig. 5's render
# (temporary/hut_model/fig5/class_shares.csv), and each item's map those of its
# tornado row (tornado.csv).
# Writes figures/epi_impact/sensitivity_<item>_map.png and
# outputs/epi_impact/sensitivity_class_shares.csv (map: baseline, Fig. 5's map,
# or the item; class; people; share, the fraction of the population at risk in
# 2025 within the limits of transmission).
if (stage == "sensitivity_maps") {
  suppressMessages({
    source("R/packages.R")
    source("R/functions.R")
  })
  source("R/net_effectiveness.R")
  source("R/cost_effective_maps.R")

  # Fig. 5's map cells (its caches; map_cells())
  cells <- fig5_cells()
  # the items mapped: their names in tornado.csv
  map_items <- c(dual_decay = "Dual-AI decay", churcher_nets = "Nets")
  # the stratum curves of each region: Fig. 5's and the items'
  curve_sets <- c(
    list(
      baseline = lapply(regions, function(region) {
        curves <- read_curves(region)
        stopifnot(isTRUE(all.equal(curves$break_even, break_even)))
        curves$stratum_curves
      })
    ),
    lapply(setNames(nm = names(map_items)), function(item_name) {
      readRDS(file.path(fig5_dir, paste0("curves_", item_name, ".rds")))
    })
  )
  prevalence_levels <- sort(unique(curve_sets$baseline$east$prevalence))
  stopifnot(all(map_lgl(
    curve_sets,
    ~ identical(sort(unique(.x$east$prevalence)), prevalence_levels)
  )))

  # the maps' classes, every stratum and hut-model draw a setting (the marginal
  # map), and the fraction of the population at risk in each class
  classes <- lapply(curve_sets, function(set_curves) {
    cell_classes(
      cells,
      draw_points(set_curves$east, break_even),
      draw_points(set_curves$west, break_even)
    )
  })
  class_shares <- class_shares_table(cells, classes)
  # the percentage of the population at risk in each class, for one map
  shares_of <- function(map_name) {
    with(
      filter(class_shares, map == map_name),
      setNames(100 * share, as.character(class))[class_names]
    )
  }
  # checks: Fig. 5's map has its render's class fractions, and each item's map
  # its tornado row's (to the tornado's rounding)
  rendered <- read_rendered() %>% filter(map == "marginal")
  tornado <- read_csv(
    file.path(epi_dir("outputs"), "tornado.csv"),
    show_col_types = FALSE
  )
  stopifnot(
    max(abs(
      shares_of("baseline") -
        100 * rendered$share[match(class_names, rendered$class)]
    )) <
      1e-6
  )
  for (item_name in names(map_items)) {
    tornado_row <- filter(tornado, item == map_items[[item_name]])
    stopifnot(
      nrow(tornado_row) == 1,
      max(abs(shares_of(item_name) - unlist(tornado_row[class_names]))) <=
        0.05 + 1e-9
    )
  }
  write_csv(
    class_shares,
    file.path(epi_dir("outputs"), "sensitivity_class_shares.csv")
  )
  cat(
    "Classes of the maps (% of the population at risk in 2025 within the limits of transmission):\n"
  )
  print(
    as.data.frame(do.call(
      rbind,
      lapply(setNames(nm = names(curve_sets)), shares_of)
    )),
    digits = 3
  )

  # the maps, their size and legend as map A of the two-map figure
  # (epi_impact_pinned_figure())
  for (item_name in names(map_items)) {
    fig <- cost_effective_panel(cells, classes[[item_name]]) +
      pinned_legend_inset() +
      plot_layout(design = "#A", widths = unit(c(0.3, pinned_map_width), "in"))
    file <- file.path(
      epi_dir("figures"),
      paste0("sensitivity_", item_name, "_map.png")
    )
    ggsave(
      file,
      fig,
      bg = "white",
      width = 6.613,
      height = 6.983,
      scale = 0.75,
      dpi = 400
    )
    cat("wrote", file, "\n")
  }
}


# ---- ITN use and countries by class ------------------------------------------
# For each class of Fig. 5D's map (marginal over the hut-model draws) at
# posterior probability 0.75 (pyrethroid-only: probability at least 0.75 that
# pyrethroid-only nets are more cost-effective; dual-AI: at most 0.25;
# uncertain: between), weighted by the population at risk in 2025 within the
# limits of transmission as class_shares.csv is: the fraction of its
# population at risk that did not use an ITN in 2025, 1 minus ITN use of any
# type from MITN run 06 (data/clean/net_use_run06_cube.tif, layer nets_2025,
# from the corrected 2025 layer, not padded; conventional ITNs count as whole
# nets; 0 at the cells outside the net crop's 44 countries,
# net_use_run06_filled.tif, whose fraction is printed); and the fraction that
# lives in Nigeria, and in the Democratic Republic of the Congo. Also the five
# classes among ITN users and non-users, among the non-users of the five
# countries with the most of them, and ITN use each year 2000-2025, all
# weighted by the population at risk in 2025 (below). Writes classes_2025.csv,
# classes_by_itn_use_2025.csv, top_non_user_countries_2025.csv and
# itn_use_by_year.csv to outputs/epi_impact/ (not committed). The classes are
# Fig. 5's, rebuilt from its saved curves and map cells (as the tornado's
# baseline) and checked against its class_shares.csv.
if (stage == "classes_2025") {
  suppressMessages(library(terra))
  source("R/net_effectiveness.R")
  source("R/cost_effective_maps.R")

  cells <- fig5_cells()
  points <- lapply(regions, function(region) {
    curves <- read_curves(region)
    draw_points(
      select(curves$stratum_curves, stratum, prevalence, draw, k, e, e_d),
      curves$break_even
    )
  })
  classes <- cell_classes(cells, points$east, points$west)
  rebuilt <- class_shares_table(cells, list(marginal = classes))
  rendered <- read_rendered() %>% filter(map == "marginal")
  stopifnot(max(abs(rebuilt$share -
                      rendered$share[match(rebuilt$class, rendered$class)])) <
              1e-9)

  layer <- function(file) {
    terra::values(rast(file)[["nets_2025"]], mat = FALSE)[cells$cell]
  }
  by_class <- tibble(
    class = c("pyrethroid-only", "pyrethroid-only", "uncertain", "dual-AI",
              "dual-AI")[classes],
    people = cells$people,
    use = layer("data/clean/net_use_run06_cube.tif"),
    filled = layer("data/clean/net_use_run06_filled.tif") == 1,
    country = as.character(terra::extract(
      rast("data/clean/country_raster.tif"), cells$cell)$country_name)
  )[cells$in_limits, ]
  stopifnot(!anyNA(by_class$use))
  # print a table rounded, and write it unrounded to outputs/epi_impact/
  report_table <- function(table, file) {
    write_csv(table, file.path(epi_dir("outputs"), file))
    print(as.data.frame(mutate(table, across(where(is.double),
                                             ~ round(.x, 1)))),
          row.names = FALSE)
  }
  cat("\nClasses of Fig. 5D's map at posterior probability 0.75, 2025 (% of",
      "the class's population at risk within the limits of transmission):\n")
  options(width = 200)
  report_table(
    bind_rows(by_class, mutate(by_class, class = "all")) %>%
      group_by(class) %>%
      summarise(
        population_at_risk_millions = sum(people) / 1e6,
        no_itn = 100 * sum(people * (1 - use)) / sum(people),
        outside_net_crop = 100 * sum(people[filled]) / sum(people),
        nigeria = 100 * sum(people[country %in% "Nigeria"]) / sum(people),
        dr_congo = 100 * sum(people[country %in% "DR Congo"]) / sum(people),
        .groups = "drop"
      ) %>%
      arrange(match(class, c("dual-AI", "uncertain", "pyrethroid-only",
                             "all"))),
    "classes_2025.csv")

  # the five classes (probability 0.9 and 0.75) among the people at risk who
  # used an ITN in 2025 and those who did not (each cell's population at risk
  # times its use, or one minus it); the five countries with the most people
  # at risk not using an ITN, and the classes among the non-users of the first
  # 1 to 5 of them together, with the fraction of all non-users they hold
  by_class <- by_class %>%
    mutate(class5 = factor(class_names[classes[cells$in_limits]],
                           levels = class_names),
           users = people * use, non_users = people * (1 - use))
  percent_by_class <- function(data, weight) {
    data %>%
      group_by(class5, .drop = FALSE) %>%
      summarise(people = sum(.data[[weight]]), .groups = "drop") %>%
      mutate(percent = 100 * people / sum(people)) %>%
      select(class5, percent) %>%
      pivot_wider(names_from = class5, values_from = percent)
  }
  cat("\nThe five classes (% of the people at risk in 2025 within the limits",
      "of transmission who used an ITN, and who did not):\n")
  report_table(
    bind_rows(
      "used an ITN" = percent_by_class(by_class, "users"),
      "did not" = percent_by_class(by_class, "non_users"),
      .id = "group") %>%
      mutate(people_millions = c(sum(by_class$users),
                                 sum(by_class$non_users)) / 1e6,
             .after = group),
    "classes_by_itn_use_2025.csv")
  top_countries <- by_class %>%
    group_by(country) %>%
    summarise(non_users = sum(non_users), .groups = "drop") %>%
    arrange(desc(non_users)) %>%
    slice_head(n = 5)
  cat("\nThe five countries with the most people at risk not using an ITN in",
      "2025, and the classes among the non-users of the first 1-5 together",
      "(%; of_all_non_users: % of all non-users in those countries):\n")
  report_table(
    bind_rows(lapply(seq_len(nrow(top_countries)), function(n) {
      countries <- top_countries$country[seq_len(n)]
      in_set <- filter(by_class, country %in% countries)
      tibble(added = countries[n],
             non_users_millions = top_countries$non_users[n] / 1e6,
             of_all_non_users = 100 * sum(in_set$non_users) /
               sum(by_class$non_users)) %>%
        bind_cols(percent_by_class(in_set, "non_users"))
    })),
    "top_non_user_countries_2025.csv")

  # ITN use (any type) each year, weighted by the population at risk in 2025
  # within the limits of transmission
  use_cube <- rast("data/clean/net_use_run06_cube.tif")
  weights <- cells$people[cells$in_limits]
  at_cells <- cells$cell[cells$in_limits]
  cat("\nITN use each year (%, weighted by the population at risk in 2025",
      "within the limits of transmission):\n")
  report_table(
    tibble(year = as.integer(sub("^nets_", "", names(use_cube)))) %>%
      mutate(itn_use = vapply(names(use_cube), function(name) {
        use <- terra::values(use_cube[[name]], mat = FALSE)[at_cells]
        100 * sum(weights * use) / sum(weights)
      }, 0)),
    "itn_use_by_year.csv")
}

# ---- Symons et al. on clinical incidence ------------------------------------
# Symons et al.'s relative effectiveness of pyrethroid-only nets, converted from
# the log-odds of PfPR to all-age clinical incidence by MAP's route
# (R/symons_incidence.R: the Cameron et al. 2015 ensemble as MAP's
# build.prev.inc() uses it), and averaged over the population at risk in
# Africa in 2025 as our curves are (symons stage):
#   - each map cell with a population at risk (population in 2025 times PfPR
#     in 2000, at the cells with a susceptibility map, as Fig. 5 weights its
#     cells): our PfPR in 2000 as its PfPR without nets, MAP's seasonality and
#     baseline PfPR in 2000; cells grouped by PfPR and baseline rounded to 0.01
#     and seasonality to 0.1;
#   - nets at symons_use (43%, our runs' mean use);
#   - 200 draws, each one of MAP's realisations of the ensemble and one draw of
#     Symons et al.'s coefficients (independent normals), with MAP's cap (a
#     cell above PfPR 0.596 takes the curve at 0.596);
#   - each draw's curve the population-at-risk weighted mean over the cells.
# Writes temporary/hut_model/fig5/symons_converted.rds (the curve's mean and
# 95% interval at each k; no MAP inputs). About 10 minutes.
if (stage == "symons_conversion") {
  suppressMessages(library(terra))
  source("R/functions.R")
  source("R/symons_incidence.R")
  n_draws <- 200

  population <- c(rast("data/clean/pop_cube.tif"),
                  rast("data/clean/pop_cube_future.tif"))
  names(population) <- sub("^pop_", "", names(population))
  pfpr_2000 <- rast("data/clean/pfpr_2000.tif")
  at_risk <- terra::mask(population[["2025"]] * pfpr_2000,
                         rast(ir_map_files("llin_effective", 2025)))
  cells <- tibble(
    people = terra::values(at_risk, mat = FALSE),
    p0 = terra::values(pfpr_2000, mat = FALSE),
    seasonality = terra::values(symons_seasonality, mat = FALSE),
    baseline = terra::values(symons_baseline, mat = FALSE)
  ) %>%
    filter(!is.na(people), people > 0)
  # cells MAP's layers don't cover are dropped
  covered <- !is.na(cells$seasonality) & !is.na(cells$baseline)
  cat(sprintf("%.2f%% of the population at risk outside MAP's layers (dropped)\n",
              100 * sum(cells$people[!covered]) / sum(cells$people)))
  cells <- cells[covered, ]
  cell_groups <- cells %>%
    mutate(p0 = round(p0, 2), seasonality = round(seasonality, 1),
           baseline = round(baseline, 2)) %>%
    group_by(p0, seasonality, baseline) %>%
    summarise(people = sum(people), .groups = "drop") %>%
    mutate(weight = people / sum(people))
  cat(nrow(cells), "cells,", sum(cells$people) / 1e6,
      "million people at risk, in", nrow(cell_groups), "groups\n")

  set.seed(2026)
  betas <- cbind(
    physical = rnorm(n_draws, symons_beta[["physical"]],
                     symons_beta_sd[["physical"]]),
    penalty = rnorm(n_draws, symons_beta[["penalty"]],
                    symons_beta_sd[["penalty"]]))
  draws <- t(vapply(seq_len(n_draws), function(i) {
    e <- symons_curves(cell_groups$p0, k_grid, cell_groups$seasonality,
                       cell_groups$baseline,
                       incidence = cameron_incidence(realisations = i),
                       beta = betas[i, ])
    colSums(e * cell_groups$weight, na.rm = TRUE) /
      colSums((!is.na(e)) * cell_groups$weight)
  }, numeric(length(k_grid))))
  converted <- tibble(k = k_grid, mean = colMeans(draws),
                      lower = apply(draws, 2, quantile, 0.025),
                      upper = apply(draws, 2, quantile, 0.975))
  file <- file.path(fig5_dir, "symons_converted.rds")
  saveRDS(converted, file)
  cat("wrote", file, "\n")
}

# ---- relative cases averted, with Symons et al. -----------------------------
# Relative cases averted against bioassay mortality k, as Fig. 5's curves
# define them (relative_averted(), R/net_sim_functions.R: clinical cases averted
# over 3 years after a campaign, relative to a pyrethroid-only net at k = 1),
# for pyrethroid-only nets (e) and dual-AI nets (e_d), averaged over the
# population at risk in Africa in 2025: each region's curves (the 8 settings
# averaged) at each prevalence level, weighted by the population at risk in
# 2025 of Fig. 5's map cells in that region and band of PfPR in 2000
# (map_cells()), draw by draw: the hut model's nets, posterior means and
# pointwise 95% intervals over its 200 draws (solid, both panels). Compared
# (dashed) in panel A with Churcher et al. (2024)'s nets for both net types
# (churcher_nets(); one set of published values, so no interval), from the same
# emulator and averaging, and in panel B with Symons et al.
#
# Symons et al. (2025, Lancet; MAP's PMI analysis) add the ITN effect to logit
# PfPR2-10 as f(use, baseline) (beta0 + beta1 (1 - k)), with beta0 -1.68 (SD
# 0.11) and beta1 0.78 (SD 0.12), so a pyrethroid-only net's effect relative to
# that at k = 1 is 1 + (beta1 / beta0) (1 - k) on the log-odds of PfPR;
# non-pyrethroid nets restore it to 1 at every k. Their pyrethroid-only line is
# converted to clinical incidence by MAP's route and averaged over the
# population at risk in Africa (symons_conversion), its pointwise 95% interval
# dotted.
#   writes figures/epi_impact/relative_effectiveness_symons.png
if (stage == "symons") {
  suppressMessages(library(terra))
  source("R/net_effectiveness.R")
  source("R/cost_effective_maps.R")

  # each region and prevalence level's fraction of the population at risk
  cells <- fig5_cells()
  levels_prevalence <- sort(unique(read_curves("east")$levels$prevalence))
  par_weights <- tibble(
    region = ifelse(cells$east, "east", "west"),
    prevalence = levels_prevalence[cells$band],
    people = cells$people
  ) %>%
    group_by(region, prevalence) %>%
    summarise(weight = sum(people), .groups = "drop") %>%
    mutate(weight = weight / sum(weight))
  stopifnot(!anyNA(par_weights$prevalence))
  cat("population at risk in 2025 by region and prevalence level (%):\n")
  print(as.data.frame(par_weights %>% mutate(weight = round(100 * weight, 1))),
        row.names = FALSE)

  # the curves averaged over the population at risk, per draw
  par_average <- function(curves) {
    bind_rows(curves, .id = "region") %>%
      group_by(region, prevalence, draw, k) %>%
      summarise(e = mean(e), e_d = mean(e_d), .groups = "drop") %>%
      inner_join(par_weights, by = c("region", "prevalence")) %>%
      group_by(draw, k) %>%
      summarise(pyrethroid = sum(weight * e), dual_ai = sum(weight * e_d),
                .groups = "drop") %>%
      pivot_longer(c(pyrethroid, dual_ai), names_to = "net",
                   values_to = "value") %>%
      group_by(net, k) %>%
      summarise(mean = mean(value), lower = quantile(value, 0.025),
                upper = quantile(value, 0.975), .groups = "drop")
  }
  panels <- c(churcher = "A) Churcher et al.", symons = "B) Symons et al.")
  hut_model <- par_average(
    lapply(regions, function(region) read_curves(region)$stratum_curves))
  ours <- bind_rows(lapply(panels, function(panel) {
    mutate(hut_model, panel = panel)
  }))
  churcher <- par_average(
    readRDS(file.path(fig5_dir, "curves_churcher_nets.rds"))) %>%
    mutate(panel = panels[["churcher"]], lower = NA, upper = NA)

  # Symons et al.
  symons_pyrethroid <- readRDS(file.path(fig5_dir, "symons_converted.rds")) %>%
    mutate(net = "pyrethroid")
  symons <- bind_rows(
    symons_pyrethroid,
    tibble(k = k_grid, mean = 1, lower = NA, upper = NA, net = "dual_ai")) %>%
    mutate(panel = panels[["symons"]])
  comparisons <- bind_rows(churcher, symons)

  at <- c(0, 0.25, 0.5, 0.75)
  cat("\nrelative cases averted (posterior mean [95% interval]) at k =",
      paste(at, collapse = ", "), "\n")
  print(as.data.frame(
    bind_rows(mutate(hut_model, source = "hut model"),
              mutate(churcher, source = "Churcher et al.'s nets"),
              mutate(symons, source = "Symons et al.")) %>%
      filter(round(100 * k) %in% (100 * at)) %>%
      transmute(source, net, k,
                value = ifelse(is.na(lower) | lower == upper,
                               sprintf("%.3f", mean),
                               sprintf("%.3f [%.3f, %.3f]", mean, lower,
                                       upper)))),
    row.names = FALSE)

  net_labels <- c(pyrethroid = "Pyrethroid-only", dual_ai = "Dual-AI")
  net_colours <- c(pyrethroid = pyrethroid_colour, dual_ai = dual_ai_colour)
  # ours in light versions of the net colours (lines 55% of the way to white,
  # ribbons faint), the comparisons in slightly darker ones (20% of the way to
  # black) so they keep their hue, drawn over ours
  ribbon_colours <- net_colours
  net_colours <- c(scales::col_mix(net_colours, "white", 0.55),
                   setNames(scales::col_mix(net_colours, "black", 0.2),
                            paste0(names(net_colours), "_comparison")))
  comparisons <- mutate(comparisons, net = paste0(net, "_comparison"))
  plot <- ggplot(mapping = aes(x = 100 * k, colour = net, fill = net)) +
    geom_ribbon(data = ours, aes(ymin = lower, ymax = upper), alpha = 0.12,
                colour = NA) +
    geom_line(data = ours, aes(y = mean, linetype = "This study"),
              linewidth = 0.8) +
    geom_line(data = comparisons, aes(y = mean, linetype = "Comparison"),
              linewidth = 0.8) +
    # the comparison's 95% interval as dotted lines, so it is not read as ours
    geom_line(data = filter(comparisons, !is.na(lower)), aes(y = lower),
              linetype = "dotted", linewidth = 0.6) +
    geom_line(data = filter(comparisons, !is.na(lower)), aes(y = upper),
              linetype = "dotted", linewidth = 0.6) +
    facet_wrap(~ panel) +
    scale_colour_manual(values = net_colours, labels = net_labels,
                        breaks = names(net_labels), name = NULL) +
    scale_fill_manual(values = ribbon_colours, labels = net_labels,
                      breaks = names(net_labels), name = NULL) +
    scale_linetype_manual(values = c("This study" = "solid",
                                     "Comparison" = "dashed"),
                          breaks = c("This study", "Comparison"),
                          name = NULL) +
    scale_x_continuous(labels = function(x) paste0(x, "%"),
                       expand = expansion(add = 2)) +
    coord_cartesian(ylim = c(0, NA)) +
    labs(x = "Bioassay mortality", y = "Relative cases averted") +
    theme_minimal() +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          panel.spacing.x = unit(24, "pt"),
          legend.key.width = unit(28, "pt"),
          plot.margin = margin(5.5, 16, 5.5, 5.5),
          strip.text = element_text(hjust = 0, size = 11))
  file <- file.path(epi_dir("figures"), "relative_effectiveness_symons.png")
  ggsave(file, plot, bg = "white", width = 8, height = 4.2, dpi = 300)
  cat("wrote", file, "\n")
}
