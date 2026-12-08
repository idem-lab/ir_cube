# Supplement figures of the final hut model: the fit to the data, the deviations
# of the arms from the typical trial, and the modelled killing against
# resistance and net age. Predictions at a typical trial (site, trial, arm and
# 24 h fraction trial effects zero), killing of the An. gambiae complex in West
# and Central Africa (resistance scaling 1): hut mortality by 72 h
# 1 - exp(-(e^alpha + H)), by 24 h plogis(beta_t + gamma_t t) (1 - exp(-(e^alpha
# + H))), t net age (years), beta_t, gamma_t by net type. Spline k form:
# pyrethroid hazard lambda(k) 2^(-t / T_pyr), PBO phi (lambda(1) - lambda(k))
# 2^(-t / T_PBO), chlorfenapyr eta_chl 2^(-t / T_chl); nets: pyrethroid-only
# lambda, PBO ell_B lambda + PBO, dual-AI lambda + chlorfenapyr.
# Survey product weights (survey_product_weights.csv: product fractions within
# each net type, DHS/MIS 2017-22 pooled): a net type's curves are the weighted
# average over its products of the proportion killed, each product's net hazard
# times exp(nu_p); products not in the hut data get a new draw nu ~ N(0,
# sigma_nu^2). The stacked hazards are scaled by the effective multiplier -log(1
# - weighted proportion killed by the net) / H, per draw.
# Figures in FIGS.
# - Fit to data (fit.png): hut mortality (background included), posterior mean
#   and 95% interval, against k for new nets at 24 h and at 72 h, with the
#   new-net arms that report that time point at the posterior mean of their
#   population's fitted k, a horizontal line spanning its 95% interval (open
#   points: no own bioassay of the population, k from the bioassay model and
#   nearby bioassays); and at 72 h against t at the median bioassay mortality of
#   the arms in trials that tested aged nets (those trials' arms pooled by
#   trial, product and age, joined by trial and product; open points:
#   trial-product series whose population has no bioassay). Every data point has
#   a vertical Jeffreys 95% interval of its raw proportion; the data are drawn
#   first, then the 95% ribbon on top at alpha 0.7 with its fill chosen so that
#   over white it renders the ribbon colour at alpha 0.25 (per channel c = (t -
#   (1 - a)) / a, t = 0.75 + 0.25 net colour), then the mean line.
# - Population deviation (popdev.png): new nets, 24 h and 72 h by net type. Per
#   arm a 30% normal ellipse of the posterior joint of (population k, the arm's
#   fitted mortality at that time with all effects); grey raw point (x: pooled
#   own bioassays for the net's pyrethroid, else all the population's;
#   posterior-mean k when the population has none (open); y: d/n) joined by a
#   solid line to the ellipse centre; dashed line from the centre to the
#   typical-trial mortality averaged over the population's k draws. Typical
#   curve and ribbon (alpha 0.25) beneath.
# - Model behaviour (resistance.png against k for new nets; age.png against t at
#   k = 50%): no data and no background; three columns, pyrethroid-only,
#   pyrethroid-PBO, dual-AI, PBO at East African sites (phi_E). Top row:
#   proportion killed by the net by 72 h, 1 - exp(-hazard) (labelled hut
#   mortality by 72 h), posterior mean and 95% interval; bottom row: posterior
#   means of the killing hazards, stacked (top to bottom: PBO, additional
#   pyrethroid in PBO nets [the (ell_B - 1) part of the pyrethroid hazard of a
#   PBO net: a difference in the pyrethroid's effect in that net type
#   (concentration, bioavailability, design), not extra chemical], pyrethroid,
#   chlorfenapyr), proportion killed on the right-hand axis. Dotted, PBO column:
#   the PBO net at West and Central African sites (phi), posterior mean (top)
#   and top of its hazard stack (bottom). Rscript R/fig_hut_fit.R
suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source("R/hut_model_functions.R")

# ---- settings ----------------------------------------------------------------
# the hut-trial tables and the final fit's model data; the four net columns of
# the figures, their colours, and the grids of k and net age the curves use
tables <- hut_tables()
sd <- readRDS(file.path(HUT_TMP, "model_data", paste0(FIT, ".rds")))
nets <- c(
  pyrethroid = "Pyrethroid-only",
  pbo_west = "PBO, West and Central",
  pbo_east = "PBO, East",
  dual = "Dual-AI"
)
net_cols <- setNames(c("#56B1F7", "#8279BE", "#8279BE", "#AE017E"), nets)
part_cols <- c(
  Pyrethroid = "#56B1F7",
  `Additional pyrethroid (in PBO nets)` = "#B9DDFB",
  PBO = "#8279BE",
  Chlorfenapyr = "#AE017E"
)
k_grid <- seq(0, 1, by = 0.01)
t_grid <- seq(0, 3, by = 0.05)
k_behaviour <- 0.5 # the k of the model-behaviour figure against net age

# ---- data --------------------------------------------------------------------
# data: new-net arms (all treated); 72 h arms for the age row, with bioassay
# mortality pooled over the population's bioassays for the net's pyrethroid
# (else all)
arms <- tables$arms
trials <- tables$trials
stopifnot(nrow(arms) == sd$A, all(arms$age_years == sd$age_a))
population_of <- function(trial) trials$population[match(trial, trials$trial)]
arms <- arms %>%
  mutate(
    east = sd$east_s[sd$site_t[sd$trial_a]] == 1,
    lat = sd$lat_a,
    a = row_number(),
    population = population_of(trial),
    net = factor(
      nets[if_else(type == "pbo", if_else(east, "pbo_east", "pbo_west"), type)],
      levels = nets
    )
  )
bioassays <- tables$bioassays %>% mutate(population = population_of(trial))
# raw bioassay mortality of each population: pooled over its bioassays of each
# pyrethroid (k_same), and over all its bioassays (k_any)
k_same <- bioassays %>%
  group_by(population, insecticide) %>%
  summarise(k = sum(D) / sum(N), .groups = "drop")
k_any <- bioassays %>%
  group_by(population) %>%
  summarise(k_any = sum(D) / sum(N), .groups = "drop")
treated_72h <- arms %>%
  filter(!is.na(d72), type != "untreated") %>%
  mutate(m = d72 / n) %>%
  left_join(k_same, by = c("population", "pyrethroid" = "insecticide")) %>%
  left_join(k_any, by = "population") %>%
  mutate(k = coalesce(k, k_any))
# the new-net arms, with their latent bioassay index
new_net_arms <- arms %>%
  filter(type != "untreated", age_years == 0) %>%
  mutate(has_bio = lat %in% sd$lat_b)
# the new-net arms reporting time point `hours` (24 or 72), at their fitted k
# (draws x latents)
new_points <- function(k_draws, hours) {
  new_net_arms %>%
    filter(!is.na(.data[[paste0("d", hours)]])) %>%
    mutate(
      dd = .data[[paste0("d", hours)]],
      m = dd / n,
      x = colMeans(k_draws)[lat],
      xmin = apply(k_draws, 2, quantile, 0.025)[lat],
      xmax = apply(k_draws, 2, quantile, 0.975)[lat]
    )
}
# the age row: the treated 72 h arms of the trials that tested aged nets, at
# their median raw bioassay mortality
aged_trials <- treated_72h %>%
  filter(age_years > 0) %>%
  pull(trial) %>%
  unique()
age_arms <- treated_72h %>% filter(trial %in% aged_trials)
k_age <- median(age_arms$k, na.rm = TRUE)
# arms of the same trial, product and age pooled for display
age_points <- age_arms %>%
  group_by(trial, product, net, x = age_years) %>%
  summarise(
    dd = sum(d72),
    m = sum(d72) / sum(n),
    n = sum(n),
    has_bio = !all(is.na(k)),
    .groups = "drop"
  )

# ---- model curves from the draws ---------------------------------------------
# weighted proportion killed, background B: sum_p w_p (1 - exp(-B - exp(nu_p)
# H)): for the draws `draw`, a net type's (`net_type`) proportion killed
# averaged over its survey products, each with its product effect nu_p
# (product_nu) and survey weight w_p (product_weights); B (`background`) is the
# background mortality hazard, 0 for the net alone; H (`hazard`) the net's
# hazard
weighted_killed <- function(draw, background, hazard, net_type) {
  nu_draws <- product_nu[[net_type]]
  weights <- product_weights[[net_type]]
  killed <- 0
  for (product in seq_along(weights)) {
    killed <- killed +
      weights[product] *
        (1 -
          exp(-background - hazard - expm1(nu_draws[draw, product]) * hazard))
  }
  killed
}
# hazards, and the proportion killed with (hut_*) and without (net_*) background
# mortality: one row per draw, k and net age t. Columns: each insecticide's
# hazard (Pyrethroid, PBO_west, PBO_east, Chlorfenapyr), each net's total hazard
# (H_*), the proportions killed (net_*, hut_*, and hut24_* by 24 h), and the
# effective multiplier of each net's hazard for its products (m_*, see the
# header)
hazards <- function(draw_pars, k, t) {
  crossing(draw_pars, k = k, t = t) %>%
    mutate(
      lam = lam_k(draw, k),
      Pyrethroid = 2^(-t / T_pyr) * lam,
      PBO_west = phi * (lam1[draw] - lam) * 2^(-t / T_PBO),
      PBO_east = phi_E * (lam1[draw] - lam) * 2^(-t / T_PBO),
      Chlorfenapyr = eta_chl * 2^(-t / T_chl),
      H_pyrethroid = Pyrethroid,
      H_pbo_west = ell_B * Pyrethroid + PBO_west,
      H_pbo_east = ell_B * Pyrethroid + PBO_east,
      H_dual = Pyrethroid + Chlorfenapyr,
      net_pyrethroid = weighted_killed(draw, 0, H_pyrethroid, "pyr"),
      net_pbo_west = weighted_killed(draw, 0, H_pbo_west, "pbo"),
      net_pbo_east = weighted_killed(draw, 0, H_pbo_east, "pbo"),
      net_dual = weighted_killed(draw, 0, H_dual, "dual"),
      hut_pyrethroid = weighted_killed(draw, Background, H_pyrethroid, "pyr"),
      hut_pbo_west = weighted_killed(draw, Background, H_pbo_west, "pbo"),
      hut_pbo_east = weighted_killed(draw, Background, H_pbo_east, "pbo"),
      hut_dual = weighted_killed(draw, Background, H_dual, "dual"),
      m_pyr = -log1p(-net_pyrethroid) / H_pyrethroid,
      m_pbo_west = -log1p(-net_pbo_west) / H_pbo_west,
      m_pbo_east = -log1p(-net_pbo_east) / H_pbo_east,
      m_dual = -log1p(-net_dual) / H_dual,
      hut24_pyrethroid = plogis(beta_pyr + gamma_pyr * t) * hut_pyrethroid,
      hut24_pbo_west = plogis(beta_pbo + gamma_pbo * t) * hut_pbo_west,
      hut24_pbo_east = plogis(beta_pbo + gamma_pbo * t) * hut_pbo_east,
      hut24_dual = plogis(beta_dual + gamma_dual * t) * hut_dual
    )
}
# posterior mean and 95% interval of the proportions killed in columns `which`_*
# (one curve per net) against column x
mortality <- function(hazard_draws, x, which) {
  hazard_draws %>%
    select({{ x }}, starts_with(paste0(which, "_"))) %>%
    pivot_longer(
      starts_with(paste0(which, "_")),
      names_to = "net",
      names_prefix = paste0(which, "_"),
      values_to = "m"
    ) %>%
    group_by(net, x = {{ x }}) %>%
    summarise(
      mean = mean(m),
      lo = quantile(m, 0.025),
      hi = quantile(m, 0.975),
      .groups = "drop"
    ) %>%
    mutate(net = factor(nets[net], levels = nets))
}
# ---- plot helpers ------------------------------------------------------------
# fill that renders over white as net colour at alpha 0.25 when drawn at alpha
# alpha_top
alpha_top <- 0.7
ribbon_fills_top <- sapply(net_cols, function(net_col) {
  t <- 0.75 + 0.25 * col2rgb(net_col)[, 1] / 255
  rgb(t(pmin(pmax((t - (1 - alpha_top)) / alpha_top, 0), 1)))
})
theme_fig <- theme_classic(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    panel.spacing.x = unit(2, "lines"),
    legend.position = "bottom",
    legend.key.size = unit(0.35, "cm"),
    plot.tag = element_text(face = "bold")
  )
no_strips <- theme(strip.text = element_blank())
y_pct <- function(lab) {
  scale_y_continuous(
    labels = scales::percent,
    limits = c(0, 1),
    expand = c(0, 0),
    name = lab
  )
}
x_pct <- scale_x_continuous(
  labels = scales::percent,
  expand = c(0, 0),
  name = "Bioassay mortality"
)
x_age <- scale_x_continuous(
  breaks = 0:3,
  expand = c(0, 0),
  name = "Net age (years)"
)
# the curves' ribbon, mean line, one panel per net and colours; with `top`, the
# ribbon is drawn over the data in the fills of ribbon_fills_top
curve_layers <- function(top = FALSE) {
  list(
    geom_ribbon(
      aes(ymin = lo, ymax = hi, fill = net),
      alpha = if (top) alpha_top else 0.25
    ),
    geom_line(aes(y = mean, colour = net), linewidth = 0.7),
    facet_wrap(~net, nrow = 1),
    scale_colour_manual(values = net_cols, guide = "none"),
    scale_fill_manual(
      values = if (top) ribbon_fills_top else net_cols,
      guide = "none"
    )
  )
}
# fit to data: curves with the arms; points of the same trial and product joined
# when `join` (the aged-net trials)
fit_row <- function(curves, arm_points, x_scale, h = 72, join = FALSE) {
  # horizontal k intervals only where the points have them (the k rows)
  has_k_interval <- "xmin" %in% names(arm_points)
  ggplot(curves, aes(x)) +
    (if (join) {
      geom_line(
        data = arm_points,
        aes(y = m, group = paste(trial, product)),
        colour = grey(0.82),
        linewidth = 0.3
      )
    }) +
    (if (has_k_interval) {
      geom_linerange(
        data = arm_points,
        aes(y = m, xmin = xmin, xmax = xmax),
        colour = grey(0.8),
        linewidth = 0.25
      )
    }) +
    geom_linerange(
      data = mutate(
        arm_points,
        ylo = qbeta(0.025, dd + 0.5, n - dd + 0.5),
        yhi = qbeta(0.975, dd + 0.5, n - dd + 0.5)
      ),
      aes(ymin = ylo, ymax = yhi),
      colour = grey(0.8),
      linewidth = 0.25
    ) +
    geom_point(
      data = arm_points,
      aes(y = m, size = n, shape = has_bio),
      colour = grey(0.6),
      fill = "white",
      stroke = 0.4
    ) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    curve_layers(top = TRUE) +
    x_scale +
    y_pct(paste0("Hut mortality, ", h, " h")) +
    scale_size_area(max_size = 2.5, guide = "none") +
    theme_fig
}
# population deviation row at time h: ellipses, raw points, sample and
# population deviation lines
popdev_row <- function(curves, h) {
  # the new-net arms reporting time h: raw mortality y against raw k (x_raw),
  # and their population's posterior-mean k (ex)
  arm_rows <- new_net_arms %>%
    filter(!is.na(.data[[paste0("d", h)]])) %>%
    left_join(
      k_same %>% rename(k_raw = k),
      by = c("population", "pyrethroid" = "insecticide")
    ) %>%
    left_join(k_any, by = "population") %>%
    mutate(
      y = .data[[paste0("d", h)]] / n,
      ex = colMeans(k_draws)[lat],
      x_raw = if_else(has_bio, coalesce(k_raw, k_any), ex)
    )
  # an arm's fitted mortality at time h, all effects included (per draw)
  fitted_mortality <- function(arm_row) {
    mort_72 <- -expm1(-L72[, arm_rows$a[arm_row]])
    if (h == 72) mort_72 else plogis(lf[, arm_rows$a[arm_row]]) * mort_72
  }
  # the typical-trial mortality of the arm's net type at time h, averaged over
  # the draws of its population's k
  typical_mortality <- function(arm_row) {
    k_arm <- k_draws[, arm_rows$lat[arm_row]]
    draw <- seq_along(k_arm)
    lam <- lam_k(draw, k_arm)
    H <- switch(
      arm_rows$type[arm_row],
      pyrethroid = lam,
      pbo = draw_pars$ell_B *
        lam +
        (if (arm_rows$east[arm_row]) draw_pars$phi_E else draw_pars$phi) *
          (lam1[draw] - lam),
      dual = lam + draw_pars$eta_chl
    )
    mort_72 <- -expm1(-(draw_pars$Background + H))
    mean(
      if (h == 72) {
        mort_72
      } else {
        plogis(switch(
          arm_rows$type[arm_row],
          pyrethroid = draw_pars$beta_pyr,
          pbo = draw_pars$beta_pbo,
          dual = draw_pars$beta_dual
        )) *
          mort_72
      }
    )
  }
  arm_rows <- arm_rows %>%
    mutate(
      ey = map_dbl(seq_len(n()), ~ mean(fitted_mortality(.x))),
      ty = map_dbl(seq_len(n()), typical_mortality)
    )
  # each arm's posterior draws of (population k, fitted mortality), for its
  # ellipse
  ellipse_draws <- map_dfr(seq_len(nrow(arm_rows)), function(arm_row) {
    tibble(
      arm = arm_row,
      net = arm_rows$net[arm_row],
      ex = k_draws[, arm_rows$lat[arm_row]],
      ey = fitted_mortality(arm_row)
    )
  })
  ggplot(curves, aes(x)) +
    curve_layers() +
    stat_ellipse(
      data = ellipse_draws,
      aes(ex, ey, group = arm),
      type = "norm",
      level = 0.3,
      geom = "polygon",
      fill = scales::alpha(grey(0.45), 0.09),
      colour = scales::alpha(grey(0.45), 0.45),
      linewidth = 0.15,
      inherit.aes = FALSE
    ) +
    geom_segment(
      data = arm_rows,
      aes(x = x_raw, y = y, xend = ex, yend = ey),
      colour = grey(0.6),
      linewidth = 0.25
    ) +
    geom_segment(
      data = arm_rows,
      aes(x = ex, y = ey, xend = ex, yend = ty),
      colour = grey(0.6),
      linewidth = 0.3,
      linetype = "22"
    ) +
    geom_point(
      data = arm_rows,
      aes(x_raw, y, shape = has_bio),
      size = 0.7,
      colour = grey(0.55),
      fill = "white",
      stroke = 0.3
    ) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    x_pct +
    scale_y_continuous(
      labels = scales::percent,
      name = paste0("Hut mortality, ", h, " h")
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_fig # clip: ellipses cross 0 and 1
}
# the population-deviation figure's legend, drawn as a small plot
popdev_legend <- function() {
  angle <- seq(0, 2 * pi, length.out = 60)
  ggplot() +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void() +
    geom_point(aes(0.1, 0.85), size = 1.2, colour = grey(0.55)) +
    geom_polygon(
      aes(0.1 + 0.08 * cos(angle), 0.65 + 0.03 * sin(angle)),
      fill = scales::alpha(grey(0.45), 0.09),
      colour = scales::alpha(grey(0.45), 0.45),
      linewidth = 0.15
    ) +
    geom_segment(
      aes(x = 0.02, xend = 0.18, y = 0.45, yend = 0.45),
      colour = grey(0.6),
      linewidth = 0.3
    ) +
    geom_segment(
      aes(x = 0.02, xend = 0.18, y = 0.25, yend = 0.25),
      colour = grey(0.6),
      linewidth = 0.35,
      linetype = "22"
    ) +
    annotate(
      "text",
      x = 0.25,
      y = c(0.85, 0.65, 0.45, 0.25),
      hjust = 0,
      size = 2.8,
      label = c(
        "Sample mean",
        "Population estimate",
        "Sample deviation",
        "Population deviation"
      )
    )
}
# save a figure of `columns` panels across, with panel tags A, B, ...
save_fig <- function(plot, name, height = 5.2, columns = 4) {
  ggsave(
    fig_file(name),
    plot + plot_annotation(tag_levels = "A"),
    width = 1.5 + 1.9 * columns,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

# ---- posterior draws ---------------------------------------------------------
# posterior draws: 1000, evenly spaced
draws <- read_draws()
draw_idx <- round(seq(1, length(draws$alpha), length.out = 1000))
k_draws <- draws$k[draw_idx, ]
# unused-net pyrethroid hazard lam_k(draw, k); lam1 = lambda(1)
c_spl <- draws$c_spl[draw_idx, ]
lam1 <- exp(c_spl[, ncol(c_spl)])
lam_k <- function(draw, k) {
  exp(rowSums(c_spl[draw, , drop = FALSE] * spline_basis(k, ncol(c_spl))))
}
draw_pars <- tibble(
  draw = seq_along(draw_idx),
  Background = exp(draws$alpha)[draw_idx],
  beta_pyr = draws$beta_f[draw_idx, 2],
  beta_pbo = draws$beta_f[draw_idx, 3],
  beta_dual = draws$beta_f[draw_idx, 4],
  gamma_pyr = draws$gamma_f[draw_idx, 1],
  gamma_pbo = draws$gamma_f[draw_idx, 2],
  gamma_dual = draws$gamma_f[draw_idx, 3],
  eta_chl = draws$eta_chl[draw_idx],
  phi = draws$phi[draw_idx],
  phi_E = draws$phi_E[draw_idx],
  ell_B = draws$ell_B[draw_idx],
  T_pyr = draws$T_half[draw_idx, 1],
  T_PBO = draws$T_half[draw_idx, 2],
  T_chl = draws$T_half[draw_idx, 3]
)
L72 <- draws$L72[draw_idx, ]
# arms' fitted 72 h hazard and logit 24 h fraction, all effects (popdev figure)
lf <- draws$lf[draw_idx, ]
# product effects per draw for each net type's survey products (columns in the
# order of product_weights)
set.seed(11)
products <- net_type_products(tables, draws, draw_idx)
product_weights <- products$W
product_nu <- products$NU
rm(draws)
invisible(gc())
# the hazards against k for new nets, against net age at the age row's k, and
# against net age at k_behaviour
hazards_k <- hazards(draw_pars, k_grid, 0)
hazards_age_data <- hazards(draw_pars, k_age, t_grid)
hazards_age <- hazards(draw_pars, k_behaviour, t_grid)

# ---- fit to data and population deviation ------------------------------------
# data and curve figures, all nets
save_fig(
  (fit_row(
    mortality(hazards_k, k, "hut24"),
    new_points(k_draws, 24),
    x_pct,
    h = 24
  ) +
    theme(axis.title.x = element_blank())) /
    (fit_row(mortality(hazards_k, k, "hut"), new_points(k_draws, 72), x_pct) +
      no_strips) /
    (fit_row(
      mortality(hazards_age_data, t, "hut"),
      age_points,
      x_age,
      join = TRUE
    ) +
      no_strips),
  "fit.png",
  height = 7.6,
  columns = 4
)
popdev_fig <- ((popdev_row(mortality(hazards_k, k, "hut24"), 24) +
  theme(axis.title.x = element_blank())) /
  (popdev_row(mortality(hazards_k, k, "hut"), 72) + no_strips) |
  popdev_legend()) +
  plot_layout(widths = c(4, 0.7))
ggsave(
  fig_file("popdev.png"),
  popdev_fig,
  width = 1.5 + 1.9 * 4 + 1.4,
  height = 5.4,
  dpi = 300,
  bg = "white"
)

# ---- model behaviour ---------------------------------------------------------
# model behaviour: each net type's killing hazards, PBO at East African sites;
# PBO at West and Central African sites dotted
type_cols <- c(
  `Pyrethroid-only` = "#56B1F7",
  `Pyrethroid-PBO` = "#8279BE",
  `Dual-AI` = "#AE017E"
)
# each net type's hazard scaled by its product multiplier (main_*), and that of
# the PBO net at West and Central African sites (west_pbo), against column x
type_hazards <- function(hazard_draws, x) {
  hazard_draws %>%
    mutate(
      x = {{ x }},
      main_pyr = m_pyr * Pyrethroid,
      main_pbo = m_pbo_east * (ell_B * Pyrethroid + PBO_east),
      west_pbo = m_pbo_west * (ell_B * Pyrethroid + PBO_west),
      main_dual = m_dual * (Pyrethroid + Chlorfenapyr)
    )
}
type_label <- function(n) {
  factor(
    c(pyr = "Pyrethroid-only", pbo = "Pyrethroid-PBO", dual = "Dual-AI")[n],
    names(type_cols)
  )
}
# top row: proportion killed by 72 h, posterior mean and 95% interval
killed_row <- function(type_haz) {
  killed <- type_haz %>%
    pivot_longer(
      starts_with("main_"),
      names_to = "net",
      names_prefix = "main_",
      values_to = "H"
    ) %>%
    group_by(net, x) %>%
    summarise(
      mean = mean(-expm1(-H)),
      lo = quantile(-expm1(-H), 0.025),
      hi = quantile(-expm1(-H), 0.975),
      .groups = "drop"
    ) %>%
    mutate(net = type_label(net))
  west_line <- type_haz %>%
    group_by(x) %>%
    summarise(mean = mean(-expm1(-west_pbo)), .groups = "drop") %>%
    mutate(net = type_label("pbo"))
  ggplot(killed, aes(x)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25) +
    geom_line(aes(y = mean, colour = net), linewidth = 0.7) +
    geom_line(
      data = west_line,
      aes(y = mean, colour = net),
      linewidth = 0.6,
      linetype = "11"
    ) +
    facet_wrap(~net, nrow = 1, drop = FALSE) +
    scale_colour_manual(values = type_cols, guide = "none") +
    scale_fill_manual(values = type_cols, guide = "none") +
    y_pct("Hut mortality (by 72h)") +
    theme_fig +
    theme(axis.title.x = element_blank())
}
# bottom row: posterior means of the killing hazards, stacked, with the
# proportion killed on the right-hand axis
hazard_stack_row <- function(type_haz) {
  stacked <- type_haz %>%
    group_by(x) %>%
    summarise(
      pyr.Pyrethroid = mean(m_pyr * Pyrethroid),
      pbo.Pyrethroid = mean(m_pbo_east * Pyrethroid),
      `pbo.Additional pyrethroid (in PBO nets)` = mean(
        m_pbo_east * (ell_B - 1) * Pyrethroid
      ),
      pbo.PBO = mean(m_pbo_east * PBO_east),
      dual.Pyrethroid = mean(m_dual * Pyrethroid),
      dual.Chlorfenapyr = mean(m_dual * Chlorfenapyr),
      .groups = "drop"
    ) %>%
    pivot_longer(
      -x,
      names_to = c("net", "part"),
      names_sep = "\\.",
      values_to = "hazard"
    ) %>%
    mutate(
      net = type_label(net),
      part = factor(
        part,
        c(
          "PBO",
          "Additional pyrethroid (in PBO nets)",
          "Pyrethroid",
          "Chlorfenapyr"
        )
      )
    )
  west_line <- type_haz %>%
    group_by(x) %>%
    summarise(H = mean(west_pbo), .groups = "drop") %>%
    mutate(net = type_label("pbo"))
  stopifnot(mean(type_haz$ell_B) >= 1)
  max_stack <- max(
    stacked %>%
      group_by(net, x) %>%
      summarise(H = sum(hazard), .groups = "drop") %>%
      pull(H),
    west_line$H
  )
  # the hazard axis's upper limit: 2.2, 4, or just above the tallest stack
  y_max <- if (max_stack < 2.2) {
    2.2
  } else if (max_stack < 4) {
    4
  } else {
    ceiling(max_stack * 1.05)
  }
  ggplot(stacked, aes(x, hazard, fill = part)) +
    geom_area(colour = NA) +
    geom_line(
      data = west_line,
      aes(x, H),
      inherit.aes = FALSE,
      linetype = "11",
      linewidth = 0.6,
      colour = grey(0.2)
    ) +
    facet_wrap(~net, nrow = 1, drop = FALSE) +
    scale_fill_manual(
      values = part_cols,
      name = NULL,
      breaks = names(part_cols)
    ) +
    scale_y_continuous(
      limits = c(0, y_max),
      expand = c(0, 0),
      name = "Killing hazard",
      sec.axis = sec_axis(
        ~ 1 - exp(-.x),
        name = "Hut mortality (by 72h)",
        breaks = if (y_max > 3) {
          c(0.5, 0.9, 0.99)
        } else {
          c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)
        },
        labels = scales::percent
      )
    ) +
    theme_fig +
    no_strips
}
by_k <- type_hazards(hazards_k, k)
by_age <- type_hazards(hazards_age, t)
save_fig(
  (killed_row(by_k) + x_pct) / (hazard_stack_row(by_k) + x_pct),
  "resistance.png",
  columns = 3
)
save_fig(
  (killed_row(by_age) + x_age) / (hazard_stack_row(by_age) + x_age),
  "age.png",
  columns = 3
)
# ---- printed summaries -------------------------------------------------------
# median [2.5%, 97.5%] quantiles of a parameter's draws
median_ci <- function(x) {
  sprintf(
    "%.2f [%.2f, %.2f]",
    median(x),
    quantile(x, 0.025),
    quantile(x, 0.975)
  )
}
cat(
  FIT,
  ": ell_B",
  median_ci(draw_pars$ell_B),
  "; phi west",
  median_ci(draw_pars$phi),
  "; phi east",
  median_ci(draw_pars$phi_E),
  "; half-lives (y) pyrethroid",
  median_ci(draw_pars$T_pyr),
  ", PBO",
  median_ci(draw_pars$T_PBO),
  ", chlorfenapyr",
  median_ci(draw_pars$T_chl),
  "\n"
)
cat(
  "bioassay mortality for the fit-to-data age row:",
  scales::percent(k_age, 0.1),
  "(",
  nrow(age_arms),
  "arms in",
  length(aged_trials),
  "trials,",
  sum(is.na(age_arms$k)),
  "without bioassays )\n"
)
