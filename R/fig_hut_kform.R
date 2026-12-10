# The k-form comparison (supplement notes, not in git): the evidence table, then
# the panels.
#   Rscript R/fig_hut_kform.R   writes
#                               temporary/hut_model/results/kform_evidence.csv
#                               (and a copy in STATS) and FIGS/kform_panels.png
#
# Evidence table: the stepping-stone log marginal likelihoods (R/fit_hut_model.R
# rung, ml; ml/<fit>.csv) of the five k-form fits (KFORM_FITS), their
# differences from the best (d, nats) and posterior model probabilities with
# equal prior weights (w).
#
# Panels of the k-form comparison: hut mortality of unused dual-AI and
# pyrethroid-only nets under the k forms, from the mortality-only k-form fits
# (KFORM_FITS). Columns: spline, linear, and Churcher et al. refitted, with
# their curves at their medians (the fixed model) dashed and, behind, Nash et
# al.'s logistic in Churcher et al.'s model (orange) in that column; posterior
# model probabilities (equal prior weights over the five models; the evidence
# table above) in the column titles. Caption: supplement notes (not in git).
# Rows, unused nets at a typical trial (all trial, site and arm effects 0), 72
# h: (1) dual-AI / pyrethroid-only hut mortality against bioassay mortality k;
# (2) dual-AI against pyrethroid-only hut mortality (each draw's dual-AI
# mortality interpolated at fixed pyrethroid-only mortality over the draws
# covering it, shown where at least half do); (3) dual-AI and (4)
# pyrethroid-only hut mortality against k. Posterior mean and pointwise 95%
# interval (2000 draws). Spline and linear: killing of the An. gambiae complex
# in West and Central Africa (resistance scaling 1), background e^alpha
# included, each net type's killing the survey-weighted average over its
# products (as R/fig_hut_fit.R). Churcher columns: their curves as the model
# uses them (each draw's a, b or beta_N, alpha_N, and alpha_1, alpha_2), treated
# arms without background, no product effects; dashed, their curves at their
# medians, as they define them: hut mortality, no background added. Data: unused
# arms with 72 h counts (24 h-only arms, squares, their 24 h counts); points at
# the posterior mean k of the arm's population (of the column's fit) with its
# 95% interval, vertical Jeffreys 95% interval of the raw proportion, size by
# mosquitoes, open = population without own bioassays; data under the ribbon,
# mean line on top. Pairs: a trial's dual-AI arm with its pyrethroid-only arms
# of the same pyrethroid (else all), pooled; row 1 at the dual-AI arm's k,
# vertical 95% Monte Carlo interval of the ratio (independent Jeffreys Beta
# draws of both proportions, 10^4), row 2 with Jeffreys intervals on both axes
# from the pooled counts.
suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source("R/hut_model_functions.R")

# ---- evidence table ----------------------------------------------------------
# each fit's log marginal likelihood, its difference d from the best, and the
# posterior model probability w
evidence <- map_dfr(
  unname(KFORM_FITS),
  ~ read_csv(
    file.path(HUT_TMP, "ml", paste0(.x, ".csv")),
    show_col_types = FALSE
  ) %>%
    mutate(model = .x)
) %>%
  mutate(d = log_ml - max(log_ml), w = exp(d) / sum(exp(d)))
write_step(evidence, "kform_evidence.csv")
print(
  evidence %>%
    transmute(
      model,
      log_ml = round(log_ml, 1),
      se = round(se, 1),
      d = round(d, 1),
      w = signif(w, 2),
      min_ess = round(min_ess),
      rejections,
      max_rhat_ll = round(max_rhat_ll, 3)
    ) %>%
    as.data.frame()
)

# ---- panels ------------------------------------------------------------------
tables <- hut_tables()
churcher_medians <- tables$churcher
# the fit behind each column of panels (and Nash et al.'s logistic, drawn in the
# Churcher column)
column_fits <- c(
  spline = KFORM_FITS[["spline"]],
  linear = KFORM_FITS[["linear"]],
  cfree = KFORM_FITS[["churcher_refit"]],
  nash = KFORM_FITS[["nash_logistic"]]
)
# column titles: posterior model probabilities, the Churcher column's the
# largest of its three models. w(): a fit's posterior model probability
w <- function(f) evidence$w[match(f, evidence$model)]
# a probability as a percentage label
pct_label <- function(prob) {
  if (prob < 0.001) {
    "<0.1%"
  } else if (prob < 0.01) {
    "<1%"
  } else {
    sprintf("%.0f%%", 100 * prob)
  }
}
churcher_probs <- w(KFORM_FITS[c(
  "churcher_fixed",
  "churcher_refit",
  "nash_logistic"
)])
column_titles <- c(
  spline = sprintf("Hazard model (%s)", pct_label(w(column_fits[["spline"]]))),
  linear = sprintf(
    "Linear hazard model (%s)",
    pct_label(w(column_fits[["linear"]]))
  ),
  cfree = sprintf(
    "Nash/Churcher models (%s)",
    if (max(churcher_probs) < 0.001) {
      "all <0.1%"
    } else {
      paste(sapply(churcher_probs, pct_label), collapse = ", ")
    }
  )
)
green_line <- "#3D5A3A"
green_pale <- "#B7CDB0" # all rows in one muted green
orange_line <- "#B0703A"
orange_pale <- "#E9CBAA" # Nash et al.'s logistic, behind
sd <- readRDS(file.path(
  HUT_TMP,
  "model_data",
  paste0(column_fits[["spline"]], ".rds")
)) # arm order and latents (identical in all k-form fits)
survey_weights <- tables$weights
product_index <- tables$index
k_grid <- seq(0.005, 1, by = 0.005)
u_grid <- seq(0.005, 1, by = 0.005)

# ---- model curves ------------------------------------------------------------
# model curves and each fit's k draws: for each column's fit, 2000 evenly spaced
# draws of the four rows' curves (ratio, paired, dual, pyr) at a typical trial,
# summarised as posterior mean and 95% interval
k_draws_by_fit <- list()
model_curves <- map_dfr(names(column_fits), function(model_col) {
  draws <- read_draws(column_fits[[model_col]])
  k_draws_by_fit[[model_col]] <<- draws$k
  set.seed(11)
  draw_idx <- round(seq(1, length(draws$alpha), length.out = 2000))
  is_churcher <- model_col %in% c("cfree", "nash")
  # Churcher et al., Nash et al.: no background on treated arms
  background <- if (is_churcher) 0 else exp(draws$alpha[draw_idx])
  # pyrethroid-only hut mortality: Churcher et al.'s 1 / (1 + (k / b)^-a), Nash
  # et al.'s inv_logit(beta_N (k - alpha_N))
  churcher_P <- switch(
    model_col,
    cfree = plogis(
      draws$chf_a[draw_idx] *
        outer(-log(draws$chf_b[draw_idx]), log(k_grid), "+")
    ),
    nash = plogis(
      draws$nash_beta[draw_idx] *
        outer(-draws$nash_alpha[draw_idx], k_grid, "+")
    )
  )
  # unused-net hazards of pyrethroid-only (haz_pyr) and dual-AI nets (haz_dual)
  # under the column's k form (draws x k)
  haz_pyr <- switch(
    model_col,
    spline = exp(
      draws$c_spl[draw_idx, ] %*% t(spline_basis(k_grid, ncol(draws$c_spl)))
    ),
    linear = draws$eta0[draw_idx] + outer(draws$eta1[draw_idx], k_grid),
    -log1p(-churcher_P)
  )
  haz_dual <- if (is_churcher) {
    -log1p(
      -plogis(draws$chf_al1[draw_idx] + draws$chf_al2[draw_idx] * churcher_P)
    )
  } else {
    haz_pyr + draws$eta_chl[draw_idx]
  }
  # product effects (spline, linear): survey-weighted average over each type's
  # products; Churcher et al.: none
  products_of <- function(type) {
    type_weights <- filter(survey_weights, type == .env$type)
    list(
      nu = if (is_churcher) {
        matrix(0, length(draw_idx), nrow(type_weights))
      } else {
        product_nu(draws, draw_idx, type_weights, product_index)
      },
      w = type_weights$weight / sum(type_weights$weight)
    )
  }
  # hut mortality from a net type's hazard, averaged over its products with
  # their survey weights (background included where the k form has it)
  weighted_kill <- function(hazard, products) {
    Reduce(
      `+`,
      lapply(seq_along(products$w), \(product) {
        products$w[product] *
          -expm1(
            -(background + hazard + expm1(products$nu[, product]) * hazard)
          )
      })
    )
  }
  mort_pyr <- weighted_kill(haz_pyr, products_of("Pyrethroid-only"))
  mort_dual <- weighted_kill(haz_dual, products_of("Dual-AI"))
  # one row's curve: posterior mean and 95% interval at each k
  summarise_draws <- function(mort_draws, row) {
    tibble(
      row = row,
      x = k_grid,
      mean = colMeans(mort_draws),
      lo = apply(mort_draws, 2, quantile, 0.025),
      hi = apply(mort_draws, 2, quantile, 0.975)
    )
  }
  # row 2: each draw's dual-AI mortality interpolated at fixed pyrethroid-only
  # mortality u (u_grid), shown where at least half the draws cover u
  mort_dual_at_u <- t(sapply(seq_along(draw_idx), function(draw) {
    approx(mort_pyr[draw, ], mort_dual[draw, ], xout = u_grid)$y
  }))
  covered <- colMeans(!is.na(mort_dual_at_u)) >= 0.5
  paired <- tibble(
    row = "paired",
    x = u_grid,
    mean = colMeans(mort_dual_at_u, na.rm = TRUE),
    lo = apply(mort_dual_at_u, 2, quantile, 0.025, na.rm = TRUE),
    hi = apply(mort_dual_at_u, 2, quantile, 0.975, na.rm = TRUE)
  )[covered, ]
  bind_rows(
    summarise_draws(mort_dual / mort_pyr, "ratio"),
    paired,
    summarise_draws(mort_dual, "dual"),
    summarise_draws(mort_pyr, "pyr")
  ) %>%
    mutate(model = model_col)
})
# Churcher et al.'s curves at their medians, as they define them: no background
# added
median_pyr <- 1 /
  (1 + (k_grid / churcher_medians$churcher_b)^(-churcher_medians$churcher_a))
median_dual <- plogis(
  churcher_medians$alpha_1 + churcher_medians$alpha_2 * median_pyr
)
churcher_curves <- bind_rows(
  tibble(row = "ratio", x = k_grid, y = median_dual / median_pyr),
  tibble(row = "paired", x = median_pyr, y = median_dual),
  tibble(row = "dual", x = k_grid, y = median_dual),
  tibble(row = "pyr", x = k_grid, y = median_pyr)
) %>%
  mutate(model = "cfree")

# ---- data points -------------------------------------------------------------
# data
arms <- tables$arms
stopifnot(nrow(arms) == sd$A)
# arms with 72 h counts use them; 24 h-only arms (squares) their 24 h counts, on
# the same axes (scales differ)
new_arms <- arms %>%
  mutate(lat = sd$lat_a, has_bio = lat %in% sd$lat_b) %>%
  filter(
    age_years == 0,
    !is.na(d72) | !is.na(d24),
    type %in% c("pyrethroid", "dual")
  ) %>%
  mutate(tp = if_else(is.na(d72), "24 h only", "72 h"), dd = coalesce(d72, d24))
# a trial's dual-AI arm with its pyrethroid-only arms of the same pyrethroid
# (else all), pooled
arm_pairs <- new_arms %>%
  filter(type == "dual") %>%
  select(trial, lat, has_bio, tp, pyrethroid, n_d = n, d_d = dd) %>%
  inner_join(
    new_arms %>%
      filter(type == "pyrethroid") %>%
      select(trial, tp, pyr = pyrethroid, n_p = n, d_p = dd),
    by = c("trial", "tp"),
    relationship = "many-to-many"
  ) %>%
  group_by(trial, lat, has_bio, tp, pyrethroid, n_d, d_d) %>%
  filter(if (any(pyr == pyrethroid)) pyr == pyrethroid else TRUE) %>%
  summarise(n_p = sum(n_p), d_p = sum(d_p), .groups = "drop") %>%
  mutate(n = n_d + n_p)
# Jeffreys 95% interval of a proportion x / n
jeffreys_lo <- function(x, n) qbeta(0.025, x + 0.5, n - x + 0.5)
jeffreys_hi <- function(x, n) qbeta(0.975, x + 0.5, n - x + 0.5)
# ratio intervals: Monte Carlo from independent Jeffreys posteriors of the
# dual-AI arm and its pooled pyrethroid-only arms
set.seed(7)
ratio_ci <- t(mapply(
  function(dead_dual, n_dual, dead_pyr, n_pyr) {
    quantile(
      rbeta(1e4, dead_dual + 0.5, n_dual - dead_dual + 0.5) /
        rbeta(1e4, dead_pyr + 0.5, n_pyr - dead_pyr + 0.5),
      c(0.025, 0.975)
    )
  },
  arm_pairs$d_d,
  arm_pairs$n_d,
  arm_pairs$d_p,
  arm_pairs$n_p
))
arm_pairs <- mutate(arm_pairs, r_lo = ratio_ci[, 1], r_hi = ratio_ci[, 2])
# the data points of each column and row: at the posterior mean k of the arm's
# population under the column's fit (with its 95% interval), or, in row 2, at
# the pooled pyrethroid-only proportion
data_points <- map_dfr(
  setdiff(names(column_fits), "nash"),
  function(model_col) {
    k_fit <- k_draws_by_fit[[model_col]]
    k_mean <- colMeans(k_fit)
    k_lo <- apply(k_fit, 2, quantile, 0.025)
    k_hi <- apply(k_fit, 2, quantile, 0.975)
    bind_rows(
      arm_pairs %>%
        transmute(
          row = "ratio",
          x = k_mean[lat],
          xmin = k_lo[lat],
          xmax = k_hi[lat],
          y = (d_d / n_d) / (d_p / n_p),
          ymin = r_lo,
          ymax = r_hi,
          n,
          has_bio,
          tp
        ),
      arm_pairs %>%
        transmute(
          row = "paired",
          x = d_p / n_p,
          xmin = jeffreys_lo(d_p, n_p),
          xmax = jeffreys_hi(d_p, n_p),
          y = d_d / n_d,
          ymin = jeffreys_lo(d_d, n_d),
          ymax = jeffreys_hi(d_d, n_d),
          n,
          has_bio,
          tp
        ),
      new_arms %>%
        filter(type == "dual") %>%
        transmute(
          row = "dual",
          x = k_mean[lat],
          xmin = k_lo[lat],
          xmax = k_hi[lat],
          y = dd / n,
          ymin = jeffreys_lo(dd, n),
          ymax = jeffreys_hi(dd, n),
          n,
          has_bio,
          tp
        ),
      new_arms %>%
        filter(type == "pyrethroid") %>%
        transmute(
          row = "pyr",
          x = k_mean[lat],
          xmin = k_lo[lat],
          xmax = k_hi[lat],
          y = dd / n,
          ymin = jeffreys_lo(dd, n),
          ymax = jeffreys_hi(dd, n),
          n,
          has_bio,
          tp
        )
    ) %>%
      mutate(sh = paste(tp, has_bio), model = model_col)
  }
)

# ---- one row of panels -------------------------------------------------------
# one row of the figure (row_name: ratio, paired, dual or pyr), a panel per
# column: data, then Nash et al.'s ribbon and line, the column's ribbon,
# Churcher et al.'s medians dashed, and the mean line on top; `ref` a reference
# line; column titles only in the `top` row
panel_row <- function(row_name, ylab, xlab, ylim, ref = NULL, top = FALSE) {
  with_titles <- function(x) {
    mutate(x, model = factor(column_titles[model], levels = column_titles))
  }
  row_curves <- with_titles(filter(
    model_curves,
    row == row_name,
    model != "nash"
  ))
  row_points <- with_titles(filter(data_points, row == row_name))
  row_churcher <- with_titles(filter(churcher_curves, row == row_name))
  row_nash <- with_titles(
    filter(model_curves, row == row_name, model == "nash") %>%
      mutate(model = "cfree")
  ) # in the Churcher column
  panel <- ggplot(row_curves, aes(x)) +
    ref +
    geom_linerange(
      data = row_points,
      aes(y = y, xmin = xmin, xmax = xmax),
      colour = grey(0.8),
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_linerange(
      data = filter(row_points, !is.na(ymin)),
      aes(x = x, ymin = ymin, ymax = ymax),
      colour = grey(0.8),
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = row_points,
      aes(x, y, size = n, shape = sh),
      colour = grey(0.6),
      fill = "white",
      stroke = 0.4,
      inherit.aes = FALSE
    ) +
    geom_ribbon(
      data = row_nash,
      aes(ymin = lo, ymax = hi),
      fill = orange_pale,
      alpha = 0.6
    ) +
    geom_line(
      data = row_nash,
      aes(y = mean),
      colour = orange_line,
      linewidth = 0.6
    ) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = green_pale, alpha = 0.6) +
    geom_line(
      data = row_churcher,
      aes(x, y),
      linetype = "42",
      colour = grey(0.25),
      linewidth = 0.5
    ) +
    geom_line(aes(y = mean), colour = green_line, linewidth = 0.7) +
    facet_wrap(~model, nrow = 1) +
    scale_shape_manual(
      values = c(
        `72 h TRUE` = 16,
        `72 h FALSE` = 21,
        `24 h only TRUE` = 15,
        `24 h only FALSE` = 22
      ),
      guide = "none"
    ) +
    scale_size_area(
      max_size = 3,
      limits = c(0, max(data_points$n)),
      guide = "none"
    ) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE) +
    labs(x = xlab, y = ylab) +
    theme_classic(base_size = 10) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      panel.spacing.x = unit(1.4, "lines"),
      axis.title.y = element_text(vjust = 0)
    ) # titles against the axis
  if (!top) {
    panel <- panel + theme(strip.text = element_blank())
  }
  panel
}
# ---- the figure --------------------------------------------------------------
pct_y <- scale_y_continuous(labels = scales::percent)
fig <- panel_row(
  "ratio",
  "Dual AI / pyrethroid-only\n hut mortality ratio",
  "Bioassay mortality",
  c(0, 6),
  geom_hline(yintercept = 1, linetype = "11", colour = grey(0.65)),
  top = TRUE
) /
  (panel_row(
    "paired",
    "Dual-AI hut mortality",
    "Pyrethroid-only hut mortality",
    c(0, 1),
    geom_abline(slope = 1, intercept = 0, linetype = "11", colour = grey(0.65))
  ) +
    pct_y) /
  (panel_row("dual", "Dual-AI hut mortality", "Bioassay mortality", c(0, 1)) +
    pct_y) /
  (panel_row(
    "pyr",
    "Pyrethroid-only hut mortality",
    "Bioassay mortality",
    c(0, 1)
  ) +
    pct_y)
ggsave(
  fig_file("kform_panels.png"),
  fig,
  width = 8.6,
  height = 11,
  dpi = 220,
  bg = "white"
)
