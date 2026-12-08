# The composition of feeding attempts under a new net, from the final hut model:
# against bioassay mortality and net age (net_composition.png,
# net_composition_age.png), and against Churcher et al. (2024)
# (net_composition_vs_churcher.png).
#   Rscript R/fig_hut_net_composition.R
#       (after R/net_sim_setup.R nets east) writes
#       FIGS/net_composition{,_age,_vs_churcher}.png
#
# Composition of feeding attempts under a new net (stacked areas, after Nash et
# al. 2021's outcome stacks), from the final hut model: East African huts,
# typical site and trial, p_succeed_no_net = 0.699, the split into
# malariasimulation's probabilities of the hazard model (supplement notes, not
# in git), products averaged with survey weights. Per draw the attempts
# partition into, bottom up: fed successfully s_n0; entered and survived but
# blocked p_enter p_survive (1 - p_feed p_succeed_untreated_net / 0.699);
# entered but killed p_enter (1 - p_survive); repelled from entering 1 -
# p_enter. Colours: Nash's hues for the closest class (Fed red, Repelled orange
# = blocked, Deterred green = repelled from entering, Killed blue = killed),
# muted except fed, the main contrast, in full red. Direct labels in the Mean
# row's pyrethroid-only panel, no legend.
# Columns: pyrethroid-only, PBO (fills East, phi_E; dashed boundaries West and
# Central, phi), dual-AI. Rows:
#   Mean (top): posterior means of the four parts;
#   Upper 95% / Lower 95% (of feeding prevented, 1 - s_n0): at each x
#   separately, the draws ranked by 1 - s_n0, and each part's kernel-weighted
#   mean over draws, Gaussian weights in rank space (u = (rank - 0.5) / n)
#   centred on 0.975 / 0.025 with SD kernel_sd = 0.01 (all 8000 draws, about 280
#   effective draws): the expected composition given feeding prevented at its
#   pointwise 97.5% / 2.5% quantile. The parts sum to 1 by construction; the fed
#   / blocked boundary is the kernel-weighted mean of 1 - s_n0, checked against
#   the pointwise quantile.
# Two figures: against bioassay mortality k, new nets (net_composition.png); and
# against net age t (years of household use, 0-3 y) at k = 50%
# (net_composition_age.png), hazards decayed with age as R/fig_hut_fit.R's age
# figure: pyrethroid 2^(-t/T_pyr), PBO-restored 2^(-t/T_PBO), chlorfenapyr
# 2^(-t/T_chl); the bound rows ranked by feeding prevented at each age.
#
# Composition of feeding attempts under a new net, the final hut model against
# Churcher et al. (2024): stacked areas, as the figures above, in
# malariasimulation's three combined classes, top to bottom repelled, killed,
# fed. One figure, two parts, each with its own x axis; in each, the hazard
# model (ours, the posterior mean) above Churcher et al. Columns:
# pyrethroid-only, PBO (fills East, phi_E; dashed boundaries West and Central,
# phi), dual-AI. Colours: muted versions of Churcher et al.'s hues (Fed red,
# Repelled orange, Killed blue); direct labels in each part's first row,
# pyrethroid-only panel, no legend. Methods: supplement notes (not in git).
#   Top, against bioassay survival 1 - k, new nets, East African huts, typical
#     site and trial, products averaged with survey weights. Churcher et al.'s
#     classes, by their construction on hut-scale probabilities (with n1n0 =
#     p_enter the entry relative to an untreated net, and among entrants hut
#     mortality mort_hut and successful feeding suc_hut): fed n1n0 suc_hut,
#     repelled n1n0 (1 - suc_hut - mort_hut), deterred 1 - n1n0, killed n1n0
#     mort_hut, not scaled by 0.699; mort_hut = 1 - exp(-exp(alpha)) p_survive
#     (72 h, background included), suc_hut = exp(-exp(alpha)) p_survive
#     exp(-exp(alpha_f[East])) p_feed. Deterred is merged into repelled.
#     Churcher et al. row: the pointwise medians of their Fig. 1B
#     (pyrethroid-pyrrole net, in the dual-AI column) and appendix 1 Figs S5-S6
#     (pyrethroid-only, PBO), data/raw/churcher2024/outcome_stack_medians.csv,
#     deterred likewise merged into repelled.
#   Bottom, against net age t (0-3 years) at bioassay mortality k = 50%, in
#     malariasimulation's three per-attempt classes, fed s = 1 - dn - rn,
#     repelled rn, killed dn, with its decay: dn(t) = dn0 exp(-t / gamman),
#     rn(t) = (rn0 - rnm) exp(-t / gamman) + rnm. As simulated row: dn0, rn0,
#     gamman and rnm of each net type in the 200 draws of R/net_sim_setup.R nets
#     (east: East African settings; fig5/net_draws_east.csv; gamman and rnm
#     fitted together to the hut model's decay of killing and repelling); the
#     mean over the draws. Churcher et al. (2024) & malariasimulation row: their
#     parameter tables (appendices 3-5,
#     data/raw/churcher2024/pyrethroid_{only,pbo,pyrrole}_nets.csv, row
#     resistance = 1 - k = 0.5; resistance is bioassay survival), columns dn0,
#     rn0 and gamman, the mean lifetime in years (half-life / log 2), so gamman
#     = 365 gamman days; rnm 0.24 (Churcher et al. 2024, appendix 1 p 11,
#     following Griffin et al. 2010).
suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source("R/net_sim_functions.R") # paths, year, fig5_dir

# ---- helpers -----------------------------------------------------------------
# shared by the two parts: the resistance scaling of the An. gambiae complex by
# region, and the direct labels of a panel of stacked areas
line_col <- "#404040" # PBO West and Central boundaries: dark grey
# mm; about 0.024 of the panel width per character, 0.06 of its height
lab_size <- 2.4

# resistance scaling of the An. gambiae complex by outcome and region, psi =
# exp(lrc) (killing in West and Central:
# 1); R_o = R^psi_o, R = g(k) / g(1). lrc_draws: the fit's lrc at the draws used
# (draws x cells)
gambiae_scaling <- function(lrc_draws) {
  psi <- function(outcome, east) exp(lrc_draws[, lrc_column(outcome, east)])
  list(
    East = list(kill = psi(1, 1), feed = psi(2, 1), enter = psi(3, 1)),
    WC = list(
      kill = rep(1, nrow(lrc_draws)),
      feed = psi(2, 0),
      enter = psi(3, 0)
    )
  )
}

# Direct labels of the areas of one panel, `panel` (its rows: x k, area `part`,
# boundaries ymin, ymax; parts, the areas bottom up): each label centred on the
# window (its estimated text width) where the area's free height, min(ymax) -
# max(ymin) over the window, is largest, so a horizontal label there lies inside
# the area. An area too thin for its label anywhere (free height under 0.06) is
# labelled just below it, in the area below (the bottom area: above it), with a
# short leader line into it where it is thickest; the area below then places its
# own label clear of that one.
# Returns one row per part: label centre k, y; leader (TRUE: a leader from y0 to
# y1 at x xa).
direct_labels <- function(panel, parts) {
  x_span <- diff(range(panel$k))
  # half a label's estimated width, in units of x
  half_width_of <- function(lab) min(0.48, 0.012 * nchar(lab) + 0.02) * x_span
  place_label <- function(area, half_width, avoid = NULL) {
    # best window centre for area `area` (rows over x), clear of label `avoid`:
    # for each candidate centre, the area's free height over the window and its
    # middle
    centres <- area$k[
      area$k >= min(area$k) + half_width & area$k <= max(area$k) - half_width
    ]
    windows <- sapply(centres, \(centre) {
      in_window <- abs(area$k - centre) <= half_width
      c(
        min(area$ymax[in_window]) - max(area$ymin[in_window]),
        (min(area$ymax[in_window]) + max(area$ymin[in_window])) / 2
      )
    })
    score <- windows[1, ]
    if (!is.null(avoid)) {
      score[
        abs(centres - avoid$k) < half_width + avoid$hw &
          abs(windows[2, ] - avoid$y) < 0.09
      ] <- -Inf
    }
    best <- which.max(score)
    tibble(
      k = centres[best],
      y = windows[2, best],
      free = windows[1, best],
      hw = half_width
    )
  }
  # first, each label in its area's best window
  placed <- map_dfr(parts, \(area_name) {
    place_label(filter(panel, part == area_name), half_width_of(area_name)) %>%
      mutate(
        part = area_name,
        leader = FALSE,
        y0 = NA_real_,
        y1 = NA_real_,
        xa = NA_real_
      )
  })
  # then each area too thin for its label: the label just outside it, with a
  # leader, and the neighbouring area's label placed again clear of it
  for (area_name in placed$part[placed$free < 0.06]) {
    area <- filter(panel, part == area_name)
    half_width <- half_width_of(area_name)
    k_range <- range(area$k)
    inner <- area$k >= k_range[1] + 0.03 * x_span &
      area$k <= k_range[2] - 0.03 * x_span
    # leader at the area's thickest point
    leader_x <- area$k[inner][which.max((area$ymax - area$ymin)[inner])]
    centre <- min(
      max(leader_x, k_range[1] + half_width),
      k_range[2] - half_width
    )
    # label window, as near the leader as fits
    in_window <- abs(area$k - centre) <= half_width
    # below it, unless it is the bottom area: then above
    below <- match(area_name, parts) > 1
    leader_y <- approx(area$k, (area$ymin + area$ymax) / 2, leader_x)$y
    label_y <- if (below) {
      min(area$ymin[in_window]) - 0.035
    } else {
      max(area$ymax[in_window]) + 0.035
    }
    placed[
      placed$part == area_name,
      c("k", "y", "y0", "y1", "xa", "leader")
    ] <- list(
      centre,
      label_y,
      leader_y,
      label_y + if (below) 0.025 else -0.025,
      leader_x,
      TRUE
    )
    neighbour <- parts[match(area_name, parts) + if (below) -1 else 1]
    placed[placed$part == neighbour, c("k", "y", "free", "hw")] <- place_label(
      filter(panel, part == neighbour),
      half_width_of(neighbour),
      filter(placed, part == area_name)
    )
  }
  placed
}

# ---- against bioassay mortality and net age ----------------------------------
# settings: p_succeed_no_net; alpha_f[2] (hut_east): East African huts; the
# kernel's SD in rank space (header)
p_succeed_no_net <- 0.699
hut_east <- 2
kernel_sd <- 0.01
# the final fit's draws (all of them), and each net type's survey products'
# weights and effects per draw
tables <- hut_tables()
draws <- read_draws()
draw_idx <- seq_along(draws$alpha)
n_draws <- length(draw_idx) # all draws
at_draws <- function(x) x[draw_idx]
set.seed(11)
products <- net_type_products(tables, draws, draw_idx)
product_weights <- products$W
product_nu <- products$NU
# the parameters of entering, killing and feeding, per draw
lam_det <- at_draws(draws$lam_det)
lam_det_c <- at_draws(draws$lam_det_c)
lam_fed <- at_draws(draws$lam_fed)
lam_fed_c <- at_draws(draws$lam_fed_c)
# powers on the pyrethroid and chlorfenapyr terms
zeta_fc <- draws$zeta_fc[draw_idx, , drop = FALSE]
zeta_dc <- draws$zeta_dc[draw_idx, , drop = FALSE]
# feeding success under an untreated net in East African huts, with background
# survival
p_succeed_untreated <- exp(-exp(draws$alpha_f[draw_idx, hut_east])) *
  exp(-exp(at_draws(draws$alpha)))
c_spl <- draws$c_spl[draw_idx, ]
lam1 <- exp(c_spl[, ncol(c_spl)])
ell_B <- at_draws(draws$ell_B)
eta_chl <- at_draws(draws$eta_chl)
k_age <- 0.5
# resistance scaling by region and outcome
gambiae_psi <- gambiae_scaling(draws$lrc[draw_idx, , drop = FALSE])
parts <- c(
  "Fed successfully",
  "Entered and survived but blocked",
  "Entered but killed",
  "Repelled from entering"
) # bottom up
n_parts <- length(parts)
fed_part <- parts[1]
part_cols <- setNames(c("#E41A1C", "#E0A85E", "#6A93BA", "#86AE6E"), parts)

# the two figures: against k (by_age FALSE), then against net age
for (by_age in c(FALSE, TRUE)) {
  if (!by_age) {
    # x = bioassay mortality k, new nets
    k_grid <- seq(0, 1, by = 0.01)
    # draws x k: fraction of the susceptible hazard left
    R <- exp(c_spl %*% t(spline_basis(k_grid, ncol(c_spl)))) / lam1
    decay_pyr <- decay_pbo <- decay_chl <- 1
  } else {
    # x = net age t (years), k = k_age; draws x t
    k_grid <- seq(0, 3, by = 0.05)
    R <- as.vector(exp(c_spl %*% t(spline_basis(k_age, ncol(c_spl))))) /
      lam1 +
      0 * outer(rep(1, n_draws), k_grid)
    decay_of <- function(half_life) 2^(-outer(1 / at_draws(half_life), k_grid))
    decay_pyr <- decay_of(draws$T_half[, 1])
    decay_pbo <- decay_of(draws$T_half[, 2])
    decay_chl <- decay_of(draws$T_half[, 3])
  }
  chl_hazard <- eta_chl * decay_chl + 0 * R
  # pyrethroid part of each net type for each outcome in region `region` (phi:
  # the region's PBO restoration)
  pyr_hazards <- function(level, region, phi = 0) {
    map(gambiae_psi[[region]], function(psi) {
      R_o <- R^psi
      lam1 * (level * R_o * decay_pyr + phi * (1 - R_o) * decay_pbo)
    })
  }
  # each net: its product set (tk), its pyrethroid and PBO hazards for each
  # outcome (Hp) and its chlorfenapyr hazard (Hc)
  nets <- list(
    `Pyrethroid-only` = list(
      tk = "pyr",
      Hp = pyr_hazards(1, "East"),
      Hc = 0 * R
    ),
    PBO = list(
      tk = "pbo",
      Hp = pyr_hazards(ell_B, "East", at_draws(draws$phi_E)),
      Hc = 0 * R
    ),
    `PBO, West and Central` = list(
      tk = "pbo",
      Hp = pyr_hazards(ell_B, "WC", at_draws(draws$phi)),
      Hc = 0 * R
    ),
    `Dual-AI` = list(tk = "dual", Hp = pyr_hazards(1, "East"), Hc = chl_hazard)
  )
  fig_name <- paste0("net_composition", if (by_age) "_age")
  # product-weighted parts (draws x x), bottom up
  part_probs <- function(net_def) {
    sums <- rep(list(0), n_parts)
    nu_draws <- product_nu[[net_def$tk]]
    weights <- product_weights[[net_def$tk]]
    for (product in seq_along(weights)) {
      # the product's hazards, and its probabilities of entering, surviving and
      # feeding
      nu_factor <- exp(nu_draws[, product])
      Hk <- nu_factor * net_def$Hp$kill
      Hf <- nu_factor * net_def$Hp$feed
      He <- nu_factor * net_def$Hp$enter
      Hc <- nu_factor * net_def$Hc
      p_enter <- exp(-(lam_det * He^zeta_dc[, 1] + lam_det_c * Hc^zeta_dc[, 2]))
      p_survive <- exp(-(Hk + Hc))
      p_feed <- exp(-(lam_fed * Hf^zeta_fc[, 1] + lam_fed_c * Hc^zeta_fc[, 2]))
      classes <- list(
        p_enter * p_survive * p_feed * p_succeed_untreated / p_succeed_no_net,
        p_enter *
          p_survive *
          (1 - p_feed * p_succeed_untreated / p_succeed_no_net),
        p_enter * (1 - p_survive),
        1 - p_enter
      )
      sums <- map2(sums, classes, \(a, b) a + weights[product] * b)
    }
    setNames(sums, parts)
  }
  # composition given feeding prevented at rank u0: kernel weights over draws
  # ranked by 1 - s_n0, at each x
  conditional_composition <- function(probs_by_part, u0) {
    map_dfr(seq_along(k_grid), function(x_index) {
      rank_u <- (rank(
        1 - probs_by_part[[fed_part]][, x_index],
        ties.method = "first"
      ) -
        0.5) /
        n_draws
      kernel_w <- dnorm(rank_u, u0, kernel_sd)
      kernel_w <- kernel_w / sum(kernel_w)
      tibble(
        k = k_grid[x_index],
        part = parts,
        value = map_dbl(probs_by_part, \(part_draws) {
          sum(kernel_w * part_draws[, x_index])
        }),
        q_prev = quantile(1 - probs_by_part[[fed_part]][, x_index], u0),
        ess = 1 / sum(kernel_w^2)
      )
    })
  }
  # each net's composition: the Mean row, and the Upper and Lower 95% rows
  comp <- imap_dfr(nets, function(net_def, net_name) {
    probs_by_part <- part_probs(net_def)
    stopifnot(max(abs(Reduce(`+`, probs_by_part) - 1)) < 1e-10)
    bind_rows(
      conditional_composition(probs_by_part, 0.975) %>%
        mutate(row = "Upper 95%"),
      tibble(
        k = rep(k_grid, each = n_parts),
        part = rep(parts, length(k_grid)),
        value = as.vector(t(sapply(probs_by_part, colMeans)))
      ) %>%
        mutate(row = "Mean"),
      conditional_composition(probs_by_part, 0.025) %>%
        mutate(row = "Lower 95%")
    ) %>%
      mutate(net = net_name)
  }) %>%
    mutate(
      net = factor(net, names(nets)),
      row = factor(row, c("Mean", "Upper 95%", "Lower 95%")),
      part = factor(part, rev(parts))
    )
  # checks: parts sum to 1; the fed / blocked boundary (1 - fed) against the
  # pointwise quantile of feeding prevented
  checks <- comp %>%
    filter(row != "Mean") %>%
    group_by(net, row, k) %>%
    summarise(
      total = sum(value),
      prevented = 1 - value[part == fed_part],
      q_prev = q_prev[1],
      ess = ess[1],
      .groups = "drop"
    )
  cat(
    fig_name,
    ": max |sum - 1|",
    signif(max(abs(checks$total - 1)), 3),
    "; max |kernel prevented - pointwise quantile|",
    signif(max(abs(checks$prevented - checks$q_prev)), 3),
    "; effective draws",
    round(range(checks$ess)),
    "; BW",
    kernel_sd,
    "\n"
  )
  # figure: hut-figure theme, muted colours (fed in full red), direct labels.
  # Layers as ribbons between cumulative boundaries (bottom up); Upper / Lower
  # 95% rows washed out (fills blended 35% towards white), the Mean row in full
  # colour. PBO column: fills PBO East; dark grey dashed lines (washed out in
  # the bound rows) the three internal layer boundaries of PBO West and Central
  # (same definitions, ranked by its own feeding prevented)
  cumulative <- comp %>%
    mutate(part = factor(as.character(part), parts)) %>%
    arrange(net, row, k, part) %>%
    group_by(net, row, k) %>%
    mutate(ymax = cumsum(value), ymin = ymax - value) %>%
    ungroup()
  main_panels <- cumulative %>%
    filter(net != "PBO, West and Central") %>%
    mutate(net = droplevels(net))
  west_pbo <- cumulative %>%
    filter(net == "PBO, West and Central", part != parts[n_parts]) %>%
    mutate(net = factor("PBO", levels(main_panels$net)))
  # direct labels, Mean row, pyrethroid-only panel (direct_labels(), above)
  area_labels <- direct_labels(
    main_panels %>%
      filter(row == "Mean", net == "Pyrethroid-only") %>%
      arrange(k),
    parts
  )
  area_labels <- area_labels %>%
    mutate(
      net = factor("Pyrethroid-only", levels(main_panels$net)),
      row = factor("Mean", levels(main_panels$row)),
      part = factor(part, parts)
    )
  fig <- ggplot(main_panels, aes(k)) +
    geom_ribbon(
      data = filter(main_panels, row == "Mean"),
      aes(ymin = ymin, ymax = ymax, fill = part),
      colour = NA
    ) +
    geom_ribbon(
      data = filter(main_panels, row != "Mean") %>%
        mutate(fc = wash(part_cols[as.character(part)])),
      aes(ymin = ymin, ymax = ymax, group = part, fill = I(fc)),
      colour = NA
    ) +
    geom_line(
      data = west_pbo %>%
        mutate(lc = if_else(row == "Mean", line_col, wash(line_col))),
      aes(y = ymax, group = part, colour = I(lc)),
      linewidth = 0.4,
      linetype = "22"
    ) +
    geom_segment(
      data = filter(area_labels, leader),
      aes(x = xa, xend = xa, y = y0, yend = y1),
      colour = "grey10",
      linewidth = 0.3
    ) +
    geom_text(
      data = area_labels,
      aes(k, y, label = part),
      colour = "grey10",
      size = lab_size
    ) +
    facet_grid(row ~ net, switch = "y") +
    scale_fill_manual(values = part_cols, breaks = rev(parts), name = NULL) +
    scale_y_continuous(
      labels = scales::percent,
      expand = c(0, 0),
      name = NULL
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    (if (by_age) {
      scale_x_continuous(
        breaks = 0:3,
        expand = c(0, 0),
        name = "Net age (years)"
      )
    } else {
      scale_x_continuous(
        labels = scales::percent,
        expand = c(0, 0),
        name = "Bioassay mortality"
      )
    }) +
    theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      strip.placement = "outside",
      panel.spacing.x = unit(1.8, "lines"),
      panel.spacing.y = unit(0.8, "lines"),
      legend.position = "none",
      plot.margin = margin(5.5, 14, 5.5, 5.5)
    )
  ggsave(
    fig_file(paste0(fig_name, ".png")),
    fig,
    width = 7.2,
    height = 6.6,
    dpi = 300,
    bg = "white"
  )
  print(
    comp %>%
      filter(abs(k - if (by_age) 1 else 0.5) < 1e-9) %>%
      mutate(value = round(value, 3)) %>%
      pivot_wider(names_from = part, values_from = value) %>%
      select(net, row, all_of(parts)) %>%
      arrange(net, row),
    width = 200
  )
}

# ---- against Churcher et al. (2024) ------------------------------------------
# the draws, products, hazards and resistance scalings of the part above (all
# draws)
#
# background survival; feeding, untreated net
bg_surv <- exp(-exp(draws$alpha))
fed_untreated <- exp(-exp(draws$alpha_f[, hut_east]))
net_names <- c("Pyrethroid-only", "PBO", "PBO, West and Central", "Dual-AI")

# --- against bioassay survival: Churcher et al.'s classes, deterred merged into
#     repelled
k_grid <- seq(0, 1, by = 0.01)
# draws x k: fraction of the susceptible hazard left
R <- exp(c_spl %*% t(spline_basis(k_grid, ncol(c_spl)))) / lam1
chl_hazard <- eta_chl + 0 * R
# pyrethroid part of each net type for each outcome in region `region` (phi: the
# region's PBO restoration)
pyr_hazards <- function(level, region, phi = 0) {
  map(gambiae_psi[[region]], function(psi) {
    R_o <- R^psi
    lam1 * (level * R_o + phi * (1 - R_o))
  })
}
nets <- setNames(
  list(
    list(tk = "pyr", Hp = pyr_hazards(1, "East"), Hc = 0 * R),
    list(tk = "pbo", Hp = pyr_hazards(ell_B, "East", draws$phi_E), Hc = 0 * R),
    list(tk = "pbo", Hp = pyr_hazards(ell_B, "WC", draws$phi), Hc = 0 * R),
    list(tk = "dual", Hp = pyr_hazards(1, "East"), Hc = chl_hazard)
  ),
  net_names
)
# malariasimulation's classes, bottom up
ms_parts <- c("Fed", "Killed", "Repelled")
# product-weighted parts (draws x k), bottom up
part_probs <- function(net_def) {
  sums <- rep(list(0), length(ms_parts))
  nu_draws <- product_nu[[net_def$tk]]
  weights <- product_weights[[net_def$tk]]
  for (product in seq_along(weights)) {
    # the product's hazards, and its probabilities of entering, surviving and
    # feeding
    nu_factor <- exp(nu_draws[, product])
    Hk <- nu_factor * net_def$Hp$kill
    Hf <- nu_factor * net_def$Hp$feed
    He <- nu_factor * net_def$Hp$enter
    Hc <- nu_factor * net_def$Hc
    p_enter <- exp(-(lam_det * He^zeta_dc[, 1] + lam_det_c * Hc^zeta_dc[, 2]))
    p_survive <- exp(-(Hk + Hc))
    p_feed <- exp(-(lam_fed * Hf^zeta_fc[, 1] + lam_fed_c * Hc^zeta_fc[, 2]))
    classes <- list(
      p_enter * bg_surv * p_survive * fed_untreated * p_feed,
      p_enter * (1 - bg_surv * p_survive),
      p_enter * bg_surv * p_survive * (1 - fed_untreated * p_feed) + 1 - p_enter
    )
    sums <- map2(sums, classes, \(a, b) a + weights[product] * b)
  }
  setNames(sums, ms_parts)
}
# the hazard model's posterior-mean classes against bioassay survival 1 - k
hazard_model_stack <- imap_dfr(nets, function(net_def, net_name) {
  probs_by_part <- part_probs(net_def)
  stopifnot(max(abs(Reduce(`+`, probs_by_part) - 1)) < 1e-10)
  tibble(
    k = 1 - rep(k_grid, each = length(ms_parts)),
    part = rep(ms_parts, length(k_grid)),
    value = as.vector(t(sapply(probs_by_part, colMeans))),
    net = net_name,
    row = "Hazard model"
  )
})
# Churcher et al.'s pointwise medians
churcher_stack <- read_csv(
  "data/raw/churcher2024/outcome_stack_medians.csv",
  show_col_types = FALSE
) %>%
  mutate(
    net = c(
      `Pyrethroid-only` = "Pyrethroid-only",
      PBO = "PBO",
      `Pyrethroid-pyrrole` = "Dual-AI"
    )[net]
  ) %>%
  mutate(Repelled = Repelled + Deterred) %>%
  pivot_longer(all_of(ms_parts), names_to = "part", values_to = "value") %>%
  transmute(k = survival, part, value, net, row = "Churcher et al.")
vs_bioassay <- bind_rows(churcher_stack, hazard_model_stack)

# --- against net age at k = 50%: malariasimulation's classes and decay --------
t_grid <- seq(0, 3, by = 0.05)
# the three classes against net age from killing dn and repelling rn
ms_comp <- function(dn, rn) {
  tibble(
    k = rep(t_grid, 3),
    part = rep(c("Fed", "Killed", "Repelled"), each = length(t_grid)),
    value = c(1 - dn - rn, dn, rn)
  )
}
# Churcher et al. (2024) & malariasimulation: their parameter tables at
# resistance 1 - k_age
published <- imap_dfr(
  c(
    `Pyrethroid-only` = "pyrethroid_only_nets.csv",
    PBO = "pyrethroid_pbo_nets.csv",
    `Dual-AI` = "pyrethroid_pyrrole_nets.csv"
  ),
  function(file_name, net_name) {
    pars <- read_csv(
      file.path("data/raw/churcher2024", file_name),
      show_col_types = FALSE,
      name_repair = "unique_quiet"
    ) %>%
      filter(abs(resistance - (1 - k_age)) < 1e-9)
    # gamman: the mean lifetime in years, so malariasimulation's gamman is 365
    # gamman days
    stopifnot(nrow(pars) == 1)
    decay_t <- exp(-t_grid / pars$gamman)
    ms_comp(pars$dn0 * decay_t, (pars$rn0 - 0.24) * decay_t + 0.24) %>%
      mutate(net = net_name)
  }
)
# the hazard model as simulated: the nets of R/net_sim_setup.R nets east at
# k_age, the mean over its draws
net_draws <- read_csv(
  file.path(fig5_dir, "net_draws_east.csv"),
  show_col_types = FALSE
) %>%
  filter(abs(k - k_age) < 1e-9)
simulated <- imap_dfr(
  c(
    `Pyrethroid-only` = "pyr",
    PBO = "pbo_east",
    `PBO, West and Central` = "pbo_west",
    `Dual-AI` = "dual"
  ),
  function(net_key, net_name) {
    dn0 <- net_draws[[paste0("dn0_", net_key)]]
    rn0 <- net_draws[[paste0("rn0_", net_key)]]
    gamman <- net_draws[[paste0("gamman_", net_key)]]
    rnm <- net_draws[[paste0("rnm_", net_key)]]
    decay_t <- exp(-outer(1 / gamman, t_grid * year))
    ms_comp(colMeans(dn0 * decay_t), colMeans((rn0 - rnm) * decay_t + rnm)) %>%
      mutate(net = net_name)
  }
)
vs_age <- bind_rows(
  published %>% mutate(row = "Churcher et al."),
  simulated %>% mutate(row = "Hazard model")
)

# --- figure: hut-figure theme, muted colours, direct labels; layers as ribbons
#     between cumulative boundaries
# one part (two rows); column titles in the top part only
plot_comp <- function(comp, parts, rows, xlab, strips) {
  n_parts <- length(parts)
  part_cols <- setNames(
    c(Fed = "#C0625A", Repelled = "#E0A85E", Killed = "#6A93BA")[parts],
    parts
  )
  cumulative <- comp %>%
    mutate(
      part = factor(part, parts),
      net = factor(net, net_names),
      row = factor(row, rows)
    ) %>%
    arrange(net, row, k, part) %>%
    group_by(net, row, k) %>%
    mutate(ymax = cumsum(value), ymin = ymax - value) %>%
    ungroup()
  main_panels <- cumulative %>%
    filter(net != "PBO, West and Central") %>%
    mutate(net = droplevels(net))
  west_pbo <- cumulative %>%
    filter(net == "PBO, West and Central", part != parts[n_parts]) %>%
    mutate(net = factor("PBO", levels(main_panels$net)))
  # direct labels, first row (ours), pyrethroid-only panel (direct_labels(),
  # above)
  area_labels <- direct_labels(
    main_panels %>%
      filter(row == rows[1], net == "Pyrethroid-only") %>%
      arrange(k),
    parts
  )
  area_labels <- area_labels %>%
    mutate(
      net = factor("Pyrethroid-only", levels(main_panels$net)),
      row = factor(rows[1], rows),
      part = factor(part, parts)
    )
  ggplot(main_panels, aes(k)) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = part), colour = NA) +
    geom_line(
      data = west_pbo,
      aes(y = ymax, group = part),
      colour = line_col,
      linewidth = 0.4,
      linetype = "22"
    ) +
    geom_segment(
      data = filter(area_labels, leader),
      aes(x = xa, xend = xa, y = y0, yend = y1),
      colour = "grey10",
      linewidth = 0.3
    ) +
    geom_text(
      data = area_labels,
      aes(k, y, label = part),
      colour = "grey10",
      size = lab_size
    ) +
    facet_grid(
      row ~ net,
      switch = "y",
      labeller = labeller(row = label_wrap_gen(18))
    ) + # long row labels on two lines
    scale_fill_manual(values = part_cols, breaks = rev(parts), name = NULL) +
    scale_y_continuous(
      labels = scales::percent,
      expand = c(0, 0),
      name = NULL
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    xlab +
    theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      strip.placement = "outside",
      panel.spacing.x = unit(1.8, "lines"),
      panel.spacing.y = unit(0.8, "lines"),
      legend.position = "none",
      plot.margin = margin(5.5, 14, 5.5, 5.5)
    ) +
    (if (!strips) theme(strip.text.x = element_blank()))
}
fig <- plot_comp(
  vs_bioassay,
  ms_parts,
  c("Hazard model", "Churcher et al."),
  scale_x_continuous(
    labels = scales::percent,
    expand = c(0, 0),
    name = "Bioassay survival"
  ),
  TRUE
) /
  plot_spacer() /
  plot_comp(
    vs_age,
    ms_parts,
    c("Hazard model", "Churcher et al."),
    scale_x_continuous(
      breaks = 0:3,
      expand = c(0, 0),
      name = "Net age (years)"
    ),
    FALSE
  ) +
  plot_layout(heights = c(1, 0.08, 1))
ggsave(
  fig_file("net_composition_vs_churcher.png"),
  fig,
  width = 7.2,
  height = 9.2,
  dpi = 300,
  bg = "white"
)
# values at bioassay survival 50% and at net age 1 year
print(
  bind_rows(
    vs_bioassay %>% filter(abs(k - 0.5) < 1e-9) %>% mutate(x = "survival 50%"),
    vs_age %>% filter(abs(k - 1) < 1e-9) %>% mutate(x = "age 1 y")
  ) %>%
    mutate(value = round(value, 3)) %>%
    pivot_wider(names_from = part, values_from = value) %>%
    select(x, net, row, all_of(rev(ms_parts))) %>%
    arrange(x, net, row),
  n = 50,
  width = 200
)
