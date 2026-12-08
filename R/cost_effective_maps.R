# The maps of the more cost-effective net in 2025 (#75): each cell's posterior
# probability p that pyrethroid-only nets are more cost-effective than dual-AI
# nets, its class (cost_effective_class(), R/net_effectiveness.R), the fraction
# of the population at risk in each class, and the map panel and its legend.
# Used by R/fig_ento_epi_impact.R (Fig. 5 and the two-map figure) and by
# R/fig_epi_impact_supplement.R tornado and R/fig_epi_impact_supplement.R
# sensitivity_maps, from Fig. 5's cached draws (compute_epi_draws()). Needs
# R/packages.R, R/functions.R and R/net_effectiveness.R.

# admin borders, for the maps
borders <- readRDS("data/clean/country_borders.RDS")
# the limits of transmission: the maps, and the fractions of the population in
# each class, are within them
limits_mask <- rast("data/clean/pfpr_water_mask.tif")

# The effectiveness curves of one region as the points of piecewise linear
# curves, each a setting at each prevalence level, from its stratum curves
# (R/net_sim_emulator.R curves: stratum, prevalence, draw, k, e, e_d), with the
# break-even e* (columns prevalence, setting, susceptibility, effectiveness,
# threshold):
#   draw_points    every hut-model draw of every stratum a setting, equally
#                  likely, so that the map's probability also averages over the
#                  curves' posterior (the marginal map); threshold the
#                  break-even e* e_d; with each setting's draw
#   pinned_points  each stratum's break-even difference d(k) = e(k) - e* e_d(k)
#                  at quantile q over the hut-model draws, pointwise in k, so
#                  that the map's probability comes from the posterior of
#                  susceptibility only; stored as effectiveness d and threshold
#                  0
draw_points <- function(stratum_curves, e_star) {
  stratum_curves %>%
    transmute(
      prevalence,
      setting = paste(stratum, draw),
      draw,
      susceptibility = k,
      effectiveness = e,
      threshold = e_star * e_d
    )
}
pinned_points <- function(stratum_curves, e_star, q) {
  stratum_curves %>%
    group_by(prevalence, setting = stratum, susceptibility = k) %>%
    summarise(
      effectiveness = quantile(e - e_star * e_d, q),
      .groups = "drop"
    ) %>%
    mutate(threshold = 0)
}

# a set of curve points (its column `column`) at k, for each prevalence level in
# increasing order: a list of k x the level's settings
band_curves <- function(points, k, column = "effectiveness") {
  lapply(sort(unique(points$prevalence)), function(level) {
    band <- filter(points, prevalence == level)
    vapply(
      split(band, band$setting),
      function(curve) {
        approx(curve$susceptibility, curve[[column]], xout = k)$y
      },
      numeric(length(k))
    )
  })
}

# The map cells of Fig. 5's draws (compute_epi_draws()) and their regions
# (compute_region_shares()): the raster cell, its band of PfPR in 2000, its
# population at risk in 2025, whether it is in the East and within the limits of
# transmission; the knots of k; and the probability of each interval between
# knots of the cell's 2025 susceptibility (cells x intervals), from its counts
# of draws at or below the knots, k taken as uniform between knots
map_cells <- function(draws, east) {
  list(
    cell = draws$cells$cell,
    band = draws$cells$band,
    people = draws$cells$people_2025,
    east = east,
    in_limits = !is.na(terra::values(limits_mask, mat = FALSE)[
      draws$cells$cell
    ]),
    knots = draws$knots,
    interval_probability = (draws$below[, -1] -
      draws$below[, -length(draws$knots)]) /
      draws$n_draws
  )
}

# The posterior probability p that pyrethroid-only nets are more cost-effective
# in each cell in 2025, that their effectiveness is above the break-even,
# averaged over the settings of its band's level (band, an index into the
# curves' prevalence levels) of its region's curve points: the probability of
# each interval between knots, times the fraction of the interval where the
# curve is above the break-even (their difference linear across it)
band_probability <- function(cells, points, band) {
  # each prevalence level's curves minus the break-even, at the knots: a list of
  # knots x settings
  curve_differences <- map2(
    band_curves(points, cells$knots),
    band_curves(points, cells$knots, "threshold"),
    `-`
  )
  # the fraction of each interval above the break-even, averaged over the
  # settings: intervals x prevalence levels
  fractions_above <- sapply(curve_differences, function(difference) {
    rowMeans(above_share(
      difference[-nrow(difference), , drop = FALSE],
      difference[-1, , drop = FALSE],
      0
    ))
  })
  # each cell's probability at its own band's level
  (cells$interval_probability %*% fractions_above)[cbind(seq_along(band), band)]
}
cost_effective_probability <- function(
  cells,
  east_points,
  west_points,
  band = cells$band
) {
  if_else(
    cells$east,
    band_probability(cells, east_points, band),
    band_probability(cells, west_points, band)
  )
}
# the cells' classes (1 to 5, in the order of class_names)
cell_classes <- function(cells, east_points, west_points, band = cells$band) {
  cost_effective_class(cost_effective_probability(
    cells,
    east_points,
    west_points,
    band
  ))
}

# the fraction of the population at risk in 2025 within the limits of
# transmission in each class, for each map of a named list of cell classes
# (cell_classes()): columns map, class, people, share (the fraction)
class_shares_table <- function(cells, classes) {
  map_dfr(names(classes), function(map_name) {
    tibble(
      map = map_name,
      class = factor(class_names[classes[[map_name]]], levels = class_names),
      people = cells$people
    )[cells$in_limits, ]
  }) %>%
    group_by(map, class) %>%
    summarise(people = sum(people), .groups = "drop_last") %>%
    mutate(share = people / sum(people)) %>%
    ungroup() %>%
    complete(map, class, fill = list(people = 0, share = 0))
}

# the classes of the cells as a raster, masked to the limits of transmission
cost_effective_map <- function(cells, classes) {
  class_raster <- rast(rast("data/clean/raster_mask.tif"))
  class_raster[cells$cell] <- classes
  levels(class_raster) <- data.frame(
    id = seq_along(class_names),
    band = class_names
  )
  terra::mask(class_raster, limits_mask)
}

# grey background for Africa
africa_bg <- geom_sf(data = borders, linewidth = 0, fill = grey(0.75))

border_col <- grey(0.4)

# the map panel of the cells' classes
cost_effective_panel <- function(cells, classes) {
  ggplot() +
    africa_bg +
    geom_spatraster(
      data = cost_effective_map(cells, classes)
    ) +
    geom_sf(
      data = borders,
      col = border_col,
      linewidth = 0.1,
      fill = "transparent"
    ) +
    scale_fill_manual(
      values = class_colours,
      na.value = "transparent",
      guide = "none"
    ) +
    # no padding around Africa, so it fills the panel
    coord_sf(expand = FALSE) +
    theme_ir_maps() +
    theme(
      plot.margin = unit(rep(0, 4), "cm")
    )
}

# the maps' legend, drawn as a plot so that the net types are left-aligned and
# the probabilities right-aligned: the text at the size of the map legends'
# (theme_ir_maps(), 0.7 and 0.8 of 11 pt), in npc of the inset
cost_effective_legend <- function(text_scale = 1) {
  legend_rows <- tibble(
    class = factor(names(class_colours), levels = names(class_colours)),
    y = rev(seq_along(class_colours)),
    type = c("Pyrethroid-only", "", "Uncertain", "", "Dual-AI"),
    probability = c("≥90%", "≥75%", "<75%", "≥75%", "≥90%")
  )
  ggplot(legend_rows, aes(y = y)) +
    geom_tile(aes(x = 0.93, fill = class), width = 0.14, height = 1) +
    geom_text(
      aes(x = 0.12, label = type),
      hjust = 0,
      size = text_scale * 0.7 * 11 / .pt
    ) +
    geom_text(
      aes(x = 0.83, label = probability),
      hjust = 1,
      size = text_scale * 0.62 * 11 / .pt,
      colour = grey(0.4)
    ) +
    annotate(
      "text",
      x = 1,
      y = 5.7,
      label = "Most cost-effective",
      hjust = 1,
      vjust = 0,
      size = text_scale * 0.8 * 11 / .pt
    ) +
    scale_fill_manual(values = class_colours, guide = "none") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, 6.4), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() +
    # masking the islet of Annobon, which would sit among the labels
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# The maps of the two-map figure (epi_impact_pinned_figure(),
# R/fig_ento_epi_impact.R) and the sensitivity maps: sizes in inches on the
# device (at ggsave()'s scale of 0.75), each map pinned_map_width wide, after a
# column of 0.3 that clears the legend's overhang to the left of the map.
# The legend's place is set so that it has the size and place relative to the
# map that it has in the single-map figure
pinned_map_width <- 4.46
pinned_legend_inset <- function() {
  inset_element(
    cost_effective_legend(),
    left = -0.0716,
    bottom = 0.1446,
    right = 0.2713,
    top = 0.3988,
    align_to = "panel",
    ignore_tag = TRUE
  )
}
