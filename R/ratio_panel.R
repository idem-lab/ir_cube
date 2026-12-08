# Fig. 5's panels' axes and its ratio panel (B), shared by
# R/fig_ento_epi_impact.R and R/fig_epi_impact_supplement.R ratio_churcher.
# Needs the tidyverse and break_even (R/net_effectiveness.R).

# the panels' axes: no grid, thin grey axis lines and ticks
axis_theme <- theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(colour = grey(0.3), linewidth = 0.3),
    axis.ticks = element_line(colour = grey(0.3), linewidth = 0.3)
  )


# The ratio of the effective coverage of dual-AI to pyrethroid-only nets, e_d(k)
# / e(k), against bioassay mortality k, at the mean PfPR2-10 in 2000 over the
# population at risk in 2025 (about 50%); the spread over the hut-model draws
# (strata averaged, the regions mixed) as a 95% band; the break-even 1 / e*(D),
# above which dual-AI nets are more cost-effective (R/net_sim_emulator.R
# ratio_panel: ratio_quantiles.csv, k, lo95, hi95, mean, prevalence;
# ratio_crossings.csv, quantity and value of threshold, prevalence, cross_mean,
# cross_lo95, cross_hi95). Styled as panel C: the posterior mean of the ratio as
# a solid line, the break-even solid, and the drops where the mean (dashed, as
# panel C's break-even) and the 95% band's edges (dotted) cross it, with one
# label at the mean's: its k with the edges' in brackets. fig5_dir: the folder
# of those files. churcher:
# optional, the ratio with Churcher et al. (2024)'s nets (k, ratio; one curve,
# decreasing in k), drawn dashed; cut at the top of the panel, which is set by
# the band alone
ratio_panel <- function(fig5_dir, churcher = NULL) {
  drop_columns <- c("mean", "lo95", "hi95")
  quantiles <- read_csv(
    file.path(fig5_dir, "ratio_quantiles.csv"),
    show_col_types = FALSE
  )
  crossings <- read_csv(
    file.path(fig5_dir, "ratio_crossings.csv"),
    show_col_types = FALSE
  )
  # the break-even ratio 1 / e*, and the points of k where the mean and the
  # band's edges cross it, with the label at the mean's crossing
  threshold <- crossings$value[crossings$quantity == "threshold"]
  stopifnot(isTRUE(all.equal(threshold, 1 / break_even, tolerance = 1e-6)))
  stopifnot(all(paste0("cross_", drop_columns) %in% crossings$quantity))
  drops <- crossings %>%
    filter(quantity %in% paste0("cross_", drop_columns), !is.na(value)) %>%
    transmute(k = value, mean = quantity == "cross_mean")
  cross_at <- function(x) crossings$value[crossings$quantity == x]
  stopifnot(sum(drops$mean) == 1)
  labels <- tibble(
    k = cross_at("cross_mean"),
    label = sprintf(
      "%.0f%% (%.0f–%.0f%%)",
      100 * k,
      100 * cross_at("cross_lo95"),
      100 * cross_at("cross_hi95")
    )
  )
  # the band, the mean, the break-even line and the drops at the crossings
  panel <- ggplot(quantiles, aes(x = k)) +
    geom_ribbon(
      aes(ymin = lo95, ymax = hi95),
      fill = "#B7CDB0",
      alpha = 0.6
    ) +
    # the posterior mean, solid, as panel C's
    geom_line(aes(y = mean), colour = grey(0.2)) +
    geom_hline(yintercept = threshold, colour = grey(0.4)) +
    geom_segment(
      data = filter(drops, mean),
      aes(x = k, xend = k, y = threshold, yend = -Inf),
      colour = grey(0.4),
      linetype = 2
    ) +
    geom_segment(
      data = filter(drops, !mean),
      aes(x = k, xend = k, y = threshold, yend = -Inf),
      colour = grey(0.4),
      linetype = 3,
      linewidth = 0.3
    ) +
    # on white, so the band-edge drop it crosses passes behind it
    geom_label(
      data = labels,
      aes(x = k, y = -Inf, label = label),
      vjust = -0.15,
      hjust = -0.05,
      size = 2.6,
      colour = grey(0.3),
      fill = "white",
      border.colour = NA,
      label.padding = unit(0.05, "lines")
    ) +
    scale_x_continuous(
      labels = scales::percent,
      breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0, 0.05)),
      name = "Bioassay mortality"
    ) +
    scale_y_continuous(
      name = "Dual-AI /\npyrethroid-only"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(min(0.9, min(quantiles$lo95)), max(quantiles$hi95)),
      clip = "off"
    ) +
    axis_theme
  if (is.null(churcher)) {
    return(panel)
  }
  # Churcher et al.'s curve from where it enters the panel at its top: the
  # points above the top are dropped and replaced by the point where the curve
  # crosses it (linear between the last point above and the next)
  panel_top <- max(quantiles$hi95)
  stopifnot(!is.unsorted(rev(churcher$ratio)))
  above_top <- churcher$ratio > panel_top
  if (any(above_top)) {
    last_above <- max(which(above_top))
    top_k <- churcher$k[last_above] +
      (panel_top - churcher$ratio[last_above]) *
        (churcher$k[last_above + 1] - churcher$k[last_above]) /
        (churcher$ratio[last_above + 1] - churcher$ratio[last_above])
    churcher <- bind_rows(
      tibble(k = top_k, ratio = panel_top),
      churcher[-seq_len(last_above), c("k", "ratio")]
    )
  }
  panel +
    geom_line(data = churcher, aes(y = ratio), colour = grey(0.2), linetype = 2)
}
