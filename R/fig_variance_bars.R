# The bar encoding shared by the cross-validation skill figures (#36).
#
# Every bar has the same stack, from the bottom:
#
#   colour   the score: the share of the target predicted. Solid to the lower
#            bound of its 95% interval, translucent to the upper, with a rule
#            at the estimate. Where the lower bound is below zero (change
#            scores only), only the translucent interval and the rule are
#            drawn, so no solid stub reads as the estimate
#   grey     the remainder up to the ceiling: population mortality, or its
#            change, not predicted
#   dotted   the ceiling: the score of a perfect prediction of population
#            mortality, short of 100 by the target's own bioassay noise
#   white    the bioassay noise, above the ceiling: cannot be predicted
#
# Reading the interval as a translucent extension of the bar rather than as an
# error bar keeps the quantities on one additive scale, so the grey is always
# the shortfall.
#
# Sourcing this file defines the colours, skill_bar_layers(), region_key()
# and base_theme; it draws nothing on its own.
suppressMessages({
  library(dplyr)
  library(ggplot2)
})

# The bioassay-based bars take one green hue (OKLCH h = 150) at two
# saturations, lighter for the nearest bioassay, further away. The models keep the colours of the
# earlier figures: blue for the dynamical model, magenta for the two-stage
# model.
bar_colours <- c(
  local = "#137738",
  nearest = "#B6DDBD",
  dynamical = "#2166AC",
  two_stage = "#C51B7D")
bar_labels <- c(local = "Local\nbioassay", nearest = "Nearest\nbioassay",
                dynamical = "Mechanistic\nonly", two_stage = "Full\nmodel")

noise_fill <- "#F7F7F7"
remainder_fill <- "#DEDEDE"
outline_colour <- grey(0.7)
ceiling_colour <- grey(0.25)
interval_alpha <- 0.45

# The rule at the estimate: white on every bar but the lightest
# (light_bars), where it would vanish
light_bars <- "nearest"
rule_colour <- function(bar) {
  ifelse(bar %in% light_bars, bar_colours[["local"]], "white")
}

# One bar per row of `data`: position, bar (a name of bar_colours), estimate,
# lower, upper and ceiling
skill_bar_layers <- function(data, width = 0.8) {

  data <- data %>%
    mutate(xmin = position - width / 2, xmax = position + width / 2,
           solid_top = pmax(lower, 0),
           rule = rule_colour(bar))

  list(
    # the noise, above the ceiling
    geom_rect(data = data,
              aes(xmin = xmin, xmax = xmax, ymin = ceiling, ymax = 100),
              fill = noise_fill, colour = NA),
    # the remainder up to the ceiling
    geom_rect(data = data,
              aes(xmin = xmin, xmax = xmax,
                  ymin = pmin(pmax(upper, 0), ceiling), ymax = ceiling),
              fill = remainder_fill, colour = NA),
    # the score: its interval translucent, solid to its nearer bound
    geom_rect(data = data,
              aes(xmin = xmin, xmax = xmax, ymin = lower, ymax = upper,
                  fill = bar),
              alpha = interval_alpha, colour = NA),
    geom_rect(data = data,
              aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = solid_top,
                  fill = bar),
              colour = NA),
    geom_segment(data = data,
                 aes(x = xmin, xend = xmax, y = estimate, yend = estimate,
                     colour = rule),
                 linewidth = 0.7),
    # the ceiling
    geom_segment(data = data,
                 aes(x = xmin, xend = xmax, y = ceiling, yend = ceiling),
                 colour = ceiling_colour, linetype = "dotted",
                 linewidth = 0.45),
    # the outline last, over the full extent of the bar
    geom_rect(data = data,
              aes(xmin = xmin, xmax = xmax, ymin = pmin(lower, 0),
                  ymax = 100),
              fill = NA, colour = outline_colour, linewidth = 0.3),
    scale_fill_manual(values = bar_colours, guide = "none"),
    scale_colour_identity()
  )
}

# The three parts of a bar labelled directly, as in the figure of f5dc188: a
# vertical line beside each part of a reference bar (one row of the bars'
# data, with its facet column), offset `x` to its right, with its label beside
# the line. The rest of the encoding (the interval, the ceiling's dotted line)
# is left to the caption. Draw with clipping off, as the labels run past the
# panel
region_key <- function(reference, x, label_gap = 0.12, label_size = 3.9,
                       gap = 1.6) {
  regions <- tibble(
    from = c(0, reference$estimate + gap, reference$ceiling + gap),
    to = c(reference$estimate - gap, reference$ceiling - gap, 100),
    label = c("Explained variance", "Unexplained variance", "Bioassay noise"),
    colour = c(bar_colours[[reference$bar]], grey(0.45), grey(0.62))) %>%
    bind_cols(select(reference, -any_of(c("from", "to", "label",
                                          "colour"))) %>%
                select(where(is.factor)) %>%
                slice(rep(1, 3)))
  list(
    geom_segment(data = regions,
                 aes(x = x, xend = x, y = from, yend = to,
                     colour = colour),
                 linewidth = 0.9, inherit.aes = FALSE),
    # the labels in one dark grey, the lines carrying the parts' colours
    geom_text(data = regions,
              aes(x = x + label_gap, y = (from + to) / 2, label = label),
              colour = grey(0.2), hjust = 0, size = label_size,
              inherit.aes = FALSE)
  )
}

base_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = grey(0.93)),
        axis.text.x = element_text(size = 7.8),
        legend.position = "none",
        strip.text = element_text(face = "bold", hjust = 0, size = 10,
                                  margin = margin(b = 4, l = 0)),
        plot.margin = margin(4, 6, 4, 6))
