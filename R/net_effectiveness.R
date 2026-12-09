# The break-even effectiveness and susceptibility at which pyrethroid-only and
# dual-AI nets give the same effective coverage for the same budget, and the
# maps' classes of the more cost-effective net (#75). Used by
# R/fig_ento_epi_impact.R, R/cost_effective_maps.R, R/net_sim_emulator.R curves,
# R/net_sim_emulator.R ratio_panel, R/fig_epi_impact_supplement.R tornado and
# R/fig_epi_impact_supplement.R sensitivity_maps; needs the tidyverse
# (R/packages.R) and clamp() (R/hut_model_functions.R)

# The break-even effectiveness of a pyrethroid-only net (#75). For a fixed
# budget, a net of price P with delivery cost D (the cost of delivering a net,
# without the net itself) buys budget / (P + D) nets. A pyrethroid-only net of
# relative effectiveness e then gives more effective coverage than a dual-AI net
# of relative effectiveness e_d where e / (P_pyr + D) > e_d / (P_dual + D), that
# is where
#   e > e*(D) e_d,  e*(D) = (P_pyr + D) / (P_dual + D),
# both relative to a pyrethroid-only net against susceptible mosquitoes; e_d
# varies with susceptibility k, so the break-even does too. This assumes a fixed
# budget, the same delivery cost for every net type, and effective coverage as
# the outcome
break_even_effectiveness <- function(
  delivery,
  price_pyrethroid,
  price_dual_ai
) {
  (price_pyrethroid + delivery) / (price_dual_ai + delivery)
}

# net prices, with their sources
net_costs <- read_csv("data/raw/costs/net_costs.csv", show_col_types = FALSE)
cost_value <- function(quantity, item) {
  value <- net_costs$value[
    net_costs$quantity == quantity &
      net_costs$item == item
  ]
  stopifnot(length(value) == 1)
  value
}

# The delivery cost D per net in a mass campaign: all its costs except the nets,
# per net delivered (USD). Central: US$2.00, a round indicative value, PMI's
# planning figure ("about $2.00" for free-standing distributions of more than 5
# million nets; US President's Malaria Initiative, FY 2020 Technical Guidance),
# from the systematic review of Wisniewski et al. 2020 (Acta Tropica
# 202:105229), whose median financial cost of mass campaigns is US$2.01 per net
# (2016 USD). Sensitivity: low, US$1.00, the measured costs of recent large
# campaigns (Nigeria, Eigbiremolen et al. 2026, Malaria Journal;
# Mozambique and Nigeria, the New Nets Project's final report, PATH 2023);
# high, US$3.50, the measured cost of a campaign in a high-cost setting, Kasai
# Occidental, DR Congo (Ntuku et al. 2017, Malaria Journal 16:22;
# US$2.50-2.53 per net in 2016 USD, Wisniewski et al. 2020, appendix B)
delivery_costs <- c(low = 1.00, central = 2.00, high = 3.50)
delivery <- delivery_costs[["central"]]
net_break_even <- function(delivery) {
  break_even_effectiveness(
    delivery = delivery,
    price_pyrethroid = cost_value("net_price", "pyrethroid_only"),
    price_dual_ai = cost_value("net_price", "dual_ai")
  )
}
break_even <- net_break_even(delivery)

# The break-even susceptibility k*: the bioassay mortality above which
# pyrethroid-only nets are more cost-effective, where the difference between
# their effectiveness and the break-even (both linear between the points at
# `susceptibility`) last turns non-negative: 0 where pyrethroid-only nets are
# more cost-effective at any k, 1 where dual-AI nets are at every k below 1
break_even_susceptibility <- function(susceptibility, difference) {
  # the last point below the break-even; the crossing is linear between it and
  # the next point
  below <- which(difference < 0)
  if (length(below) == 0) {
    return(0)
  }
  last_below <- max(below)
  if (last_below == length(difference)) {
    return(1)
  }
  susceptibility[last_below] +
    diff(susceptibility[last_below + 0:1]) *
      -difference[last_below] /
      diff(difference[last_below + 0:1])
}

# The maps' classes of the more cost-effective net in a cell, from the posterior
# probability p that pyrethroid-only nets are: pyrethroid-only where p is at
# least `confidence`, or else at least `probable`; dual-AI likewise where 1 - p
# is; uncertain between (1 to 5, in the order of class_names)
confidence <- 0.9
probable <- 0.75
class_names <- c(
  "pyrethroid",
  "pyrethroid_probable",
  "uncertain",
  "dual_ai_probable",
  "dual_ai"
)
cost_effective_class <- function(p) {
  case_when(
    p >= confidence ~ 1,
    p >= probable ~ 2,
    1 - p >= confidence ~ 5,
    1 - p >= probable ~ 4,
    .default = 3
  )
}

# the classes' colours: those of Fig. 5's pyrethroid-only (blue) and dual-AI
# (maroon) nets where they are more cost-effective at probability 0.9; lighter
# at 0.75: the maroon halfway to white, the blue (already light) less, at L* 78
# rather than 70, so that both stand out alike from the uncertain class, a
# colour halfway between them lightened three quarters of the way to white
pyrethroid_colour <- "#56B1F7"
dual_ai_colour <- "#AE017E"
class_colours <- c(
  pyrethroid = pyrethroid_colour,
  pyrethroid_probable = "#98C5F4",
  uncertain = colorRampPalette(
    c(colorRampPalette(c(pyrethroid_colour, dual_ai_colour))(3)[2], "white")
  )(5)[4],
  dual_ai_probable = colorRampPalette(c(dual_ai_colour, "white"))(3)[2],
  dual_ai = dual_ai_colour
)

# the fraction of each interval between two points of k where a difference
# between effectiveness and break-even, linear across it from e0 to e1, is above
# e_star
above_share <- function(e0, e1, e_star) {
  fraction <- (pmax(e0, e1) - e_star) / abs(e1 - e0)
  fraction[e0 == e1] <- (e0 > e_star)[e0 == e1]
  clamp(fraction, c(0, 1))
}
