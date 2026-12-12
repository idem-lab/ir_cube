# Figure of the variability between replicate bioassays within single
# pixel-years, against the 95% sampling intervals at 100 mosquitoes:
# beta-binomial at the type's overdispersion rho between bioassays of one
# study, and binomial (as if the mosquitoes were independent).
#
#   Rscript R/fig_bioassay_variability.R
#
# Reads rho from outputs/bioassay_rho_hierarchical.csv, so run after
# R/fig_illustrate_bioassay_variability.R, which fits it.
#
# The bioassays are all from one study, the WHO-coordinated multi-country
# study of the implications of insecticide resistance (IIR; Cook et al. 2018),
# whose cluster-level results and GPS coordinates IR Mapper holds. For each
# country we show the two pixel-years (5 km pixels) with at least three of its
# bioassays whose mean mortality is closest to 50%, the second at least 20 km
# from the first, so the panels show places with resistance. Dark grey
# horizontal lines give the (sample size weighted) mean of the bioassay
# mortality, the grey bands the 95% sampling intervals with this mean and 100
# mosquitoes at the type's rho, and the dashed lines the same intervals if the
# mosquitoes were independent (binomial).

source("R/packages.R")
source("R/functions.R")
source("R/bioassay_subset.R")

mask <- rast("data/clean/raster_mask.tif")
df <- subset_modelled_bioassays(
  readRDS("data/clean/all_gambiae_complex_data.RDS"), mask)
rho <- read.csv("outputs/bioassay_rho_hierarchical.csv")
rho <- setNames(rho$rho, rho$insecticide_type)

insecticides_plot_small <- c("Deltamethrin",
                             "Permethrin",
                             "Alpha-cypermethrin")

# the colours of these types in the full set of nine, ordered by class
insecticides_plot <- df %>%
  distinct(insecticide_type, insecticide_class) %>%
  arrange(desc(insecticide_class), insecticide_type) %>%
  pull(insecticide_type)
colour_types <- scales::hue_pal(direction = -1)(9)
colours_plot <- setNames(
  colour_types[match(insecticides_plot_small, insecticides_plot)],
  insecticides_plot_small)

# the IIR study's bioassays of the LLIN pyrethroids
iir <- df %>%
  filter(insecticide_type %in% insecticides_plot_small,
         database == "IR Mapper extracts",
         startsWith(citation, "Cook J, Tomlinson S, Kleinschmidt I"))

# its pixel-year-types with at least three bioassays, with their mean
# mortality and location
groups <- iir %>%
  group_by(country_name, cell, year, insecticide_type) %>%
  summarise(
    count = n(),
    mean_mortality = mean(mortality_adjusted),
    latitude = mean(latitude),
    longitude = mean(longitude),
    site = names(which.max(table(site))),
    .groups = "drop"
  ) %>%
  filter(count >= 3)

# for each country, the pixel-year whose mean mortality is closest to 50%,
# then the next closest in a pixel at least 20 km from it
min_km <- 20
km_apart <- function(lon, lat, lon_0, lat_0) {
  terra::distance(cbind(lon, lat), cbind(lon_0, lat_0), lonlat = TRUE,
                  pairwise = TRUE) / 1000
}
most_sampled <- groups %>%
  arrange(country_name, abs(mean_mortality - 50)) %>%
  group_by(country_name) %>%
  group_modify(function(x, key) {
    others <- x[-1, ] %>%
      filter(cell != x$cell[1],
             km_apart(longitude, latitude, x$longitude[1],
                      x$latitude[1]) >= min_km)
    bind_rows(x[1, ], head(others, 1))
  }) %>%
  ungroup()

# each panel is labelled by the town or district of its sites (the place names
# MTM and Vector Atlas give for records at the same coordinates), its country
# and its year, and by the insecticide only if they are not all the same one
places <- c(Banigb = "Ifangni", Idena = "K\u00e9tou", LAI = "Garoua",
            akiriamasi = "Teso", kamwala = "Karachuonyo",
            "site 124" = "Wad Medani")
place_of <- function(site) {
  unname(places[sapply(site, function(s) {
    which(startsWith(s, names(places)))[1]
  })])
}
one_type <- n_distinct(most_sampled$insecticide_type) == 1
most_sampled <- most_sampled %>%
  mutate(place = place_of(site)) %>%
  arrange(country_name, year) %>%
  mutate(
    label = sprintf("%s\n%s\n%i%s", place, country_name, year,
                    if (one_type) "" else paste0("\n", insecticide_type)),
    # the panels by country, then year
    label = factor(label, unique(label))
  )
stopifnot(!anyNA(most_sampled$place))

df_most_sampled <- most_sampled %>%
  select(cell, year, insecticide_type, label) %>%
  left_join(iir, by = c("cell", "year", "insecticide_type")) %>%
  mutate(
    Susceptibility = died / mosquito_number
  )

# the pooled mortality and its 95% sampling intervals at 100 mosquitoes
interval_labels <- c(betabinomial = "95% CI",
                     binomial = "95% CI if independent")
df_most_sampled_stats <- df_most_sampled %>%
  group_by(label, insecticide_type) %>%
  summarise(
    Susceptibility = sum(died) / sum(mosquito_number),
    .groups = "drop"
  ) %>%
  mutate(
    binom_lower_100 = qbinom(0.025, 100, Susceptibility) / 100,
    binom_upper_100 = qbinom(0.975, 100, Susceptibility) / 100,
    rho = rho[insecticide_type],
    alpha = Susceptibility * (1 / rho - 1),
    beta = alpha * (1 - Susceptibility) / Susceptibility,
    betabinom_lower_100 = qbbinom(0.025, 100, alpha, beta) / 100,
    betabinom_upper_100 = qbbinom(0.975, 100, alpha, beta) / 100
  )

# one fill scale for the band (in the legend) and the points' insecticide
# colours (not in it)
fill_values <- c(setNames(grey(0.9), interval_labels[["betabinomial"]]),
                 colours_plot)

set.seed(1)
df_most_sampled %>%
  # shuffle the x axes so the points don't overlap too much
  mutate(
    x_random = sample(seq(0.2, 1.8, length.out = n()))
  ) %>%
  ggplot(
    aes(
      xmin = 0,
      xmax = 2,
      group = label
    )
  ) +
  geom_rect(
    aes(
      ymax = betabinom_upper_100,
      ymin = betabinom_lower_100,
      fill = interval_labels[["betabinomial"]]
    ),
    data = df_most_sampled_stats
  ) +
  # the binomial interval as dashed lines, less prominent than the band
  geom_segment(
    aes(x = 0, xend = 2, y = binom_lower_100, yend = binom_lower_100,
        linetype = interval_labels[["binomial"]]),
    data = df_most_sampled_stats,
    colour = grey(0.4)
  ) +
  geom_segment(
    aes(x = 0, xend = 2, y = binom_upper_100, yend = binom_upper_100,
        linetype = interval_labels[["binomial"]]),
    data = df_most_sampled_stats,
    colour = grey(0.4)
  ) +
  geom_rect(
    aes(
      ymax = Susceptibility,
      ymin = Susceptibility
    ),
    data = df_most_sampled_stats,
    linewidth = 1,
    colour = grey(0.4)
  ) +
  geom_point(
    aes(
      y = Susceptibility,
      size = mosquito_number,
      x = x_random,
      fill = insecticide_type
    ),
    shape = 21,
    show.legend = c(fill = FALSE, size = TRUE)
  ) +
  facet_wrap(~label,
             nrow = 1,
             strip.position = "bottom") +
  scale_y_continuous(
    labels = scales::percent,
    limits = c(0, 1)
  ) +
  scale_x_continuous(
    limits = c(-0.5, 2.5)
  ) +
  scale_fill_manual(
    values = fill_values,
    breaks = interval_labels[["betabinomial"]],
    name = NULL
  ) +
  scale_linetype_manual(
    values = setNames("dashed", interval_labels[["binomial"]]),
    name = NULL
  ) +
  labs(x = NULL, y = "Bioassay mortality") +
  theme_minimal() +
  guides(
    fill = guide_legend(order = 1),
    linetype = guide_legend(order = 2),
    size = guide_legend(title = "No. tested", order = 3)
  ) +
  theme(
    axis.text.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

ggsave(
  "figures/bioassay_variability.png",
  bg = "white",
  scale = 0.9,
  width = 9,
  height = 6
)
