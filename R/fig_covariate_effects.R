# make a figure showing the fitted relationships between covariates and
# selection for each insecticide, and print the numbers behind it. Run in the
# greta 0.6 environment (doc/cv_run_plan.md, section 1), which start_greta()
# checks for:
#   R_LIBS=~/R/greta06-lib RETICULATE_PYTHON=.../greta06-env/bin/python \
#     Rscript R/fig_covariate_effects.R

# load packages and functions
# greta first, so python starts before terra and sf are attached
source("R/greta_setup.R")
start_greta()
source("R/packages.R")
source("R/functions.R")

# load the fitted model objects here, to set up predictions
load(file = "temporary/fitted_model.RData")

# get posterior means and standard deviations of these
set.seed(2003)
sims <- calculate(effect_type, values = draws, nsim = 1e4)

# the covariates' labels in the figures, from the design's column names: the
# population column carries its transform and trend, e.g. pop_enc:g_dom, and
# the crops their trend, e.g. rice:g_ag (selection_column_names())
covariate_label <- function(covariate) {
  case_when(
    str_detect(covariate, "^pop") ~ "Human population",
    covariate == "nets" ~ "LLIN use",
    covariate == "irs" ~ "IRS coverage",
    .default = str_to_sentence(str_remove(covariate, ":g_ag$"))
  )
}

# mark the LLIN pyrethroids with an asterisk, as in the maps
llin_pyrethroid_names <- c("Alpha-cypermethrin",
                           "Deltamethrin",
                           "Permethrin")
llin_pyrethroid_star <- function(insecticide) {
  paste0(insecticide,
         ifelse(insecticide %in% llin_pyrethroid_names, "*", ""))
}

# make into tibbles for plotting
mean_tibble <- sims$effect_type %>%
  apply(2:3, mean) %>%
  `colnames<-`(types) %>%
  as_tibble() %>%
  mutate(covariate = colnames(x_cell_years)) %>%
  pivot_longer(
    cols = -covariate,
    names_to = "insecticide",
    values_to = "mean"
  )

sd_tibble <- sims$effect_type %>%
  apply(2:3, sd) %>%
  `colnames<-`(types) %>%
  as_tibble() %>%
  mutate(covariate = colnames(x_cell_years)) %>%
  pivot_longer(
    cols = -covariate,
    names_to = "insecticide",
    values_to = "sd"
  )

# get the mean and sd of the scaled covariates in the data
data_sry <- x_cell_years %>%
  as_tibble() %>%
  pivot_longer(
    cols = everything(),
    names_to = "covariate",
    values_to = "value"
  ) %>%
  group_by(covariate) %>%
  summarise(
    data_mean = mean(value),
    data_sd = sd(value),
    .groups = "drop"
  )

stats <- mean_tibble %>%
  left_join(
    sd_tibble,
    by = c("covariate", "insecticide")
  ) %>%
  left_join(
    data_sry,
    by = "covariate"
  ) %>%
  mutate(
    mean_scaled = mean * data_mean,
    # the SD scales with the (positive) covariate mean
    sd_scaled = sd * data_mean,
    precision = 1 / sd ^ 2,
    precision_scaled = 1 / sd_scaled ^ 2,
    inv_coef_variation = mean / sd ^ 2,
    inv_coef_variation_scaled = mean_scaled / sd_scaled ^ 2
  ) %>%
  # rename some things for plotting
  mutate(covariate = covariate_label(covariate))

# order the covariates by the mean effect
covariate_order_scaled <- stats %>%
  group_by(covariate) %>%
  summarise(mean_scaled = mean(mean_scaled)) %>%
  arrange(mean_scaled) %>%
  pull(covariate)

stats <- stats %>%
  mutate(
    covariate = factor(covariate,
                       levels = covariate_order_scaled)
  )

# stats for combined effects
combined_stats <- stats %>%
  mutate(
    covariate_type = case_when(
      covariate %in% c("LLIN use", "IRS coverage") ~ "Vector control",
      covariate == "Human population" ~ "Human population",
      .default = "Agriculture"
    ),
    covariate_type = factor(covariate_type,
                            levels = c("Human population",
                                       "Agriculture",
                                       "Vector control")),
    .before = everything()
  ) %>%
  group_by(covariate_type, insecticide) %>%
  summarise(
    mean_scaled = sum(mean_scaled),
    .groups = "drop"
  )


overall_stats <- stats %>%
  group_by(insecticide) %>%
  summarise(
    mean_scaled = sum(mean_scaled),
    .groups = "drop"
  ) %>%
  mutate(
    covariate = "Overall"
  )

# plot the overall selection pressure
overall_stats_effect_grid <- overall_stats %>%
  rename(
    `Average\nselection\npressure` = mean_scaled
  ) %>%
  ggplot(
    aes(
      x = insecticide,
      y = covariate,
      fill = `Average\nselection\npressure`,
    )
  ) +
  geom_tile(
    colour = grey(0.5)
  ) +
  scale_fill_gradient(
    low = "white",
    high = "red"
  ) +
  scale_x_discrete(
    position = "top",
    labels = llin_pyrethroid_star
  ) +
  scale_alpha_continuous(
    range = c(0.2, 1)
  ) +
  theme_minimal() +
  xlab("") +
  ylab("") +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 0,
      vjust = 0)
  )

# combine the different types of covariates
combined_effect_grid <- combined_stats %>%
  rename(
    `Average\nselection\npressure` = mean_scaled
  ) %>%
  ggplot(
    aes(
      x = insecticide,
      y = covariate_type,
      fill = `Average\nselection\npressure`,
    )
  ) +
  geom_tile(
    colour = grey(0.5)
  ) +
  scale_fill_gradient(
    low = "white",
    high = "red"
  ) +
  scale_x_discrete(
    position = "top"
  ) +
  scale_alpha_continuous(
    range = c(0.2, 1)
  ) +
  theme_minimal() +
  xlab("") +
  ylab("") +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 0,
      vjust = 0)
  )

effect_grid <- stats %>%
  rename(
    `Average\nselection\npressure` = mean_scaled
  ) %>%
  ggplot(
    aes(
      x = insecticide,
      y = covariate,
      fill = `Average\nselection\npressure`
    )
  ) +
  geom_tile(
    colour = grey(0.5)
  ) +
  scale_fill_gradient(
    low = "white",
    high = "red"
  ) +
  scale_x_discrete(
    position = "top"
  ) +
  scale_alpha_continuous(
    range = c(0.2, 1)
  ) +
  theme_minimal() +
  xlab("") +
  ylab("") +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 0,
      vjust = 0)
  )

# The average contribution of each covariate to the selection coefficient for
# resistance to each insecticide. Computed as the posteiror mean of the partial
# selection coefficient, multiplied by the mean over the dataset of the
# indicator variable for the covariate. This captures both the relative strength
# of the covariate in selecting for resistance, and its prevalence.


# do the same on the coefficients themselves
regression_grid <- stats %>%
  rename(
    `Effect\nsize` = mean
  ) %>%
  ggplot(
    aes(
      x = insecticide,
      y = covariate,
      fill = `Effect\nsize`
    )
  ) +
  geom_tile(
    colour = grey(0.5)
  ) +
  scale_fill_gradient(
    low = grey(0.985),
    high = "red",
    transform = "sqrt",
    limits = c(0, max(stats$mean)),
    labels = scales::label_number(drop0trailing = TRUE)
  ) +
  scale_x_discrete(
    position = "top",
    labels = llin_pyrethroid_star
  ) +
  scale_y_discrete(
    expand = expansion(0)
  ) +
  theme_minimal() +
  labs(x = NULL, y = NULL) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 0,
      vjust = 0),
    panel.grid = element_blank()
  )

# plot the combined and specific selection pressures, with the colour on a
# square-root scale from off-white (so tiles with no pressure still show
# against the background) to red; two versions: every covariate (for the
# supplement), and a compact one (for the main text, below)
max_pressure <- max(c(overall_stats$mean_scaled,
                      combined_stats$mean_scaled,
                      stats$mean_scaled))
fill_scale <- scale_fill_gradient(low = grey(0.985),
                                  high = "red",
                                  transform = "sqrt",
                                  limits = c(0, max_pressure),
                                  breaks = c(0.001, 0.01, 0.05, 0.1),
                                  labels = scales::label_number(drop0trailing = TRUE))

# suppress some plot elements in each, drop the empty axis titles and the
# padding around the tiles so each panel's height is its number of rows, and
# show one legend for the whole figure
make_loadings_figure <- function(effect_grid) {
  rows <- c(1,
            nlevels(combined_stats$covariate_type),
            nlevels(effect_grid$data$covariate))
  (overall_stats_effect_grid +
     fill_scale) +
    (combined_effect_grid +
       fill_scale +
       theme(axis.text.x = element_blank())) +
    (effect_grid +
       fill_scale +
       theme(axis.text.x = element_blank())) +
    plot_layout(nrow = 3, heights = rows, guides = "collect") &
    scale_y_discrete(expand = expansion(0)) &
    labs(x = NULL, y = NULL) &
    theme(plot.margin = margin(4, 5.5, 4, 5.5),
          panel.grid = element_blank())
}

loadings_figure <- make_loadings_figure(effect_grid)

ggsave(
  "figures/covariate_loadings.png",
  loadings_figure,
  bg = "white",
  scale = 0.8,
  width = 8,
  height = 6.4
)

crops <- setdiff(levels(stats$covariate),
                 c("LLIN use", "IRS coverage", "Human population"))
# a compact version: the crops other than cereal crops and cotton averaged
# (not summed: panel B has the sum over all crops) into one row, "Other
# crops", which also takes in the model's own "Other crops" covariate
averaged_crops <- setdiff(crops, c("Cereal crops", "Cotton"))
averaged_stats <- stats %>%
  mutate(covariate = as.character(covariate),
         covariate = if_else(covariate %in% averaged_crops,
                             "Other crops",
                             covariate)) %>%
  group_by(covariate, insecticide) %>%
  summarise(mean_scaled = mean(mean_scaled), .groups = "drop")
averaged_order <- averaged_stats %>%
  group_by(covariate) %>%
  summarise(mean_scaled = mean(mean_scaled)) %>%
  arrange(mean_scaled) %>%
  pull(covariate)
averaged_stats <- averaged_stats %>%
  mutate(covariate = factor(covariate, levels = averaged_order))
cat("\ncrops averaged into Other crops:", averaged_crops, "\n")

averaged_effect_grid <- effect_grid +
  rename(averaged_stats, `Average\nselection\npressure` = mean_scaled)
averaged_figure <- make_loadings_figure(averaged_effect_grid)
ggsave(
  "figures/covariate_loadings_averaged_crops.png",
  averaged_figure,
  bg = "white",
  scale = 0.8,
  width = 8,
  height = 4.3 + 0.26 * (nlevels(averaged_stats$covariate) - 5)
)

ggsave(
  "figures/covariate_loadings_effect_size.png",
  regression_grid,
  bg = "white",
  scale = 0.8,
  width = 8,
  height = 6
)  


# the numbers behind the two figures, with 95% intervals over the posterior
# draws: each covariate's average contribution to the selection pressure on
# each insecticide (covariate_loadings.png: the effect times the covariate's
# mean over the bioassay pixels' cell-years, x_cell_years), as a % of the
# insecticide's total over covariates; and each covariate's effect at its
# highest value over the same cell-years (covariate_loadings_effect_size.png
# shows the effect per unit of the covariate): the selection coefficient s it
# alone gives there, the resistant phenotype's relative fitness being 1 + s
# per year (R/dynamical_model.R, reversion_kappa())
options(width = 200)
effect_draws <- sims$effect_type
dimnames(effect_draws) <- list(NULL, colnames(x_cell_years), types)
contribution <- sweep(effect_draws, 2, colMeans(x_cell_years), "*")
total <- apply(contribution, c(1, 3), sum)
percent_of_total <- 100 * contribution /
  aperm(array(total, dim(contribution)[c(1, 3, 2)]), c(1, 3, 2))
at_highest <- sweep(effect_draws, 2, apply(x_cell_years, 2, max), "*")
posterior_summary <- function(draws, name) {
  as_tibble(as.table(apply(draws, 2:3, mean)), .name_repair = "minimal") %>%
    setNames(c("covariate", "insecticide", "mean")) %>%
    mutate(lower = as.vector(apply(draws, 2:3, quantile, 0.025)),
           upper = as.vector(apply(draws, 2:3, quantile, 0.975))) %>%
    rename_with(~ paste(name, .x, sep = "_"), c(mean, lower, upper))
}
drivers <- posterior_summary(percent_of_total, "percent_of_selection") %>%
  left_join(posterior_summary(at_highest, "effect_at_highest"),
            by = c("covariate", "insecticide")) %>%
  mutate(covariate = covariate_label(covariate)) %>%
  arrange(insecticide, covariate)
dir.create("outputs/paper_statistics", showWarnings = FALSE)
write.csv(drivers, "outputs/paper_statistics/drivers.csv", row.names = FALSE)
with_interval <- function(prefix) {
  sprintf("%.3g [%.3g, %.3g]", drivers[[paste0(prefix, "_mean")]],
          drivers[[paste0(prefix, "_lower")]],
          drivers[[paste0(prefix, "_upper")]])
}
cat("\ndrivers: each covariate's average contribution to selection, as a % of",
    "the insecticide's total, and its effect at its highest value (the",
    "selection coefficient per year; posterior mean [95% interval])\n")
print(data.frame(covariate = drivers$covariate,
                 insecticide = drivers$insecticide,
                 percent_of_selection = with_interval("percent_of_selection"),
                 effect_at_highest = with_interval("effect_at_highest")),
      row.names = FALSE, right = FALSE)

