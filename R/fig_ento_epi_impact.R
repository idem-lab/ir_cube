# Fig. 5 (#75): where pyrethroid-only or dual-AI nets are more cost-effective
# across Africa, from the IR cube's susceptibility and the effectiveness curves
# of our transmission simulations (R/net_sim_*.R). Methods and
# captions: the supplement notes (not in git). Two figures:
#   figures/epi_impact.png         Fig. 5: A effective coverage, B the ratio
#                                  of dual-AI to pyrethroid-only effectiveness,
#                                  C effectiveness over time, D the marginal
#                                  map, over the hut-model posterior
#   figures/epi_impact/epi_impact_pinned.png  the supplement's: the maps with
#                                  the hut model pinned at the 2.5th (A) and
#                                  97.5th (B) percentiles of the break-even
#                                  difference
# The numbers for the text are printed after the panels' data, and written to
# outputs/epi_impact/ (fig5_panel_a.csv, fig5_panel_c.csv,
# fig5_net_use_2024.csv, fig5_delivery_cost.csv; not committed); the fraction
# of the population at risk in each of the maps' classes is written to
# temporary/hut_model/fig5/class_shares.csv, for the tornado, with a copy in
# outputs/epi_impact/.


# load packages and functions
source("R/packages.R")
source("R/functions.R")
source("R/model_covariates.R")
source("R/bioassay_subset.R")
source("R/two_stage_predictions.R")
source("R/figure_cache.R")
# the break-even (net prices and delivery costs)
source("R/net_effectiveness.R")
# the maps of the more cost-effective net
source("R/cost_effective_maps.R")
# the panels' axes and the ratio panel (B)
source("R/ratio_panel.R")
# the outputs of the hut-model analysis (temporary/hut_model): the effectiveness curves
source("R/hut_model_functions.R")
fig5_dir <- file.path(HUT_TMP, "fig5")

# The panels' data are cached in temporary/fig_ento_epi_impact*.rds
# (R/figure_cache.R), so changes to the plots alone rerun in seconds

# years to plot for
years_plot <- 2000:2030


# The two-stage posterior of llin_effective susceptibility k as the panels
# weight it. The draws are those `map` of R/two_stage_maps.R summarises: 1000
# paired draws of each LLIN pyrethroid's two-stage model
# (R/two_stage_predictions.R), at every cell with a population at risk in any
# year or within the limits of transmission. They are combined with the
# llin_effective weights (llin_weights) as perfectly correlated, as the
# published llin_effective SD map takes them (R/two_stage_maps.R): at each
# cell and year, draw for draw, the weighted sum of the pyrethroids' draws
# sorted (comonotone), put in the order of the weighted sum of their draws as
# drawn, so that each draw keeps that sum's pattern across cells and years.
# Sorting keeps each cell's posterior mean.
#
# Any effectiveness curve e(k) that is linear between the knots k = 0, 0.01,
# ..., 1 is a weighted sum of the hat functions at the knots, with weights
# e(knot), so its sums over cells are those of the hat functions, weighted by
# e(knot) (curve_draws()). Each cell is in the band of its PfPR in 2000
# between prevalence_breaks, for the curves of the band's prevalence level.
# For each draw, band and year, the sums over the band's cells of the hat
# functions of k, weighted:
#   basis_2000  by the population at risk in 2000, for the mean effectiveness
#               (panel C)
#   basis_use   by pyrethroid-only net use times the year's population at
#               risk weights, for their effective coverage (panel A);
#               use_weight the sum of these weights
#   basis_use_pbo, basis_use_dual_ai (and use_weight_pbo,
#               use_weight_dual_ai)  likewise for PBO and dual-AI net use
# and for each cell, its population at risk in 2025, its band, and from its
# 2025 susceptibility: the posterior means of the hat functions at k = 0,
# 0.2, ..., 1, for the mean of any curve linear between them; and the number
# of its draws at or below each knot (below, cells x knots), for its posterior
# probability of exceeding any break-even susceptibility k* (the maps;
# cost_effective_class()), or a mixture of them, by interpolation. So a change
# in the effectiveness curves or in k* needs no rerun, except for the
# allocation: each cell's net type at each delivery cost of allocation$costs
# (allocate(), from the posterior-mean curves of the break-even difference),
# and the sums in 2025 of the hat functions weighted by allocation_weights(),
# for the allocation numbers (allocation_summary()). The cells are processed
# in chunks of chunk_size cells, each holding all the draws of its cells; the
# results do not depend on it
compute_epi_draws <- function(years_plot, net_type_files, llin_weights,
                              prevalence_breaks, allocation,
                              chunk_size = 1250) {
  terraOptions(todisk = TRUE)
  baseline_year <- 1995
  years_all <- baseline_year:max(years_plot)
  year_index <- match(years_plot, years_all)
  index_2025 <- match(2025, years_plot)

  # the cells, and their weights: population at risk (population times PfPR in
  # 2000), at the cells with a susceptibility map
  ir <- rast(ir_map_files("llin_effective", years_plot))
  names(ir) <- years_plot
  pr2000 <- rast("data/clean/pfpr_2000.tif")
  pop_all <- c(rast("data/clean/pop_cube.tif"),
               rast("data/clean/pop_cube_future.tif"))
  names(pop_all) <- str_remove(names(pop_all), "^pop_")
  population_at_risk <- terra::mask(pop_all[[as.character(years_plot)]] *
                                      pr2000, ir)
  nets_by_type <- lapply(net_type_files, function(file) {
    nets <- rast(file)
    names(nets) <- str_remove(names(nets), "^nets_")
    post_pad_cube(nets, max(years_plot))[[as.character(years_plot)]]
  })
  selected <- terra::app(population_at_risk, sum, na.rm = TRUE) > 0 |
    !is.na(rast("data/clean/pfpr_water_mask.tif"))
  selected <- terra::mask(selected, ir[["2025"]])
  cells <- which(terra::values(selected, mat = FALSE) == 1)
  country <- as.character(terra::extract(
    rast("data/clean/country_raster.tif"), cells)$country_name)
  cells <- cells[!is.na(country)]
  country <- country[!is.na(country)]
  at_cells_na <- function(x) as.matrix(terra::extract(x, cells))
  at_cells <- function(x) {
    values <- at_cells_na(x)
    values[is.na(values)] <- 0
    values
  }
  people <- at_cells(population_at_risk)
  stopifnot(isTRUE(all.equal(
    colSums(people),
    global(population_at_risk, "sum", na.rm = TRUE)$sum,
    check.attributes = FALSE)))
  weight_2000 <- people[, "2000"] / sum(people[, "2000"])
  # net use weights by type: cells x years each
  weight_people <- sweep(people, 2, colSums(people), "/")
  weight_use <- lapply(nets_by_type, function(nets) {
    weight_people * at_cells(nets)
  })
  people_2025 <- people[, "2025"]
  map_2025 <- at_cells(ir[["2025"]])[, 1]
  band <- findInterval(at_cells(pr2000)[, 1], prevalence_breaks) + 1
  n_bands <- length(prevalence_breaks) + 1
  # for the allocation (allocation_weights()): each cell's region, population
  # in 2025 within the limits of transmission, and its share of the coverage
  # gap, the population at risk times the use short of the cap, over all cells'
  regions <- country_region_lookup()
  east <- regions$region[match(country, regions$country_name)] %in%
    c("Eastern Africa", "Southern Africa") | country %in% "Sudan"
  in_limits <- !is.na(at_cells_na(rast("data/clean/pfpr_water_mask.tif"))[, 1])
  population_2025 <- at_cells(pop_all[["2025"]])[, 1] * in_limits
  use_2025 <- at_cells(rast(allocation$use_file)[["nets_2025"]])[, 1]
  gap <- people_2025 * in_limits * pmax(allocation$cap - use_2025, 0)
  gap_share <- gap / sum(gap)
  rm(people, weight_people, population_at_risk, nets_by_type, selected, ir,
     pop_all, pr2000)

  # the draws of each pyrethroid (the map's: same draws, batches and seeds)
  data <- modelled_bioassays(baseline_year)$df
  setups <- lapply(names(llin_weights), function(type) {
    setup <- two_stage_setup(type, years = years_all, data = data,
                             n_draws = 1000, batch_size = 100,
                             baseline_year = baseline_year)
    # of the fit, the draws need only the meshes and t0 (project_cells(),
    # without noise): the rest, mostly the Hessian's factor, is 0.85 GB a type
    setup$fit <- setup$fit[c("t0", "mesh", "mesh_xi")]
    message(format(Sys.time(), "%H:%M:%S"), " set up ", type)
    setup
  })
  rm(data)
  stopifnot(length(unique(lapply(setups, `[[`, "design"))) == 1,
            length(unique(lapply(setups, `[[`, "batches"))) == 1)
  n_draws <- setups[[1]]$n_draws

  # the columns of x, each sorted; and x with each column's values replaced by
  # those of `sorted`, rank for rank
  column_sort <- function(x) {
    matrix(x[order(col(x), x, method = "radix")], nrow(x))
  }
  by_rank <- function(x, sorted) {
    x[order(col(x), x, method = "radix")] <- sorted
    x
  }

  # the posterior means of the hat functions at k = 0, 0.2, ..., 1 of each
  # cell's 2025 susceptibility, from its draws (draws x cells)
  cell_summary <- function(k_2025) {
    out <- cell_basis(k_2025)
    colnames(out) <- paste0("basis_", seq(0, 100, by = 20))
    out
  }

  # each k (draws x cells) split between its two neighbouring knots, in
  # proportion to its closeness: the knot below (0 to n_knots - 2) and the
  # share of the knot above
  n_knots <- 101
  split_knots <- function(k, n_knots) {
    position <- k * (n_knots - 1)
    lower <- pmin(floor(position), n_knots - 2)
    list(lower = lower, upper_share = position - lower)
  }
  # the sums over each band's cells of the hat functions at the knots, draws
  # x knots x bands x columns of weights (cells x 4), from the cells' bands
  basis_sums <- function(k, weights, band) {
    knots <- split_knots(k, n_knots)
    lower <- knots$lower + n_knots * (band[col(k)] - 1)
    group <- as.integer(c(row(k) + n_draws * lower,
                          row(k) + n_draws * (lower + 1)))
    sums <- rowsum(c(1 - knots$upper_share, knots$upper_share) *
                     weights[c(col(k), col(k)), , drop = FALSE],
                   group, reorder = FALSE)
    out <- matrix(0, n_draws * n_knots * n_bands, ncol(weights))
    out[as.integer(rownames(sums)), ] <- sums
    array(out, c(n_draws, n_knots, n_bands, ncol(weights)))
  }
  # the number of draws at or below each knot (cells x knots)
  knots <- seq(0, 1, length.out = n_knots)
  cell_below <- function(sorted_2025) {
    below <- matrix(vapply(knots, function(knot) colSums(sorted_2025 <= knot),
                           numeric(ncol(sorted_2025))),
                    ncol = n_knots)
    storage.mode(below) <- "integer"
    below
  }
  # the posterior means of the hat functions at k = 0, 0.2, ..., 1 (cells x 6,
  # a matrix also for one cell)
  cell_basis <- function(k) {
    knots <- split_knots(k, 6)
    matrix(sapply(0:5, function(knot) {
      colMeans((knots$lower == knot) * (1 - knots$upper_share) +
                 (knots$lower == knot - 1) * knots$upper_share)
    }), ncol = 6)
  }

  # The allocation (#75 follow-up): each cell's net type, pyrethroid-only
  # (TRUE) where the posterior mean, over its 2025 susceptibility k (draws x
  # cells) and the hut-model draws, of the break-even difference e - e*(D) e_d
  # is positive: more effective coverage per dollar. difference: knots x
  # (bands of the East, then of West and Central), the strata averaged
  allocate <- function(k, difference, rows) {
    knots_k <- split_knots(k, n_knots)
    lower <- as.vector(knots_k$lower)
    curve <- (band[rows] + n_bands * !east[rows])[as.vector(col(k))]
    at_k <- difference[cbind(lower + 1, curve)] *
      (1 - as.vector(knots_k$upper_share)) +
      difference[cbind(lower + 2, curve)] * as.vector(knots_k$upper_share)
    colMeans(matrix(at_k, nrow(k))) > 0
  }
  # the weights of one delivery cost's sums (cells x 6): population in the
  # cells given pyrethroid-only nets, for the cases at fixed coverage
  # (switch_<region>); and the people given nets per dollar of savings spent
  # on the coverage gap, by the net type of the cell (gap_pyr_<region>,
  # gap_dual_<region>)
  allocation_columns <- c("switch_east", "switch_west", "gap_pyr_east",
                          "gap_pyr_west", "gap_dual_east", "gap_dual_west")
  allocation_weights <- function(pyr, rows, prices) {
    east_rows <- east[rows]
    west_rows <- !east_rows
    dual <- !pyr
    per_dollar <- gap_share[rows] * allocation$people_per_net
    weights <- cbind(
      switch_east = population_2025[rows] * pyr * east_rows,
      switch_west = population_2025[rows] * pyr * west_rows,
      gap_pyr_east = per_dollar * pyr * east_rows / prices[["pyrethroid"]],
      gap_pyr_west = per_dollar * pyr * west_rows / prices[["pyrethroid"]],
      gap_dual_east = per_dollar * dual * east_rows / prices[["dual_ai"]],
      gap_dual_west = per_dollar * dual * west_rows / prices[["dual_ai"]]
    )
    stopifnot(identical(colnames(weights), allocation_columns))
    weights
  }

  # the sums of a group of cells (rows of the cells above): the draws of all
  # their cells and years, a chunk of cells at a time, then weighted and summed
  group_sums <- function(group) {
    group_cells <- two_stage_cells(setups[[1]], cells[group], country[group])
    chunks <- split(seq_along(group), ceiling(seq_along(group) / chunk_size))
    empty <- array(0, c(n_draws, n_knots, n_bands, length(years_plot)))
    sums <- list(basis_2000 = empty, basis_use = empty, basis_use_pbo = empty,
                 basis_use_dual_ai = empty)
    allocation_sums <- lapply(allocation$costs, function(cost) {
      array(0, c(n_draws, n_knots, n_bands, 6))
    })
    allocated <- vector("list", length(chunks))
    stats <- vector("list", length(chunks))
    below <- vector("list", length(chunks))
    for (i in seq_along(chunks)) {
      rows <- group[chunks[[i]]]
      chunk <- two_stage_chunk(setups[[1]], group_cells, chunks[[i]])
      # k as drawn, and the weighted sum of the sorted draws
      k <- array(0, c(n_draws, length(rows), length(years_plot)))
      k_sorted <- k
      for (t in seq_along(setups)) {
        k_t <- array(0, dim(k))
        start <- 0
        for (b in seq_along(setups[[t]]$batches)) {
          index <- start + seq_along(setups[[t]]$batches[[b]])
          logit <- two_stage_logit_batch(setups[[t]], b, chunk)$two_stage
          for (j in seq_along(years_plot)) {
            k_t[index, , j] <- plogis(logit[[year_index[j]]])
          }
          start <- max(index)
        }
        k <- k + llin_weights[[t]] * k_t
        for (j in seq_along(years_plot)) {
          k_sorted[, , j] <- k_sorted[, , j] + llin_weights[[t]] *
            column_sort(matrix(k_t[, , j], n_draws))
        }
        rm(k_t)
      }
      for (j in seq_along(years_plot)) {
        k[, , j] <- by_rank(matrix(k[, , j], n_draws),
                            matrix(k_sorted[, , j], n_draws))
      }
      stats[[i]] <- cbind(cell = cells[rows], people_2025 = people_2025[rows],
                          band = band[rows],
                          cell_summary(matrix(k_sorted[, , index_2025],
                                              n_draws)))
      below[[i]] <- cell_below(matrix(k_sorted[, , index_2025], n_draws))
      rm(k_sorted)
      # check: these are the map's draws (their means)
      stopifnot(max(abs(colMeans(matrix(k[, , index_2025], n_draws)) -
                          map_2025[rows])) < 1e-5)
      for (j in seq_along(years_plot)) {
        sums_j <- basis_sums(matrix(k[, , j], n_draws),
                             cbind(weight_2000[rows],
                                   weight_use$pyrethroid[rows, j],
                                   weight_use$pbo[rows, j],
                                   weight_use$dual_ai[rows, j]),
                             band[rows])
        for (w in seq_along(sums)) {
          sums[[w]][, , , j] <- sums[[w]][, , , j] + sums_j[, , , w]
        }
      }
      # the allocation at each delivery cost, and its sums in 2025
      k_2025 <- matrix(k[, , index_2025], n_draws)
      allocated[[i]] <- matrix(vapply(allocation$costs, function(cost) {
        allocate(k_2025, cost$difference, rows)
      }, logical(length(rows))), length(rows))
      for (d in seq_along(allocation$costs)) {
        allocation_sums[[d]] <- allocation_sums[[d]] +
          basis_sums(k_2025, allocation_weights(allocated[[i]][, d], rows,
                                                allocation$costs[[d]]$prices),
                     band[rows])
      }
      rm(k, k_2025, chunk)
      if (i %% 5 == 0) {
        message(format(Sys.time(), "%H:%M:%S"), " cells ", min(group), "-",
                max(group), ": ", i, " of ", length(chunks), " chunks")
      }
    }
    sums$stats <- do.call(rbind, stats)
    sums$below <- do.call(rbind, below)
    sums$allocation <- lapply(allocation_sums, function(x) {
      dimnames(x) <- list(NULL, NULL, NULL, allocation_columns)
      x
    })
    sums$allocated <- do.call(rbind, allocated)
    sums
  }

  # in one process: 7.3 h with OpenBLAS (8 threads), 22.2 GB at peak
  invisible(gc())
  message(format(Sys.time(), "%H:%M:%S"), " drawing ", length(cells), " cells")
  sums <- group_sums(seq_along(cells))
  list(
    knots = knots,
    basis_2000 = sums$basis_2000,
    basis_use = sums$basis_use,
    basis_use_pbo = sums$basis_use_pbo,
    basis_use_dual_ai = sums$basis_use_dual_ai,
    use_weight = colSums(weight_use$pyrethroid),
    use_weight_pbo = colSums(weight_use$pbo),
    use_weight_dual_ai = colSums(weight_use$dual_ai),
    n_draws = n_draws,
    cells = as_tibble(sums$stats),
    below = sums$below,
    allocation = list(
      sums = sums$allocation,
      pyrethroid = sums$allocated,
      east = east,
      population_2025 = population_2025,
      gap_share = gap_share,
      gap = gap,
      use_2025 = use_2025
    )
  )
}

# net use by type (R/prep_net_use_pyrethroid.R): MITN run 06 use times each
# group's share of the net crop in the admin 1 unit. The pyrethroid-only nets
# (net_use_pyrethroid_file(), R/model_covariates.R): LLINs, and conventional
# ITNs counting as 0.25 of an LLIN
net_type_files <- c(pyrethroid = net_use_pyrethroid_file(selection_design()),
                    pbo = "data/clean/net_use_pbo_cube.tif",
                    dual_ai = "data/clean/net_use_dual_ai_cube.tif")

# The effectiveness curves of each region's nets (R/net_sim_emulator.R curves): for every
# stratum, prevalence level, hut-model draw and k = 0, 0.01, ..., 1, the
# effectiveness of pyrethroid-only (e), dual-AI (e_d) and PBO nets (e_pbo_east,
# e_pbo_west), relative to a pyrethroid-only net at k = 1
regions <- c("east", "west")
stratum_curves <- lapply(setNames(nm = regions), function(region) {
  curves <- readRDS(file.path(fig5_dir, paste0("curves_", region, ".rds")))
  stopifnot(curves$region == region,
            isTRUE(all.equal(curves$break_even, break_even)))
  mutate(curves$stratum_curves, threshold = break_even * e_d)
})
prevalence_levels <- sort(unique(stratum_curves$east$prevalence))
stopifnot(identical(prevalence_levels,
                    sort(unique(stratum_curves$west$prevalence))))

# the posterior of effectiveness and susceptibility, as the panels weight it
# (6 h in one process; see compute_epi_draws())
llin_weights <- unlist(readRDS("temporary/ingredient_weights.RDS"))
# the bands of PfPR in 2000 nearest each prevalence level, between their
# midpoints
prevalence_breaks <- head(prevalence_levels, -1) + diff(prevalence_levels) / 2
# The allocation (#75 follow-up): each cell given the net type with more
# effective coverage per dollar, pyrethroid-only or dual-AI, at each delivery
# cost, instead of dual-AI nets everywhere. Its numbers (allocation_summary()):
# at fixed coverage, the savings and the change in cases averted; and with the
# savings spent on nets for the coverage gap, the cells' population at risk
# times their net use in 2025 (MITN run 06, all nets, an annual mean) short of
# the cap, in proportion to it. The cap is the mean use over the three years
# after a campaign that brings use to 80% (mean_use, R/net_sim_functions.R;
# nets lost as in the simulations). Campaign nets are one per people_per_net
# people (WHO's quantification for universal coverage campaigns: two people a
# net, allowing for households of odd size), and each net is given to
# people_per_net people
campaign_use <- lapply(setNames(nm = regions), function(region) {
  readRDS(file.path(fig5_dir, paste0("curves_", region, ".rds")))[
    c("campaign_coverage", "post_years", "use_after", "mean_use")
  ]
})
stopifnot(identical(campaign_use$east, campaign_use$west))
campaign_use <- campaign_use$east
allocation_cap <- campaign_use$mean_use
people_per_net <- 1.8
allocation_use_file <- "data/clean/net_use_run06_cube.tif"
# each region's posterior-mean break-even difference e - e*(D) e_d, the strata
# averaged: knots (k = 0, 0.01, ..., 1) x prevalence levels
break_even_difference <- function(region, e_star) {
  difference <- stratum_curves[[region]] %>%
    group_by(prevalence, k) %>%
    summarise(difference = mean(e - e_star * e_d), .groups = "drop") %>%
    arrange(prevalence, k)
  stopifnot(identical(unique(difference$prevalence), prevalence_levels),
            nrow(difference) == 101 * length(prevalence_levels))
  matrix(difference$difference, 101)
}
allocation <- list(
  use_file = allocation_use_file,
  cap = allocation_cap,
  people_per_net = people_per_net,
  costs = lapply(delivery_costs, function(cost) {
    e_star <- net_break_even(cost)
    list(
      difference = cbind(break_even_difference("east", e_star),
                         break_even_difference("west", e_star)),
      prices = c(
        pyrethroid = cost_value("net_price", "pyrethroid_only") + cost,
        dual_ai = cost_value("net_price", "dual_ai") + cost
      )
    )
  })
)
draws <- cached_figure_data(
  "temporary/fig_ento_epi_impact_draws.rds", compute_epi_draws,
  args = list(years_plot = years_plot, net_type_files = net_type_files,
              llin_weights = llin_weights,
              prevalence_breaks = prevalence_breaks,
              allocation = allocation),
  sources = c("R/packages.R", "R/functions.R", "R/model_covariates.R",
              "R/bioassay_subset.R", "R/two_stage_predictions.R"),
  inputs = c(ir_map_files("llin_effective", years_plot), net_type_files,
             two_stage_figure_inputs(names(llin_weights)),
             allocation_use_file, "data/clean/pfpr_water_mask.tif",
             "data/raw/UNSD — Methodology.csv")
)
# the last year of net use data
latest_nets <- max(as.numeric(str_remove(
  names(rast(net_type_files[["pyrethroid"]])), "^nets_")))

# Each region's curves as the points of piecewise linear curves, each stratum
# at each prevalence level a setting (curve_points[[<region><variant>]];
# band_curves(), R/cost_effective_maps.R):
#   <region>             the posterior-mean curves over the hut-model draws:
#                        effectiveness (e), threshold (the break-even
#                        e*(D) e_d), dual, pbo_east, pbo_west
#   <region>_draws       every hut-model draw of every stratum a setting
#                        (draw_points()), for the single map
#   <region>_pinned_<q>  for the two maps: each setting's break-even
#                        difference at a quantile over the hut-model draws
#                        (pinned_points()): the 2.5th percentile (lo) and the
#                        97.5th (hi), the 95% interval of panel B
pinned_quantiles <- c(lo = 0.025, hi = 0.975)
curve_points <- list()
for (region in regions) {
  sc <- stratum_curves[[region]]
  # the posterior-MEAN curves, consistent with A and C's posterior means
  curve_points[[region]] <- sc %>%
    group_by(prevalence, setting = stratum, susceptibility = k) %>%
    summarise(effectiveness = mean(e), threshold = mean(threshold),
              dual = mean(e_d), pbo_east = mean(e_pbo_east),
              pbo_west = mean(e_pbo_west), .groups = "drop")
  curve_points[[paste0(region, "_draws")]] <- draw_points(sc, break_even)
  for (quantile_name in names(pinned_quantiles)) {
    curve_points[[paste0(region, "_pinned_", quantile_name)]] <-
      pinned_points(sc, break_even, pinned_quantiles[[quantile_name]])
  }
  stopifnot(!anyNA(curve_points[[region]]))
}

# The nets' effectiveness depends on region (PBO nets: East phi_E, West and
# Central phi; all nets through the resistance scalings), but the sums of hat
# functions (compute_epi_draws()) are by band of PfPR only. So each band's
# curve in each year is the mixture of the regions' curves, weighted by the
# band's net use of that type in each region (net use times the year's
# population at risk), or by its population at risk in 2000 (panel C): exact
# where those weights in the two regions share a distribution of k. Regions
# from the UN M49 scheme (country_region_lookup(), R/functions.R): East =
# Eastern Africa, Southern Africa and Sudan; West and Central = the rest
# (Western and Middle Africa; the rest of Northern Africa has almost no
# population at risk). Returns the cells' regions (east; each cell's map takes
# its own region's curves), the East's shares (bands x years; 0.5 where a band
# has none) of the use of each net type and of the population at risk in 2000
# (par_2000), and each type's share of net use in 2024, Africa-wide (the people
# using a net of the type over the people using any)
compute_region_shares <- function(years_plot, net_type_files, cells, band,
                                  n_bands) {
  terraOptions(todisk = TRUE)
  ir <- rast(ir_map_files("llin_effective", years_plot))
  pr2000 <- rast("data/clean/pfpr_2000.tif")
  pop_all <- c(rast("data/clean/pop_cube.tif"),
               rast("data/clean/pop_cube_future.tif"))
  names(pop_all) <- str_remove(names(pop_all), "^pop_")
  nets_by_type <- lapply(net_type_files, function(file) {
    nets <- rast(file)
    names(nets) <- str_remove(names(nets), "^nets_")
    post_pad_cube(nets, max(years_plot))[[as.character(years_plot)]]
  })
  at_cells <- function(x) {
    values <- as.matrix(terra::extract(x, cells))
    values[is.na(values)] <- 0
    values
  }
  people <- at_cells(pop_all[[as.character(years_plot)]]) *
    at_cells(pr2000)[, 1] * (at_cells(!is.na(ir)) > 0)
  country <- as.character(terra::extract(
    rast("data/clean/country_raster.tif"), cells)$country_name)
  regions <- country_region_lookup()
  region <- regions$region[match(country, regions$country_name)]
  east <- region %in% c("Eastern Africa", "Southern Africa") |
    country %in% "Sudan"
  shares_of <- function(weight) {
    total <- rowsum(weight, factor(band, seq_len(n_bands)))
    share <- rowsum(weight * east, factor(band, seq_len(n_bands))) / total
    share[total == 0] <- 0.5
    dimnames(share) <- list(NULL, years_plot)
    share
  }
  east_share <- lapply(nets_by_type, function(nets) {
    shares_of(people * at_cells(nets))
  })
  east_share$par_2000 <- shares_of(matrix(people[, "2000"], nrow(people),
                                          length(years_plot)))
  use_2024 <- vapply(nets_by_type, function(nets) {
    global(nets[["2024"]] * pop_all[["2024"]], "sum", na.rm = TRUE)$sum
  }, numeric(1))
  list(east = east, east_share = east_share,
       use_shares_2024 = use_2024 / sum(use_2024))
}
region_shares <- cached_figure_data(
  "temporary/fig_ento_epi_impact_regions.rds", compute_region_shares,
  args = list(years_plot = years_plot, net_type_files = net_type_files,
              cells = draws$cells$cell, band = draws$cells$band,
              n_bands = length(prevalence_breaks) + 1),
  sources = c("R/packages.R", "R/functions.R", "R/model_covariates.R"),
  inputs = c(ir_map_files("llin_effective", years_plot), net_type_files,
             "data/clean/pfpr_2000.tif", "data/clean/pop_cube.tif",
             "data/clean/pop_cube_future.tif",
             "data/clean/country_raster.tif",
             "data/raw/UNSD — Methodology.csv")
)
# the East's shares, by net type and of the population at risk in 2000
use_shares <- region_shares$east_share

# each draw's sum over cells of a curve, each band's settings averaged, the
# regions' curves of each band mixed by east_share (bands x years), from the
# sums of the hat functions (basis, draws x knots x bands x years;
# compute_epi_draws()): east_column of the East's curves (east_set) and
# west_column of West and Central's (west_set). draws x years
mixed_curve_draws <- function(basis, east_set, west_set, east_column,
                              west_column, east_share) {
  east <- sapply(band_curves(curve_points[[east_set]], draws$knots,
                             east_column), rowMeans)
  west <- sapply(band_curves(curve_points[[west_set]], draws$knots,
                             west_column), rowMeans)
  `colnames<-`(sapply(seq_along(years_plot), function(j) {
    e_knots <- sweep(east, 2, east_share[, j], "*") +
      sweep(west, 2, 1 - east_share[, j], "*")
    matrix(basis[, , , j], dim(basis)[1]) %*% as.vector(e_knots)
  }), years_plot)
}
# the same for one column of both regions' posterior-mean curves
curve_draws <- function(basis, east_share, column = "effectiveness") {
  mixed_curve_draws(basis, "east", "west", column, column, east_share)
}
# PBO nets: the East's PBO curve mixed with West and Central's by the bands'
# shares of PBO use in each year
pbo_curve_draws <- function(basis) {
  mixed_curve_draws(basis, "east", "west", "pbo_east", "pbo_west",
                    use_shares$pbo)
}

# each hut-model draw's break-even difference d = e - e*(D) e_d averaged as
# panel C's lines are (curve_draws()): each band's settings (the strata)
# averaged, the regions' curves of each band mixed by east_share (bands x
# years), and summed over the cells by the sums of the hat functions (basis,
# draws x knots x bands x years) at their posterior means over the two-stage
# draws. So that the break-even's interval is taken over the hut-model draws
# after the averaging, as the ratio panel's band is. Hut-model draws x years
hut_draw_differences <- function(basis, east_share) {
  basis <- colMeans(basis)   # knots x bands x years
  # each band's d of a region's curves: hut-model draws x knots, the strata
  # (the settings with the same draw) averaged
  region_differences <- function(region) {
    points <- curve_points[[paste0(region, "_draws")]]
    setting_draws <- distinct(points, setting, draw)
    map2(band_curves(points, draws$knots),
         band_curves(points, draws$knots, "threshold"),
         function(e, threshold) {
           draw <- setting_draws$draw[match(colnames(e), setting_draws$setting)]
           rowsum(t(e - threshold), draw) / as.vector(table(draw))
         })
  }
  east <- region_differences("east")
  west <- region_differences("west")
  stopifnot(identical(lapply(east, rownames), lapply(west, rownames)))
  `colnames<-`(sapply(seq_along(years_plot), function(j) {
    Reduce(`+`, lapply(seq_along(east), function(b) {
      (east_share[b, j] * east[[b]] + (1 - east_share[b, j]) * west[[b]]) %*%
        basis[, b, j]
    }))
  }), years_plot)
}

# the coverage of a net type without resistance, every net at its curve's
# value at k = 1 (its band's settings averaged): the band's use (the sum of
# its hat functions, the same in every draw) times that value, east_column of
# the East's posterior-mean curves and west_column of West and Central's mixed
# by east_share (bands x years), as mixed_curve_draws(): a vector over years
no_resistance_coverage <- function(basis, east_column, west_column,
                                   east_share) {
  use <- apply(basis[1, , , , drop = FALSE], c(3, 4), sum)   # bands x years
  at_1 <- function(column, region) {
    sapply(band_curves(curve_points[[region]], 1, column), mean)
  }
  e_1 <- at_1(east_column, "east") * east_share +
    at_1(west_column, "west") * (1 - east_share)
  colSums(use * e_1)
}

# the credible intervals of the ribbons
interval <- 0.95

# the posterior mean and credible interval of draws x years
posterior_summary <- function(x) {
  tibble(
    year = years_plot,
    mean = colMeans(x),
    lower = apply(x, 2, quantile, (1 - interval) / 2),
    upper = apply(x, 2, quantile, 1 - (1 - interval) / 2)
  )
}

# the data of panels A and C:
#   a  effective coverage by net type, its total and interval, and the
#      counterfactual without IR. Columns: pyrethroid_use, pbo_use and
#      dual_ai_use, each type's use averaged over the population at risk;
#      pyrethroid, pbo and dual_ai, effective coverage; pbo_no_ir and
#      dual_ai_no_ir, it without resistance
#   c  the effectiveness of a pyrethroid-only net over the population at risk
#      in 2000, and the break-even there (its posterior mean; and
#      threshold_band_lo and threshold_band_hi, its 95% interval over the
#      hut-model draws: hut_draw_differences())
coverage_pyrethroid <- curve_draws(draws$basis_use, use_shares$pyrethroid)
coverage_pbo <- pbo_curve_draws(draws$basis_use_pbo)
coverage_dual <- curve_draws(draws$basis_use_dual_ai, use_shares$dual_ai,
                             "dual")
pbo_no_ir <- no_resistance_coverage(draws$basis_use_pbo, "pbo_east",
                                    "pbo_west", use_shares$pbo)
dual_no_ir <- no_resistance_coverage(draws$basis_use_dual_ai, "dual", "dual",
                                     use_shares$dual_ai)
coverage_total <- coverage_pyrethroid + coverage_pbo + coverage_dual
break_even_differences <- hut_draw_differences(draws$basis_2000,
                                               use_shares$par_2000)
panel_data <- list(
  a = tibble(year = years_plot, pyrethroid_use = draws$use_weight,
             pbo_use = draws$use_weight_pbo,
             dual_ai_use = draws$use_weight_dual_ai) %>%
    mutate(
      pyrethroid = colMeans(coverage_pyrethroid),
      pbo = colMeans(coverage_pbo),
      dual_ai = colMeans(coverage_dual),
      pbo_no_ir = pbo_no_ir,
      dual_ai_no_ir = dual_no_ir,
      no_ir = pyrethroid_use + pbo_no_ir + dual_ai_no_ir,
      mean = pyrethroid + pbo + dual_ai
    ) %>%
    bind_cols(select(posterior_summary(coverage_total), lower, upper)),
  c = posterior_summary(curve_draws(draws$basis_2000,
                                    use_shares$par_2000)) %>%
    mutate(threshold = colMeans(curve_draws(draws$basis_2000,
                                            use_shares$par_2000,
                                            "threshold"))) %>%
    # the break-even's interval: the effectiveness line minus the upper and
    # lower quantiles of d over the hut-model draws, the upper line from the
    # lower quantile
    mutate(threshold_band_lo = mean - apply(break_even_differences, 2,
                                            quantile, 1 - (1 - interval) / 2),
           threshold_band_hi = mean - apply(break_even_differences, 2,
                                            quantile, (1 - interval) / 2))
)

# check: the mean of d over the hut-model draws is the effectiveness line
# minus the break-even's
stopifnot(max(abs(colMeans(break_even_differences) -
                    (panel_data$c$mean - panel_data$c$threshold))) < 1e-9)

# The maps (R/cost_effective_maps.R): each cell's class of the more
# cost-effective net in 2025, from its region's curves at its band. The maps:
# marginal over the hut-model posterior (variant "_draws"), and pinned at its
# quantiles ("_pinned_lo", "_pinned_hi")
cells <- map_cells(draws, region_shares$east)
map_variants <- c(marginal = "_draws", pinned_lo = "_pinned_lo",
                  pinned_hi = "_pinned_hi")
map_classes <- lapply(map_variants, function(variant) {
  cell_classes(cells, curve_points[[paste0("east", variant)]],
               curve_points[[paste0("west", variant)]])
})


# numbers for the text --------------------------------------------------------

# the numbers behind panels A and C each year, net use in 2024 by type, and
# the delivery cost, written to outputs/epi_impact/ (not committed) as well as
# printed below
write_step(panel_data$a, "fig5_panel_a.csv", "fig5", epi_dir("outputs"))
write_step(panel_data$c, "fig5_panel_c.csv", "fig5", epi_dir("outputs"))
write_step(tibble(net_type = names(region_shares$use_shares_2024),
                  use_fraction_2024 = unname(region_shares$use_shares_2024)),
           "fig5_net_use_2024.csv", "fig5", epi_dir("outputs"))
write_step(tibble(delivery = delivery, delivery_low = delivery_costs[["low"]],
                  delivery_high = delivery_costs[["high"]],
                  break_even = break_even),
           "fig5_delivery_cost.csv", "fig5", epi_dir("outputs"))

# The allocation's numbers at each delivery cost, each a posterior mean and
# credible interval over the draws of susceptibility, each paired with a
# hut-model draw (the draws of the curves, recycled), with cases over the
# simulations' post_years after the campaign:
#   population_pyrethroid  people in the cells given pyrethroid-only nets
#   savings_usd            the cost of their campaign nets as dual-AI minus as
#                          pyrethroid-only nets (one net per people_per_net)
#   cases_fixed_coverage   the change in cases averted there at the same
#                          coverage: sum of population x c0 a_ref (e - e_d)
#   new_nets               the nets the savings buy for the coverage gap,
#                          each cell's share of the savings at its net type's
#                          price
#   cases_gap              the cases these nets avert: people given nets x c0
#                          a_ref e (or e_d) / the fraction of people given nets
#                          by the simulations' campaign, a constant effect per
#                          person given a net up to the cap
#   cases_net              cases_gap + cases_fixed_coverage
#   gap_filled_max         the most of any cell's people short of the cap
#                          given nets (population x (cap - use), over the
#                          mean use of a net given, mean_use / use_after);
#                          above 1 where nearly all of a cell's people are at
#                          risk, since the gap is weighted by population at
#                          risk
#   given_beyond_cap       the fraction of people given nets who take a cell
#                          beyond the cap: near 0 for the cap to hold
# c0 a_ref e and c0 a_ref e_d are the cases averted per person per year by
# pyrethroid-only and dual-AI nets (R/net_sim_emulator.R curves), the strata
# averaged
allocation_summary <- function(allocation_draws, allocation) {
  costs <- allocation$costs
  coverage <- campaign_use$campaign_coverage
  years <- campaign_use$post_years
  # each region's cases averted per person per year by a net type: hut-model
  # draws x (knots x prevalence levels)
  cases_curves <- lapply(setNames(nm = regions), function(region) {
    curves <- stratum_curves[[region]] %>%
      group_by(draw, prevalence, k) %>%
      summarise(pyrethroid = mean(c0 * a_ref * e),
                dual_ai = mean(c0 * a_ref * e_d), .groups = "drop") %>%
      arrange(prevalence, k, draw)
    n_hut <- n_distinct(curves$draw)
    list(pyrethroid = matrix(curves$pyrethroid, n_hut),
         dual_ai = matrix(curves$dual_ai, n_hut))
  })
  n_hut <- nrow(cases_curves$east$pyrethroid)
  n_ir <- dim(allocation_draws$sums[[1]])[1]
  hut_draw <- (seq_len(n_ir) - 1) %% n_hut + 1
  # each draw's sum of a weight column's hat functions times a curve
  curve_sum <- function(sums, column, curve) {
    rowSums(matrix(sums[, , , column], n_ir) * curve[hut_draw, ])
  }
  # the people short of the cap, as people given nets: each adds mean_use /
  # use_after of a person's use over the years
  population <- allocation_draws$population_2025
  short <- population * pmax(allocation$cap - allocation_draws$use_2025, 0) /
    (campaign_use$mean_use / campaign_use$use_after)
  map_dfr(seq_along(costs), function(d) {
    sums <- allocation_draws$sums[[d]]
    prices <- costs[[d]]$prices
    pyr <- allocation_draws$pyrethroid[, d]
    population_pyrethroid <- sum(population[pyr])
    savings <- population_pyrethroid / allocation$people_per_net *
      (prices[["dual_ai"]] - prices[["pyrethroid"]])
    cell_price <- if_else(pyr, prices[["pyrethroid"]], prices[["dual_ai"]])
    # check: each draw's sums add up to the cells' weights
    stopifnot(
      isTRUE(all.equal(sum(sums[1, , , c("switch_east", "switch_west")]),
                       population_pyrethroid)),
      isTRUE(all.equal(sum(sums[1, , , c("gap_pyr_east", "gap_pyr_west",
                                          "gap_dual_east", "gap_dual_west")]),
                       sum(allocation_draws$gap_share *
                             allocation$people_per_net / cell_price)))
    )
    new_nets <- savings * sum(allocation_draws$gap_share / cell_price)
    given <- savings * allocation_draws$gap_share * allocation$people_per_net /
      cell_price
    fixed <- years * (
      curve_sum(sums, "switch_east", cases_curves$east$pyrethroid -
                  cases_curves$east$dual_ai) +
        curve_sum(sums, "switch_west", cases_curves$west$pyrethroid -
                    cases_curves$west$dual_ai))
    gap <- years * savings / coverage * (
      curve_sum(sums, "gap_pyr_east", cases_curves$east$pyrethroid) +
        curve_sum(sums, "gap_pyr_west", cases_curves$west$pyrethroid) +
        curve_sum(sums, "gap_dual_east", cases_curves$east$dual_ai) +
        curve_sum(sums, "gap_dual_west", cases_curves$west$dual_ai))
    draws_of <- list(cases_fixed_coverage = fixed, cases_gap = gap,
                     cases_net = gap + fixed)
    bind_rows(
      tibble(quantity = c("population_pyrethroid", "savings_usd", "new_nets",
                          "gap_filled_max", "given_beyond_cap"),
             mean = c(population_pyrethroid, savings, new_nets,
                      max(given[short > 0] / short[short > 0]),
                      sum(pmax(given - short, 0)) / sum(given)),
             lower = NA_real_, upper = NA_real_),
      tibble(quantity = names(draws_of),
             mean = map_dbl(draws_of, mean),
             lower = map_dbl(draws_of, quantile, (1 - interval) / 2),
             upper = map_dbl(draws_of, quantile, (1 + interval) / 2))
    ) %>%
      mutate(delivery = names(costs)[d], delivery_usd = delivery_costs[[d]],
             .before = 1)
  })
}
allocation_numbers <- allocation_summary(draws$allocation, allocation)
write_step(allocation_numbers, "fig5_allocation.csv", "fig5",
           epi_dir("outputs"))
cat(sprintf(paste0("\nAllocation: each cell given the more cost-effective net",
                   " instead of dual-AI nets everywhere (savings in USD;",
                   " cases over %d years; savings spent on the gap to %.1f%%",
                   " mean net use; posterior mean [%.0f%% credible",
                   " interval]):\n"),
            campaign_use$post_years,
            100 * allocation$cap, 100 * interval))
allocation_numbers %>%
  mutate(text = if_else(
    is.na(lower),
    sprintf("%s: %s %.4g", delivery, quantity, mean),
    sprintf("%s: %s %.4g [%.4g, %.4g]", delivery, quantity, mean, lower,
            upper)
  )) %>%
  pull(text) %>%
  cat(sep = "\n")

# percentages: a mean with its credible interval
with_interval <- function(mean, lower, upper) {
  sprintf("%.1f [%.1f, %.1f]", 100 * mean, 100 * lower, 100 * upper)
}

cat(sprintf(paste0("\nAfrica-wide effective coverage (%% of the population at",
                   " risk, as panel A; posterior mean [%.0f%% credible",
                   " interval]):\n"), 100 * interval))
panel_data$a %>%
  filter(year %in% c(2017, 2024)) %>%
  mutate(lost = no_ir - mean) %>%
  rowwise() %>%
  mutate(
    text = paste0(
      year, ": pyrethroid-only ", sprintf("%.1f", 100 * pyrethroid),
      ", PBO ", sprintf("%.1f", 100 * pbo),
      ", dual-AI ", sprintf("%.1f", 100 * dual_ai),
      "\n  total ", with_interval(mean, lower, upper),
      "\n  no resistance ", sprintf("%.1f", 100 * no_ir),
      " (PBO ", sprintf("%.1f", 100 * pbo_no_ir),
      ", dual-AI ", sprintf("%.1f", 100 * dual_ai_no_ir), ")",
      "\n  lost to resistance (percentage points) ",
      with_interval(lost, no_ir - upper, no_ir - lower),
      "\n  lost to resistance (% of no resistance) ",
      with_interval(lost / no_ir, 1 - upper / no_ir, 1 - lower / no_ir)
    )
  ) %>%
  pull(text) %>%
  cat(sep = "\n")

cat("\nEffectiveness of a pyrethroid-only LLIN, weighted by the population at",
    "risk in 2000 (%, panel C):\n")
panel_data$c %>%
  filter(year %in% c(2017, 2024, 2030)) %>%
  mutate(text = paste0(year, ": ", with_interval(mean, lower, upper))) %>%
  pull(text) %>%
  cat(sep = "\n")
cat(sprintf(paste0("The break-even, weighted likewise (%%, panel C;",
                   " posterior mean [%.0f%% credible interval over the",
                   " hut-trial model]):\n"),
            100 * interval))
panel_data$c %>%
  filter(year %in% c(2017, 2024, 2030)) %>%
  mutate(text = paste0(year, ": ", with_interval(threshold, threshold_band_lo,
                                                 threshold_band_hi))) %>%
  pull(text) %>%
  cat(sep = "\n")

cat("\nShares of net use in 2024, Africa-wide (% of the people using a net,",
    "conventional ITNs counting 0.25):\n")
cat(sprintf("%s %.1f", names(region_shares$use_shares_2024),
            100 * region_shares$use_shares_2024), sep = "\n")

cat(sprintf(paste0("\nDelivery cost per net D: %.2f USD (low %.2f, high",
                   " %.2f); break-even effectiveness e*(D): %.4f\n"),
            delivery, delivery_costs[["low"]], delivery_costs[["high"]],
            break_even))

# the classes' shares of the population at risk in 2025 within the limits of
# transmission, on each map; written for the tornado's check of its baseline
# (R/fig_epi_impact_supplement.R tornado)
class_shares <- class_shares_table(cells, map_classes)
write_step(class_shares, "class_shares.csv", "fig5", epi_dir("outputs"))
cat(sprintf(paste0("\nClasses of the maps, at posterior probability %.2f",
                   " and %.2f (share: %% of the population at risk in 2025,",
                   " within the limits of transmission):\n"),
            confidence, probable))
class_shares %>%
  mutate(text = sprintf("%s, %s: share %.1f", map, class, 100 * share)) %>%
  pull(text) %>%
  cat(sep = "\n")


# the panels ------------------------------------------------------------------

# Effectiveness over time (C)
effectiveness_panel <- function(y_limits = c(0.5, 1)) {
  # split into past and future, both including the latest year of data so there
  # is no break in lines or ribbons
  past <- filter(panel_data$c, year <= latest_nets)
  future <- filter(panel_data$c, year >= latest_nets)
  # layers(data, ...) drawn for the past, then for the future at half the alpha
  past_and_future <- function(layers) {
    c(layers(past), layers(future, alpha = 0.5))
  }

  ggplot(
    mapping = aes(
      x = year,
      y = mean,
      ymin = lower,
      ymax = upper
    )
  ) +
    scale_y_continuous(
      labels = scales::percent,
      breaks = seq(y_limits[1], y_limits[2], by = 0.1),
      name = "Pyrethroid-only\neffectiveness"
    ) +
    # zoomed, without dropping the ribbon where it goes outside
    coord_cartesian(
      ylim = y_limits
    ) +
    # vertical dividing line for past and future, light grey and solid,
    # unlike the break-even line
    geom_vline(
      xintercept = latest_nets,
      colour = grey(0.85)
    ) +
    # the effectiveness; the future's line solid, as dotted lines are
    # counterfactuals
    past_and_future(function(data, ...) {
      list(geom_ribbon(data = data, fill = "#56B1F7", ...),
           geom_line(data = data, colour = grey(0.2), ...))
    }) +
    # the break-even e*(D) e_d(k) at the central delivery cost, over the same
    # population: above it, pyrethroid-only nets give more effective coverage
    # than dual-AI nets for the same budget
    past_and_future(function(data, ...) {
      list(geom_line(data = data, aes(y = threshold),
                     colour = grey(0.4), linetype = 2, ...))
    }) +
    # its 95% interval over the hut-model draws, dotted as the ratio panel's
    # band-edge drop lines
    lapply(c("threshold_band_lo", "threshold_band_hi"), function(column) {
      past_and_future(function(data, ...) {
        list(geom_line(data = data, aes(y = .data[[column]]),
                       colour = grey(0.4), linetype = 3, linewidth = 0.3, ...))
      })
    }) +
    # which nets are more cost-effective on either side of the line, in the
    # space the effectiveness leaves clear: at the top, ending left of the
    # line between past and future, above it; bottom left below it
    annotate(
      "text",
      x = c(latest_nets - 0.5, min(years_plot)),
      y = y_limits[c(2, 1)],
      label = c("Pyrethroid-only more\ncost-effective",
                "Dual-AI\nmore cost-effective"),
      hjust = c(1, 0),
      vjust = c(1, 0),
      size = 2.6,
      lineheight = 0.9,
      colour = grey(0.4)
    ) +
    xlab("") +
    axis_theme
}


# Effective coverage by net type (A): stacked areas of dual-AI, PBO, then
# pyrethroid-only nets, at their posterior means, and the line of the
# counterfactual without resistance above. The gap between the line and the
# top of the stack is the coverage lost to resistance

net_type_labels <- c(pyrethroid = "Pyrethroid-only",
                     pbo = "PBO",
                     dual_ai = "Dual-AI")
# pyrethroid-only nets blue, dual-AI nets maroon (as the maps' classes,
# R/net_effectiveness.R), and PBO nets violet, at the lightness halfway between
# them (L* 54). None is close to the insecticide colours of the other figures
# (insecticide_colours(), R/functions.R)
net_type_cols <- c(pyrethroid = pyrethroid_colour,
                   pbo = "#8279BE",
                   dual_ai = dual_ai_colour)

# panel A
coverage_panel <- function(y_max = 0.55) {
  # the years of net use data only
  panel_a_data <- panel_data$a %>%
    filter(
      year <= latest_nets
    )

  # the bands of the stack, from the bottom
  panel_a_stack <- panel_a_data %>%
    select(year, dual_ai, pbo, pyrethroid) %>%
    pivot_longer(
      cols = -year,
      names_to = "type",
      values_to = "coverage"
    ) %>%
    mutate(
      type = factor(type,
                    levels = c("dual_ai", "pbo", "pyrethroid"))
    ) %>%
    arrange(year, type) %>%
    group_by(year) %>%
    mutate(
      top = cumsum(coverage),
      bottom = top - coverage
    ) %>%
    ungroup()
  panel_a_no_ir <- panel_a_data %>%
    transmute(year, dual_ai = dual_ai_no_ir,
              pbo = dual_ai_no_ir + pbo_no_ir,
              dual_ai_use, pbo_use) %>%
    pivot_longer(c(dual_ai, pbo), names_to = "type", values_to = "top") %>%
    filter(if_else(type == "pbo", pbo_use, dual_ai_use) > 0)

  panel_a <- ggplot(
    mapping = aes(
      x = year
    )
  ) +
    scale_x_continuous(
      breaks = c(2000, 2010, 2020)
    ) +
    scale_y_continuous(
      labels = scales::percent,
      limits = c(0, y_max),
      breaks = seq(0, y_max, by = 0.2),
      name = "Effective coverage"
    ) +
    scale_fill_manual(
      values = net_type_cols,
      labels = net_type_labels,
      breaks = c("pyrethroid", "pbo", "dual_ai"),
      name = NULL
    ) +
    # the stack
    geom_ribbon(
      data = panel_a_stack,
      aes(
        ymin = bottom,
        ymax = top,
        fill = type
      )
    ) +
    # the counterfactual without resistance, dotted: the tops of the dual-AI
    # and PBO bands without resistance (where those nets are in use), and the
    # total for all nets
    geom_line(
      data = panel_a_no_ir,
      aes(
        y = top,
        group = type,
        colour = "No resistance"
      ),
      linetype = 3
    ) +
    geom_line(
      data = panel_a_data,
      aes(
        y = no_ir,
        colour = "No resistance"
      ),
      linetype = 3
    ) +
    scale_colour_manual(
      values = c("No resistance" = "black"),
      name = NULL
    ) +
    xlab("") +
    axis_theme +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.02, 0.98),
      legend.justification = c(0, 1),
      legend.key.size = unit(0.3, "cm"),
      legend.text = element_text(size = rel(0.7)),
      legend.spacing.y = unit(0, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    ) +
    guides(
      colour = guide_legend(order = 1),
      fill = guide_legend(order = 2)
    )

  panel_a
}

# the two-map figure (the supplement's): the two maps with the hut model
# pinned side by side (A at the lower quantile, B at the upper), the maps'
# legend in the Atlantic of map A (pinned_legend_inset(),
# R/cost_effective_maps.R)
epi_impact_pinned_figure <- function() {
  cost_effective_panel(cells, map_classes$pinned_lo) +
    pinned_legend_inset() +
    cost_effective_panel(cells, map_classes$pinned_hi) +
    plot_layout(
      design = "#AB",
      widths = unit(c(0.3, pinned_map_width, pinned_map_width), "in")
    ) +
    plot_annotation(
      tag_levels = "A"
    )
}

# the single-map figure: three panels above, each 3.5 by 2.7: coverage (A, its
# y axis to 50%), the ratio with its posterior mean (B) and effectiveness over
# time (C, from 50 to 100%, with the break-even's 95% interval); and the map
# marginal over the hut-model posterior (D) below, 10.5 by 10.5, its legend in
# the Atlantic, scaled with the map (its text 1.5 times as large)
epi_impact_figure <- function() {
  coverage_panel(y_max = 0.5) +
    ratio_panel(fig5_dir) +
    effectiveness_panel() +
    cost_effective_panel(cells, map_classes$marginal) +
    inset_element(cost_effective_legend(text_scale = 1.5), left = -0.085,
                  bottom = 0.14, right = 0.275, top = 0.405,
                  align_to = "panel", ignore_tag = TRUE) +
    plot_layout(
      design = "ABC\nDDD",
      heights = c(2.7, 10.5)
    ) +
    plot_annotation(
      tag_levels = "A"
    )
}

ggsave(
  filename = "figures/epi_impact.png",
  plot = epi_impact_figure(),
  bg = "white",
  width = 10.5,
  height = 13.2,
  scale = 0.75,
  dpi = 400
)
ggsave(
  filename = file.path(epi_dir("figures"), "epi_impact_pinned.png"),
  plot = epi_impact_pinned_figure(),
  bg = "white",
  width = 12.56,
  height = 6.983,
  scale = 0.75,
  dpi = 400
)
