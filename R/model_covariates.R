# Covariates of the dynamical model that are built the same way for the fits,
# the folds and the maps. Functions only; needs terra. Source from the repo
# root.


# initial-state covariates (#19) -----------------------------------------------

# Static predictors of the logit initial fraction susceptible, which let the
# initial state vary within a country. Each is standardised over every cell of
# the mask, so the fits, folds and maps share them:
#   population    population in 2000, the earliest layer of the population
#                 cube, as the encounter transform of the selection design's
#                 population column, with no trend (init_pop_layer())
#   all_crops     the "all crops" production layer of crop_group_scaled.tif, as
#                 log(x + 1e-4). The layer is very skewed (56% zeros, mean
#                 0.003, sd 0.012), so standardised untransformed it reaches
#                 47 sd at the data cells; 1e-4 is about the 10th percentile
#                 of its non-zero values, and on this scale the data cells
#                 span -0.7 to 4.1 sd
init_covariate_names <- function(design = selection_design()) {
  c("pop_2000", "all_crops")
}

# The unstandardised population layer of the initial-state covariates
init_pop_layer <- function(design) {
  pop <- rast("data/clean/pop_cube.tif")[["pop_2000"]]
  d <- pop_zero_filled(pop) /
    terra::cellSize(rast("data/clean/raster_mask.tif"), unit = "km")
  1 - exp(-d * log(2) / design$pop_d_half)
}

init_covariate_layers <- function(design = selection_design()) {
  mask <- rast("data/clean/raster_mask.tif")
  pop <- init_pop_layer(design)
  crops <- log(rast("data/clean/crop_group_scaled.tif")[["all crops"]] + 1e-4)
  layers <- terra::mask(c(pop, crops), mask)
  names(layers) <- init_covariate_names(design)
  moments <- terra::global(layers, c("mean", "sd"), na.rm = TRUE)
  (layers - moments$mean) / moments$sd
}

# The standardised initial-state covariates at mask cells `cells`, as a
# cells x covariates matrix with named columns
init_covariate_matrix <- function(cells, design = selection_design(),
                                  layers = init_covariate_layers(design)) {
  x <- as.matrix(terra::extract(layers, cells))
  colnames(x) <- names(layers)
  x
}


# selection covariates (#23) ---------------------------------------------------

# How the selection design matrix is built. Net use and IRS enter as they are.
# Population and the crop layers are proxies for insecticide use outside vector
# control; they enter only as products g(t) s(x, t), so that there is no
# selection from them where g is 0: g_dom for population (domestic and
# public-health use), g_ag for the crops (agricultural use).
#   pop_d_half   population enters as s(x, t) = 1 - exp(-d log(2) / pop_d_half),
#                with d the population density in people per km2
#                (pop_density_matrix()): the chance of encountering at least
#                one source of exposure when sources are Poisson in number
#                with mean proportional to d. pop_d_half is the density at
#                which it is 0.5: 270, where the covariate is most spread over
#                the modelled bioassays (#37; R/pop_d_half_spread.R)
#   trend_years  g_dom(t) and g_ag(t) are both linear in the year, 0 in
#                trend_years[1] (the baseline year) and 1 in trend_years[2],
#                continuing on the same line after it (1.17 in 2030)
#   net_w        the exposure of a conventional ITN relative to an LLIN (#26;
#                R/net_type_weight.R). The net use column is net use weighted
#                by each net type's selection relative to a pyrethroid-only
#                LLIN (#78; R/prep_net_use_selective.R): pyrethroid-only
#                nets, conventional ITNs weighted by net_w
#                (R/prep_net_use_pyrethroid.R), plus PBO and dual-AI nets with
#                the weights of R/hut_selection_weights.R, from MITN run 06,
#                the run of the net crop by type (2000-2025)
# Net use and IRS have no trend.
selection_design <- function() {
  list(pop_d_half = 270, trend_years = c(1995, 2025), net_w = 0.25)
}

# the columns of the selection design matrix, in order: nets, irs, pop, then
# the crops; with their trend, population is named "pop_enc:g_dom" and the
# crops "<name>:g_ag" ("all crops:g_ag")
selection_column_names <- function(design = selection_design()) {
  c("nets", "irs", "pop_enc:g_dom", paste0(selection_crop_names, ":g_ag"))
}

# the crop columns: the crop group totals, then cotton, vegetables and rice
selection_crop_names <- c("all crops", "cereal crops", "root crops",
                          "pulse crops", "oil crops", "fibre crops",
                          "other crops", "cotton", "vegetables", "rice")

# A cube as a cells x years matrix at mask cells `cells`, years
# baseline_year..end_year, padded back to baseline_year and forward to
# end_year by repeating its first and last layers
read_padded_cube <- function(cube, cells, baseline_year, end_year) {
  if (is.character(cube)) {
    cube <- rast(cube)
  }
  cube <- suppressWarnings(pre_pad_cube(cube, baseline_year))
  cube <- suppressWarnings(post_pad_cube(cube, end_year))
  years <- as.numeric(str_sub(names(cube), start = -4L))
  cube <- cube[[years >= baseline_year & years <= end_year]]
  stopifnot(identical(as.numeric(str_sub(names(cube), start = -4L)),
                      as.numeric(baseline_year:end_year)))
  as.matrix(terra::extract(cube, cells))
}

# Population density, people per km2, at mask cells `cells` for years
# baseline_year..end_year (padded as read_padded_cube()), cells x years.
# prep_rasters.R filled the pixels WorldPop has as empty (0 or NA on land)
# with 1 person per cell, relevelled by a factor close to 1 in each year;
# these are set back to 0. The fill is each layer's most common value near 1
# (51,408 pixels in every year, against at most 3 for any other value there).
pop_density_matrix <- function(cells, baseline_year, end_year) {
  pop <- pop_zero_filled(rast("data/clean/pop_cube.tif"))
  area <- terra::cellSize(rast("data/clean/raster_mask.tif"), unit = "km")
  area_cells <- terra::extract(area, cells)[, 1]
  read_padded_cube(pop, cells, baseline_year, end_year) / area_cells
}

# Layers of pop_cube.tif with the fill for empty pixels set back to 0
pop_zero_filled <- function(pop) {
  fill <- vapply(seq_len(terra::nlyr(pop)), function(i) {
    v <- terra::values(pop[[i]], mat = FALSE)
    v <- v[!is.na(v) & v > 0.99 & v < 1.01]
    u <- unique(v)
    n <- tabulate(match(v, u))
    stopifnot(max(n) > 10000)
    u[which.max(n)]
  }, numeric(1))
  out <- pop * (pop != fill)
  names(out) <- names(pop)
  out
}

# The population column s(x, t) of the design, cells x years
selection_pop_matrix <- function(cells, baseline_year, end_year, design) {
  d <- pop_density_matrix(cells, baseline_year, end_year)
  -expm1(-d * log(2) / design$pop_d_half)
}

# The trend g(t) of population and the crops at mask cells `cells` for years
# baseline_year..end_year, as a cells x years matrix (see selection_design())
selection_trend_matrix <- function(cells, baseline_year, end_year, design) {
  years <- baseline_year:end_year
  g <- (years - design$trend_years[1]) / diff(design$trend_years)
  g <- pmax(g, 0)
  matrix(g, length(cells), length(years), byrow = TRUE)
}

# The selection covariates at mask cells `cells`, years
# baseline_year..end_year, as a cells x years x columns array: nets, irs and
# pop from the cubes (padded as read_padded_cube()), pop multiplied by g_dom,
# then the crop products g_ag x crop.
selection_time_varying <- function(cells, baseline_year, end_year,
                                   design = selection_design()) {
  columns <- selection_column_names(design)
  out <- array(NA_real_,
               c(length(cells), end_year - baseline_year + 1, length(columns)),
               dimnames = list(NULL, baseline_year:end_year, columns))
  out[, , 1] <- read_padded_cube(net_use_file(design), cells, baseline_year,
                                 end_year)
  out[, , 2] <- read_padded_cube("data/clean/irs_coverage_scaled_cube.tif",
                                 cells, baseline_year, end_year)
  g <- selection_trend_matrix(cells, baseline_year, end_year, design)
  out[, , 3] <- selection_pop_matrix(cells, baseline_year, end_year, design) *
    g
  flat <- selection_flat(cells)
  for (i in seq_len(ncol(flat))) {
    out[, , 3 + i] <- flat[, i] * g
  }
  out
}

# The net use cube of the design: weighted by net type (#78), its
# pyrethroid-only nets with conventional ITNs weighted by design$net_w
net_use_file <- function(design) {
  stopifnot(design$net_w == 0.25)
  file <- "data/clean/net_use_selective_cube.tif"
  if (!file.exists(file)) {
    stop(file, " not found; run R/prep_net_use_pyrethroid.R and ",
         "R/prep_net_use_selective.R")
  }
  file
}

# The pyrethroid-only net use cube of the design (R/prep_net_use_pyrethroid.R):
# LLINs, and conventional ITNs weighted by design$net_w
net_use_pyrethroid_file <- function(design) {
  sprintf("data/clean/net_use_pyrethroid_cube_w%.2f.tif", design$net_w)
}

# The crop layers at mask cells `cells`, cells x selection_crop_names
selection_flat <- function(cells) {
  crops_all <- rast("data/clean/crop_scaled.tif")
  flat <- as.matrix(terra::extract(
    c(rast("data/clean/crop_group_scaled.tif"),
      crops_all[[c("cotton", "vegetables", "rice")]]), cells))
  stopifnot(identical(colnames(flat), selection_crop_names))
  flat
}

# The selection design matrix at mask cells `cells` (cell_id = position in
# `cells`) for years baseline_year..end_year: x_cell_years, one row per
# (cell_id, year_id), cell-major, and its cell_years_index, as
# build_dynamical_model() takes them.
selection_design_matrix <- function(cells, baseline_year, end_year,
                                    design = selection_design()) {
  time_varying <- selection_time_varying(cells, baseline_year, end_year,
                                         design)
  n_years <- dim(time_varying)[2]
  # cells x years x columns to (years x cells) x columns, year fastest
  x_cell_years <- matrix(aperm(time_varying, c(2, 1, 3)),
                         ncol = dim(time_varying)[3])
  colnames(x_cell_years) <- selection_column_names(design)
  list(x_cell_years = x_cell_years,
       cell_years_index = tibble(
         cell_id = rep(seq_along(cells), each = n_years),
         year_id = rep(seq_len(n_years), length(cells))))
}

# The covariates of `design` on their own scales at mask cells `cells`, for
# figures and summaries: a tibble of cell_id, year_id (one row per (cell_id,
# year_id), cell-major) and one column per covariate (nets, irs, pop, the
# crops), without the trends
covariate_extract <- function(cells, baseline_year, end_year,
                              design = selection_design()) {
  n_years <- end_year - baseline_year + 1
  cell_rows <- rep(seq_along(cells), each = n_years)
  # cells x years to one value per row, cell-major
  long <- function(x) as.vector(t(x))
  bind_cols(
    tibble(cell_id = cell_rows,
           year_id = rep(seq_len(n_years), length(cells)),
           nets = long(read_padded_cube(net_use_file(design), cells,
                                        baseline_year, end_year)),
           irs = long(read_padded_cube(
             "data/clean/irs_coverage_scaled_cube.tif", cells, baseline_year,
             end_year)),
           pop = long(selection_pop_matrix(cells, baseline_year, end_year,
                                           design))),
    as_tibble(selection_flat(cells)[cell_rows, , drop = FALSE]))
}
