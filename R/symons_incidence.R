# The effectiveness of pyrethroid-only nets against resistance on clinical
# incidence, by the Malaria Atlas Project's approach of Symons et al., for the
# supplement figure of relative cases averted (R/fig_epi_impact_supplement.R
# symons_conversion and symons): the nets' effect on the log-odds of PfPR
# (ages 2-10) in MAP's geostatistical model (Symons et al. 2025, Lancet 405:2231-2240; its
# form in MAP's 2025 paper on the changing impact of malaria control in
# Africa, Methods), converted to all-age clinical incidence with the ensemble
# of Cameron et al. 2015 (Nature Communications 6:8170), as MAP's
# build.prev.inc() does (Symons et al. 2026, Nature 651:390-396; code at
# gitlab.com/tasminsymons/map-climatechangeimpacts,
# projection_functions/p2i_functions.R). Needs the tidyverse and terra
# (R/packages.R).
#
# MAP's files, shared privately, are in data/raw/map_incidence/:
# post.ensemble.fin.dat (object post.ensemble), pcurve.dat (pcurve) and
# j.num.list (j.num.list), R save() files; pf_seasonality.tif; and
# Baseline_2000_pr_static.tif. Never commit them, or anything that would
# reproduce them, such as their curves or values written to a table

# Symons et al.: the nets' contribution to the log-odds of PfPR is
#   f(ITN, b) (beta_0 + beta_1 (1 - k))
# with ITN net use, b the place's baseline PfPR in 2000 (their 'intrinsic
# transmission potential', Baseline_2000_pr_static.tif), k susceptibility,
# and
#   f(x, b) = (b^0.4 - b^20) x^(1.5 b)
# (interact() in their code), at the posterior means beta_0 = -1.68
# ('ITN_physical') and beta_1 = 0.78 ('ITN_insecticidal_penalty'), SDs 0.11
# and 0.12, from the PMI paper's appendix: a net keeps 54% of its effect at
# k = 0, as the paper on the impact of malaria control reports
symons_beta <- c(physical = -1.68, penalty = 0.78)
symons_beta_sd <- c(physical = 0.11, penalty = 0.12)
symons_itn_shape <- function(use, b) {
  (b^0.4 - b^20) * use^(1.5 * b)
}

# On the log-odds the effectiveness doesn't depend on use; on incidence it
# does, so the nets are taken at 43% use, the mean use over the 3 years after
# the campaign in our simulations (use_mean of the 30,720 campaign runs in
# temporary/hut_model/sim/runs, R/net_sim_runs.R)
symons_use <- 0.43

# PfPR with nets at `use` and susceptibility k, in a place of PfPR p0
# without nets and baseline b. p0 is our PfPR in 2000
# (data/clean/pfpr_2000.tif), as Fig. 5's prevalence bands are; b is Symons
# et al.'s
symons_prevalence <- function(p0, k, b, use = symons_use,
                              beta = symons_beta) {
  plogis(qlogis(p0) + symons_itn_shape(use, b) *
           (beta[["physical"]] + beta[["penalty"]] * (1 - k)))
}

# MAP's seasonality (pf_seasonality.tif: each place's weight s on the high
# seasonality curves, below) and baseline PfPR (b), on our 5 km grid
# (data/clean/pfpr_2000.tif): the same rows, columns and resolution, their
# origin less than 0.003 of a cell from ours, so taken cell for cell
symons_raster <- function(file) {
  map <- rast(file.path("data/raw/map_incidence", file))
  grid <- rast("data/clean/pfpr_2000.tif")
  stopifnot(compareGeom(map, grid),
            all(abs(as.vector(ext(map)) - as.vector(ext(grid))) <
                  0.003 * res(grid)[1]))
  ext(map) <- ext(grid)
  map
}
symons_seasonality <- symons_raster("pf_seasonality.tif")
symons_baseline <- symons_raster("Baseline_2000_pr_static.tif")

# The Cameron et al. ensemble: clinical incidence (cases per person per year,
# detectable by daily active case detection) against PfPR (2-10), at 100 PfPR
# from 0 to 1, for each of 1000 members, by age group (0-4, 5-14, 15 and
# over), seasonality (low or high), treatment (low or high) and history (a
# steady EIR, or one that fell by 90% over the past five years)
load("data/raw/map_incidence/post.ensemble.fin.dat")
load("data/raw/map_incidence/pcurve.dat")
cameron_pfpr <- seq(0, 1, length.out = 100)
# build.prev.inc() holds each curve flat above its 60th PfPR (0.596), "to
# avoid spurious nonmonotonicities"
cameron_flat_above <- 60

# MAP's realisations of the ensemble (j.num.list): build.prev.inc() takes
# each of its 12 curves (age group x seasonality x history, at low
# treatment) from one member, given for realisation r by the r-th block of 12
# of j.num.list; 1666 complete blocks (members x realisations)
load("data/raw/map_incidence/j.num.list")
cameron_realisations <- length(j.num.list) %/% 12
cameron_members <- matrix(j.num.list[seq_len(12 * cameron_realisations)], 12)
# the row of a curve in a block, in build.prev.inc()'s order: by age group,
# then low seasonality after a decline, low steady, high after a decline,
# high steady
cameron_curve_row <- function(age, season, history) {
  4 * (match(age, c("infants", "children", "adults")) - 1) +
    2 * (season == "highseason") + (history == "") + 1
}

# Stand-in for what build.prev.inc() reads and we don't have: MAP's
# population rasters by age group, which weight the age groups' incidence.
# Here sub-Saharan Africa's approximate fractions in 2025 (UN World Population
# Prospects 2024, rounded)
symons_age_fractions <- c(infants = 0.15, children = 0.27, adults = 0.58)

# All-age clinical incidence at PfPR p and seasonality s, as build.prev.inc()
# makes each age group's, at low treatment:
#  - each curve the mean over `realisations` of the member it takes in each
#    (one realisation for one draw of the ensemble; all for the point
#    curves), held flat above PfPR 0.596;
#  - the low and high seasonality curves weighted 1 - s and s;
#  - the curves after a 90% decline weighted by decline = 1 / pcurve(p),
#    between 0 and 1, the steady ones by 1 - decline. pcurve is at most 0.14,
#    so decline is 1 at every PfPR: only the curves after a decline count;
# and the age groups weighted by symons_age_fractions, which sum to 1
cameron_incidence <- function(realisations = seq_len(cameron_realisations)) {
  all_ages <- function(season, history) {
    curves <- post.ensemble[[paste0(season, ".lowtreatment", history)]]
    by_age <- sapply(names(symons_age_fractions), function(age) {
      members <- cameron_members[cameron_curve_row(age, season, history),
                                 realisations]
      x <- rowMeans(curves[[age]][, members, drop = FALSE])
      x[-seq_len(cameron_flat_above)] <- x[cameron_flat_above]
      x
    })
    drop(by_age %*% symons_age_fractions)
  }
  low_declined <- all_ages("lowseason", ".90dec")
  high_declined <- all_ages("highseason", ".90dec")
  low_steady <- all_ages("lowseason", "")
  high_steady <- all_ages("highseason", "")
  function(p, seasonality) {
    at <- function(curve) approx(cameron_pfpr, curve, p)$y
    decline <- pmin(pmax(1 / at(pcurve), 0), 1)
    decline * ((1 - seasonality) * at(low_declined) +
                 seasonality * at(high_declined)) +
      (1 - decline) * ((1 - seasonality) * at(low_steady) +
                         seasonality * at(high_steady))
  }
}
symons_incidence <- cameron_incidence()

# Our PfPR in 2000 as the effectiveness takes it: at most 0.596, above which
# build.prev.inc() holds incidence flat, and at least 0.001. Above 0.596,
# nets would avert no cases until they brought PfPR below it (and none at
# all at 60% use above about 0.77), an artefact of the truncation, so a place
# above it takes the curve at 0.596. At zero PfPR there are no cases to avert.
# The baseline b is floored at 0.001 likewise: at zero, nets would have no
# effect
symons_pfpr <- function(p0) {
  pmin(pmax(p0, 0.001), cameron_pfpr[cameron_flat_above])
}

# e(k): the fraction of the clinical cases that a pyrethroid-only net at `use`
# averts that it keeps at susceptibility k, in a place of PfPR p0 in 2000,
# seasonality s and baseline b:
#   e(k) = [I(p0) - I(P(k))] / [I(p0) - I(P(1))]
# with I the all-age incidence and P(k) PfPR with nets (symons_prevalence())
symons_effectiveness <- function(k, p0, seasonality, baseline,
                                 incidence = symons_incidence,
                                 use = symons_use, beta = symons_beta) {
  p0 <- symons_pfpr(p0)
  b <- pmax(baseline, 0.001)
  none <- incidence(p0, seasonality)
  (none - incidence(symons_prevalence(p0, k, b, use, beta), seasonality)) /
    (none - incidence(symons_prevalence(p0, 1, b, use, beta), seasonality))
}

# each place's curve at susceptibilities k: places (p0, seasonality,
# baseline) x k, computed a chunk of places at a time to keep memory down
symons_curves <- function(p0, k, seasonality, baseline, chunk_size = 1e5,
                          ...) {
  chunks <- split(seq_along(p0), ceiling(seq_along(p0) / chunk_size))
  do.call(rbind, lapply(chunks, function(rows) {
    place <- rep(rows, times = length(k))
    matrix(symons_effectiveness(rep(k, each = length(rows)), p0[place],
                                seasonality[place], baseline[place], ...),
           length(rows))
  }))
}
