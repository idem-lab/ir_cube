# The selection weights of PBO and dual-AI nets relative to pyrethroid-only
# LLINs (#78), for the dynamical model's net-use covariate, from the final
# hut-model fit (R/hut_model.R, scaled hazards, spline k form), counting
# mortality only.
#
# The dynamical model's fitness ratio of resistant to susceptible mosquitoes is
# 1 + beta x, x the covariate. A mosquito meeting a net of type j and age a
# survives it with probability exp(-H_j(k, a)), H_j the net's killing hazard
# with bioassay mortality k: k = 0 for resistant mosquitoes, k = 1 for
# susceptible. With net use u, the fitness ratio is
#   (1 - u (1 - exp(-H_j(0, a)))) / (1 - u (1 - exp(-H_j(1, a))))
#     = 1 + u D_j(a) + O(u^2),   D_j(a) = exp(-H_j(0, a)) - exp(-H_j(1, a)),
# so a net of type j adds D_j to the covariate per unit use. Averaged over the
# ages of nets in use, exponential with mean TAU (the simulations' retention,
# mean 2.1 years), D_j = integral of D_j(a) exp(-a / TAU) / TAU da, and the
# weight is w_j = D_j / D_pyr, 1 for pyrethroid-only LLINs.
#
# The net hazards (R/hut_model.R, scaled_hazards(), killing outcome), at a
# trial with no site, trial or product effect after 2014 (exposure 1):
#   G(k)          = g(1) (g(k) / g(1))^psi, the pyrethroid hazard of a new net,
#                   g the spline (log g(0) = c_spl[1], log g(1) = c_spl[12]) and
#                   psi the scaling of East Africa and An. funestus
#   pyrethroid    H(k, a) = G(k) d_pyr(a)
#   PBO           H(k, a) = ell_B G(k) d_pyr(a) + phi (g(1) - G(k)) d_PBO(a)
#   dual-AI       H(k, a) = G(k) d_pyr(a) + eta_chl d_chl(a)
# with d_x(a) = 2^(-a / T_x). The hut background hazard (handling) is left
# out. One weight per draw; by region and species group, as psi and phi vary.
#
#   Rscript R/hut_selection_weights.R [fit]
# fit defaults to temporary/hut_model/fits/final.rds. Writes
# outputs/hut_model/selection_weights.csv: one row per net type and group
# (West and Central Africa An. gambiae, East Africa An. gambiae, and An.
# funestus of each), the posterior mean, median and 95% interval of w over
# the draws, and the median and 95% interval of D (the survival difference,
# averaged over net age). R/prep_net_use_selective.R takes the posterior means
# of West and Central Africa An. gambiae (the groups differ by under 0.05).
source("R/hut_model_functions.R")
args <- commandArgs(TRUE)
fit_file <- if (length(args)) {
  args[1]
} else {
  file.path(HUT_TMP, "fits", "final.rds")
}
TAU <- 2.1

draws <- readRDS(fit_file)$draws
c_spl <- draws$c_spl
log_g0 <- c_spl[, 1]
log_g1 <- c_spl[, ncol(c_spl)]
T_half <- draws$T_half
lr_main <- draws$lr_main # feeding, entry, East, An. funestus

# net age: midpoints of 0.01-year steps to 40 years, weighted by the
# exponential density of the ages of nets in use
step <- 0.01
age <- seq(step / 2, 40, by = step)
age_weight <- exp(-age / TAU) / TAU * step
decay_of <- function(x) 2^(-outer(1 / T_half[, x], age)) # draws x ages

d_pyr <- decay_of(1)
d_pbo <- decay_of(2)
d_chl <- decay_of(3)

groups <- expand.grid(east = 0:1, funestus = 0:1)
groups$group <- paste(
  ifelse(groups$east == 1, "East Africa", "West and Central Africa"),
  ifelse(groups$funestus == 1, "An. funestus", "An. gambiae")
)

summarise_draws <- function(x) {
  quantile(x, c(0.5, 0.025, 0.975), names = FALSE)
}

rows <- lapply(seq_len(nrow(groups)), function(i) {
  east <- groups$east[i]
  funestus <- groups$funestus[i]
  psi <- exp(lr_main[, 3] * east + lr_main[, 4] * funestus)
  g1 <- exp(log_g1)
  G <- function(k) {
    if (k == 1) g1 else g1 * exp(psi * (log_g0 - log_g1))
  }
  phi <- plogis(qlogis(draws$phi) + draws$delta_E * east)
  hazard <- list(
    pyrethroid = function(k) G(k) * d_pyr,
    PBO = function(k) draws$ell_B * G(k) * d_pyr + phi * (g1 - G(k)) * d_pbo,
    `dual-AI` = function(k) G(k) * d_pyr + draws$eta_chl * d_chl
  )
  # D: the age-averaged survival difference, resistant less susceptible
  D <- sapply(hazard, function(H) {
    (exp(-H(0)) - exp(-H(1))) %*% age_weight
  })
  data.frame(
    group = groups$group[i],
    net_type = names(hazard),
    t(sapply(names(hazard), function(j) {
      w <- D[, j] / D[, "pyrethroid"]
      c(mean(w), summarise_draws(w), summarise_draws(D[, j]))
    }))
  )
})
out <- do.call(rbind, rows)
names(out)[-(1:2)] <- c(
  "w_mean",
  "w_median",
  "w_lower",
  "w_upper",
  "D_median",
  "D_lower",
  "D_upper"
)
rownames(out) <- NULL
dir.create(STATS, recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path(STATS, "selection_weights.csv"), row.names = FALSE)
print(out, digits = 2)
