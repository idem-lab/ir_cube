# Prior against posterior for every parameter of the final hut model, in groups,
# to judge which sets of parameters the data inform. Per parameter: prior 95%
# interval (light grey line) and mean (mid grey point), posterior 95% interval
# (dark grey thick line) and mean (black point), each parameter on its own axis
# (prior drawn just above). Priors simulated from the model itself
# (greta::calculate() on hut_model()'s parameters, so derived parameters such as
# sigma = sqrt(V s), c_spl and phi_E follow their definitions); product effects
# nu_p = sigma_nu z_p. Posteriors from the fit's summary (nu_p from its draws).
# Left out: standardised random effects (z). Needs greta (R/greta_setup.R).
#   Rscript R/fig_hut_prior_post.R   writes STATS/prior_post.csv,
#                                    FIGS/prior_post_<group>.png
source("R/greta_setup.R")
start_greta(threads = 2)
suppressMessages(library(tidyverse))
source("R/hut_model_functions.R")
source("R/hut_model.R")

# ---- priors from the model ---------------------------------------------------
# the final fit's summary and draws, and the model built on its data
fit <- read_fit()
post_summary <- fit$summary
draws <- fit$draws
sd <- readRDS(file.path(HUT_TMP, "model_data", paste0(FIT, ".rds")))
model_arrays <- hut_model(sd)$draws
# the parameters: not k, the site trajectories, the arms' hazards, or the
# standardised random effects (z_nu kept, for the product effects)
model_arrays <- model_arrays[
  !names(model_arrays) %in%
    c("k", "lev_s", "slope_s", "L72", "lf", "Hn", "Hc", "Hf", "Hd") &
    (!startsWith(names(model_arrays), "z_") | names(model_arrays) == "z_nu")
]
# 40000 prior draws of every parameter, by greta::calculate() on the model's
# arrays (named by their names in hut_model()'s list)
prior_draws <- eval(
  as.call(c(
    quote(greta::calculate),
    lapply(names(model_arrays), as.name),
    nsim = 40000,
    seed = 1
  )),
  model_arrays
)
# a parameter's prior draws, from its summary row name ("name" or "name[i]")
prior_of <- function(row) {
  prior_draws[[sub("\\[.*$", "", row)]][,
    coalesce(as.integer(str_match(row, "\\[(\\d+)\\]")[, 2]), 1L),
    1
  ]
}
pyrethroids <- c(
  "permethrin",
  "deltamethrin",
  "alpha-cypermethrin",
  "lambda-cyhalothrin"
) # the bioassay data's order of the pyrethroids
products <- hut_tables()$index %>% arrange(p)
# ---- the parameters, in groups -----------------------------------------------
# group, label, summary row (or NA: from draws), prior draws
params <- list()
add <- function(group, label, row, prior = prior_of(row), post = NULL) {
  params[[length(params) + 1]] <<- list(
    group = group,
    label = label,
    row = row,
    prior = prior,
    post = post
  )
}
for (r in seq_len(sd$R)) {
  add(
    "Bioassay model",
    sprintf("mu[%d] (region level)", r),
    sprintf("mu[%d]", r)
  )
}
for (r in seq_len(sd$R)) {
  add(
    "Bioassay model",
    sprintf("beta[%d] (region trend)", r),
    sprintf("beta[%d]", r)
  )
}
for (i in setdiff(seq_len(sd$I), sd$ref_i)) {
  add(
    "Bioassay model",
    sprintf("m, %s vs deltamethrin", pyrethroids[i]),
    sprintf("m[%d]", i)
  )
}
for (v in c("sigma_a", "sigma_g", "sigma_d", "sigma_c")) {
  add("Bioassay model", v, v)
}
add("Mortality baseline and error", "alpha (log background hazard)", "alpha")
add("Mortality baseline and error", "sigma_0 (site)", "sigma_0")
add("Mortality baseline and error", "sigma_eps0 (trial)", "sigma_eps0")
add("Mortality baseline and error", "rho_h (beta-binomial ICC)", "rho_h")
for (t in 1:4) {
  add(
    "Mortality baseline and error",
    sprintf(
      "beta_f[%s] (24 h fraction)",
      c("untreated", "pyrethroid-only", "PBO", "dual-AI")[t]
    ),
    sprintf("beta_f[%d]", t)
  )
}
for (t in 1:3) {
  add(
    "Mortality baseline and error",
    sprintf(
      "gamma_f[%s] (aged, 24 h fraction)",
      c("pyrethroid-only", "PBO", "dual-AI")[t]
    ),
    sprintf("gamma_f[%d]", t)
  )
}
add("Mortality baseline and error", "sigma_f (trial, 24 h fraction)", "sigma_f")
add("Mortality baseline and error", "mu_f (early era, 24 h fraction)", "mu_f")
add("Exposure and products", "sigma_x (site)", "sigma_x")
add("Exposure and products", "sigma_epsx (trial)", "sigma_epsx")
add("Exposure and products", "mu_x (early era)", "mu_x")
add("Exposure and products", "sigma_nu (products)", "sigma_nu")
for (q in seq_len(sd$NP)) {
  add(
    "Exposure and products",
    sprintf("nu: %s", str_trunc(products$product[q], 40)),
    NA,
    prior_of("sigma_nu") * prior_of(sprintf("z_nu[%d]", q)),
    draws$sigma_nu * draws$z_nu[, q]
  )
}
for (j in seq_len(sd$NBS)) {
  add(
    "Pyrethroid curve and decay",
    sprintf("c_spl[%d] (log hazard, spline)", j),
    sprintf("c_spl[%d]", j)
  )
}
for (t in 1:3) {
  add(
    "Pyrethroid curve and decay",
    sprintf("T_half, %s (years)", c("pyrethroid", "PBO", "chlorfenapyr")[t]),
    sprintf("T_half[%d]", t)
  )
}
add("Net types", "eta_chl (chlorfenapyr hazard)", "eta_chl")
add("Net types", "ell_B (PBO net pyrethroid level)", "ell_B")
add("Net types", "phi (PBO fraction, shared)", "phi")
add("Net types", "delta_E (East deviation, logit PBO fraction)", "delta_E")
add("Net types", "phi_E (PBO fraction, East)", "phi_E")
for (j in 1:4) {
  add(
    "Resistance scaling",
    sprintf("lr_main: %s", c("feeding", "entering", "East", "An. funestus")[j]),
    sprintf("lr_main[%d]", j)
  )
}
add("Feeding", "lam_fed (pyrethroid)", "lam_fed")
add("Feeding", "lam_fed_c (chlorfenapyr)", "lam_fed_c")
add("Feeding", "zeta_fc, pyrethroid power", "zeta_fc[1]")
add("Feeding", "zeta_fc, chlorfenapyr power", "zeta_fc[2]")
for (h in seq_len(sd$NH)) {
  add(
    "Feeding",
    sprintf("alpha_f[%d] (log baseline, hut design)", h),
    sprintf("alpha_f[%d]", h)
  )
}
add("Feeding", "sigma_0f (site)", "sigma_0f")
add("Feeding", "sigma_eps0f (trial)", "sigma_eps0f")
for (h in seq_len(sd$NH)) {
  add(
    "Feeding",
    sprintf("rho_fed[%d] (beta-binomial ICC)", h),
    sprintf("rho_fed[%d]", h)
  )
}
add("Entering", "lam_det (pyrethroid)", "lam_det")
add("Entering", "lam_det_c (chlorfenapyr)", "lam_det_c")
add("Entering", "zeta_dc, pyrethroid power", "zeta_dc[1]")
add("Entering", "zeta_dc, chlorfenapyr power", "zeta_dc[2]")
add("Entering", "mu_c0 (log baseline)", "mu_c0")
add("Entering", "sigma_c0 (block)", "sigma_c0")
add("Entering", "sigma_cs (site)", "sigma_cs")
add("Entering", "sigma_ct (trial)", "sigma_ct")
add("Entering", "isp_det (1 / sqrt(NB size))", "isp_det")
# ---- table and figures -------------------------------------------------------
# each parameter's prior and posterior mean and 95% interval
prior_post <- map_dfr(params, function(param) {
  post <- if (!is.na(param$row)) {
    post_summary[param$row, c("mean", "2.5%", "97.5%")]
  } else {
    c(mean(param$post), quantile(param$post, c(0.025, 0.975)))
  }
  tibble(
    group = param$group,
    label = param$label,
    pr_m = mean(param$prior),
    pr_lo = quantile(param$prior, 0.025),
    pr_hi = quantile(param$prior, 0.975),
    po_m = post[[1]],
    po_lo = post[[2]],
    po_hi = post[[3]]
  )
}) %>%
  # posterior / prior 95% width
  mutate(shrink = (po_hi - po_lo) / (pr_hi - pr_lo))
write_csv(prior_post, stat_file("prior_post.csv"))
# one figure per group
for (group_name in unique(prior_post$group)) {
  group_rows <- prior_post %>%
    filter(group == group_name) %>%
    mutate(label = factor(label, rev(unique(label))))
  fig <- ggplot(group_rows, aes(y = 1)) +
    geom_segment(
      aes(x = pr_lo, xend = pr_hi, y = 1.6, yend = 1.6),
      colour = grey(0.8),
      linewidth = 0.8
    ) +
    geom_point(aes(x = pr_m, y = 1.6), colour = grey(0.55), size = 1.8) +
    geom_segment(
      aes(x = po_lo, xend = po_hi, yend = 1),
      colour = grey(0.3),
      linewidth = 2.2
    ) +
    geom_point(aes(x = po_m), colour = "black", size = 2) +
    scale_y_continuous(limits = c(0.6, 2)) +
    facet_wrap(~label, ncol = 1, scales = "free_x", strip.position = "left") +
    labs(x = NULL, y = NULL, title = group_name) +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      strip.text.y.left = element_text(angle = 0, hjust = 1),
      strip.placement = "outside",
      panel.spacing.y = unit(0.15, "lines")
    )
  ggsave(
    fig_file(paste0(
      "prior_post_",
      str_replace_all(tolower(group_name), "[^a-z]+", "_"),
      ".png"
    )),
    fig,
    width = 7,
    height = 0.9 + 0.42 * nrow(group_rows),
    dpi = 200,
    bg = "white",
    limitsize = FALSE
  )
}
options(width = 200)
print(
  prior_post %>%
    mutate(across(where(is.numeric), ~ signif(.x, 2))) %>%
    as.data.frame()
)
