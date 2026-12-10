# A check of the two custom greta distributions (R/functions.R, R/hut_model.R)
# against R's densities, at fixed values:
#   beta_binomial_icc(size, p, rho, weight)
#       against extraDistr::dbbinom() with shapes p (1 / rho - 1) and (1 - p)
#       (1 / rho - 1), p clipped to [p_floor, 1 - p_floor]; with p 0 and 1,
#       which the clip moves
#   negative_binomial_log(eta, phi, weight)
#       against dnbinom(size = phi, mu = exp(eta)); with eta -30, where greta's
#       own negative binomial gives -Inf
# each at likelihood weights 1 and 0.3 (the log density times the weight). The
# greta log densities are those of the distributions' TensorFlow code, as the
# model evaluates them. Needs greta 0.6 (R/greta_setup.R).
#   Rscript R/check_greta_distributions.R
source("R/hut_model_functions.R")
source("R/greta_setup.R")
start_greta()
source("R/hut_model.R")
tf <- tensorflow::tf

# the log density at x of a greta distribution (the greta array its constructor
# returns), from the distribution's TensorFlow code at its parameters' values
greta_log_density <- function(distribution, x) {
  node <- greta::.internals$greta_arrays$get_node(distribution)$distribution
  parameters <- lapply(node$parameters, function(parameter) {
    tf$constant(parameter$value(), dtype = tf$float64)
  })
  log_density <- node$tf_distrib(parameters, dag = NULL)$log_prob(
    tf$constant(matrix(x), dtype = tf$float64)
  )
  as.numeric(log_density)
}

beta_binomial_values <- data.frame(
  x = c(3, 0, 20, 7),
  size = c(10, 20, 20, 25),
  p = c(0.3, 0, 1, 0.6),
  rho = c(0.1, 0.1, 0.2, 0.4)
)
negative_binomial_values <- data.frame(
  x = c(0, 12, 0, 3),
  eta = c(log(2.5), log(8), -30, 1),
  phi = c(1.3, 0.7, 2, 25)
)
checks <- do.call(
  rbind,
  lapply(c(1, 0.3), function(weight) {
    bb <- beta_binomial_values
    p <- clamp(bb$p, c(p_floor, 1 - p_floor))
    nb <- negative_binomial_values
    rbind(
      data.frame(
        distribution = "beta_binomial_icc",
        x = bb$x,
        weight = weight,
        greta = greta_log_density(
          beta_binomial_icc(bb$size, bb$p, bb$rho, weight = weight),
          bb$x
        ),
        r = weight *
          extraDistr::dbbinom(
            bb$x,
            bb$size,
            p * (1 / bb$rho - 1),
            (1 - p) * (1 / bb$rho - 1),
            log = TRUE
          )
      ),
      data.frame(
        distribution = "negative_binomial_log",
        x = nb$x,
        weight = weight,
        greta = greta_log_density(
          negative_binomial_log(nb$eta, nb$phi, weight = weight),
          nb$x
        ),
        r = weight *
          dnbinom(nb$x, size = nb$phi, mu = exp(nb$eta), log = TRUE)
      )
    )
  })
)
checks$difference <- checks$greta - checks$r
print(checks, digits = 10)
stopifnot(all(is.finite(checks$greta)), max(abs(checks$difference)) < 1e-10)
cat(
  "greta and R log densities agree to",
  signif(max(abs(checks$difference)), 2),
  "\n"
)
