# Selective net use (#78): net use weighted by each net type's selection for
# pyrethroid resistance relative to a pyrethroid-only LLIN, the dynamical
# model's net use covariate (net_use_file() in R/model_covariates.R):
#
#   nets(x, t) = u_pyr(x, t) + w_PBO u_PBO(x, t) + w_dual u_dual(x, t)
#
# with u_pyr the pyrethroid-only net use (LLINs and conventional ITNs weighted
# 0.25, data/clean/net_use_pyrethroid_cube_w0.25.tif) and u_PBO, u_dual the net
# use of PBO and dual-AI nets (data/clean/net_use_pbo_cube.tif,
# net_use_dual_ai_cube.tif), each MITN run 06 use times the group's fraction
# of the net crop (R/prep_net_use_pyrethroid.R), so the sum is that use times
# the weighted fraction. The weights w are the posterior means of
# R/hut_selection_weights.R (outputs/hut_model/selection_weights.csv, West and
# Central Africa An. gambiae); the dual-AI weight, of chlorfenapyr nets, is
# given to all dual-AI nets (pyriproxyfen nets are about 5% of them).
#
# Writes data/clean/net_use_selective_cube.tif (layers nets_<year>,
# 2000-2025). Run after R/prep_net_use_pyrethroid.R and
# R/hut_selection_weights.R.

source("R/packages.R")
source("R/model_covariates.R")

weights <- read_csv("outputs/hut_model/selection_weights.csv",
                    show_col_types = FALSE) %>%
  filter(group == "West and Central Africa An. gambiae")
w <- setNames(weights$w_mean, weights$net_type)

use <- lapply(c(pyrethroid = net_use_pyrethroid_file(selection_design()),
                PBO = "data/clean/net_use_pbo_cube.tif",
                `dual-AI` = "data/clean/net_use_dual_ai_cube.tif"),
              rast)
stopifnot(all(sapply(use, function(u) identical(names(u), names(use[[1]])))),
          w[["pyrethroid"]] == 1)

net_use_selective <- use$pyrethroid +
  w[["PBO"]] * use$PBO +
  w[["dual-AI"]] * use$`dual-AI`
names(net_use_selective) <- names(use$pyrethroid)
terra::writeRaster(net_use_selective, "data/clean/net_use_selective_cube.tif",
                   overwrite = TRUE)
