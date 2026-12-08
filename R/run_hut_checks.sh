#!/bin/bash
# The post-fit analyses of the final hut model, in order: leave-one-out PITs (PSIS, then integrated where Pareto k > 0.7),
# the check panel and its figures, prior against posterior, the fit figures, the East's net draws (R/net_sim_setup.R
# nets east, which the composition figure against Churcher et al. (2024) and the simulations' design need), the
# composition figures, and the k-form comparison.
# Run from the repository root: figures in figures/hut_model, statistics and each step's log in outputs/hut_model,
# large outputs and the tables the steps pass on in temporary/hut_model. The R jobs run in a memory-capped
# scope; the check panel takes about 30 minutes with CORES=4.
#   bash R/run_hut_checks.sh
set -euo pipefail
LOGS=outputs/hut_model; mkdir -p "$LOGS"
run() { systemd-run --user --scope -q -p MemoryMax=6G -p CPUQuota=300% Rscript "R/$1" "${@:2}"; }
for s in "check_hut_model.R loo" "check_hut_model.R panel" fig_hut_check_panel.R fig_hut_prior_post.R fig_hut_fit.R \
         "net_sim_setup.R nets east" fig_hut_net_composition.R fig_hut_kform.R; do
  echo "=== $s"; log=$(echo "${s/.R/}" | tr ' ' _)
  run $s 2>&1 | tee "$LOGS/$log.log"   # word splitting passes a script's arguments
done
