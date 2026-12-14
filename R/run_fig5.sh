#!/usr/bin/env bash
# Fig. 5 from the simulations and the final hut-model fit, after the simulations: the emulator of the simulations
# (R/net_sim_emulator.R fit), each region's effectiveness curves (curves), the ratio panel's data (ratio_panel), the
# decay figure and the ratio panel with Churcher et al. nets (R/fig_epi_impact_supplement.R net_decay, ratio_churcher),
# Fig. 5 and the two-map figure (R/fig_ento_epi_impact.R), the sensitivity tornado and the maps under its dual-AI decay
# and Churcher et al. nets items (R/fig_epi_impact_supplement.R tornado, sensitivity_maps). Needs each region's net
# draws (R/net_sim_setup.R nets, which the design also needs, so they run before the simulations), the simulations in
# temporary/hut_model/sim (R/net_sim_setup.R design, R/net_sim_runs.R burn_in; on RunPod) and those without nets
# (R/net_sim_runs.R no_nets). Each step runs in a memory-capped scope. The emulator and curves run with OpenBLAS
# (OPENBLAS, the library's path; reference BLAS is about ten times slower). The figure script reads its caches in temporary/ where they match their inputs, and
# otherwise computes them, which takes 7.3 h and 22.2 GB at peak for the draws of the two-stage posterior: so it runs with 26 GB.
# Figures: figures/epi_impact.png (Fig. 5) and figures/epi_impact/; the logs and tables the docs quote:
# outputs/epi_impact/; the large intermediates: temporary/hut_model/sim and fig5.
#   bash R/run_fig5.sh   (from the repository root)
set -euo pipefail
logs=outputs/epi_impact
mkdir -p "$logs"
openblas=${OPENBLAS:-$HOME/.local/share/r-miniconda/envs/r-reticulate/lib/libopenblas.so.0}
run() { systemd-run --user --scope -q -p MemoryMax=10G -p CPUQuota=400% "$@"; }
blas() { run env LD_PRELOAD="$openblas" OPENBLAS_NUM_THREADS=4 "$@"; }
blas Rscript R/net_sim_emulator.R fit > "$logs/fig5_emulator.log" 2>&1
for region in east west; do
  blas Rscript R/net_sim_emulator.R curves $region > "$logs/fig5_curves_$region.log" 2>&1
done
run Rscript R/fig_epi_impact_supplement.R net_decay > "$logs/fig5_net_decay.log" 2>&1
run Rscript R/net_sim_emulator.R ratio_panel > "$logs/fig5_ratio_panel.log" 2>&1
blas Rscript R/fig_epi_impact_supplement.R ratio_churcher > "$logs/fig5_ratio_churcher.log" 2>&1
systemd-run --user --scope -q -p MemoryMax=26G -p CPUQuota=800% \
  env LD_PRELOAD="$openblas" OPENBLAS_NUM_THREADS=8 Rscript R/fig_ento_epi_impact.R > "$logs/fig5_render.log" 2>&1
run Rscript R/fig_epi_impact_supplement.R tornado > "$logs/fig5_tornado.log" 2>&1
run Rscript R/fig_epi_impact_supplement.R sensitivity_maps > "$logs/fig5_sensitivity_maps.log" 2>&1
echo "done $(date '+%H:%M %Z')"
