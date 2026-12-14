# Hazard model of the hut trials, and Fig. 5 (#75): running the analysis

The joint model of experimental hut trials and the bioassays of their mosquitoes, which gives the killing, feeding
and entry of pyrethroid-only, PBO and dual-AI nets against bioassay mortality k, and the transmission simulations
that turn it into Fig. 5. The model, its figures, the comparison of k forms and the simulations are described in the
supplement notes (not in git).

Run every script from the repository root. `R/hut_model_functions.R` sets `HUT_TMP`, the repository's
`temporary/hut_model/` (large outputs, not in git: model data, fits, marginal likelihoods, simulations, and the tables
one step passes to the next, in `results/` and `fig5/`), and makes its folders; `FIGS` (the supplement's hazard-model
figures, in git: `figures/hut_model/`); and `STATS` (the statistics and logs the documents quote, not in git:
`outputs/hut_model/`). `write_step()` writes a table passed between steps to `temporary/hut_model/` and a copy to
`outputs/` for the documents; the next step reads it from `temporary/hut_model/` (`step_file()`). The fits are `final`
(the final model) and the five k-form fits in `KFORM_FITS`. Run R jobs in a memory-capped scope (`systemd-run --user
--scope -p MemoryMax=...`). Most scripts run one stage per call, named by their first argument; each script's header
lists its stages.

## 1. Data (`R/prep_hut_data.R`)

Inputs, in `data/raw/hut_trials/`: the tables extracted from the trial reports (`extraction/`, with the feeding and
entry counts in `extraction/feeding/`), the decisions taken on them (`decisions/`), the product index, survey weights
of products within net types, and Churcher et al.'s (2024) medians (`churcher_scenario.csv`); and in
`data/raw/churcher2024/`, their net parameter tables and outcome stacks (with a README of their sources). None of
these is in git (see below). `doc/hut_model_data_fields.md` lists the model data fields.

1. `Rscript R/prep_hut_data.R tables`: trials, arms, bioassays, products, and feeding and entry counts ->
   `temporary/hut_model/model_data/tables/`.
2. `Rscript R/prep_hut_data.R nearby`: the nearby IR cube bioassays (within 25 km and 3 years of each hut site) ->
   `tables/nearby.csv`.
3. `Rscript R/prep_hut_data.R model_data`: the model data of the final fit and the k-form fits ->
   `temporary/hut_model/model_data/<fit>.rds`.

`Rscript R/prep_hut_data.R product_weights` writes `data/raw/hut_trials/survey_product_weights.csv` from the DHS/MIS
survey nets.

## 2. Model (`R/hut_model.R`, `R/fit_hut_model.R`)

The model is in greta: `R/hut_model.R` (`hut_model(d)`), with its greta extensions (the beta-binomial with an
intra-class correlation, in `R/functions.R` and shared with the IR cube model, the negative binomial on the log scale
and the B-spline basis as greta operations) and its sampler. Its one choice is the k form (`k_form`: spline, linear, Churcher et al. fixed or refitted, Nash et al.
logistic), for the k-form comparison; feeding and entry drop out of fits whose data have no such counts. The sampler
is greta's `hmc()` (4 chains, 1000 warm-up iterations, 30-60 leapfrog steps, a few variables started near the
posterior). The scripts start greta through `R/greta_setup.R` (`start_greta()`), which needs greta at or after
`43f9c52` (0.6.0.9000) and its python environment (`doc/cv_run_plan.md`, section 1). `Rscript
R/check_greta_distributions.R` checks the two custom distributions against R's densities.

- `Rscript R/fit_hut_model.R fit <fit>` (2000 draws per chain) -> `temporary/hut_model/fits/<fit>.rds`.
- Stepping-stone marginal likelihood: `Rscript R/fit_hut_model.R rung <fit> <k>` for each of the 20 power
  posteriors at t = ((k - 1)/20)^3 (600 draws per chain), then `Rscript R/fit_hut_model.R ml <fit>` to sum them ->
  `temporary/hut_model/ml/<fit>.csv`.
- On RunPod: `run_pod_job.sh`'s `hut_fits` jobs run a list of fits (with `--ml`, each with its stepping-stone rungs
  and their sum), several at a time; `irpod hut-sync` uploads the model data and `irpod hut-fetch` the results
  (`docker/README.md`). A fit or rung needs about 2.4 cores.
- `Rscript R/hut_selection_weights.R`: the selection weights of PBO and dual-AI nets relative to pyrethroid-only
  LLINs from the final fit (#78) -> `outputs/hut_model/selection_weights.csv`, which `R/prep_net_use_selective.R`
  turns into the IR cube's net use covariate.

## 3. Checks and supplement figures

`bash R/run_hut_checks.sh` runs, in order (the checks use `CORES` workers, default 4 as for the final outputs; their
random numbers depend on it):

1. `R/check_hut_model.R loo`: leave-one-out PITs of every count, by PSIS where Pareto k <= 0.7 and by integrated
   leave-one-out elsewhere.
2. `R/check_hut_model.R panel`: new-trial posterior predictive checks: 51 primary tests with a familywise min-p
   threshold, calibrated on 500 simulated datasets, and 355 exploratory tests, flagged at p < 0.05. Figures:
   `R/fig_hut_check_panel.R` (grids of the primary and of the exploratory tests).
3. `R/fig_hut_prior_post.R` (prior against posterior; the priors simulated from the model with greta's `calculate()`),
   `R/fig_hut_fit.R` (fit, population deviation, resistance and age figures), `R/net_sim_setup.R nets east` (the
   East's net draws, which the next figure and the simulations' design need) and `R/fig_hut_net_composition.R`
   (composition of feeding attempts against k and net age, and against Churcher et al. 2024).
4. `R/fig_hut_kform.R`: the k-form comparison (the evidence table and the panels).

Outputs: figures in `figures/hut_model/` (PNG, in git; listed in the supplement notes), statistics and each
script's log in `outputs/hut_model/`; the PITs, the check panel's tests and the k-form evidence, which later steps
read, in `temporary/hut_model/results/`. `R/hut_model_functions.R` holds the model in R for simulation (`model_sim()`),
and the count statistics, count simulations and PIT summaries the checks share.

## 4. Simulations and Fig. 5

`R/net_sim_functions.R` holds every simulation setting, with its source, the malariasimulation runs
(`malsim_parameters()`) and the effectiveness curves from the emulator.

- Set-up (`R/net_sim_setup.R`): `nets <east | west>` makes the nets of each region from the hut model; `design` writes
  the design (its Sobol sequences from spacefillr), taking the history's nets from both regions' nets.
- The simulations (`R/net_sim_runs.R`): `burn_in <burn_in>` runs one burn-in and its branches; they were run on seven
  RunPod pods (`run_pod_job.sh`'s `sims` jobs, which set `SIM_STATE_DIR` for the burn-in states; `irpod sim-sync`
  uploads the design and `irpod sim-fetch` copies the results to `temporary/hut_model/sim`; `docker/README.md`).
  `no_nets` runs the simulations without nets.
- `bash R/run_fig5.sh` then runs: `R/net_sim_emulator.R fit` (the emulator), `R/net_sim_emulator.R curves` for each
  region; `R/fig_epi_impact_supplement.R net_decay` (the decay of the nets against its approximation for
  malariasimulation); `R/net_sim_emulator.R ratio_panel` (the data of Fig. 5's ratio panel);
  `R/fig_epi_impact_supplement.R ratio_churcher` (Fig. 5's ratio panel on its own, with the ratio under Churcher et
  al.'s nets dashed); `R/fig_ento_epi_impact.R`, which writes Fig. 5 (one map) and the two-map figure;
  `R/fig_epi_impact_supplement.R tornado`; and `R/fig_epi_impact_supplement.R sensitivity_maps`. Figures:
  `figures/epi_impact.png` (Fig. 5) and `figures/epi_impact/` (`epi_impact_pinned.png`, `tornado.png`,
  `sensitivity_dual_decay_map.png`, `sensitivity_churcher_nets_map.png`, `ratio_churcher_nets.png`,
  `emulator_validation.png`, `net_decay.png`); the logs and tables the docs quote: `outputs/epi_impact/`; the large
  intermediates: `temporary/hut_model/sim/`, `temporary/hut_model/fig5/`. The break-even and the maps' classes are in
  `R/net_effectiveness.R`; the maps' probabilities, the fraction of the population at risk in each class and the map
  panel, which Fig. 5, the tornado and the sensitivity maps use, in `R/cost_effective_maps.R`; the ratio panel's
  drawing in `R/ratio_panel.R`.

## Not in the repository

- Outputs: model data, fits, marginal likelihoods, simulations and the tables passed between steps
  (`temporary/hut_model/`); statistics and logs (`outputs/hut_model/`, `outputs/epi_impact/`).
- The data of the hut-trial model and of Fig. 5, under `data/raw/` like all the analysis's data: the hut-trial
  tables and decisions (`data/raw/hut_trials/`: `extraction/`, `extraction/feeding/`, `decisions/`,
  `product_index.csv`, `survey_product_weights.csv`, `churcher_scenario.csv`), Churcher et al.'s (2024) net parameter
  tables and outcome stacks (`data/raw/churcher2024/`, with its README) and the net costs of Fig. 5's break-even
  (`data/raw/costs/net_costs.csv`). Which of them go on GitHub is to be decided.
- Third-party data, read from the repository root's `data/` and `outputs/` (run from a checkout that
  holds the IR cube's data and outputs): the IR cube bioassay records and raster mask behind the nearby
  bioassays (`data/clean/`), the bioassay overdispersion estimates (`outputs/bioassay_rho_hierarchical.csv`) and the
  DHS/MIS net survey (`data/raw/nets_by_ingredients_20240625.csv`).
- Fig. 5's IR cube inputs, made by the main pipeline (`README.md`): the two-stage model's maps and fit files
  (`outputs/two_stage/`, `temporary/ingredient_weights.RDS`), the rasters in `data/clean/` (including the net-use
  cubes from `R/prep_net_use_pyrethroid.R`) and `data/raw/UNSD — Methodology.csv`.
- The trial reports and papers the extraction tables were read from.
- RunPod credentials: `irpod` uses the AWS CLI profile `runpod` in `~/.aws` (`docker/README.md`).
