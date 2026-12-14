
<!-- README.md is generated from README.Rmd. Please edit that file -->

# Spatiotemporal modelling of the spread of insecticide resistance in Africa

This repo contains models and code to model the evolution and spread of
insecticide resistance among malaria vectors in Africa. It uses a
semi-mechanistic model to predict future levels of resistance across the
continent, fitting closely to resistance data.

The published maps and time series are of the two-stage model: the
dynamical model, corrected by a second-stage geostatistical model of its
residuals (`R/two_stage_maps.R`, `doc/two_stage_plan.md`). The
cross-validation figures and the dynamical model’s own parameters
(e.g. the covariate effects) show the dynamical model separately.

Running order of scripts:

*To be tidied: this may not be the correct order*

1.  packages.R
2.  functions.R
3.  prep_admin.R
4.  prep_country_borders.R
5.  prep_bioassays.R
6.  prep_rasters.R
7.  prep_net_use_pyrethroid.R: also net use of PBO and dual-AI nets
8.  summarise_data.R: the data, and the records each processing step
    removes
9.  prep_faostat.R
10. faostat_trend_model.R: tests of the linear trend in agricultural
    insecticide use on the crop covariates
11. calculate_ingredient_fractions.R
12. fig_illustrate_bioassay_variability.R: the bioassay overdispersion
    rho per insecticide, which the two-stage model and the
    cross-validation read
13. fig_bioassay_variability.R
14. the hut-trial model’s final fit (`doc/hut_model_pipeline.md`),
    then hut_selection_weights.R and prep_net_use_selective.R: the net
    use covariate, weighted by each net type’s selection (#78), which
    fit_model.R reads
15. fit_model.R
16. drop_stuck_chains.R: leaves out the full fit’s stuck chains
17. summarise_posterior.R
18. predict.R
19. two_stage_maps.R: `prepare`, `fit` 1-9, `map` for the six types not
    in LLINs and `llin_effective`, then `figures`
    (`doc/two_stage_plan.md`). The figure scripts below that show
    predictions read its outputs
20. check_mode_shift.R: the second stage’s one-step shift against exact
    refits
21. in_sample_calibration.R: in-sample coverage, for
    fig_predictive_validation.R
22. the cross-validation: `doc/cv_run_plan.md`, section 3
23. summarise_model_fit.R
24. fig_fit_subset.R
25. visualise_colony_net_bioassay.R
26. fig_admin_maps.R
27. fig_baseline_susceptibility.R
28. fig_bioassay_maps.R
29. fig_covariate_effects.R
30. fig_covariate_maps.R
31. fig_data_distribution.R
32. fig_ir_maps.R
33. fig_ir_map_2025.R
34. fig_ir_map_2000_2030.R
35. fig_ento_epi_impact.R: Fig. 5, as part of `R/run_fig5.sh`, which
    first makes its effectiveness curves from the hut-trial model and
    the transmission simulations. Draws from the two-stage posterior
    (7.3 h and 22.2 GB at peak in one process; preload OpenBLAS, as for
    `two_stage_maps.R`)
36. fig_epi_impact_supplement.R, after `R/run_fig5.sh`: also the stages
    `classes_2025`, `symons_conversion` (which needs MAP’s files, below)
    and `symons`
37. fig_temporal_preds_data.R
38. fig_temporal_preds_net_use.R
39. paper_statistics.R: the paper’s numbers, after all of the above

The scripts that report numbers for the paper also write them to
`outputs/paper_statistics/` and `outputs/epi_impact/`, which are not
committed.

## Data and environment

Not in git: `data/raw/` (the source data), and `data/clean/`, `outputs/`
and `temporary/`, which the scripts write. Each prep script’s header
describes the source data it reads. Two need noting:

- `data/raw/faostat/`: FAOSTAT’s bulk downloads of pesticide use and
  trade, as the header of `R/prep_faostat.R` describes.
- `data/raw/map_incidence/`: the Malaria Atlas Project’s files for the
  comparison with Symons et al. (`R/symons_incidence.R`), shared
  privately and never committed. Only the `symons_conversion` stage of
  `R/fig_epi_impact_supplement.R` reads them.

Scripts that use greta need greta 0.6 in its own R library and Python
environment, set with `R_LIBS` and `RETICULATE_PYTHON`
(`doc/cv_run_plan.md`, section 1). Scripts that draw from the two-stage
fits (`R/two_stage_maps.R` and those after it that read
`outputs/two_stage/maps/`) need OpenBLAS:
`LD_PRELOAD=<path to libopenblas.so.0> OPENBLAS_NUM_THREADS=4`.
`R/in_sample_calibration.R` and `R/fig_temporal_preds_data.R` need more
than 16 GB of memory. The image in `docker/` (`docker/README.md`) has
both set up.
