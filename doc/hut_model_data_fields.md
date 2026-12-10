# Model data fields

The fields of `temporary/hut_model/model_data/<fit>.rds`, for the final fit (`final`) and the five k-form fits
(`KFORM_FITS`), written by `R/prep_hut_data.R` (stage `model_data`) and read by `R/hut_model.R`. Every fit has every
field but those of feeding and entering, which only the final fit has. The data tables behind them are in
`temporary/hut_model/model_data/tables/`: `trials.csv` (with each trial's hut design and dominant species), `arms.csv`
(with each arm's feeding and entering counts and experiment block), `bioassays.csv`, `nearby.csv`, `product_key.csv` and
`product_index.csv`.

## Trials, sites and populations
- `T` number of trials
- `S` number of sites
- `site_t[T]` site of each trial
- `era_t[T]` 1: trial before 2015 (early-era shift of exposure and 24 h fraction)
- `fun_t[T]` 1: An. funestus group dominant in the trial (resistance scaling); written for every fit, unused by
  the Churcher and Nash forms
- `east_s[S]` 1: East African site (East PBO fraction, resistance scaling)
- `P` number of populations (trials sharing a bioassay test)
- `year_p[P]` (year - 2015) / 10 of each population
- `site_p[P]` site of each population

## Bioassay mortality structure
- `I` number of pyrethroids (permethrin, deltamethrin, alpha-cypermethrin, lambda-cyhalothrin)
- `ref_i` reference pyrethroid (deltamethrin), whose pyrethroid offset is 0
- `R` number of bioassay regions
- `region_s[S, R]` region of each site, one-hot (unlocated Churcher compilation sites: 1 / R in each region, the mean
  of the regions)
- `free_a[S]` 0: site level fixed at 0 (Ethiopia)
- `free_b[S]` 0: site slope fixed at 0 (Ethiopia; Churcher sites)
- `pop_l[L]`, `pyr_l[L]` population and pyrethroid of each latent (population, pyrethroid) pair, L pairs
- `lat_b[NB]` pair of each trial bioassay, NB bioassays
- `N_b[NB]` mosquitoes tested
- `X_b[NB]` survivors
- `rho_b[NB]` overdispersion of the bioassay's insecticide

## Nearby IR cube bioassays (25 km, within 3 years of a population at the site)
- `NLOC` number of IR cube grid cells
- `W_g[NG, S]` equal weights over the sites of each of NG site groups (a site, or sites tied for nearest)
- `grp_n[NN]`, `loc_n[NN]`, `pyr_n[NN]` group, cell and pyrethroid of each of NN bioassays
- `t_n[NN]` (year - 2015) / 10
- `N_n[NN]` mosquitoes tested
- `X_n[NN]` survivors
- `rho_n[NN]` overdispersion of the bioassay's insecticide

## Hut arms
- `A` number of arms
- `type_a[A]` 0 untreated, 1 pyrethroid-only, 2 PBO, 3 dual-AI
- `trial_a[A]` trial of each arm
- `lat_a[A]` the arm's (population, net pyrethroid) pair (0: untreated)
- `age_a[A]` years of household use of the net
- `n_a[A]` mosquitoes collected
- `has24[A]`, `has72[A]` 1: 24 h / 72 h mortality reported
- `x24[A]`, `x72[A]` survivors at 24 h / 72 h (0 where not reported)
- `NP` number of products
- `prod_a[A]` product of each arm (0: untreated)

## k form and likelihood
- `k_form` the k form: `spline`, `linear`, `churcher_fixed` (Churcher et al., fixed), `churcher_refit` (Churcher et
  al., refitted) or `nash_logistic` (Nash et al. logistic), the names of `KFORM_FITS`. The final fit is `spline`. The
  Churcher and Nash forms have no product effects and no resistance scaling.
- `NBS` number of spline basis functions (12)
- `knots_s[NBS + 4]` clamped knot vector on [0, 1]
- `chf_v[4]` Churcher et al.'s medians: a, b (pyrethroid-only log-logistic), alpha_1, alpha_2 (dual-AI)
- `pbo_likelihood` 1: PBO arms in the likelihood (final); 0: PBO arms carry no likelihood (k-form fits)

## Feeding and entering (final fit only)
- `NBK` number of experiment blocks
- `NF` number of arms with blood-fed counts
- `a_f[NF]`, `blk_f[NF]` arm and block of each
- `n_f[NF]` denominator of the blood-fed fraction (the source's `fed_denominator`)
- `y_f[NF]` blood-fed (alive + dead)
- `NH` number of hut designs for feeding (2: West African; East African with Ifakara)
- `hut_f[NF]` hut design of each feeding observation
- `ND` number of arms with entry counts and hut-nights, in experiment blocks of at least two such arms
- `a_d[ND]`, `blk_d[ND]` arm and block of each
- `y_d[ND]` mosquitoes collected (entered)
- `off_d[ND]` log hut-nights

