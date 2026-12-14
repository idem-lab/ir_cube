# Running fits on RunPod

One greta fit (the full fit or one CV fold) per RunPod CPU pod. The run recipe
(which folds, inits, post-processing) is in `doc/cv_run_plan.md`. The
hut-trial model's fits and the simulations behind Fig. 5 (#75) run on the
same image and volume, several R processes per pod: see "The hut-trial model
and its simulations" below.

## Image

`docker/Dockerfile`: rocker/geospatial 4.6.1, R packages from a dated posit
snapshot, greta at `282944f`, python 3.12 with TensorFlow 2.21 and TensorFlow
Probability 0.25 (`docker/requirements.txt`), malariasimulation 3.0.1 (at
`d315a6c`, for the simulations behind Fig. 5), spacefillr 0.4.0 (the
simulations' Sobol design), OpenBLAS, and sshd taking the
key RunPod passes in `PUBLIC_KEY` (`docker/entrypoint.sh`), with
`run_pod_job.sh`. It holds software only; the code is
downloaded per job and the data live on the network volume. Checked against the local
greta 0.6 setup: `R/check_dynamical_model.R` agreed to every digit.

The image in use is `ghcr.io/goldingn/ir_cube-runpod:latest` (public). To
rebuild, run `.github/workflows/runpod-image.yml` by hand, which pushes
`ghcr.io/<owner>/ir_cube-runpod:<tag>` and `:<short sha>`:

```bash
gh workflow run runpod-image.yml --ref <branch> -f tag=latest
```

or build it locally and push it with `docker build -f docker/Dockerfile .`
and `docker push`.

## Pods and volume

A network volume, mounted at `/workspace`: `ir-cube-insample` (id
`3jvlrzir9v`, EU-RO-1, 20 GB, about $1.40 a month), the `volume` of
`docker/irpod`. Under `/workspace/ir_cube/`: `data/`,
`temporary/` (the RDS inputs),
`outputs/` (`bioassay_rho*.csv`) and `jobs/`; for the hut-trial model,
`hut_model/model_data/` and `net_sim/`. Pods must be in EU-RO-1 to
mount it, and `irpod` uses EU-RO-1's S3 endpoint.

| pod | threads | one fit, 4 chains, 2000 + 3000 | cost per fit |
|---|---|---|---|
| cpu5c, 8 vCPU, 16 GB (default) | 8 | 3.7 h (measured) | about $1.05 |
| cpu5c, 16 vCPU, 32 GB | 16 | about 3 h | about $1.70 |

cpu5c capacity in EU-RO-1 can run out (32 vCPU once); cpu3c is the fallback.
More chains with fewer samples each did not pay off: warmup dominates.

## Jobs

Routine runs need no ssh. Each job is given when its pod is created, its log
is the pod's log, and its results are on the volume. Data go to and from the
volume through its S3-compatible API.

**Once per machine:** install `docker/irpod` outside the repository, so that
the command a permission rule allows can't change with an edit to the
repository, and add an S3 API key from the RunPod console (Settings, S3 API
Keys) as the profile `runpod` in `~/.aws/credentials`:

```bash
python3 -m venv ~/.local/share/irpod/venv
~/.local/share/irpod/venv/bin/pip install awscli
install -D -m 555 docker/irpod ~/.local/bin/irpod
```

**Inputs:** from the repository root, `irpod sync` uploads `data/clean/`, the
UNSD table, `temporary/*.RDS` and `outputs/bioassay_rho*.csv`. The initial
values come with the code (`R/dynamical_inits.RDS`).

**A job:** create a pod with the image, the volume at `/workspace`, and these
environment variables:

| variable | value |
|---|---|
| `JOB` | the arguments of `run_pod_job.sh`: `<name> fold <experiment> <fold>`, `<name> full`, or `<name> --in <job> -- <command>`, with `--threads`, `--chains`, `--warmup`, `--samples`; or `<name> hut_fits ...` or `<name> sims ...` (below) |
| `CODE_REF` | the commit to run (a full commit id), downloaded from GitHub |
| `CODE_REPO` | if not `idem-lab/ir_cube`, e.g. a fork for a PR branch |
| `IR_CUBE_MODEL_OPTIONS` | an R expression for `dynamical_model_options()`, if not the defaults (population d½ 270); needed for a fold paired with a full fit made with other options |
| `OMP_NUM_THREADS` | as the job needs |

`JOB` is split on spaces, so its arguments cannot contain spaces or quotes.
An `--in` job takes its fit's `IR_CUBE_MODEL_OPTIONS`. For example,
`JOB="main full --threads 8"`,
`JOB="blocks1 fold spatial_blocks 1 --threads 8"`, or, on a finished fit,
`JOB="ts_blocks1_3 --in blocks1 -- Rscript R/run_two_stage_folds.R spatial_blocks 1 3"`.
The steps of a second stage and their order are in each script's header.
Loading a saved fold takes 4 to 8 GB and a two-stage type step up to 15 GB,
so on a 32 GB pod run two such steps at a time.

The job runs in `jobs/<name>/` on the volume, with its own `R/`, `tmb/`,
`temporary/` and `outputs/`, and writes `job.log`, `job.DONE` or
`job.FAILED` (for `--in`, `<name>.log` and so on), and `job.spec`: the commit,
a checksum of the bioassay data (the job reads the volume's live `data/`,
which a later sync changes), the command and the options. The image's copy of
`run_pod_job.sh` is updated only when the image is rebuilt. A name already taken
fails at once, so a restarted container does not run the job twice. Then:

```bash
irpod status <name>    # spec, markers and the end of the log
irpod fetch <name>     # results to outputs/pod_jobs/<name>/
```

A pod cannot delete itself (RunPod refuses its pod-scoped key), so it idles,
billed, until it is deleted. When `irpod status` shows `job.DONE` or
`job.FAILED`, delete the pod with the RunPod connector; its log ends "job
finished". At the end of a session, check `list-pods` for pods left running.

**Interactively**, with ssh (`~/.ssh/runpod_ed25519`, the pod's direct TCP
port 22), `run_pod_job.sh` runs a job detached, so that it outlives the
session, with the same variables.

## The hut-trial model and its simulations

The hut-trial model's fits (`R/fit_hut_model.R`) and the simulations behind
Fig. 5 (`R/net_sim_runs.R`) run as `run_pod_job.sh` jobs of their own kinds,
from the code of `CODE_REF` like a fit, several R processes at a time. Their
large outputs are in the repository's `temporary/hut_model/`
(`doc/hut_model_pipeline.md`), here and in each job's folder; run the `irpod`
commands below from the repository root.

**Fits and stepping stones.** Make the model data (`Rscript
R/prep_hut_data.R model_data`), upload the fits' model data, and give a pod
the job:

```bash
irpod hut-sync final kform_spline kform_linear   # temporary/hut_model/model_data/<fit>.rds to hut_model/model_data/
```

`JOB="<name> hut_fits <fit> ... [--ml] [--workers N]"`: each fit
(`R/fit_hut_model.R fit <fit>`) and, with `--ml`, each of its 20
stepping-stone rungs (`rung <fit> <k>`), then their sums (`ml <fit>`), N at a
time (default one per 3 vCPUs: a fit or rung uses about 2.4 cores), e.g.
`JOB="final hut_fits final"` or
`JOB="kform hut_fits kform_spline kform_linear --ml"`. The job's
`temporary/hut_model/` holds copies of the fits' model data, and the fits and
marginal likelihoods; each task's log is in `logs/`, failed tasks in
`failures.txt`. Then

```bash
irpod status <name>
irpod hut-fetch <name>   # fits and marginal likelihoods to temporary/hut_model/fits/ and ml/, logs to outputs/pod_jobs/<name>/
```

**Simulations.** Make the design (`Rscript R/net_sim_setup.R design`, after
both regions' nets), upload it, and give each of N pods the job
`JOB="<name> sims --pod <p> --pods <N> [--workers W]"`, p = 1..N, e.g. three
32-vCPU pods `sims1`, `sims2`, `sims3`:

```bash
irpod sim-sync           # temporary/hut_model/sim/design.csv to net_sim/sim/design.csv
```

Pod p runs the burn-ins whose position in the design is p modulo N
(`R/net_sim_runs.R burn_in <burn_in>`), W at a time (default one per vCPU),
in two passes (the second retries failures; finished branches are skipped),
and fails if any of its runs is missing. The pods share `net_sim/sim/` on the
volume, linked as each job's `temporary/hut_model/sim`: the runs and burn-ins
go to `net_sim/sim/runs/`
and `burn_ins/`, each burn-in's state to the pod's local disk. Each burn-in
has its own seeds, so the results do not depend on how the burn-ins are split
between pods. Then

```bash
irpod sim-fetch          # runs and burn-ins to temporary/hut_model/sim/runs/ and burn_ins/
irpod fetch <name>       # each pod's logs
```

## Pitfalls

- Over ssh, detach every job (the launcher does): an ssh or agent session
  ending kills its children.
- A new pod pulls the image first, which took 5 to 25 minutes.
- zsh does not word-split a variable holding ssh options; wrap in `bash -c`
  or write them out.
- Pods bill until deleted, idle or not. The volume is billed monthly whether
  or not a pod is running.
