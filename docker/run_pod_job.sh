#!/usr/bin/env bash
# Run one fit on the pod, from a private copy of the code.
#
#   run_pod_job.sh <name> fold <experiment> <fold> [flags]
#   run_pod_job.sh <name> full [flags]
#   run_pod_job.sh <name> --in <job> -- <command ...>
#   run_pod_job.sh <name> hut_fits <fit> ... [--ml] [--workers N]
#   run_pod_job.sh <name> sims --pod P --pods N [--workers N]
#
# flags: --threads N (default the pod's vCPUs), --chains N, --warmup N,
# --samples N (defaults: dynamical_mcmc_settings()). Other model options are
# an R expression in IR_CUBE_MODEL_OPTIONS, read by R/fit_model.R and
# R/validation_covariates.R. A fit runs in /workspace/ir_cube/jobs/<name>/
# with its own R/, tmb/, temporary/ and outputs/, the code of the commit
# CODE_REF (a full commit id) of CODE_REPO (default idem-lab/ir_cube),
# downloaded from GitHub. --in runs any command (e.g. a second stage,
# predict.R) in an existing job's directory, on that job's fit and with its
# model options. Each writes <prefix>.log, .pid, .spec, then <prefix>.DONE,
# or <prefix>.FAILED holding the exit status; the prefix is "job" for a fit
# and <name> for --in.
#
# The hut-trial model and its simulations (#75) run several R processes at a
# time, from the code of CODE_REF like a fit:
#   hut_fits  R/fit_hut_model.R fit <fit> for each fit, and with --ml each of
#             its 20 stepping-stone rungs (rung <fit> <k>), then their sums
#             (ml <fit>); N at a time (default one per 3 vCPUs: a fit or rung
#             uses about 2.4 cores). The job's temporary/hut_model/ holds
#             copies of the fits' model data from the volume's
#             hut_model/model_data/ (irpod hut-sync), and the fits (fits/) and
#             marginal likelihoods (ml/); each task's log is in logs/, failed
#             tasks in failures.txt
#   sims      the simulation burn-ins (R/net_sim_runs.R burn_in <burn_in>) of
#             pod P of N: those whose position in the design is P modulo N,
#             N at a time (default one per vCPU), in two passes (the second
#             retries failures; finished branches are skipped); it fails if
#             any of them is missing a run. The job's temporary/hut_model/sim
#             is a link to the volume's net_sim/sim/, shared by the pods: the
#             design in net_sim/sim/design.csv (irpod sim-sync), the runs and
#             burn-ins written to net_sim/sim/runs/ and burn_ins/; burn-in
#             states on the pod's local disk. Each
#             burn-in has its own seeds, so the results do not depend on how
#             the burn-ins are split between pods.
#
# Commands run detached, so that they outlive an ssh session, unless
# RUN_POD_JOB_FOREGROUND=1, as when the image's entrypoint runs a job given at
# pod creation; then the log also goes to the container's output.
set -euo pipefail
root=/workspace/ir_cube
self=$(readlink -f "$0")
name=$1; kind=$2; shift 2

# run a command, writing <prefix>.log and the markers
run() {  # run <prefix> <command ...>
  local prefix=$1; shift
  if [ "${RUN_POD_JOB_FOREGROUND:-0}" = 1 ]; then
    echo $$ > "$prefix.pid"
    set +e; "$@" 2>&1 | tee "$prefix.log"; local s=${PIPESTATUS[0]}; set -e
    echo "ended: $(date -u "+%F %T UTC"), status $s" >> "$prefix.spec"
    if [ $s -eq 0 ]; then touch "$prefix.DONE"; else echo $s > "$prefix.FAILED"; fi
    return $s
  fi
  setsid nohup bash -c 'p=$1; shift; "$@" > "$p.log" 2>&1; s=$?
    echo "ended: $(date -u "+%F %T UTC"), status $s" >> "$p.spec"
    if [ $s -eq 0 ]; then touch "$p.DONE"; else echo $s > "$p.FAILED"; fi' \
    job "$prefix" "$@" < /dev/null > /dev/null 2>&1 &
  echo $! > "$prefix.pid"
}
# the task runners of hut_fits and sims, in the job's directory (internal)
if [ "$kind" = _hut_fits ]; then
  workers=$1; shift
  mkdir -p logs; rm -f failures.txt
  Rscript -e 'stopifnot(requireNamespace("greta"), requireNamespace("posterior")); source("R/greta_setup.R"); start_greta(1)' \
    > logs/setup.log 2>&1 || { echo "greta setup failed: logs/setup.log"; exit 1; }
  echo "$(date -u '+%F %T UTC') $(wc -l < tasks.txt) tasks, $workers at a time"
  xargs -P "$workers" -L 1 sh -c 'log=logs/$(echo "$@" | tr " " _).log
    Rscript R/fit_hut_model.R "$@" > "$log" 2>&1 || echo "FAILED $*" >> failures.txt' sh < tasks.txt
  while read -r fit; do
    Rscript R/fit_hut_model.R ml "$fit" > "logs/ml_$fit.log" 2>&1 || echo "FAILED ml $fit" >> failures.txt
  done < ml_fits.txt
  echo "$(date -u '+%F %T UTC') done"
  [ ! -e failures.txt ] || { cat failures.txt; exit 1; }
  exit 0
fi
if [ "$kind" = _sims ]; then
  workers=$1
  export SIM_STATE_DIR=/root/state
  sim=temporary/hut_model/sim
  mkdir -p logs "$SIM_STATE_DIR"; rm -f failures.txt
  Rscript -e 'v <- as.character(packageVersion("malariasimulation")); s <- packageDescription("malariasimulation")$RemoteSha;
    cat("malariasimulation", v, s, "; R", R.version.string, "\n");
    stopifnot(v == "3.0.1", s == "d315a6c85e7a1805a63cde38b4b2f626ac923b2d")' || exit 1
  for pass in 1 2; do
    echo "$(date -u '+%F %T UTC') pass $pass, $workers workers, $(wc -l < queue.txt) burn-ins"
    xargs -P "$workers" -I{} sh -c \
      "Rscript R/net_sim_runs.R burn_in '{}' >> 'logs/{}.log' 2>&1 || echo 'FAILED {} pass $pass' >> failures.txt" \
      < queue.txt
  done
  echo "$(date -u '+%F %T UTC') done; $(ls "$sim/runs" | wc -l) runs in $root/net_sim/sim/runs"
  Rscript -e 'd <- read.csv("temporary/hut_model/sim/design.csv"); q <- readLines("queue.txt");
    r <- d$run[d$burn_in %in% q]; miss <- r[!file.exists(file.path("temporary/hut_model/sim/runs", paste0(r, ".rds")))];
    cat(length(r) - length(miss), "of", length(r), "runs of this queue done\n"); if (length(miss)) { print(head(miss)); quit(status = 1) }'
  exit
fi
if [ "$kind" = --in ]; then
  job=$root/jobs/$1; shift
  [ "${1:-}" = -- ] && shift
  [ $# -gt 0 ] || { echo "no command" >&2; exit 1; }
  cd "$job"
  [ ! -e "$name.spec" ] || { echo "$name already run in $job" >&2; exit 1; }
  # the fit's model options, so that the command rebuilds the fit's design
  fit_options=$(cat job.options)
  if [ -n "${IR_CUBE_MODEL_OPTIONS+set}" ] &&
     [ "$IR_CUBE_MODEL_OPTIONS" != "$fit_options" ]; then
    echo "IR_CUBE_MODEL_OPTIONS differs from the fit's" >&2; exit 1
  fi
  if [ -n "$fit_options" ]; then export IR_CUBE_MODEL_OPTIONS=$fit_options; fi
  printf 'command: %s\nIR_CUBE_MODEL_OPTIONS: %s\nstarted: %s\n' "$*" \
    "$fit_options" "$(date -u '+%F %T UTC')" > "$name.spec"
  echo "started $name in $job"
  run "$name" "$@"
  exit
fi
args=()
[ "$kind" = fold ] && { args=("$1" "$2"); shift 2; }
fits=()
if [ "$kind" = hut_fits ]; then
  while [ $# -gt 0 ] && [[ $1 != --* ]]; do
    [[ $1 =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid fit $1" >&2; exit 1; }
    fits+=("$1"); shift
  done
  [ ${#fits[@]} -gt 0 ] || { echo "hut_fits needs at least one fit" >&2; exit 1; }
fi
# RunPod sets RUNPOD_CPU_COUNT; nproc can report the host's cores
threads=${RUNPOD_CPU_COUNT:-$(OMP_NUM_THREADS= nproc)}; chains=""; warmup=""; samples=""
workers=""; ml=0; pod=""; pods=""
while [ $# -gt 0 ]; do
  case $1 in
    --ml) ml=1; shift; continue ;;
    --threads) threads=$2 ;; --chains) chains=$2 ;;
    --warmup) warmup=$2 ;; --samples) samples=$2 ;;
    --workers) workers=$2 ;; --pod) pod=$2 ;; --pods) pods=$2 ;;
    *) echo "unknown flag $1" >&2; exit 1 ;;
  esac
  shift 2
done
case $kind in
  # run_one_fold.R takes chains, threads, warmup, samples by position
  fold) [ -z "$samples" ] || [ -n "$warmup" ] || { echo "--samples needs --warmup" >&2; exit 1; }
        [ -z "${IR_CUBE_MCMC_SETTINGS:-}" ] || {
          echo "folds take --chains, --warmup and --samples, not IR_CUBE_MCMC_SETTINGS" >&2; exit 1; }
        command=(Rscript R/run_one_fold.R "${args[@]}" "${chains:-default}"
                 "$threads" $warmup $samples) ;;
  full) command=(Rscript R/fit_model.R "$threads")
        s=${chains:+n_chains = $chains, }${warmup:+warmup = $warmup, }${samples:+n_samples = $samples, }
        [ -z "$s" ] || export IR_CUBE_MCMC_SETTINGS="dynamical_mcmc_settings(${s%, })" ;;
  hut_fits) workers=${workers:-$(( threads / 3 ))}; [ "$workers" -ge 1 ] || workers=1
            command=("$self" "$name" _hut_fits "$workers") ;;
  sims) [[ $pod =~ ^[0-9]+$ && $pods =~ ^[1-9][0-9]*$ ]] || {
          echo "sims needs --pod P --pods N" >&2; exit 1; }
        [ -f "$root/net_sim/sim/design.csv" ] || {
          echo "no design: $root/net_sim/sim/design.csv (irpod sim-sync)" >&2; exit 1; }
        workers=${workers:-$threads}
        command=("$self" "$name" _sims "$workers") ;;
  *) echo "kind is fold, full, hut_fits or sims" >&2; exit 1 ;;
esac

[[ ${CODE_REF:-} =~ ^[0-9a-f]{40}$ ]] || {
  echo "CODE_REF must be a full commit id" >&2; exit 1; }
repo=${CODE_REPO:-idem-lab/ir_cube}
job=$root/jobs/$name
mkdir -p "$root/jobs"; mkdir "$job"  # fails if the name is taken
mkdir -p "$job/temporary" "$job/outputs/cv_draws" "$job/figures"
curl -fsSL "https://codeload.github.com/$repo/tar.gz/$CODE_REF" \
  | tar -xz -C "$job" --strip-components=1 --wildcards '*/R/' '*/tmb/'
ln -s "$root/data" "$job/data"
# copies, not links, so a job cannot change the volume's inputs
cp "$root"/temporary/*.RDS "$job/temporary/"
cp "$root"/outputs/bioassay_rho*.csv "$job/outputs/"
printf '%s' "${IR_CUBE_MODEL_OPTIONS:-}" > "$job/job.options"
cat > "$job/job.spec" <<EOF
code: $repo@$CODE_REF
inputs (sha256): bioassays $(sha256sum < "$root/data/clean/all_gambiae_complex_data.RDS" | cut -c1-16) (the initial values are in the commit, R/dynamical_inits.RDS)
command: ${command[*]}
IR_CUBE_MODEL_OPTIONS: ${IR_CUBE_MODEL_OPTIONS:-}
IR_CUBE_MCMC_SETTINGS: ${IR_CUBE_MCMC_SETTINGS:-}
host: $(hostname) ${RUNPOD_POD_ID:-}, ${RUNPOD_CPU_COUNT:-$(OMP_NUM_THREADS= nproc)} vCPU
started: $(date -u '+%F %T UTC')
EOF
cd "$job"
case $kind in
  hut_fits)  # the fits' model data, copied; the task lists
    mkdir -p temporary/hut_model/model_data
    : > tasks.txt; : > ml_fits.txt
    for f in "${fits[@]}"; do
      cp "$root/hut_model/model_data/$f.rds" temporary/hut_model/model_data/
      echo "fit $f" >> tasks.txt
      if [ "$ml" = 1 ]; then
        for k in $(seq 1 20); do echo "rung $f $k" >> tasks.txt; done   # K in R/fit_hut_model.R
        echo "$f" >> ml_fits.txt
      fi
    done
    echo "model data (sha256): $(cd temporary/hut_model/model_data && sha256sum ./*.rds | cut -c1-16 | tr '\n' ' ')" >> job.spec ;;
  sims)  # the shared simulations folder; this pod's burn-ins
    mkdir -p temporary/hut_model; ln -s "$root/net_sim/sim" temporary/hut_model/sim
    ROOT=$root POD=$pod N_PODS=$pods Rscript -e 'b <- unique(read.csv(file.path(Sys.getenv("ROOT"), "net_sim/sim/design.csv"))$burn_in);
      writeLines(b[seq_along(b) %% as.integer(Sys.getenv("N_PODS")) == as.integer(Sys.getenv("POD")) %% as.integer(Sys.getenv("N_PODS"))],
                 "queue.txt")' ;;
esac
echo "started $name: $job"
run job "${command[@]}"
