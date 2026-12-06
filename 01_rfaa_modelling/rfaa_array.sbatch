#!/usr/bin/env bash
#SBATCH --job-name=auxt_rfaa
#SBATCH --output=logs/rfaa_%A_%a.out
#SBATCH --error=logs/rfaa_%A_%a.err
# ---------------------------------------------------------------------------
# Account, partition, GPU, time, cpus and memory come from the submitting
# command line (submit_all.sh or the sbatch line in the README), not from here,
# so that one file serves both the apo and the holo set.
#
# RoseTTAFold All-Atom inference, one array task per job in the joblist.
#
#   sbatch --account=$ACCOUNT_GPU --partition=gpu --gpus=1 \
#          --time=24:00:00 --cpus-per-task=16 --mem=128G \
#          --array=1-6 \
#          01_rfaa_modelling/rfaa_array.sbatch 01_rfaa_modelling/configs/joblist_apo.txt
#
# Each joblist line is "<job_name> <seed>".
# ---------------------------------------------------------------------------
set -euo pipefail

JOBLIST="${1:?give a joblist file, e.g. 01_rfaa_modelling/configs/joblist_apo.txt}"
PIPE_ROOT="${PIPE_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
export PIPE_ROOT

# shellcheck source=/dev/null
source "$PIPE_ROOT/lib/activate_env.sh"
activate_prefix_wrapper "$ENV_RFAA"

TASK="${SLURM_ARRAY_TASK_ID:-1}"
LINE="$(sed -n "${TASK}p" "$JOBLIST")"
[[ -n "$LINE" ]] || { echo "no line $TASK in $JOBLIST" >&2; exit 1; }
read -r JOB SEED <<<"$LINE"

echo "=============================================================="
echo " job      : $JOB"
echo " seed     : $SEED"
echo " node     : $(hostname)   arch $(uname -m)"
echo " gpu      : $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || echo 'none visible')"
echo " rfaa     : $RFAA_HOME"
echo " started  : $(date)"
echo "=============================================================="

# Reproducibility: sitecustomize.py in seedwrap/ seeds python, numpy and torch
# from RFAA_SEED at interpreter start-up, whatever the local rf2aa does with a
# `seed` config key.
export RFAA_SEED="$SEED"
export PYTHONPATH="$PIPE_ROOT/01_rfaa_modelling/seedwrap${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONNOUSERSITE=1
export PYTORCH_CUDA_ALLOC_CONF="max_split_size_mb:1024,expandable_segments:True"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
# CUBLAS determinism; harmless if the kernels ignore it.
export CUBLAS_WORKSPACE_CONFIG=":4096:8"

OUT_DIR="$RFAA_OUTPUT_DIR/$JOB"
mkdir -p "$OUT_DIR"

# RFAA resolves the relative paths in the config (sequences/..., ligands/...)
# against its own working directory, so run from the pipeline root and point
# --config-path at our config dir.
cd "$PIPE_ROOT"

CONFIG_PATH="$PIPE_ROOT/01_rfaa_modelling/configs"
[[ -f "$CONFIG_PATH/$JOB.yaml" ]] || { echo "no config $CONFIG_PATH/$JOB.yaml (run make_configs.py)" >&2; exit 1; }

# Some rf2aa checkouts accept output_path as a hydra override and some do not.
# Try with it; if hydra rejects the key, fall back and collect the model from
# RFAA's default location afterwards.
run_rfaa() {
    python -m rf2aa.run_inference \
        --config-name "$JOB" \
        --config-path "$CONFIG_PATH" \
        "$@"
}

if ! run_rfaa "+output_path=$OUT_DIR" 2> >(tee "$OUT_DIR/stderr.log" >&2); then
    if grep -qiE "could not override|key .*output_path.* is not in struct|ConfigAttributeError" "$OUT_DIR/stderr.log"; then
        echo ">>> this rf2aa build does not take +output_path; rerunning without it" >&2
        run_rfaa
    else
        echo "!!! RFAA failed for $JOB; see $OUT_DIR/stderr.log" >&2
        exit 1
    fi
fi

# Collect whatever PDB the run produced into a predictable place, so the
# analysis stage does not have to know RFAA's layout.
COLLECT="$PIPE_ROOT/models/rfaa_seeded"
mkdir -p "$COLLECT"
found=""
for cand in "$OUT_DIR/$JOB.pdb" "$OUT_DIR"/*.pdb "$PIPE_ROOT/$JOB.pdb" "$RFAA_HOME/$JOB.pdb"; do
    [[ -f "$cand" ]] && { found="$cand"; break; }
done
if [[ -n "$found" ]]; then
    cp -f "$found" "$COLLECT/$JOB.pdb"
    echo ">>> collected $(basename "$found") -> models/rfaa_seeded/$JOB.pdb"
else
    echo "!!! no output PDB found for $JOB; looked in $OUT_DIR, $PIPE_ROOT and $RFAA_HOME" >&2
    exit 1
fi

echo " finished : $(date)"
